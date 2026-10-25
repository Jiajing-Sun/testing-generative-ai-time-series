# Exact, configurable simulation helpers for the revised Monte Carlo study.
# All data generation and analysis are written in R. Optional Apple Accelerate
# matrix products change numerical implementation, not the statistical test.

revision_initialize_blas <- function() {
  accelerated <- identical(Sys.info()[['sysname']], 'Darwin') &&
    !identical(Sys.getenv('JTSA_USE_ACCELERATE', '1'), '0')
  if (accelerated) {
    library_path <- '/System/Library/Frameworks/Accelerate.framework/Accelerate'
    dll <- try(dyn.load(library_path), silent = TRUE)
    if (!inherits(dll, 'try-error')) {
      symbol <- try(getNativeSymbolInfo('dgemm_', dll), silent = TRUE)
      if (!inherits(symbol, 'try-error')) {
        assign('.revision_dgemm', symbol, envir = .GlobalEnv)
        return('Apple Accelerate, double precision')
      }
    }
  }
  'R matrix multiplication, double precision'
}

revision_matmul <- function(a, b) {
  if (!exists('.revision_dgemm', envir = .GlobalEnv, inherits = FALSE)) return(a %*% b)
  m <- nrow(a); k <- ncol(a); n <- ncol(b)
  stopifnot(nrow(b) == k, is.double(a), is.double(b))
  # R warns about character arguments to an unregistered Fortran routine.
  # These are the documented BLAS transpose flags on the supported platform.
  answer <- suppressWarnings(.Fortran(
    get('.revision_dgemm', envir = .GlobalEnv), 'N', 'N',
    as.integer(m), as.integer(n), as.integer(k), 1,
    a, as.integer(m), b, as.integer(k), 0,
    answer = double(m * n), as.integer(m), NAOK = TRUE
  )$answer)
  matrix(answer, m, n)
}

.revision_smoother_cache <- new.env(parent = emptyenv())
revision_smoother <- function(n, bandwidth) {
  cache_key <- paste(n, bandwidth, sep = '_')
  if (exists(cache_key, .revision_smoother_cache, inherits = FALSE))
    return(get(cache_key, .revision_smoother_cache, inherits = FALSE))
  b <- as.integer(bandwidth); L <- 4L * b
  offsets <- (-L):L
  weights <- exp(-(offsets / b)^2)
  weights <- weights / sqrt(sum(weights^2))
  smoother <- matrix(0, n, n + 2L * L)
  for (j in seq_along(offsets))
    smoother[cbind(seq_len(n), seq_len(n) + L - offsets[j])] <- weights[j]
  # trace(H S S' H)/n is the original finite-sample correction.
  correction <- 1 - sum(colSums(smoother)^2) / n^2
  smoother <- sweep(smoother, 2L, colMeans(smoother), '-') / sqrt(correction)
  value <- list(matrix = smoother, correction = correction, weights = weights)
  assign(cache_key, value, .revision_smoother_cache)
  value
}

revision_multipliers <- function(n, M, ell, B, bandwidth, seed_label) {
  smoother <- revision_smoother(n, bandwidth)
  set.seed(seed_from_label(seed_label, 'observed_multiplier'))
  bases <- matrix(sample(c(-1, 1), ncol(smoother$matrix) * B, replace = TRUE),
                  nrow = ncol(smoother$matrix), ncol = B)
  xi <- revision_matmul(smoother$matrix, bases)
  set.seed(seed_from_label(seed_label, 'generated_multiplier'))
  eta <- matrix(sample(c(-1, 1), M * B, replace = TRUE), M, B)
  eta <- sweep(eta, 2L, colMeans(eta), '-')
  N <- M * ell
  lambda <- N / (n + N)
  # A generated feature is its path-average, so its coefficient includes ell.
  coefficients <- rbind(sqrt(lambda / n) * xi,
                        -sqrt((1 - lambda) * ell / (M - 1)) * eta)
  list(coefficients = coefficients, correction = smoother$correction)
}

revision_cluster_gram <- function(observed_blocks, generated_blocks, path_ids,
                                  sigma_squared) {
  n <- nrow(observed_blocks); N <- nrow(generated_blocks)
  ids <- as.integer(path_ids); M <- max(ids); ell <- N / M
  stopifnot(identical(ids, rep(seq_len(M), each = ell)))
  gram <- gaussian_gram(rbind(observed_blocks, generated_blocks), sigma_squared)
  # C = A' K A, where A retains every observed feature and averages each
  # generated path's ell features. This is algebraic aggregation, not a
  # low-rank approximation to the Gaussian kernel.
  og <- t(rowsum(t(gram[seq_len(n), n + seq_len(N), drop = FALSE]), ids)) / ell
  gg <- rowsum(t(rowsum(gram[n + seq_len(N), n + seq_len(N), drop = FALSE], ids)), ids) / ell^2
  rbind(cbind(gram[seq_len(n), seq_len(n), drop = FALSE], og), cbind(t(og), gg))
}

revision_test_from_gram <- function(gram, n, M, ell, B, bandwidth, seed_label) {
  N <- M * ell
  coefficients <- c(rep(1 / n, n), rep(-1 / M, M))
  mmd_squared <- as.numeric(crossprod(coefficients, gram %*% coefficients))
  if (mmd_squared < 0 && mmd_squared >= -1e-9) mmd_squared <- 0
  stopifnot(is.finite(mmd_squared), mmd_squared >= 0)
  statistic <- n * N / (n + N) * mmd_squared
  draws <- revision_multipliers(n, M, ell, B, bandwidth, seed_label)
  bootstrap_statistics <- colSums(draws$coefficients * revision_matmul(gram, draws$coefficients))
  if (any(!is.finite(bootstrap_statistics)) || min(bootstrap_statistics) < -1e-9)
    stop('Invalid bootstrap quadratic form.')
  bootstrap_statistics <- pmax(0, bootstrap_statistics)
  p_value <- (1 + sum(bootstrap_statistics >= statistic)) / (B + 1)
  list(mmd_squared = mmd_squared, mmd = sqrt(mmd_squared), statistic = statistic,
       p_value = p_value, reject = p_value <= 0.05,
       exceedances = sum(bootstrap_statistics >= statistic),
       bootstrap_statistics = bootstrap_statistics,
       observed_centering_correction = draws$correction)
}

revision_ar1 <- function(number, length, phi = 0.6) {
  noise <- matrix(rnorm(number * length), number, length)
  values <- noise
  # The first observation is N(0,1), the exact stationary marginal.
  for (t in 2:length) values[, t] <- phi * values[, t - 1L] + sqrt(1 - phi^2) * noise[, t]
  array(values, c(number, length, 1L))
}

revision_ma1 <- function(number, length, student = TRUE, coefficient = 0.6) {
  innovations <- if (student) rt(number * (length + 1L), df = 5) / sqrt(5 / 3) else rnorm(number * (length + 1L))
  innovations <- matrix(innovations, number, length + 1L)
  values <- (innovations[, 1L + seq_len(length), drop = FALSE] +
             coefficient * innovations[, seq_len(length), drop = FALSE]) / sqrt(1 + coefficient^2)
  array(values, c(number, length, 1L))
}

revision_product <- function(number, length, theta = 1, independent = FALSE) {
  innovation <- matrix(rnorm(number * (length + 1L)), number, length + 1L)
  second <- if (independent) matrix(rnorm(number * length), number, length) else innovation[, seq_len(length), drop = FALSE]
  product <- innovation[, 1L + seq_len(length), drop = FALSE] * second
  if (theta < 1) product <- theta * product + sqrt(1 - theta^2) * matrix(rnorm(number * length), number, length)
  array(product, c(number, length, 1L))
}

revision_crosslag <- function(number, length, coefficient = 0.5) {
  epsilon <- matrix(rnorm(number * (length + 1L)), number, length + 1L)
  zeta <- matrix(rnorm(number * length), number, length)
  xi <- matrix(rnorm(number * length), number, length)
  values <- array(0, c(number, length, 3L))
  values[, , 1L] <- epsilon[, 1L + seq_len(length), drop = FALSE]
  values[, , 2L] <- coefficient * epsilon[, seq_len(length), drop = FALSE] + sqrt(1 - coefficient^2) * zeta
  values[, , 3L] <- xi
  values
}

revision_draw <- function(design, side, number, length) {
  switch(design,
    S1_AR = revision_ar1(number, length),
    S2_T5 = revision_ma1(number, length),
    S3_PRODUCT = revision_product(number, length),
    S4_CROSS = revision_crosslag(number, length),
    A1_PRODUCT_HALF = revision_product(number, length, theta = 0.5, independent = side == 'generated'),
    A2_PRODUCT_FULL = revision_product(number, length, theta = 1, independent = side == 'generated'),
    A3_TAIL = revision_ma1(number, length, student = side == 'observed'),
    A4_CROSS_WEAK = revision_crosslag(number, length, coefficient = if (side == 'observed') 0.2 else 0),
    A5_CROSS_STRONG = revision_crosslag(number, length, coefficient = if (side == 'observed') 0.5 else 0),
    stop('Unknown simulation design: ', design)
  )
}

revision_generated_blocks <- function(paths, P, anchors) {
  M <- dim(paths)[1L]; d <- dim(paths)[3L]; ell <- ncol(anchors)
  ids <- rep(seq_len(M), each = ell)
  positions <- as.vector(t(anchors))
  out <- matrix(NA_real_, length(ids), (P + 1L) * d)
  for (lag in 0:P) for (j in seq_len(d))
    out[, lag * d + j] <- paths[cbind(ids, positions + P + 1L - lag, j)]
  list(blocks = out, path_ids = ids)
}

revision_bank <- function(design, Te, P, ell, replication, phase = 'formal') {
  n <- Te - P; M <- n %/% ell
  stopifnot(n %% ell == 0)
  label <- paste('revision-20261025', phase, design, Te, replication, sep = '|')
  set.seed(seed_from_label(label, 'observed'))
  observed <- revision_draw(design, 'observed', 1L, Te)
  observed <- matrix(observed, nrow = Te, ncol = dim(observed)[3L])
  set.seed(seed_from_label(label, 'generated'))
  generated <- revision_draw(design, 'generated', M, Te)
  set.seed(seed_from_label(label, 'anchors'))
  anchors <- t(replicate(M, sample.int(n, ell, replace = FALSE) - 1L))
  blocks <- revision_generated_blocks(generated, P, anchors)
  list(observed = observed, generated = generated, anchors = anchors,
       observed_blocks = make_blocks(observed, P), generated_blocks = blocks$blocks,
       path_ids = blocks$path_ids, label = label, n = n, M = M, ell = ell)
}
