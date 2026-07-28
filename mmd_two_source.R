# Shared numerical implementation for the compact fixed-seed study.
#
# The root seed is public and fixed in config.json.  Component-specific seeds
# are deterministic SHA-256 hashes of that seed and human-readable labels.

seed_from_label <- function(...) {
  if (!exists("ROOT_SEED", inherits = TRUE)) {
    stop("ROOT_SEED must be set before scientific random numbers are generated.", call. = FALSE)
  }
  label <- paste("jtsa-simple-study-v1", ROOT_SEED, ..., sep = "|")
  hex <- digest::digest(label, algo = "sha256", serialize = FALSE)
  # Seven hexadecimal digits stay below R's signed-integer seed limit.
  as.integer(strtoi(substr(hex, 1L, 7L), base = 16L))
}

make_blocks <- function(x, P, anchors = NULL) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  if (anyNA(x) || any(!is.finite(x))) {
    stop("Block input contains a nonfinite value.", call. = FALSE)
  }
  Tn <- nrow(x)
  d <- ncol(x)
  n <- Tn - P
  if (P < 0L || n <= 0L) {
    stop("Invalid block horizon or path length.", call. = FALSE)
  }
  if (is.null(anchors)) {
    anchors <- 0:(n - 1L)
  }
  anchors <- as.integer(anchors)
  if (length(anchors) == 0L || anyNA(anchors) || any(anchors < 0L) || any(anchors >= n)) {
    stop("Anchor lies outside the common position universe.", call. = FALSE)
  }
  out <- matrix(NA_real_, nrow = length(anchors), ncol = d * (P + 1L))
  for (i in seq_along(anchors)) {
    # Newest observation first, with coordinates contiguous within a date.
    rows <- rev((anchors[i] + 1L):(anchors[i] + P + 1L))
    out[i, ] <- as.vector(t(x[rows, , drop = FALSE]))
  }
  out
}

make_generated_blocks <- function(paths, P, anchors) {
  dims <- dim(paths)
  if (length(dims) != 3L) {
    stop("Generated paths must be an M by T by d array.", call. = FALSE)
  }
  M <- dims[1L]
  if (!is.matrix(anchors) || nrow(anchors) != M) {
    stop("Anchor matrix must have one row per generated path.", call. = FALSE)
  }
  pieces <- vector("list", M)
  for (m in seq_len(M)) {
    path <- paths[m, , , drop = TRUE]
    if (dims[3L] == 1L) {
      path <- matrix(path, ncol = 1L)
    }
    pieces[[m]] <- make_blocks(path, P, anchors[m, ])
  }
  blocks <- do.call(rbind, pieces)
  list(
    blocks = blocks,
    path_ids = rep(seq_len(M), each = ncol(anchors))
  )
}

project_blocks <- function(blocks, d, P_full, p) {
  if (p < 0L || p > P_full) {
    stop("Projection horizon is outside [0,P_full].", call. = FALSE)
  }
  blocks[, seq_len(d * (p + 1L)), drop = FALSE]
}

gaussian_gram <- function(z, sigma_squared) {
  z <- as.matrix(z)
  if (!is.finite(sigma_squared) || sigma_squared <= 0) {
    stop("Gaussian-kernel squared scale must be positive.", call. = FALSE)
  }
  norms <- rowSums(z * z)
  squared <- outer(norms, norms, "+") - 2 * tcrossprod(z)
  squared[squared < 0 & squared > -1e-10] <- 0
  if (any(squared < 0) || any(!is.finite(squared))) {
    stop("Invalid squared-distance matrix.", call. = FALSE)
  }
  gram <- exp(-squared / (2 * sigma_squared))
  diag(gram) <- 1
  (gram + t(gram)) / 2
}

smooth_rademacher_multipliers <- function(n, B, bandwidth, seed_label) {
  b <- as.integer(bandwidth)
  if (b < 1L || B < 1L || n < 2L) {
    stop("Invalid dependent-multiplier dimensions.", call. = FALSE)
  }
  L <- 4L * b
  offsets <- (-L):L
  raw_weights <- exp(-(offsets / b)^2)
  weights <- raw_weights / sqrt(sum(raw_weights^2))

  set.seed(seed_from_label(seed_label, "observed_multiplier"))
  bases <- matrix(
    sample(c(-1, 1), (n + 2L * L) * B, replace = TRUE),
    nrow = n + 2L * L,
    ncol = B
  )
  xi <- matrix(0, nrow = n, ncol = B)
  for (j in seq_along(offsets)) {
    r <- offsets[j]
    rows <- seq_len(n) + L - r
    xi <- xi + weights[j] * bases[rows, , drop = FALSE]
  }

  max_h <- min(2L * L, n - 1L)
  rho <- numeric(max_h + 1L)
  rho[1L] <- 1
  if (max_h >= 1L) {
    for (h in seq_len(max_h)) {
      rho[h + 1L] <- sum(
        weights[seq_len(length(weights) - h)] *
          weights[(1L + h):length(weights)]
      )
    }
  }
  one_r_one <- n
  if (max_h >= 1L) {
    h <- seq_len(max_h)
    one_r_one <- one_r_one + 2 * sum((n - h) * rho[h + 1L])
  }
  correction <- 1 - one_r_one / n^2
  if (!is.finite(correction) || correction <= 0) {
    stop("Observed-multiplier centering correction is not positive.", call. = FALSE)
  }
  xi <- sweep(xi, 2L, colMeans(xi), "-") / sqrt(correction)
  list(values = xi, correction = correction, weights = weights)
}

quadratic_columns <- function(gram, coefficients) {
  values <- colSums(coefficients * (gram %*% coefficients))
  small_negative <- values < 0 & values >= -1e-9
  values[small_negative] <- 0
  if (any(values < 0) || any(!is.finite(values))) {
    stop("Kernel quadratic form is invalid.", call. = FALSE)
  }
  values
}

mmd_distance_only <- function(observed_blocks, generated_blocks, sigma_squared) {
  observed_blocks <- as.matrix(observed_blocks)
  generated_blocks <- as.matrix(generated_blocks)
  n <- nrow(observed_blocks)
  N <- nrow(generated_blocks)
  gram <- gaussian_gram(rbind(observed_blocks, generated_blocks), sigma_squared)
  coefficients <- c(rep(1 / n, n), rep(-1 / N, N))
  d_squared <- as.numeric(crossprod(coefficients, gram %*% coefficients))
  if (d_squared < 0 && d_squared >= -1e-9) d_squared <- 0
  if (!is.finite(d_squared) || d_squared < 0) {
    stop("MMD distance is invalid.", call. = FALSE)
  }
  list(mmd_squared = d_squared, mmd = sqrt(d_squared))
}

mmd_two_source_test <- function(
    observed_blocks,
    generated_blocks,
    path_ids,
    sigma_squared,
    B,
    bandwidth,
    seed_label,
    include_generator_only = FALSE) {
  observed_blocks <- as.matrix(observed_blocks)
  generated_blocks <- as.matrix(generated_blocks)
  if (ncol(observed_blocks) != ncol(generated_blocks)) {
    stop("Observed and generated block dimensions differ.", call. = FALSE)
  }
  n <- nrow(observed_blocks)
  N <- nrow(generated_blocks)
  path_ids <- as.integer(path_ids)
  if (length(path_ids) != N || anyNA(path_ids)) {
    stop("Generated path identifiers are invalid.", call. = FALSE)
  }
  ids <- sort(unique(path_ids))
  if (!identical(ids, seq_along(ids))) {
    stop("Generated path identifiers must be consecutive from one.", call. = FALSE)
  }
  counts <- tabulate(path_ids, nbins = length(ids))
  if (length(unique(counts)) != 1L || counts[1L] < 1L) {
    stop("The active fixed-ell implementation requires equal anchors per path.", call. = FALSE)
  }
  M <- length(ids)
  if (M < 2L) {
    stop("At least two generated path clusters are required.", call. = FALSE)
  }

  gram <- gaussian_gram(rbind(observed_blocks, generated_blocks), sigma_squared)
  lambda <- N / (n + N)
  rnN_squared <- n * N / (n + N)
  observed_coefficients <- c(rep(1 / n, n), rep(-1 / N, N))
  d_squared <- as.numeric(crossprod(observed_coefficients, gram %*% observed_coefficients))
  if (d_squared < 0 && d_squared >= -1e-9) {
    d_squared <- 0
  }
  if (!is.finite(d_squared) || d_squared < 0) {
    stop("Observed MMD squared is invalid.", call. = FALSE)
  }
  statistic <- rnN_squared * d_squared

  observed_multiplier <- smooth_rademacher_multipliers(n, B, bandwidth, seed_label)
  observed_boot_coefficients <-
    sqrt(lambda) / sqrt(n) * observed_multiplier$values

  set.seed(seed_from_label(seed_label, "generated_multiplier"))
  eta <- matrix(sample(c(-1, 1), M * B, replace = TRUE), nrow = M, ncol = B)
  eta <- sweep(eta, 2L, colMeans(eta), "-")
  generated_boot_coefficients <-
    -sqrt(1 - lambda) * sqrt(M / (M - 1)) / sqrt(N) *
    eta[path_ids, , drop = FALSE]

  coefficients <- rbind(observed_boot_coefficients, generated_boot_coefficients)
  bootstrap_statistics <- quadratic_columns(gram, coefficients)
  p_value <- (1 + sum(bootstrap_statistics >= statistic)) / (B + 1)

  result <- list(
    n = n,
    N = N,
    M = M,
    ell = counts[1L],
    lambda = lambda,
    sigma_squared = sigma_squared,
    bandwidth = as.integer(bandwidth),
    observed_centering_correction = observed_multiplier$correction,
    mmd_squared = d_squared,
    mmd = sqrt(d_squared),
    statistic = statistic,
    B = as.integer(B),
    exceedances = as.integer(sum(bootstrap_statistics >= statistic)),
    p_value = p_value,
    reject_0_05 = p_value <= 0.05,
    maximum_bootstrap_coefficient_sum = max(abs(colSums(coefficients)))
  )

  if (include_generator_only) {
    generator_only_coefficients <- rbind(
      matrix(0, nrow = n, ncol = B),
      generated_boot_coefficients
    )
    generator_only_statistics <- quadratic_columns(gram, generator_only_coefficients)
    generator_only_p <- (1 + sum(generator_only_statistics >= statistic)) / (B + 1)
    result$generator_only <- list(
      definition = "delete_observed_source_term_keep_all_other_scaling",
      exceedances = as.integer(sum(generator_only_statistics >= statistic)),
      p_value = generator_only_p,
      reject_0_05 = generator_only_p <= 0.05
    )
  }
  result
}

wilson_interval <- function(rejections, attempts, confidence = 0.95) {
  if (attempts <= 0L || rejections < 0L || rejections > attempts) {
    stop("Invalid Wilson interval counts.", call. = FALSE)
  }
  z <- stats::qnorm(1 - (1 - confidence) / 2)
  phat <- rejections / attempts
  denominator <- 1 + z^2 / attempts
  center <- (phat + z^2 / (2 * attempts)) / denominator
  half <- z * sqrt(phat * (1 - phat) / attempts + z^2 / (4 * attempts^2)) / denominator
  c(lower = max(0, center - half), upper = min(1, center + half))
}
