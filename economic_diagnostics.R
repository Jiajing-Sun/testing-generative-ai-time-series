# Deterministic economic-feature diagnostics for multivariate generated paths.
#
# The functions in this file are descriptive.  They do not attach p-values to
# individual features and they do not replace the omnibus two-source test.
# Given the same observed matrix, generated path array, and settings, no random
# numbers are used and every output is byte-for-byte reproducible after CSV
# serialization on the same R version.

fxdiag_validate_inputs <- function(observed, generated_paths, series = NULL, P = 5L) {
  observed <- as.matrix(observed)
  storage.mode(observed) <- "double"
  path_dim <- dim(generated_paths)
  if (length(path_dim) != 3L) {
    stop("generated_paths must be an M by T by d numeric array.", call. = FALSE)
  }
  storage.mode(generated_paths) <- "double"
  if (ncol(observed) != path_dim[3L]) {
    stop("Observed and generated series dimensions differ.", call. = FALSE)
  }
  if (nrow(observed) <= P || path_dim[2L] <= P || path_dim[1L] < 1L) {
    stop("Observed and generated samples must contain more than P rows.", call. = FALSE)
  }
  if (anyNA(observed) || any(!is.finite(observed)) ||
      anyNA(generated_paths) || any(!is.finite(generated_paths))) {
    stop("Diagnostic inputs contain a nonfinite value.", call. = FALSE)
  }
  d <- ncol(observed)
  if (d < 2L) {
    stop("Economic-feature diagnostics require at least two series.", call. = FALSE)
  }
  if (is.null(series)) {
    series <- colnames(observed)
    if (is.null(series)) series <- paste0("series_", seq_len(d))
  }
  series <- as.character(series)
  if (length(series) != d || anyNA(series) || any(!nzchar(series)) ||
      anyDuplicated(series)) {
    stop("series must contain one unique nonempty label per coordinate.", call. = FALSE)
  }
  colnames(observed) <- series
  list(
    observed = observed,
    generated_paths = generated_paths,
    series = series,
    M = path_dim[1L],
    generated_T = path_dim[2L],
    d = d
  )
}

fxdiag_quantile <- function(x, probability) {
  as.numeric(stats::quantile(
    x, probs = probability, names = FALSE, type = 7L, na.rm = FALSE
  ))
}

fxdiag_empirical_quantile <- function(x, probability) {
  # Type 1 is the inverse empirical CDF.  It is unchanged if every observation
  # is replicated the same number of times, which is important when comparing
  # one observed path with an equally weighted pool of generated paths.
  as.numeric(stats::quantile(
    x, probs = probability, names = FALSE, type = 1L, na.rm = FALSE
  ))
}

fxdiag_path_quantiles <- function(x) {
  c(
    q025 = fxdiag_quantile(x, 0.025),
    q975 = fxdiag_quantile(x, 0.975)
  )
}

fxdiag_ks_distance <- function(x, y) {
  x <- sort(as.numeric(x))
  y <- sort(as.numeric(y))
  if (length(x) < 1L || length(y) < 1L ||
      anyNA(x) || anyNA(y) || any(!is.finite(x)) || any(!is.finite(y))) {
    stop("KS inputs must be nonempty and finite.", call. = FALSE)
  }
  support <- sort(unique(c(x, y)))
  max(abs(
    findInterval(support, x) / length(x) -
      findInterval(support, y) / length(y)
  ))
}

fxdiag_distribution_features <- function(x) {
  x <- as.numeric(x)
  center <- mean(x)
  spread <- stats::sd(x)
  if (!is.finite(spread) || spread <= 0) {
    stop("A marginal series has zero or invalid variance.", call. = FALSE)
  }
  standardized <- (x - center) / spread
  c(
    mean = center,
    sd = spread,
    skewness = mean(standardized^3),
    excess_kurtosis = mean(standardized^4) - 3,
    q05 = fxdiag_quantile(x, 0.05),
    q50 = fxdiag_quantile(x, 0.50),
    q95 = fxdiag_quantile(x, 0.95)
  )
}

fxdiag_acf_values <- function(x, lags) {
  x <- as.numeric(x)
  lags <- as.integer(lags)
  if (length(x) <= max(lags) || stats::var(x) <= .Machine$double.eps) {
    stop("An ACF series is too short or has zero variance.", call. = FALSE)
  }
  values <- stats::acf(
    x, lag.max = max(lags), type = "correlation", plot = FALSE,
    demean = TRUE, na.action = stats::na.fail
  )$acf
  as.numeric(values[lags + 1L])
}

fxdiag_rolling_rms <- function(x, window) {
  x <- as.numeric(x)
  window <- as.integer(window)
  if (window < 2L || length(x) < window) {
    stop("volatility_window must be at least two and no longer than a path.", call. = FALSE)
  }
  cumulative <- c(0, cumsum(x^2))
  sums <- cumulative[(window + 1L):(length(x) + 1L)] -
    cumulative[seq_len(length(x) - window + 1L)]
  sqrt(pmax(sums / window, 0))
}

fxdiag_run_features <- function(state) {
  state <- as.logical(state)
  encoded <- rle(state)
  durations <- encoded$lengths[encoded$values]
  if (length(durations) == 0L) durations <- 0
  c(
    state_share = mean(state),
    mean_duration = mean(durations),
    median_duration = stats::median(durations),
    maximum_duration = max(durations),
    state_count = sum(encoded$values)
  )
}

fxdiag_make_blocks <- function(x, P, anchors = NULL) {
  x <- as.matrix(x)
  P <- as.integer(P)
  n <- nrow(x) - P
  d <- ncol(x)
  if (P < 0L || n <= 0L) stop("Invalid block horizon.", call. = FALSE)
  if (is.null(anchors)) anchors <- 0:(n - 1L)
  anchors <- as.integer(anchors)
  if (length(anchors) < 1L || anyNA(anchors) ||
      any(anchors < 0L) || any(anchors >= n)) {
    stop("A block anchor is outside the zero-based position universe.", call. = FALSE)
  }
  blocks <- matrix(NA_real_, nrow = length(anchors), ncol = d * (P + 1L))
  for (i in seq_along(anchors)) {
    rows <- rev((anchors[i] + 1L):(anchors[i] + P + 1L))
    blocks[i, ] <- as.vector(t(x[rows, , drop = FALSE]))
  }
  blocks
}

fxdiag_even_anchors <- function(M, available_blocks, anchors_per_path) {
  M <- as.integer(M)
  available_blocks <- as.integer(available_blocks)
  ell <- min(as.integer(anchors_per_path), available_blocks)
  if (M < 1L || available_blocks < 1L || ell < 1L) {
    stop("Invalid deterministic-anchor dimensions.", call. = FALSE)
  }
  anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
  for (m in seq_len(M)) {
    phase <- (m - 0.5) / M
    anchors[m, ] <- as.integer(floor(
      ((0:(ell - 1L)) + phase) / ell * available_blocks
    ))
  }
  if (any(anchors < 0L) || any(anchors >= available_blocks) ||
      any(apply(anchors, 1L, function(x) anyDuplicated(x) > 0L))) {
    stop("The deterministic staggered grid produced an invalid anchor.", call. = FALSE)
  }
  anchors
}

fxdiag_generated_blocks <- function(paths, P, anchors) {
  dims <- dim(paths)
  if (!is.matrix(anchors) || nrow(anchors) != dims[1L]) {
    stop("anchors must have one row per generated path.", call. = FALSE)
  }
  pieces <- vector("list", dims[1L])
  for (m in seq_len(dims[1L])) {
    path <- paths[m, , , drop = TRUE]
    if (dims[3L] == 1L) path <- matrix(path, ncol = 1L)
    pieces[[m]] <- fxdiag_make_blocks(path, P, anchors[m, ])
  }
  do.call(rbind, pieces)
}

fxdiag_default_sigma_squared <- function(observed_blocks, maximum_blocks = 512L) {
  maximum_blocks <- as.integer(maximum_blocks)
  count <- min(nrow(observed_blocks), maximum_blocks)
  indices <- unique(as.integer(round(seq(
    1, nrow(observed_blocks), length.out = count
  ))))
  distances <- as.numeric(stats::dist(observed_blocks[indices, , drop = FALSE]))
  sigma <- stats::median(distances)
  if (!is.finite(sigma) || sigma <= 0) {
    stop("The deterministic median-distance kernel scale is invalid.", call. = FALSE)
  }
  sigma^2
}

fxdiag_gaussian_mmd <- function(observed_blocks, generated_blocks, sigma_squared) {
  observed_blocks <- as.matrix(observed_blocks)
  generated_blocks <- as.matrix(generated_blocks)
  if (ncol(observed_blocks) != ncol(generated_blocks) ||
      !is.finite(sigma_squared) || sigma_squared <= 0) {
    stop("Invalid Gaussian-MMD inputs.", call. = FALSE)
  }
  z <- rbind(observed_blocks, generated_blocks)
  norms <- rowSums(z^2)
  squared <- outer(norms, norms, "+") - 2 * tcrossprod(z)
  squared[squared < 0 & squared > -1e-10] <- 0
  if (any(squared < 0) || any(!is.finite(squared))) {
    stop("Invalid block squared-distance matrix.", call. = FALSE)
  }
  gram <- exp(-squared / (2 * sigma_squared))
  diag(gram) <- 1
  n <- nrow(observed_blocks)
  N <- nrow(generated_blocks)
  coefficients <- c(rep(1 / n, n), rep(-1 / N, N))
  mmd_squared <- as.numeric(crossprod(coefficients, gram %*% coefficients))
  if (mmd_squared < 0 && mmd_squared >= -1e-9) mmd_squared <- 0
  if (!is.finite(mmd_squared) || mmd_squared < 0) {
    stop("Gaussian MMD is invalid.", call. = FALSE)
  }
  list(mmd = sqrt(mmd_squared), mmd_squared = mmd_squared)
}

fxdiag_add_identifiers <- function(data, sample_id, model_id) {
  data.frame(
    sample = as.character(sample_id),
    model = as.character(model_id),
    data,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
}

#' Compute descriptive economic-feature reproduction diagnostics.
#'
#' @param observed T_o by d observed return matrix.
#' @param generated_paths M by T_g by d generated return array.
#' @param series Coordinate labels.
#' @param sigma_squared Fixed Gaussian-kernel scale squared.  For a fair model
#'   comparison this should be estimated once from training data and supplied
#'   unchanged.  If NULL, a deterministic observed-sample median heuristic is
#'   used and flagged in the output.
#' @param block_anchors Optional M by ell matrix of zero-based P-block anchors.
#'   Supplying the common anchors used by the omnibus application makes its
#'   reported P-block distance exactly align with the application.
#' @return A list containing one summary table, seven detailed tables, the
#'   observed/generated correlation matrices, anchors, settings, and definitions.
compute_fx_economic_diagnostics <- function(
    observed,
    generated_paths,
    series = NULL,
    sigma_squared = NULL,
    P = 5L,
    acf_lags = 1:5,
    tail_probability = 0.05,
    volatility_window = 20L,
    volatility_probability = 0.80,
    anchors_per_path = 5L,
    block_anchors = NULL,
    sample_id = NA_character_,
    model_id = NA_character_) {
  P <- as.integer(P)
  acf_lags <- sort(unique(as.integer(acf_lags)))
  volatility_window <- as.integer(volatility_window)
  if (P < 0L || length(acf_lags) < 1L || any(acf_lags < 1L) ||
      !is.finite(tail_probability) || tail_probability <= 0 || tail_probability >= 0.5 ||
      !is.finite(volatility_probability) ||
      volatility_probability <= 0.5 || volatility_probability >= 1) {
    stop("A diagnostic tuning parameter is invalid.", call. = FALSE)
  }
  input <- fxdiag_validate_inputs(observed, generated_paths, series, P)
  observed <- input$observed
  paths <- input$generated_paths
  series <- input$series
  M <- input$M
  d <- input$d
  generated_T <- input$generated_T

  marginal_rows <- vector("list", d)
  for (j in seq_len(d)) {
    observed_values <- observed[, j]
    generated_values <- as.vector(paths[, , j])
    observed_features <- fxdiag_distribution_features(observed_values)
    generated_features <- fxdiag_distribution_features(generated_values)
    marginal_rows[[j]] <- data.frame(
      series = series[j],
      observed_n = length(observed_values),
      generated_n = length(generated_values),
      ks_distance = fxdiag_ks_distance(observed_values, generated_values),
      observed_mean = observed_features["mean"],
      generated_mean = generated_features["mean"],
      observed_sd = observed_features["sd"],
      generated_sd = generated_features["sd"],
      observed_skewness = observed_features["skewness"],
      generated_skewness = generated_features["skewness"],
      observed_excess_kurtosis = observed_features["excess_kurtosis"],
      generated_excess_kurtosis = generated_features["excess_kurtosis"],
      observed_q05 = observed_features["q05"],
      generated_q05 = generated_features["q05"],
      observed_q50 = observed_features["q50"],
      generated_q50 = generated_features["q50"],
      observed_q95 = observed_features["q95"],
      generated_q95 = generated_features["q95"],
      row.names = NULL
    )
  }
  marginal <- do.call(rbind, marginal_rows)

  make_acf_table <- function(transform, family_label) {
    rows <- vector("list", d)
    for (j in seq_len(d)) {
      observed_acf <- fxdiag_acf_values(transform(observed[, j]), acf_lags)
      generated_acf <- vapply(seq_len(M), function(m) {
        fxdiag_acf_values(transform(paths[m, , j]), acf_lags)
      }, numeric(length(acf_lags)))
      if (M == 1L) generated_acf <- matrix(generated_acf, nrow = length(acf_lags))
      generated_mean <- rowMeans(generated_acf)
      generated_q <- t(apply(generated_acf, 1L, fxdiag_path_quantiles))
      rows[[j]] <- data.frame(
        family = family_label,
        series = series[j],
        lag = acf_lags,
        observed = observed_acf,
        generated_mean = generated_mean,
        generated_q025 = generated_q[, "q025"],
        generated_q975 = generated_q[, "q975"],
        difference = generated_mean - observed_acf,
        absolute_difference = abs(generated_mean - observed_acf),
        row.names = NULL
      )
    }
    do.call(rbind, rows)
  }
  return_acf <- make_acf_table(identity, "return_acf")
  squared_return_acf <- make_acf_table(function(x) x^2, "squared_return_acf")

  observed_correlation <- stats::cor(observed)
  generated_correlations <- array(NA_real_, dim = c(M, d, d))
  for (m in seq_len(M)) generated_correlations[m, , ] <- stats::cor(paths[m, , ])
  if (anyNA(observed_correlation) || anyNA(generated_correlations)) {
    stop("A correlation matrix is undefined.", call. = FALSE)
  }
  generated_correlation_mean <- apply(generated_correlations, c(2L, 3L), mean)
  dimnames(observed_correlation) <- list(series, series)
  dimnames(generated_correlation_mean) <- list(series, series)
  pair_indices <- which(upper.tri(observed_correlation), arr.ind = TRUE)
  correlation_rows <- lapply(seq_len(nrow(pair_indices)), function(k) {
    i <- pair_indices[k, 1L]
    j <- pair_indices[k, 2L]
    path_values <- generated_correlations[, i, j]
    path_q <- fxdiag_path_quantiles(path_values)
    difference <- mean(path_values) - observed_correlation[i, j]
    data.frame(
      series_1 = series[i],
      series_2 = series[j],
      observed = observed_correlation[i, j],
      generated_mean = mean(path_values),
      generated_q025 = path_q["q025"],
      generated_q975 = path_q["q975"],
      difference = difference,
      absolute_difference = abs(difference),
      row.names = NULL
    )
  })
  correlation <- do.call(rbind, correlation_rows)

  observed_tail_thresholds <- vapply(seq_len(d), function(j) {
    fxdiag_empirical_quantile(observed[, j], tail_probability)
  }, numeric(1L))
  generated_tail_thresholds <- vapply(seq_len(d), function(j) {
    fxdiag_empirical_quantile(as.vector(paths[, , j]), tail_probability)
  }, numeric(1L))
  lower_tail_rows <- lapply(seq_len(nrow(pair_indices)), function(k) {
    i <- pair_indices[k, 1L]
    j <- pair_indices[k, 2L]
    observed_rate <- mean(
      observed[, i] <= observed_tail_thresholds[i] &
        observed[, j] <= observed_tail_thresholds[j]
    )
    path_rates <- vapply(seq_len(M), function(m) {
      mean(
        paths[m, , i] <= generated_tail_thresholds[i] &
          paths[m, , j] <= generated_tail_thresholds[j]
      )
    }, numeric(1L))
    path_q <- fxdiag_path_quantiles(path_rates)
    difference <- mean(path_rates) - observed_rate
    data.frame(
      series_1 = series[i],
      series_2 = series[j],
      tail_probability = tail_probability,
      observed_threshold_1 = observed_tail_thresholds[i],
      observed_threshold_2 = observed_tail_thresholds[j],
      generated_threshold_1 = generated_tail_thresholds[i],
      generated_threshold_2 = generated_tail_thresholds[j],
      observed_coexceedance_probability = observed_rate,
      generated_mean_coexceedance_probability = mean(path_rates),
      generated_q025 = path_q["q025"],
      generated_q975 = path_q["q975"],
      difference = difference,
      absolute_difference = abs(difference),
      row.names = NULL
    )
  })
  lower_tail_coexceedance <- do.call(rbind, lower_tail_rows)

  volatility_rows <- vector("list", d)
  for (j in seq_len(d)) {
    observed_volatility <- fxdiag_rolling_rms(observed[, j], volatility_window)
    generated_volatility <- lapply(seq_len(M), function(m) {
      fxdiag_rolling_rms(paths[m, , j], volatility_window)
    })
    observed_threshold <- fxdiag_empirical_quantile(
      observed_volatility, volatility_probability
    )
    pooled_generated_volatility <- unlist(generated_volatility, use.names = FALSE)
    generated_threshold <- fxdiag_empirical_quantile(
      pooled_generated_volatility, volatility_probability
    )
    observed_runs <- fxdiag_run_features(observed_volatility > observed_threshold)
    generated_runs <- vapply(seq_len(M), function(m) {
      fxdiag_run_features(generated_volatility[[m]] > generated_threshold)
    }, numeric(length(observed_runs)))
    generated_mean_duration <- mean(generated_runs["mean_duration", ])
    duration_q <- fxdiag_path_quantiles(generated_runs["mean_duration", ])
    volatility_rows[[j]] <- data.frame(
      series = series[j],
      rolling_window = volatility_window,
      high_state_probability = 1 - volatility_probability,
      observed_threshold = observed_threshold,
      generated_threshold = generated_threshold,
      observed_state_share = observed_runs["state_share"],
      generated_mean_state_share = mean(generated_runs["state_share", ]),
      observed_mean_duration_days = observed_runs["mean_duration"],
      generated_mean_duration_days = generated_mean_duration,
      generated_duration_q025 = duration_q["q025"],
      generated_duration_q975 = duration_q["q975"],
      observed_median_duration_days = observed_runs["median_duration"],
      generated_mean_median_duration_days = mean(generated_runs["median_duration", ]),
      observed_maximum_duration_days = observed_runs["maximum_duration"],
      generated_mean_maximum_duration_days = mean(generated_runs["maximum_duration", ]),
      observed_state_count = observed_runs["state_count"],
      generated_mean_state_count = mean(generated_runs["state_count", ]),
      difference_mean_duration_days =
        generated_mean_duration - observed_runs["mean_duration"],
      absolute_difference_mean_duration_days =
        abs(generated_mean_duration - observed_runs["mean_duration"]),
      row.names = NULL
    )
  }
  volatility_duration <- do.call(rbind, volatility_rows)

  observed_blocks <- fxdiag_make_blocks(observed, P)
  available_generated_blocks <- generated_T - P
  if (is.null(block_anchors)) {
    block_anchors <- fxdiag_even_anchors(M, available_generated_blocks, anchors_per_path)
    anchor_rule <- "deterministic_staggered_grid"
  } else {
    block_anchors <- matrix(as.integer(block_anchors), nrow = M)
    if (ncol(block_anchors) < 1L || anyNA(block_anchors) ||
        any(block_anchors < 0L) || any(block_anchors >= available_generated_blocks)) {
      stop("block_anchors contains an invalid zero-based anchor.", call. = FALSE)
    }
    anchor_rule <- "caller_supplied"
  }
  generated_blocks <- fxdiag_generated_blocks(paths, P, block_anchors)
  sigma_source <- "caller_supplied"
  if (is.null(sigma_squared)) {
    sigma_squared <- fxdiag_default_sigma_squared(observed_blocks)
    sigma_source <- "observed_sample_median_heuristic"
  }
  block_distance <- fxdiag_gaussian_mmd(
    observed_blocks, generated_blocks, sigma_squared
  )
  block_mmd <- data.frame(
    horizon = P,
    observed_blocks = nrow(observed_blocks),
    generated_paths = M,
    anchors_per_path = ncol(block_anchors),
    generated_blocks = nrow(generated_blocks),
    anchor_rule = anchor_rule,
    sigma_squared = sigma_squared,
    sigma_source = sigma_source,
    mmd = block_distance$mmd,
    mmd_squared = block_distance$mmd_squared,
    row.names = NULL
  )

  rms <- function(x) sqrt(mean(x^2))
  summary <- rbind(
    data.frame(
      family = "marginal_distribution",
      primary_metric = "mean_KS_distance",
      aggregate_discrepancy = mean(marginal$ks_distance),
      maximum_absolute_discrepancy = max(marginal$ks_distance),
      components = nrow(marginal),
      units = "CDF_probability"
    ),
    data.frame(
      family = "return_acf",
      primary_metric = "RMSE_selected_lags",
      aggregate_discrepancy = rms(return_acf$difference),
      maximum_absolute_discrepancy = max(return_acf$absolute_difference),
      components = nrow(return_acf),
      units = "correlation"
    ),
    data.frame(
      family = "squared_return_acf",
      primary_metric = "RMSE_selected_lags",
      aggregate_discrepancy = rms(squared_return_acf$difference),
      maximum_absolute_discrepancy = max(squared_return_acf$absolute_difference),
      components = nrow(squared_return_acf),
      units = "correlation"
    ),
    data.frame(
      family = "cross_currency_correlation",
      primary_metric = "RMSE_unique_pairs",
      aggregate_discrepancy = rms(correlation$difference),
      maximum_absolute_discrepancy = max(correlation$absolute_difference),
      components = nrow(correlation),
      units = "correlation"
    ),
    data.frame(
      family = "lower_tail_coexceedance",
      primary_metric = "RMSE_unique_pairs",
      aggregate_discrepancy = rms(lower_tail_coexceedance$difference),
      maximum_absolute_discrepancy = max(lower_tail_coexceedance$absolute_difference),
      components = nrow(lower_tail_coexceedance),
      units = "probability"
    ),
    data.frame(
      family = "volatility_state_duration",
      primary_metric = "mean_absolute_error",
      aggregate_discrepancy = mean(
        volatility_duration$absolute_difference_mean_duration_days
      ),
      maximum_absolute_discrepancy = max(
        volatility_duration$absolute_difference_mean_duration_days
      ),
      components = nrow(volatility_duration),
      units = "common_observation_periods"
    ),
    data.frame(
      family = "finite_horizon_distribution",
      primary_metric = paste0("Gaussian_MMD_P", P),
      aggregate_discrepancy = block_mmd$mmd,
      maximum_absolute_discrepancy = NA_real_,
      components = nrow(observed_blocks) + nrow(generated_blocks),
      units = "kernel_distance"
    )
  )

  definitions <- data.frame(
    family = summary$family,
    definition = c(
      "Per-currency two-sample Kolmogorov--Smirnov distance between the observed empirical CDF and the equally weighted pool of all generated path values; summary is the mean across currencies.",
      sprintf(
        "Difference between each observed return ACF and the mean pathwise generated ACF at lags %s; summary is the root mean squared difference over currencies and lags.",
        paste(acf_lags, collapse = ", ")
      ),
      sprintf(
        "Difference between each observed squared-return ACF and the mean pathwise generated squared-return ACF at lags %s; summary is the root mean squared difference over currencies and lags.",
        paste(acf_lags, collapse = ", ")
      ),
      sprintf(
        "Difference between the observed Pearson correlation and the mean pathwise generated Pearson correlation; summary is the root mean squared difference over the %d unique series pairs.",
        choose(d, 2L)
      ),
      sprintf(
        "Pairwise probability that both returns lie below their own source-specific inverse-empirical-CDF %.3g%% marginal quantiles; summary is the root mean squared difference over the %d unique series pairs.",
        100 * tail_probability, choose(d, 2L)
      ),
      sprintf(
        "For each currency, form a trailing %d-observation root-mean-square return and mark values above that source's pooled inverse-empirical-CDF %.3g%% percentile; compare mean consecutive high-volatility run length in common-observation periods and average its absolute error across currencies.",
        volatility_window, 100 * volatility_probability
      ),
      sprintf(
        "Biased empirical Gaussian-kernel MMD between all observed P=%d blocks and equal numbers of deterministic or caller-supplied anchors per generated path.",
        P
      )
    ),
    inferential = FALSE,
    stringsAsFactors = FALSE
  )

  list(
    summary = fxdiag_add_identifiers(summary, sample_id, model_id),
    marginal = fxdiag_add_identifiers(marginal, sample_id, model_id),
    return_acf = fxdiag_add_identifiers(return_acf, sample_id, model_id),
    squared_return_acf =
      fxdiag_add_identifiers(squared_return_acf, sample_id, model_id),
    correlation = fxdiag_add_identifiers(correlation, sample_id, model_id),
    lower_tail_coexceedance =
      fxdiag_add_identifiers(lower_tail_coexceedance, sample_id, model_id),
    volatility_duration =
      fxdiag_add_identifiers(volatility_duration, sample_id, model_id),
    block_mmd = fxdiag_add_identifiers(block_mmd, sample_id, model_id),
    definitions = definitions,
    observed_correlation = observed_correlation,
    generated_correlation_mean = generated_correlation_mean,
    block_anchors = block_anchors,
    settings = list(
      P = P,
      acf_lags = acf_lags,
      tail_probability = tail_probability,
      tail_quantile_type = 1L,
      volatility_window = volatility_window,
      volatility_probability = volatility_probability,
      volatility_quantile_type = 1L,
      anchors_per_path = ncol(block_anchors),
      anchor_rule = anchor_rule,
      sigma_squared = sigma_squared,
      sigma_source = sigma_source,
      descriptive_not_inferential = TRUE
    )
  )
}

write_fx_economic_diagnostics <- function(
    diagnostics, output_dir, prefix = "economic_features", overwrite = FALSE) {
  required <- c(
    "summary", "marginal", "return_acf", "squared_return_acf",
    "correlation", "lower_tail_coexceedance", "volatility_duration",
    "block_mmd", "definitions"
  )
  if (!all(required %in% names(diagnostics))) {
    stop("diagnostics is missing a required output table.", call. = FALSE)
  }
  if (length(prefix) != 1L || is.na(prefix) ||
      !grepl("^[A-Za-z0-9_.-]+$", prefix)) {
    stop("prefix contains an unsafe character.", call. = FALSE)
  }
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  files <- setNames(
    file.path(output_dir, paste0(prefix, "_", required, ".csv")),
    required
  )
  if (!isTRUE(overwrite) && any(file.exists(files))) {
    stop("A diagnostic output already exists; use a fresh directory.", call. = FALSE)
  }
  temporary <- setNames(paste0(unname(files), ".tmp"), names(files))
  on.exit(unlink(temporary[file.exists(temporary)]), add = TRUE)
  for (name in required) {
    utils::write.csv(
      diagnostics[[name]], temporary[[name]],
      row.names = FALSE, na = ""
    )
  }
  for (name in required) {
    if (file.exists(files[[name]]) && isTRUE(overwrite)) unlink(files[[name]])
    if (!file.rename(temporary[[name]], files[[name]])) {
      stop("Could not publish a diagnostic CSV.", call. = FALSE)
    }
  }
  unname(files)
}
