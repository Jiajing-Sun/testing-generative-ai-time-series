# General NNAR residual-bootstrap functions used by the validation-only
# hyperparameter selection.  They are separate from the fixed original FX
# implementation so that the published baseline remains unchanged.

nnar_validation_lagged_design <- function(x, lag_length) {
  x <- as.matrix(x)
  lag_length <- as.integer(lag_length)
  if (lag_length < 1L || nrow(x) <= lag_length) {
    stop("Invalid NNAR lag length.", call. = FALSE)
  }
  rows <- seq.int(lag_length + 1L, nrow(x))
  predictors <- do.call(cbind, lapply(seq_len(lag_length), function(j) {
    x[rows - j, , drop = FALSE]
  }))
  list(
    predictors = predictors,
    response = x[rows, , drop = FALSE],
    rows = rows
  )
}

fit_nnar_validation_candidate <- function(
    training,
    lag_length,
    hidden_units,
    weight_decay,
    max_iterations,
    relative_tolerance,
    initial_weight_range,
    fit_seed) {
  design <- nnar_validation_lagged_design(training, lag_length)
  started <- Sys.time()
  set.seed(as.integer(fit_seed))
  model <- nnet::nnet(
    x = design$predictors,
    y = design$response,
    size = as.integer(hidden_units),
    linout = TRUE,
    decay = as.numeric(weight_decay),
    maxit = as.integer(max_iterations),
    reltol = as.numeric(relative_tolerance),
    trace = FALSE,
    MaxNWts = 50000L,
    rang = as.numeric(initial_weight_range)
  )
  predictions <- as.matrix(stats::predict(
    model, design$predictors, type = "raw"
  ))
  if (!identical(dim(predictions), dim(design$response))) {
    stop("NNAR fitted-value matrix has the wrong shape.", call. = FALSE)
  }
  residuals <- design$response - predictions
  # A complete six-dimensional residual vector is resampled at each recursive
  # step, preserving contemporaneous cross-currency dependence.
  residuals <- sweep(residuals, 2L, colMeans(residuals), FUN = "-")
  if (anyNA(residuals) || any(!is.finite(residuals))) {
    stop("NNAR residual matrix is invalid.", call. = FALSE)
  }
  list(
    model = model,
    residuals = residuals,
    lag_length = as.integer(lag_length),
    hidden_units = as.integer(hidden_units),
    weight_decay = as.numeric(weight_decay),
    max_iterations = as.integer(max_iterations),
    relative_tolerance = as.numeric(relative_tolerance),
    initial_weight_range = as.numeric(initial_weight_range),
    fit_seed = as.integer(fit_seed),
    convergence_code = as.integer(model$convergence),
    fitted_weights = length(model$wts),
    training_rmse = sqrt(mean((design$response - predictions)^2)),
    elapsed_seconds = as.numeric(difftime(
      Sys.time(), started, units = "secs"
    ))
  )
}

simulate_nnar_validation_candidate <- function(
    fitted,
    training,
    M,
    retained,
    burn_in,
    failure_absolute_scaled_value,
    common_seed_scope = "nnar_validation_selection") {
  training <- as.matrix(training)
  M <- as.integer(M)
  retained <- as.integer(retained)
  burn_in <- as.integer(burn_in)
  lag_length <- as.integer(fitted$lag_length)
  d <- ncol(training)
  total <- retained + burn_in
  if (M < 1L || retained < 1L || burn_in < 0L) {
    stop("Invalid NNAR simulation dimensions.", call. = FALSE)
  }

  paths <- array(NA_real_, dim = c(M, retained, d))
  histories <- array(NA_real_, dim = c(M, lag_length, d))
  residual_indices <- matrix(NA_integer_, nrow = M, ncol = total)
  path_seeds <- integer(M)
  started <- Sys.time()

  # Common random numbers: the same uniforms are used for every candidate.
  # Mapping uniforms to candidate-specific support accommodates different lag
  # lengths and residual counts without accessing evaluation data.
  for (m in seq_len(M)) {
    path_seed <- seed_from_label(
      common_seed_scope, "common_path", sprintf("%03d", m)
    )
    path_seeds[m] <- path_seed
    set.seed(path_seed)
    uniforms <- stats::runif(total + 1L)
    n_initial <- nrow(training) - lag_length + 1L
    initial_start <- min(
      n_initial,
      floor(uniforms[1L] * n_initial) + 1L
    )
    histories[m, , ] <- training[
      initial_start:(initial_start + lag_length - 1L),
      ,
      drop = FALSE
    ]
    residual_indices[m, ] <- pmin(
      nrow(fitted$residuals),
      floor(uniforms[-1L] * nrow(fitted$residuals)) + 1L
    )
  }

  for (t in seq_len(total)) {
    feature_matrix <- do.call(cbind, lapply(seq_len(lag_length), function(j) {
      block <- histories[, lag_length - j + 1L, , drop = TRUE]
      if (d == 1L) block <- matrix(block, ncol = 1L)
      block
    }))
    conditional_mean <- as.matrix(stats::predict(
      fitted$model, feature_matrix, type = "raw"
    ))
    if (M == 1L) conditional_mean <- matrix(conditional_mean, nrow = 1L)
    next_values <- conditional_mean +
      fitted$residuals[residual_indices[, t], , drop = FALSE]
    if (anyNA(next_values) || any(!is.finite(next_values)) ||
        any(abs(next_values) > failure_absolute_scaled_value)) {
      stop(sprintf(
        "NNAR candidate failed the finite/range rule at recursive step %d.", t
      ), call. = FALSE)
    }
    if (lag_length > 1L) {
      histories[, seq_len(lag_length - 1L), ] <-
        histories[, 2:lag_length, , drop = FALSE]
    }
    histories[, lag_length, ] <- next_values
    if (t > burn_in) paths[, t - burn_in, ] <- next_values
  }

  list(
    paths = paths,
    path_seeds = path_seeds,
    elapsed_seconds = as.numeric(difftime(
      Sys.time(), started, units = "secs"
    ))
  )
}
