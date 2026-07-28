# Three fixed generator implementations for the FX application.

var_design <- function(x, p) {
  x <- as.matrix(x)
  rows <- seq.int(p + 1L, nrow(x))
  lag_blocks <- lapply(seq_len(p), function(j) x[rows - j, , drop = FALSE])
  list(
    response = x[rows, , drop = FALSE],
    predictors = cbind(`(Intercept)` = 1, do.call(cbind, lag_blocks)),
    rows = rows
  )
}

fit_var_residual_bootstrap <- function(training, candidate_lags = c(1L, 2L, 5L)) {
  started <- Sys.time()
  fits <- lapply(candidate_lags, function(p) {
    design <- var_design(training, p)
    coefficients <- qr.coef(qr(design$predictors, LAPACK = TRUE), design$response)
    if (anyNA(coefficients)) stop(sprintf("VAR(%d) OLS failed.", p), call. = FALSE)
    residuals <- design$response - design$predictors %*% coefficients
    n_eff <- nrow(residuals)
    sigma_mle <- crossprod(residuals) / n_eff
    logdet <- as.numeric(determinant(sigma_mle, logarithm = TRUE)$modulus)
    if (!is.finite(logdet)) stop(sprintf("VAR(%d) covariance is singular.", p), call. = FALSE)
    parameter_count <- ncol(training) * ncol(design$predictors)
    list(
      lag = as.integer(p),
      coefficients = coefficients,
      residuals = residuals,
      bic = n_eff * logdet + log(n_eff) * parameter_count
    )
  })
  bic <- vapply(fits, function(x) x$bic, numeric(1L))
  selected <- fits[[order(bic, candidate_lags)[1L]]]
  selected$bic_table <- data.frame(
    lag = as.integer(candidate_lags),
    bic = bic
  )
  selected$elapsed_seconds <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  selected
}

simulate_var_residual_bootstrap <- function(
    fitted, training, M, retained, burn_in, seed_scope = "fx") {
  p <- fitted$lag
  d <- ncol(training)
  total <- retained + burn_in
  paths <- array(NA_real_, dim = c(M, retained, d))
  seeds <- integer(M)
  started <- Sys.time()
  for (m in seq_len(M)) {
    seed <- seed_from_label(seed_scope, "VAR_RB", "path", sprintf("%03d", m))
    seeds[m] <- seed
    set.seed(seed)
    initial_start <- sample.int(nrow(training) - p + 1L, 1L)
    history <- training[initial_start:(initial_start + p - 1L), , drop = FALSE]
    residual_indices <- sample.int(nrow(fitted$residuals), total, replace = TRUE)
    for (t in seq_len(total)) {
      lag_values <- unlist(lapply(seq_len(p), function(j) {
        history[nrow(history) - j + 1L, ]
      }), use.names = FALSE)
      conditional_mean <- as.numeric(c(1, lag_values) %*% fitted$coefficients)
      next_value <- conditional_mean + fitted$residuals[residual_indices[t], ]
      if (any(!is.finite(next_value)) || any(abs(next_value) > 50)) {
        stop(sprintf("VAR residual-bootstrap path %d failed at step %d.", m, t), call. = FALSE)
      }
      history <- rbind(history, next_value)
      if (nrow(history) > p) history <- tail(history, p)
      if (t > burn_in) paths[m, t - burn_in, ] <- next_value
    }
  }
  list(
    paths = paths,
    seeds = seeds,
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
  )
}

lagged_design <- function(x, lags = 5L) {
  x <- as.matrix(x)
  rows <- seq.int(lags + 1L, nrow(x))
  pieces <- lapply(seq_len(lags), function(j) {
    block <- x[rows - j, , drop = FALSE]
    colnames(block) <- paste0(colnames(x), "_L", j)
    block
  })
  list(
    predictors = as.data.frame(do.call(cbind, pieces), check.names = FALSE),
    response = x[rows, , drop = FALSE],
    rows = rows
  )
}

fit_rf_ar_generator <- function(training, series, seed_scope = "fx") {
  design <- lagged_design(training, lags = 5L)
  models <- vector("list", length(series))
  predictions <- matrix(NA_real_, nrow = nrow(design$response), ncol = length(series))
  started <- Sys.time()
  for (j in seq_along(series)) {
    fit_data <- design$predictors
    fit_data$.response <- design$response[, j]
    models[[j]] <- ranger::ranger(
      .response ~ .,
      data = fit_data,
      num.trees = 500L,
      mtry = 5L,
      min.node.size = 5L,
      replace = TRUE,
      sample.fraction = 0.632,
      seed = seed_from_label(seed_scope, "RF_AR", "fit", series[j]),
      num.threads = 1L,
      write.forest = TRUE
    )
    predictions[, j] <- predict(
      models[[j]], data = design$predictors, num.threads = 1L
    )$predictions
  }
  residuals <- design$response - predictions
  if (anyNA(residuals) || any(!is.finite(residuals))) {
    stop("RF-AR residual matrix is invalid.", call. = FALSE)
  }
  list(
    models = models,
    residuals = residuals,
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
  )
}

simulate_rf_ar_generator <- function(
    fitted, training, series, M, retained, burn_in, seed_scope = "fx") {
  d <- length(series)
  total <- retained + burn_in
  paths <- array(NA_real_, dim = c(M, retained, d))
  seeds <- integer(M)
  histories <- array(NA_real_, dim = c(M, 5L, d))
  residual_indices <- matrix(NA_integer_, nrow = M, ncol = total)
  started <- Sys.time()
  for (m in seq_len(M)) {
    seed <- seed_from_label(seed_scope, "RF_AR", "path", sprintf("%03d", m))
    seeds[m] <- seed
    set.seed(seed)
    initial_start <- sample.int(nrow(training) - 5L + 1L, 1L)
    histories[m, , ] <- training[initial_start:(initial_start + 4L), , drop = FALSE]
    residual_indices[m, ] <- sample.int(nrow(fitted$residuals), total, replace = TRUE)
  }

  for (t in seq_len(total)) {
    feature_matrix <- do.call(cbind, lapply(seq_len(5L), function(j) {
      block <- histories[, 6L - j, , drop = TRUE]
      if (d == 1L) block <- matrix(block, ncol = 1L)
      colnames(block) <- paste0(series, "_L", j)
      block
    }))
    features <- as.data.frame(feature_matrix, check.names = FALSE)
    mean_prediction <- vapply(seq_along(series), function(j) {
      as.numeric(predict(
        fitted$models[[j]], data = features, num.threads = 1L
      )$predictions)
    }, numeric(M))
    if (M == 1L) mean_prediction <- matrix(mean_prediction, nrow = 1L)
    next_values <- mean_prediction +
      fitted$residuals[residual_indices[, t], , drop = FALSE]
    if (any(!is.finite(next_values)) || any(abs(next_values) > 50)) {
      stop(sprintf("RF-AR bank failed the finite/range rule at step %d.", t), call. = FALSE)
    }
    histories[, 1:4, ] <- histories[, 2:5, , drop = FALSE]
    histories[, 5L, ] <- next_values
    if (t > burn_in) paths[, t - burn_in, ] <- next_values
  }
  list(
    paths = paths,
    seeds = seeds,
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
  )
}

# Legacy direct-fit helper retained for implementation tests. Reported NNAR--RB
# results instead use the validation-selected fitted model loaded by run_fx.R.
fit_nnar_residual_bootstrap <- function(
    training, series, lags = 5L, hidden_units = 8L, weight_decay = 0.1,
    max_iterations = 1000L, relative_tolerance = 1e-7,
    seed_scope = "fx") {
  lags <- as.integer(lags)
  hidden_units <- as.integer(hidden_units)
  if (length(lags) != 1L || is.na(lags) || lags < 1L) {
    stop("NNAR-RB lag length must be a positive integer.", call. = FALSE)
  }
  if (length(hidden_units) != 1L || is.na(hidden_units) || hidden_units < 1L) {
    stop("NNAR-RB hidden-unit count must be a positive integer.", call. = FALSE)
  }
  design <- lagged_design(training, lags = lags)
  predictors <- as.matrix(design$predictors)
  response <- as.matrix(design$response)
  parameter_count <- (ncol(predictors) + 1L) * hidden_units +
    (hidden_units + 1L) * ncol(response)
  started <- Sys.time()
  set.seed(seed_from_label(seed_scope, "NNAR_RB", "fit"))
  model <- nnet::nnet(
    x = predictors,
    y = response,
    size = hidden_units,
    linout = TRUE,
    decay = as.numeric(weight_decay),
    maxit = as.integer(max_iterations),
    reltol = as.numeric(relative_tolerance),
    trace = FALSE,
    MaxNWts = 10000L,
    rang = 0.05
  )
  predictions <- as.matrix(stats::predict(model, predictors, type = "raw"))
  if (!identical(dim(predictions), dim(response))) {
    stop("NNAR-RB fitted-value matrix has the wrong shape.", call. = FALSE)
  }
  residuals <- response - predictions
  residuals <- sweep(residuals, 2L, colMeans(residuals), FUN = "-")
  if (anyNA(residuals) || any(!is.finite(residuals))) {
    stop("NNAR-RB residual matrix is invalid.", call. = FALSE)
  }
  list(
    model = model,
    residuals = residuals,
    lags = lags,
    hidden_units = hidden_units,
    weight_decay = as.numeric(weight_decay),
    parameter_count = as.integer(parameter_count),
    max_iterations = as.integer(max_iterations),
    relative_tolerance = as.numeric(relative_tolerance),
    convergence_code = as.integer(model$convergence),
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
  )
}

simulate_nnar_residual_bootstrap <- function(
    fitted, training, series, M, retained, burn_in, seed_scope = "fx") {
  d <- length(series)
  lags <- if (is.null(fitted$lags)) 5L else as.integer(fitted$lags)
  total <- retained + burn_in
  paths <- array(NA_real_, dim = c(M, retained, d))
  seeds <- integer(M)
  histories <- array(NA_real_, dim = c(M, lags, d))
  residual_indices <- matrix(NA_integer_, nrow = M, ncol = total)
  started <- Sys.time()

  for (m in seq_len(M)) {
    seed <- seed_from_label(seed_scope, "NNAR_RB", "path", sprintf("%03d", m))
    seeds[m] <- seed
    set.seed(seed)
    initial_start <- sample.int(nrow(training) - lags + 1L, 1L)
    histories[m, , ] <-
      training[initial_start:(initial_start + lags - 1L), , drop = FALSE]
    residual_indices[m, ] <- sample.int(nrow(fitted$residuals), total, replace = TRUE)
  }

  for (t in seq_len(total)) {
    feature_matrix <- do.call(cbind, lapply(seq_len(lags), function(j) {
      block <- histories[, lags + 1L - j, , drop = TRUE]
      if (d == 1L) block <- matrix(block, ncol = 1L)
      block
    }))
    mean_prediction <- as.matrix(stats::predict(
      fitted$model, feature_matrix, type = "raw"
    ))
    if (M == 1L) mean_prediction <- matrix(mean_prediction, nrow = 1L)
    next_values <- mean_prediction +
      fitted$residuals[residual_indices[, t], , drop = FALSE]
    if (any(!is.finite(next_values)) || any(abs(next_values) > 50)) {
      stop(sprintf(
        "NNAR-RB bank failed the finite/range rule at step %d.", t
      ), call. = FALSE)
    }
    if (lags > 1L) {
      histories[, seq_len(lags - 1L), ] <-
        histories[, 2:lags, , drop = FALSE]
    }
    histories[, lags, ] <- next_values
    if (t > burn_in) paths[, t - burn_in, ] <- next_values
  }

  list(
    paths = paths,
    seeds = seeds,
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
  )
}
