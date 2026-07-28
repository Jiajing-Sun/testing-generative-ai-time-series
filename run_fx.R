#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(
  VECLIB_MAXIMUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1"
)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
analysis_dir <- dirname(script_path)
project_root <- analysis_dir
source(file.path(analysis_dir, "mmd_two_source.R"), local = TRUE)
source(file.path(analysis_dir, "fx_generators.R"), local = TRUE)
source(file.path(analysis_dir, "nnar_validation_helpers.R"), local = TRUE)
source(file.path(analysis_dir, "economic_diagnostics.R"), local = TRUE)

required_packages <- c("digest", "jsonlite", "nnet", "ranger")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

config_path <- file.path(analysis_dir, "config.json")
config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
cfg <- config$fx
ROOT_SEED <- as.integer(config$root_seed)
series <- as.character(cfg$series)

retrieval_dir <- file.path(project_root, "data", "processed")
training_path <- file.path(retrieval_dir, "training_returns_scaled.csv")
validation_path <- file.path(retrieval_dir, "validation_returns_scaled.csv")
scaler_path <- file.path(retrieval_dir, "training_scaler.json")
core_path <- file.path(retrieval_dir, "primary_test_returns.csv")
transport_path <- file.path(retrieval_dir, "later_comparison_returns.csv")
selection_dir <- Sys.getenv(
  "JTSA_NNAR_SELECTION_DIR",
  unset = file.path(
    analysis_dir, "reproduced_results", "nnar_selection"
  )
)
selection_grid_path <- file.path(analysis_dir, "nnar_validation_grid.json")
selection_registry_path <- file.path(
  selection_dir, "nnar_validation_registry.json"
)
selection_candidate_path <- file.path(
  selection_dir, "nnar_validation_candidate_summary.csv"
)
selection_bank_path <- file.path(
  selection_dir, "nnar_validation_bank_scores.csv"
)
selection_checkpoint_path <- file.path(selection_dir, "selected_nnar_model.rds")

output_dir <- Sys.getenv(
  "JTSA_FX_OUTPUT_DIR",
  unset = file.path(analysis_dir, "reproduced_results", "fx")
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
results_path <- file.path(output_dir, "fx_results.csv")
horizons_path <- file.path(output_dir, "fx_horizons.csv")
registry_path <- file.path(output_dir, "fx_registry.json")
diagnostic_names <- c(
  "summary", "marginal", "return_acf", "squared_return_acf",
  "correlation", "lower_tail_coexceedance", "volatility_duration",
  "block_mmd", "definitions"
)
diagnostic_paths <- setNames(
  file.path(output_dir, paste0("fx_diagnostics_", diagnostic_names, ".csv")),
  diagnostic_names
)
declared_outputs <- c(
  results_path, horizons_path, registry_path, unname(diagnostic_paths)
)
if (any(file.exists(c(declared_outputs, paste0(declared_outputs, ".tmp"))))) {
  stop("An FX output already exists. Use a separate output directory for a new run.", call. = FALSE)
}

read_split_matrix <- function(path, expected_role) {
  dat <- utils::read.csv(path, check.names = FALSE)
  required <- c("date", series, "calendar_gap_days", "role")
  if (!all(required %in% names(dat))) stop("H.10 split schema mismatch.", call. = FALSE)
  if (!identical(unique(dat$role), expected_role)) stop("H.10 split role mismatch.", call. = FALSE)
  x <- as.matrix(dat[, series, drop = FALSE])
  storage.mode(x) <- "double"
  if (anyNA(x) || any(!is.finite(x))) stop("H.10 split has a nonfinite value.", call. = FALSE)
  list(frame = dat, x = x)
}

verify_hash <- function(path) {
  digest::digest(file = path, algo = "sha256")
}

input_hashes <- list(
  training = verify_hash(training_path),
  validation = verify_hash(validation_path),
  scaler = verify_hash(scaler_path),
  core = verify_hash(core_path),
  transport = verify_hash(transport_path)
)

selection_files <- c(
  grid = selection_grid_path,
  registry = selection_registry_path,
  candidates = selection_candidate_path,
  bank_scores = selection_bank_path,
  checkpoint = selection_checkpoint_path
)
missing_selection_files <- selection_files[!file.exists(selection_files)]
if (length(missing_selection_files) > 0L) {
  stop(
    "Validation-only NNAR selection artifact is missing: ",
    paste(basename(missing_selection_files), collapse = ", "), ".",
    call. = FALSE
  )
}
selection_registry <- jsonlite::read_json(
  selection_registry_path, simplifyVector = TRUE
)
selection_candidates <- utils::read.csv(
  selection_candidate_path, stringsAsFactors = FALSE, check.names = FALSE
)
selection_bank_scores <- utils::read.csv(
  selection_bank_path, stringsAsFactors = FALSE, check.names = FALSE
)
selection_checkpoint <- readRDS(selection_checkpoint_path)
selection_hashes <- vapply(
  selection_files, digest::digest, character(1L), file = TRUE, algo = "sha256"
)
selected_rows <- selection_candidates[
  !is.na(selection_candidates$selected) & selection_candidates$selected,
  ,
  drop = FALSE
]
selection_artifacts <- selection_registry$artifacts
if (
  !identical(as.character(selection_registry$status), "PASS") ||
    !identical(as.character(selection_registry$mode), "full") ||
    as.integer(selection_registry$root_seed) != ROOT_SEED ||
    !isTRUE(selection_registry$isolation_audit$training_only_fit) ||
    !isTRUE(selection_registry$isolation_audit$validation_only_selection) ||
    !identical(selection_registry$isolation_audit$evaluation_period_read, FALSE) ||
    as.integer(selection_registry$configured_candidate_count) != 27L ||
    as.integer(selection_registry$executed_candidate_count) != 27L ||
    as.integer(selection_registry$configured_bank_count) != 5L ||
    as.integer(selection_registry$observed_bank_score_rows) != 135L ||
    nrow(selection_candidates) != 27L ||
    nrow(selection_bank_scores) != 135L ||
    nrow(selected_rows) != 1L ||
    !identical(
      as.character(selection_registry$selected_candidate_id),
      as.character(selected_rows$candidate_id)
    ) ||
    !identical(
      as.character(selection_checkpoint$candidate_id),
      as.character(selected_rows$candidate_id)
    ) ||
    !identical(
      as.character(selection_checkpoint$training_sha256),
      as.character(input_hashes$training)
    ) ||
    !identical(
      as.character(selection_checkpoint$validation_sha256),
      as.character(input_hashes$validation)
    ) ||
    !identical(
      as.character(selection_registry$grid_config_sha256),
      as.character(selection_hashes[["grid"]])
    ) ||
    !identical(
      as.character(selection_artifacts$candidate_summary$sha256),
      as.character(selection_hashes[["candidates"]])
    ) ||
    !identical(
      as.character(selection_artifacts$bank_scores$sha256),
      as.character(selection_hashes[["bank_scores"]])
    ) ||
    !identical(
      as.character(selection_artifacts$checkpoint$sha256),
      as.character(selection_hashes[["checkpoint"]])
    )
) {
  stop(
    "Validation-only NNAR selection artifacts do not close exactly.",
    call. = FALSE
  )
}
input_hashes$nnar_validation_grid <- selection_hashes[["grid"]]
input_hashes$nnar_validation_registry <- selection_hashes[["registry"]]
input_hashes$nnar_validation_candidates <- selection_hashes[["candidates"]]
input_hashes$nnar_validation_bank_scores <- selection_hashes[["bank_scores"]]
input_hashes$selected_nnar_checkpoint <- selection_hashes[["checkpoint"]]

training_split <- read_split_matrix(training_path, "training")
training <- training_split$x
if (!identical(nrow(training), as.integer(cfg$training_rows))) {
  stop("Training row count mismatch.", call. = FALSE)
}

P <- as.integer(cfg$maximum_horizon)
training_blocks <- make_blocks(training, P)
bandwidth_indices <- unique(as.integer(round(seq(
  1, nrow(training_blocks), length.out = as.integer(cfg$training_bandwidth_blocks)
))))
if (length(bandwidth_indices) != as.integer(cfg$training_bandwidth_blocks)) {
  stop("Training bandwidth grid did not produce exactly 512 blocks.", call. = FALSE)
}
bandwidth_distances <- stats::dist(training_blocks[bandwidth_indices, , drop = FALSE])
sigma <- stats::median(as.numeric(bandwidth_distances))
sigma_squared <- sigma^2
if (!is.finite(sigma_squared) || sigma_squared <= 0) {
  stop("Empirical kernel bandwidth is invalid.", call. = FALSE)
}

model_names <- as.character(cfg$models)
model_records <- setNames(vector("list", length(model_names)), model_names)
generated_banks <- setNames(vector("list", length(model_names)), model_names)

capture_model <- function(model_name, fit_expression, simulation_function) {
  warnings <- character()
  started <- Sys.time()
  value <- withCallingHandlers(
    tryCatch(
      {
        fitted <- fit_expression()
        simulated <- simulation_function(fitted)
        list(fitted = fitted, simulated = simulated)
      },
      error = function(e) structure(list(message = conditionMessage(e)), class = "model_error")
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
  if (inherits(value, "model_error")) {
    model_records[[model_name]] <<- list(
      model = model_name,
      status = "FAILED",
      error = value$message,
      warnings = unique(warnings),
      elapsed_seconds = elapsed
    )
    return(invisible(NULL))
  }
  paths <- value$simulated$paths
  expected_dim <- c(
    as.integer(cfg$generated_paths),
    max(as.integer(cfg$core_rows), as.integer(cfg$transport_rows)),
    length(series)
  )
  if (!identical(dim(paths), expected_dim) ||
      anyNA(paths) || any(!is.finite(paths)) ||
      any(abs(paths) > as.numeric(cfg$failure_absolute_scaled_value))) {
    model_records[[model_name]] <<- list(
      model = model_name,
      status = "FAILED",
      error = "Generated bank failed the declared shape/finite/range rule.",
      warnings = unique(warnings),
      elapsed_seconds = elapsed
    )
    return(invisible(NULL))
  }
  generated_banks[[model_name]] <<- paths
  path_seeds <- value$simulated$seeds %||%
    value$simulated$path_seeds %||% integer()
  model_records[[model_name]] <<- list(
    model = model_name,
    status = "SUCCESS",
    error = NULL,
    warnings = unique(warnings),
    elapsed_seconds = elapsed,
    fit_elapsed_seconds = value$fitted$elapsed_seconds,
    simulation_elapsed_seconds = value$simulated$elapsed_seconds,
    path_seeds = path_seeds,
    selected_lag = value$fitted$selected_lag %||% value$fitted$lag %||% NULL,
    lag_length = value$fitted$lag_length %||% value$fitted$lags %||% NULL,
    hidden_units = value$fitted$hidden_units %||% NULL,
    weight_decay = value$fitted$weight_decay %||% NULL,
    fitted_weights = value$fitted$fitted_weights %||%
      value$fitted$parameter_count %||% NULL,
    max_iterations = value$fitted$max_iterations %||% NULL,
    convergence_code = value$fitted$convergence_code %||% NULL,
    validation_selected_candidate = if (identical(model_name, "NNAR_RB")) {
      as.character(selection_registry$selected_candidate_id)
    } else {
      NULL
    }
  )
}

`%||%` <- function(x, y) if (is.null(x) || length(x) == 0L) y else x
retained_rows <- max(as.integer(cfg$core_rows), as.integer(cfg$transport_rows))

capture_model(
  "VAR_RB",
  fit_expression = function() fit_var_residual_bootstrap(training),
  simulation_function = function(fitted) simulate_var_residual_bootstrap(
    fitted,
    training = training,
    M = as.integer(cfg$generated_paths),
    retained = retained_rows,
    burn_in = as.integer(cfg$burn_in)
  )
)

capture_model(
  "RF_AR",
  fit_expression = function() fit_rf_ar_generator(training, series),
  simulation_function = function(fitted) simulate_rf_ar_generator(
    fitted,
    training = training,
    series = series,
    M = as.integer(cfg$generated_paths),
    retained = retained_rows,
    burn_in = as.integer(cfg$burn_in)
  )
)

capture_model(
  "NNAR_RB",
  fit_expression = function() selection_checkpoint$fitted_generator,
  simulation_function = function(fitted) simulate_nnar_validation_candidate(
    fitted,
    training = training,
    M = as.integer(cfg$generated_paths),
    retained = retained_rows,
    burn_in = as.integer(cfg$burn_in),
    failure_absolute_scaled_value =
      as.numeric(cfg$failure_absolute_scaled_value),
    common_seed_scope = "fx_final_validation_selected"
  )
)

successful_models <- model_names[vapply(model_records, function(x) identical(x$status, "SUCCESS"), logical(1L))]
if (length(successful_models) == 0L) {
  stop("No generator produced a valid path bank.", call. = FALSE)
}

# The same fitted generators are evaluated in the primary pre-2020 holdout
# and in the complete post-2020 regime-transport sample.
core_split <- read_split_matrix(core_path, "core_evaluation")
transport_split <- read_split_matrix(transport_path, "stress_transport")
if (!identical(nrow(core_split$x), as.integer(cfg$core_rows))) {
  stop("Core row count mismatch.", call. = FALSE)
}
if (!identical(nrow(transport_split$x), as.integer(cfg$transport_rows))) {
  stop("Transport row count mismatch.", call. = FALSE)
}

scaler <- jsonlite::read_json(scaler_path, simplifyVector = TRUE)
scale_split <- function(split) {
  values <- split$x
  for (j in seq_along(series)) {
    values[, j] <- (values[, j] - as.numeric(scaler[[series[j]]]$center)) /
      as.numeric(scaler[[series[j]]]$scale)
  }
  if (anyNA(values) || any(!is.finite(values))) {
    stop("Scaled evaluation matrix is invalid.", call. = FALSE)
  }
  list(frame = split$frame, x = values)
}

evaluation_samples <- list(
  CORE = scale_split(core_split),
  TRANSPORT = scale_split(transport_split)
)

M <- as.integer(cfg$generated_paths)
ell <- as.integer(cfg$anchors_per_path)
result_rows <- list()
horizon_rows <- list()
diagnostic_tables <- setNames(
  lapply(diagnostic_names, function(x) list()),
  diagnostic_names
)
diagnostic_definitions <- NULL

for (sample_id in names(evaluation_samples)) {
  sample <- evaluation_samples[[sample_id]]
  sample_rows <- nrow(sample$x)
  n <- sample_rows - P
  observed_full <- make_blocks(sample$x, P)
  anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
  for (m in seq_len(M)) {
    set.seed(seed_from_label(
      "fx", sample_id, "common", "anchors", sprintf("%03d", m)
    ))
    anchors[m, ] <- sample.int(n, ell, replace = FALSE) - 1L
  }

  for (model_name in model_names) {
    row_key <- paste(sample_id, model_name, sep = "|")
    record <- model_records[[model_name]]
    if (!identical(record$status, "SUCCESS")) {
      result_rows[[row_key]] <- data.frame(
        study_id = config$study_id,
        root_seed = ROOT_SEED,
        sample = sample_id,
        sample_role = unique(sample$frame$role),
        inferential = sample_id == "CORE",
        first_date = sample$frame$date[1L],
        last_date = tail(sample$frame$date, 1L),
        observed_rows = sample_rows,
        observed_blocks = n,
        generated_blocks = M * ell,
        model = model_name,
        status = "FAILED",
        mmd = NA_real_,
        statistic = NA_real_,
        p_value = NA_real_,
        reject_0_05 = NA,
        permutation_mmd = NA_real_,
        permutation_statistic = NA_real_,
        permutation_p_value = NA_real_,
        permutation_reject_0_05 = NA,
        elapsed_seconds = record$elapsed_seconds,
        error = record$error
      )
      next
    }

    model_paths <- generated_banks[[model_name]][
      , seq_len(sample_rows), , drop = FALSE
    ]
    generated <- make_generated_blocks(model_paths, P, anchors)
    audit_started <- Sys.time()
    primary <- mmd_two_source_test(
      observed_blocks = observed_full,
      generated_blocks = generated$blocks,
      path_ids = generated$path_ids,
      sigma_squared = sigma_squared,
      B = as.integer(cfg$bootstrap_draws),
      bandwidth = as.integer(cfg$observed_multiplier_bandwidth),
      seed_label = paste(
        "fx", sample_id, "primary", "common_bootstrap", sep = "|"
      ),
      include_generator_only = FALSE
    )

    permuted_paths <- model_paths
    for (m in seq_len(M)) {
      set.seed(seed_from_label(
        "fx", sample_id, model_name, "time_permutation", sprintf("%03d", m)
      ))
      order <- sample.int(sample_rows, sample_rows, replace = FALSE)
      permuted_paths[m, , ] <- model_paths[m, order, , drop = TRUE]
    }
    permuted <- make_generated_blocks(permuted_paths, P, anchors)
    negative <- mmd_two_source_test(
      observed_blocks = observed_full,
      generated_blocks = permuted$blocks,
      path_ids = permuted$path_ids,
      sigma_squared = sigma_squared,
      B = as.integer(cfg$bootstrap_draws),
      bandwidth = as.integer(cfg$observed_multiplier_bandwidth),
      seed_label = paste(
        "fx", sample_id, "permutation", "common_bootstrap", sep = "|"
      ),
      include_generator_only = FALSE
    )
    audit_elapsed <- as.numeric(difftime(Sys.time(), audit_started, units = "secs"))

    result_rows[[row_key]] <- data.frame(
      study_id = config$study_id,
      root_seed = ROOT_SEED,
      sample = sample_id,
      sample_role = unique(sample$frame$role),
      inferential = sample_id == "CORE",
      first_date = sample$frame$date[1L],
      last_date = tail(sample$frame$date, 1L),
      observed_rows = sample_rows,
      observed_blocks = n,
      generated_blocks = M * ell,
      model = model_name,
      status = "SUCCESS",
      mmd = primary$mmd,
      statistic = primary$statistic,
      p_value = primary$p_value,
      reject_0_05 = primary$reject_0_05,
      permutation_mmd = negative$mmd,
      permutation_statistic = negative$statistic,
      permutation_p_value = negative$p_value,
      permutation_reject_0_05 = negative$reject_0_05,
      elapsed_seconds = record$elapsed_seconds + audit_elapsed,
      error = ""
    )

    horizon_rows[[row_key]] <- do.call(rbind, lapply(c(0L, 1L, P), function(p) {
      distance <- mmd_distance_only(
        project_blocks(observed_full, length(series), P, p),
        project_blocks(generated$blocks, length(series), P, p),
        sigma_squared
      )
      data.frame(
        study_id = config$study_id,
        root_seed = ROOT_SEED,
        sample = sample_id,
        model = model_name,
        horizon = p,
        mmd = distance$mmd,
        mmd_squared = distance$mmd_squared,
        inferential = sample_id == "CORE" && p == P
      )
    }))

    diagnostics <- compute_fx_economic_diagnostics(
      observed = sample$x,
      generated_paths = model_paths,
      series = series,
      sigma_squared = sigma_squared,
      P = P,
      acf_lags = 1:5,
      tail_probability = 0.05,
      volatility_window = 20L,
      volatility_probability = 0.80,
      block_anchors = anchors,
      sample_id = sample_id,
      model_id = model_name
    )
    if (abs(diagnostics$block_mmd$mmd - primary$mmd) > 1e-12) {
      stop(
        "Economic-diagnostic P=5 MMD disagrees with the omnibus input.",
        call. = FALSE
      )
    }
    for (diagnostic_name in setdiff(diagnostic_names, "definitions")) {
      diagnostic_tables[[diagnostic_name]][[row_key]] <-
        diagnostics[[diagnostic_name]]
    }
    if (is.null(diagnostic_definitions)) {
      diagnostic_definitions <- diagnostics$definitions
    } else if (!identical(diagnostic_definitions, diagnostics$definitions)) {
      stop("Economic-diagnostic definitions changed across cells.", call. = FALSE)
    }
  }
}

results <- do.call(rbind, result_rows)
horizons <- if (length(horizon_rows) > 0L) do.call(rbind, horizon_rows) else data.frame()
diagnostic_outputs <- lapply(
  setdiff(diagnostic_names, "definitions"),
  function(name) {
    pieces <- diagnostic_tables[[name]]
    if (length(pieces) < 1L) data.frame() else do.call(rbind, pieces)
  }
)
names(diagnostic_outputs) <- setdiff(diagnostic_names, "definitions")
diagnostic_outputs$definitions <- diagnostic_definitions

tmp_results <- paste0(results_path, ".tmp")
tmp_horizons <- paste0(horizons_path, ".tmp")
tmp_registry <- paste0(registry_path, ".tmp")
tmp_diagnostics <- setNames(
  paste0(unname(diagnostic_paths), ".tmp"),
  names(diagnostic_paths)
)
utils::write.csv(results, tmp_results, row.names = FALSE)
utils::write.csv(horizons, tmp_horizons, row.names = FALSE)
for (diagnostic_name in names(diagnostic_outputs)) {
  utils::write.csv(
    diagnostic_outputs[[diagnostic_name]],
    tmp_diagnostics[[diagnostic_name]],
    row.names = FALSE,
    na = ""
  )
}

registry <- list(
  schema_version = "3.0",
  study_id = config$study_id,
  root_seed = ROOT_SEED,
  config_sha256 = digest::digest(file = config_path, algo = "sha256"),
  input_hashes = input_hashes,
  kernel = list(
    training_block_count = length(bandwidth_indices),
    sigma = sigma,
    sigma_squared = sigma_squared
  ),
  runtime = list(
    r_version = R.version.string,
    platform = R.version$platform,
    packages = as.list(setNames(
      vapply(required_packages, function(p) as.character(utils::packageVersion(p)), character(1L)),
      required_packages
    ))
  ),
  settings = cfg,
  nnar_validation_selection = list(
    registry_sha256 = selection_hashes[["registry"]],
    selected_candidate_id =
      as.character(selection_registry$selected_candidate_id),
    minimum_mean_candidate_id =
      as.character(selection_registry$minimum_mean_candidate_id),
    one_standard_error_threshold =
      as.numeric(selection_registry$one_standard_error_threshold),
    selected_candidate = selection_registry$selected_candidate,
    exact_checkpoint_reused = TRUE,
    evaluation_period_used_for_selection = FALSE
  ),
  economic_diagnostics = list(
    descriptive_not_inferential = TRUE,
    marginal = "per-currency empirical-CDF KS distance",
    return_acf_lags = as.list(1:5),
    squared_return_acf_lags = as.list(1:5),
    correlation = "RMSE across 15 contemporaneous currency pairs",
    lower_tail_probability = 0.05,
    lower_tail_thresholds = "source-specific inverse empirical CDF",
    volatility_window = 20L,
    volatility_threshold_probability = 0.80,
    block_horizon = P,
    common_block_anchors = TRUE
  ),
  models = model_records,
  artifacts = list(
    results = list(
      file = basename(results_path),
      sha256 = digest::digest(file = tmp_results, algo = "sha256")
    ),
    horizons = list(
      file = basename(horizons_path),
      sha256 = digest::digest(file = tmp_horizons, algo = "sha256")
    ),
    diagnostics = lapply(names(tmp_diagnostics), function(name) {
      list(
        name = name,
        file = basename(diagnostic_paths[[name]]),
        sha256 = digest::digest(
          file = tmp_diagnostics[[name]], algo = "sha256"
        )
      )
    })
  ),
  status = if (all(vapply(model_records, function(x) identical(x$status, "SUCCESS"), logical(1L)))) {
    "PASS"
  } else {
    "COMPLETED_WITH_MODEL_FAILURE"
  }
)
jsonlite::write_json(
  registry, tmp_registry, pretty = TRUE, auto_unbox = TRUE, null = "null", na = "null", digits = 16
)

file.rename(tmp_results, results_path)
file.rename(tmp_horizons, horizons_path)
for (diagnostic_name in names(tmp_diagnostics)) {
  if (!file.rename(
    tmp_diagnostics[[diagnostic_name]],
    diagnostic_paths[[diagnostic_name]]
  )) {
    stop(
      "Could not publish economic diagnostic: ", diagnostic_name, ".",
      call. = FALSE
    )
  }
}
file.rename(tmp_registry, registry_path)
message("FX application complete: ", registry$status)
