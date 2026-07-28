#!/usr/bin/env Rscript

# Validation-only model selection for the stochastic NNAR path generator.
#
# The script deliberately has no input path for either 2018+ evaluation
# sample.  It reads exactly two hash-pinned files: the 1990-2012 training
# split and the 2013-2017 validation split.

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

required_packages <- c("digest", "jsonlite", "nnet")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

source(file.path(analysis_dir, "mmd_two_source.R"), local = TRUE)
source(file.path(analysis_dir, "nnar_validation_helpers.R"), local = TRUE)

grid_path <- file.path(analysis_dir, "nnar_validation_grid.json")
grid_config <- jsonlite::read_json(grid_path, simplifyVector = TRUE)
ROOT_SEED <- as.integer(grid_config$root_seed)
series <- as.character(grid_config$series)

mode <- Sys.getenv("JTSA_NNAR_SELECTION_MODE", unset = "full")
if (!mode %in% c("full", "smoke")) {
  stop("JTSA_NNAR_SELECTION_MODE must be 'full' or 'smoke'.", call. = FALSE)
}
output_dir <- Sys.getenv(
  "JTSA_NNAR_SELECTION_OUTPUT_DIR",
  unset = file.path(
    analysis_dir, "reproduced_results", "nnar_selection"
  )
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
bank_score_path <- file.path(output_dir, "nnar_validation_bank_scores.csv")
candidate_path <- file.path(output_dir, "nnar_validation_candidate_summary.csv")
registry_path <- file.path(output_dir, "nnar_validation_registry.json")
checkpoint_path <- file.path(output_dir, "selected_nnar_model.rds")
declared_outputs <- c(
  bank_score_path, candidate_path, registry_path, checkpoint_path
)
if (any(file.exists(c(declared_outputs, paste0(declared_outputs, ".tmp"))))) {
  stop(
    "A validation-selection output already exists; choose a fresh output directory.",
    call. = FALSE
  )
}

started_at <- Sys.time()
normalize_development_input <- function(spec) {
  relative <- as.character(spec$path)
  normalized_relative <- gsub("\\\\", "/", relative)
  permitted <- c(
    "data/processed/training_returns_scaled.csv",
    "data/processed/validation_returns_scaled.csv"
  )
  if (!normalized_relative %in% permitted) {
    stop("Selection inputs must be the supplied training and validation files.",
         call. = FALSE)
  }
  path <- normalizePath(file.path(project_root, relative), mustWork = TRUE)
  observed_hash <- digest::digest(file = path, algo = "sha256")
  if (!identical(observed_hash, as.character(spec$sha256))) {
    stop("Hash mismatch for a validation-selection input.", call. = FALSE)
  }
  list(path = path, hash = observed_hash)
}

read_pinned_split <- function(spec) {
  input <- normalize_development_input(spec)
  dat <- utils::read.csv(input$path, check.names = FALSE)
  required <- c("date", series, "calendar_gap_days", "role")
  if (!identical(names(dat), required)) {
    stop("Development split schema mismatch.", call. = FALSE)
  }
  if (!identical(unique(dat$role), as.character(spec$role)) ||
      nrow(dat) != as.integer(spec$rows) ||
      dat$date[1L] != as.character(spec$first_date) ||
      tail(dat$date, 1L) != as.character(spec$last_date)) {
    stop("Development split role, size, or date boundary mismatch.", call. = FALSE)
  }
  x <- as.matrix(dat[, series, drop = FALSE])
  storage.mode(x) <- "double"
  if (anyNA(x) || any(!is.finite(x))) {
    stop("Development split contains a nonfinite value.", call. = FALSE)
  }
  list(
    frame = dat,
    x = x,
    path = as.character(spec$path),
    sha256 = input$hash
  )
}

training_split <- read_pinned_split(grid_config$inputs$training)
validation_split <- read_pinned_split(grid_config$inputs$validation)
training <- training_split$x
validation <- validation_split$x

score_cfg <- grid_config$validation_score
candidate_cfg <- grid_config$candidate_grid
P <- as.integer(score_cfg$maximum_horizon)
validation_rows_used <- nrow(validation)
M <- as.integer(score_cfg$generated_paths)
ell <- as.integer(score_cfg$anchors_per_path)
burn_in <- as.integer(score_cfg$burn_in)
bank_count <- as.integer(score_cfg$deterministic_banks)

candidate_grid <- expand.grid(
  lag_length = as.integer(candidate_cfg$lag_lengths),
  hidden_units = as.integer(candidate_cfg$hidden_units),
  weight_decay = as.numeric(candidate_cfg$weight_decay),
  KEEP.OUT.ATTRS = FALSE,
  stringsAsFactors = FALSE
)
candidate_grid <- candidate_grid[
  order(
    candidate_grid$lag_length,
    candidate_grid$hidden_units,
    candidate_grid$weight_decay
  ),
  ,
  drop = FALSE
]
candidate_grid$candidate_id <- sprintf(
  "L%02d_H%02d_D%s",
  candidate_grid$lag_length,
  candidate_grid$hidden_units,
  gsub("\\.", "p", format(
    candidate_grid$weight_decay, scientific = FALSE, trim = TRUE
  ))
)

if (mode == "smoke") {
  candidate_grid <- head(candidate_grid, 2L)
  validation_rows_used <- min(80L, nrow(validation))
  M <- 4L
  ell <- 2L
  burn_in <- 10L
  bank_count <- 2L
}
validation_used <- validation[seq_len(validation_rows_used), , drop = FALSE]

training_blocks <- make_blocks(training, P)
bandwidth_count <- as.integer(score_cfg$training_bandwidth_blocks)
bandwidth_indices <- unique(as.integer(round(seq(
  1, nrow(training_blocks), length.out = bandwidth_count
))))
if (length(bandwidth_indices) != bandwidth_count) {
  stop("Training bandwidth grid has the wrong size.", call. = FALSE)
}
sigma <- stats::median(as.numeric(stats::dist(
  training_blocks[bandwidth_indices, , drop = FALSE]
)))
sigma_squared <- sigma^2
if (!is.finite(sigma_squared) || sigma_squared <= 0) {
  stop("Validation-selection kernel bandwidth is invalid.", call. = FALSE)
}

observed_blocks <- make_blocks(validation_used, P)
n_validation_blocks <- nrow(observed_blocks)
if (ell > n_validation_blocks) {
  stop("Too many anchors for the validation sample.", call. = FALSE)
}
anchor_banks <- vector("list", bank_count)
for (bank in seq_len(bank_count)) {
  anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
  for (m in seq_len(M)) {
    set.seed(seed_from_label(
      "nnar_validation_selection",
      "bank",
      sprintf("%02d", bank),
      "common_anchor",
      sprintf("%03d", m)
    ))
    anchors[m, ] <- sample.int(
      n_validation_blocks, ell, replace = FALSE
    ) - 1L
  }
  anchor_banks[[bank]] <- anchors
}

bank_rows <- vector("list", nrow(candidate_grid) * bank_count)
summary_rows <- vector("list", nrow(candidate_grid))
eligible_fits <- list()
for (i in seq_len(nrow(candidate_grid))) {
  candidate <- candidate_grid[i, , drop = FALSE]
  candidate_id <- candidate$candidate_id
  fit_seed <- seed_from_label(
    "nnar_validation_selection", "fit", candidate_id
  )
  warnings <- character()
  candidate_started <- Sys.time()
  fit_result <- withCallingHandlers(
    tryCatch(
      {
        fitted <- fit_nnar_validation_candidate(
          training = training,
          lag_length = candidate$lag_length,
          hidden_units = candidate$hidden_units,
          weight_decay = candidate$weight_decay,
          max_iterations = as.integer(candidate_cfg$max_iterations),
          relative_tolerance = as.numeric(candidate_cfg$relative_tolerance),
          initial_weight_range = as.numeric(candidate_cfg$initial_weight_range),
          fit_seed = fit_seed
        )
        if (fitted$convergence_code != 0L) {
          stop(sprintf(
            "nnet did not converge (code %d).", fitted$convergence_code
          ), call. = FALSE)
        }
        list(
          status = "SUCCESS",
          error = "",
          fitted = fitted
        )
      },
      error = function(e) list(
        status = "FAILED",
        error = conditionMessage(e)
      )
    ),
    warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  elapsed <- as.numeric(difftime(
    Sys.time(), candidate_started, units = "secs"
  ))
  candidate_bank_rows <- vector("list", bank_count)
  if (identical(fit_result$status, "SUCCESS")) {
    for (bank in seq_len(bank_count)) {
      bank_started <- Sys.time()
      bank_seed_scope <- paste(
        "nnar_validation_selection",
        "bank",
        sprintf("%02d", bank),
        sep = "|"
      )
      bank_result <- tryCatch(
        {
          simulated <- simulate_nnar_validation_candidate(
            fitted = fit_result$fitted,
            training = training,
            M = M,
            retained = validation_rows_used,
            burn_in = burn_in,
            failure_absolute_scaled_value = as.numeric(
              score_cfg$failure_absolute_scaled_value
            ),
            common_seed_scope = bank_seed_scope
          )
          score_started <- Sys.time()
          generated <- make_generated_blocks(
            simulated$paths, P, anchor_banks[[bank]]
          )
          score <- mmd_distance_only(
            observed_blocks, generated$blocks, sigma_squared
          )
          score_seconds <- as.numeric(difftime(
            Sys.time(), score_started, units = "secs"
          ))
          list(
            status = "SUCCESS",
            error = "",
            simulated = simulated,
            score = score,
            score_seconds = score_seconds
          )
        },
        error = function(e) list(
          status = "FAILED",
          error = conditionMessage(e)
        )
      )
      bank_elapsed <- as.numeric(difftime(
        Sys.time(), bank_started, units = "secs"
      ))
      candidate_bank_rows[[bank]] <- data.frame(
        candidate_id = candidate_id,
        bank = bank,
        bank_seed_namespace = bank_seed_scope,
        validation_rows = validation_rows_used,
        validation_blocks = n_validation_blocks,
        generated_paths = M,
        anchors_per_path = ell,
        generated_blocks = M * ell,
        sigma_squared = sigma_squared,
        validation_mmd = if (bank_result$status == "SUCCESS") {
          bank_result$score$mmd
        } else {
          NA_real_
        },
        validation_mmd_squared = if (bank_result$status == "SUCCESS") {
          bank_result$score$mmd_squared
        } else {
          NA_real_
        },
        simulation_seconds = if (bank_result$status == "SUCCESS") {
          bank_result$simulated$elapsed_seconds
        } else {
          NA_real_
        },
        score_seconds = if (bank_result$status == "SUCCESS") {
          bank_result$score_seconds
        } else {
          NA_real_
        },
        elapsed_seconds = bank_elapsed,
        status = bank_result$status,
        error = bank_result$error
      )
    }
    candidate_bank_scores <- do.call(rbind, candidate_bank_rows)
    all_banks_valid <- all(
      candidate_bank_scores$status == "SUCCESS" &
        is.finite(candidate_bank_scores$validation_mmd_squared)
    )
    if (all_banks_valid) {
      eligible_fits[[candidate_id]] <- fit_result$fitted
    }
    mean_mmd_squared <- if (all_banks_valid) {
      mean(candidate_bank_scores$validation_mmd_squared)
    } else {
      NA_real_
    }
    se_mmd_squared <- if (all_banks_valid) {
      stats::sd(candidate_bank_scores$validation_mmd_squared) /
        sqrt(bank_count)
    } else {
      NA_real_
    }
    summary_rows[[i]] <- data.frame(
      candidate_id = candidate_id,
      lag_length = as.integer(candidate$lag_length),
      hidden_units = as.integer(candidate$hidden_units),
      weight_decay = as.numeric(candidate$weight_decay),
      max_iterations = as.integer(candidate_cfg$max_iterations),
      relative_tolerance = as.numeric(candidate_cfg$relative_tolerance),
      fit_seed = fit_seed,
      convergence_code = fit_result$fitted$convergence_code,
      fitted_weights = fit_result$fitted$fitted_weights,
      training_rmse = fit_result$fitted$training_rmse,
      deterministic_banks = bank_count,
      successful_banks = sum(candidate_bank_scores$status == "SUCCESS"),
      validation_rows = validation_rows_used,
      validation_blocks = n_validation_blocks,
      generated_paths = M,
      anchors_per_path = ell,
      generated_blocks = M * ell,
      sigma_squared = sigma_squared,
      mean_validation_mmd_squared = mean_mmd_squared,
      se_validation_mmd_squared = se_mmd_squared,
      sqrt_mean_validation_mmd_squared = sqrt(mean_mmd_squared),
      fit_seconds = fit_result$fitted$elapsed_seconds,
      bank_seconds = sum(candidate_bank_scores$elapsed_seconds),
      elapsed_seconds = elapsed +
        sum(candidate_bank_scores$elapsed_seconds),
      status = if (all_banks_valid) "SUCCESS" else "FAILED_BANK",
      within_one_se = FALSE,
      selected = FALSE,
      warnings = paste(unique(warnings), collapse = " | "),
      error = if (all_banks_valid) {
        ""
      } else {
        paste(
          unique(candidate_bank_scores$error[
            candidate_bank_scores$status != "SUCCESS"
          ]),
          collapse = " | "
        )
      }
    )
  } else {
    for (bank in seq_len(bank_count)) {
      candidate_bank_rows[[bank]] <- data.frame(
        candidate_id = candidate_id,
        bank = bank,
        bank_seed_namespace = paste(
          "nnar_validation_selection",
          "bank",
          sprintf("%02d", bank),
          sep = "|"
        ),
        validation_rows = validation_rows_used,
        validation_blocks = n_validation_blocks,
        generated_paths = M,
        anchors_per_path = ell,
        generated_blocks = M * ell,
        sigma_squared = sigma_squared,
        validation_mmd = NA_real_,
        validation_mmd_squared = NA_real_,
        simulation_seconds = NA_real_,
        score_seconds = NA_real_,
        elapsed_seconds = 0,
        status = "FAILED_FIT",
        error = fit_result$error
      )
    }
    summary_rows[[i]] <- data.frame(
      candidate_id = candidate_id,
      lag_length = as.integer(candidate$lag_length),
      hidden_units = as.integer(candidate$hidden_units),
      weight_decay = as.numeric(candidate$weight_decay),
      max_iterations = as.integer(candidate_cfg$max_iterations),
      relative_tolerance = as.numeric(candidate_cfg$relative_tolerance),
      fit_seed = fit_seed,
      convergence_code = NA_integer_,
      fitted_weights = NA_integer_,
      training_rmse = NA_real_,
      deterministic_banks = bank_count,
      successful_banks = 0L,
      validation_rows = validation_rows_used,
      validation_blocks = n_validation_blocks,
      generated_paths = M,
      anchors_per_path = ell,
      generated_blocks = M * ell,
      sigma_squared = sigma_squared,
      mean_validation_mmd_squared = NA_real_,
      se_validation_mmd_squared = NA_real_,
      sqrt_mean_validation_mmd_squared = NA_real_,
      fit_seconds = NA_real_,
      bank_seconds = 0,
      elapsed_seconds = elapsed,
      status = "FAILED",
      within_one_se = FALSE,
      selected = FALSE,
      warnings = paste(unique(warnings), collapse = " | "),
      error = fit_result$error
    )
  }
  row_start <- (i - 1L) * bank_count + 1L
  bank_rows[row_start:(row_start + bank_count - 1L)] <- candidate_bank_rows
  message(sprintf(
    "[%d/%d] %s: %s (%.2f seconds)",
    i,
    nrow(candidate_grid),
    candidate_id,
    summary_rows[[i]]$status,
    summary_rows[[i]]$elapsed_seconds
  ))
}

bank_scores <- do.call(rbind, bank_rows)
candidates <- do.call(rbind, summary_rows)
eligible <- which(
  candidates$status == "SUCCESS" &
    is.finite(candidates$mean_validation_mmd_squared) &
    is.finite(candidates$se_validation_mmd_squared)
)
selected_id <- NULL
selected_fit <- NULL
one_se_threshold <- NULL
minimum_mean_candidate_id <- NULL
if (length(eligible) > 0L) {
  minimum_index <- eligible[order(
    candidates$mean_validation_mmd_squared[eligible],
    candidates$candidate_id[eligible]
  )[1L]]
  minimum_mean_candidate_id <- candidates$candidate_id[minimum_index]
  one_se_threshold <-
    candidates$mean_validation_mmd_squared[minimum_index] +
    candidates$se_validation_mmd_squared[minimum_index]
  within <- eligible[
    candidates$mean_validation_mmd_squared[eligible] <=
      one_se_threshold
  ]
  candidates$within_one_se[within] <- TRUE
  winner <- within[order(
    candidates$fitted_weights[within],
    -candidates$weight_decay[within],
    candidates$lag_length[within],
    candidates$hidden_units[within],
    candidates$candidate_id[within]
  )[1L]]
  candidates$selected[winner] <- TRUE
  selected_id <- candidates$candidate_id[winner]
  selected_fit <- eligible_fits[[selected_id]]
}

bank_score_tmp <- paste0(bank_score_path, ".tmp")
candidate_tmp <- paste0(candidate_path, ".tmp")
registry_tmp <- paste0(registry_path, ".tmp")
checkpoint_tmp <- paste0(checkpoint_path, ".tmp")
utils::write.csv(bank_scores, bank_score_tmp, row.names = FALSE)
utils::write.csv(candidates, candidate_tmp, row.names = FALSE)

checkpoint_sha256 <- NULL
if (!is.null(selected_fit)) {
  selected_row <- candidates[candidates$selected, , drop = FALSE]
  checkpoint <- list(
    schema_version = "1.0",
    study_id = grid_config$study_id,
    mode = mode,
    candidate_id = selected_id,
    series = series,
    training_sha256 = training_split$sha256,
    validation_sha256 = validation_split$sha256,
    fit_protocol = list(
      training_only = TRUE,
      lag_length = selected_row$lag_length,
      hidden_units = selected_row$hidden_units,
      weight_decay = selected_row$weight_decay,
      max_iterations = selected_row$max_iterations,
      relative_tolerance = selected_row$relative_tolerance,
      fit_seed = selected_row$fit_seed
    ),
    validation_score = list(
      maximum_horizon = P,
      deterministic_banks = bank_count,
      mean_mmd_squared = selected_row$mean_validation_mmd_squared,
      se_mmd_squared = selected_row$se_validation_mmd_squared,
      sqrt_mean_mmd_squared =
        selected_row$sqrt_mean_validation_mmd_squared,
      sigma_squared = sigma_squared,
      validation_rows = validation_rows_used,
      validation_blocks = n_validation_blocks,
      generated_paths = M,
      anchors_per_path = ell
    ),
    fitted_generator = selected_fit
  )
  saveRDS(checkpoint, checkpoint_tmp, version = 3L)
  checkpoint_sha256 <- digest::digest(
    file = checkpoint_tmp, algo = "sha256"
  )
}

registry <- list(
  schema_version = "1.0",
  study_id = grid_config$study_id,
  status = if (is.null(selected_id)) "NO_ELIGIBLE_CANDIDATE" else "PASS",
  mode = mode,
  root_seed = ROOT_SEED,
  started_utc = format(started_at, tz = "UTC", usetz = TRUE),
  completed_utc = format(Sys.time(), tz = "UTC", usetz = TRUE),
  elapsed_seconds = as.numeric(difftime(
    Sys.time(), started_at, units = "secs"
  )),
  isolation_audit = list(
    training_only_fit = TRUE,
    validation_only_selection = TRUE,
    evaluation_period_read = FALSE,
    input_count = 2L
  ),
  inputs = list(
    training = list(
      path = training_split$path,
      sha256 = training_split$sha256,
      rows = nrow(training_split$x),
      first_date = training_split$frame$date[1L],
      last_date = tail(training_split$frame$date, 1L)
    ),
    validation = list(
      path = validation_split$path,
      sha256 = validation_split$sha256,
      rows = nrow(validation_split$x),
      first_date = validation_split$frame$date[1L],
      last_date = tail(validation_split$frame$date, 1L)
    )
  ),
  grid_config_sha256 = digest::digest(
    file = grid_path, algo = "sha256"
  ),
  configured_candidate_count = prod(c(
    length(candidate_cfg$lag_lengths),
    length(candidate_cfg$hidden_units),
    length(candidate_cfg$weight_decay)
  )),
  executed_candidate_count = nrow(candidates),
  successful_candidate_count = length(eligible),
  configured_bank_count = as.integer(score_cfg$deterministic_banks),
  executed_bank_count_per_candidate = bank_count,
  expected_bank_score_rows = nrow(candidates) * bank_count,
  observed_bank_score_rows = nrow(bank_scores),
  score = list(
    maximum_horizon = P,
    sigma = sigma,
    sigma_squared = sigma_squared,
    validation_rows_used = validation_rows_used,
    validation_blocks = n_validation_blocks,
    generated_paths = M,
    anchors_per_path = ell,
    generated_blocks = M * ell,
    burn_in = burn_in,
    deterministic_banks = bank_count,
    common_random_numbers_within_bank = TRUE,
    disjoint_bank_namespaces = TRUE
  ),
  selection_rule = grid_config$selection_rule,
  minimum_mean_candidate_id = minimum_mean_candidate_id,
  one_standard_error_threshold = one_se_threshold,
  selected_candidate_id = selected_id,
  selected_candidate = if (is.null(selected_id)) NULL else {
    as.list(candidates[candidates$selected, , drop = FALSE])
  },
  runtime = list(
    r_version = R.version.string,
    platform = R.version$platform,
    packages = as.list(setNames(
      vapply(required_packages, function(p) {
        as.character(utils::packageVersion(p))
      }, character(1L)),
      required_packages
    ))
  ),
  artifacts = list(
    bank_scores = list(
      file = basename(bank_score_path),
      sha256 = digest::digest(file = bank_score_tmp, algo = "sha256")
    ),
    candidate_summary = list(
      file = basename(candidate_path),
      sha256 = digest::digest(file = candidate_tmp, algo = "sha256")
    ),
    checkpoint = if (is.null(checkpoint_sha256)) NULL else list(
      file = basename(checkpoint_path),
      sha256 = checkpoint_sha256
    )
  )
)
jsonlite::write_json(
  registry,
  registry_tmp,
  pretty = TRUE,
  auto_unbox = TRUE,
  null = "null",
  na = "null",
  digits = 16
)

if (!file.rename(bank_score_tmp, bank_score_path)) {
  stop("Could not publish validation bank scores.", call. = FALSE)
}
if (!file.rename(candidate_tmp, candidate_path)) {
  stop("Could not publish candidate table.", call. = FALSE)
}
if (!is.null(selected_fit) &&
    !file.rename(checkpoint_tmp, checkpoint_path)) {
  stop("Could not publish selected checkpoint.", call. = FALSE)
}
if (!file.rename(registry_tmp, registry_path)) {
  stop("Could not publish validation-selection registry.", call. = FALSE)
}

message("Validation-only NNAR selection complete: ", registry$status)
if (!is.null(selected_id)) message("Selected candidate: ", selected_id)
