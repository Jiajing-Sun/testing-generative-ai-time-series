#!/usr/bin/env Rscript

# Deterministic, restartable extensions to the canonical Monte Carlo study.
#
# This program writes only to results/simulation_extensions by default.  It
# never edits results/monte_carlo.  The latter is a hash-locked reference used
# for tolerance-tight checks of all N2 proposed-test results and the phi_g=0.35 power
# surface anchor.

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

required_packages <- c("digest", "jsonlite", "parallel")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "),
       call. = FALSE)
}

config_path <- file.path(analysis_dir, "simulation_extensions_config.json")
config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
extension_config_sha256 <- digest::digest(file = config_path, algo = "sha256")

ROOT_SEED <- as.integer(config$root_seed)
analysis_dir_normalized <- normalizePath(analysis_dir, mustWork = TRUE)
mmd_record_early <- config$canonical_inputs$mmd_implementation
if (
  !is.list(mmd_record_early) ||
    !all(c("file", "sha256") %in% names(mmd_record_early))
) {
  stop("The canonical MMD input record is incomplete.", call. = FALSE)
}
mmd_relative_early <- as.character(mmd_record_early$file)
if (
  length(mmd_relative_early) != 1L || !nzchar(mmd_relative_early) ||
    grepl("^/", mmd_relative_early) ||
    any(strsplit(mmd_relative_early, "/", fixed = TRUE)[[1L]] == "..")
) {
  stop("The canonical MMD path must stay within the package directory.",
       call. = FALSE)
}
mmd_path <- normalizePath(
  file.path(analysis_dir_normalized, mmd_relative_early),
  mustWork = TRUE
)
if (!startsWith(
  mmd_path, paste0(analysis_dir_normalized, .Platform$file.sep)
)) {
  stop("The canonical MMD path escaped the package directory.", call. = FALSE)
}
canonical_mmd_sha256 <- digest::digest(
  file = mmd_path, algo = "sha256"
)
if (
  !identical(
    canonical_mmd_sha256, as.character(mmd_record_early$sha256)
  )
) {
  stop("Canonical input SHA-256 mismatch for mmd_implementation.",
       call. = FALSE)
}
helper_path <- normalizePath(
  file.path(analysis_dir_normalized, "simulation_extension_helpers.R"),
  mustWork = TRUE
)
extension_runner_sha256 <- digest::digest(
  file = script_path, algo = "sha256"
)
extension_helpers_sha256 <- digest::digest(
  file = helper_path, algo = "sha256"
)
source(mmd_path, local = TRUE)
source(helper_path, local = TRUE)

require_fields <- function(value, fields, context) {
  if (!is.list(value)) {
    stop(context, " must be a JSON object.", call. = FALSE)
  }
  missing <- setdiff(fields, names(value))
  if (length(missing) > 0L) {
    stop(context, " is missing: ", paste(missing, collapse = ", "), ".",
         call. = FALSE)
  }
  invisible(TRUE)
}

require_fields(
  config,
  c(
    "schema_version", "study_id", "root_seed", "replications_per_cell",
    "workers", "checkpoint_batch_size", "common_settings",
    "canonical_inputs", "n2_calibration", "power_surface", "outputs"
  ),
  "Extension configuration"
)
if (
  !identical(as.character(config$schema_version), "1.0") ||
    !identical(as.character(config$study_id),
               "JTSA_MC_CALIBRATION_AND_POWER_SURFACE_EXTENSION") ||
    ROOT_SEED != 20260725L
) {
  stop("Extension study identity or root seed has been altered.", call. = FALSE)
}

configured_replications <- extension_integer_scalar(
  config$replications_per_cell, "replications_per_cell"
)
if (configured_replications != 2000L) {
  stop("The configured extension replication count must remain 2,000.",
       call. = FALSE)
}
replications <- extension_integer_scalar(
  Sys.getenv(
    "JTSA_SIM_EXTENSION_REPLICATIONS",
    unset = as.character(configured_replications)
  ),
  "JTSA_SIM_EXTENSION_REPLICATIONS"
)
if (replications > configured_replications) {
  stop(
    "JTSA_SIM_EXTENSION_REPLICATIONS cannot exceed the configured count.",
    call. = FALSE
  )
}
workers <- extension_integer_scalar(
  Sys.getenv(
    "JTSA_SIM_EXTENSION_WORKERS",
    unset = as.character(config$workers)
  ),
  "JTSA_SIM_EXTENSION_WORKERS"
)
detected_cores <- parallel::detectCores(logical = FALSE)
if (is.na(detected_cores) || detected_cores < 1L) detected_cores <- 1L
workers <- min(workers, detected_cores, replications)
batch_size <- extension_integer_scalar(
  Sys.getenv(
    "JTSA_SIM_EXTENSION_BATCH_SIZE",
    unset = as.character(config$checkpoint_batch_size)
  ),
  "JTSA_SIM_EXTENSION_BATCH_SIZE"
)
output_dir <- Sys.getenv(
  "JTSA_SIM_EXTENSION_OUTPUT_DIR",
  unset = file.path(
    analysis_dir, "reproduced_results", "simulation_extensions"
  )
)
if (!nzchar(output_dir)) {
  stop("JTSA_SIM_EXTENSION_OUTPUT_DIR cannot be empty.", call. = FALSE)
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

common <- config$common_settings
require_fields(
  common,
  c(
    "dimension", "maximum_horizon", "anchors_per_path", "bootstrap_draws",
    "observed_multiplier_bandwidth", "gaussian_kernel_sigma_squared", "alpha"
  ),
  "common_settings"
)
dimension <- extension_integer_scalar(common$dimension, "dimension")
P <- extension_integer_scalar(
  common$maximum_horizon, "maximum_horizon", minimum = 0L
)
ell <- extension_integer_scalar(common$anchors_per_path, "anchors_per_path")
B <- extension_integer_scalar(common$bootstrap_draws, "bootstrap_draws")
bandwidth <- extension_integer_scalar(
  common$observed_multiplier_bandwidth, "observed_multiplier_bandwidth"
)
sigma_squared <- extension_numeric_scalar(
  common$gaussian_kernel_sigma_squared,
  "gaussian_kernel_sigma_squared",
  lower = .Machine$double.eps
)
alpha <- extension_numeric_scalar(
  common$alpha, "alpha", lower = .Machine$double.eps,
  upper = 1 - .Machine$double.eps
)
if (
  dimension != 1L || P != 5L || ell != 5L || B != 999L ||
    bandwidth != 12L || abs(sigma_squared - 10.696241254894243) > 1e-12 ||
    abs(alpha - 0.05) > 1e-15
) {
  stop("The common extension test settings have been altered.", call. = FALSE)
}

canonical_records <- config$canonical_inputs
require_fields(
  canonical_records,
  c("study_config", "mmd_implementation", "simulation_replications"),
  "canonical_inputs"
)
canonical_paths <- list()
for (name in names(canonical_records)) {
  record <- canonical_records[[name]]
  require_fields(record, c("file", "sha256"),
                 paste0("canonical_inputs.", name))
  relative <- as.character(record$file)
  if (
    length(relative) != 1L || !nzchar(relative) ||
      grepl("^/", relative) || any(strsplit(relative, "/", fixed = TRUE)[[1L]] == "..")
  ) {
    stop("Canonical input paths must stay within the package directory.",
         call. = FALSE)
  }
  path <- file.path(analysis_dir, relative)
  if (!file.exists(path)) {
    stop("Missing canonical input: ", path, ".", call. = FALSE)
  }
  observed_hash <- extension_sha256_file(path)
  if (!identical(observed_hash, as.character(record$sha256))) {
    stop("Canonical input SHA-256 mismatch for ", name, ".", call. = FALSE)
  }
  canonical_paths[[name]] <- path
}
if (!identical(normalizePath(mmd_path), normalizePath(canonical_paths$mmd_implementation))) {
  stop("The sourced MMD implementation is not the hash-locked input.",
       call. = FALSE)
}

canonical_config <- jsonlite::read_json(
  canonical_paths$study_config, simplifyVector = TRUE
)
canonical_mc <- canonical_config$monte_carlo
if (
  as.integer(canonical_config$root_seed) != ROOT_SEED ||
    as.integer(canonical_mc$dimension) != dimension ||
    as.integer(canonical_mc$maximum_horizon) != P ||
    as.integer(canonical_mc$anchors_per_path) != ell ||
    as.integer(canonical_mc$bootstrap_draws) != B ||
    as.integer(canonical_mc$observed_multiplier_bandwidth) != bandwidth ||
    abs(as.numeric(canonical_mc$gaussian_kernel_sigma_squared) -
        sigma_squared) > 1e-12 ||
    abs(as.numeric(canonical_mc$alpha) - alpha) > 1e-15 ||
    as.integer(canonical_mc$replications_per_cell) != configured_replications
) {
  stop("Extension settings disagree with the hash-locked canonical study.",
       call. = FALSE)
}

n2_cfg <- config$n2_calibration
require_fields(
  n2_cfg,
  c(
    "design_id", "seed_design_id", "sample_size_cells",
    "calibration_methods", "canonical_match_tolerance"
  ),
  "n2_calibration"
)
n2_methods <- as.character(n2_cfg$calibration_methods)
n2_match_tolerance <- extension_numeric_scalar(
  n2_cfg$canonical_match_tolerance,
  "n2_calibration.canonical_match_tolerance",
  lower = 0
)
if (
  !identical(as.character(n2_cfg$design_id), "N2") ||
    !identical(as.character(n2_cfg$seed_design_id), "N2") ||
    !identical(n2_methods, c("two_source", "generator_only")) ||
    n2_match_tolerance != 1e-12
) {
  stop("The N2 calibration specification has been altered.", call. = FALSE)
}
n2_cells <- as.data.frame(n2_cfg$sample_size_cells, stringsAsFactors = FALSE)
cell_columns <- c("Te", "n", "generated_paths", "generated_blocks")
if (!identical(names(n2_cells), cell_columns)) {
  stop("N2 sample-size cells have the wrong schema.", call. = FALSE)
}
for (column in cell_columns) {
  values <- suppressWarnings(as.numeric(n2_cells[[column]]))
  if (
    anyNA(values) || any(!is.finite(values)) ||
      any(values != as.integer(values))
  ) {
    stop("N2 sample-size cells contain a noninteger.", call. = FALSE)
  }
  n2_cells[[column]] <- as.integer(values)
}
n2_cells <- n2_cells[order(n2_cells$Te), , drop = FALSE]
rownames(n2_cells) <- NULL
expected_n2_cells <- data.frame(
  Te = c(250L, 500L, 1000L),
  n = c(245L, 495L, 995L),
  generated_paths = c(49L, 99L, 199L),
  generated_blocks = c(245L, 495L, 995L)
)
if (!identical(n2_cells, expected_n2_cells)) {
  stop("The N2 extension cells have been altered.", call. = FALSE)
}

power_cfg <- config$power_surface
require_fields(
  power_cfg,
  c(
    "design_id", "seed_design_id", "Te", "n", "generated_paths",
    "generated_blocks", "observed_phi", "generated_phi",
    "canonical_anchor_generated_phi", "canonical_match_tolerance",
    "common_random_numbers"
  ),
  "power_surface"
)
power_Te <- extension_integer_scalar(power_cfg$Te, "power_surface.Te")
power_n <- extension_integer_scalar(power_cfg$n, "power_surface.n")
power_M <- extension_integer_scalar(
  power_cfg$generated_paths, "power_surface.generated_paths"
)
power_N <- extension_integer_scalar(
  power_cfg$generated_blocks, "power_surface.generated_blocks"
)
observed_phi <- extension_numeric_scalar(
  power_cfg$observed_phi, "power_surface.observed_phi", lower = -1, upper = 1
)
generated_phis <- as.numeric(power_cfg$generated_phi)
anchor_phi <- extension_numeric_scalar(
  power_cfg$canonical_anchor_generated_phi,
  "power_surface.canonical_anchor_generated_phi",
  lower = -1, upper = 1
)
power_match_tolerance <- extension_numeric_scalar(
  power_cfg$canonical_match_tolerance,
  "power_surface.canonical_match_tolerance",
  lower = 0
)
expected_crn <- c(
  "observed_standard_normal_draws",
  "generated_standard_normal_draws",
  "generated_block_anchors",
  "observed_multiplier_draws",
  "generated_multiplier_draws"
)
if (
  !identical(as.character(power_cfg$design_id), "AR1_POWER_SURFACE") ||
    !identical(as.character(power_cfg$seed_design_id), "A1") ||
    power_Te != 1000L || power_n != 995L || power_M != 199L ||
    power_N != 995L || abs(observed_phi - 0.60) > 1e-15 ||
    !identical(generated_phis, c(0.00, 0.35, 0.50)) ||
    abs(anchor_phi - 0.35) > 1e-15 ||
    power_match_tolerance != 1e-12 ||
    !identical(as.character(power_cfg$common_random_numbers), expected_crn) ||
    power_n != power_Te - P || power_N != power_M * ell
) {
  stop("The AR(1) power-surface specification has been altered.",
       call. = FALSE)
}

output_names <- unlist(config$outputs, use.names = TRUE)
required_output_names <- c(
  "n2_replications", "n2_summary", "power_replications", "power_summary",
  "registry", "n2_latex_fragment", "power_latex_fragment", "latex_registry"
)
if (
  !identical(names(output_names), required_output_names) ||
    any(!nzchar(output_names)) ||
    any(basename(output_names) != output_names) ||
    anyDuplicated(output_names)
) {
  stop("Extension output names must be unique plain filenames.",
       call. = FALSE)
}
n2_rows_path <- file.path(output_dir, output_names[["n2_replications"]])
n2_summary_path <- file.path(output_dir, output_names[["n2_summary"]])
power_rows_path <- file.path(output_dir, output_names[["power_replications"]])
power_summary_path <- file.path(output_dir, output_names[["power_summary"]])
registry_path <- file.path(output_dir, output_names[["registry"]])

reference_columns <- c(
  "study_id", "root_seed", "config_sha256", "design", "Te", "n",
  "generated_paths", "generated_blocks", "maximum_horizon",
  "anchors_per_path", "bootstrap_draws", "bandwidth", "sigma_squared",
  "alpha", "replication", "status", "reject_0_05", "p_value", "mmd",
  "statistic", "elapsed_seconds", "error"
)
canonical_rows <- utils::read.csv(
  canonical_paths$simulation_replications,
  stringsAsFactors = FALSE,
  check.names = FALSE,
  colClasses = c(
    study_id = "character", config_sha256 = "character",
    design = "character", status = "character", error = "character"
  )
)
extension_assert_columns(
  canonical_rows, reference_columns, "Canonical simulation replications"
)
canonical_config_sha256 <- extension_sha256_file(canonical_paths$study_config)
canonical_replications_sha256 <- extension_sha256_file(
  canonical_paths$simulation_replications
)
canonical_expected_keys <- expand.grid(
  design = c("N2", "A1"),
  Te = c(250L, 500L, 1000L),
  replication = seq_len(configured_replications),
  stringsAsFactors = FALSE
)
canonical_key <- function(frame) {
  paste(
    as.character(frame$design),
    sprintf("Te%04d", as.integer(frame$Te)),
    sprintf("rep%05d", as.integer(frame$replication)),
    sep = ":"
  )
}
canonical_keys <- canonical_key(canonical_rows)
expected_canonical_keys <- canonical_key(canonical_expected_keys)
if (
  nrow(canonical_rows) != length(expected_canonical_keys) ||
    anyDuplicated(canonical_keys) ||
    !setequal(canonical_keys, expected_canonical_keys) ||
    any(canonical_rows$study_id != as.character(canonical_mc$study_id)) ||
    any(as.integer(canonical_rows$root_seed) != ROOT_SEED) ||
    any(canonical_rows$config_sha256 != canonical_config_sha256) ||
    any(canonical_rows$status != "valid") ||
    any(as.integer(canonical_rows$maximum_horizon) != P) ||
    any(as.integer(canonical_rows$anchors_per_path) != ell) ||
    any(as.integer(canonical_rows$bootstrap_draws) != B) ||
    any(as.integer(canonical_rows$bandwidth) != bandwidth) ||
    any(abs(as.numeric(canonical_rows$sigma_squared) - sigma_squared) > 1e-12) ||
    any(abs(as.numeric(canonical_rows$alpha) - alpha) > 1e-15)
) {
  stop("Canonical simulation replications failed closure validation.",
       call. = FALSE)
}
canonical_index <- setNames(seq_len(nrow(canonical_rows)), canonical_keys)
reference_row <- function(design, Te, replication) {
  key <- canonical_key(data.frame(
    design = design, Te = Te, replication = replication,
    stringsAsFactors = FALSE
  ))
  index <- unname(canonical_index[[key]])
  if (length(index) != 1L || is.na(index)) {
    stop("Canonical reference row is missing.", call. = FALSE)
  }
  canonical_rows[index, , drop = FALSE]
}

reference_mismatch <- function(message) {
  condition <- structure(
    list(message = message, call = NULL),
    class = c("extension_reference_mismatch", "error", "condition")
  )
  stop(condition)
}

stop_on_parallel_errors <- function(values, context) {
  failed <- vapply(values, inherits, logical(1L), what = "try-error")
  if (any(failed)) {
    messages <- unique(vapply(
      values[failed],
      function(value) {
        condition <- attr(value, "condition")
        if (inherits(condition, "condition")) {
          conditionMessage(condition)
        } else {
          as.character(value)[1L]
        }
      },
      character(1L)
    ))
    stop(
      context, " worker failure: ", paste(messages, collapse = " | "),
      call. = FALSE
    )
  }
  invisible(TRUE)
}

n2_columns <- c(
  "study_id", "root_seed", "extension_config_sha256",
  "canonical_mmd_sha256", "extension_runner_sha256",
  "extension_helpers_sha256",
  "canonical_config_sha256", "canonical_replications_sha256",
  "design", "Te", "n", "generated_paths", "generated_blocks",
  "maximum_horizon", "anchors_per_path", "bootstrap_draws", "bandwidth",
  "sigma_squared", "alpha", "replication", "status",
  "proposed_reject_0_05", "proposed_p_value",
  "naive_generator_only_reject_0_05", "naive_generator_only_p_value",
  "mmd", "statistic", "canonical_proposed_match", "elapsed_seconds", "error"
)

n2_task_key <- function(frame) {
  Te_values <- extension_integer_vector(
    frame$Te, "N2 checkpoint Te", minimum = 1L
  )
  replication_values <- extension_integer_vector(
    frame$replication, "N2 checkpoint replication", minimum = 1L
  )
  paste(
    sprintf("Te%04d", Te_values),
    sprintf("rep%05d", replication_values),
    sep = ":"
  )
}
n2_task_pieces <- lapply(seq_len(nrow(n2_cells)), function(i) {
  cell <- n2_cells[i, , drop = FALSE]
  cbind(
    cell[rep(1L, replications), , drop = FALSE],
    replication = seq_len(replications)
  )
})
n2_tasks <- do.call(rbind, n2_task_pieces)
n2_tasks <- n2_tasks[
  order(n2_tasks$Te, n2_tasks$replication), , drop = FALSE
]
rownames(n2_tasks) <- NULL
n2_all_keys <- n2_task_key(n2_tasks)

read_n2_checkpoint <- function(path) {
  utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = c(
      study_id = "character", extension_config_sha256 = "character",
      canonical_mmd_sha256 = "character",
      extension_runner_sha256 = "character",
      extension_helpers_sha256 = "character",
      canonical_config_sha256 = "character",
      canonical_replications_sha256 = "character", design = "character",
      status = "character", error = "character"
    )
  )
}

validate_n2_rows <- function(rows, require_complete = FALSE) {
  extension_assert_columns(rows, n2_columns, "N2 calibration checkpoint")
  if (nrow(rows) < 1L) {
    if (require_complete) stop("N2 calibration checkpoint is empty.",
                               call. = FALSE)
    return(invisible(TRUE))
  }
  root_seed_values <- extension_integer_vector(
    rows$root_seed, "N2 checkpoint root_seed", minimum = 0L
  )
  Te_values <- extension_integer_vector(
    rows$Te, "N2 checkpoint Te", minimum = 1L
  )
  n_values <- extension_integer_vector(
    rows$n, "N2 checkpoint n", minimum = 1L
  )
  generated_path_values <- extension_integer_vector(
    rows$generated_paths, "N2 checkpoint generated_paths", minimum = 1L
  )
  generated_block_values <- extension_integer_vector(
    rows$generated_blocks, "N2 checkpoint generated_blocks", minimum = 1L
  )
  horizon_values <- extension_integer_vector(
    rows$maximum_horizon, "N2 checkpoint maximum_horizon", minimum = 0L
  )
  anchor_values <- extension_integer_vector(
    rows$anchors_per_path, "N2 checkpoint anchors_per_path", minimum = 1L
  )
  bootstrap_values <- extension_integer_vector(
    rows$bootstrap_draws, "N2 checkpoint bootstrap_draws", minimum = 1L
  )
  bandwidth_values <- extension_integer_vector(
    rows$bandwidth, "N2 checkpoint bandwidth", minimum = 1L
  )
  replication_values <- extension_integer_vector(
    rows$replication, "N2 checkpoint replication",
    minimum = 1L, maximum = replications
  )
  keys <- n2_task_key(rows)
  if (
    anyDuplicated(keys) || any(!keys %in% n2_all_keys) ||
      any(rows$study_id != as.character(config$study_id)) ||
      any(root_seed_values != ROOT_SEED) ||
      any(rows$extension_config_sha256 != extension_config_sha256) ||
      any(rows$canonical_mmd_sha256 != canonical_mmd_sha256) ||
      any(rows$extension_runner_sha256 != extension_runner_sha256) ||
      any(rows$extension_helpers_sha256 != extension_helpers_sha256) ||
      any(rows$canonical_config_sha256 != canonical_config_sha256) ||
      any(rows$canonical_replications_sha256 !=
          canonical_replications_sha256) ||
      any(rows$design != "N2")
  ) {
    stop("N2 calibration checkpoint identity is invalid.", call. = FALSE)
  }
  cell_index <- match(Te_values, n2_cells$Te)
  if (anyNA(cell_index)) {
    stop("N2 calibration checkpoint has an unknown cell.", call. = FALSE)
  }
  expected <- n2_cells[cell_index, , drop = FALSE]
  if (
    any(n_values != expected$n) ||
      any(generated_path_values != expected$generated_paths) ||
      any(generated_block_values != expected$generated_blocks) ||
      any(horizon_values != P) ||
      any(anchor_values != ell) ||
      any(bootstrap_values != B) ||
      any(bandwidth_values != bandwidth) ||
      any(abs(as.numeric(rows$sigma_squared) - sigma_squared) > 1e-12) ||
      any(abs(as.numeric(rows$alpha) - alpha) > 1e-15) ||
      any(replication_values < 1L) ||
      any(replication_values > replications) ||
      anyNA(rows$status) ||
      any(!rows$status %in% c("valid", "abstain")) ||
      anyNA(rows$elapsed_seconds) ||
      any(!is.finite(as.numeric(rows$elapsed_seconds))) ||
      any(as.numeric(rows$elapsed_seconds) < 0)
  ) {
    stop("N2 calibration checkpoint settings or status are invalid.",
         call. = FALSE)
  }

  valid <- rows$status == "valid"
  if (any(valid)) {
    p_proposed <- as.numeric(rows$proposed_p_value[valid])
    p_naive <- as.numeric(rows$naive_generator_only_p_value[valid])
    proposed_reject <- as.logical(rows$proposed_reject_0_05[valid])
    naive_reject <- as.logical(
      rows$naive_generator_only_reject_0_05[valid]
    )
    mmd <- as.numeric(rows$mmd[valid])
    statistic <- as.numeric(rows$statistic[valid])
    if (
      anyNA(p_proposed) || anyNA(p_naive) ||
        any(!is.finite(p_proposed)) || any(!is.finite(p_naive)) ||
        any(p_proposed < 1 / (B + 1L) - 1e-12) ||
        any(p_proposed > 1 + 1e-12) ||
        any(p_naive < 1 / (B + 1L) - 1e-12) ||
        any(p_naive > 1 + 1e-12) ||
        any(abs(p_proposed * (B + 1L) -
                round(p_proposed * (B + 1L))) > 1e-8) ||
        any(abs(p_naive * (B + 1L) -
                round(p_naive * (B + 1L))) > 1e-8) ||
        anyNA(proposed_reject) || anyNA(naive_reject) ||
        any(proposed_reject != (p_proposed <= alpha)) ||
        any(naive_reject != (p_naive <= alpha)) ||
        anyNA(mmd) || any(!is.finite(mmd)) || any(mmd < 0) ||
        anyNA(statistic) || any(!is.finite(statistic)) ||
        any(statistic < 0) ||
        anyNA(rows$canonical_proposed_match[valid]) ||
        any(!as.logical(rows$canonical_proposed_match[valid])) ||
        any(nzchar(rows$error[valid]))
    ) {
      stop("N2 calibration checkpoint has an invalid completed result.",
           call. = FALSE)
    }
    valid_rows <- rows[valid, , drop = FALSE]
    ref_indices <- unname(canonical_index[canonical_key(data.frame(
      design = rep("N2", nrow(valid_rows)),
      Te = Te_values[valid],
      replication = replication_values[valid],
      stringsAsFactors = FALSE
    ))])
    refs <- canonical_rows[ref_indices, , drop = FALSE]
    if (
      !extension_close_vector(
        valid_rows$proposed_p_value, refs$p_value,
        tolerance = n2_match_tolerance
      ) ||
        !extension_close_vector(
          valid_rows$mmd, refs$mmd, tolerance = n2_match_tolerance
        ) ||
        !extension_close_vector(
          valid_rows$statistic, refs$statistic,
          tolerance = n2_match_tolerance
        )
    ) {
      stop("N2 checkpoint does not match canonical rows within tolerance.",
           call. = FALSE)
    }
  }
  abstain <- !valid
  result_fields <- c(
    "proposed_reject_0_05", "proposed_p_value",
    "naive_generator_only_reject_0_05",
    "naive_generator_only_p_value", "mmd", "statistic",
    "canonical_proposed_match"
  )
  if (any(abstain)) {
    if (
      any(vapply(
        result_fields,
        function(field) any(!is.na(rows[[field]][abstain])),
        logical(1L)
      )) ||
        anyNA(rows$error[abstain]) ||
        any(!nzchar(rows$error[abstain]))
    ) {
      stop("N2 calibration checkpoint has an invalid abstention.",
           call. = FALSE)
    }
  }
  if (
    require_complete &&
      (nrow(rows) != nrow(n2_tasks) || !setequal(keys, n2_all_keys))
  ) {
    stop("N2 calibration checkpoint is incomplete.", call. = FALSE)
  }
  invisible(TRUE)
}

run_n2_task <- function(task) {
  Te <- as.integer(task$Te)
  n <- as.integer(task$n)
  M <- as.integer(task$generated_paths)
  N <- as.integer(task$generated_blocks)
  replication <- as.integer(task$replication)
  started <- proc.time()[["elapsed"]]
  fixed <- list(
    study_id = as.character(config$study_id),
    root_seed = ROOT_SEED,
    extension_config_sha256 = extension_config_sha256,
    canonical_mmd_sha256 = canonical_mmd_sha256,
    extension_runner_sha256 = extension_runner_sha256,
    extension_helpers_sha256 = extension_helpers_sha256,
    canonical_config_sha256 = canonical_config_sha256,
    canonical_replications_sha256 = canonical_replications_sha256,
    design = "N2",
    Te = Te,
    n = n,
    generated_paths = M,
    generated_blocks = N,
    maximum_horizon = P,
    anchors_per_path = ell,
    bootstrap_draws = B,
    bandwidth = bandwidth,
    sigma_squared = sigma_squared,
    alpha = alpha,
    replication = replication
  )
  tryCatch({
    bank <- extension_original_n2_bank(Te, P, M, ell, replication)
    generated <- make_generated_blocks(bank$paths, P, bank$anchors)
    if (
      nrow(generated$blocks) != N ||
        length(generated$path_ids) != N
    ) {
      stop("N2 generated block count is inconsistent.", call. = FALSE)
    }
    test <- mmd_two_source_test(
      observed_blocks = make_blocks(bank$observed, P),
      generated_blocks = generated$blocks,
      path_ids = generated$path_ids,
      sigma_squared = sigma_squared,
      B = B,
      bandwidth = bandwidth,
      seed_label = paste(bank$label, "bootstrap", sep = "|"),
      include_generator_only = TRUE
    )
    reference <- reference_row("N2", Te, replication)
    canonical_match <- extension_close_triple(
      test, reference, tolerance = n2_match_tolerance
    )
    if (!canonical_match) {
      reference_mismatch(sprintf(
        paste0(
          "N2 Te=%d replication=%d did not reproduce the canonical row ",
          "within tolerance."
        ),
        Te, replication
      ))
    }
    do.call(data.frame, c(
      fixed,
      list(
        status = "valid",
        proposed_reject_0_05 = test$p_value <= alpha,
        proposed_p_value = test$p_value,
        naive_generator_only_reject_0_05 =
          test$generator_only$p_value <= alpha,
        naive_generator_only_p_value = test$generator_only$p_value,
        mmd = test$mmd,
        statistic = test$statistic,
        canonical_proposed_match = canonical_match,
        elapsed_seconds = proc.time()[["elapsed"]] - started,
        error = ""
      )
    ))
  }, error = function(e) {
    if (inherits(e, "extension_reference_mismatch")) stop(e)
    do.call(data.frame, c(
      fixed,
      list(
        status = "abstain",
        proposed_reject_0_05 = NA,
        proposed_p_value = NA_real_,
        naive_generator_only_reject_0_05 = NA,
        naive_generator_only_p_value = NA_real_,
        mmd = NA_real_,
        statistic = NA_real_,
        canonical_proposed_match = NA,
        elapsed_seconds = proc.time()[["elapsed"]] - started,
        error = conditionMessage(e)
      )
    ))
  })
}

n2_existing <- NULL
if (file.exists(n2_rows_path)) {
  n2_existing <- read_n2_checkpoint(n2_rows_path)
  validate_n2_rows(n2_existing, require_complete = FALSE)
}
n2_done <- if (is.null(n2_existing)) character() else n2_task_key(n2_existing)
n2_pending <- n2_tasks[!n2_all_keys %in% n2_done, , drop = FALSE]

run_started <- Sys.time()
if (nrow(n2_pending) > 0L) {
  batches <- split(
    seq_len(nrow(n2_pending)),
    ceiling(seq_len(nrow(n2_pending)) / batch_size)
  )
  for (indices in batches) {
    batch <- n2_pending[indices, , drop = FALSE]
    task_list <- lapply(
      seq_len(nrow(batch)), function(i) batch[i, , drop = FALSE]
    )
    if (.Platform$OS.type == "unix" && workers > 1L) {
      values <- parallel::mclapply(
        task_list, run_n2_task, mc.cores = workers, mc.preschedule = TRUE
      )
    } else {
      values <- lapply(task_list, run_n2_task)
    }
    stop_on_parallel_errors(values, "N2 calibration")
    n2_existing <- rbind(n2_existing, do.call(rbind, values))
    n2_existing <- n2_existing[
      order(n2_existing$Te, n2_existing$replication), , drop = FALSE
    ]
    rownames(n2_existing) <- NULL
    validate_n2_rows(n2_existing, require_complete = FALSE)
    extension_atomic_write_csv(
      n2_existing[, n2_columns, drop = FALSE], n2_rows_path
    )
    message(sprintf(
      "N2 calibration: completed %d/%d tasks (%d abstentions).",
      nrow(n2_existing), nrow(n2_tasks),
      sum(n2_existing$status != "valid")
    ))
  }
}
n2_rows <- read_n2_checkpoint(n2_rows_path)
validate_n2_rows(n2_rows, require_complete = TRUE)

power_columns <- c(
  "study_id", "root_seed", "extension_config_sha256",
  "canonical_mmd_sha256", "extension_runner_sha256",
  "extension_helpers_sha256",
  "canonical_config_sha256", "canonical_replications_sha256",
  "design", "Te", "n", "generated_paths", "generated_blocks",
  "maximum_horizon", "anchors_per_path", "bootstrap_draws", "bandwidth",
  "sigma_squared", "alpha", "replication", "observed_phi", "generated_phi",
  "crn_group_id", "observed_draws_sha256", "generated_draws_sha256",
  "anchors_sha256", "bootstrap_seed_label_sha256", "status", "reject_0_05",
  "p_value", "mmd", "statistic", "canonical_anchor_match",
  "elapsed_seconds", "error"
)

power_phi_tag <- function(phi) sprintf("phi%0.2f", as.numeric(phi))
power_row_key <- function(frame) {
  replication_values <- extension_integer_vector(
    frame$replication, "Power checkpoint replication", minimum = 1L
  )
  paste(
    power_phi_tag(frame$generated_phi),
    sprintf("rep%05d", replication_values),
    sep = ":"
  )
}
power_expected_grid <- expand.grid(
  generated_phi = generated_phis,
  replication = seq_len(replications),
  stringsAsFactors = FALSE
)
power_all_keys <- power_row_key(power_expected_grid)

read_power_checkpoint <- function(path) {
  utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    check.names = FALSE,
    colClasses = c(
      study_id = "character", extension_config_sha256 = "character",
      canonical_mmd_sha256 = "character",
      extension_runner_sha256 = "character",
      extension_helpers_sha256 = "character",
      canonical_config_sha256 = "character",
      canonical_replications_sha256 = "character", design = "character",
      crn_group_id = "character", observed_draws_sha256 = "character",
      generated_draws_sha256 = "character", anchors_sha256 = "character",
      bootstrap_seed_label_sha256 = "character", status = "character",
      error = "character"
    )
  )
}

validate_power_rows <- function(rows, require_complete = FALSE) {
  extension_assert_columns(rows, power_columns, "Power-surface checkpoint")
  if (nrow(rows) < 1L) {
    if (require_complete) stop("Power-surface checkpoint is empty.",
                               call. = FALSE)
    return(invisible(TRUE))
  }
  root_seed_values <- extension_integer_vector(
    rows$root_seed, "Power checkpoint root_seed", minimum = 0L
  )
  Te_values <- extension_integer_vector(
    rows$Te, "Power checkpoint Te", minimum = 1L
  )
  n_values <- extension_integer_vector(
    rows$n, "Power checkpoint n", minimum = 1L
  )
  generated_path_values <- extension_integer_vector(
    rows$generated_paths, "Power checkpoint generated_paths", minimum = 1L
  )
  generated_block_values <- extension_integer_vector(
    rows$generated_blocks, "Power checkpoint generated_blocks", minimum = 1L
  )
  horizon_values <- extension_integer_vector(
    rows$maximum_horizon, "Power checkpoint maximum_horizon", minimum = 0L
  )
  anchor_values <- extension_integer_vector(
    rows$anchors_per_path, "Power checkpoint anchors_per_path", minimum = 1L
  )
  bootstrap_values <- extension_integer_vector(
    rows$bootstrap_draws, "Power checkpoint bootstrap_draws", minimum = 1L
  )
  bandwidth_values <- extension_integer_vector(
    rows$bandwidth, "Power checkpoint bandwidth", minimum = 1L
  )
  replication_values <- extension_integer_vector(
    rows$replication, "Power checkpoint replication",
    minimum = 1L, maximum = replications
  )
  keys <- power_row_key(rows)
  if (
    anyDuplicated(keys) || any(!keys %in% power_all_keys) ||
      any(rows$study_id != as.character(config$study_id)) ||
      any(root_seed_values != ROOT_SEED) ||
      any(rows$extension_config_sha256 != extension_config_sha256) ||
      any(rows$canonical_mmd_sha256 != canonical_mmd_sha256) ||
      any(rows$extension_runner_sha256 != extension_runner_sha256) ||
      any(rows$extension_helpers_sha256 != extension_helpers_sha256) ||
      any(rows$canonical_config_sha256 != canonical_config_sha256) ||
      any(rows$canonical_replications_sha256 !=
          canonical_replications_sha256) ||
      any(rows$design != "AR1_POWER_SURFACE") ||
      any(Te_values != power_Te) ||
      any(n_values != power_n) ||
      any(generated_path_values != power_M) ||
      any(generated_block_values != power_N) ||
      any(horizon_values != P) ||
      any(anchor_values != ell) ||
      any(bootstrap_values != B) ||
      any(bandwidth_values != bandwidth) ||
      any(abs(as.numeric(rows$sigma_squared) - sigma_squared) > 1e-12) ||
      any(abs(as.numeric(rows$alpha) - alpha) > 1e-15) ||
      any(abs(as.numeric(rows$observed_phi) - observed_phi) > 1e-15) ||
      any(!as.numeric(rows$generated_phi) %in% generated_phis) ||
      any(replication_values < 1L) ||
      any(replication_values > replications) ||
      anyNA(rows$status) ||
      any(!rows$status %in% c("valid", "abstain")) ||
      anyNA(rows$elapsed_seconds) ||
      any(!is.finite(as.numeric(rows$elapsed_seconds))) ||
      any(as.numeric(rows$elapsed_seconds) < 0)
  ) {
    stop("Power-surface checkpoint identity or settings are invalid.",
         call. = FALSE)
  }

  replication_groups <- split(rows, replication_values)
  for (group in replication_groups) {
    if (
      nrow(group) != length(generated_phis) ||
        !setequal(as.numeric(group$generated_phi), generated_phis) ||
        length(unique(group$crn_group_id)) != 1L
    ) {
      stop("A power-surface replication does not close over all phi values.",
           call. = FALSE)
    }
    fingerprints <- c(
      "observed_draws_sha256", "generated_draws_sha256", "anchors_sha256",
      "bootstrap_seed_label_sha256"
    )
    if (any(vapply(
      fingerprints,
      function(field) length(unique(group[[field]])) != 1L,
      logical(1L)
    ))) {
      stop("Common-random-number fingerprints differ within a phi group.",
           call. = FALSE)
    }
  }

  valid <- rows$status == "valid"
  if (any(valid)) {
    p <- as.numeric(rows$p_value[valid])
    reject <- as.logical(rows$reject_0_05[valid])
    mmd <- as.numeric(rows$mmd[valid])
    statistic <- as.numeric(rows$statistic[valid])
    hashes <- c(
      rows$observed_draws_sha256[valid],
      rows$generated_draws_sha256[valid],
      rows$anchors_sha256[valid],
      rows$bootstrap_seed_label_sha256[valid]
    )
    if (
      anyNA(p) || any(!is.finite(p)) ||
        any(p < 1 / (B + 1L) - 1e-12) || any(p > 1 + 1e-12) ||
        any(abs(p * (B + 1L) - round(p * (B + 1L))) > 1e-8) ||
        anyNA(reject) || any(reject != (p <= alpha)) ||
        anyNA(mmd) || any(!is.finite(mmd)) || any(mmd < 0) ||
        anyNA(statistic) || any(!is.finite(statistic)) ||
        any(statistic < 0) ||
        any(!grepl("^[0-9a-f]{64}$", hashes)) ||
        any(nzchar(rows$error[valid]))
    ) {
      stop("Power-surface checkpoint has an invalid completed result.",
           call. = FALSE)
    }
  }
  anchor <- abs(as.numeric(rows$generated_phi) - anchor_phi) <= 1e-15
  valid_anchor <- valid & anchor
  if (
    any(valid_anchor) &&
      (
        anyNA(rows$canonical_anchor_match[valid_anchor]) ||
          any(!as.logical(rows$canonical_anchor_match[valid_anchor]))
      )
  ) {
    stop("Power-surface canonical anchor is not verified.", call. = FALSE)
  }
  if (any(valid & !anchor & !is.na(rows$canonical_anchor_match))) {
    stop("Non-anchor power rows cannot claim a canonical match.",
         call. = FALSE)
  }
  if (any(valid_anchor)) {
    anchor_rows <- rows[valid_anchor, , drop = FALSE]
    ref_indices <- unname(canonical_index[canonical_key(data.frame(
      design = rep("A1", nrow(anchor_rows)),
      Te = rep(power_Te, nrow(anchor_rows)),
      replication = replication_values[valid_anchor],
      stringsAsFactors = FALSE
    ))])
    refs <- canonical_rows[ref_indices, , drop = FALSE]
    if (
      !extension_close_vector(
        anchor_rows$p_value, refs$p_value,
        tolerance = power_match_tolerance
      ) ||
        !extension_close_vector(
          anchor_rows$mmd, refs$mmd,
          tolerance = power_match_tolerance
        ) ||
        !extension_close_vector(
          anchor_rows$statistic, refs$statistic,
          tolerance = power_match_tolerance
        )
    ) {
      stop("Power anchor does not match canonical A1 rows within tolerance.",
           call. = FALSE)
    }
  }
  abstain <- !valid
  result_fields <- c(
    "reject_0_05", "p_value", "mmd", "statistic",
    "canonical_anchor_match"
  )
  if (any(abstain)) {
    if (
      any(vapply(
        result_fields,
        function(field) any(!is.na(rows[[field]][abstain])),
        logical(1L)
      )) ||
        anyNA(rows$error[abstain]) ||
        any(!nzchar(rows$error[abstain]))
    ) {
      stop("Power-surface checkpoint has an invalid abstention.",
           call. = FALSE)
    }
  }
  if (
    require_complete &&
      (nrow(rows) != nrow(power_expected_grid) ||
       !setequal(keys, power_all_keys))
  ) {
    stop("Power-surface checkpoint is incomplete.", call. = FALSE)
  }
  invisible(TRUE)
}

power_fixed_fields <- function(replication, generated_phi, bank, fingerprints) {
  list(
    study_id = as.character(config$study_id),
    root_seed = ROOT_SEED,
    extension_config_sha256 = extension_config_sha256,
    canonical_mmd_sha256 = canonical_mmd_sha256,
    extension_runner_sha256 = extension_runner_sha256,
    extension_helpers_sha256 = extension_helpers_sha256,
    canonical_config_sha256 = canonical_config_sha256,
    canonical_replications_sha256 = canonical_replications_sha256,
    design = "AR1_POWER_SURFACE",
    Te = power_Te,
    n = power_n,
    generated_paths = power_M,
    generated_blocks = power_N,
    maximum_horizon = P,
    anchors_per_path = ell,
    bootstrap_draws = B,
    bandwidth = bandwidth,
    sigma_squared = sigma_squared,
    alpha = alpha,
    replication = as.integer(replication),
    observed_phi = observed_phi,
    generated_phi = generated_phi,
    crn_group_id = bank$label,
    observed_draws_sha256 = fingerprints$observed,
    generated_draws_sha256 = fingerprints$generated,
    anchors_sha256 = fingerprints$anchors,
    bootstrap_seed_label_sha256 = fingerprints$bootstrap
  )
}

run_power_replication <- function(replication) {
  replication <- as.integer(replication)
  group_started <- proc.time()[["elapsed"]]
  bank <- tryCatch(
    extension_original_ar1_draw_bank(
      power_Te, P, power_M, ell, replication
    ),
    error = identity
  )
  if (inherits(bank, "error")) {
    placeholder_bank <- list(
      label = extension_simulation_label("A1", power_Te, replication)
    )
    blank_fingerprints <- list(
      observed = "", generated = "", anchors = "", bootstrap = ""
    )
    return(do.call(rbind, lapply(generated_phis, function(phi) {
      fixed <- power_fixed_fields(
        replication, phi, placeholder_bank, blank_fingerprints
      )
      do.call(data.frame, c(
        fixed,
        list(
          status = "abstain", reject_0_05 = NA, p_value = NA_real_,
          mmd = NA_real_, statistic = NA_real_,
          canonical_anchor_match = NA,
          elapsed_seconds = proc.time()[["elapsed"]] - group_started,
          error = conditionMessage(bank)
        )
      ))
    })))
  }

  bootstrap_seed_label <- paste(bank$label, "bootstrap", sep = "|")
  fingerprints <- list(
    observed = extension_sha256_object(bank$observed_standard_normals),
    generated = extension_sha256_object(bank$generated_standard_normals),
    anchors = extension_sha256_object(bank$anchors),
    bootstrap = extension_sha256_text(bootstrap_seed_label)
  )
  observed <- matrix(
    extension_ar1_from_standard_normals(
      bank$observed_standard_normals, observed_phi
    ),
    ncol = 1L
  )
  observed_blocks <- make_blocks(observed, P)

  rows <- lapply(generated_phis, function(phi) {
    phi_started <- proc.time()[["elapsed"]]
    fixed <- power_fixed_fields(replication, phi, bank, fingerprints)
    tryCatch({
      paths <- extension_ar1_paths_from_standard_normals(
        bank$generated_standard_normals, phi
      )
      generated <- make_generated_blocks(paths, P, bank$anchors)
      if (
        nrow(generated$blocks) != power_N ||
          length(generated$path_ids) != power_N
      ) {
        stop("Power-surface generated block count is inconsistent.",
             call. = FALSE)
      }
      test <- mmd_two_source_test(
        observed_blocks = observed_blocks,
        generated_blocks = generated$blocks,
        path_ids = generated$path_ids,
        sigma_squared = sigma_squared,
        B = B,
        bandwidth = bandwidth,
        seed_label = bootstrap_seed_label,
        include_generator_only = FALSE
      )
      is_anchor <- abs(phi - anchor_phi) <= 1e-15
      canonical_match <- NA
      if (is_anchor) {
        reference <- reference_row("A1", power_Te, replication)
        canonical_match <- extension_close_triple(
          test, reference, tolerance = power_match_tolerance
        )
        if (!canonical_match) {
          reference_mismatch(sprintf(
            paste0(
              "Power anchor phi=0.35 replication=%d did not reproduce ",
              "the canonical A1 row within tolerance."
            ),
            replication
          ))
        }
      }
      do.call(data.frame, c(
        fixed,
        list(
          status = "valid",
          reject_0_05 = test$p_value <= alpha,
          p_value = test$p_value,
          mmd = test$mmd,
          statistic = test$statistic,
          canonical_anchor_match = canonical_match,
          elapsed_seconds = proc.time()[["elapsed"]] - phi_started,
          error = ""
        )
      ))
    }, error = function(e) {
      if (inherits(e, "extension_reference_mismatch")) stop(e)
      do.call(data.frame, c(
        fixed,
        list(
          status = "abstain",
          reject_0_05 = NA,
          p_value = NA_real_,
          mmd = NA_real_,
          statistic = NA_real_,
          canonical_anchor_match = NA,
          elapsed_seconds = proc.time()[["elapsed"]] - phi_started,
          error = conditionMessage(e)
        )
      ))
    })
  })
  do.call(rbind, rows)
}

power_existing <- NULL
if (file.exists(power_rows_path)) {
  power_existing <- read_power_checkpoint(power_rows_path)
  validate_power_rows(power_existing, require_complete = FALSE)
}
power_done <- if (is.null(power_existing)) {
  integer()
} else {
  sort(unique(as.integer(power_existing$replication)))
}
power_pending <- setdiff(seq_len(replications), power_done)
if (length(power_pending) > 0L) {
  batches <- split(
    power_pending,
    ceiling(seq_along(power_pending) / batch_size)
  )
  for (batch in batches) {
    task_list <- as.list(as.integer(batch))
    if (.Platform$OS.type == "unix" && workers > 1L) {
      values <- parallel::mclapply(
        task_list,
        run_power_replication,
        mc.cores = workers,
        mc.preschedule = TRUE
      )
    } else {
      values <- lapply(task_list, run_power_replication)
    }
    stop_on_parallel_errors(values, "Power surface")
    power_existing <- rbind(power_existing, do.call(rbind, values))
    power_existing <- power_existing[
      order(
        power_existing$replication,
        match(power_existing$generated_phi, generated_phis)
      ),
      ,
      drop = FALSE
    ]
    rownames(power_existing) <- NULL
    validate_power_rows(power_existing, require_complete = FALSE)
    extension_atomic_write_csv(
      power_existing[, power_columns, drop = FALSE], power_rows_path
    )
    message(sprintf(
      "Power surface: completed %d/%d replication groups (%d abstentions).",
      length(unique(power_existing$replication)), replications,
      sum(power_existing$status != "valid")
    ))
  }
}
power_rows <- read_power_checkpoint(power_rows_path)
validate_power_rows(power_rows, require_complete = TRUE)

n2_summary_columns <- c(
  "study_id", "experiment", "method", "interpretation", "Te", "n",
  "generated_paths", "generated_blocks", "attempts", "valid",
  "abstentions", "rejections", "rejection_frequency",
  "monte_carlo_standard_error", "wilson_lower", "wilson_upper",
  "total_worker_seconds"
)
n2_summaries <- list()
summary_index <- 0L
for (i in seq_len(nrow(n2_cells))) {
  group <- n2_rows[as.integer(n2_rows$Te) == n2_cells$Te[i], , drop = FALSE]
  valid <- group$status == "valid"
  for (method in n2_methods) {
    summary_index <- summary_index + 1L
    rejected <- if (method == "two_source") {
      as.logical(group$proposed_reject_0_05[valid])
    } else {
      as.logical(group$naive_generator_only_reject_0_05[valid])
    }
    valid_n <- sum(valid)
    rejection_n <- sum(rejected)
    binomial <- extension_binomial_summary(rejection_n, valid_n)
    n2_summaries[[summary_index]] <- data.frame(
      study_id = as.character(config$study_id),
      experiment = "N2_CALIBRATION",
      method = method,
      interpretation = "size",
      Te = n2_cells$Te[i],
      n = n2_cells$n[i],
      generated_paths = n2_cells$generated_paths[i],
      generated_blocks = n2_cells$generated_blocks[i],
      attempts = nrow(group),
      valid = valid_n,
      abstentions = nrow(group) - valid_n,
      rejections = rejection_n,
      rejection_frequency = binomial$frequency,
      monte_carlo_standard_error = binomial$standard_error,
      wilson_lower = binomial$wilson_lower,
      wilson_upper = binomial$wilson_upper,
      total_worker_seconds = sum(as.numeric(group$elapsed_seconds)),
      stringsAsFactors = FALSE
    )
  }
}
n2_summary <- do.call(rbind, n2_summaries)
n2_summary <- n2_summary[
  order(n2_summary$Te, match(n2_summary$method, n2_methods)),
  n2_summary_columns,
  drop = FALSE
]
rownames(n2_summary) <- NULL
extension_atomic_write_csv(n2_summary, n2_summary_path)

power_summary_columns <- c(
  "study_id", "experiment", "interpretation", "Te", "n",
  "generated_paths", "generated_blocks", "observed_phi", "generated_phi",
  "absolute_persistence_gap", "attempts", "valid", "abstentions",
  "rejections", "rejection_frequency", "monte_carlo_standard_error",
  "wilson_lower", "wilson_upper", "total_worker_seconds"
)
power_summaries <- lapply(generated_phis, function(phi) {
  group <- power_rows[
    abs(as.numeric(power_rows$generated_phi) - phi) <= 1e-15,
    ,
    drop = FALSE
  ]
  valid <- group$status == "valid"
  valid_n <- sum(valid)
  rejection_n <- sum(as.logical(group$reject_0_05[valid]))
  binomial <- extension_binomial_summary(rejection_n, valid_n)
  data.frame(
    study_id = as.character(config$study_id),
    experiment = "AR1_POWER_SURFACE",
    interpretation = "power",
    Te = power_Te,
    n = power_n,
    generated_paths = power_M,
    generated_blocks = power_N,
    observed_phi = observed_phi,
    generated_phi = phi,
    absolute_persistence_gap = abs(observed_phi - phi),
    attempts = nrow(group),
    valid = valid_n,
    abstentions = nrow(group) - valid_n,
    rejections = rejection_n,
    rejection_frequency = binomial$frequency,
    monte_carlo_standard_error = binomial$standard_error,
    wilson_lower = binomial$wilson_lower,
    wilson_upper = binomial$wilson_upper,
    total_worker_seconds = sum(as.numeric(group$elapsed_seconds)),
    stringsAsFactors = FALSE
  )
})
power_summary <- do.call(rbind, power_summaries)
power_summary <- power_summary[
  order(power_summary$generated_phi),
  power_summary_columns,
  drop = FALSE
]
rownames(power_summary) <- NULL
extension_atomic_write_csv(power_summary, power_summary_path)

artifact_record <- function(path, rows) {
  list(
    file = basename(path),
    rows = as.integer(rows),
    sha256 = extension_sha256_file(path)
  )
}
status <- if (
  all(n2_summary$abstentions == 0L) &&
    all(power_summary$abstentions == 0L) &&
    all(as.logical(n2_rows$canonical_proposed_match)) &&
    all(as.logical(power_rows$canonical_anchor_match[
      abs(as.numeric(power_rows$generated_phi) - anchor_phi) <= 1e-15
    ]))
) {
  "PASS"
} else {
  "COMPLETED_WITH_ABSTENTIONS"
}
registry <- list(
  schema_version = "1.0",
  study_id = as.character(config$study_id),
  status = status,
  run_mode = if (replications == configured_replications) {
    "FULL_2000"
  } else {
    "TEST_OVERRIDE"
  },
  root_seed = ROOT_SEED,
  extension_config_sha256 = extension_config_sha256,
  configured_replications_per_cell = configured_replications,
  requested_replications_per_cell = replications,
  workers = workers,
  checkpoint_batch_size = batch_size,
  started_or_resumed_at = format(
    run_started, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"
  ),
  completed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  runtime = list(
    r_version = R.version.string,
    platform = R.version$platform,
    packages = as.list(setNames(
      vapply(
        required_packages,
        function(package) as.character(utils::packageVersion(package)),
        character(1L)
      ),
      required_packages
    ))
  ),
  inputs = list(
    extension_config = list(
      file = basename(config_path), sha256 = extension_config_sha256
    ),
    canonical_study_config = list(
      file = as.character(canonical_records$study_config$file),
      sha256 = canonical_config_sha256
    ),
    canonical_mmd_implementation = list(
      file = as.character(canonical_records$mmd_implementation$file),
      sha256 = canonical_mmd_sha256
    ),
    canonical_simulation_replications = list(
      file = as.character(canonical_records$simulation_replications$file),
      sha256 = canonical_replications_sha256,
      rows = nrow(canonical_rows)
    ),
    extension_runner = list(
      file = basename(script_path), sha256 = extension_runner_sha256
    ),
    extension_helpers = list(
      file = basename(helper_path), sha256 = extension_helpers_sha256
    )
  ),
  fixed_settings = common,
  experiments = list(
    n2_calibration = list(
      cells = n2_cfg$sample_size_cells,
      calibration_methods = n2_methods,
      canonical_match_tolerance = n2_match_tolerance,
      canonical_proposed_tolerance_matches =
        sum(as.logical(n2_rows$canonical_proposed_match)),
      canonical_proposed_rows_checked = nrow(n2_rows)
    ),
    power_surface = list(
      Te = power_Te,
      observed_phi = observed_phi,
      generated_phi = generated_phis,
      canonical_anchor_generated_phi = anchor_phi,
      canonical_match_tolerance = power_match_tolerance,
      canonical_anchor_tolerance_matches = sum(as.logical(
        power_rows$canonical_anchor_match[
          abs(as.numeric(power_rows$generated_phi) - anchor_phi) <= 1e-15
        ]
      )),
      canonical_anchor_rows_checked = replications,
      common_random_numbers = expected_crn,
      crn_enforcement = paste(
        "Each replication constructs one standard-normal draw bank and one",
        "anchor matrix; all phi values reuse them and the same bootstrap",
        "seed label. Replication-level SHA-256 fingerprints are recorded."
      )
    )
  ),
  artifacts = list(
    n2_replications = artifact_record(n2_rows_path, nrow(n2_rows)),
    n2_summary = artifact_record(n2_summary_path, nrow(n2_summary)),
    power_replications = artifact_record(
      power_rows_path, nrow(power_rows)
    ),
    power_summary = artifact_record(
      power_summary_path, nrow(power_summary)
    )
  )
)
extension_atomic_write_json(registry, registry_path)
message("Simulation extensions complete: ", status, " (", replications,
        " replications per cell).")
