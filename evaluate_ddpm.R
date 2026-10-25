#!/usr/bin/env Rscript

# Evaluate the frozen diffusion fits using the existing primary holdout target.
# Usage: Rscript evaluate_ddpm.R [training_seed]
# With no seed argument, evaluate all three prespecified fits. The first seed
# supplies the primary generator; the other fits are descriptive seed checks.

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(VECLIB_MAXIMUM_THREADS = "3", OPENBLAS_NUM_THREADS = "3", OMP_NUM_THREADS = "3")
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
setwd(script_directory)
source("ddpm_model.R")
config <- jsonlite::read_json("ddpm_config.json", simplifyVector = TRUE)
arguments <- commandArgs(trailingOnly = TRUE)
training_seeds <- if (length(arguments)) as.integer(arguments) else config$training_seeds
stopifnot(all(training_seeds %in% config$training_seeds))
code_directory <- script_directory
fit_directory <- Sys.getenv("JTSA_DDPM_FIT_DIR", file.path(script_directory, "results"))
output_directory <- Sys.getenv("JTSA_DDPM_OUTPUT_DIR",
                               file.path(script_directory, "reproduced_results"))
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
source(file.path(code_directory, "mmd_two_source.R"))
source(file.path(code_directory, "economic_diagnostics.R"))
ROOT_SEED <- config$root_seed
torch::torch_set_num_threads(config$cpu_threads)
data_directory <- file.path(code_directory, "data")
configuration_hash <- digest::digest(file = "ddpm_config.json", algo = "sha256")
training_path <- file.path(data_directory, "training_returns_scaled.csv")
validation_path <- file.path(data_directory, "validation_returns_scaled.csv")
training_data <- read.csv(training_path, check.names = FALSE)
training <- as.matrix(training_data[, config$series])
P <- config$maximum_horizon
training_blocks <- make_blocks(training, P)
bandwidth_indices <- unique(as.integer(round(seq(1L, nrow(training_blocks), length.out = 512L))))
sigma_squared <- stats::median(as.numeric(stats::dist(training_blocks[bandwidth_indices, ])))^2
schedule <- ddpm_schedule(config$diffusion_steps, config$cosine_offset, config$maximum_beta)

# Require finalized training records before reading any evaluation values.
training_records <- lapply(training_seeds, function(seed) {
  prefix <- file.path(fit_directory, paste0("ddpm_", seed))
  registry <- jsonlite::read_json(paste0(prefix, "_training_registry.json"), simplifyVector = TRUE)
  stopifnot(registry$status %in% c("PASS", "RECOVERED_METADATA_PASS"),
            identical(registry$configuration_sha256, configuration_hash),
            identical(registry$model_code_sha256,
              digest::digest(file = "ddpm_model.R", algo = "sha256")),
            identical(registry$training_sha256,
              digest::digest(file = training_path, algo = "sha256")),
            identical(registry$validation_sha256,
              digest::digest(file = validation_path, algo = "sha256")),
            identical(registry$isolation_audit$evaluation_period_read, FALSE),
            identical(registry$checkpoint_sha256,
              digest::digest(file = paste0(prefix, "_checkpoint.pt"), algo = "sha256")))
  if (identical(registry$status, "RECOVERED_METADATA_PASS")) {
    # A recovered record is admissible only with its explicit failed-process
    # provenance and independent validation of the unchanged selected weights.
    stopifnot(isTRUE(registry$metadata_recovered),
              registry$original_training_process_exit_code == 1L,
              isTRUE(registry$recovery$validation_loss_agrees),
              registry$recovery$verified_training_updates == config$maximum_training_steps,
              registry$recovery$verified_validation_evaluations ==
                config$maximum_training_steps / config$validation_interval,
              registry$recovery$validation_loss_absolute_difference < 1e-10,
              identical(registry$recovery_record_sha256,
                digest::digest(file = file.path(fit_directory, registry$recovery_record_file), algo = "sha256")))
  }
  registry
})

core_path <- file.path(data_directory, "primary_test_returns.csv")
scaler_path <- file.path(data_directory, "training_scaler.json")
core <- read.csv(core_path, check.names = FALSE)
stopifnot(identical(unique(core$role), "core_evaluation"), nrow(core) == config$path_length)
observed <- as.matrix(core[, config$series])
scaler <- jsonlite::read_json(scaler_path, simplifyVector = TRUE)
for (j in seq_along(config$series)) {
  observed[, j] <- (observed[, j] - scaler[[config$series[j]]]$center) /
    scaler[[config$series[j]]]$scale
}
observed_blocks <- make_blocks(observed, P)
M <- config$generated_paths
ell <- config$anchors_per_path
anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
for (m in seq_len(M)) {
  set.seed(seed_from_label("fx", "CORE", "common", "anchors", sprintf("%03d", m)))
  anchors[m, ] <- sample.int(nrow(observed_blocks), ell, replace = FALSE) - 1L
}
sampling_seed <- seed_from_label("fx", "CORE", "TCN_DDPM", "fresh_path_bank")

for (index in seq_along(training_seeds)) {
  seed <- training_seeds[index]
  prefix <- file.path(output_directory, paste0("ddpm_", seed))
  fit_prefix <- file.path(fit_directory, paste0("ddpm_", seed))
  output_path <- paste0(prefix, "_results.csv")
  if (file.exists(output_path)) stop("Evaluation results already exist for seed ", seed, ".")
  started <- Sys.time()
  checkpoint <- torch::torch_load(paste0(fit_prefix, "_checkpoint.pt"))
  model <- ddpm_make_network(config)
  model$load_state_dict(checkpoint$state_dict)
  paths <- ddpm_draw_paths(model, config, schedule, checkpoint$lower, checkpoint$upper,
                           M, sampling_seed)
  stopifnot(identical(dim(paths), as.integer(c(M, config$path_length, length(config$series)))),
            all(is.finite(paths)), max(abs(paths)) <= config$fail_absolute_scaled_value)
  saveRDS(paths, paste0(prefix, "_paths.rds"), compress = "xz")
  generated <- make_generated_blocks(paths, P, anchors)
  test <- mmd_two_source_test(
    observed_blocks, generated$blocks, generated$path_ids,
    sigma_squared, config$bootstrap_draws, config$observed_multiplier_bandwidth,
    seed_label = "fx|CORE|primary|common_bootstrap"
  )
  permuted_paths <- paths
  for (m in seq_len(M)) {
    set.seed(seed_from_label("fx", "CORE", "TCN_DDPM", "time_permutation", sprintf("%03d", m)))
    order <- sample.int(config$path_length, config$path_length, replace = FALSE)
    permuted_paths[m, , ] <- paths[m, order, ]
  }
  permuted <- make_generated_blocks(permuted_paths, P, anchors)
  negative <- mmd_two_source_test(
    observed_blocks, permuted$blocks, permuted$path_ids,
    sigma_squared, config$bootstrap_draws, config$observed_multiplier_bandwidth,
    seed_label = "fx|CORE|permutation|common_bootstrap"
  )
  primary <- seed == config$primary_training_seed
  model_label <- if (primary) "TCN_DDPM" else paste0("TCN_DDPM_seed", match(seed, config$training_seeds))
  diagnostics <- compute_fx_economic_diagnostics(
    observed = observed, generated_paths = paths, series = config$series,
    sigma_squared = sigma_squared, P = P, acf_lags = 1:5,
    tail_probability = 0.05, volatility_window = 20L, volatility_probability = 0.80,
    block_anchors = anchors, sample_id = "CORE", model_id = model_label
  )
  stopifnot(abs(diagnostics$block_mmd$mmd - test$mmd) < 1e-12)
  for (name in names(diagnostics)) {
    write.csv(diagnostics[[name]], paste0(prefix, "_diagnostics_", name, ".csv"), row.names = FALSE)
  }
  result <- data.frame(
    study_id = "JTSA_GENERATOR_TEST_STUDY", root_seed = ROOT_SEED,
    sample = "CORE", sample_role = "core_evaluation", inferential = primary,
    first_date = core$date[1L], last_date = tail(core$date, 1L),
    observed_rows = nrow(observed), observed_blocks = nrow(observed_blocks),
    generated_blocks = M * ell, model = model_label, status = "SUCCESS",
    training_seed = seed, selected_training_step = checkpoint$selected_step,
    validation_noise_mse = checkpoint$validation_loss,
    mmd = test$mmd, statistic = test$statistic, p_value = test$p_value,
    primary_family_adjusted_p = if (primary) min(1, 4 * test$p_value) else NA_real_,
    primary_family_reject_0_05 = if (primary) min(1, 4 * test$p_value) <= 0.05 else NA,
    reject_0_05 = test$reject_0_05,
    permutation_mmd = negative$mmd, permutation_statistic = negative$statistic,
    permutation_p_value = negative$p_value, permutation_reject_0_05 = negative$reject_0_05,
    elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs")), error = ""
  )
  write.csv(result, output_path, row.names = FALSE)
  horizons <- do.call(rbind, lapply(c(0L, 1L, P), function(p) {
    distance <- mmd_distance_only(
      project_blocks(observed_blocks, length(config$series), P, p),
      project_blocks(generated$blocks, length(config$series), P, p), sigma_squared
    )
    data.frame(sample = "CORE", model = model_label, training_seed = seed, horizon = p,
                mmd = distance$mmd, mmd_squared = distance$mmd_squared,
                inferential = primary && p == P)
  }))
  write.csv(horizons, paste0(prefix, "_horizons.csv"), row.names = FALSE)
  boundary_hits <- lapply(seq_along(config$series), function(j) {
    # Float32 reverse sampling can round an exact boundary value slightly.
    # This tolerance diagnoses clipping mass without changing generated values.
    tolerance <- 1e-5 * max(1, abs(checkpoint$lower[j]), abs(checkpoint$upper[j]))
    list(lower = mean(abs(paths[, , j] - checkpoint$lower[j]) <= tolerance),
         upper = mean(abs(paths[, , j] - checkpoint$upper[j]) <= tolerance))
  })
  names(boundary_hits) <- config$series
  registry <- list(
    status = "PASS", model = model_label, training_seed = seed,
    primary = primary, sampling_seed = sampling_seed,
    sampling_batch_size = 11L,
    configuration_sha256 = configuration_hash,
    model_code_sha256 = digest::digest(file = "ddpm_model.R", algo = "sha256"),
    test_code_sha256 = digest::digest(file = file.path(code_directory, "mmd_two_source.R"), algo = "sha256"),
    diagnostic_code_sha256 = digest::digest(file = file.path(code_directory, "economic_diagnostics.R"), algo = "sha256"),
    checkpoint_sha256 = training_records[[index]]$checkpoint_sha256,
    training_registry_status = training_records[[index]]$status,
    training_metadata_recovered = isTRUE(training_records[[index]]$metadata_recovered),
    evaluation_sha256 = digest::digest(file = core_path, algo = "sha256"),
    scaler_sha256 = digest::digest(file = scaler_path, algo = "sha256"),
    paths_sha256 = digest::digest(file = paste0(prefix, "_paths.rds"), algo = "sha256"),
    anchors_sha256 = digest::digest(anchors, algo = "sha256"),
    results_sha256 = digest::digest(file = output_path, algo = "sha256"),
    sigma_squared = sigma_squared, paths = M, path_length = config$path_length,
    anchors_per_path = ell, maximum_horizon = P,
    bootstrap_draws = config$bootstrap_draws,
    primary_family_size = 4L,
    generation = config$sampling_rule,
    conditional_on_fitted_state = TRUE,
    additional_training_seeds_are_descriptive = TRUE,
    reused_common_fresh_noise_for_training_seed_comparison = TRUE,
    concatenated_generated_windows = FALSE,
    maximum_absolute_generated_value = max(abs(paths)),
    training_boundary_hit_fractions = boundary_hits,
    boundary_hit_tolerance = "1e-5 times max(1, abs(training lower), abs(training upper)) for each coordinate",
    runtime = list(R = R.version.string, torch = as.character(packageVersion("torch")),
                   device = "CPU", threads = config$cpu_threads)
  )
  jsonlite::write_json(registry, paste0(prefix, "_evaluation_registry.json"),
                        pretty = TRUE, auto_unbox = TRUE, digits = 16)
  print(result)
}

# Create compact manuscript tables once all declared fits have been evaluated.
# These tables collect the frozen runs; they never rank or select training seeds.
all_prefixes <- file.path(output_directory, paste0("ddpm_", config$training_seeds))
all_fit_prefixes <- file.path(fit_directory, paste0("ddpm_", config$training_seeds))
all_evaluation_records <- paste0(all_prefixes, "_evaluation_registry.json")
if (all(file.exists(all_evaluation_records))) {
  records <- lapply(all_evaluation_records, jsonlite::read_json, simplifyVector = TRUE)
  stopifnot(all(vapply(records, function(x) identical(x$status, "PASS") &&
                        identical(x$configuration_sha256, configuration_hash), logical(1L))))
  for (suffix in c("results", "horizons", "diagnostics_summary")) {
    tables <- lapply(paste0(all_prefixes, "_", suffix, ".csv"), read.csv, check.names = FALSE)
    write.csv(do.call(rbind, tables), file.path(output_directory, paste0("ddpm_all_", suffix, ".csv")), row.names = FALSE)
  }
  fit_records <- lapply(paste0(all_fit_prefixes, "_training_registry.json"),
                        jsonlite::read_json, simplifyVector = TRUE)
  fit_table <- do.call(rbind, lapply(fit_records, function(x) {
    data.frame(training_seed = x$training_seed, primary = x$primary,
                parameter_count = x$parameter_count, training_updates = x$executed_steps,
                selected_step = x$selected_step, validation_noise_mse = x$selected_validation_noise_mse,
                cpu_threads = x$runtime$threads, elapsed_seconds = x$elapsed_seconds,
                training_registry_status = x$status,
                training_metadata_recovered = isTRUE(x$metadata_recovered))
  }))
  write.csv(fit_table, file.path(output_directory, "ddpm_all_fit_summary.csv"), row.names = FALSE)
}
