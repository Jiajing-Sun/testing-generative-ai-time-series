#!/usr/bin/env Rscript

# Audit saved diffusion artifacts without retraining or changing generated paths.
# Check tensor orientation, units, finite moments, summary identities and hashes.
options(stringsAsFactors = FALSE)
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
code_directory <- script_directory
data_directory <- file.path(code_directory, "data")
output_directory <- Sys.getenv("JTSA_DDPM_FIT_DIR", file.path(script_directory, "results"))
artifact <- function(name) file.path(output_directory, name)
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
source(file.path(script_directory, "ddpm_model.R"))
config <- jsonlite::read_json(file.path(script_directory, "ddpm_config.json"), simplifyVector = TRUE)
torch::torch_set_num_threads(1L)
training <- as.matrix(read.csv(file.path(data_directory, "training_returns_scaled.csv"))[, config$series])
observed <- as.matrix(read.csv(file.path(data_directory, "primary_test_returns.csv"))[, config$series])
scaler <- jsonlite::read_json(file.path(data_directory, "training_scaler.json"), simplifyVector = TRUE)
for (j in seq_along(config$series)) {
  observed[, j] <- (observed[, j] - scaler[[config$series[j]]]$center) / scaler[[config$series[j]]]$scale
}
starts <- c(1L, 100L)
roundtrip <- aperm(torch::as_array(ddpm_window_tensor(training, starts, config$path_length)), c(1L, 3L, 2L))
expected <- array(NA_real_, dim(roundtrip))
for (i in seq_along(starts)) expected[i, , ] <- training[starts[i] + seq_len(config$path_length) - 1L, ]
layout_error <- max(abs(roundtrip - expected))
stopifnot(layout_error < 1e-6)
checks <- lapply(config$training_seeds, function(seed) {
  prefix <- paste0("ddpm_", seed)
  paths <- readRDS(artifact(paste0(prefix, "_paths.rds")))
  marginal <- read.csv(artifact(paste0(prefix, "_diagnostics_marginal.csv")))
  marginal <- marginal[match(config$series, marginal$series), ]
  means <- apply(paths, 3L, mean)
  standard_deviations <- apply(paths, 3L, sd)
  registry <- jsonlite::read_json(artifact(paste0(prefix, "_evaluation_registry.json")), simplifyVector = TRUE)
  fit <- jsonlite::read_json(artifact(paste0(prefix, "_training_registry.json")), simplifyVector = TRUE)
  observed_mean_error <- max(abs(colMeans(observed) - marginal$observed_mean))
  observed_sd_error <- max(abs(apply(observed, 2L, sd) - marginal$observed_sd))
  generated_mean_error <- max(abs(means - marginal$generated_mean))
  generated_sd_error <- max(abs(standard_deviations - marginal$generated_sd))
  stopifnot(identical(dim(paths), as.integer(c(config$generated_paths, config$path_length, length(config$series)))),
            all(is.finite(paths)), all(is.finite(means)), all(is.finite(standard_deviations)),
            all(standard_deviations > 0),
            max(observed_mean_error, observed_sd_error, generated_mean_error, generated_sd_error) < 1e-12,
            identical(registry$paths_sha256, sha256(artifact(paste0(prefix, "_paths.rds")))),
            identical(registry$results_sha256, sha256(artifact(paste0(prefix, "_results.csv")))),
            identical(registry$checkpoint_sha256, fit$checkpoint_sha256),
            identical(fit$checkpoint_sha256, sha256(artifact(paste0(prefix, "_checkpoint.pt")))),
            identical(fit$configuration_sha256, sha256(file.path(script_directory, "ddpm_config.json"))),
            identical(fit$model_code_sha256, sha256(file.path(script_directory, "ddpm_model.R"))))
  list(training_seed = seed, status = "PASS", paths = dim(paths),
       generated_mean = setNames(as.list(means), config$series),
       generated_sd = setNames(as.list(standard_deviations), config$series),
       observed_mean_maximum_absolute_error = observed_mean_error,
       observed_sd_maximum_absolute_error = observed_sd_error,
       generated_mean_maximum_absolute_error = generated_mean_error,
       generated_sd_maximum_absolute_error = generated_sd_error,
       generated_values_and_moments_finite = TRUE, artifact_hashes_match = TRUE,
       training_registry_status = fit$status)
})
aggregate <- read.csv(artifact("ddpm_all_results.csv"))
stopifnot(identical(aggregate$training_seed, as.integer(config$training_seeds)),
          sum(aggregate$inferential) == 1L,
          aggregate$training_seed[aggregate$inferential] == config$primary_training_seed,
          aggregate$primary_family_adjusted_p[aggregate$inferential] ==
            min(1, 4 * aggregate$p_value[aggregate$inferential]))
result <- list(
  status = "PASS", tensor_layout_maximum_roundtrip_error = layout_error,
  channel_order = config$series,
  training_mean = colMeans(training), training_sd = apply(training, 2L, sd),
  observed_mean = colMeans(observed), observed_sd = apply(observed, 2L, sd),
  fits = checks,
  interpretation = "Observed values use the frozen training scaler. Generated outputs already use the training-scaled units and receive no inverse or second scaling. Tensor orientation, channel order, saved moments and checkpoint/path/result hashes agree for all three fits. Differences in dispersion are properties of these frozen generators, not a conversion mismatch."
)
cat(jsonlite::toJSON(result, pretty = TRUE, auto_unbox = TRUE, digits = 16), "\n")
