#!/usr/bin/env Rscript

# Read-only verification of saved EMA weights and their fixed-bank validation loss.
# Usage: Rscript validate_ddpm_checkpoint.R [seed ...]
# Defaults to the prespecified primary fit. Results are JSON on standard output.
# JTSA_DDPM_FIT_DIR points to existing checkpoint/history/registry files.
# No training, checkpoint selection, evaluation-data read or artifact write occurs.

options(stringsAsFactors = FALSE)
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
source(file.path(script_directory, "ddpm_model.R"))
config_path <- file.path(script_directory, "ddpm_config.json")
config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
arguments <- commandArgs(trailingOnly = TRUE)
seeds <- if (length(arguments)) as.integer(arguments) else config$primary_training_seed
stopifnot(all(seeds %in% config$training_seeds))
default_fit_directory <- file.path(script_directory, "results")
fit_directory <- Sys.getenv("JTSA_DDPM_FIT_DIR", unset = default_fit_directory)
code_directory <- script_directory
data_directory <- file.path(code_directory, "data")
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
training_path <- file.path(data_directory, "training_returns_scaled.csv")
validation_path <- file.path(data_directory, "validation_returns_scaled.csv")
training <- as.matrix(read.csv(training_path)[, config$series])
validation <- as.matrix(read.csv(validation_path)[, config$series])
torch::torch_set_num_threads(config$cpu_threads)
schedule <- ddpm_schedule(config$diffusion_steps, config$cosine_offset, config$maximum_beta)
set.seed(config$validation_noise_seed)
starts <- sample.int(nrow(validation) - config$path_length + 1L,
                     config$validation_windows, replace = TRUE)
steps <- sample.int(config$diffusion_steps, config$validation_windows, replace = TRUE)
torch::torch_manual_seed(config$validation_noise_seed)
clean <- ddpm_window_tensor(validation, starts, config$path_length)
noise <- torch::torch_randn_like(clean)
alpha <- torch::torch_tensor(array(schedule$alpha_bar[steps], c(config$validation_windows, 1L, 1L)))
noisy <- alpha$sqrt() * clean + (1 - alpha)$sqrt() * noise
features <- torch::torch_tensor(ddpm_time_features(steps, config$time_embedding_dimension),
                                 dtype = torch::torch_float())
checks <- lapply(seeds, function(seed) {
  prefix <- file.path(fit_directory, paste0("ddpm_", seed))
  checkpoint_path <- paste0(prefix, "_checkpoint.pt")
  before <- sha256(checkpoint_path)
  checkpoint <- torch::torch_load(checkpoint_path)
  registry <- jsonlite::read_json(paste0(prefix, "_training_registry.json"), simplifyVector = TRUE)
  history <- read.csv(paste0(prefix, "_training.csv"))
  stopifnot(identical(history$step, as.integer(seq.int(config$validation_interval,
              config$maximum_training_steps, by = config$validation_interval))),
            all(history$training_seed == seed),
            identical(checkpoint$config, config), checkpoint$training_seed == seed,
            checkpoint$selected_step == history$step[which.min(history$validation_noise_mse)],
            max(abs(history$best_validation_noise_mse - cummin(history$validation_noise_mse))) < 1e-12,
            identical(registry$checkpoint_sha256, before),
            identical(registry$configuration_sha256, sha256(config_path)),
            identical(registry$model_code_sha256, sha256(file.path(script_directory, "ddpm_model.R"))),
            identical(registry$training_sha256, sha256(training_path)),
            identical(registry$validation_sha256, sha256(validation_path)),
            max(abs(checkpoint$lower - apply(training, 2L, min))) < 1e-12,
            max(abs(checkpoint$upper - apply(training, 2L, max))) < 1e-12)
  model <- ddpm_make_network(config)
  model$load_state_dict(checkpoint$state_dict)
  model$eval()
  losses <- numeric()
  torch::with_no_grad({
    for (first in seq.int(1L, config$validation_windows, by = config$batch_size)) {
      last <- min(config$validation_windows, first + config$batch_size - 1L)
      prediction <- model(noisy[first:last, , ], features[first:last, ])
      losses <- c(losses, torch::nnf_mse_loss(prediction, noise[first:last, , ])$item())
    }
  })
  actual <- mean(losses)
  difference <- abs(actual - checkpoint$validation_loss)
  # The extra fits used one CPU thread. Permit float32 reduction rounding when
  # their checkpoints are checked here using the primary three-thread setting.
  stopifnot(difference < 1e-7, identical(before, sha256(checkpoint_path)))
  list(training_seed = seed, status = "PASS", checkpoint_sha256 = before,
       validation_evaluations = nrow(history), training_updates = max(history$step),
       selected_step = checkpoint$selected_step,
       recorded_validation_noise_mse = checkpoint$validation_loss,
       recomputed_validation_noise_mse = actual,
       absolute_difference = difference, checkpoint_unchanged = TRUE,
       training_registry_status = registry$status)
})
cat(jsonlite::toJSON(list(status = "PASS", evaluation_data_read = FALSE,
                         model_training_repeated = FALSE, checks = checks),
                     pretty = TRUE, auto_unbox = TRUE, digits = 16), "\n")
