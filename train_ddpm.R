#!/usr/bin/env Rscript

# Fit the diffusion generator using only the training and validation periods.
# Usage: Rscript train_ddpm.R [training_seed] [smoke]
# JTSA_DDPM_OUTPUT_DIR selects the destination for a new training run.

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(VECLIB_MAXIMUM_THREADS = "3", OPENBLAS_NUM_THREADS = "3", OMP_NUM_THREADS = "3")
arguments <- commandArgs(trailingOnly = TRUE)
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
setwd(script_directory)
stopifnot(requireNamespace("torch", quietly = TRUE), requireNamespace("jsonlite", quietly = TRUE))
source("ddpm_model.R")
config <- jsonlite::read_json("ddpm_config.json", simplifyVector = TRUE)
training_seed <- if (length(arguments)) as.integer(arguments[1L]) else config$primary_training_seed
smoke <- length(arguments) > 1L && identical(arguments[2L], "smoke")
if (!training_seed %in% config$training_seeds && !smoke) stop("Undeclared training seed.")
code_directory <- script_directory
data_directory <- file.path(script_directory, "data")
output_directory <- Sys.getenv("JTSA_DDPM_OUTPUT_DIR",
                               file.path(script_directory, "reproduced_results"))
dir.create(output_directory, recursive = TRUE, showWarnings = FALSE)
training_path <- file.path(data_directory, "training_returns_scaled.csv")
validation_path <- file.path(data_directory, "validation_returns_scaled.csv")
training_data <- read.csv(training_path, check.names = FALSE)
validation_data <- read.csv(validation_path, check.names = FALSE)
stopifnot(identical(unique(training_data$role), "training"),
          identical(unique(validation_data$role), "validation"))
training <- as.matrix(training_data[, config$series])
validation <- as.matrix(validation_data[, config$series])
stopifnot(nrow(training) == 5784L, all(is.finite(training)), all(is.finite(validation)))

default_threads <- if (training_seed == config$primary_training_seed) config$cpu_threads else 1L
runtime_threads <- as.integer(Sys.getenv("JTSA_DDPM_THREADS", unset = default_threads))
stopifnot(length(runtime_threads) == 1L, is.finite(runtime_threads), runtime_threads >= 1L)
torch::torch_set_num_threads(runtime_threads)
torch::torch_manual_seed(training_seed)
set.seed(training_seed)
model <- ddpm_make_network(config)
ema_model <- ddpm_make_network(config)
ema_model$load_state_dict(model$state_dict())
optimizer <- torch::optim_adamw(model$parameters, lr = config$learning_rate,
                              weight_decay = config$weight_decay)
schedule <- ddpm_schedule(config$diffusion_steps, config$cosine_offset, config$maximum_beta)
parameter_count <- sum(vapply(model$parameters, function(x) prod(x$shape), numeric(1L)))
lower <- apply(training, 2L, min)
upper <- apply(training, 2L, max)

# The validation noise bank is identical across checkpoints and training seeds.
# It contains no observations from the primary evaluation period.
set.seed(config$validation_noise_seed)
validation_starts <- sample.int(nrow(validation) - config$path_length + 1L,
                                config$validation_windows, replace = TRUE)
validation_steps <- sample.int(config$diffusion_steps,
                                config$validation_windows, replace = TRUE)
torch::torch_manual_seed(config$validation_noise_seed)
validation_clean <- ddpm_window_tensor(validation, validation_starts, config$path_length)
validation_noise <- torch::torch_randn_like(validation_clean)
validation_alpha <- torch::torch_tensor(array(schedule$alpha_bar[validation_steps],
                                              c(config$validation_windows, 1L, 1L)))
validation_noisy <- validation_alpha$sqrt() * validation_clean +
  (1 - validation_alpha)$sqrt() * validation_noise
validation_features <- torch::torch_tensor(ddpm_time_features(validation_steps,
                                          config$time_embedding_dimension), dtype = torch::torch_float())
validation_loss <- function(network) {
  network$eval()
  losses <- numeric()
  torch::with_no_grad({
    for (first in seq.int(1L, config$validation_windows, by = config$batch_size)) {
      last <- min(config$validation_windows, first + config$batch_size - 1L)
      prediction <- network(validation_noisy[first:last, , ], validation_features[first:last, ])
      losses <- c(losses, torch::nnf_mse_loss(prediction, validation_noise[first:last, , ])$item())
    }
  })
  mean(losses)
}

set.seed(training_seed)
torch::torch_manual_seed(training_seed)
steps <- if (smoke) 20L else config$maximum_training_steps
prefix <- file.path(output_directory,
                    paste0(if (smoke) "smoke_" else "", "ddpm_", training_seed))
log_path <- paste0(prefix, "_training.csv")
checkpoint_path <- paste0(prefix, "_checkpoint.pt")
registry_path <- paste0(prefix, "_training_registry.json")
if (any(file.exists(c(log_path, checkpoint_path, registry_path)))) {
  stop("Training artifacts already exist. Preserve them or use a new declared run.")
}
started <- Sys.time()
best_loss <- Inf
best_step <- NA_integer_
history <- list()
batch_losses <- numeric()
cat(sprintf("Start seed %d: %d parameters; %d steps; %d CPU threads.\n",
            training_seed, parameter_count, steps, runtime_threads))
flush.console()
for (iteration in seq_len(steps)) {
  model$train()
  starts <- sample.int(nrow(training) - config$path_length + 1L, config$batch_size, replace = TRUE)
  diffusion_step <- sample.int(config$diffusion_steps, config$batch_size, replace = TRUE)
  clean <- ddpm_window_tensor(training, starts, config$path_length)
  noise <- torch::torch_randn_like(clean)
  cumulative_alpha <- torch::torch_tensor(array(schedule$alpha_bar[diffusion_step],
                                               c(config$batch_size, 1L, 1L)))
  noisy <- cumulative_alpha$sqrt() * clean + (1 - cumulative_alpha)$sqrt() * noise
  features <- torch::torch_tensor(ddpm_time_features(diffusion_step,
                                   config$time_embedding_dimension), dtype = torch::torch_float())
  optimizer$zero_grad()
  prediction <- model(noisy, features)
  loss <- torch::nnf_mse_loss(prediction, noise)
  if (!is.finite(loss$item())) stop("Nonfinite diffusion training loss.")
  loss$backward()
  torch::nn_utils_clip_grad_norm_(model$parameters, max_norm = config$gradient_norm_limit)
  optimizer$step()
  ddpm_update_ema(ema_model, model, config$ema_decay)
  batch_losses <- c(batch_losses, loss$item())
  if (iteration %% config$validation_interval == 0L || iteration == steps) {
    current_validation <- validation_loss(ema_model)
    selected <- current_validation < best_loss
    if (selected) {
      best_loss <- current_validation
      best_step <- iteration
      torch::torch_save(list(
        state_dict = ema_model$state_dict(), config = config,
        training_seed = training_seed, selected_step = iteration,
        validation_loss = best_loss, lower = lower, upper = upper,
        parameter_count = parameter_count
      ), checkpoint_path)
    }
    elapsed <- as.numeric(difftime(Sys.time(), started, units = "secs"))
    row <- data.frame(training_seed = training_seed, step = iteration,
                      training_noise_mse = mean(batch_losses), validation_noise_mse = current_validation,
                      best_validation_noise_mse = best_loss, selected = selected,
                      elapsed_seconds = elapsed)
    history[[length(history) + 1L]] <- row
    write.csv(do.call(rbind, history), log_path, row.names = FALSE)
    cat(sprintf("seed=%d step=%d train=%.6f validation=%.6f best_step=%d elapsed=%.1fs\n",
                training_seed, iteration, mean(batch_losses), current_validation, best_step, elapsed))
    flush.console()
    batch_losses <- numeric()
  }
}
registry <- list(
  status = if (smoke) "SMOKE_ONLY" else "PASS",
  model = config$model_id, training_seed = training_seed,
  primary = training_seed == config$primary_training_seed,
  parameter_count = parameter_count, executed_steps = steps,
  selected_step = best_step, selected_validation_noise_mse = best_loss,
  configuration_sha256 = digest::digest(file = "ddpm_config.json", algo = "sha256"),
  model_code_sha256 = digest::digest(file = "ddpm_model.R", algo = "sha256"),
  training_sha256 = digest::digest(file = training_path, algo = "sha256"),
  validation_sha256 = digest::digest(file = validation_path, algo = "sha256"),
  checkpoint_sha256 = digest::digest(file = checkpoint_path, algo = "sha256"),
  selection_target = config$checkpoint_rule,
  isolation_audit = list(training_only_parameter_fit = TRUE,
                          validation_only_checkpoint_selection = TRUE,
                          evaluation_period_read = FALSE),
  runtime = list(R = R.version.string, torch = as.character(packageVersion("torch")),
                 device = "CPU", threads = runtime_threads),
  elapsed_seconds = as.numeric(difftime(Sys.time(), started, units = "secs"))
)
jsonlite::write_json(registry, registry_path, pretty = TRUE, auto_unbox = TRUE, digits = 16)
capture.output(sessionInfo(), file = paste0(prefix, "_session.txt"))
cat("Training complete.\n")
