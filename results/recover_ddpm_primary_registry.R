#!/usr/bin/env Rscript

# Recover metadata for the completed primary fit without fitting or selecting again.
# The original process completed 8,000 updates but exited with code 1 while parsing
# its final registry expression. Its log and selected checkpoint remain unchanged.
# This one-off recovery is intentionally distinct from a clean training run.

options(stringsAsFactors = FALSE, warn = 1)
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
script_directory <- dirname(normalizePath(sub("^--file=", "", script_argument)))
setwd(script_directory)
source("ddpm_model.R")
config <- jsonlite::read_json("ddpm_config.json", simplifyVector = TRUE)
code_directory <- Sys.getenv("JTSA_CODE_DIR", unset = file.path(script_directory, "..", "r_code"))
data_directory <- file.path(code_directory, "data", "processed")
prefix <- paste0("ddpm_", config$primary_training_seed)
registry_path <- paste0(prefix, "_training_registry.json")
if (file.exists(registry_path)) stop("The recovered registry already exists; preserve it.")
sha256 <- function(path) digest::digest(file = path, algo = "sha256")
configuration_hash <- sha256("ddpm_config.json")
model_hash <- sha256("ddpm_model.R")
stopifnot(configuration_hash == "b24274bab949de0349369457d09f38e2a3f8b741b9937f1b56d52547baec9993",
          model_hash == "f6b6b1ddc265f211ef3a7a88f77af51d9f6718eed5b58efb8b728d596c1f0134")
training_path <- file.path(data_directory, "training_returns_scaled.csv")
validation_path <- file.path(data_directory, "validation_returns_scaled.csv")
training_data <- read.csv(training_path, check.names = FALSE)
validation_data <- read.csv(validation_path, check.names = FALSE)
training <- as.matrix(training_data[, config$series])
validation <- as.matrix(validation_data[, config$series])
stopifnot(identical(unique(training_data$role), "training"),
          identical(unique(validation_data$role), "validation"))
history_path <- paste0(prefix, "_training.csv")
original_log_path <- paste0(prefix, "_run.log")
checkpoint_path <- paste0(prefix, "_checkpoint.pt")
history <- read.csv(history_path)
original_log <- readLines(original_log_path)
expected_steps <- seq.int(config$validation_interval, config$maximum_training_steps,
                          by = config$validation_interval)
stopifnot(identical(history$step, as.integer(expected_steps)),
          nrow(history) == 32L,
          all(history$training_seed == config$primary_training_seed),
          all(is.finite(history$training_noise_mse)),
          all(is.finite(history$validation_noise_mse)),
          all(diff(history$elapsed_seconds) > 0),
          any(grepl("step=8000", original_log, fixed = TRUE)),
          any(grepl("unexpected ','", original_log, fixed = TRUE)),
          identical(tail(original_log, 1L), "Execution halted"))
checkpoint_hash_before <- sha256(checkpoint_path)
checkpoint <- torch::torch_load(checkpoint_path)
best_row <- which.min(history$validation_noise_mse)
stopifnot(identical(checkpoint$config, config),
          checkpoint$training_seed == config$primary_training_seed,
          checkpoint$selected_step == history$step[best_row],
          checkpoint$selected_step == 2250L,
          abs(checkpoint$validation_loss - history$validation_noise_mse[best_row]) < 1e-12,
          max(abs(history$best_validation_noise_mse - cummin(history$validation_noise_mse))) < 1e-12,
          identical(history$selected, c(TRUE, diff(cummin(history$validation_noise_mse)) < 0)),
          max(abs(checkpoint$lower - apply(training, 2L, min))) < 1e-12,
          max(abs(checkpoint$upper - apply(training, 2L, max))) < 1e-12)

# Independently reconstruct the original fixed validation bank and recompute its
# loss from the saved EMA weights. No primary evaluation observations are read.
torch::torch_set_num_threads(config$cpu_threads)
network <- ddpm_make_network(config)
network$load_state_dict(checkpoint$state_dict)
network$eval()
parameter_count <- sum(vapply(network$parameters, function(x) prod(x$shape), numeric(1L)))
stopifnot(parameter_count == checkpoint$parameter_count, parameter_count == 48838L)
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
losses <- numeric()
torch::with_no_grad({
  for (first in seq.int(1L, config$validation_windows, by = config$batch_size)) {
    last <- min(config$validation_windows, first + config$batch_size - 1L)
    prediction <- network(noisy[first:last, , ], features[first:last, ])
    losses <- c(losses, torch::nnf_mse_loss(prediction, noise[first:last, , ])$item())
  }
})
recomputed_loss <- mean(losses)
loss_difference <- abs(recomputed_loss - checkpoint$validation_loss)
stopifnot(loss_difference < 1e-10, identical(sha256(checkpoint_path), checkpoint_hash_before))

# The two clean additional-run registries provide independent, contemporaneous
# evidence for the same frozen configuration/model/data used in all three fits.
for (seed in setdiff(config$training_seeds, config$primary_training_seed)) {
  other <- jsonlite::read_json(paste0("ddpm_", seed, "_training_registry.json"), simplifyVector = TRUE)
  stopifnot(identical(other$status, "PASS"),
            identical(other$configuration_sha256, configuration_hash),
            identical(other$model_code_sha256, model_hash),
            identical(other$training_sha256, sha256(training_path)),
            identical(other$validation_sha256, sha256(validation_path)))
}
audit <- list(
  status = "PASS", metadata_recovered = TRUE,
  original_training_process_exit_code = 1L,
  original_process_completed_cleanly = FALSE,
  original_exit_evidence = "Execution tool session 88188 returned exit_code 1; the preserved original log ends with a parse error and Execution halted.",
  failure_stage = "After the step-8000 history/log write, while parsing the final training-registry expression.",
  suspected_cause = "The training script was edited during the running primary process to allow a runtime CPU-thread override for additional fits; this may have disturbed incremental parsing. The parser mechanism is not independently established.",
  scientific_configuration_changed = FALSE, fitting_repeated = FALSE,
  selection_repeated_or_changed = FALSE,
  verification_time_utc = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  verified_training_updates = max(history$step),
  verified_validation_evaluations = nrow(history),
  validation_bank_windows = config$validation_windows,
  selected_step = checkpoint$selected_step,
  recorded_validation_noise_mse = checkpoint$validation_loss,
  independently_recomputed_validation_noise_mse = recomputed_loss,
  validation_loss_absolute_difference = loss_difference,
  validation_loss_agrees = TRUE, checkpoint_loadable = TRUE,
  checkpoint_unchanged_after_verification = TRUE,
  original_training_log_sha256 = sha256(original_log_path),
  original_training_history_sha256 = sha256(history_path),
  configuration_sha256 = configuration_hash, model_code_sha256 = model_hash,
  training_sha256 = sha256(training_path), validation_sha256 = sha256(validation_path),
  checkpoint_sha256 = checkpoint_hash_before,
  recovery_script_sha256 = sha256("recover_ddpm_primary_registry.R"),
  final_training_script_sha256 = sha256("train_ddpm.R"),
  evaluation_period_read = FALSE,
  elapsed_time_interpretation = "The elapsed_seconds field is the final recorded step-8000 elapsed time; original process completion time was not captured."
)
audit_path <- paste0(prefix, "_metadata_recovery.json")
jsonlite::write_json(audit, audit_path, pretty = TRUE, auto_unbox = TRUE, digits = 16)
registry <- list(
  status = "RECOVERED_METADATA_PASS", metadata_recovered = TRUE,
  model = config$model_id, training_seed = config$primary_training_seed, primary = TRUE,
  parameter_count = parameter_count, executed_steps = max(history$step),
  selected_step = checkpoint$selected_step,
  selected_validation_noise_mse = checkpoint$validation_loss,
  configuration_sha256 = configuration_hash, model_code_sha256 = model_hash,
  training_sha256 = sha256(training_path), validation_sha256 = sha256(validation_path),
  checkpoint_sha256 = checkpoint_hash_before,
  selection_target = config$checkpoint_rule,
  isolation_audit = list(training_only_parameter_fit = TRUE,
                        validation_only_checkpoint_selection = TRUE,
                        evaluation_period_read = FALSE),
  runtime = list(R = R.version.string, torch = as.character(packageVersion("torch")),
                 device = "CPU", threads = config$cpu_threads,
                 provenance = "Three training threads are stated in the preserved original log; R/torch versions were verified during metadata recovery in the unchanged environment."),
  elapsed_seconds = tail(history$elapsed_seconds, 1L),
  elapsed_seconds_source = "Last recorded training step, not original process completion.",
  original_training_process_exit_code = 1L,
  recovery_record_file = basename(audit_path),
  recovery_record_sha256 = sha256(audit_path),
  recovery = audit
)
jsonlite::write_json(registry, registry_path, pretty = TRUE, auto_unbox = TRUE, digits = 16)
capture.output(sessionInfo(), file = paste0(prefix, "_recovery_session.txt"))
print(audit[c("status", "verified_training_updates", "verified_validation_evaluations",
              "selected_step", "independently_recomputed_validation_noise_mse",
              "validation_loss_absolute_difference", "checkpoint_sha256")])
