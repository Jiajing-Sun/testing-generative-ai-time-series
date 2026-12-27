#!/usr/bin/env Rscript

# The three autoregressive results were known when we added the diffusion fit.
# The four-way adjustment is a sensitivity check on the primary sample.
# Extra diffusion seeds remain descriptive and never select the primary model.
options(stringsAsFactors = FALSE, warn = 1)
script <- sub("^--file=", "", grep("^--file=", commandArgs(), value = TRUE))
root <- dirname(normalizePath(script))
directory <- Sys.getenv("JTSA_RESULTS_DIR", file.path(root, "reproduced_results"))
configuration <- jsonlite::read_json(file.path(root, "ddpm_config.json"),
                                     simplifyVector = TRUE)
read_result <- function(name) read.csv(file.path(directory, name), check.names = FALSE)
original <- read_result("fx_results.csv")
original <- original[original$sample == "CORE", ]
stopifnot(nrow(original) == 3L, all(original$status == "SUCCESS"),
          setequal(original$model, c("VAR_RB", "RF_AR", "NNAR_RB")))
diffusion <- do.call(rbind, lapply(configuration$training_seeds, function(seed) {
  row <- read_result(paste0("ddpm_", seed, "_results.csv"))
  stopifnot(nrow(row) == 1L, row$status == "SUCCESS", row$training_seed == seed)
  row
}))
primary <- diffusion[diffusion$training_seed == configuration$primary_training_seed, ]
stopifnot(nrow(primary) == 1L, isTRUE(primary$inferential))
columns <- c("model", "observed_blocks", "generated_blocks", "mmd",
             "statistic", "p_value")
family <- rbind(original[, columns], primary[, columns])
stopifnot(nrow(family) == 4L, !anyDuplicated(family$model),
          all(family$observed_blocks == 466L), all(family$generated_blocks == 495L))
family$family_size <- 4L
family$adjusted_p_value <- pmin(1, family$family_size * family$p_value)
family$reject_family_0_05 <- family$adjusted_p_value <= 0.05
write.csv(family, file.path(directory, "fx_primary_family.csv"), row.names = FALSE)

diagnostics <- read_result("fx_diagnostics_summary.csv")
diagnostics <- diagnostics[diagnostics$sample == "CORE", ]
diffusion_diagnostics <- read_result(paste0("ddpm_", configuration$primary_training_seed,
                                           "_diagnostics_summary.csv"))
stopifnot(identical(names(diagnostics), names(diffusion_diagnostics)))
write.csv(rbind(diagnostics, diffusion_diagnostics),
          file.path(directory, "fx_primary_diagnostics.csv"), row.names = FALSE)

metric <- function(family_name, field = "aggregate_discrepancy") {
  row <- diffusion_diagnostics[diffusion_diagnostics$family == family_name, ]
  stopifnot(nrow(row) == 1L)
  row[[field]]
}
horizons <- read_result(paste0("ddpm_", configuration$primary_training_seed, "_horizons.csv"))
horizon_mmd <- function(horizon) {
  row <- horizons[horizons$horizon == horizon, ]
  stopifnot(nrow(row) == 1L)
  sprintf("%.4f", row$mmd)
}
values <- c(
  DDPMMMD = sprintf("%.4f", primary$mmd),
  DDPMPermutationMMD = sprintf("%.4f", primary$permutation_mmd),
  DDPMHorizonZero = horizon_mmd(0L),
  DDPMHorizonOne = horizon_mmd(1L),
  DDPMStatistic = sprintf("%.3f", primary$statistic),
  DDPMRawP = sprintf("%.3f", primary$p_value),
  DDPMAdjustedP = sprintf("%.3f", pmin(1, 4 * primary$p_value)),
  # The decision column in Table 4 reports the individual test.
  DDPMDecision = if (primary$p_value <= 0.05) "Reject" else "Do not reject",
  DDPMSelectedStep = as.character(primary$selected_training_step),
  DDPMValidationMSE = sprintf("%.4f", primary$validation_noise_mse),
  DDPMMeanKS = sprintf("%.3f", metric("marginal_distribution")),
  DDPMMaxKS = sprintf("%.3f", metric("marginal_distribution", "maximum_absolute_discrepancy")),
  DDPMReturnACF = sprintf("%.3f", metric("return_acf")),
  DDPMSquaredACF = sprintf("%.3f", metric("squared_return_acf")),
  DDPMCorrelation = sprintf("%.3f", metric("cross_currency_correlation")),
  DDPMTail = sprintf("%.3f", 100 * metric("lower_tail_coexceedance")),
  DDPMDuration = sprintf("%.3f", metric("volatility_state_duration"))
)
writeLines(sprintf("\\newcommand{\\%s}{%s}", names(values), values),
           file.path(directory, "generated_ddpm_values.tex"))
seed_rows <- vapply(seq_len(nrow(diffusion)), function(i) {
  row <- diffusion[i, ]
  role <- if (row$training_seed == configuration$primary_training_seed) "Primary" else "Descriptive"
  sprintf("%d (%s) & %d & %.4f & %.4f & %.3f \\\\",
          row$training_seed, role, row$selected_training_step,
          row$validation_noise_mse, row$mmd, row$p_value)
}, character(1L))
writeLines(seed_rows, file.path(directory, "generated_ddpm_seed_rows.tex"))
marginal <- read_result(paste0("ddpm_", configuration$primary_training_seed,
                              "_diagnostics_marginal.csv"))
marginal <- marginal[match(configuration$series, marginal$series), ]
stopifnot(nrow(marginal) == 6L, !anyNA(marginal$ks_distance))
marginal_values <- c("2018--2020", "TCN--DDPM", sprintf("%.3f", marginal$ks_distance))
marginal_row <- paste0(paste(sprintf("\\rev{%s}", marginal_values), collapse = " & "), " \\\\")
writeLines(marginal_row, file.path(directory, "generated_ddpm_marginal_row.tex"))
write.csv(diffusion, file.path(directory, "ddpm_all_results.csv"), row.names = FALSE)
message("Four-model family, diagnostics, and diffusion table rows: PASS")
