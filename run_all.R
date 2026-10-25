#!/usr/bin/env Rscript

# Reproduce every reported component into one fresh, flat output directory.
# Individual runners can be used separately to resume a long simulation.
options(stringsAsFactors = FALSE, warn = 1)
script_argument <- grep("^--file=", commandArgs(FALSE), value = TRUE)
if (length(script_argument) != 1L) stop("Run with Rscript.", call. = FALSE)
root <- dirname(normalizePath(sub("^--file=", "", script_argument), mustWork = TRUE))
output <- file.path(root, "reproduced_results")
packages <- c("digest", "jsonlite", "nnet", "ranger", "torch")
missing <- packages[!vapply(packages, requireNamespace, logical(1L), quietly = TRUE)]
if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "))
if (!torch::torch_is_installed()) stop("Install the native backend with torch::install_torch().")
if (file.exists(output)) stop("reproduced_results already exists; choose individual runners to resume.")
dir.create(output)
rscript <- file.path(R.home("bin"), "Rscript")

run_program <- function(script, variables = character(), arguments = character()) {
  previous <- Sys.getenv(names(variables), unset = NA_character_)
  on.exit({
    for (name in names(variables)) {
      if (is.na(previous[[name]])) Sys.unsetenv(name)
      else do.call(Sys.setenv, setNames(list(previous[[name]]), name))
    }
  }, add = TRUE)
  if (length(variables)) do.call(Sys.setenv, as.list(variables))
  status <- system2(rscript, c(shQuote(file.path(root, script)), shQuote(arguments)))
  if (!identical(status, 0L)) stop(script, " failed with exit status ", status, ".")
}

run_program("prepare_data.R", arguments = "--verify-only")
run_program("run_nnar_validation_selection.R", c(JTSA_NNAR_SELECTION_OUTPUT_DIR = output))
run_program("run_simulation.R", c(JTSA_MC_OUTPUT_DIR = output))
run_program("run_simulation_extensions.R", c(JTSA_SIM_EXTENSION_OUTPUT_DIR = output))
run_program("run_revision_simulations.R", c(JTSA_REVISION_OUTPUT = output))
run_program("run_revision_simulations.R",
            c(JTSA_REVISION_OUTPUT = output,
              JTSA_REVISION_CONFIG = "revision_sensitivity_amendment.json"))
run_program("summarize_revision_simulations.R", c(JTSA_REVISION_OUTPUT = output))
run_program("run_fx.R", c(JTSA_NNAR_SELECTION_DIR = output, JTSA_FX_OUTPUT_DIR = output))

# The first seed is the primary fit; the others are prespecified descriptive checks.
diffusion <- jsonlite::read_json(file.path(root, "ddpm_config.json"), simplifyVector = TRUE)
for (seed in diffusion$training_seeds) {
  threads <- if (seed == diffusion$primary_training_seed) "3" else "1"
  run_program("train_ddpm.R",
              c(JTSA_DDPM_OUTPUT_DIR = output, JTSA_DDPM_THREADS = threads),
              arguments = as.character(seed))
}
run_program("evaluate_ddpm.R", c(JTSA_DDPM_FIT_DIR = output, JTSA_DDPM_OUTPUT_DIR = output))
run_program("combine_fx_results.R", c(JTSA_RESULTS_DIR = output))
message("Replication complete: ", output)
