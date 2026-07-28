#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript.", call. = FALSE)
root <- dirname(normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE))
output <- file.path(root, "reproduced_results")

if (file.exists(output)) {
  stop("reproduced_results already exists; move it before starting a new run.",
       call. = FALSE)
}
dir.create(output)

rscript <- file.path(R.home("bin"), "Rscript")

run_program <- function(script, variables) {
  old <- Sys.getenv(names(variables), unset = NA_character_)
  on.exit({
    for (name in names(variables)) {
      if (is.na(old[[name]])) {
        Sys.unsetenv(name)
      } else {
        do.call(Sys.setenv, setNames(list(old[[name]]), name))
      }
    }
  }, add = TRUE)
  do.call(Sys.setenv, as.list(variables))
  status <- system2(rscript, shQuote(file.path(root, script)))
  if (!identical(status, 0L)) {
    stop(script, " failed with exit status ", status, ".", call. = FALSE)
  }
}

selection_dir <- file.path(output, "nnar_selection")
run_program(
  "run_nnar_validation_selection.R",
  c(JTSA_NNAR_SELECTION_OUTPUT_DIR = selection_dir)
)
run_program(
  "run_simulation.R",
  c(JTSA_MC_OUTPUT_DIR = file.path(output, "monte_carlo"))
)
run_program(
  "run_simulation_extensions.R",
  c(JTSA_SIM_EXTENSION_OUTPUT_DIR =
      file.path(output, "simulation_extensions"))
)
run_program(
  "run_fx.R",
  c(
    JTSA_NNAR_SELECTION_DIR = selection_dir,
    JTSA_FX_OUTPUT_DIR = file.path(output, "fx")
  )
)

message("Replication complete: ", output)
