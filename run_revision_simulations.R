#!/usr/bin/env Rscript
# Run and resume the frozen revised Monte Carlo design.
# Run: Rscript run_revision_simulations.R
# Portable fallback: JTSA_USE_ACCELERATE=0 Rscript run_revision_simulations.R
# Developer checks must use JTSA_REVISION_PHASE=check and a separate output path.
options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(VECLIB_MAXIMUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', OMP_NUM_THREADS = '1')
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
analysis_dir <- dirname(normalizePath(script)); setwd(analysis_dir)
source('mmd_two_source.R'); source('revision_simulation_helpers.R')
config_file <- Sys.getenv('JTSA_REVISION_CONFIG', 'revision_simulation_config.json')
config <- jsonlite::read_json(config_file, simplifyVector = TRUE)
config_sha256 <- digest::digest(file = config_file, algo = 'sha256')
code_sha256 <- digest::digest(file = 'revision_simulation_helpers.R', algo = 'sha256')
ROOT_SEED <- as.integer(config$root_seed)
backend <- revision_initialize_blas()
phase <- Sys.getenv('JTSA_REVISION_PHASE', 'formal')
replications <- as.integer(Sys.getenv('JTSA_REVISION_REPLICATIONS', config$replications_per_cell))
workers <- as.integer(Sys.getenv('JTSA_REVISION_WORKERS', config$workers))
if (phase == 'formal' && replications != config$replications_per_cell)
  stop('Formal replication count must equal the frozen configuration.')
output_dir <- Sys.getenv('JTSA_REVISION_OUTPUT', file.path(analysis_dir, 'reproduced_results'))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_prefix <- if (is.null(config$output_prefix)) 'revision_simulation' else config$output_prefix
replication_file <- file.path(output_dir, paste0(output_prefix, '_replications.csv'))
registry_file <- file.path(output_dir, paste0(output_prefix, '_registry.json'))
P <- as.integer(config$maximum_horizon); ell <- as.integer(config$anchors_per_path)
B <- as.integer(config$bootstrap_draws)

settings_for <- function(design, Te) {
  settings <- if (Te == config$sensitivity_sample_length && design %in% config$sensitivity_designs)
    expand.grid(sigma_multiplier = config$sigma_multipliers,
                bandwidth_multiplier = config$bandwidth_multipliers)
  else data.frame(sigma_multiplier = 1, bandwidth_multiplier = 1)
  if (isTRUE(config$exclude_baseline))
    settings <- settings[!(settings$sigma_multiplier == 1 & settings$bandwidth_multiplier == 1), , drop = FALSE]
  settings
}
key <- function(design, Te, replication, sigma_multiplier, bandwidth_multiplier)
  paste(design, Te, replication, sigma_multiplier, bandwidth_multiplier, sep = '|')
existing_keys <- character()
if (file.exists(replication_file)) {
  existing <- read.csv(replication_file)
  stopifnot(all(existing$config_sha256 == config_sha256), all(existing$code_sha256 == code_sha256), all(existing$phase == phase))
  existing_keys <- with(existing, key(design, Te, replication, sigma_multiplier, bandwidth_multiplier))
  stopifnot(!anyDuplicated(existing_keys))
  rm(existing)
}
tasks <- list()
for (Te in config$sample_lengths) for (design in config$designs) {
  settings <- settings_for(design, Te)
  missing <- vapply(seq_len(replications), function(r)
    !all(key(design, Te, r, settings$sigma_multiplier, settings$bandwidth_multiplier) %in% existing_keys), logical(1))
  indices <- which(missing)
  if (length(indices)) for (chunk in split(indices, ceiling(seq_along(indices) / config$checkpoint_replications_per_worker)))
    tasks[[length(tasks) + 1L]] <- list(design = design, Te = Te, replications = chunk)
}

run_bank <- function(design, Te, replication) {
  settings <- settings_for(design, Te)
  settings <- settings[!key(design, Te, replication, settings$sigma_multiplier, settings$bandwidth_multiplier) %in% existing_keys, , drop = FALSE]
  if (!nrow(settings)) return(NULL)
  start <- proc.time()[['elapsed']]
  bank <- try(revision_bank(design, Te, P, ell, replication, phase), silent = TRUE)
  if (inherits(bank, 'try-error')) stop(bank)
  d <- ncol(bank$observed)
  sigma0_squared <- 2 * qchisq(0.5, d * (P + 1L))
  b0 <- max(2L * (P + 1L), floor(bank$n^0.25))
  data_hash <- digest::digest(list(bank$observed, bank$generated, bank$anchors), algo = 'sha256')
  rows <- vector('list', nrow(settings)); grams <- new.env(parent = emptyenv())
  for (i in seq_len(nrow(settings))) {
    setting <- settings[i, ]; sigma_squared <- sigma0_squared * setting$sigma_multiplier^2
    bandwidth <- as.integer(ceiling(b0 * setting$bandwidth_multiplier))
    test_start <- proc.time()[['elapsed']]
    answer <- tryCatch({
      gram_key <- as.character(setting$sigma_multiplier)
      if (!exists(gram_key, grams, inherits = FALSE))
        assign(gram_key, revision_cluster_gram(bank$observed_blocks, bank$generated_blocks, bank$path_ids, sigma_squared), grams)
      revision_test_from_gram(get(gram_key, grams), bank$n, bank$M, ell, B, bandwidth, bank$label)
    }, error = function(e) e)
    ok <- !inherits(answer, 'error')
    rows[[i]] <- data.frame(study_id = config$study_id, phase, config_sha256, code_sha256,
      design, null = substr(design, 1, 1) == 'S', Te, d, n = bank$n, M = bank$M, ell, N = bank$M * ell,
      P, B, sigma_multiplier = setting$sigma_multiplier, bandwidth_multiplier = setting$bandwidth_multiplier,
      sigma_squared, bandwidth, replication, seed_label = bank$label, data_sha256 = data_hash,
      status = if (ok) 'valid' else 'failed',
      p_value = if (ok) answer$p_value else NA_real_,
      reject = if (ok) answer$p_value <= config$alpha else NA,
      mmd_squared = if (ok) answer$mmd_squared else NA_real_,
      statistic = if (ok) answer$statistic else NA_real_,
      exceedances = if (ok) answer$exceedances else NA_integer_,
      test_elapsed_seconds = proc.time()[['elapsed']] - test_start,
      error = if (ok) '' else conditionMessage(answer))
  }
  output <- do.call(rbind, rows)
  output$bank_elapsed_seconds <- proc.time()[['elapsed']] - start
  output
}
run_task <- function(task) do.call(rbind, lapply(task$replications, function(r) run_bank(task$design, task$Te, r)))
if (!length(tasks) && file.exists(registry_file)) {
  previous_registry <- jsonlite::read_json(registry_file, simplifyVector = TRUE)
  if (identical(previous_registry$status, 'complete')) {
    cat('The full frozen grid is already complete; existing results and runtime metadata are unchanged.\n')
    quit(status = 0L)
  }
}
started <- format(Sys.time(), '%Y-%m-%dT%H:%M:%S%z')
wall_start <- proc.time()[['elapsed']]
registry <- list(study_id = config$study_id, phase = phase, config_sha256 = config_sha256,
                 code_sha256 = code_sha256, backend = backend, workers = workers,
                 replications = replications, started = started, status = 'running', batches_completed = 0L,
                 session = capture.output(sessionInfo()))
jsonlite::write_json(registry, registry_file, pretty = TRUE, auto_unbox = TRUE)
cat('Starting', length(tasks), 'batches, backend:', backend, '\n'); flush.console()
if (length(tasks)) for (first in seq.int(1L, length(tasks), by = workers)) {
  last <- min(first + workers - 1L, length(tasks))
  answers <- parallel::mclapply(tasks[first:last], run_task, mc.cores = workers, mc.preschedule = FALSE, mc.set.seed = FALSE)
  if (any(vapply(answers, inherits, logical(1), 'try-error'))) stop('Worker failed; successful prior checkpoints remain available.')
  output <- do.call(rbind, answers)
  write.table(output, replication_file, sep = ',', row.names = FALSE,
              col.names = !file.exists(replication_file), append = file.exists(replication_file), quote = TRUE, na = 'NA')
  registry$batches_completed <- last
  registry$elapsed_seconds <- proc.time()[['elapsed']] - wall_start
  jsonlite::write_json(registry, registry_file, pretty = TRUE, auto_unbox = TRUE)
  cat(format(Sys.time(), '%H:%M:%S'), sprintf('batches %d/%d', last, length(tasks)),
      tasks[[last]]$design, 'Te', tasks[[last]]$Te, sprintf('%.1fs elapsed', registry$elapsed_seconds), '\n'); flush.console()
}
registry$status <- 'complete'; registry$completed <- format(Sys.time(), '%Y-%m-%dT%H:%M:%S%z')
registry$elapsed_seconds <- proc.time()[['elapsed']] - wall_start
jsonlite::write_json(registry, registry_file, pretty = TRUE, auto_unbox = TRUE)
cat('All frozen-design simulations completed.\n')
