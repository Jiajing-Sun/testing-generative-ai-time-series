#!/usr/bin/env Rscript
# Validate exact aggregation, the accelerated implementation, and DGP indexing.
options(stringsAsFactors = FALSE)
Sys.setenv(VECLIB_MAXIMUM_THREADS = '1', OPENBLAS_NUM_THREADS = '1', OMP_NUM_THREADS = '1')
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
setwd(dirname(normalizePath(script)))
source('mmd_two_source.R'); source('revision_simulation_helpers.R')
ROOT_SEED <- 20261025L
cat('Backend:', revision_initialize_blas(), '\n')
results <- list()
for (design in c('S1_AR', 'S2_T5', 'S3_PRODUCT', 'S4_CROSS', 'A1_PRODUCT_HALF', 'A2_PRODUCT_FULL', 'A3_TAIL', 'A4_CROSS_WEAK', 'A5_CROSS_STRONG')) {
  bank <- revision_bank(design, 250L, 5L, 5L, 1L, 'validation')
  reference_blocks <- make_generated_blocks(bank$generated, 5L, bank$anchors)
  stopifnot(identical(reference_blocks$blocks, bank$generated_blocks))
  d <- ncol(bank$observed); sigma_squared <- 2 * qchisq(0.5, d * 6)
  gram <- revision_cluster_gram(bank$observed_blocks, bank$generated_blocks, bank$path_ids, sigma_squared)
  expected <- mmd_two_source_test(bank$observed_blocks, bank$generated_blocks, bank$path_ids, sigma_squared, 999L, 12L, bank$label)
  actual <- revision_test_from_gram(gram, bank$n, bank$M, bank$ell, 999L, 12L, bank$label)
  stopifnot(expected$p_value == actual$p_value,
            abs(expected$statistic - actual$statistic) < 1e-10,
            abs(expected$mmd_squared - actual$mmd_squared) < 1e-12)
  draws <- revision_multipliers(bank$n, bank$M, 5L, 999L, 12L, bank$label)
  xi <- smooth_rademacher_multipliers(bank$n, 999L, 12L, bank$label)
  stopifnot(max(abs(draws$coefficients[seq_len(bank$n), ] / sqrt(0.5 / bank$n) - xi$values)) < 1e-12)
  results[[design]] <- data.frame(design, statistic_difference = actual$statistic - expected$statistic,
                                 p_reference = expected$p_value, p_optimized = actual$p_value)
}
print(do.call(rbind, results), row.names = FALSE)
for (Te in c(250L, 500L, 1000L)) {
  times <- replicate(3, system.time({
    bank <- revision_bank('S1_AR', Te, 5L, 5L, 9L, 'benchmark')
    gram <- revision_cluster_gram(bank$observed_blocks, bank$generated_blocks, bank$path_ids, 2 * qchisq(.5, 6))
    value <- revision_test_from_gram(gram, bank$n, bank$M, 5L, 999L, 12L, bank$label)
  })['elapsed'])
  cat('Benchmark Te =', Te, ':', paste(round(times, 3), collapse = ', '), 'seconds per replicate.\n')
}
cat('All exactness checks passed. Validation seeds are separate from formal seeds.\n')
# Compare all bootstrap quadratic forms, not only their threshold decisions.
for (setting in list(c(500L, 18L), c(1000L, 24L))) {
  bank <- revision_bank('S4_CROSS', setting[1L], 5L, 5L, 3L, 'validation-full-quadratic')
  sigma_squared <- 2 * qchisq(.5, 18)
  full <- gaussian_gram(rbind(bank$observed_blocks, bank$generated_blocks), sigma_squared)
  xi <- smooth_rademacher_multipliers(bank$n, 999L, setting[2L], bank$label)$values
  set.seed(seed_from_label(bank$label, 'generated_multiplier'))
  eta <- matrix(sample(c(-1, 1), bank$M * 999L, TRUE), bank$M, 999L)
  eta <- sweep(eta, 2L, colMeans(eta), '-')
  original_coefficients <- rbind(sqrt(.5 / bank$n) * xi,
    -sqrt(.5) * sqrt(bank$M / (bank$M - 1)) / sqrt(bank$n) * eta[bank$path_ids, ])
  original_statistics <- quadratic_columns(full, original_coefficients)
  compressed <- revision_cluster_gram(bank$observed_blocks, bank$generated_blocks, bank$path_ids, sigma_squared)
  optimized <- revision_test_from_gram(compressed, bank$n, bank$M, 5L, 999L, setting[2L], bank$label)
  max_error <- max(abs(original_statistics - optimized$bootstrap_statistics))
  stopifnot(max_error < 1e-10)
  cat('Full-bootstrap check Te=', setting[1L], 'b=', setting[2L],
      'maximum absolute error=', format(max_error, digits = 5), '\n')
}
# The empirical application has unequal observed/generated block counts.
bank <- revision_bank('S4_CROSS', 500L, 5L, 5L, 4L, 'validation-unequal-sizes')
observed_blocks <- bank$observed_blocks[seq_len(466L), , drop = FALSE]
expected <- mmd_two_source_test(observed_blocks, bank$generated_blocks, bank$path_ids,
                               2 * qchisq(.5, 18), 999L, 12L, bank$label)
compressed <- revision_cluster_gram(observed_blocks, bank$generated_blocks,
                                    bank$path_ids, 2 * qchisq(.5, 18))
actual <- revision_test_from_gram(compressed, 466L, bank$M, 5L, 999L, 12L, bank$label)
stopifnot(expected$p_value == actual$p_value, abs(expected$statistic - actual$statistic) < 1e-10)
cat('Unequal-size check n=466, N=495 passed.\n')
# Audit seed labels within each Monte Carlo cell, including cross-component
# collisions. The frozen seeds are recorded, never replaced after seeing data.
config <- jsonlite::read_json('revision_simulation_config.json', simplifyVector = TRUE)
components <- c('observed', 'generated', 'anchors', 'observed_multiplier', 'generated_multiplier')
seed_collisions <- list()
for (Te in config$sample_lengths) for (design in config$designs) {
  seeds <- expand.grid(replication = seq_len(config$replications_per_cell),
                       component = components, stringsAsFactors = FALSE)
  seeds$seed <- vapply(seq_len(nrow(seeds)), function(i)
    seed_from_label(paste('revision-20261025', 'formal', design, Te,
                          seeds$replication[i], sep = '|'), seeds$component[i]), integer(1))
  seeds$design <- design; seeds$Te <- Te
  repeated <- duplicated(seeds$seed) | duplicated(seeds$seed, fromLast = TRUE)
  if (any(repeated)) seed_collisions[[length(seed_collisions) + 1L]] <- seeds[repeated, ]
}
if (length(seed_collisions)) {
  seed_collisions <- do.call(rbind, seed_collisions)
  seed_collisions <- seed_collisions[order(seed_collisions$design, seed_collisions$Te, seed_collisions$seed), ]
  print(seed_collisions, row.names = FALSE)
  cat('Seed collisions are documented; complete replicate banks remain distinct.\n')
} else cat('No repeated component seeds within any Monte Carlo cell.\n')

# When the completed evidence is available, verify its entire frozen grid and
# independently replay representative saved replications. Before formal runs,
# the numerical checks above remain usable without any result files.
result_dir <- Sys.getenv('JTSA_REVISION_OUTPUT', 'results')
raw_files <- file.path(result_dir, c('revision_simulation_replications.csv',
                                    'revision_nonlinear_null_sensitivity_replications.csv'))
if (all(file.exists(raw_files))) {
  amendment <- jsonlite::read_json('revision_sensitivity_amendment.json', simplifyVector = TRUE)
  original <- read.csv(raw_files[1L]); extra <- read.csv(raw_files[2L])
  raw <- rbind(original, extra)
  helper_hash <- digest::digest(file = 'revision_simulation_helpers.R', algo = 'sha256')
  stopifnot(nrow(original) == 102000L, nrow(extra) == 16000L,
    all(original$config_sha256 == digest::digest(file = 'revision_simulation_config.json', algo = 'sha256')),
    all(extra$config_sha256 == digest::digest(file = 'revision_sensitivity_amendment.json', algo = 'sha256')),
    all(raw$code_sha256 == helper_hash), all(raw$status == 'valid'),
    all(is.na(raw$error) | raw$error == ''),
    all(raw$phase == 'formal'), all(is.finite(raw$p_value)), all(is.finite(raw$statistic)),
    all(is.finite(raw$mmd_squared)), all(raw$B == 999L), all(raw$P == 5L),
    all(raw$ell == 5L), all(raw$n == raw$Te - raw$P), all(raw$N == raw$M * raw$ell),
    all(raw$p_value == (raw$exceedances + 1) / (raw$B + 1)),
    all(raw$reject == (raw$p_value <= config$alpha)))
  expected_cells <- list()
  for (Te in config$sample_lengths) for (design in config$designs) {
    settings <- if (Te == config$sensitivity_sample_length &&
                    design %in% union(config$sensitivity_designs, amendment$sensitivity_designs))
      expand.grid(sigma_multiplier = config$sigma_multipliers,
                  bandwidth_multiplier = config$bandwidth_multipliers)
    else data.frame(sigma_multiplier = 1, bandwidth_multiplier = 1)
    expected_cells[[length(expected_cells) + 1L]] <- data.frame(design, Te, settings)
  }
  expected_cells <- do.call(rbind, expected_cells)
  cell_key <- function(x) with(x, paste(design, Te, sigma_multiplier, bandwidth_multiplier, sep = '|'))
  stopifnot(nrow(expected_cells) == 59L,
            identical(sort(unique(cell_key(raw))), sort(cell_key(expected_cells))))
  cells <- split(raw, cell_key(raw))
  stopifnot(all(vapply(cells, function(x) nrow(x) == 2000L &&
    identical(sort(x$replication), seq_len(2000L)), logical(1))))
  cat('Full saved-result audit: 118000 valid rows; 59 expected cells, each with replications 1:2000.\n')
  cat('Configuration, helper, finite-statistic, bootstrap-p-value, and rejection checks passed.\n')
  cat('Original raw SHA-256:', digest::digest(file = raw_files[1L], algo = 'sha256'), '\n')
  cat('Amendment raw SHA-256:', digest::digest(file = raw_files[2L], algo = 'sha256'), '\n')
  # These rows cover both protocols, all dimensions, endpoints, and an enlarged
  # multiplier bandwidth. Replay verifies saved data hashes and numerical output.
  replay <- rbind(
    data.frame(design = 'S1_AR', Te = 250L, replication = 1L, sigma_multiplier = 1, bandwidth_multiplier = 1),
    data.frame(design = 'A2_PRODUCT_FULL', Te = 1000L, replication = 2000L, sigma_multiplier = 1, bandwidth_multiplier = 1),
    data.frame(design = 'A3_TAIL', Te = 500L, replication = 2000L, sigma_multiplier = 1, bandwidth_multiplier = 1),
    data.frame(design = 'S4_CROSS', Te = 1000L, replication = 2000L, sigma_multiplier = 1, bandwidth_multiplier = 1),
    data.frame(design = 'S3_PRODUCT', Te = 500L, replication = 2000L, sigma_multiplier = .5, bandwidth_multiplier = 2))
  for (i in seq_len(nrow(replay))) {
    setting <- replay[i, ]
    row <- raw[cell_key(raw) == cell_key(setting) & raw$replication == setting$replication, ]
    stopifnot(nrow(row) == 1L)
    bank <- revision_bank(row$design, row$Te, row$P, row$ell, row$replication, 'formal')
    gram <- revision_cluster_gram(bank$observed_blocks, bank$generated_blocks, bank$path_ids, row$sigma_squared)
    result <- revision_test_from_gram(gram, bank$n, bank$M, bank$ell, row$B, row$bandwidth, bank$label)
    stopifnot(row$data_sha256 == digest::digest(list(bank$observed, bank$generated, bank$anchors), algo = 'sha256'),
      row$seed_label == bank$label, row$p_value == result$p_value,
      row$exceedances == result$exceedances, abs(row$statistic - result$statistic) < 1e-11,
      abs(row$mmd_squared - result$mmd_squared) < 1e-12)
  }
  cat('Five formal saved replications replayed with matching data hashes, p-values, and statistics.\n')
}
