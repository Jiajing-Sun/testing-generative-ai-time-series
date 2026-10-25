#!/usr/bin/env Rscript
# Summarize every frozen simulation cell and reanalyse paired original results.
# Rejection-rate differences use replicate-level paired indicators, not
# independent-proportion standard errors. Intervals quantify Monte Carlo error.
options(stringsAsFactors = FALSE, width = 160)
script <- sub('^--file=', '', grep('^--file=', commandArgs(), value = TRUE))
analysis_dir <- dirname(normalizePath(script)); setwd(analysis_dir)
source('mmd_two_source.R')
config <- jsonlite::read_json('revision_simulation_config.json', simplifyVector = TRUE)
output_dir <- Sys.getenv('JTSA_REVISION_OUTPUT', file.path(analysis_dir, 'reproduced_results'))
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

find_result <- function(name, original_folder) {
  paths <- unique(c(file.path(output_dir, name), file.path(output_dir, original_folder, name),
                    file.path(analysis_dir, 'results', name),
                    file.path(analysis_dir, 'results', original_folder, name)))
  found <- paths[file.exists(paths)]
  if (!length(found)) stop('Cannot find supplied result: ', name)
  found[1L]
}
paired_summary <- function(difference, comparison, Te) {
  stopifnot(length(difference) > 1L, all(is.finite(difference)))
  estimate <- mean(difference)
  se <- sd(difference) / sqrt(length(difference))
  half_width <- qt(.975, df = length(difference) - 1L) * se
  data.frame(comparison, Te, pairs = length(difference),
             difference_percentage_points = 100 * estimate,
             paired_mcse_percentage_points = 100 * se,
             lower_percentage_points = 100 * (estimate - half_width),
             upper_percentage_points = 100 * (estimate + half_width))
}
power <- read.csv(find_result('power_surface_replications.csv', 'simulation_extensions'))
stopifnot(all(power$status == 'valid'))
comparisons <- list(c(0, .35), c(.35, .5), c(0, .5))
paired <- lapply(comparisons, function(pair) {
  first <- power[power$generated_phi == pair[1L], ]
  second <- power[power$generated_phi == pair[2L], ]
  matched <- merge(first, second, by = c('crn_group_id', 'Te', 'replication'), suffixes = c('_first', '_second'))
  stopifnot(nrow(matched) == nrow(first), nrow(first) == nrow(second),
            !anyDuplicated(matched$crn_group_id),
            all(matched$observed_draws_sha256_first == matched$observed_draws_sha256_second),
            all(matched$generated_draws_sha256_first == matched$generated_draws_sha256_second),
            all(matched$anchors_sha256_first == matched$anchors_sha256_second),
            all(matched$bootstrap_seed_label_sha256_first == matched$bootstrap_seed_label_sha256_second))
  paired_summary(as.integer(matched$reject_0_05_first) - as.integer(matched$reject_0_05_second),
                 sprintf('AR generated phi %.2f minus %.2f', pair[1L], pair[2L]), unique(matched$Te))
})
n2 <- read.csv(find_result('n2_calibration_replications.csv', 'simulation_extensions'))
stopifnot(all(n2$status == 'valid'))
for (Te in sort(unique(n2$Te))) {
  rows <- n2[n2$Te == Te, ]
  stopifnot(!anyDuplicated(rows$replication))
  paired[[length(paired) + 1L]] <- paired_summary(as.integer(rows$naive_generator_only_reject_0_05) - as.integer(rows$proposed_reject_0_05),
                                                'Generator-only minus two-source', Te)
}
paired <- do.call(rbind, paired)
write.csv(paired, file.path(output_dir, 'revision_paired_comparisons.csv'), row.names = FALSE)
writeLines(vapply(seq_len(nrow(paired)), function(i) {
  x <- paired[i, ]
  sprintf('%s & %d & %.2f & %.2f & [%.2f, %.2f] \\\\', x$comparison, x$Te,
          x$difference_percentage_points, x$paired_mcse_percentage_points,
          x$lower_percentage_points, x$upper_percentage_points)
}, character(1)), file.path(output_dir, 'generated_revision_paired_rows.tex'))
cat('Paired original-result comparisons completed.\n'); print(paired, row.names = FALSE)
if (identical(Sys.getenv('JTSA_PAIRED_ONLY', '0'), '1')) quit(status = 0L)

raw <- read.csv(file.path(output_dir, 'revision_simulation_replications.csv'))
registry <- jsonlite::read_json(file.path(output_dir, 'revision_simulation_registry.json'), simplifyVector = TRUE)
# The first run stored eight unnamed list entries with numerical JSON keys.
# Read those metadata labels in memory; preserve the original run manifest.
if (is.null(registry$backend) && !is.null(registry[['5']])) {
  replacements <- c('2' = 'phase', '3' = 'config_sha256', '4' = 'code_sha256',
                    '5' = 'backend', '6' = 'workers', '7' = 'replications', '8' = 'started')
  for (old_name in names(replacements)) {
    registry[[replacements[[old_name]]]] <- registry[[old_name]]
    registry[[old_name]] <- NULL
  }
}
stopifnot(identical(registry$status, 'complete'), all(raw$phase == 'formal'),
          all(raw$config_sha256 == digest::digest(file = 'revision_simulation_config.json', algo = 'sha256')))
original_cells <- length(config$designs) * length(config$sample_lengths) +
  length(config$sensitivity_designs) * (length(config$sigma_multipliers) * length(config$bandwidth_multipliers) - 1L)
stopifnot(nrow(raw) == original_cells * config$replications_per_cell)
amendment <- jsonlite::read_json('revision_sensitivity_amendment.json', simplifyVector = TRUE)
amendment_raw <- read.csv(file.path(output_dir, 'revision_nonlinear_null_sensitivity_replications.csv'))
amendment_registry <- jsonlite::read_json(file.path(output_dir, 'revision_nonlinear_null_sensitivity_registry.json'), simplifyVector = TRUE)
amendment_cells <- length(amendment$sigma_multipliers) * length(amendment$bandwidth_multipliers) - 1L
stopifnot(identical(amendment_registry$status, 'complete'), all(amendment_raw$phase == 'formal'),
          all(amendment_raw$config_sha256 == digest::digest(file = 'revision_sensitivity_amendment.json', algo = 'sha256')),
          nrow(amendment_raw) == amendment_cells * amendment$replications_per_cell,
          amendment$replications_per_cell == config$replications_per_cell,
          amendment$amendment_of == unique(raw$config_sha256))
raw <- rbind(raw, amendment_raw)
sensitivity_designs <- config$designs[config$designs %in% union(config$sensitivity_designs, amendment$sensitivity_designs)]
valid_rows <- raw$status == 'valid'
stopifnot(all(raw$status %in% c('valid', 'failed')),
          all(raw$B == config$bootstrap_draws), all(raw$P == config$maximum_horizon),
          all(raw$N == raw$M * raw$ell), all(raw$n == raw$Te - raw$P),
          all(raw$p_value[valid_rows] == (raw$exceedances[valid_rows] + 1) / (raw$B[valid_rows] + 1)),
          all(raw$reject[valid_rows] == (raw$p_value[valid_rows] <= config$alpha)),
          all(raw$exceedances[valid_rows] >= 0 & raw$exceedances[valid_rows] <= raw$B[valid_rows]),
          max(abs(raw$statistic[valid_rows] - raw$n[valid_rows] * raw$N[valid_rows] /
                    (raw$n[valid_rows] + raw$N[valid_rows]) * raw$mmd_squared[valid_rows])) < 1e-11,
          max(abs(raw$sigma_squared - 2 * qchisq(.5, raw$d * (raw$P + 1)) * raw$sigma_multiplier^2)) < 1e-10)
key_columns <- c('design', 'Te', 'sigma_multiplier', 'bandwidth_multiplier')
cell_key <- do.call(paste, c(raw[key_columns], sep = '|'))
expected_cells <- original_cells + amendment_cells
stopifnot(length(unique(cell_key)) == expected_cells,
          nrow(raw) == expected_cells * config$replications_per_cell)
summary <- do.call(rbind, lapply(split(raw, cell_key), function(rows) {
  stopifnot(nrow(rows) == config$replications_per_cell,
            identical(sort(rows$replication), seq_len(config$replications_per_cell)))
  valid <- rows$status == 'valid'
  successes <- sum(valid); rejections <- sum(rows$reject[valid])
  interval <- if (successes) wilson_interval(rejections, successes) else c(NA, NA)
  proportion <- if (successes) rejections / successes else NA_real_
  first <- rows[1L, c('design', 'null', 'Te', 'd', 'n', 'M', 'ell', 'N', 'P', 'B',
                     'sigma_multiplier', 'bandwidth_multiplier', 'sigma_squared', 'bandwidth')]
  cbind(first, attempts = nrow(rows), valid = successes, failures = sum(!valid), rejections,
        rejection_frequency = proportion,
        monte_carlo_standard_error = sqrt(proportion * (1 - proportion) / successes),
        wilson_lower = unname(interval[1L]), wilson_upper = unname(interval[2L]),
        median_p_value = median(rows$p_value[valid]),
        mean_mmd_squared = mean(rows$mmd_squared[valid]))
}))
rownames(summary) <- NULL
summary <- summary[order(match(summary$design, config$designs), summary$Te, summary$sigma_multiplier, summary$bandwidth_multiplier), ]
write.csv(summary, file.path(output_dir, 'revision_simulation_summary.csv'), row.names = FALSE)
main <- summary[summary$sigma_multiplier == 1 & summary$bandwidth_multiplier == 1, ]
write.csv(main, file.path(output_dir, 'revision_main_summary.csv'), row.names = FALSE)
sensitivity <- summary[summary$Te == config$sensitivity_sample_length & summary$design %in% sensitivity_designs, ]
write.csv(sensitivity, file.path(output_dir, 'revision_sensitivity_summary.csv'), row.names = FALSE)
write.csv(sensitivity[sensitivity$design %in% amendment$sensitivity_designs, ],
          file.path(output_dir, 'revision_nonlinear_null_sensitivity_summary.csv'), row.names = FALSE)
labels <- c(S1_AR = 'Gaussian AR(1) null', S2_T5 = '$t_5$ MA(1) null',
            S3_PRODUCT = 'Nonlinear product null', S4_CROSS = 'Trivariate cross-lag null',
            A1_PRODUCT_HALF = 'Nonlinear dependence, $\\theta=0.5$',
            A2_PRODUCT_FULL = 'Nonlinear dependence, $\\theta=1$',
            A3_TAIL = 'Tail shape, matched autocovariances',
            A4_CROSS_WEAK = 'Cross-lag dependence, $c=0.2$',
            A5_CROSS_STRONG = 'Cross-lag dependence, $c=0.5$')
percent_ci <- function(x) sprintf('%.2f [%.2f, %.2f]', 100 * x$rejection_frequency, 100 * x$wilson_lower, 100 * x$wilson_upper)
main_rows <- vapply(config$designs, function(design) {
  cells <- main[main$design == design, ]; cells <- cells[order(cells$Te), ]
  paste0(labels[[design]], ' & ', paste(vapply(seq_len(nrow(cells)), function(i) percent_ci(cells[i, ]), character(1)), collapse = ' & '), ' \\\\')
}, character(1))
writeLines(main_rows, file.path(output_dir, 'generated_revision_main_rows.tex'))
compact_rows <- vapply(config$designs, function(design) {
  cells <- main[main$design == design, ]; cells <- cells[order(cells$Te), ]
  paste0(labels[[design]], ' & ', paste(sprintf('%.2f', 100 * cells$rejection_frequency),
                                       collapse = ' & '), ' \\\\')
}, character(1))
writeLines(compact_rows, file.path(output_dir, 'generated_revision_main_compact_rows.tex'))
sensitivity_rows <- unlist(lapply(sensitivity_designs, function(design) {
  vapply(config$sigma_multipliers, function(sigma_multiplier) {
    cells <- sensitivity[sensitivity$design == design & sensitivity$sigma_multiplier == sigma_multiplier, ]
    cells <- cells[order(cells$bandwidth_multiplier), ]
    paste0(labels[[design]], ' & ', sprintf('%.1f', sigma_multiplier), ' & ',
           paste(sprintf('%.2f', 100 * cells$rejection_frequency), collapse = ' & '), ' \\\\')
  }, character(1))
}))
writeLines(sensitivity_rows, file.path(output_dir, 'generated_revision_sensitivity_rows.tex'))
all_rows <- vapply(seq_len(nrow(summary)), function(i) {
  x <- summary[i, ]
  sprintf('%s & %d & %.1f & %d & %s & %d \\\\', labels[[x$design]], x$Te,
          x$sigma_multiplier, x$bandwidth, percent_ci(x), x$failures)
}, character(1))
writeLines(all_rows, file.path(output_dir, 'generated_revision_all_rows.tex'))
cell_rate <- function(design, Te, sigma = 1, bandwidth = 1) {
  value <- summary[summary$design == design & summary$Te == Te &
                     summary$sigma_multiplier == sigma & summary$bandwidth_multiplier == bandwidth, ]
  stopifnot(nrow(value) == 1L)
  sprintf('%.2f', 100 * value$rejection_frequency)
}
null_rates <- main$rejection_frequency[main$null]
macros <- c(RevisionSettings = expected_cells,
            RevisionReplications = config$replications_per_cell,
            RevisionBootstrapDraws = config$bootstrap_draws,
            RevisionSimulationTests = nrow(raw),
            RevisionSimulationFailures = sum(raw$status != 'valid'),
            RevisionNullMinimum = sprintf('%.2f', 100 * min(null_rates)),
            RevisionNullMaximum = sprintf('%.2f', 100 * max(null_rates)),
            RevisionNonlinearPowerDefault = cell_rate('A2_PRODUCT_FULL', 500),
            RevisionNonlinearPowerHalfScale = cell_rate('A2_PRODUCT_FULL', 500, .5),
            RevisionNonlinearPowerDoubleScale = cell_rate('A2_PRODUCT_FULL', 500, 2),
            RevisionNonlinearSizeDefault = cell_rate('S3_PRODUCT', 500),
            RevisionNonlinearSizeHalfScale = cell_rate('S3_PRODUCT', 500, .5),
            RevisionNonlinearSizeDoubleScale = cell_rate('S3_PRODUCT', 500, 2),
            RevisionCrossPowerSmall = cell_rate('A5_CROSS_STRONG', 250),
            RevisionCrossPowerMedium = cell_rate('A5_CROSS_STRONG', 500),
            RevisionCrossPowerLarge = cell_rate('A5_CROSS_STRONG', 1000),
            RevisionOriginalMinutes = sprintf('%.1f', registry$elapsed_seconds / 60),
            RevisionAmendmentMinutes = sprintf('%.1f', amendment_registry$elapsed_seconds / 60))
writeLines(sprintf('\\newcommand{\\%s}{%s}', names(macros), macros),
           file.path(output_dir, 'generated_revision_macros.tex'))

# Paired sensitivity differences use the same replicate data and anchors.
base <- raw[raw$sigma_multiplier == 1 & raw$bandwidth_multiplier == 1, ]
sensitivity_differences <- list()
for (i in seq_len(nrow(sensitivity))) {
  cell <- sensitivity[i, ]
  if (cell$sigma_multiplier == 1 && cell$bandwidth_multiplier == 1) next
  other <- raw[raw$design == cell$design & raw$Te == cell$Te &
               raw$sigma_multiplier == cell$sigma_multiplier & raw$bandwidth_multiplier == cell$bandwidth_multiplier, ]
  standard <- base[base$design == cell$design & base$Te == cell$Te, ]
  paired_rows <- merge(other, standard, by = c('design', 'Te', 'replication'), suffixes = c('_other', '_base'))
  stopifnot(nrow(paired_rows) == config$replications_per_cell,
            all(paired_rows$data_sha256_other == paired_rows$data_sha256_base))
  keep <- paired_rows$status_other == 'valid' & paired_rows$status_base == 'valid'
  result <- paired_summary(as.integer(paired_rows$reject_other[keep]) - as.integer(paired_rows$reject_base[keep]),
                           sprintf('%s sigma %.1f b %.1f minus baseline', cell$design, cell$sigma_multiplier, cell$bandwidth_multiplier), cell$Te)
  sensitivity_differences[[length(sensitivity_differences) + 1L]] <- result
}
write.csv(do.call(rbind, sensitivity_differences), file.path(output_dir, 'revision_sensitivity_paired_differences.csv'), row.names = FALSE)

bank_keys <- with(raw, paste(config_sha256, design, Te, replication, sep = '|'))
worker_seconds <- sum(raw$bank_elapsed_seconds[!duplicated(bank_keys)])
combined_registry <- list(status = 'complete', original_protocol = config,
  amendment_protocol = amendment, original_run = registry, amendment_run = amendment_registry,
  original_raw_sha256 = digest::digest(file = file.path(output_dir, 'revision_simulation_replications.csv'), algo = 'sha256'),
  amendment_raw_sha256 = digest::digest(file = file.path(output_dir, 'revision_nonlinear_null_sensitivity_replications.csv'), algo = 'sha256'),
  total_settings = expected_cells, total_tests = nrow(raw), failures = sum(raw$status != 'valid'),
  aggregate_worker_seconds = worker_seconds,
  reporting_note = 'The eight-cell matching nonlinear-null calibration amendment followed inspection of the initial sensitivity summaries. It was not part of the original 51-cell prespecified grid. Both complete protocols and raw files are preserved.')
jsonlite::write_json(combined_registry, file.path(output_dir, 'revision_combined_registry.json'),
                      pretty = TRUE, auto_unbox = TRUE, digits = 16)
main_display <- main[, c('design', 'Te', 'rejection_frequency', 'wilson_lower', 'wilson_upper', 'failures')]
main_display[3:5] <- lapply(main_display[3:5], function(x) round(100 * x, 2))
names(main_display)[3:5] <- c('rejection_percent', 'wilson_lower_percent', 'wilson_upper_percent')
sensitivity_display <- sensitivity[, c('design', 'sigma_multiplier', 'bandwidth', 'rejection_frequency', 'wilson_lower', 'wilson_upper')]
sensitivity_display[4:6] <- lapply(sensitivity_display[4:6], function(x) round(100 * x, 2))
names(sensitivity_display)[4:6] <- c('rejection_percent', 'wilson_lower_percent', 'wilson_upper_percent')
report <- c('JTSA revised simulation evidence',
  sprintf('Protocol frozen: %s', config$protocol_frozen_at),
  sprintf('Matching nonlinear-null amendment frozen: %s', amendment$protocol_frozen_at),
  'The eight additional matching-null settings were added after the initial sensitivity summaries; all original settings remain unchanged.',
  sprintf('Original configuration SHA-256: %s', registry$config_sha256),
  sprintf('Amendment configuration SHA-256: %s', amendment_registry$config_sha256),
  sprintf('Helper code SHA-256: %s', unique(raw$code_sha256)),
  sprintf('Complete grid: %d settings x %d replications = %d tests; B=%d.', expected_cells, config$replications_per_cell, nrow(raw), config$bootstrap_draws),
  sprintf('Valid tests: %d. Failed tests: %d.', sum(raw$status == 'valid'), sum(raw$status != 'valid')),
  sprintf('Original run: %.1f minutes with %d worker processes; amendment: %.1f minutes with %d workers (runs overlap).', registry$elapsed_seconds / 60, registry$workers, amendment_registry$elapsed_seconds / 60, amendment_registry$workers),
  sprintf('Combined aggregate bank worker time: %.1f minutes.', worker_seconds / 60),
  sprintf('Numerical backend: %s.', registry$backend),
  '', 'Every main cell is reported below. Rejection rates and 95% Wilson intervals are percentages.',
  capture.output(print(main_display, row.names = FALSE)),
  '', 'Sensitivity at Te=500; sigma_multiplier changes sigma, not sigma squared.',
  capture.output(print(sensitivity_display, row.names = FALSE)),
  '', 'Paired original-result differences and Monte Carlo uncertainty, in percentage points.',
  capture.output(print(paired, row.names = FALSE)))
writeLines(report, file.path(output_dir, 'revision_simulation_report.txt'))
cat(paste(report, collapse = '\n'), '\n')
