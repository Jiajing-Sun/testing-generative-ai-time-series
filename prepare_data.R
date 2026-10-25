#!/usr/bin/env Rscript
# Rebuild and verify the H.10 inputs from the six preserved FRED CSV files.
# Usage: Rscript prepare_data.R [--verify-only] [--output-dir PATH]
# The default output is reproduced_results/; rebuilt_ prefixes protect supplied files.
# Only base R and jsonlite are required. No downloads or Python are used.

prepare_data_root <- local({
  source_files <- Filter(Negate(is.null), lapply(sys.frames(), function(x) x$ofile))
  file_arg <- grep('^--file=', commandArgs(FALSE), value = TRUE)
  script <- if (length(source_files)) tail(source_files, 1L)[[1L]] else
    if (length(file_arg)) sub('^--file=', '', file_arg[[1L]]) else
      stop('Run this file with Rscript or source it from its saved path.')
  dirname(normalizePath(script, mustWork = TRUE))
})

prepare_h10_data <- function(output_dir = file.path(prepare_data_root, 'reproduced_results'),
                             verify_only = FALSE, tolerance = 1e-10) {
  if (!requireNamespace('jsonlite', quietly = TRUE)) stop('Install jsonlite first.')
  data_dir <- file.path(prepare_data_root, 'data')
  # These fixed dates and quotations reproduce the original H.10 preprocessing protocol.
  series <- data.frame(currency = c('AUD', 'CAD', 'JPY', 'GBP', 'CHF', 'SEK'),
                       id = c('DEXUSAL', 'DEXCAUS', 'DEXJPUS', 'DEXUSUK', 'DEXSZUS', 'DEXSDUS'),
                       inverse = c(FALSE, TRUE, TRUE, FALSE, TRUE, TRUE))
  splits <- data.frame(
    role = c('training', 'gap1', 'validation', 'gap2', 'core_evaluation', 'stress_transport'),
    start = as.Date(c('1990-01-02', '2013-01-01', '2013-04-01',
                     '2018-01-01', '2018-04-02', '2020-02-24')),
    end = as.Date(c('2012-12-31', '2013-03-29', '2017-12-29',
                   '2018-03-30', '2020-02-21', '2026-06-30')))
  currencies <- series$currency
  read_series <- function(id) {
    x <- read.csv(file.path(data_dir, paste0(id, '.csv')), colClasses = 'character',
                  check.names = FALSE, na.strings = c('', '.', 'NA'))
    if (ncol(x) != 2L) stop(id, ': expected exactly two CSV columns.')
    names(x) <- c('date', id)
    x$date <- as.Date(x$date)
    if (anyNA(x$date) || anyDuplicated(x$date)) stop(id, ': invalid or duplicated dates.')
    x[[id]] <- suppressWarnings(as.numeric(x[[id]]))
    if (any(!is.finite(x[[id]]) & !is.na(x[[id]]))) stop(id, ': nonfinite rates.')
    x <- x[x$date >= as.Date('1990-01-02') & x$date <= as.Date('2026-06-30'), ]
    x[order(x$date), ]
  }
  panel <- Reduce(function(x, y) merge(x, y, by = 'date', all = TRUE, sort = TRUE),
                  lapply(series$id, read_series))
  # Use the common observed calendar; do not interpolate, fill, or winsorize.
  panel <- panel[complete.cases(panel[series$id]), ]
  if (!nrow(panel)) stop('The complete-date intersection is empty.')
  levels <- data.frame(date = panel$date)
  for (j in seq_len(nrow(series))) {
    rate <- panel[[series$id[j]]]
    if (any(rate <= 0)) stop(series$id[j], ': rates must be strictly positive.')
    levels[[currencies[j]]] <- if (series$inverse[j]) 1 / rate else rate
  }
  levels$calendar_gap_days <- c(NA_integer_, as.integer(diff(levels$date)))
  returns <- data.frame(date = levels$date[-1L])
  for (currency in currencies) returns[[currency]] <- 100 * diff(log(levels[[currency]]))
  returns$calendar_gap_days <- levels$calendar_gap_days[-1L]
  returns$role <- 'unassigned'
  for (j in seq_len(nrow(splits))) {
    selected <- returns$date >= splits$start[j] & returns$date <= splits$end[j]
    if (any(returns$role[selected] != 'unassigned')) stop('Overlapping sample split definitions.')
    returns$role[selected] <- splits$role[j]
  }
  if (any(returns$role == 'unassigned')) stop('Some return dates have no sample role.')

  training <- returns[returns$role == 'training', ]
  scaler <- setNames(lapply(currencies, function(currency) {
    x <- training[[currency]]
    center <- median(x)
    scale <- 1.4826 * median(abs(x - center))
    method <- '1.4826_MAD'
    if (!is.finite(scale) || scale <= 0) {
      scale <- sd(x)
      method <- 'sample_standard_deviation_fallback'
    }
    if (!is.finite(scale) || scale <= 0) stop(currency, ': invalid training scale.')
    list(center = center, scale = scale, method = method)
  }), currencies)
  scale_returns <- function(x) {
    for (currency in currencies) {
      x[[currency]] <- (x[[currency]] - scaler[[currency]]$center) / scaler[[currency]]$scale
    }
    x
  }
  # The supplied evaluation files contain raw returns; evaluation scripts apply this scaler.
  rebuilt <- list(
    training_returns_scaled.csv = scale_returns(training),
    validation_returns_scaled.csv = scale_returns(returns[returns$role == 'validation', ]),
    primary_test_returns.csv = returns[returns$role == 'core_evaluation', ],
    later_comparison_returns.csv = returns[returns$role == 'stress_transport', ])
  discrepancies <- lapply(names(rebuilt), function(filename) {
    expected <- read.csv(file.path(data_dir, filename), check.names = FALSE,
                         stringsAsFactors = FALSE)
    actual <- rebuilt[[filename]]
    if (!identical(names(actual), names(expected)) || nrow(actual) != nrow(expected)) {
      stop(filename, ': column names or row counts differ.')
    }
    if (!identical(as.character(actual$date), expected$date) ||
        !identical(actual$role, expected$role) ||
        !identical(actual$calendar_gap_days, as.integer(expected$calendar_gap_days))) {
      stop(filename, ': dates, sample roles, or calendar gaps differ.')
    }
    differences <- abs(as.matrix(actual[currencies]) - as.matrix(expected[currencies]))
    if (any(!is.finite(differences))) stop(filename, ': nonfinite comparison.')
    error <- max(differences)
    if (error > tolerance) stop(filename, ': maximum absolute difference ', error,
                                ' exceeds ', tolerance, '.')
    data.frame(file = filename, rows = nrow(actual), max_absolute_difference = error)
  })
  discrepancies <- do.call(rbind, discrepancies)
  expected_scaler <- jsonlite::fromJSON(file.path(data_dir, 'training_scaler.json'))
  if (!setequal(names(expected_scaler), currencies)) stop('Scaler currencies differ.')
  scaler_error <- max(vapply(currencies, function(currency) {
    actual <- scaler[[currency]]; expected <- expected_scaler[[currency]]
    if (!identical(actual$method, expected$method)) stop(currency, ': scaling method differs.')
    max(abs(c(actual$center - expected$center, actual$scale - expected$scale)))
  }, numeric(1)))
  if (!is.finite(scaler_error) || scaler_error > tolerance) stop('Scaler verification failed.')

  split_counts <- do.call(rbind, lapply(splits$role, function(role) {
    x <- returns[returns$role == role, ]
    data.frame(role = role, rows = nrow(x), first_date = min(x$date), last_date = max(x$date),
               max_calendar_gap_days = max(x$calendar_gap_days))
  }))
  verification <- list(status = 'PASS', tolerance = tolerance,
                       complete_level_dates = nrow(levels), return_rows = nrow(returns),
                       files = discrepancies, scaler_max_absolute_difference = scaler_error,
                       dates_roles_and_calendar_gaps_match_exactly = TRUE,
                       split_counts = split_counts)
  if (!verify_only) {
    dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
    for (filename in names(rebuilt)) {
      write.csv(rebuilt[[filename]], file.path(output_dir, paste0('rebuilt_', filename)),
                row.names = FALSE)
    }
    write.csv(levels, file.path(output_dir, 'rebuilt_normalized_levels.csv'), row.names = FALSE)
    write.csv(returns, file.path(output_dir, 'rebuilt_all_returns.csv'), row.names = FALSE)
    write.csv(split_counts, file.path(output_dir, 'rebuilt_split_counts.csv'), row.names = FALSE)
    jsonlite::write_json(scaler, file.path(output_dir, 'rebuilt_training_scaler.json'),
                         pretty = TRUE, auto_unbox = TRUE, digits = NA)
    jsonlite::write_json(verification, file.path(output_dir, 'rebuilt_data_verification.json'),
                         pretty = TRUE, auto_unbox = TRUE, digits = NA)
  }
  cat(jsonlite::toJSON(verification, pretty = TRUE, auto_unbox = TRUE, digits = NA), '\n')
  invisible(verification)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(TRUE)
  output_dir <- file.path(prepare_data_root, 'reproduced_results')
  verify_only <- FALSE
  while (length(args)) {
    if (args[1L] == '--verify-only') {
      verify_only <- TRUE; args <- args[-1L]
    } else if (args[1L] == '--output-dir' && length(args) >= 2L) {
      output_dir <- args[2L]; args <- args[-c(1L, 2L)]
    } else {
      stop('Usage: Rscript prepare_data.R [--verify-only] [--output-dir PATH]')
    }
  }
  prepare_h10_data(output_dir = output_dir, verify_only = verify_only)
}
