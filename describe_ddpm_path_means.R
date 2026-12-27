#!/usr/bin/env Rscript

# Post-fit description of archived paths. Both inputs use the training scale.
script <- grep("^--file=", commandArgs(FALSE), value = TRUE)
root <- dirname(normalizePath(sub("^--file=", "", script)))
config <- jsonlite::read_json(file.path(root, "ddpm_config.json"), simplifyVector = TRUE)
series <- config$series
h <- config$path_length
training <- read.csv(file.path(root, "data", "training_returns_scaled.csv"))
stopifnot(all(training$role == "training"), !is.unsorted(training$date, strictly = TRUE))
x <- as.matrix(training[, series])
stopifnot(all(is.finite(x)), h == 471L, length(series) == 6L)

# Every complete consecutive window contributes one mean per currency.
windows <- apply(x, 2L, function(z) diff(c(0, cumsum(z)), lag = h) / h)
stopifnot(nrow(windows) == 5314L)
lower <- apply(windows, 2L, min)
upper <- apply(windows, 2L, max)

describe_fit <- function(seed) {
  paths <- readRDS(file.path(root, "results", paste0("ddpm_", seed, "_paths.rds")))
  stopifnot(identical(dim(paths), c(99L, 471L, 6L)), all(is.finite(paths)))
  means <- apply(paths, c(1L, 3L), mean)
  # A value equal to either endpoint is inside the observed range.
  outside <- sweep(means, 2L, lower, "<") | sweep(means, 2L, upper, ">")
  colnames(outside) <- paste0(series, "_outside")
  counts <- rowSums(outside)
  list(
    details = data.frame(training_seed = seed, path = seq_along(counts),
                         currencies_outside = counts, outside),
    summary = data.frame(training_seed = seed, window_length = h,
                         training_windows = nrow(windows), paths = length(counts),
                         paths_all_six_outside = sum(counts == length(series)),
                         minimum_currencies_outside = min(counts))
  )
}
fits <- lapply(config$training_seeds, describe_fit)
details <- do.call(rbind, lapply(fits, `[[`, "details"))
summary_rows <- do.call(rbind, lapply(fits, `[[`, "summary"))

# By default, check the supplied CSVs. An optional directory receives new copies.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript describe_ddpm_path_means.R [output_directory]")
if (length(args)) dir.create(args[1L], recursive = TRUE, showWarnings = FALSE)
report <- function(table, name) {
  if (length(args)) {
    write.csv(table, file.path(args[1L], name), row.names = FALSE)
  } else {
    reference <- read.csv(file.path(root, "results", name))
    stopifnot(isTRUE(all.equal(table, reference)))
  }
}
report(details, "ddpm_path_means_by_path.csv")
report(summary_rows, "ddpm_path_means_summary.csv")
print(summary_rows, row.names = FALSE)
