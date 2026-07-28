# Shared deterministic helpers for run_simulation_extensions.R and its tests.
#
# This file deliberately does not alter the canonical Monte Carlo program or
# its outputs.  Seed scopes reproduce run_simulation.R exactly for N2 and A1.

extension_integer_scalar <- function(x, name, minimum = 1L) {
  value <- suppressWarnings(as.numeric(x))
  if (
    length(value) != 1L || is.na(value) || !is.finite(value) ||
      value != as.integer(value) || value < minimum
  ) {
    stop(name, " must be an integer of at least ", minimum, ".", call. = FALSE)
  }
  as.integer(value)
}

extension_integer_vector <- function(
    x, name, minimum = -.Machine$integer.max,
    maximum = .Machine$integer.max) {
  value <- suppressWarnings(as.numeric(x))
  if (
    length(value) < 1L || anyNA(value) || any(!is.finite(value)) ||
      any(value != trunc(value)) ||
      any(value < minimum) || any(value > maximum)
  ) {
    stop(name, " must contain exact integers in the admissible range.",
         call. = FALSE)
  }
  as.integer(value)
}

extension_numeric_scalar <- function(x, name, lower = -Inf, upper = Inf) {
  value <- suppressWarnings(as.numeric(x))
  if (
    length(value) != 1L || is.na(value) || !is.finite(value) ||
      value < lower || value > upper
  ) {
    stop(name, " is outside its admissible range.", call. = FALSE)
  }
  value
}

extension_sha256_file <- function(path) {
  digest::digest(file = path, algo = "sha256")
}

extension_sha256_object <- function(value) {
  digest::digest(value, algo = "sha256", serialize = TRUE)
}

extension_sha256_text <- function(value) {
  digest::digest(as.character(value), algo = "sha256", serialize = FALSE)
}

extension_assert_columns <- function(frame, expected, context) {
  if (!is.data.frame(frame) || !identical(names(frame), expected)) {
    stop(context, " has the wrong schema.", call. = FALSE)
  }
  invisible(TRUE)
}

extension_atomic_commit <- function(path, writer) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(
    pattern = paste0(".", basename(path), "."),
    tmpdir = dirname(path)
  )
  committed <- FALSE
  on.exit({
    if (!committed && file.exists(temporary)) {
      unlink(temporary)
    }
  }, add = TRUE)
  writer(temporary)
  if (!file.rename(temporary, path)) {
    stop("Could not atomically commit ", path, ".", call. = FALSE)
  }
  committed <- TRUE
  invisible(path)
}

extension_atomic_write_csv <- function(frame, path) {
  extension_atomic_commit(path, function(temporary) {
    utils::write.csv(frame, temporary, row.names = FALSE, na = "NA")
  })
}

extension_atomic_write_json <- function(value, path) {
  extension_atomic_commit(path, function(temporary) {
    jsonlite::write_json(
      value,
      temporary,
      pretty = TRUE,
      auto_unbox = TRUE,
      null = "null",
      na = "null",
      digits = 16
    )
  })
}

extension_atomic_write_lines <- function(lines, path) {
  extension_atomic_commit(path, function(temporary) {
    writeLines(lines, temporary, useBytes = TRUE)
  })
}

extension_simulation_label <- function(design, Te, replication) {
  paste(
    "simulation",
    as.character(design),
    sprintf("Te%04d", as.integer(Te)),
    sprintf("rep%05d", as.integer(replication)),
    sep = "|"
  )
}

extension_original_anchors <- function(label, n, M, ell) {
  anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
  for (m in seq_len(M)) {
    set.seed(seed_from_label(label, "anchors", sprintf("%03d", m)))
    anchors[m, ] <- sample.int(n, ell, replace = FALSE) - 1L
  }
  anchors
}

extension_original_n2_bank <- function(Te, P, M, ell, replication) {
  n <- Te - P
  label <- extension_simulation_label("N2", Te, replication)
  set.seed(seed_from_label(label, "observed"))
  observed <- matrix(rnorm(Te), ncol = 1L)
  paths <- array(NA_real_, dim = c(M, Te, 1L))
  lag <- P + 1L
  for (m in seq_len(M)) {
    set.seed(seed_from_label(label, "generated", sprintf("%03d", m)))
    eta <- rnorm(Te + lag)
    paths[m, , 1L] <- (
      eta[(lag + 1L):(lag + Te)] + 0.5 * eta[seq_len(Te)]
    ) / sqrt(1.25)
  }
  list(
    label = label,
    observed = observed,
    paths = paths,
    anchors = extension_original_anchors(label, n, M, ell)
  )
}

extension_original_ar1_draw_bank <- function(Te, P, M, ell, replication) {
  n <- Te - P
  label <- extension_simulation_label("A1", Te, replication)

  observed_label <- paste(label, "observed", sep = "|")
  set.seed(seed_from_label(observed_label, "ar1"))
  observed_standard_normals <- rnorm(Te)

  generated_standard_normals <- matrix(
    NA_real_, nrow = M, ncol = Te
  )
  for (m in seq_len(M)) {
    generated_label <- paste(
      label, "generated", sprintf("%03d", m), sep = "|"
    )
    set.seed(seed_from_label(generated_label, "ar1"))
    generated_standard_normals[m, ] <- rnorm(Te)
  }

  list(
    label = label,
    observed_standard_normals = observed_standard_normals,
    generated_standard_normals = generated_standard_normals,
    anchors = extension_original_anchors(label, n, M, ell)
  )
}

extension_ar1_from_standard_normals <- function(draws, phi) {
  draws <- as.numeric(draws)
  phi <- extension_numeric_scalar(phi, "phi", lower = -1, upper = 1)
  if (length(draws) < 1L || anyNA(draws) || any(!is.finite(draws))) {
    stop("AR(1) standard-normal draws are invalid.", call. = FALSE)
  }
  values <- numeric(length(draws))
  values[1L] <- draws[1L]
  innovation_scale <- sqrt(1 - phi^2)
  if (length(draws) >= 2L) {
    for (t in 2:length(draws)) {
      values[t] <- phi * values[t - 1L] + innovation_scale * draws[t]
    }
  }
  values
}

extension_ar1_paths_from_standard_normals <- function(draws, phi) {
  draws <- as.matrix(draws)
  storage.mode(draws) <- "double"
  if (
    nrow(draws) < 1L || ncol(draws) < 1L ||
      anyNA(draws) || any(!is.finite(draws))
  ) {
    stop("Generated AR(1) draw bank is invalid.", call. = FALSE)
  }
  paths <- array(NA_real_, dim = c(nrow(draws), ncol(draws), 1L))
  for (m in seq_len(nrow(draws))) {
    paths[m, , 1L] <- extension_ar1_from_standard_normals(draws[m, ], phi)
  }
  paths
}

extension_close_double <- function(observed, expected, tolerance = 1e-12) {
  observed <- as.double(observed)
  expected <- as.double(expected)
  tolerance <- as.double(tolerance)
  length(observed) == 1L && length(expected) == 1L &&
    is.finite(observed) && is.finite(expected) &&
    is.finite(tolerance) && tolerance >= 0 &&
    abs(observed - expected) <= tolerance * max(1, abs(expected))
}

extension_close_vector <- function(observed, expected, tolerance = 1e-12) {
  observed <- as.double(observed)
  expected <- as.double(expected)
  tolerance <- as.double(tolerance)
  length(observed) == length(expected) &&
    length(observed) > 0L &&
    all(is.finite(observed)) && all(is.finite(expected)) &&
    length(tolerance) == 1L && is.finite(tolerance) && tolerance >= 0 &&
    all(abs(observed - expected) <=
          tolerance * pmax(1, abs(expected)))
}

extension_close_triple <- function(test, reference, tolerance = 1e-12) {
  isTRUE(
    extension_close_double(
      test$p_value, reference$p_value, tolerance = tolerance
    ) &&
      extension_close_double(
        test$mmd, reference$mmd, tolerance = tolerance
      ) &&
      extension_close_double(
        test$statistic, reference$statistic, tolerance = tolerance
      )
  )
}

extension_binomial_summary <- function(rejections, valid) {
  rejections <- as.integer(rejections)
  valid <- as.integer(valid)
  if (valid < 1L || rejections < 0L || rejections > valid) {
    return(list(
      frequency = NA_real_,
      standard_error = NA_real_,
      wilson_lower = NA_real_,
      wilson_upper = NA_real_
    ))
  }
  frequency <- rejections / valid
  interval <- wilson_interval(rejections, valid)
  list(
    frequency = frequency,
    standard_error = sqrt(frequency * (1 - frequency) / valid),
    wilson_lower = unname(interval[1L]),
    wilson_upper = unname(interval[2L])
  )
}
