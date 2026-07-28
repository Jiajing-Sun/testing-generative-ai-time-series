#!/usr/bin/env Rscript

options(stringsAsFactors = FALSE, warn = 1)
Sys.setenv(
  VECLIB_MAXIMUM_THREADS = "1",
  OPENBLAS_NUM_THREADS = "1",
  OMP_NUM_THREADS = "1"
)

script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) != 1L) stop("Run with Rscript.", call. = FALSE)
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
analysis_dir <- dirname(script_path)
source(file.path(analysis_dir, "mmd_two_source.R"), local = TRUE)

required_packages <- c("digest", "jsonlite", "parallel")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1L), quietly = TRUE)
]
if (length(missing_packages) > 0L) {
  stop("Missing R packages: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

config_path <- file.path(analysis_dir, "config.json")
config <- jsonlite::read_json(config_path, simplifyVector = TRUE)
cfg <- config$monte_carlo
ROOT_SEED <- as.integer(config$root_seed)
MC_STUDY_ID <- if (is.null(cfg$study_id)) config$study_id else as.character(cfg$study_id)
CONFIG_SHA256 <- digest::digest(file = config_path, algo = "sha256")

integer_scalar <- function(x, name, minimum = 1L) {
  if (
    length(x) != 1L || is.na(x) || !is.finite(x) ||
      x != as.integer(x) || x < minimum
  ) {
    stop(name, " must be an integer of at least ", minimum, ".", call. = FALSE)
  }
  as.integer(x)
}

configured_replications <- integer_scalar(
  cfg$replications_per_cell, "monte_carlo.replications_per_cell"
)
replications <- integer_scalar(
  as.numeric(Sys.getenv(
    "JTSA_MC_REPLICATIONS",
    unset = as.character(configured_replications)
  )),
  "JTSA_MC_REPLICATIONS"
)
if (replications > configured_replications) {
  stop(
    "JTSA_MC_REPLICATIONS cannot exceed the configured replication count.",
    call. = FALSE
  )
}

workers <- integer_scalar(
  as.numeric(Sys.getenv("JTSA_MC_WORKERS", unset = as.character(cfg$workers))),
  "JTSA_MC_WORKERS"
)
batch_size <- integer_scalar(
  as.numeric(Sys.getenv("JTSA_MC_BATCH_SIZE", unset = "20")),
  "JTSA_MC_BATCH_SIZE"
)
output_dir <- Sys.getenv(
  "JTSA_MC_OUTPUT_DIR",
  unset = file.path(analysis_dir, "reproduced_results", "monte_carlo")
)
workers <- min(workers, parallel::detectCores(logical = FALSE), replications)

P <- integer_scalar(cfg$maximum_horizon, "maximum_horizon", minimum = 0L)
ell <- integer_scalar(cfg$anchors_per_path, "anchors_per_path")
B <- integer_scalar(cfg$bootstrap_draws, "bootstrap_draws")
bandwidth <- integer_scalar(
  cfg$observed_multiplier_bandwidth, "observed_multiplier_bandwidth"
)
dimension <- integer_scalar(cfg$dimension, "dimension")
alpha <- as.numeric(cfg$alpha)
sigma_squared <- as.numeric(cfg$gaussian_kernel_sigma_squared)
if (dimension != 1L) {
  stop("The current N2/A1 implementation is univariate.", call. = FALSE)
}
if (length(alpha) != 1L || !is.finite(alpha) || alpha <= 0 || alpha >= 1) {
  stop("alpha must lie strictly between zero and one.", call. = FALSE)
}
if (
  length(sigma_squared) != 1L || !is.finite(sigma_squared) ||
    sigma_squared <= 0
) {
  stop("gaussian_kernel_sigma_squared must be positive.", call. = FALSE)
}
if (
  configured_replications != 2000L ||
    dimension != 1L ||
    P != 5L ||
    ell != 5L ||
    B != 999L ||
    bandwidth != 12L ||
    abs(alpha - 0.05) > 1e-15 ||
    abs(sigma_squared - 10.696241254894243) > 1e-12
) {
  stop("The Monte Carlo settings have been altered.", call. = FALSE)
}

cells <- as.data.frame(cfg$sample_size_cells, stringsAsFactors = FALSE)
required_cell_columns <- c("Te", "n", "generated_paths", "generated_blocks")
if (
  nrow(cells) < 1L ||
    !all(required_cell_columns %in% names(cells))
) {
  stop(
    "sample_size_cells must contain Te, n, generated_paths, and generated_blocks.",
    call. = FALSE
  )
}
cells <- cells[, required_cell_columns, drop = FALSE]
for (column in required_cell_columns) {
  values <- as.numeric(cells[[column]])
  if (
    anyNA(values) || any(!is.finite(values)) ||
      any(values != as.integer(values))
  ) {
    stop("Noninteger value in sample_size_cells.", call. = FALSE)
  }
  cells[[column]] <- as.integer(values)
}
if (anyDuplicated(cells$Te)) {
  stop("sample_size_cells contains a duplicated Te.", call. = FALSE)
}
if (
  any(cells$Te <= P) ||
    any(cells$n != cells$Te - P) ||
    any(cells$generated_paths < 2L) ||
    any(cells$generated_blocks != cells$generated_paths * ell) ||
    any(cells$generated_blocks != cells$n)
) {
  stop(
    "Each cell must satisfy Te>P, n=Te-P, M>=2, and N=M*ell=n.",
    call. = FALSE
  )
}
cells <- cells[order(cells$Te), , drop = FALSE]
rownames(cells) <- NULL
expected_cells <- data.frame(
  Te = c(250L, 500L, 1000L),
  n = c(245L, 495L, 995L),
  generated_paths = c(49L, 99L, 199L),
  generated_blocks = c(245L, 495L, 995L)
)
if (!identical(cells, expected_cells)) {
  stop("The final six-cell sample-size design has been altered.", call. = FALSE)
}

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
rows_path <- file.path(output_dir, "simulation_replications.csv")
summary_path <- file.path(output_dir, "simulation_summary.csv")
registry_path <- file.path(output_dir, "simulation_registry.json")

simulate_ar1 <- function(rho, length_out, label) {
  set.seed(seed_from_label(label, "ar1"))
  y <- numeric(length_out)
  y[1L] <- rnorm(1L)
  innovation_scale <- sqrt(1 - rho^2)
  if (length_out >= 2L) {
    for (t in 2:length_out) {
      y[t] <- rho * y[t - 1L] + innovation_scale * rnorm(1L)
    }
  }
  y
}

run_replication <- function(task) {
  design <- as.character(task$design)
  replication <- as.integer(task$replication)
  Te <- as.integer(task$Te)
  n <- as.integer(task$n)
  M <- as.integer(task$generated_paths)
  N <- as.integer(task$generated_blocks)
  label <- paste(
    "simulation", design, sprintf("Te%04d", Te),
    sprintf("rep%05d", replication), sep = "|"
  )
  started <- proc.time()[["elapsed"]]

  fixed_fields <- list(
    study_id = MC_STUDY_ID,
    root_seed = ROOT_SEED,
    config_sha256 = CONFIG_SHA256,
    design = design,
    Te = Te,
    n = n,
    generated_paths = M,
    generated_blocks = N,
    maximum_horizon = P,
    anchors_per_path = ell,
    bootstrap_draws = B,
    bandwidth = bandwidth,
    sigma_squared = sigma_squared,
    alpha = alpha,
    replication = replication
  )

  tryCatch({
    if (identical(design, "N2")) {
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
    } else if (identical(design, "A1")) {
      observed <- matrix(
        simulate_ar1(0.60, Te, paste(label, "observed", sep = "|")),
        ncol = 1L
      )
      paths <- array(NA_real_, dim = c(M, Te, 1L))
      for (m in seq_len(M)) {
        paths[m, , 1L] <- simulate_ar1(
          0.35, Te,
          paste(label, "generated", sprintf("%03d", m), sep = "|")
        )
      }
    } else {
      stop("Unknown design.", call. = FALSE)
    }

    anchors <- matrix(NA_integer_, nrow = M, ncol = ell)
    for (m in seq_len(M)) {
      set.seed(seed_from_label(label, "anchors", sprintf("%03d", m)))
      anchors[m, ] <- sample.int(n, ell, replace = FALSE) - 1L
    }
    generated <- make_generated_blocks(paths, P, anchors)
    if (
      nrow(generated$blocks) != N ||
        length(generated$path_ids) != N
    ) {
      stop("Generated block construction did not match the cell design.", call. = FALSE)
    }
    test <- mmd_two_source_test(
      observed_blocks = make_blocks(observed, P),
      generated_blocks = generated$blocks,
      path_ids = generated$path_ids,
      sigma_squared = sigma_squared,
      B = B,
      bandwidth = bandwidth,
      seed_label = paste(label, "bootstrap", sep = "|"),
      include_generator_only = FALSE
    )
    do.call(data.frame, c(
      fixed_fields,
      list(
        status = "valid",
        reject_0_05 = test$p_value <= alpha,
        p_value = test$p_value,
        mmd = test$mmd,
        statistic = test$statistic,
        elapsed_seconds = proc.time()[["elapsed"]] - started,
        error = ""
      )
    ))
  }, error = function(e) {
    do.call(data.frame, c(
      fixed_fields,
      list(
        status = "abstain",
        reject_0_05 = NA,
        p_value = NA_real_,
        mmd = NA_real_,
        statistic = NA_real_,
        elapsed_seconds = proc.time()[["elapsed"]] - started,
        error = conditionMessage(e)
      )
    ))
  })
}

design_order <- c("N2", "A1")
task_pieces <- lapply(seq_len(nrow(cells)), function(i) {
  cell <- cells[i, , drop = FALSE]
  grid <- expand.grid(
    design = design_order,
    replication = seq_len(replications),
    stringsAsFactors = FALSE
  )
  cbind(grid, cell[rep(1L, nrow(grid)), , drop = FALSE])
})
all_tasks <- do.call(rbind, task_pieces)
all_tasks <- all_tasks[
  order(
    all_tasks$Te,
    match(all_tasks$design, design_order),
    all_tasks$replication
  ),
  ,
  drop = FALSE
]
rownames(all_tasks) <- NULL

task_key <- function(x) {
  paste(
    as.character(x$design),
    sprintf("Te%04d", as.integer(x$Te)),
    sprintf("rep%05d", as.integer(x$replication)),
    sep = ":"
  )
}
all_keys <- task_key(all_tasks)

row_columns <- c(
  "study_id", "root_seed", "config_sha256", "design", "Te", "n",
  "generated_paths", "generated_blocks", "maximum_horizon",
  "anchors_per_path", "bootstrap_draws", "bandwidth", "sigma_squared",
  "alpha", "replication", "status", "reject_0_05", "p_value", "mmd",
  "statistic", "elapsed_seconds", "error"
)

read_checkpoint <- function(path) {
  utils::read.csv(
    path,
    stringsAsFactors = FALSE,
    colClasses = c(
      study_id = "character",
      config_sha256 = "character",
      design = "character",
      status = "character",
      error = "character"
    )
  )
}

validate_rows <- function(rows, require_complete = FALSE) {
  if (!is.data.frame(rows) || !all(row_columns %in% names(rows))) {
    stop("Simulation checkpoint has the wrong schema.", call. = FALSE)
  }
  rows <- rows[, row_columns, drop = FALSE]
  if (nrow(rows) < 1L) {
    if (require_complete) stop("Simulation checkpoint is empty.", call. = FALSE)
    return(invisible(TRUE))
  }
  keys <- task_key(rows)
  if (anyDuplicated(keys)) {
    stop("Simulation checkpoint contains a duplicated task.", call. = FALSE)
  }
  if (any(!keys %in% all_keys)) {
    stop("Simulation checkpoint contains a task outside the requested grid.", call. = FALSE)
  }
  if (
    any(rows$study_id != MC_STUDY_ID) ||
      any(as.integer(rows$root_seed) != ROOT_SEED) ||
      any(rows$config_sha256 != CONFIG_SHA256)
  ) {
    stop("Simulation checkpoint belongs to a different study or configuration.", call. = FALSE)
  }
  if (
    any(!rows$design %in% design_order) ||
      anyNA(rows$Te) || anyNA(rows$replication) ||
      any(rows$replication < 1L) || any(rows$replication > replications)
  ) {
    stop("Simulation checkpoint has invalid task identifiers.", call. = FALSE)
  }

  cell_index <- match(as.integer(rows$Te), cells$Te)
  if (anyNA(cell_index)) {
    stop("Simulation checkpoint has an unknown sample-size cell.", call. = FALSE)
  }
  expected_cells <- cells[cell_index, , drop = FALSE]
  if (
    any(as.integer(rows$n) != expected_cells$n) ||
      any(as.integer(rows$generated_paths) != expected_cells$generated_paths) ||
      any(as.integer(rows$generated_blocks) != expected_cells$generated_blocks) ||
      any(as.integer(rows$maximum_horizon) != P) ||
      any(as.integer(rows$anchors_per_path) != ell) ||
      any(as.integer(rows$bootstrap_draws) != B) ||
      any(as.integer(rows$bandwidth) != bandwidth) ||
      any(abs(as.numeric(rows$sigma_squared) - sigma_squared) > 1e-12) ||
      any(abs(as.numeric(rows$alpha) - alpha) > 1e-15)
  ) {
    stop("Simulation checkpoint settings do not match the requested grid.", call. = FALSE)
  }
  if (
    anyNA(rows$status) ||
      any(!rows$status %in% c("valid", "abstain")) ||
      anyNA(rows$elapsed_seconds) ||
      any(!is.finite(rows$elapsed_seconds)) ||
      any(rows$elapsed_seconds < 0)
  ) {
    stop("Simulation checkpoint has an invalid status or elapsed time.", call. = FALSE)
  }

  valid <- rows$status == "valid"
  if (any(valid)) {
    p <- as.numeric(rows$p_value[valid])
    mmd <- as.numeric(rows$mmd[valid])
    statistic <- as.numeric(rows$statistic[valid])
    reject <- as.logical(rows$reject_0_05[valid])
    p_grid <- p * (B + 1L)
    if (
      anyNA(p) || any(!is.finite(p)) ||
        any(p < 1 / (B + 1L) - 1e-12) || any(p > 1 + 1e-12) ||
        any(abs(p_grid - round(p_grid)) > 1e-8) ||
        anyNA(mmd) || any(!is.finite(mmd)) || any(mmd < 0) ||
        anyNA(statistic) || any(!is.finite(statistic)) || any(statistic < 0) ||
        anyNA(reject) || any(reject != (p <= alpha)) ||
        any(nzchar(rows$error[valid]))
    ) {
      stop("Simulation checkpoint has an invalid completed result.", call. = FALSE)
    }
  }
  abstain <- !valid
  if (any(abstain)) {
    if (
      any(!is.na(rows$p_value[abstain])) ||
        any(!is.na(rows$mmd[abstain])) ||
        any(!is.na(rows$statistic[abstain])) ||
        any(!is.na(rows$reject_0_05[abstain])) ||
        anyNA(rows$error[abstain]) ||
        any(!nzchar(rows$error[abstain]))
    ) {
      stop("Simulation checkpoint has an invalid abstention record.", call. = FALSE)
    }
  }
  if (require_complete) {
    if (nrow(rows) != nrow(all_tasks) || !setequal(keys, all_keys)) {
      stop("Simulation output does not close over the requested task set.", call. = FALSE)
    }
    counts <- table(
      factor(rows$design, levels = design_order),
      factor(rows$Te, levels = cells$Te)
    )
    if (any(counts != replications)) {
      stop("At least one design-by-sample-size cell is incomplete.", call. = FALSE)
    }
  }
  invisible(TRUE)
}

existing <- NULL
if (file.exists(rows_path)) {
  existing <- read_checkpoint(rows_path)
  validate_rows(existing, require_complete = FALSE)
}
done <- if (is.null(existing)) character() else task_key(existing)
pending <- all_tasks[!all_keys %in% done, , drop = FALSE]

study_started <- Sys.time()
if (nrow(pending) > 0L) {
  groups <- split(seq_len(nrow(pending)), ceiling(seq_len(nrow(pending)) / batch_size))
  for (i in seq_along(groups)) {
    batch <- pending[groups[[i]], , drop = FALSE]
    batch_tasks <- lapply(seq_len(nrow(batch)), function(j) batch[j, , drop = FALSE])
    if (.Platform$OS.type == "unix" && workers > 1L) {
      values <- parallel::mclapply(
        batch_tasks, run_replication, mc.cores = workers, mc.preschedule = TRUE
      )
    } else {
      values <- lapply(batch_tasks, run_replication)
    }
    existing <- rbind(existing, do.call(rbind, values))
    existing <- existing[
      order(
        existing$Te,
        match(existing$design, design_order),
        existing$replication
      ),
      ,
      drop = FALSE
    ]
    validate_rows(existing, require_complete = FALSE)
    tmp <- paste0(rows_path, ".tmp")
    utils::write.csv(existing[, row_columns, drop = FALSE], tmp, row.names = FALSE)
    if (!file.rename(tmp, rows_path)) {
      stop("Could not commit simulation checkpoint.", call. = FALSE)
    }
    message(sprintf(
      "Completed %d/%d tasks (%d abstentions).",
      nrow(existing), nrow(all_tasks), sum(existing$status != "valid")
    ))
  }
}

rows <- read_checkpoint(rows_path)
validate_rows(rows, require_complete = TRUE)

group_key <- paste(rows$design, rows$Te, sep = ":")
groups <- split(rows, group_key)
summaries <- lapply(groups, function(group) {
  valid <- group$status == "valid"
  valid_n <- sum(valid)
  reject_n <- sum(group$reject_0_05[valid], na.rm = TRUE)
  interval <- if (valid_n > 0L) {
    wilson_interval(reject_n, valid_n)
  } else {
    c(NA_real_, NA_real_)
  }
  frequency <- if (valid_n > 0L) reject_n / valid_n else NA_real_
  data.frame(
    study_id = MC_STUDY_ID,
    design = group$design[1L],
    interpretation = if (group$design[1L] == "N2") "size" else "power",
    Te = group$Te[1L],
    n = group$n[1L],
    generated_paths = group$generated_paths[1L],
    generated_blocks = group$generated_blocks[1L],
    attempts = nrow(group),
    valid = valid_n,
    abstentions = nrow(group) - valid_n,
    rejections = reject_n,
    rejection_frequency = frequency,
    monte_carlo_standard_error = if (valid_n > 0L) {
      sqrt(frequency * (1 - frequency) / valid_n)
    } else {
      NA_real_
    },
    wilson_lower = interval[1L],
    wilson_upper = interval[2L],
    total_worker_seconds = sum(group$elapsed_seconds)
  )
})
summary <- do.call(rbind, summaries)
summary <- summary[
  order(summary$Te, match(summary$design, design_order)),
  ,
  drop = FALSE
]
rownames(summary) <- NULL

tmp_summary <- paste0(summary_path, ".tmp")
utils::write.csv(summary, tmp_summary, row.names = FALSE)
if (!file.rename(tmp_summary, summary_path)) {
  stop("Could not commit simulation summary.", call. = FALSE)
}

registry <- list(
  schema_version = "2.0",
  study_id = MC_STUDY_ID,
  root_seed = ROOT_SEED,
  config_sha256 = CONFIG_SHA256,
  requested_replications_per_cell = replications,
  requested_cells = nrow(cells) * length(design_order),
  requested_tasks = nrow(all_tasks),
  completed_tasks = nrow(rows),
  workers = workers,
  started_or_resumed_at = format(study_started, "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  completed_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
  runtime = list(
    r_version = R.version.string,
    platform = R.version$platform,
    packages = as.list(setNames(
      vapply(
        required_packages,
        function(p) as.character(utils::packageVersion(p)),
        character(1L)
      ),
      required_packages
    ))
  ),
  settings = cfg,
  artifacts = list(
    replications = basename(rows_path),
    summary = basename(summary_path)
  ),
  status = if (all(summary$abstentions == 0L)) {
    "PASS"
  } else {
    "COMPLETED_WITH_ABSTENTIONS"
  }
)
tmp_registry <- paste0(registry_path, ".tmp")
jsonlite::write_json(
  registry, tmp_registry, pretty = TRUE, auto_unbox = TRUE,
  null = "null", na = "null", digits = 16
)
if (!file.rename(tmp_registry, registry_path)) {
  stop("Could not commit simulation registry.", call. = FALSE)
}
message("Monte Carlo complete: ", registry$status)
