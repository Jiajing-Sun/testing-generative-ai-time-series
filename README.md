# Testing Generative Artificial Intelligence for Economic Time Series

R replication code and data for the revised manuscript. The test compares
finite-horizon block distributions while accounting separately for dependence
in one observed series and within independently generated paths.

## Layout

The replication programs and configurations are in the repository root. There are two
one-level folders:

- `data/`: preserved FRED downloads, analysis inputs, and training scaler.
- `results/`: reported simulation records, summaries, fitted checkpoints,
  generated diffusion paths, and empirical diagnostics.

New calculations use `reproduced_results/`. No superseded working versions are
included in the current repository tree.

## Software

The revision was run with R 4.5.1. Install the dependencies with:

```r
install.packages(c("digest", "jsonlite", "nnet", "ranger", "torch"))
torch::install_torch()
```

The diffusion experiment uses R `torch` 0.17.0 with LibTorch 2.8.0 on CPU.
`parallel` comes with R. The expanded simulation optionally uses the system
Accelerate BLAS on macOS, with ordinary R matrix products as the portable
fallback. Both compute the exact Gram statistic and bootstrap quadratic forms.
No Python programs or user-compiled C++ modules are required.

## Full reproduction

From the repository directory:

```sh
Rscript run_all.R
```

This verifies raw-data transformations, repeats neural-model selection, runs
all simulations, evaluates the autoregressive generators, trains the three
declared diffusion fits, and evaluates their fresh paths. A complete run can
take several hours, depending on CPU and matrix library. `run_all.R` requires a
fresh `reproduced_results/` directory. Individual programs support selected
components and a resumed expanded simulation.

## Check the supplied evidence

```sh
Rscript prepare_data.R --verify-only
Rscript validate_revision_simulations.R
JTSA_REVISION_OUTPUT=results Rscript summarize_revision_simulations.R
Rscript validate_ddpm_checkpoint.R 2026102501 2026102502 2026102503
Rscript validate_ddpm_artifacts.R
JTSA_RESULTS_DIR=results Rscript combine_fx_results.R
```

These commands verify the supplied analysis inputs against the raw downloads,
compare exact accelerated and original full-Gram calculations, and audit and
summarize the complete 118,000-record expanded simulation. The summary also
computes paired Monte Carlo uncertainty from the original matched experiments.
Without `--verify-only`, `prepare_data.R` writes reconstructed inputs with a
`rebuilt_` prefix.

`Rscript run_fx.R` repeats the autoregressive application from the supplied
selected NNAR checkpoint. `Rscript evaluate_ddpm.R` generates fresh paths from
the supplied diffusion checkpoints and repeats their tests. Both write to
`reproduced_results/` and refuse to overwrite an existing evaluation.
`Rscript combine_fx_results.R` joins newly reproduced evaluations in that same
directory; `JTSA_RESULTS_DIR=results` explicitly rebuilds the supplied tables.

## Programs

| Program | Purpose |
| --- | --- |
| `prepare_data.R` | Reconstruct and verify the H.10 inputs in R |
| `run_nnar_validation_selection.R` | Training fits and validation-only NNAR selection |
| `run_simulation.R` | Original exact-null and Gaussian AR experiments |
| `run_simulation_extensions.R` | Original paired calibration and AR contrasts |
| `run_revision_simulations.R` | Non-Gaussian, nonlinear, multivariate, and tuning experiments |
| `summarize_revision_simulations.R` | Grid checks, intervals, paired comparisons, and table rows |
| `run_fx.R` | Three autoregressive generators and economic-feature diagnostics |
| `train_ddpm.R` | Fit one declared temporal-convolution DDPM seed |
| `evaluate_ddpm.R` | Full-path diffusion generation and the common block-law test |
| `combine_fx_results.R` | Four-model multiplicity adjustment and diffusion table values |

The JSON files store settings separately from code. `config.json`,
`nnar_validation_grid.json`, and `simulation_extensions_config.json` specify
the original experiments. `revision_simulation_config.json` fixes the expanded
design; `ddpm_config.json` fixes the diffusion architecture, training budget,
seed roles, checkpoint rule, and evaluation design.

The expanded study contains 27 main settings and 32 additional tuning settings,
each with 2,000 replications and 999 bootstrap draws. The initial 51-setting
protocol was fixed before its formal run. Eight additional nonlinear-null
sensitivity settings were recorded in `revision_sensitivity_amendment.json`
after the initial sensitivity summaries, to complete the matching null
calibration grid; `SIMULATION_AMENDMENT.txt` documents this chronology.
The amendment uses the same runner with
`JTSA_REVISION_CONFIG=revision_sensitivity_amendment.json`. `SIMULATION_PROTOCOL.txt`
explains the exact matching properties and computational equivalence. Raw
records retain configuration/helper hashes, seed labels, data hashes,
statistics, and failure status. The run checkpoints and rejects incompatible
records. Set `JTSA_REVISION_OUTPUT` for a fresh output directory and
`JTSA_REVISION_WORKERS` for worker count. A short code check also uses
`JTSA_REVISION_PHASE=check` and `JTSA_REVISION_REPLICATIONS=10`; formal summaries
require the full frozen grid.

`SIMULATION_RUN_PROVENANCE.txt` records the original process logs, post-run
integrity checks, formal-record replay, and the inherited seed-stream audit.

The diffusion generator learns complete 471-observation, six-currency paths;
no short-window stitching is used. Seed 2026102501 supplies the primary fitted
model. Seeds 2026102502 and 2026102503 are descriptive fitted-state checks,
not models chosen using evaluation outcomes. Train one with
`Rscript train_ddpm.R 2026102501`. The recorded primary fit uses three CPU
threads and the two descriptive fits use one each. `JTSA_DDPM_THREADS` controls CPU threads,
`JTSA_DDPM_OUTPUT_DIR` selects new output, and `JTSA_DDPM_FIT_DIR` selects the
checkpoint folder for evaluation. `DDPM_METHODS.txt` gives method details and
references.

`results/DDPM_PROVENANCE_NOTE.txt` documents the primary run's post-training
metadata recovery and its independent checkpoint validation. The original log,
recovery evidence, and unchanged one-off recovery source are retained there as
audit records. The portable `validate_ddpm_checkpoint.R` and
`validate_ddpm_artifacts.R` check the supplied fits without overwriting them;
the archived recovery source is not part of `run_all.R`.

The primary inferential family contains VAR-RB, RF-AR, NNAR-RB, and the
prespecified primary DDPM fit. Bonferroni-adjusted values are `min(1, 4*p)`.
Additional diffusion seeds, lower horizons, time-order permutations, economic
diagnostics, and the later period are descriptive. With 999 bootstrap draws,
the plus-one p-value has minimum 0.001; it is not a model-ranking score.

## Data

The preserved CSVs were downloaded through FRED on 18 July 2026 from the public
Federal Reserve Board H.10 release.

| Currency | Series | Conversion to USD per foreign currency |
| --- | --- | --- |
| AUD | DEXUSAL | Direct |
| CAD | DEXCAUS | Reciprocal |
| JPY | DEXJPUS | Reciprocal |
| GBP | DEXUSUK | Direct |
| CHF | DEXSZUS | Reciprocal |
| SEK | DEXSDUS | Reciprocal |

Returns are 100 times the log-level change between complete common dates.
There is no interpolation, forward filling, or winsorization. Median/MAD
scaling is estimated on 1990-2012 training data and held fixed. Validation uses
2013-2017; the primary sample is 2018-2020; the later descriptive sample is
2020-2026. Exact dates and separation gaps are in `prepare_data.R`. The supplied
CSVs preserve the numerical inputs for the recorded results; the R
reconstruction agrees within floating-point precision.
