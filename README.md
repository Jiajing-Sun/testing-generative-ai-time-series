# Replication files

This package reproduces the simulations and exchange-rate application in
“Testing Generative Artificial Intelligence for Economic Time Series.”

## Software

The reported results were produced with R 4.5.1 and the following packages:

- `digest` 0.6.37
- `jsonlite` 2.0.0
- `nnet` 7.3-20
- `ranger` 0.17.0

The `parallel` package is included with R. Install the other packages, if
needed, with:

```r
install.packages(c("digest", "jsonlite", "nnet", "ranger"))
```

## Run

From this directory, run:

```sh
Rscript run_all.R
```

Results are written to a new `reproduced_results/` directory. The supplied
results are not overwritten. The full analysis uses 2,000 Monte Carlo
replications per cell and may take several hours.

The components can also be run separately:

```sh
Rscript run_nnar_validation_selection.R
Rscript run_simulation.R
Rscript run_simulation_extensions.R
Rscript run_fx.R
```

For a short code check, set `JTSA_MC_REPLICATIONS=10` and
`JTSA_SIM_EXTENSION_REPLICATIONS=10` and direct the output to new folders.
The reported tables use 2,000 replications.

## Folders

```text
data/
  raw/                 original public FRED CSV files
  processed/           inputs used by the R programs
results/
  monte_carlo/         baseline size and power results
  simulation_extensions/ matched calibration and AR(1) power results
  nnar_selection/      validation results and selected neural model
  fx/                  exchange-rate tests and diagnostics
```

All R programs and their three configuration files are in this top-level
directory.

## JSON files

JSON is a plain-text format used here to keep numerical settings separate from
the R programs. The R code reads these files directly:

- `config.json`: common simulation and exchange-rate settings.
- `nnar_validation_grid.json`: neural-model candidates and selection rule.
- `simulation_extensions_config.json`: additional simulation settings.
- `data/processed/training_scaler.json`: fixed training-sample scaling values.
- `results/nnar_selection/nnar_validation_registry.json`: identifies the
  selected fitted neural model used by `run_fx.R`.

No other JSON files are included.

## Data

The six files in `data/raw/` are public daily exchange rates from the Federal
Reserve Board H.10 release, downloaded through FRED on 18 July 2026:

| Currency | Series | Transformation |
| --- | --- | --- |
| AUD | DEXUSAL | used directly |
| CAD | DEXCAUS | reciprocal |
| JPY | DEXJPUS | reciprocal |
| GBP | DEXUSUK | used directly |
| CHF | DEXSZUS | reciprocal |
| SEK | DEXSDUS | reciprocal |

All levels are expressed as U.S. dollars per unit of foreign currency. Returns
are 100 times the change in log level on complete common dates. No
interpolation, forward filling, or winsorization is used.

The model-fitting sample covers 1990–2012, neural-model selection uses
2013–2017, the primary test uses 2018–2020, and the later comparison uses
2020–2026.
