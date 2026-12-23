#!/usr/bin/env Rscript
# Fit the HCAP components of one comparison.
#   Rscript scripts/run_fit.R config/<analysis>.json
# Writes gamma.csv, beta.csv, components.csv and hcap_fit.rds to <output_dir>/fit. An interrupted run
# can be restarted with the same command; finished candidate fits are read back from disk.
suppressPackageStartupMessages({library(jsonlite); library(rhdf5)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1L])))
for (f in c("hcap_utils.R", "hcap_fit.R", "hcap_io.R")) source(file.path(here, "..", "R", f))
arg <- commandArgs(trailingOnly = TRUE); require_ok(length(arg) == 1L, "Usage: run_fit.R config.json")
cfg <- read_config(arg[1L]); par <- cfg$parameters
cores <- suppressWarnings(as.integer(Sys.getenv("HCAP_CORES", NA)))
if (is.finite(cores) && cores >= 1L) par$cores <- cores
rec <- read_records(cfg$records_csv, cfg$covariates)
p <- as.integer(cfg$n_regions) * par$n_wavelets
Sy <- read_fc_cube(cfg$wavelet_fc_h5, cfg$h5_dataset %||% "correlation", p, rec$record_index)
require_ok(dim(Sy)[3L] == nrow(rec$X), "The FC cube and the records table have different numbers of records")
fit <- fit_hcap(Sy, rec$X, rec$time_lengths, par, file.path(cfg$output_dir, "fit"))
print(fit$summary, digits = 4)
