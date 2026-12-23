#!/usr/bin/env Rscript
# Bootstrap the covariate effects of the fitted components, with the loading vectors held fixed.
#   Rscript scripts/run_bootstrap.R config/<analysis>.json
# Reads <output_dir>/fit/gamma.csv and writes effects.csv and bootstrap_draws.csv to
# <output_dir>/bootstrap. effects.csv has one row per component, connectivity (Joint, W1, ...) and
# term of the design, with the estimate, the bootstrap standard error, the Wald interval and p-value.
suppressPackageStartupMessages({library(jsonlite); library(rhdf5)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1L])))
for (f in c("hcap_utils.R", "hcap_fit.R", "hcap_bootstrap.R", "hcap_io.R")) source(file.path(here, "..", "R", f))
arg <- commandArgs(trailingOnly = TRUE); require_ok(length(arg) == 1L, "Usage: run_bootstrap.R config.json")
cfg <- read_config(arg[1L]); par <- cfg$parameters; bs <- cfg$bootstrap %||% list()
rec <- read_records(cfg$records_csv, cfg$covariates)
p <- as.integer(cfg$n_regions) * par$n_wavelets
Sy <- read_fc_cube(cfg$wavelet_fc_h5, cfg$h5_dataset %||% "correlation", p, rec$record_index)
tab <- read.csv(file.path(cfg$output_dir, "fit", "gamma.csv"), check.names = FALSE)
gamma <- as.matrix(tab[, setdiff(names(tab), "loading"), drop = FALSE])
derived <- lapply(bs$derived %||% list(), unlist)
out <- bootstrap_effects(Sy, rec$X, gamma, rec$subject_id, n_wavelets = par$n_wavelets,
                         B = as.integer(bs$B %||% 1000L), seed = as.integer(bs$seed %||% 0L),
                         resampling = bs$resampling %||% "subject", views = unlist(bs$views %||% "stage"),
                         derived = if (length(derived)) derived else NULL, coefficient_tol = par$coefficient_tol)
dir <- file.path(cfg$output_dir, "bootstrap")
atomic_csv(out$effects, file.path(dir, "effects.csv")); atomic_csv(out$draws, file.path(dir, "bootstrap_draws.csv"))
print(out$effects[out$effects$feature == "Joint" & out$effects$term == "Group", c("component", "view", "beta", "se", "p_wald")], digits = 4)
