#!/usr/bin/env Rscript
# Connectivity scores of the fitted components for every subject (features for prediction).
#   Rscript scripts/run_scores.R config/<analysis>.json
# Reads <output_dir>/fit/gamma.csv and writes scores_joint.csv and scores_wavelet.csv to
# <output_dir>/scores, with one row per subject. With several records per subject, the scores of each
# record type become separate columns, named by the column `label` of the records table (for example
# TASK and REST) or, without that column, by the group (Group0, Group1).
suppressPackageStartupMessages({library(jsonlite); library(rhdf5)})
args <- commandArgs(trailingOnly = FALSE)
here <- dirname(normalizePath(sub("^--file=", "", args[grep("^--file=", args)][1L])))
for (f in c("hcap_utils.R", "hcap_fit.R", "hcap_scores.R", "hcap_io.R")) source(file.path(here, "..", "R", f))
arg <- commandArgs(trailingOnly = TRUE); require_ok(length(arg) == 1L, "Usage: run_scores.R config.json")
cfg <- read_config(arg[1L]); par <- cfg$parameters
rec <- read_records(cfg$records_csv, cfg$covariates)
tab <- read.csv(cfg$records_csv, stringsAsFactors = FALSE, check.names = FALSE)
label <- if ("label" %in% names(tab)) as.character(tab$label) else
         if (anyDuplicated(rec$subject_id)) paste0("Group", rec$X[, "Group"]) else NULL   # several records per subject
p <- as.integer(cfg$n_regions) * par$n_wavelets
Sy <- read_fc_cube(cfg$wavelet_fc_h5, cfg$h5_dataset %||% "correlation", p, rec$record_index)
g <- read.csv(file.path(cfg$output_dir, "fit", "gamma.csv"), check.names = FALSE)
s <- hcap_scores(Sy, as.matrix(g[, setdiff(names(g), "loading"), drop = FALSE]), par$n_wavelets)
dir <- file.path(cfg$output_dir, "scores")
atomic_csv(scores_by_subject(s$joint, rec$subject_id, label), file.path(dir, "scores_joint.csv"))
atomic_csv(scores_by_subject(s$wavelet, rec$subject_id, label), file.path(dir, "scores_wavelet.csv"))
cat("joint scores:", ncol(s$joint), " wavelet-specific scores:", ncol(s$wavelet), "\n")
