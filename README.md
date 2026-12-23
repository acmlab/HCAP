# HCAP

Code for harmonic covariate-assisted principal regression (HCAP), from the paper *Mapping Functional
Networks from Structural Priors via Sparse Harmonic Covariate-Assisted Principal Regression*.

HCAP finds sparse components of the wavelet functional connectivity (FC) whose connectivity depends on
covariates. For record `i` with wavelet FC matrix `S_i` and a unit loading vector `gamma`,

    log(gamma' S_i gamma) = x_i' beta + error,    x_i = (1, Group_i, covariates_i).

A component minimizes `RSS / TSS` of this regression plus a sparse group penalty on `gamma`.

## Contents

| Step | Command | What it does |
|---|---|---|
| 1. Fit | `Rscript scripts/run_fit.R config.json` | Extracts the components one at a time |
| 2. Bootstrap | `Rscript scripts/run_bootstrap.R config.json` | Tests the covariate effects with the loading vectors held fixed |
| 3. Scores | `Rscript scripts/run_scores.R config.json` | Computes the connectivity of every component for every subject |
| 4. Prediction | `python python/hcap_predict.py prediction.json` | Evaluates how much the scores add to a baseline model |

The functions are in `R/` and `python/`. Example configurations are in `config/`.

## Requirements

- R 4.5 with the packages `jsonlite` and `rhdf5`
- Python 3.9 or later with `numpy`, `pandas`, `scipy`, `scikit-learn` and `xgboost` (prediction only)

## Input

- **Wavelet FC.** An HDF5 file with a dataset `correlation` of dimension `p x p x n` or `n x p x p`,
  where `p = N x W` for `N` centers and `W` wavelets. Loadings are ordered by wavelet and by center
  within each wavelet.
- **Records table.** A CSV file with one row per record, in the order of the FC. Columns: `subject_id`,
  `timepoints`, `Group` (0 or 1) and the covariates named in the configuration.
- **Configuration.** See `config/fit_example.json`. For the prediction, see
  `config/prediction_example.json`.

## Output

| Folder | Files |
|---|---|
| `fit/` | `gamma.csv` (loading vectors), `beta.csv` (coefficients), `components.csv` (penalty, `R^2`, number of non-zero loadings and cumulative DfD of every component) |
| `bootstrap/` | `effects.csv` (estimate, standard error, Wald interval and p-value of every effect on the joint and the wavelet-specific connectivity) |
| `scores/` | `scores_joint.csv`, `scores_wavelet.csv` (one row per subject) |
| prediction | `prediction_results.csv` (in-sample and cross-validated `R^2`, its increase over the baseline, RMSE, MSE and p-values for every regressor and method) |

## Main settings

| Setting | Default | Meaning |
|---|---|---|
| `n_wavelets` | 3 | Wavelets per center |
| `alpha` | 0.9 | Weight of the group penalty against the l1 penalty |
| `n_starts`, `shrinkage` | 5, 0.1 | Starting directions per component and shrinkage of the group-mean matrices they are computed from |
| `lambda_min`, `lambda_max`, `lambda_count` | 0.03, 1, 16 | Log-spaced penalty grid |
| `max_iter`, `tol` | 2000, 1e-4 | Iteration limit and tolerance of one fit |
| `dfd_threshold` | 2 | Extraction stops when the cumulative deviation from diagonality exceeds this value |
| `selection` | | Rule for choosing among the candidates of a component, see below |
| bootstrap `B`, `resampling` | 1000, `subject` | Number of samples. `subject` keeps all records of a subject together, `stratified` resamples within each group |

## Selection of a component

Every penalty is fitted from every starting direction. A candidate is kept when its TSS is at least
`tss_min` (0.05) times that of its starting direction and its `R^2` is at least that of its starting
direction. Among the kept candidates, the sparsest one is taken that reaches the minimum `R^2`
(`r2_min_tiers` or `r2_min_by_component`, optional). Without a minimum, or if no candidate reaches it,
the sparsest one with `R^2` at least `r2_fraction` (0.7) times the best `R^2` is taken. If no candidate
is kept, the fit with the smallest BIC is selected.

## Notes

- The bootstrap intervals and p-values are conditional on the selected components.
- In the prediction, the components are estimated from all subjects before the cross-validation. Their
  estimation uses the group label and not the score. The cross-validated `R^2` can still be optimistic.
