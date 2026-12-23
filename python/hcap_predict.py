#!/usr/bin/env python3
"""Prediction of a score from component features, in sample and under cross-validation.

    python python/hcap_predict.py config/prediction_example.json

A baseline model holds the baseline covariates (for example age and sex). Every other model adds the
features of one method to the baseline. For each regressor the script reports

  in sample       R2, increase of R2 over the baseline, RMSE, MSE, and a p-value of the increase
                  (OLS: nested partial F test; other regressors: bootstrap that resamples subjects
                  and refits the models with the selected hyperparameters)
  cross-validated R2 of the pooled out-of-fold predictions, its increase over the baseline, RMSE, MSE,
                  a bootstrap p-value of the increase, and the difference in R2 between a reference
                  method and every other method with its bootstrap p-value (subjects are resampled
                  within the test folds, predictions are held fixed)

Hyperparameters are chosen by grid search with an inner three-fold cross-validation, within each
training fold for the cross-validated results and on all subjects for the in-sample results. The
features and the score are standardized inside the fitted pipeline. P-values are adjusted by
Benjamini-Hochberg within each column of the result table.
"""
import json
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import f as fdist
from sklearn.base import clone
from sklearn.compose import TransformedTargetRegressor
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.model_selection import GridSearchCV, KFold
from sklearn.pipeline import Pipeline
from sklearn.preprocessing import StandardScaler
from sklearn.svm import SVR

REGRESSORS = ('OLS', 'Ridge', 'SVR', 'XGBoost', 'RF')


def make_estimator(name, p, n_jobs=1):
    """Regressor `name` for p predictors and its hyperparameter grid."""
    if name == 'OLS':
        e, grid = LinearRegression(), [{}]
    elif name == 'Ridge':
        e, grid = Ridge(), [dict(alpha=a) for a in [.1, 1, 10, 100, 1000, 10000]]
    elif name == 'SVR':
        e = SVR(kernel='rbf', epsilon=.1, max_iter=10000)
        grid = [dict(C=c, gamma=g / p) for c in [.1, 1, 10] for g in [.1, 1]]
    elif name == 'RF':
        e = RandomForestRegressor(n_estimators=300, n_jobs=n_jobs, random_state=0)
        grid = [dict(max_depth=d, min_samples_leaf=l) for d in [3, 8, None] for l in [5, 15]]
    elif name == 'XGBoost':
        from xgboost import XGBRegressor
        e = XGBRegressor(n_estimators=300, learning_rate=.05, objective='reg:squarederror', tree_method='hist', n_jobs=1, random_state=0)
        grid = [dict(max_depth=d, reg_lambda=l) for d in [2, 3, 5] for l in [1, 10]]
    else:
        raise ValueError(f'Unknown regressor {name}')
    e = TransformedTargetRegressor(regressor=Pipeline([('scale', StandardScaler()), ('model', e)]), transformer=StandardScaler())
    return e, [{'regressor__model__' + k: [v] for k, v in row.items()} for row in grid]


def scores(y, pred):
    """R2, RMSE and MSE of every column of pred."""
    err = np.mean((y[:, None] - pred) ** 2, axis=0)
    return np.column_stack([1 - err / np.mean((y - y.mean()) ** 2), np.sqrt(err), err])


def boot_test(obs_a, obs_b, boot_a, boot_b):
    """Difference a - b with its basic bootstrap interval and two-sided p-value."""
    d = obs_a - obs_b; z = boot_a - boot_b; B = len(z); lo, hi = np.quantile(z, [.025, .975])
    p = min(1., 2 * min((1 + np.sum(z >= 2 * d)) / (B + 1), (1 + np.sum(z <= 2 * d)) / (B + 1)))
    return d, 2 * d - hi, 2 * d - lo, p


def nested_f(X_small, X_big, y):
    """Partial F test of the predictors that X_big adds to X_small (least squares with intercept)."""
    def fit(a):
        z = np.column_stack([np.ones(len(y)), StandardScaler().fit_transform(a)])
        coef, _, rank, _ = np.linalg.lstsq(z, y, rcond=None)
        return float(np.sum((y - z @ coef) ** 2)), rank
    rss0, r0 = fit(X_small); rss1, r1 = fit(X_big); df1, df2 = r1 - r0, len(y) - r1
    F = max(0., (rss0 - rss1) / df1 / (rss1 / df2))
    return F, df1, df2, float(fdist.sf(F, df1, df2))


def evaluate(name, X, y, fold, n_boot_cv=10000, n_boot_in=None, rng_cv=None, rng_in=None, n_jobs=1, progress=None):
    """Evaluate one regressor.

    X     dict: model name -> predictor matrix. The first entry is the baseline, every other entry holds
          the baseline columns followed by the features of one method.
    fold  fold label of every subject.
    Returns the observed metrics (models x [R2, RMSE, MSE]) and their bootstrap replicates, in sample
    and cross-validated.
    """
    names = list(X); n = len(y); folds = np.unique(fold)
    rng_cv = rng_cv or np.random.default_rng(0); rng_in = rng_in or np.random.default_rng(1)
    if n_boot_in is None: n_boot_in = 10000 if name in ('OLS', 'Ridge') else 1000

    def search(a, b, cv):
        e, grid = make_estimator(name, a.shape[1], n_jobs)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            return GridSearchCV(e, grid, scoring='r2', cv=cv, n_jobs=1, error_score='raise').fit(a, b)

    # cross-validation: hyperparameters are tuned inside each training fold
    oof = np.full((n, len(names)), np.nan)
    for f in folds:
        tr, te = np.flatnonzero(fold != f), np.flatnonzero(fold == f)
        inner = list(KFold(3, shuffle=True, random_state=0).split(tr))
        for j, m in enumerate(names):
            oof[te, j] = search(X[m][tr], y[tr], inner).predict(X[m][te])
    assert np.isfinite(oof).all()
    strata = [np.flatnonzero(fold == f) for f in folds]
    cv_boot = np.empty((n_boot_cv, len(names), 3))
    for b in range(n_boot_cv):
        ix = np.concatenate([rng_cv.choice(s, len(s), replace=True) for s in strata])
        cv_boot[b] = scores(y[ix], oof[ix])

    # in sample: hyperparameters are tuned on all subjects, then held fixed in the bootstrap refits
    inner = list(KFold(3, shuffle=True, random_state=0).split(y)); fits, pred = {}, []
    for m in names:
        s = search(X[m], y, inner); fits[m] = s.best_estimator_; pred.append(s.predict(X[m]))
    pred = np.column_stack(pred)
    in_boot = np.empty((n_boot_in, len(names), 3))
    for b in range(n_boot_in):
        ix = rng_in.integers(n, size=n)
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            pp = [clone(fits[m]).fit(X[m][ix], y[ix]).predict(X[m][ix]) for m in names]
        in_boot[b] = scores(y[ix], np.column_stack(pp))
        if progress and (b + 1) % progress == 0: print(f'  {name}: in-sample bootstrap {b + 1}/{n_boot_in}', flush=True)
    return dict(names=names, oof=oof, cv=scores(y, oof), cv_boot=cv_boot, ins=scores(y, pred), ins_boot=in_boot)


def summarize(name, res, X, y, reference=None):
    """One row per model: metrics, increases over the baseline and unadjusted p-values."""
    names = res['names']; rows = []
    for j, m in enumerate(names):
        row = dict(regressor=name, method=m, n=len(y), in_R2=res['ins'][j, 0], in_RMSE=res['ins'][j, 1], in_MSE=res['ins'][j, 2],
                   cv_R2=res['cv'][j, 0], cv_RMSE=res['cv'][j, 1], cv_MSE=res['cv'][j, 2])
        if j > 0:
            d, lo, hi, p = boot_test(res['ins'][j, 0], res['ins'][0, 0], res['ins_boot'][:, j, 0], res['ins_boot'][:, 0, 0])
            row.update(in_dR2=d, in_p=p)
            if name == 'OLS':
                F, df1, df2, pF = nested_f(X[names[0]], X[m], y); row.update(in_F=F, in_df1=df1, in_df2=df2, in_p=pF)
            d, lo, hi, p = boot_test(res['cv'][j, 0], res['cv'][0, 0], res['cv_boot'][:, j, 0], res['cv_boot'][:, 0, 0])
            row.update(cv_dR2=d, cv_dR2_low=lo, cv_dR2_high=hi, cv_p=p)
            if reference and m != reference:
                r = names.index(reference)
                d, lo, hi, p = boot_test(res['cv'][r, 0], res['cv'][j, 0], res['cv_boot'][:, r, 0], res['cv_boot'][:, j, 0])
                row.update(ref_minus_method=d, ref_low=lo, ref_high=hi, ref_p=p)
        rows.append(row)
    return pd.DataFrame(rows)


def bh(p):
    """Benjamini-Hochberg adjusted p-values (missing values are left out of the family)."""
    p = np.asarray(p, float); out = np.full(len(p), np.nan); k = np.flatnonzero(np.isfinite(p))
    if len(k):
        q = p[k]; o = np.argsort(q); m = len(q); a = np.empty(m)
        a[o] = np.minimum.accumulate((q[o] * m / np.arange(1, m + 1))[::-1])[::-1]; out[k] = np.minimum(a, 1)
    return out


def load_inputs(cfg):
    """Cohort table and predictor matrices. Subjects with a missing score are dropped."""
    coh = pd.read_csv(cfg['cohort_csv'], dtype={'subject_id': str}).set_index('subject_id')
    coh = coh.dropna(subset=[cfg['outcome']])
    base = coh[cfg['baseline']].to_numpy(float); X = {'Baseline': base}
    for method, files in cfg['features'].items():
        files = [files] if isinstance(files, str) else files
        parts = [pd.read_csv(f, dtype={'subject_id': str}).set_index('subject_id') for f in files]
        if len(parts) > 1: parts = [x.add_prefix(f'{Path(f).stem}__') for x, f in zip(parts, files)]
        feat = pd.concat(parts, axis=1, join='inner')
        missing = set(coh.index) - set(feat.index)
        if missing: raise ValueError(f'{len(missing)} subjects of the cohort have no features of method {method}')
        X[method] = np.column_stack([base, feat.loc[coh.index].to_numpy(float)])
    if not all(np.isfinite(a).all() for a in X.values()): raise ValueError('Predictors contain missing values')
    y = coh[cfg['outcome']].to_numpy(float)
    if cfg.get('fold_column'):
        fold = coh[cfg['fold_column']].to_numpy()
    else:
        fold = np.empty(len(y), int)
        for f, (_, te) in enumerate(KFold(int(cfg.get('n_folds', 5)), shuffle=True, random_state=int(cfg.get('seed', 0))).split(y)): fold[te] = f
    return coh, X, y, fold


def main(path):
    cfg = json.loads(Path(path).read_text()); out = Path(cfg['output_dir']); out.mkdir(parents=True, exist_ok=True)
    coh, X, y, fold = load_inputs(cfg); seed = int(cfg.get('seed', 0)); bs = cfg.get('bootstrap', {})
    tables = []
    for i, name in enumerate(cfg.get('regressors', REGRESSORS)):
        res = evaluate(name, X, y, fold, int(bs.get('cross_validated', 10000)), bs.get('in_sample', {}).get(name),
                       np.random.default_rng([seed, i, 0]), np.random.default_rng([seed, i, 1]), int(cfg.get('n_jobs', 1)), progress=200)
        tables.append(summarize(name, res, X, y, cfg.get('reference')))
        if cfg.get('save_predictions'):
            pd.DataFrame(res['oof'], index=coh.index, columns=res['names']).assign(score=y, fold=fold).to_csv(out / f'out_of_fold_predictions_{name}.csv')
        print(f'{name} done', flush=True)
    t = pd.concat(tables, ignore_index=True)
    for col in ('in_p', 'cv_p', 'ref_p'):                      # one family per column of the table
        if col in t: t[col + '_adj'] = bh(t[col])
    t.to_csv(out / 'prediction_results.csv', index=False)
    show = [c for c in ('regressor', 'method', 'in_R2', 'in_dR2', 'in_p_adj', 'cv_R2', 'cv_dR2', 'cv_p_adj', 'ref_minus_method', 'ref_p_adj') if c in t]
    print(t[show].round(3).to_string(index=False))


if __name__ == '__main__':
    if len(sys.argv) != 2: sys.exit('Usage: hcap_predict.py config.json')
    main(sys.argv[1])
