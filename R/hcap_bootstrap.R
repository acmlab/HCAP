# Bootstrap inference for the covariate effects of fitted HCAP components.
#
# The loading vectors are held fixed. For component k the connectivity of every record is
#   joint:             z_ik  = log(gamma_k' S_i^(k) gamma_k)
#   wavelet-specific:  z_ikw = log(gamma_kw' S_iw^(k) gamma_kw),   w = 1, ..., W
# where S_i^(k) is the wavelet FC after the first k - 1 components are removed (view "stage"; view
# "raw" uses the original S_i). Each connectivity is regressed on the design X by least squares, and
# the regression is repeated on B resampled data sets. The standard deviation of the bootstrap
# estimates gives the standard error of the Wald interval and of the p-value.
# Depends on hcap_utils.R and hcap_fit.R.

# Index vectors of the B bootstrap samples.
#   "subject":    resample subjects with replacement and keep all records of a drawn subject together
#                 (for example the task record and the rest record of a participant)
#   "stratified": resample records with replacement within each group (one record per subject)
bootstrap_draws <- function(subject_id, group, B, resampling = c("subject", "stratified")) {
  resampling <- match.arg(resampling)
  if (resampling == "subject") {
    id <- as.character(subject_id); people <- unique(id); rec <- split(seq_along(id), id)[people]
    lapply(seq_len(B), function(b) unlist(rec[sample.int(length(people), length(people), TRUE)], use.names = FALSE))
  } else {
    i0 <- which(group == 0L); i1 <- which(group == 1L)
    lapply(seq_len(B), function(b) c(sample(i0, length(i0), TRUE), sample(i1, length(i1), TRUE)))
  }
}

# gamma      p x K matrix of loading vectors (columns), as returned by fit_hcap
# derived    optional named list of linear combinations of coefficients, for example
#            list(Group_men = c(Group = 1, Group_sex_M = 1)) for the group effect in men of a
#            model with the interaction Group_sex_M
# Returns list(effects = one row per component x view x feature x term, draws = bootstrap estimates).
bootstrap_effects <- function(Sy, X, gamma, subject_id, n_wavelets = 3L, B = 1000L, seed = 0L,
                              resampling = c("subject", "stratified"), views = "stage",
                              derived = NULL, coefficient_tol = 1e-3) {
  resampling <- match.arg(resampling)
  gamma <- as.matrix(gamma); p <- nrow(gamma); n <- nrow(X); N <- p %/% n_wavelets
  require_ok(dim(Sy)[1L] == p && dim(Sy)[3L] == n && length(subject_id) == n, "Sy, X, gamma and subject_id do not match")
  require_ok(all(views %in% c("stage", "raw")), "views must be 'stage' and/or 'raw'")
  for (nm in names(derived)) require_ok(all(names(derived[[nm]]) %in% colnames(X)), paste("Unknown term in derived effect", nm))
  set.seed(seed)
  draws <- bootstrap_draws(subject_id, as.integer(X[, 2L]), B, resampling)
  coefs <- function(z, i) {
    b <- qr.coef(qr(X[i, , drop = FALSE]), z[i])
    c(b, vapply(derived, function(w) sum(unlist(w) * b[names(w)]), 0))
  }
  rows <- list(); boot <- list()
  for (k in seq_len(ncol(gamma))) {
    stage <- if (k == 1L) Sy else deflate(Sy, gamma[, seq_len(k - 1L), drop = FALSE])
    for (view in views) {
      S <- if (view == "stage") stage else Sy
      for (w in 0:n_wavelets) {
        g <- gamma[, k]
        if (w > 0L) {                                   # keep the loadings of wavelet w only
          g[-((w - 1L) * N + seq_len(N))] <- 0
          if (all(abs(g) <= coefficient_tol)) next      # the component does not use this wavelet
        }
        feature <- if (w == 0L) "Joint" else paste0("W", w)
        z <- log_connectivity(S, g)
        est <- coefs(z, seq_len(n))
        bs <- vapply(draws, function(i) coefs(z, i), numeric(length(est)))
        for (j in seq_along(est)) {
          v <- bs[j, ]; se <- sd(v); key <- paste(k, view, feature, names(est)[j])
          rows[[key]] <- data.frame(component = k, view = view, feature = feature, term = names(est)[j], n = n,
            beta = est[[j]], se = se, wald_low = est[[j]] - 1.96 * se, wald_high = est[[j]] + 1.96 * se,
            p_wald = 2 * pnorm(-abs(est[[j]] / se)),
            pct_low = unname(quantile(v, .025)), pct_high = unname(quantile(v, .975)), B = B)
          boot[[key]] <- data.frame(component = k, view = view, feature = feature, term = names(est)[j],
                                    draw = seq_len(B), beta = v)
        }
      }
    }
  }
  effects <- do.call(rbind, rows); rownames(effects) <- NULL
  draws_table <- do.call(rbind, boot); rownames(draws_table) <- NULL
  list(effects = effects, draws = draws_table)
}

# Benjamini-Hochberg adjustment within a family of tests, as used for the reported p-values.
bh_adjust <- function(p) p.adjust(p, method = "BH")
