# Connectivity scores of fitted components, used as features for prediction.
# For record i and component k:
#   joint score             log(gamma_k' S_i gamma_k)
#   wavelet-specific score  log(gamma_kw' S_i gamma_kw), with the loadings of wavelet w only
# Both are computed on the original wavelet FC. Depends on hcap_utils.R.

# Returns list(joint = n x K matrix, wavelet = n x (number of used component-wavelet pairs) matrix).
# A component-wavelet pair is left out when the component has no loading in that wavelet.
hcap_scores <- function(Sy, gamma, n_wavelets = 3L) {
  gamma <- as.matrix(gamma); p <- nrow(gamma); N <- p %/% n_wavelets; K <- ncol(gamma)
  require_ok(dim(Sy)[1L] == p, "Sy and gamma do not match")
  joint <- vapply(seq_len(K), function(k) log(quad_scores(Sy, gamma[, k])), numeric(dim(Sy)[3L]))
  joint <- matrix(joint, ncol = K, dimnames = list(NULL, paste0("C", seq_len(K))))
  cols <- list()
  for (k in seq_len(K)) for (w in seq_len(n_wavelets)) {
    g <- numeric(p); idx <- (w - 1L) * N + seq_len(N); g[idx] <- gamma[idx, k]
    if (sqrt(sum(g^2)) > 1e-10) cols[[sprintf("C%d_W%d", k, w)]] <- log(quad_scores(Sy, g))
  }
  list(joint = joint, wavelet = do.call(cbind, cols))
}

# One row per subject. With several records per subject (for example task and rest), the scores of
# each record type are placed side by side, with the record label as a prefix of the column names.
scores_by_subject <- function(scores, subject_id, label = NULL) {
  scores <- as.matrix(scores)
  if (is.null(label)) {
    require_ok(!anyDuplicated(subject_id), "Several records per subject need a record label")
    return(data.frame(subject_id = subject_id, scores, check.names = FALSE))
  }
  parts <- lapply(unique(label), function(l) {
    i <- which(label == l); require_ok(!anyDuplicated(subject_id[i]), "A subject has two records with the same label")
    x <- data.frame(subject_id = subject_id[i], scores[i, , drop = FALSE], check.names = FALSE)
    names(x)[-1L] <- paste0(l, "__", names(x)[-1L]); x
  })
  Reduce(function(a, b) merge(a, b, by = "subject_id", sort = FALSE), parts)
}
