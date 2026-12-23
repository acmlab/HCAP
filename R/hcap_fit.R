# HCAP: sparse covariate-assisted principal regression on wavelet FC.
#
# Model, for record i and a unit direction gamma (length p = N * W, ordered by wavelet and by
# center within each wavelet):
#     z_i = log(gamma' S_i gamma) = x_i' beta + error,
# where S_i is the p x p wavelet FC (Pearson) matrix of record i and x_i = (1, Group, covariates).
# A component minimizes RSS / TSS (= 1 - R^2) of this regression plus a sparse group penalty
#     lambda * (alpha * sum_q ||gamma_q||_2 + (1 - alpha) * ||gamma||_1),
# where gamma_q collects the W loadings of center q. Components are extracted one at a time.
# Depends on hcap_utils.R.

hcap_defaults <- function() list(
  n_wavelets = 3L,          # W
  alpha = 0.9,              # mix of the group penalty and the l1 penalty
  shrinkage = 0.1,          # shrinkage of the two group-mean matrices used for the starting directions
  n_starts = 5L,            # starting directions per component
  lambda_min = 0.03,        # penalty grid: lambda_count values, log-spaced from lambda_min to lambda_max
  lambda_max = 1,
  lambda_count = 16L,
  max_iter = 2000L,         # proximal gradient iterations per fit
  tol = 1e-4,               # stop when gamma and beta change by at most tol
  coefficient_tol = 1e-3,   # a loading counts as non-zero when its absolute value exceeds this
  tss_guard = 0.05,         # a step is accepted only if TSS stays >= tss_guard * TSS(start)
  dfd_threshold = 2,        # stop when the cumulative deviation from diagonality exceeds this
  max_components = 30L,
  seed = 42L,
  cores = 1L,
  # selection among the lambda x start candidates of one component (see select_candidate)
  selection = list(tss_min = 0.05, r2_fraction = 0.7, r2_min_tiers = NULL,
                   r2_min_by_component = NULL, near_best_margin = NULL)
)

lambda_grid <- function(par) exp(seq(log(par$lambda_min), log(par$lambda_max), length.out = par$lambda_count))

# ---------------------------------------------------------------------------------------------
# Fit statistics of one direction
# ---------------------------------------------------------------------------------------------
score_fit <- function(Sy, X, gamma, beta, coefficient_tol) {
  z <- log_connectivity(Sy, gamma)
  rss <- sum((z - drop(X %*% beta))^2)
  tss <- sum((z - mean(z))^2)
  df <- max(sum(abs(gamma) > coefficient_tol) - 1L, 0L)
  n <- length(z)
  if (!is.finite(rss) || !is.finite(tss) || rss <= 0 || tss <= 0)
    return(c(rss = rss, tss = tss, df = df, n = n, bic = NA_real_, r2 = NA_real_))
  c(rss = rss, tss = tss, df = df, n = n, bic = n * log(rss / tss) + log(n) * df, r2 = 1 - rss / tss)
}

# ---------------------------------------------------------------------------------------------
# Starting directions: generalized eigenvectors of the two shrunken group-mean matrices
# ---------------------------------------------------------------------------------------------
group_means <- function(Sy, group) {
  lapply(0:1, function(g) {
    require_ok(any(group == g), "Both groups must be present")
    S <- apply(Sy[, , group == g, drop = FALSE], c(1L, 2L), mean)
    (S + t(S)) / 2
  })
}

# Leading and trailing generalized eigenvectors of (S1, S0), plus n_starts - 2 drawn at random
# from the interior of the spectrum. Call set.seed() before this function.
starting_directions <- function(Sy, group, shrinkage = 0.1, n_starts = 5L, eps = 1e-6) {
  means <- group_means(Sy, group)
  p <- nrow(means[[1L]])
  shrink <- function(S) (1 - shrinkage) * S + shrinkage * sum(diag(S)) / p * diag(p)
  A0 <- shrink(means[[1L]]); A1 <- shrink(means[[2L]])
  Uinv <- backsolve(chol(A0 + eps * diag(p)), diag(p))
  A <- t(Uinv) %*% A1 %*% Uinv; A <- (A + t(A)) / 2
  ee <- eigen(A, symmetric = TRUE); rk <- sum(abs(ee$values) > eps)
  require_ok(rk >= n_starts, "Too few generalized eigenvectors for the requested starts")
  ids <- c(1L, rk, sample(seq.int(2L, rk - 1L), n_starts - 2L))
  gamma <- Uinv %*% ee$vectors[, ids, drop = FALSE]
  gamma <- apply(gamma, 2, function(x) x / sqrt(sum(x^2)))
  list(gamma = gamma, eigen_index = ids, eigenvalue = ee$values[ids])
}

# ---------------------------------------------------------------------------------------------
# One fit: proximal gradient on RSS/TSS + sparse group penalty, with ||gamma||_2 = 1
# ---------------------------------------------------------------------------------------------
fit_direction <- function(Sy, X, Xinv, gamma0, lambda, par) {
  p <- dim(Sy)[1L]; n <- dim(Sy)[3L]
  N <- p %/% par$n_wavelets; W <- par$n_wavelets; alpha <- par$alpha
  Smat <- matrix(Sy, p, p * n)
  groups <- lapply(seq_len(N), function(q) q + (seq_len(W) - 1L) * N)   # the W loadings of center q
  state <- function(g) {
    SG <- matrix(crossprod(g, Smat), p, n)
    v <- pmax(colSums(g * SG), 1e-10)
    z <- log(v); beta <- drop(Xinv %*% z)
    r <- z - drop(X %*% beta); cc <- z - mean(z)
    rss <- sum(r^2); tss <- sum(cc^2)
    f <- rss / tss
    pen <- lambda * (alpha * sum(vapply(groups, function(k) sqrt(sum(g[k]^2)), 0)) + (1 - alpha) * sum(abs(g)))
    list(g = g, SG = SG, v = v, beta = beta, r = r, cc = cc, rss = rss, tss = tss, f = f, pen = pen, F = f + pen)
  }
  gradient <- function(s) {
    dz <- (2 / s$tss) * s$r - (2 * s$rss / s$tss^2) * s$cc
    drop(s$SG %*% (2 * dz / s$v))
  }
  prox <- function(u, t) {                       # soft-threshold, then shrink each center
    u <- sign(u) * pmax(abs(u) - t * lambda * (1 - alpha), 0)
    for (k in groups) {
      nk <- sqrt(sum(u[k]^2))
      u[k] <- if (nk > 0) u[k] * max(0, 1 - t * lambda * alpha / nk) else 0
    }
    u
  }
  g <- gamma0 / sqrt(sum(gamma0^2)); cur <- state(g)
  tss_floor <- par$tss_guard * cur$tss           # keeps the direction away from constant variance
  grad <- gradient(cur); t <- 0.1 / max(sqrt(sum(grad^2)), 1e-12)
  delta <- Inf; iteration <- 0L; reason <- "max_iter"
  for (iteration in seq_len(par$max_iter)) {
    grad <- gradient(cur); accepted <- FALSE; t <- t * 2
    for (half in 1:40) {                         # backtracking: the objective must decrease
      cand <- prox(cur$g - t * grad, t); norm <- sqrt(sum(cand^2))
      if (norm > 0) {
        new <- state(cand / norm)
        if (is.finite(new$F) && new$F <= cur$F - 1e-12 && new$tss >= tss_floor) { accepted <- TRUE; break }
      }
      t <- t / 2
    }
    if (!accepted) { delta <- 0; reason <- "tolerance"; break }
    delta <- max(max(abs(new$g - cur$g)), max(abs(new$beta - cur$beta)))
    cur <- new
    if (delta <= par$tol) { reason <- "tolerance"; break }
  }
  m <- score_fit(Sy, X, cur$g, cur$beta, par$coefficient_tol)
  list(gamma = drop(cur$g), beta = drop(cur$beta), r2 = unname(m[["r2"]]), rss = unname(m[["rss"]]),
       tss = unname(m[["tss"]]), df = unname(m[["df"]]), bic = unname(m[["bic"]]),
       converged = identical(reason, "tolerance"), iterations = as.integer(iteration), final_change = delta,
       objective = cur$f, penalty = cur$pen)
}

# ---------------------------------------------------------------------------------------------
# Selection among the candidates (all penalties x all starts) of one component
# ---------------------------------------------------------------------------------------------
# A candidate is valid when its TSS is at least tss_min x the TSS of its starting direction and its
# R^2 is at least that of its starting direction. Among valid candidates the sparsest one (smallest
# df, ties by BIC) is taken from the first non-empty tier:
#   1. R^2 >= each value of r2_min in turn (a minimum R^2 set for the dataset),
#   2. R^2 >= best valid R^2 - near_best_margin (only if r2_min was given and could not be reached),
#   3. R^2 >= r2_fraction x best valid R^2.
# If no tier applies, index is NA and the caller falls back to the smallest BIC.
select_candidate <- function(rows, tss_min = 0.05, r2_fraction = 0.7, r2_min = numeric(), near_best_margin = NA_real_) {
  rows$tss_ratio <- rows$tss / rows$start_tss
  rows$valid <- is.finite(rows$r2) & is.finite(rows$tss_ratio) & rows$tss_ratio >= tss_min & rows$r2 >= rows$start_r2
  best <- if (any(rows$valid)) max(rows$r2[rows$valid]) else Inf
  rows$strong <- rows$valid & rows$r2 >= r2_fraction * best
  sparsest <- function(kk) kk[order(rows$df[kk], rows$bic[kk])][1L]
  k <- NA_integer_; tier <- "smallest BIC"
  for (fl in r2_min) {
    kk <- which(rows$valid & rows$r2 >= fl)
    if (length(kk)) { k <- sparsest(kk); tier <- sprintf("R2 >= %.4f", fl); break }
  }
  if (is.na(k) && length(r2_min) && is.finite(near_best_margin) && is.finite(best)) {
    kk <- which(rows$valid & rows$r2 >= best - near_best_margin)
    if (length(kk)) { k <- sparsest(kk); tier <- sprintf("R2 >= best - %.2f", near_best_margin) }
  }
  if (is.na(k)) {
    kk <- which(rows$strong)
    if (length(kk)) { k <- sparsest(kk); tier <- sprintf("R2 >= %.2f x best", r2_fraction) }
  }
  list(index = k, tier = tier, rows = rows)
}

# Minimum R^2 values that apply to component `cap` under the selection settings.
r2_min_for <- function(sel, cap) {
  if (!is.null(sel$r2_min_by_component)) {
    v <- as.numeric(unlist(sel$r2_min_by_component))
    return(if (cap <= length(v)) v[cap] else min(v))
  }
  if (!is.null(sel$r2_min_tiers)) return(as.numeric(unlist(sel$r2_min_tiers)))
  numeric()
}

# ---------------------------------------------------------------------------------------------
# One component: starts, all candidate fits, selection
# ---------------------------------------------------------------------------------------------
tune_component <- function(cap, Sy, X, par, cap_dir = NULL) {
  grid <- lambda_grid(par); p <- dim(Sy)[1L]
  set.seed(par$seed + cap * 10000L)
  starts <- starting_directions(Sy, X[, 2L], par$shrinkage, par$n_starts)
  Xinv <- ols_projector(X)
  start_stats <- do.call(rbind, lapply(seq_len(par$n_starts), function(j) {
    g <- starts$gamma[, j]
    s <- score_fit(Sy, X, g, drop(Xinv %*% log_connectivity(Sy, g)), par$coefficient_tol)
    data.frame(start = j, start_r2 = unname(s[["r2"]]), start_tss = unname(s[["tss"]]))
  }))
  jobs <- expand.grid(lambda_index = seq_along(grid), start = seq_len(par$n_starts))
  jobs <- jobs[order(jobs$lambda_index, jobs$start), , drop = FALSE]
  if (!is.null(cap_dir)) dir.create(file.path(cap_dir, "candidates"), recursive = TRUE, showWarnings = FALSE)
  run <- function(i) {
    k <- jobs$lambda_index[i]; j <- jobs$start[i]
    file <- if (is.null(cap_dir)) NULL else file.path(cap_dir, "candidates", sprintf("lambda_%02d_start_%02d.rds", k, j))
    if (!is.null(file) && file.exists(file)) return(readRDS(file))       # resume an interrupted run
    fit <- fit_direction(Sy, X, Xinv, starts$gamma[, j], grid[k], par)
    if (!is.null(file)) atomic_rds(fit, file)
    fit
  }
  fits <- if (par$cores > 1L) parallel::mclapply(seq_len(nrow(jobs)), run, mc.cores = min(par$cores, nrow(jobs)), mc.set.seed = FALSE)
          else lapply(seq_len(nrow(jobs)), run)
  bad <- vapply(fits, function(f) inherits(f, "try-error") || is.null(f$gamma), logical(1))
  require_ok(!any(bad), sprintf("A candidate fit failed for component %d", cap))
  rows <- do.call(rbind, lapply(seq_along(fits), function(i) {
    f <- fits[[i]]
    data.frame(component = cap, lambda_index = jobs$lambda_index[i], lambda = grid[jobs$lambda_index[i]],
               start = jobs$start[i], r2 = f$r2, rss = f$rss, tss = f$tss, df = f$df, bic = f$bic,
               converged = f$converged, iterations = f$iterations)
  }))
  rows <- cbind(rows, start_stats[match(rows$start, start_stats$start), c("start_r2", "start_tss")])
  # fallback choice: the start with the highest R^2 within each penalty, then the smallest BIC
  best_in_lambda <- vapply(seq_along(grid), function(k) {
    cand <- which(rows$lambda_index == k & is.finite(rows$r2))
    require_ok(length(cand) > 0L, sprintf("No finite R2 at penalty %d of component %d", k, cap))
    cand[which.max(rows$r2[cand])]
  }, integer(1))
  eligible <- best_in_lambda[is.finite(rows$bic[best_in_lambda])]
  require_ok(length(eligible) > 0L, sprintf("No finite BIC for component %d", cap))
  fallback <- eligible[which.min(rows$bic[eligible])]
  sel <- par$selection
  pick <- select_candidate(rows, sel$tss_min, sel$r2_fraction, r2_min_for(sel, cap), sel$near_best_margin %||% NA_real_)
  chosen <- if (is.na(pick$index)) fallback else pick$index
  rows <- pick$rows; rows$selected <- seq_len(nrow(rows)) == chosen
  if (!is.null(cap_dir)) atomic_csv(rows, file.path(cap_dir, "candidates.csv"))
  c(fits[[chosen]], list(lambda = rows$lambda[chosen], start = rows$start[chosen], tier = pick$tier,
                         candidates = rows, starting_directions = starts$gamma))
}

# ---------------------------------------------------------------------------------------------
# Deflation and stopping rule
# ---------------------------------------------------------------------------------------------
# Remove the earlier components from every record, (I - Phi Phi') S_i (I - Phi Phi'), and rescale the
# result to a correlation matrix. Phi holds the earlier loading vectors in its columns.
deflate <- function(Sy, Phi) {
  out <- array(NA_real_, dim(Sy))
  for (i in seq_len(dim(Sy)[3L])) {
    S <- Sy[, , i]
    SP <- S %*% Phi
    C <- S - SP %*% t(Phi) - Phi %*% t(SP) + Phi %*% crossprod(Phi, SP) %*% t(Phi)
    C <- (C + t(C)) / 2
    v <- pmax(diag(C), 1e-12)
    R <- C / sqrt(outer(v, v)); R <- (R + t(R)) / 2
    R[R > 1] <- 1; R[R < -1] <- -1; diag(R) <- 1
    out[, , i] <- R
  }
  out
}

# Deviation from diagonality of the extracted components: the geometric mean over records, weighted
# by the number of time points, of prod(diag(Phi' S_i Phi)) / det(Phi' S_i Phi). It equals 1 when the
# components are uncorrelated in every record.
dfd_value <- function(Phi, Sy, time_lengths) {
  if (ncol(Phi) < 2L) return(1)
  v <- vapply(seq_len(dim(Sy)[3L]), function(i) {
    P <- crossprod(Phi, Sy[, , i] %*% Phi)
    d <- determinant(P, logarithm = TRUE); dg <- diag(P)
    if (d$sign <= 0 || any(!is.finite(dg)) || any(dg <= 0)) return(Inf)
    exp(sum(log(dg)) - as.numeric(d$modulus))
  }, numeric(1))
  if (any(!is.finite(v)) || any(v <= 0)) return(Inf)
  exp(weighted.mean(log(v), time_lengths))
}

# ---------------------------------------------------------------------------------------------
# Sequential extraction of the components
# ---------------------------------------------------------------------------------------------
# Sy            p x p x n array of wavelet FC matrices (Pearson), p = N * W
# X             n x d design matrix; column 1 is the intercept and column 2 the binary group
# time_lengths  number of time points of each record (weights of the stopping rule)
# par           list of settings, see hcap_defaults()
# out_dir       optional folder for the results and the per-candidate files (allows resuming)
fit_hcap <- function(Sy, X, time_lengths, par = hcap_defaults(), out_dir = NULL) {
  par <- modifyList(hcap_defaults(), par)
  p <- dim(Sy)[1L]; n <- dim(Sy)[3L]
  require_ok(dim(Sy)[2L] == p && nrow(X) == n && length(time_lengths) == n, "Sy, X and time_lengths do not match")
  require_ok(p %% par$n_wavelets == 0L, "p must be a multiple of n_wavelets")
  require_ok(all(X[, 1L] == 1) && all(X[, 2L] %in% 0:1) && length(unique(X[, 2L])) == 2L,
             "Column 1 of X must be the intercept and column 2 a binary group")
  require_ok(qr(X)$rank == ncol(X), "The design matrix is rank deficient")
  components <- list(); gamma <- NULL; dfd <- numeric(); stop_reason <- "max_components"
  for (cap in seq_len(par$max_components)) {
    current <- if (cap == 1L) Sy else deflate(Sy, gamma)
    cap_dir <- if (is.null(out_dir)) NULL else file.path(out_dir, sprintf("component_%02d", cap))
    comp <- tune_component(cap, current, X, par, cap_dir)
    components[[cap]] <- comp
    gamma <- cbind(gamma, comp$gamma); colnames(gamma) <- paste0("C", seq_len(cap))
    dfd[cap] <- dfd_value(gamma, Sy, time_lengths)
    message(sprintf("component %d: lambda = %.4g, R2 = %.4f, non-zero loadings = %d, cumulative DfD = %.3f (%s)",
                    cap, comp$lambda, comp$r2, comp$df + 1L, dfd[cap], comp$tier))
    # the component at which the threshold is exceeded is retained
    if (cap >= 2L && (!is.finite(dfd[cap]) || dfd[cap] > par$dfd_threshold)) { stop_reason <- "DfD"; break }
  }
  K <- length(components)
  beta <- do.call(cbind, lapply(components, `[[`, "beta"))
  dimnames(beta) <- list(colnames(X), paste0("C", seq_len(K)))
  summary <- do.call(rbind, lapply(seq_len(K), function(k) with(components[[k]], data.frame(
    component = k, lambda = lambda, start = start, r2 = r2, rss = rss, tss = tss, df = df, bic = bic,
    converged = converged, iterations = iterations, cumulative_dfd = dfd[k], selection_tier = tier))))
  fit <- list(gamma = gamma, beta = beta, dfd = dfd, summary = summary, stop_reason = stop_reason,
              components = components, par = par)
  if (!is.null(out_dir)) {
    atomic_csv(data.frame(loading = seq_len(p), gamma, check.names = FALSE), file.path(out_dir, "gamma.csv"))
    atomic_csv(data.frame(term = rownames(beta), beta, check.names = FALSE), file.path(out_dir, "beta.csv"))
    atomic_csv(summary, file.path(out_dir, "components.csv"))
    atomic_rds(fit, file.path(out_dir, "hcap_fit.rds"))
  }
  fit
}
