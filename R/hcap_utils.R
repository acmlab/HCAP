# Small helpers shared by the fitting and bootstrap code.

require_ok <- function(ok, message) {
  if (length(ok) != 1L || is.na(ok) || !ok) stop(message, call. = FALSE)
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Write to a temporary file first, so an interrupted run never leaves a partial file.
atomic_rds <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  saveRDS(value, tmp)
  require_ok(file.rename(tmp, path), paste("Cannot write", path))
}

atomic_csv <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  write.csv(value, tmp, row.names = FALSE)
  require_ok(file.rename(tmp, path), paste("Cannot write", path))
}

atomic_json <- function(value, path) {
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- paste0(path, ".", Sys.getpid(), ".tmp")
  jsonlite::write_json(value, tmp, auto_unbox = TRUE, pretty = TRUE, na = "null", null = "null", digits = 17)
  require_ok(file.rename(tmp, path), paste("Cannot write", path))
}

# gamma' S_i gamma for every record i. Sy is a p x p x n array of symmetric matrices.
quad_scores <- function(Sy, gamma) {
  p <- dim(Sy)[1L]; n <- dim(Sy)[3L]
  SG <- matrix(crossprod(gamma, matrix(Sy, p, p * n)), p, n)   # column i = S_i gamma
  colSums(gamma * SG)
}

# z_i = log(gamma' S_i gamma), the connectivity of a direction in log scale.
log_connectivity <- function(Sy, gamma) log(pmax(quad_scores(Sy, gamma), 1e-10))

# (X'X)^{-1} X', so that beta = ols_projector(X) %*% z.
ols_projector <- function(X) solve(crossprod(X), t(X))
