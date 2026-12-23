# Input helpers for the command-line scripts.

# Wavelet FC cube from an HDF5 file. The dataset holds either p x p x n or n x p x p values.
# record_index (optional) selects and orders the records.
read_fc_cube <- function(path, dataset = "correlation", p, record_index = NULL) {
  raw <- rhdf5::h5read(path, dataset)
  d <- dim(raw); require_ok(length(d) == 3L, "The FC dataset must have three dimensions")
  if (d[1L] == p && d[2L] == p) {
    Sy <- if (is.null(record_index)) raw else raw[, , record_index, drop = FALSE]
  } else if (d[2L] == p && d[3L] == p) {
    Sy <- aperm(if (is.null(record_index)) raw else raw[record_index, , , drop = FALSE], c(2L, 3L, 1L))
  } else stop("The FC dataset does not have dimension p x p x n or n x p x p", call. = FALSE)
  require_ok(all(is.finite(Sy)), "The FC cube contains non-finite values")
  Sy
}

# Records table: one row per record, in the order of the FC cube (or with a column record_index that
# gives the position of each row in the cube). Required columns: subject_id, timepoints, Group (0/1),
# and every covariate named in `covariates`. The design matrix is (Intercept, Group, covariates).
read_records <- function(path, covariates = character()) {
  tab <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  need <- c("subject_id", "timepoints", "Group", covariates)
  require_ok(all(need %in% names(tab)), paste("Missing columns in the records table:", paste(setdiff(need, names(tab)), collapse = ", ")))
  X <- cbind(Intercept = 1, as.matrix(tab[, c("Group", covariates), drop = FALSE]))
  storage.mode(X) <- "double"
  require_ok(all(is.finite(X)), "The design matrix contains missing or non-finite values")
  list(X = X, subject_id = as.character(tab$subject_id), time_lengths = as.numeric(tab$timepoints),
       record_index = if ("record_index" %in% names(tab)) as.integer(tab$record_index) else NULL)
}

# Settings of an analysis: defaults overridden by the "parameters" block of a JSON configuration.
read_config <- function(path) {
  cfg <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  par <- modifyList(hcap_defaults(), cfg$parameters %||% list())
  for (key in c("n_wavelets", "n_starts", "lambda_count", "max_iter", "max_components", "seed", "cores"))
    par[[key]] <- as.integer(par[[key]])
  cfg$parameters <- par
  cfg$covariates <- as.character(unlist(cfg$covariates %||% list()))
  cfg
}
