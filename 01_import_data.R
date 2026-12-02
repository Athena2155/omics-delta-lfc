# =============================================================================
# 01_import_data.R
#
# Imports metabolomics and proteomics data, splits samples into the four
# study occasions (A-pre, A-post, H-pre, H-post), and computes:
#   - delta data        (absolute differences, e.g. Apost - Apre)
#   - log fold changes  (LFC, natural log, e.g. log(Apost / Apre))
#
# Input data are NOT included in this repository (see README.md).
# Run this script from the project root with a fresh R session.
# =============================================================================

library(readxl)

# -----------------------------------------------------------------------------
# Settings
# -----------------------------------------------------------------------------
data_dir   <- "InData"
output_dir <- "OutData"
n_subjects <- 25        # number of participants per occasion
zero_value <- 0.01      # replacement for zero concentrations (avoids log(0))

dir.create(output_dir, showWarnings = FALSE)

# -----------------------------------------------------------------------------
# Import
# -----------------------------------------------------------------------------
anthro <- as.data.frame(
  read_excel(file.path(data_dir, "Data analysis.xlsx"), sheet = "Anthropometric")
)
metabolites <- as.data.frame(
  read_excel(file.path(data_dir, "Data analysis_new.xlsx"), sheet = "Metabolites")
)
proteins <- as.data.frame(
  read_excel(file.path(data_dir, "Data analysis.xlsx"), sheet = "proteins")
)

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

# Use the first column (sample IDs) as rownames and drop it from the data
set_sample_rownames <- function(df) {
  rownames(df) <- df[[1]]
  df[, -1, drop = FALSE]
}

# Replace zero values so that log fold changes are finite
replace_zeros <- function(df, value = zero_value, label = "data") {
  n_zero <- sum(df == 0, na.rm = TRUE)
  if (n_zero > 0) {
    message(label, ": replacing ", n_zero, " zero value(s) with ", value)
    df[!is.na(df) & df == 0] <- value
  }
  df
}

# Split rows into the four occasions.
# Rows are expected in this order: Apre, Apost, Hpre, Hpost,
# with the same participant order within each block.
split_occasions <- function(df, n = n_subjects) {
  stopifnot(nrow(df) == 4 * n)
  list(
    Apre  = df[1:n, ],
    Apost = df[(n + 1):(2 * n), ],
    Hpre  = df[(2 * n + 1):(3 * n), ],
    Hpost = df[(3 * n + 1):(4 * n), ]
  )
}

# Absolute differences
calc_delta <- function(occ) {
  A_delta <- occ$Apost - occ$Apre
  H_delta <- occ$Hpost - occ$Hpre
  list(
    A_delta     = A_delta,
    H_delta     = H_delta,
    pre_delta   = occ$Hpre  - occ$Apre,
    post_delta  = occ$Hpost - occ$Apost,
    delta_delta = H_delta - A_delta
  )
}

# Log fold changes (natural log)
calc_lfc <- function(occ) {
  A_lfc <- log(occ$Apost / occ$Apre)
  H_lfc <- log(occ$Hpost / occ$Hpre)
  list(
    A_lfc     = A_lfc,
    H_lfc     = H_lfc,
    pre_lfc   = log(occ$Hpre  / occ$Apre),
    post_lfc  = log(occ$Hpost / occ$Apost),
    lfc_delta = H_lfc - A_lfc
  )
}

# Save a named list of objects with a prefix (e.g. "metabolites_A_delta")
save_prefixed <- function(obj_list, prefix, file) {
  names(obj_list) <- paste(prefix, names(obj_list), sep = "_")
  env <- list2env(obj_list)
  save(list = names(obj_list), envir = env, file = file)
}

# -----------------------------------------------------------------------------
# Process one omics data set
# -----------------------------------------------------------------------------
process_omics <- function(df, prefix, save_occasions = FALSE) {
  df  <- set_sample_rownames(df)
  df  <- replace_zeros(df, label = prefix)
  occ <- split_occasions(df)

  if (save_occasions) {
    save_prefixed(occ, prefix,
                  file.path(output_dir, paste0(prefix, "_trt_data.rda")))
  }

  delta <- calc_delta(occ)
  lfc   <- calc_lfc(occ)

  n_nonfinite <- sum(sapply(lfc, function(x) sum(!is.finite(as.matrix(x)))))
  if (n_nonfinite > 0) {
    warning(prefix, ": ", n_nonfinite, " non-finite LFC value(s) (NA/Inf)")
  }

  save_prefixed(delta, prefix, file.path(output_dir, paste0(prefix, "_delta.rda")))
  save_prefixed(lfc,   prefix, file.path(output_dir, paste0(prefix, "_lfc.rda")))

  invisible(list(occasions = occ, delta = delta, lfc = lfc))
}

# -----------------------------------------------------------------------------
# Run
# -----------------------------------------------------------------------------
metabolites_results <- process_omics(metabolites, "metabolites", save_occasions = TRUE)
proteins_results    <- process_omics(proteins,    "proteins",    save_occasions = TRUE)

message("Done. Output files written to '", output_dir, "/'.")
