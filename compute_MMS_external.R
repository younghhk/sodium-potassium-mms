compute_MMS_external <- function(
  ext_df,
  IDATA_df,
  case_col = "case",
  use_controls = TRUE,
  use_idata_scaling = FALSE,
  na_handling = c("complete", "mean_impute"),
  # ONLY use Metabolon IDs for matching
  idata_id_cols = c("COMP_ID_IDATA", "CHEM_ID_IDATA"),
  idata_id_labels = c("COMP_ID", "CHEM_ID"),
  id_type = c("auto", "COMP_ID", "CHEM_ID")
) {

  na_handling <- match.arg(na_handling)
  id_type <- match.arg(id_type)

  stopifnot(is.data.frame(ext_df), is.data.frame(IDATA_df))
  stopifnot(all(c("term", "beta") %in% names(IDATA_df)))
  if (anyDuplicated(names(ext_df))) {
    stop("ext_df must have unique column names.")
  }
  if (length(idata_id_cols) != length(idata_id_labels)) {
    stop("idata_id_cols and idata_id_labels must have the same length.")
  }
  if (id_type != "auto") {
    idata_id_cols <- paste0(id_type, "_IDATA")
    idata_id_labels <- id_type
    if (!idata_id_cols %in% names(IDATA_df)) {
      stop("IDATA_df is missing the requested ID column: ", idata_id_cols)
    }
  }

  # -------------------------------------------------
  # Remove intercept row 
  # -------------------------------------------------
  IDATA_df <- IDATA_df[!is.na(IDATA_df$term) & IDATA_df$term != "(Intercept)", , drop = FALSE]
  if (anyDuplicated(IDATA_df$term)) {
    stop("IDATA_df must have unique metabolite terms.")
  }

  has_case_col <- case_col %in% names(ext_df)

  if (use_controls && !has_case_col && !use_idata_scaling) {
    warning(
      "case_col not found in ext_df. ",
      "Standardizing metabolites using all samples instead of controls."
    )
  }

  if (use_idata_scaling &&
      !all(c("mean_idata", "sd_idata") %in% names(IDATA_df))) {
    stop("use_idata_scaling = TRUE requires IDATA_df to have mean_idata and sd_idata.")
  }

  # -------------------------------------------------
  # Matching metabolites 
  # -------------------------------------------------
  ext_colnames <- as.character(names(ext_df))

  mapping <- data.frame(
    IDATA_row = seq_len(nrow(IDATA_df)),
    term = as.character(IDATA_df$term),
    matched_ext_col = rep(NA_character_, nrow(IDATA_df)),
    matched_id_type = rep(NA_character_, nrow(IDATA_df)),
    stringsAsFactors = FALSE
  )

  for (k in seq_along(idata_id_cols)) {
    idcol <- idata_id_cols[k]
    if (!idcol %in% names(IDATA_df)) next

    id_values <- as.character(IDATA_df[[idcol]])
    valid_idx <- which(!is.na(id_values) & id_values != "")

    for (i in valid_idx) {
      if (!is.na(mapping$matched_ext_col[i])) next
      if (id_values[i] %in% ext_colnames) {
        mapping$matched_ext_col[i] <- id_values[i]
        mapping$matched_id_type[i] <- idata_id_labels[k]
      }
    }
  }

  matched_rows <- which(!is.na(mapping$matched_ext_col))
  if (length(matched_rows) == 0) {
    stop(
      "No overlapping metabolites found between IDATA and ext_df. ",
      "Matching is performed using COMP_ID_IDATA and CHEM_ID_IDATA only."
    )
  }

  used_mapping <- mapping[matched_rows, , drop = FALSE]
  used_terms <- used_mapping$term
  used_ext_cols <- used_mapping$matched_ext_col
  ambiguous_cols <- unique(used_ext_cols[duplicated(used_ext_cols)])
  if (length(ambiguous_cols)) {
    stop(
      "External columns match more than one metabolite: ",
      paste(ambiguous_cols, collapse = ", "),
      ". Specify id_type = 'COMP_ID' or 'CHEM_ID' for a single-ID dataset, ",
      "or resolve the ambiguous columns before scoring."
    )
  }

  betas <- IDATA_df$beta[used_mapping$IDATA_row]
  if (!is.numeric(betas) || any(!is.finite(betas))) {
    stop("Matched metabolite weights must be finite numbers.")
  }
  names(betas) <- used_terms

  matched_data <- ext_df[, used_ext_cols, drop = FALSE]
  numeric_cols <- vapply(matched_data, is.numeric, logical(1))
  if (!all(numeric_cols)) {
    stop("Matched metabolite columns must be numeric: ",
         paste(used_ext_cols[!numeric_cols], collapse = ", "))
  }
  X <- as.matrix(matched_data)
  if (any(is.infinite(X))) {
    stop("Matched metabolite columns contain infinite values: ",
         paste(used_ext_cols[colSums(is.infinite(X)) > 0], collapse = ", "))
  }
  colnames(X) <- used_terms

  scaling <- "external_all"
  reference <- X
  if (use_idata_scaling) {
    scaling <- "IDATA"
    mu <- IDATA_df$mean_idata[used_mapping$IDATA_row]
    sdv <- IDATA_df$sd_idata[used_mapping$IDATA_row]
    if (!is.numeric(mu) || !is.numeric(sdv)) {
      stop("IDATA scaling means and standard deviations must be numeric.")
    }
  } else {
    if (use_controls && has_case_col) {
      case <- as.character(ext_df[[case_col]])
      if (any(!is.na(case) & !case %in% c("0", "1"))) {
        stop("The case column must use 0 for controls and 1 for cases. ",
             "Use use_controls = FALSE to standardize on all participants.")
      }
      ctrl_idx <- which(case == "0")
      if (length(ctrl_idx) < 2) {
        warning("Fewer than 2 controls found. Using all samples for standardization.")
      } else {
        scaling <- "external_controls"
        reference <- X[ctrl_idx, , drop = FALSE]
      }
    }
    mu <- colMeans(reference, na.rm = TRUE)
    sdv <- apply(reference, 2, sd, na.rm = TRUE)
  }

  invalid_scale <- !is.finite(mu) | !is.finite(sdv) | sdv <= 0
  if (any(invalid_scale)) {
    stop(
      "Cannot standardize matched metabolite columns using ", scaling,
      " (check for constant values, insufficient observations, or invalid reference statistics): ",
      paste(used_ext_cols[invalid_scale], collapse = ", ")
    )
  }

  # Missing value handling
  # -------------------------------------------------
  if (na_handling == "mean_impute") {
    for (j in seq_len(ncol(X))) {
      miss <- is.na(X[, j])
      if (any(miss)) X[miss, j] <- mu[j]
    }
  }

  Z <- sweep(X, 2, mu, "-")
  Z <- sweep(Z, 2, sdv, "/")

  score <- as.vector(Z %*% betas[colnames(Z)])

  if (na_handling == "complete") {
    score[!complete.cases(Z)] <- NA_real_
  }

  details <- list(
    n_idata_terms = nrow(IDATA_df),
    n_matched = length(used_terms),
    mapping = used_mapping[, c("term", "matched_ext_col", "matched_id_type")],
    dropped_terms = IDATA_df$term[!(IDATA_df$term %in% used_terms)],
    scaling = scaling
  )

  return(list(
    score = score,
    used_metabolites = used_terms,
    dropped_metabolites = details$dropped_terms,
    details = details
  ))
}

