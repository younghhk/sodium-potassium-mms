# Run from the repository root: Rscript --vanilla examples/matched-case-control.R
source("compute_MMS_external.R")
library(survival)

# Load one workbook per exposure for serum metabolomics.
score_types <- c("sodium", "potassium", "ratio")
workbooks <- paste0("IDATA_MMS_", score_types, "_serum.xlsx")
weights <- setNames(lapply(workbooks, readxl::read_excel), score_types)

# Simulate a preprocessed participant table with one case and one control per set.
set.seed(2026)
n_sets <- 60
n_participants <- 2 * n_sets
participants <- data.frame(
  participant_id = seq_len(n_participants),
  match_id = rep(seq_len(n_sets), each = 2),
  case = rep(c(0, 1), times = n_sets),
  bmi = rnorm(n_participants, mean = 25, sd = 4)
)

compound_ids <- unique(unlist(lapply(weights, function(workbook) {
  workbook$COMP_ID_IDATA[workbook$term != "(Intercept)"]
})))
metabolites <- as.data.frame(matrix(
  rnorm(n_participants * length(compound_ids)),
  nrow = n_participants
))
names(metabolites) <- as.character(compound_ids)
participants <- cbind(participants, metabolites)

# Use the controls to standardize metabolite measurements for all three scores.
scoring <- lapply(weights, function(workbook) {
  compute_MMS_external(
    ext_df = participants,
    IDATA_df = workbook,
    case_col = "case",
    use_controls = TRUE,
    id_type = "COMP_ID"
  )
})
for (score_type in score_types) {
  result <- scoring[[score_type]]
  participants[[paste0("mms_", score_type)]] <- result$score
  cat(sprintf(
    "%s: %d of %d metabolites matched; reference: %s\n",
    score_type, result$details$n_matched, result$details$n_idata_terms,
    result$details$scaling
  ))
}

# Rescale the finished sodium score so the odds ratio is per control SD.
control_scores <- participants$mms_sodium[participants$case == 0]
participants$mms_sodium_per_sd <- (
  participants$mms_sodium - mean(control_scores, na.rm = TRUE)
) / sd(control_scores, na.rm = TRUE)

# Fit a conditional logistic model to respect the matched design.
model <- clogit(
  case ~ mms_sodium_per_sd + bmi + strata(match_id),
  data = participants
)
cat("\nIllustrative odds ratio per one control SD of the sodium score\n")
print(exp(cbind(OR = coef(model), confint(model)))["mms_sodium_per_sd", , drop = FALSE])
