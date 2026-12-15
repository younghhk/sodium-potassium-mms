# Run from the repository root: Rscript --vanilla examples/check-sodium-serum.R
source("compute_MMS_external.R")

input <- read.csv("examples/sodium-serum-input.csv", check.names = FALSE)
weights <- readxl::read_excel("IDATA_MMS_sodium_serum.xlsx")
expected <- read.csv("examples/sodium-serum-expected.csv")

result <- compute_MMS_external(
  ext_df = input,
  IDATA_df = weights,
  use_controls = FALSE,
  id_type = "COMP_ID"
)

stopifnot(
  identical(input$participant_id, expected$participant_id),
  result$details$n_matched == 3L,
  identical(result$details$scaling, "external_all"),
  all(is.finite(result$score)),
  all(abs(result$score - expected$MMS_sodium_serum) < 1e-10)
)

print(data.frame(participant_id = input$participant_id, MMS_sodium_serum = result$score))
cat("All example scores match the expected values.\n")
