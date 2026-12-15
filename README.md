# IDATA sodium, potassium, and sodium-to-potassium metabolite scores

Use the IDATA coefficients to calculate multi-metabolite scores (MMS) in an independent dataset. Each of the three scores is available for serum, 24-hour urine, and first morning void (FMV) urine metabolomics. The sodium-to-potassium score has its own fitted coefficients.

## How to cite

Hong, H. G. (2026). *IDATA sodium, potassium, and sodium-to-potassium metabolite scores* (Version 1.0.0) [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25253651](https://doi.org/10.5281/zenodo.25253651)

## Get started

Choose the coefficient workbook for your exposure and specimen. Prepare one row per participant with numeric Metabolon columns, then select the participants whose measurements will define the metabolite means and standard deviations.

| Example | What it shows |
| --- | --- |
| [Check a score against known values](#check-a-score-against-known-values) | Run a four-participant example and verify the exact numeric output. |
| [Score your dataset](#score-your-dataset) | Adapt the scoring code to your own CSV and inspect which metabolites were matched. |
| [Analyze a matched case-control study](#analyze-a-matched-case-control-study) | Calculate all three serum scores, scale a finished score per SD, and fit a conditional logistic regression. |

## Check a score against known values

Install `readxl` to read the coefficient workbooks.

```r
install.packages("readxl")
```

Run the check from the repository root.

```sh
Rscript --vanilla examples/check-sodium-serum.R
```

The script scores four synthetic participants using three of the 37 serum sodium metabolites. It verifies the participant IDs and the scores against [expected values](examples/sodium-serum-expected.csv) calculated independently from the coefficients, column means, and sample standard deviations. The [example input](examples/sodium-serum-input.csv) contains preprocessed-scale values and requires no study data. The example was verified with R 4.5.2 and readxl 1.4.5.

## Score your dataset

The input should have one row per participant and one numeric column per metabolite. Use Metabolon Compound IDs or Chemical IDs as exact column names. Preserve numeric headers with `check.names = FALSE` when importing a CSV. Participant IDs and other metadata can remain in the table as long as their column names are distinct from the metabolite IDs.

Prepare measurements on the scale used during score development.

- **Serum** used Metabolon batch-normalized, imputed values followed by a natural log transformation.
- **Urine** used Metabolon batch-normalized, imputed values that were normalized for osmolality and then natural log-transformed.

The scoring function assumes these preprocessing steps have already been applied.

```r
source("compute_MMS_external.R")

weights <- readxl::read_excel("IDATA_MMS_sodium_serum.xlsx")
external <- read.csv("examples/sodium-serum-input.csv", check.names = FALSE)

result <- compute_MMS_external(
  ext_df = external,
  IDATA_df = weights,
  id_type = "COMP_ID",
  use_controls = FALSE
)

external$MMS_sodium_serum <- result$score
with(result$details, c(matched = n_matched, total = n_idata_terms))
result$details$scaling
result$details$mapping
result$dropped_metabolites
```

Replace the example input path and choose the matching coefficient workbook. Workbooks follow the pattern `IDATA_MMS_<score>_<specimen>.xlsx`, using `sodium`, `potassium`, or `ratio` for the score and `serum`, `24hrurine`, or `FMV` for the specimen. The first sheet provides `term`, `beta`, `COMP_ID_IDATA`, and `CHEM_ID_IDATA`.

### Match metabolites

Set `id_type = "COMP_ID"` for Compound ID headers or `id_type = "CHEM_ID"` for Chemical ID headers. The default, `"auto"`, tries Compound IDs first and then Chemical IDs for remaining terms. Numeric IDs can overlap across the two identifier types. If automatic matching tries to use one column for multiple metabolites, the function stops and identifies the column. Verify the identifier type used by your data provider before scoring.

A missing metabolite column produces a reduced score using the original weights for the matched metabolites. The output includes the matched and dropped terms. Record those terms and check that the reduced score is suitable for the study before interpreting it.

### Choose a standardization reference

Each matched metabolite is centered and divided by its sample standard deviation in the reference participants. The score is the sum of the standardized values multiplied by their IDATA weights. The intercept is excluded. The returned score has no additional centering or scaling.

- Set `use_controls = FALSE` to use all participants.
- For a case-control dataset, set `case_col = "case"` (or the name of your case column) and `use_controls = TRUE`. Code controls as `0` and cases as `1`. Missing case labels are excluded from the control reference. The function warns and uses all participants if the case column is absent or fewer than two controls are available.
- The output reports the reference actually used in `result$details$scaling`. If a matched column has no usable standard deviation in that reference, the function stops and names it.
- The bundled workbooks contain weights. The optional `use_idata_scaling = TRUE` requires separately supplied `mean_idata` and `sd_idata` columns.

### Handle missing measurements

With the default `na_handling = "complete"`, a participant with a missing value for any matched metabolite gets an `NA` score. With `na_handling = "mean_impute"`, missing values are filled with the corresponding reference means after the reference statistics are estimated from observed values. Those imputed values contribute zero to the weighted sum.

## Analyze a matched case-control study

The [matched case-control example](examples/matched-case-control.R) uses simulated data and the three bundled serum workbooks. It calculates sodium, potassium, and sodium-to-potassium scores for each participant and reports how many metabolites were matched for each score.

To run it, install `readxl` and `survival` if needed, then run the script from the repository root.

```r
install.packages(c("readxl", "survival"))
```

```sh
Rscript --vanilla examples/matched-case-control.R
```

The example uses two standardization steps. First, it uses the controls' metabolite means and SDs to calculate the weighted scores. Then it uses the controls' **finished sodium score** mean and SD so the model estimates an odds ratio per one control SD of the sodium score. The conditional logistic regression uses `match_id` to identify the matched sets and includes BMI as an example covariate. The simulated results are for demonstrating the workflow.

To adapt the example, replace the simulated data with your preprocessed participant table. Retain your matching-set ID and case status, and choose the standardization reference, analysis sample, and covariates specified in your analysis plan. Use the workbook for the specimen and exposure of interest, and check the matched metabolite counts before modeling.

## Interpret and report the scores

The scores capture patterns associated with the corresponding recovery biomarkers. Their scale depends on the matched metabolite panel and the chosen standardization reference. When reporting a score, document the coefficient workbook, matched metabolites, preprocessing, standardization reference, and missing-value handling. Assess validity in the target population before interpreting the score as a measure of intake.
