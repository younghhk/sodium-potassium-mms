# Computing Metabolite-Based Scores (MMS) in External Datasets

This repository provides tools for computing metabolite-based scores (MMS) for recovery biomarkers of sodium, potassium, and the sodium-to-potassium ratio in external metabolomics datasets.

The MMS were developed using metabolite weights estimated in the IDATA study and are intended for application in independent datasets.

MMS are available for:

* Serum metabolites
* 24-hour urine metabolites
* First morning void (FMV) urine metabolites

## Repository Contents

```text
├── compute_MMS_external.R
├── IDATA_MMS_sodium_serum.xlsx
├── IDATA_MMS_sodium_24hrurine.xlsx
├── IDATA_MMS_sodium_FMV.xlsx
├── IDATA_MMS_...
└── README.md
```

## Files

### compute_MMS_external.R

Contains a reusable function:

```r
compute_MMS_external(ext_df, IDATA_df)
```

The function:

* Matches metabolites between the external dataset and the MMS coefficient file using Metabolon identifiers
* Standardizes metabolite values in the external dataset
* Computes the MMS as a weighted sum of standardized metabolites

The same function can be used for all MMS. Only the MMS-specific coefficient file changes.

### MMS Coefficient Files (`IDATA_MMS_*.xlsx`)

One coefficient file is provided for each MMS.

Examples:

* `IDATA_MMS_sodium_serum.xlsx`
* `IDATA_MMS_sodium_24hrurine.xlsx`
* `IDATA_MMS_potassium_serum.xlsx`

Each file contains:

| Column        | Description                                                        |
| ------------- | ------------------------------------------------------------------ |
| term          | Metabolite name or internal identifier used during MMS development |
| beta          | Metabolite weight used for score calculation                       |
| COMP_ID_IDATA | Metabolon Compound ID                                              |
| CHEM_ID_IDATA | Metabolon Chemical ID                                              |

Additional metadata columns may be present and are ignored by the function.

Rows with `term == "(Intercept)"` are automatically excluded.

## Matching Metabolites Across Datasets

Metabolites are matched using Metabolon identifiers.

The function attempts matching in the following order:

1. `COMP_ID_IDATA`
2. `CHEM_ID_IDATA`

Only metabolites successfully matched between the coefficient file and the external dataset are included in score calculation.

Unmatched metabolites are automatically excluded and reported.

**Recommendation:** External datasets should use Metabolon Compound IDs (COMP IDs) as metabolite column names whenever possible.

**Note:** Metabolon identifiers may change over time. If expected metabolites are not matched using COMP IDs, manual verification using CHEM IDs is recommended.

## Requirements for the External Dataset

The external dataset (`ext_df`) must:

* Contain one row per participant
* Contain metabolite measurements as columns
* Use Metabolon COMP IDs or CHEM IDs as metabolite identifiers

A case/control variable is optional and is only required if control-based standardization is desired.

## Metabolite Preprocessing

Before computing MMS, metabolite data should be processed similarly to the original Metabolon outputs used during MMS development.

### Serum Metabolites

Serum MMS were developed using:

* Batch-norm-Imputed metabolite values from Metabolon
* Natural log-transformed metabolite values

### Urine Metabolites

Urine MMS were developed using:

* Batch-norm-Imputed metabolite values from Metabolon
* Osmolality-normalized metabolite values
* Natural log-transformed metabolite values

Whenever possible, external datasets should apply comparable preprocessing before MMS calculation.

## MMS Calculation

### Step 1. Metabolite Matching

Metabolites are matched automatically using Metabolon identifiers.

Only metabolites available in both the coefficient file and the external dataset are included.

### Step 2. Standardization

Metabolites are standardized within the external dataset before score calculation.

By default:

* If a case/control variable is provided, metabolites are standardized using controls only.
* If no case/control variable is provided, metabolites are standardized using all participants.

Alternatively:

```r
use_controls = FALSE
```

forces standardization using all participants.

### Step 3. Score Calculation

For participant *i*:

```text
MMS_i = Σ_j (β_j × Z_ij)
```

where:

* `β_j` is the MMS coefficient for metabolite `j`
* `Z_ij` is the standardized value of metabolite `j` for participant `i`

### Step 4. Missing Data

By default:

* Participants missing any metabolite required for score calculation receive an MMS value of `NA`.

Optionally:

* Missing metabolite values may be mean-imputed prior to standardization.

## Interpretation

The MMS summarizes the metabolomic pattern associated with the corresponding recovery biomarker using metabolite weights estimated during MMS development.

Higher MMS values indicate greater similarity to the metabolomic profile associated with higher levels of the corresponding biomarker.

The MMS may be used in:

* Association analyses
* Risk stratification
* Replication studies
* Validation studies
* Prediction models

Because metabolite availability, metabolite distributions, and metabolomics platforms may differ across studies, absolute MMS values may not be directly comparable across cohorts. Interpretation should focus on associations and effect estimates within each study.

## Example Usage

### External Dataset with Case-Control Design

```r
library(readxl)

IDATA_df <- read_excel("IDATA_MMS_sodium_serum.xlsx")
ext_df <- read.csv("external_case_control.csv")

res <- compute_MMS_external(
  ext_df = ext_df,
  IDATA_df = IDATA_df,
  case_col = "case"
)

ext_df$MMS_sodium_serum <- res$score
```

### External Dataset Without Case-Control Information

```r
library(readxl)

IDATA_df <- read_excel("IDATA_MMS_sodium_serum.xlsx")
ext_df <- read.csv("external_cohort.csv")

res <- compute_MMS_external(
  ext_df = ext_df,
  IDATA_df = IDATA_df
)

ext_df$MMS_sodium_serum <- res$score
```

### Force Standardization Using All Participants

```r
res <- compute_MMS_external(
  ext_df = ext_df,
  IDATA_df = IDATA_df,
  use_controls = FALSE
)
```

## Example Downstream Analysis

```r
library(survival)

clogit(
  case ~ MMS_sodium_serum + covariates + strata(match_id),
  data = ext_df
)
```


<!--
# Computing MMS in External Datasets

This repository provides a standardized approach for computing **Metabolite-based Scores (MMS)** for recovery biomarkers of **sodium**, **potassium**, and the **ratio of sodium-to-potassium** in external datasets using coefficients derived from the **IDATA** study.

MMS are available for **serum**, **24-hr urine**, and **first morning void (FMV) urine** metabolites.

In external datasets, MMS are computed using the subset of IDATA metabolites that are available on the external metabolomics platform. As a result, MMS values represent a **relative metabolite pattern within each study** and are intended for **within-study association analyses**, rather than direct numerical comparison across cohorts.

---

## Repository Contents

```
├── compute_MMS_external.R
├── IDATA_MMS_sodium_serum.xlsx
├── IDATA_MMS_sodium_24hrurine.xlsx
├── IDATA_MMS_sodium_FMV.xlsx
├── IDATA_MMS_... 
└── README.md
```

---

## Files

### `compute_MMS_external.R`

Contains a single reusable function:

```r
compute_MMS_external(ext_df, IDATA_df)
```

This function:

* Matches metabolites between IDATA and the external dataset using Metabolon identifiers
* Standardizes metabolites in the external dataset
* Computes the MMS as a weighted sum of standardized metabolites

The same function is used for all MMS; only the MMS-specific IDATA coefficient file (one per exposure and biospecimen) changes.

---

### MMS Coefficient Files (`IDATA_MMS_*.xlsx`)

One coefficient file is provided per MMS (e.g., sodium–serum, sodium–urine).

Each file must include the following columns:

| Column name     | Description                                                                 |
|-----------------|-----------------------------------------------------------------------------|
| `term`          | Metabolite name or internal identifier used in the IDATA analysis (for reference only) |
| `beta`          | Regression coefficient from the IDATA MMS model                             |
| `COMP_ID_IDATA` | Metabolon Compound ID (recommended for cross-study matching)                |
| `CHEM_ID_IDATA` | Metabolon Chemical ID (alternative identifier)                              |


Additional metadata columns (e.g., biochemical name, pathway) may be present and are ignored by the code.

> Rows with `term == "(Intercept)"` are automatically excluded.

---

## Matching Metabolites Across Datasets

Metabolon assigns multiple identifiers to metabolites. In IDATA, metabolites are stored with:

* Metabolon identifiers (`COMP_ID_IDATA`, `CHEM_ID_IDATA`)

External datasets typically use **COMP ID** or **CHEM ID** as column names.

The function attempts to match metabolites using the following priority:

1. **COMP ID** (`COMP_ID_IDATA`)
2. **CHEM ID** (`CHEM_ID_IDATA`)


Only metabolites that can be successfully matched are used in the MMS. Unmatched metabolites are dropped automatically and reported in the output.

**Recommendation:**
External datasets should provide metabolite columns named by **COMP ID** (preferred) or **CHEM ID**.

**Note:**
In some cases, the COMP ID or CHEM ID of a metabolite may have been updated in the Metabolon database over time. 
If you find that a metabolite in the MMS does not have a match in your dataset based on COMP ID, it is recommended to conduct a manual check of the CHEM IDs to ensure all possible matches are made.

---

## Requirements for the External Dataset

The external dataset (`ext_df`) must:

* Have **one row per participant**
* Contain metabolite columns named using **COMP ID** and **CHEM ID**

A **case/control indicator is optional** and is only required if control-based standardization is desired.

**Note:**
The serum metabolites that were used in the MMS development were the natural log of the Batch-norm-Imputed data from Metabolon. The urine metabolites that were used in the MMS development were the natural log of the Batch-norm-Imputed and osmolality normalized data from Metabolon.

---

## How MMS Is Computed

### 1. Metabolite selection

* Metabolites are matched automatically using Metabolon identifiers
* Only metabolites present in both IDATA and the external dataset are used

### 2. Standardization (External Dataset Only)

The IDATA models were developed using standardized metabolites, and the files provided here contain coefficients only.
To apply these coefficients, metabolites must be standardized within the external dataset.

By default, standardization is performed as follows:

- If the external dataset includes a case/control column:

  - Metabolites are standardized using controls only

- If the external dataset does not include a case/control column:

  - Metabolites are standardized using all samples

- If `use_controls = FALSE`:

  - Metabolites are standardized using all samples, regardless of whether a case/control column exists

### 3. Score calculation

MMS is computed as a weighted sum of standardized metabolites:

```
MMS_i = sum_j ( beta_j * Z_ij )
```

where `Z_ij` is the standardized value of metabolite `j` for participant `i`.

### 4. Missing data

* By default, if a participant is missing any metabolite used in the MMS, their MMS is set to `NA`
* Optionally, missing metabolite values can be mean-imputed prior to standardization

Because metabolite availability may differ across platforms, the MMS in each external dataset may be based on a **subset of the original IDATA metabolites**. The same IDATA-derived coefficients are applied to the available metabolites only.

---

## Example Usage

### External dataset **with** case/control

```r
library(readxl)

IDATA_df <- read_excel("IDATA_MMS_sodium_serum.xlsx")
ext_df   <- read.csv("external_case_control.csv")

res <- compute_MMS_external(
  ext_df   = ext_df,
  IDATA_df = IDATA_df,
  case_col = "case"   # used to standardize using controls
)

ext_df$MMS_sodium_serum <- res$score
```

### External dataset **without** case/control

```r
IDATA_df <- read_excel("IDATA_MMS_sodium_serum.xlsx")
ext_df   <- read.csv("external_cohort.csv")

# Automatically standardizes using all samples
res <- compute_MMS_external(
  ext_df   = ext_df,
  IDATA_df = IDATA_df
)

ext_df$MMS_sodium_serum <- res$score
```

### Force standardization using all samples

```r
res <- compute_MMS_external(
  ext_df        = ext_df,
  IDATA_df      = IDATA_df,
  use_controls  = FALSE
)
```

---

## Downstream Analysis Example (Case–Control)

```r
library(survival)

clogit(
  case ~ MMS_sodium_serum + covariates + strata(match_id),
  data = ext_df
)
```

---



## Contact

For questions or clarifications, please contact the study team at erikka.loftfield@nih.gov
, kaelyn.burns@nih.gov
, or grace.hong@nih.gov
.




External groups will have different metabolomics datasets.
Some metabolites may be missing.
Different platforms may be used.
Main goal is testing associations in external cohorts.

Under those conditions,probably keep cohort-specific standardization.

-->
