Code for the paper: 

**Neurochemical fingerprinting of the Alzheimer’s disease continuum using 7 T short-echo-time brain single voxel ¹H-MRS.**

Andrea Dell’Orco et al., 2026.

The study uses 7 T ¹H-MRS metabolite and macromolecule profiles with OPLS-DA to characterize the Alzheimer’s disease continuum, classify diagnostic groups, and identify relevant neurochemical features.

The example uses synthetic data. It provides a R helper for binary classification using orthogonal partial least squares discriminant analysis (OPLS-DA) and Monte Carlo cross-validation (MCCV).

## Analyses from the paper

| Notebook | Analysis |
| --- | --- |
| [`MainAnalysis.ipynb`](./MainAnalysis.ipynb) | Compares Alzheimer’s disease (AD), mild cognitive impairment (MCI) and healthy controls (HC) in three pairwise classifications using age, metabolite concentrations and macromolecular (MM) peak estimates. |
| [`SecondaryAnalysis.ipynb`](./SecondaryAnalysis.ipynb) | For AD versus HC, compares three models using age alone, age with metabolites, and age with both metabolites and MM peak estimates. |

Both notebooks require `oplsda_mccv_utils.R` and `R_plot_utils.R` in the repository root.

## R-helper

### 1. Install the Environment

```bash
git clone https://github.com/0rC0/AD_OPLSDA.git
cd AD_OPLSDA
conda env create --file conda_env.yaml
conda activate ropls2
R
```

The last command starts R. Load the helper directly from the repository root with `source()`, as shown below.

### 2. Minimal Example

Paste the following code into R to classify 80 synthetic participants using six predictors. Two measurements are missing so that the example also exercises imputation. You can run it without the study data or plotting scripts.

```r
source("oplsda_mccv_utils.R")

set.seed(42)
y <- rep(0:1, each = 40)
n <- length(y)

demo_data <- data.frame(
  id        = sprintf("demo_%03d", seq_len(n)),
  diagnosis = y,
  age       = rnorm(n, 72, 6),
  mIns      = rnorm(n, 6 + 0.8 * y, 1),
  tNAA      = rnorm(n, 11 - 0.7 * y, 1),
  tCho      = rnorm(n, 2 + 0.2 * y, 0.4),
  Glu       = rnorm(n, 9, 1.5),
  tCr       = rnorm(n, 8, 1)
)
demo_data$Glu[c(7, 46)] <- NA_real_

result <- run_oplsda_mccv(
  data_diag   = demo_data,
  outcome_col = "diagnosis",
  id_col      = "id",
  train_size  = 0.85,
  ortho_comps = 1:2,
  seed_base   = 1234,
  rounds      = 5,
  cv          = 5,
  workers     = 1,
  permI       = 0
)

result$metrics[, c("AUC", "Accuracy", "Sensitivity", "Specificity", "F1_Score")]
head(result$roc_data)
```

Each round uses 34 participants per class for training and six per class for testing. Expect **5 rows** in `result$metrics` and **60 rows** in `result$roc_data`. A participant can appear in several test sets. The example uses one worker and disables permutation testing to keep the run short.

