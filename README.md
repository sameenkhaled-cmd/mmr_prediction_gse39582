# Predicting mismatch-repair status in colorectal cancer from gene expression (GSE39582)

**DOI:** [10.5281/zenodo.25589920](https://doi.org/10.5281/zenodo.25589920) | **Author:** Sameen Khalid|

## Question

Can tumour gene expression predict whether a colon cancer is mismatch-repair deficient (dMMR) or proficient (pMMR), and does a multi-gene model add anything over the single most obvious gene, *MLH1*?

> **Key Takeaway:** **Yes.** Multi-gene transcriptomic classifiers substantially outperform *MLH1* expression alone in identifying dMMR tumours (Random Forest **PR-AUC = 0.955 ± 0.041**, **MCC = 0.885 ± 0.073** vs. *MLH1*-only PR-AUC = 0.695 ± 0.117, MCC = 0.532 ± 0.111), capturing a distributed expression signature across cross-validation folds with no evidence of leakage (100-permutation test). The ranking also held in two independent cohorts (elastic net ROC-AUC 0.956 in GSE13294 and 0.994 in GSE13067), although the fixed 0.5 threshold did not transfer across expression scales.

## Data

- **Source:** GEO series [GSE39582](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE39582), Affymetrix Human Genome U133 Plus 2.0 array (platform GPL570), 54,675 probes.
- **Samples:** 585 downloaded; 49 had no MMR label (`N/A`) and were excluded, leaving **536 labelled samples: 459 pMMR and 77 dMMR (14.4%)**.
- **External cohorts (validation only):** GEO series GSE13294 and GSE13067, same platform (see External validation below).
- Raw data are **not** stored in this repository. The notebooks download them from GEO.

## Methods

- **Pipeline:** (standardisation, elastic net only) → top 200 probes by univariate F-test → classifier. Feature selection is part of the pipeline, so it is refitted on the training samples of every fold and never sees the test fold. No pre-filtering of probes is applied.
- **Models:** class-weighted elastic-net logistic regression; class-weighted random forest (300 trees).
- **Baselines:** majority class; logistic regression on the *MLH1* probe (202520_s_at) alone.
- **Evaluation:** 5-fold stratified cross-validation repeated twice (10 train/test splits). Metrics: ROC-AUC, PR-AUC (average precision) and Matthews correlation coefficient (MCC), reported as mean ± SD. PR-AUC and MCC are emphasised because dMMR is the minority class.
- **Settings:** random seed 42. Hyperparameters (200 probes, C = 0.1, L1 ratio = 0.5) were fixed in advance and were not tuned on the test folds.
- **Leakage check:** label-permutation test with 100 independent shuffles (an earlier 5-shuffle check is also kept in `Results/permutation_check.csv`).

## Results

Cross-validated performance (mean ± SD over 10 splits):

| Model | ROC-AUC | PR-AUC | MCC |
|---|---|---|---|
| Majority baseline | 0.500 ± 0.000 | 0.144 ± 0.004 | 0.000 ± 0.000 |
| *MLH1* probe only | 0.839 ± 0.056 | 0.695 ± 0.117 | 0.532 ± 0.111 |
| Elastic net | 0.983 ± 0.021 | 0.936 ± 0.069 | 0.863 ± 0.077 |
| Random forest | 0.986 ± 0.021 | 0.955 ± 0.041 | 0.885 ± 0.073 |

Both multi-gene models clearly outperform the single-gene baseline. The two multi-gene models are within each other's variation, so no claim is made that one is better.

### Additional statistical checks (v1.2)

**Label-permutation test.** The elastic-net model was re-run with the dMMR/pMMR labels randomly shuffled (100 permutations, same 5-fold x 2 repeated cross-validation as the main result). The permuted labels gave chance-level performance (mean ROC-AUC 0.502, range 0.406-0.596; mean MCC 0.001), while the real labels gave ROC-AUC 0.983, PR-AUC 0.936 and MCC 0.863. None of the 100 permutations reached the observed value on any metric (empirical p = 0.0099, the smallest value possible with 100 permutations). See `permutation_summary.csv` and `permutation_null.png`.

**Paired bootstrap of model differences.** Using pooled out-of-fold predictions from one 5-fold split (5,000 bootstrap resamples of the 536 patients, the same patients drawn for both models):

| Comparison | Metric | Difference | 95% CI |
|---|---|---|---|
| Elastic net minus MLH1 only | ROC-AUC | 0.148 | 0.092 to 0.212 |
| Elastic net minus MLH1 only | PR-AUC | 0.278 | 0.180 to 0.379 |
| Random forest minus MLH1 only | ROC-AUC | 0.153 | 0.097 to 0.216 |
| Random forest minus MLH1 only | PR-AUC | 0.293 | 0.198 to 0.392 |
| Random forest minus elastic net | ROC-AUC | 0.005 | -0.003 to 0.017 |
| Random forest minus elastic net | PR-AUC | 0.014 | -0.009 to 0.044 |

Both multigene models outperform the MLH1-only model, and the interval excludes zero. The random forest and elastic net cannot be distinguished. The AUC values here come from a single 5-fold split, so they differ slightly from the repeated cross-validation means in the main results table. See `paired_bootstrap.csv`.

**Out-of-fold predictions from a single 5-fold split** (threshold 0.5; illustration only, not the headline estimate):

| Model | TP | FN | FP | TN | Sensitivity | Specificity | Precision |
|---|---|---|---|---|---|---|---|
| Elastic net | 71 | 6 | 12 | 447 | 0.922 | 0.974 | 0.855 |
| Random forest | 68 | 9 | 5 | 454 | 0.883 | 0.989 | 0.932 |

![ROC and precision-recall curves](Results/curves.png)
![Confusion matrices](Results/confusion_matrices.png)

### Genes

- The *MLH1* probe (`202520_s_at`) ranked **31st of 54,675** by univariate F-test and entered the selected feature set, but received a **zero coefficient** in the final elastic net fitted on all samples, possibly reflecting overlap with other selected genes (not tested).
- The elastic net relies on a **distributed** transcriptomic signature rather than a single dominant gene: 10 probes were retained in all 5/5 folds, including annotated genes *CCRN4L*, *HPSE*, *MIR3916*, *CDC42SE1*, *AK2*, *DOCK5* and *BTF3L4* (alongside unannotated or GenBank-mapped probes), and 11 additional probes in 4/5 folds (full stability and weight tables in `Results/gene_stability.csv` and `Results/top_genes.csv`).
- *RPL22L1* was selected in 4 of 5 folds. Its paralog *RPL22* is frequently frameshift-mutated in MSI-high tumours (see references), providing a plausible link to MSI/dMMR biology. The remaining stable probes were not individually curated for MSI biology and are not claimed as standalone biomarkers.

## External validation

Models trained on GSE39582 (elastic net and random forest, same pipelines as above) were frozen and applied, without any re-training or tuning, to two independent cohorts on the same platform (Affymetrix U133 Plus 2.0): **GSE13294** (155 tumours, 78 MSI) and **GSE13067** (74 tumours, 11 MSI). External labels are MSI/MSS status, which is not identical to MMR status. Raw expression values are the primary analysis, and per-sample z-scoring is reported as a sensitivity analysis. The decision threshold was fixed at 0.5, and 95% CIs come from 1,000 bootstrap resamples. Code and outputs are in the `External Validation/` folder.

Primary analysis (raw expression values):

| Cohort | Model | ROC-AUC (95% CI) | PR-AUC (95% CI) | MCC (95% CI) |
|---|---|---|---|---|
| GSE13294 (50% MSI) | Elastic net | 0.956 (0.914-0.990) | 0.973 (0.944-0.993) | 0.900 (0.827-0.962) |
| GSE13294 | Random forest | 0.955 (0.910-0.991) | 0.972 (0.944-0.993) | 0.655 (0.564-0.750) |
| GSE13294 | *MLH1* probe only | 0.830 (0.752-0.898) | 0.894 (0.837-0.938) | 0.461 (0.317-0.589) |
| GSE13067 (15% MSI) | Elastic net | 0.994 (0.977-1.000) | 0.971 (0.881-1.000) | 0.833 (0.615-1.000) |
| GSE13067 | Random forest | 1.000 (1.000-1.000) | 1.000 (1.000-1.000) | 0.572 (0.242-0.774) |
| GSE13067 | *MLH1* probe only | 0.967 (0.884-1.000) | 0.931 (0.769-1.000) | 0.522 (0.294-0.699) |

The majority-class baseline scored ROC-AUC 0.500 in both cohorts.

![External validation curves](External%20Validation/external_validation_curves.png)

- **The ranking transfers.** ROC-AUC was about 0.96 in GSE13294 and 0.99-1.0 in GSE13067.
- **Multi-gene beat the single *MLH1* probe in GSE13294** (elastic net 0.956 vs 0.830, non-overlapping confidence intervals). In GSE13067, which has only 11 MSI cases, the intervals overlap and the models cannot be distinguished.
- **The 0.5 threshold does not transfer across expression scales.** Per-sample z-scoring left ROC-AUC unchanged (0.957-0.958 in GSE13294) but moved MCC sharply and in opposite directions (elastic net 0.900 to 0.349, random forest 0.655 to 0.925). A fixed threshold is therefore not portable, and recalibration would be needed. The full sensitivity table is in `External Validation/external_validation_sensitivity_zscored.csv`.
- GSE13294 is 50% MSI, compared with about 14% dMMR in the training cohort, so PR-AUC is less informative there.
- No near-duplicate samples were found between cohorts (highest between-cohort correlation 0.86-0.88; none above 0.98), which is a crude screen.
- An earlier exploratory run with different hyperparameters (k = 100, L2 logistic regression, depth-6 forest) gave similar ROC-AUCs in GSE13294 (about 0.96). The analysis above uses the main pipelines.

## Limitations

- Validation covers two microarray cohorts on the same platform (GSE13294, GSE13067). Labels differ (MSI vs MMR status), GSE13067 has only 11 MSI cases, and performance on RNA-seq or other platforms was not tested.
- Only 77 dMMR cases, so scores vary between splits (see the SDs above).
- Results show association, not mechanism. Gene weights come from one model fitted on all samples and should be read as exploratory.
- Under single-split predictions, the elastic net made 18 misclassifications (12 false positives, 6 false negatives). These were not investigated and may reflect model error, label noise or discordant cases.
- With 100 permutations the smallest possible empirical p-value is about 0.01. The paired bootstrap and the confusion table use predictions from a single 5-fold split, not the repeated cross-validation.

## Development notes

An early version applied a variance pre-filter (top 5,000 probes) for speed. A diagnostic showed that this removed the *MLH1* probe, so the filter was dropped. **All results above come from the final version without the pre-filter.**

## How to run

1. Open `mmr_prediction_gse39582.ipynb` in Google Colab.
2. Choose Runtime → Run all (about 8 minutes for the main analysis, plus about 55 minutes for the 100-permutation test at the end). An internet connection is needed to download the data from GEO.
3. The external validation is a separate notebook, `External Validation/external_validation_mmr.ipynb`, run the same way (about 10 minutes).
4. `requirements.txt` lists the Python packages used.

## Repository contents

- `mmr_prediction_gse39582.ipynb`: full analysis with outputs
- `Results/`: results tables (`results.csv`, `permutation_summary.csv`, `paired_bootstrap.csv`, `permutation_check.csv` (earlier 5-shuffle check), `confusion_summary.csv`, `top_genes.csv`, `gene_stability.csv`) and figures (including `permutation_null.png`)
- `External Validation/`: external validation notebook (with outputs), result tables and figure
- `requirements.txt`

## References

- Marisa L, et al. Gene expression classification of colon cancer into molecular subtypes: characterization, validation, and prognostic value. *PLoS Medicine* 2013;10(5):e1001453 (the cohort behind GSE39582).
- External validation cohorts: GEO series GSE13294 and GSE13067 (Affymetrix U133 Plus 2.0).
- RPL22 is a tumor suppressor in MSI-high cancers and a key splicing regulator of MDM4 (bioRxiv preprint, 2023): https://www.biorxiv.org/content/10.1101/2023.12.10.570873

## Acknowledgements

The analysis code was developed with the assistance of an AI assistant (Claude). The author ran the analysis, checked the outputs and is responsible for the work.
