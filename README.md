# Serological Classification of DENV and ZIKV Infection: MSD vs. Luminex

Anonymized datasets and analysis code comparing the 6-antigen MSD NS1 panel against the 26-antigen arbovirus Luminex panel across the six primary longitudinal infection classification tasks (Q1–Q6) and five cross-sectional serostatus tasks (S1–S5).

## Repository Structure

```
data/intervals.csv          348 paired pre/post intervals from 203 subjects (Q1–Q6)
data/serostatus.csv         262 single-timepoint samples from 132 subjects (S1–S5)
R/cv.R                      Cross-validation, metrics, and subject-clustered bootstrap
R/run_analysis.R            Runs Q1–Q6 and S1–S5 and writes results/
```

## Quick Start

Requires R >= 4.1 with packages `glmnet`, `randomForest`, `e1071`, `pROC`, and `PRROC`.

```bash
Rscript R/run_analysis.R          # Full run (2,000 bootstrap resamples)
Rscript R/run_analysis.R 200      # Quick check (200 bootstrap resamples)
```

Outputs are written to `results/platform_deltas.csv` (Q1–Q6) and `results/serostatus_deltas.csv` (S1–S5). Each row reports observed out-of-fold performance for MSD and Luminex alongside the paired difference (`Luminex - MSD`) and its 95% subject-clustered percentile bootstrap confidence interval.

## Classification Tasks

Both platforms are evaluated on identical complete-case rows per task, using log10-transformed post/pre signal ratios (Q1–Q6) or log10-transformed single-timepoint signals (S1–S5).

| Task | Outcome | Interval Scope | Design | Models |
|---|---|---|---|---|
| Q1 | DENV infection vs. no infection | Routine | Binary | Elastic net (`glmnet`), RF, RBF SVM |
| Q2 | ZIKV infection vs. no infection | Routine | Binary | Elastic net (`glmnet`), RF, RBF SVM |
| Q3 | Any flavivirus infection vs. no infection | Routine | Binary | Elastic net (`glmnet`), RF, RBF SVM |
| Q4 | DENV vs. ZIKV, given flavivirus infection | Routine | Binary | Elastic net (`glmnet`), RF, RBF SVM |
| Q5 | No infection / DENV / ZIKV | Routine | 3-class | RF, Naive Bayes, penalized multinomial (`mlr`) |
| Q6 | DENV serotype (DENV1 / DENV2 / DENV3) | All serotyped DENV | 3-class LOSO | RF, Naive Bayes, penalized multinomial (`mlr`) |
| S1–S5 | Cross-sectional serostatus contrasts | Single timepoints | Binary / 4-class | Same binary / multiclass model sets |

## Methods Summary

- **Subject-grouped resampling:** Cross-validation folds (10 repeats of 5-fold CV for Q1–Q5 and S1–S5; leave-one-subject-out for Q6) and bootstrap resamples (2,000 draws) are clustered by `subject`, so repeat samples from the same participant never split across training and test sets.
- **Training-fold balancing:** Majority classes are downsampled within each training fold to match the minority class. In Q3, DENV and ZIKV infections are first equalized within the flavivirus-positive class before positive/negative balancing.
- **Q6 serotype details:** Only 2 complete-case DENV4 intervals exist (below the minimum class threshold of 5), so Q6 evaluates DENV1, DENV2, and DENV3 (55 intervals from 28 subjects). Within each repeat, serotypes are downsampled to the smallest class and evaluated by leave-one-subject-out CV. Because nesting inner CV inside ~30-row training sets fails frequently for multinomial `glmnet`, `mlr` uses a deterministic regularization point (`lambda[floor(0.3 * length(lambda))]`) on Q6 only.
- **Metrics:** Binary tasks report ROC-AUC (`direction = "<"`), AUPRC, and class-weighted Brier score. Multiclass tasks report macro-averaged one-vs-rest ROC-AUC, macro-averaged one-vs-rest AUPRC, and class-weighted stratified Brier score. Lower Brier is better, so a negative Brier delta favors Luminex.
