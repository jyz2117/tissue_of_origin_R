# miRNA Cancer Classifier

> A machine learning pipeline for multi-class classification of **13 cancer types** using circulating microRNA (miRNA) expression profiles from public microarray datasets.

[![R](https://img.shields.io/badge/R-%3E%3D%204.0-blue)](https://www.r-project.org/)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html)

---

## Overview

This repository contains the complete analysis pipeline for developing and evaluating machine learning classifiers that distinguish **13 cancer types** (plus non-cancer controls) from circulating miRNA expression data. The workflow includes:

1. **Data Processing** — Harmonization of three independent microarray datasets
2. **Feature Selection** — Differential expression analysis (limma) + Recursive Feature Elimination (RFE)
3. **Model Training** — One-vs-All binary classifiers using 6 ML algorithms
4. **Model Testing** — Performance evaluation on an independent test set
5. **Hierarchical Refinement** — Pairwise secondary classifiers for low-confidence predictions

## Cancer Types Classified

| Cancer Type | Train (n) | Test (n) |
|-------------|-----------|----------|
| Biliary Tract Cancer | 40 | — |
| Bladder Cancer | 235 | 157 |
| Breast Cancer | 100 | 35 |
| Colorectal Cancer | 100 | 55 |
| Esophageal Cancer | 343 | 228 |
| Gastric Cancer | 850 | 567 |
| Glioma | 142 | 94 |
| Liver Cancer | 209 | 139 |
| **Lung Cancer** | **940** | **626** |
| Ovarian Cancer | 200 | 133 |
| Pancreatic Cancer | 100 | 49 |
| Prostate Cancer | 485 | 324 |
| Sarcoma | 100 | 32 |

> **Note:** Biliary Tract Cancer has no test samples and is used for training only.

## Repository Structure

```
miRNA-cancer-classifier/
├── R/
│   ├── 01_data_processing.R          # Data harmonization & train/test split
│   ├── 02_feature_selection.R      # limma DEA + RFE (RF, NB, TreeBag, SVM)
│   ├── 03_model_training.R           # One-vs-All classifier training
│   ├── 04_model_testing.R          # Test set evaluation & pairwise refinement
│   └── utils.R                     # Helper functions
├── data/
│   └── README.md                   # Data availability & download instructions
├── results/
│   └── README.md                   # Expected output files
├── figures/
│   └── README.md                   # Generated plots
├── docs/
│   └── methodology.md              # Detailed methodology documentation
├── .gitignore
├── LICENSE
└── README.md                       # You are here
```

## Quick Start

### Prerequisites

- R (≥ 4.0)
- R packages: `caret`, `limma`, `dplyr`, `ROCR`, `plotly`, `ranger`, `xgboost`, `glmnet`, `nnet`, `gbm`, `doParallel`, `rgl`, `car`

Install dependencies:

```r
install.packages(c(
  "caret", "dplyr", "ROCR", "plotly", "ranger",
  "xgboost", "glmnet", "nnet", "gbm", "doParallel",
  "rgl", "car"
))

# limma from Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
    install.packages("BiocManager")
BiocManager::install("limma")
```

### Running the Pipeline

Execute scripts in order:

```bash
# 1. Data processing & harmonization
Rscript R/01_data_processing.R

# 2. Feature selection (limma + RFE)
Rscript R/02_feature_selection.R

# 3. Model training (6 algorithms × 13 cancer types)
Rscript R/03_model_training.R

# 4. Model testing & pairwise refinement
Rscript R/04_model_testing.R
```

## Methodology Summary

### 1. Data Sources

Three independent datasets were harmonized:

| Dataset | Source | Samples | Description |
|---------|--------|---------|-------------|
| Lung | Public lung cancer miRNA array | 3,744 | Primary lung cancer + non-cancer controls |
| Combined 1 | Multi-cancer study | 3,792 | Mixed cancer types from a single platform |
| ASCO | Multi-cancer ASCO dataset | 3,877 | Diverse cancer types + non-cancer |

**Total after merging:** 11,413 samples × 2,565 miRNAs

### 2. Preprocessing

- Clinical variable harmonization (stage, pT, pN, pM, age, sex, cancer type)
- Train/test split stratified by cancer type (~60:40 for most types)
- Feature filtering: CV > 0.2, correlation threshold < 0.75
- Center & scale normalization (`caret::preProcess`)

### 3. Feature Selection

- **Step 1:** limma one-vs-all differential expression → top 500 miRNAs per cancer type
- **Step 2:** Recursive Feature Elimination (RFE) with 4 methods:
  - Random Forest (RF)
  - Naive Bayes (NB)
  - Bagged Trees (TreeBag)
  - Support Vector Machine (SVM)
- **Final:** 426 unique miRNAs selected by RF-RFE across all cancer types

### 4. Model Training

One-vs-All binary classifiers trained for each cancer type using:

| Algorithm | Method | Key Hyperparameters |
|-----------|--------|---------------------|
| SVM | `svmRadial` | `tuneLength = 6` |
| GBM | `gbm` | n.trees: 150–300, depth: 2–3 |
| XGBoost | `xgbTree` | nrounds: 100–200, max_depth: 3–5 |
| Random Forest | `ranger` | mtry: 10–75, 500 trees |
| Neural Network | `avNNet` | size: 3–10, decay: 0.001–0.1 |
| Elastic Net | `glmnet` | α: 0–1, λ: 10⁻⁴–10¹ |

Training: 10-fold CV, repeated 3×, optimizing AUC-ROC.

### 5. Model Testing

- Independent test set evaluation (2,439 samples)
- ROC curves and AUC per cancer type
- Overall accuracy via max-probability voting
- **Hierarchical refinement:** For predictions with max probability ≤ 0.5, a secondary pairwise XGBoost classifier is applied among the top-3 candidate cancer types.

## Key Results

### Overall Accuracy (One-vs-All, max-probability voting)

| Model | Overall Accuracy |
|-------|-----------------|
| **XGBoost** | **76.7%** |
| SVM | 74.5% |
| avNNet | 74.2% |
| Ranger | 73.7% |
| GBM | 73.3% |
| glmnet | 70.2% |

### Top-3 Accuracy (XGBoost)

| Metric | Accuracy |
|--------|----------|
| Top-1 | 76.7% |
| Top-2 | 92.3% |
| Top-3 | 95.9% |

### After Pairwise Refinement (XGBoost)

| Metric | Value |
|--------|-------|
| Overall Accuracy | **78.3%** |
| High-confidence (>0.95) Accuracy | 92.8% |

### Per-Cancer Accuracy (XGBoost + Pairwise)

| Cancer Type | Accuracy |
|-------------|----------|
| Breast | 85.7% |
| Glioma | 89.4% |
| Gastric | 86.1% |
| Esophageal | 83.8% |
| Prostate | 84.6% |
| Bladder | 84.7% |
| Lung | 80.4% |
| Liver | 65.5% |
| Ovarian | 57.1% |
| Sarcoma | 56.2% |
| Pancreatic | 34.7% |
| Colorectal | 9.1% |

> Colorectal and Pancreatic cancers show lower accuracy, likely due to smaller sample sizes and overlapping miRNA profiles with GI cancers.

## Data Availability

Due to size and licensing restrictions, raw microarray data are not included in this repository. The datasets used are publicly available from:

- **Lung dataset:** Public lung cancer miRNA microarray repository
- **Combined dataset 1:** Multi-cancer circulating miRNA study
- **ASCO dataset:** American Society of Clinical Oncology multi-cancer miRNA dataset

Please refer to `data/README.md` for detailed download instructions and expected file formats.

## Citation

If you use this code or methodology in your research, please cite:

```bibtex
@article{mirna_cancer_classifier_2024,
  title={Multi-class classification of cancer types using circulating microRNA expression profiles},
  author={[Authors]},
  journal={[Journal]},
  year={2024}
}
```

## License

This project is licensed under the MIT License — see [LICENSE](LICENSE) for details.

## Contact

For questions or issues, please open a GitHub issue or contact the corresponding author.

---

*Built with R, `caret`, `limma`, and `xgboost`.*
