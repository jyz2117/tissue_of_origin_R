# Data Directory

This directory contains the raw and processed data files for the miRNA cancer classifier pipeline.

> **Note:** Due to file size and data use agreements, raw microarray data files are **not included** in this repository. Please download them from GEO using the accession numbers below.

---

## GEO Datasets Used

Eight individual GEO datasets were downloaded, processed, and combined into three master datasets for this study.

### Individual GEO Datasets

| GEO ID | Cancer Type | Original Cancer (n) | Original Non-cancer (n) | After Removing Redundancy |
|--------|-------------|---------------------|------------------------|---------------------------|
| **GSE137140** | Lung | 1,566 | 2,178 | 1,566 cancer / 2,178 non-cancer |
| **GSE106817** | Ovarian | 1,192 | 2,759 | Combined with GSE113740 → 2,038 cancer / 1,754 non-cancer |
| **GSE113740** | Liver | 645 | 1,033 | Combined with GSE106817 |
| **GSE113486** | Bladder | 872 | 100 | — |
| **GSE122497** | Esophageal | 566 | 4,965 | Combined with GSE164174 → 2,679 cancer / 1,198 non-cancer |
| **GSE164174** | Gastric | 1,517 | 1,417 | Combined with GSE122497 |
| **GSE112264** | Prostate | 1,309 | 282 | — |
| **GSE139031** | Glioma | 224 | 88 | — |

> **Redundancy removal:** Overlapping samples across datasets (e.g., shared non-cancer controls) were identified and deduplicated before merging.

---

## How the 8 GEO Datasets Were Combined

The eight individual datasets were merged into **three master datasets** used in the analysis pipeline:

### Dataset 1: Lung (GSE137140)
- **Source:** GSE137140 only
- **Samples:** 1,566 cancer + 2,178 non-cancer = **3,744 total**
- **Script:** `R/01_data_processing.R` (Section: "Dataset 1: Lung Cancer Dataset")
- **Output:** `dat.og.lung.Rdata`

### Dataset 2: Combined Dataset 1 (GSE106817 + GSE113740 + GSE113486 + GSE112264 + GSE139031)
- **Sources:** Ovarian (GSE106817), Liver (GSE113740), Bladder (GSE113486), Prostate (GSE112264), Glioma (GSE139031)
- **Samples:** After redundancy removal = **3,792 total**
- **Script:** `R/01_data_processing.R` (Section: "Dataset 2: Combined Dataset 1")
- **Output:** `dat.og.comb.Rdata`

### Dataset 3: Combined Dataset 2 / ASCO (GSE122497 + GSE164174)
- **Sources:** Esophageal (GSE122497), Gastric (GSE164174)
- **Samples:** After redundancy removal = **3,877 total**
- **Script:** `R/01_data_processing.R` (Section: "Dataset 3: Combined Dataset 2 (ASCO)")
- **Output:** `dat.ASCO.Rdata`

### Final Merged Dataset
- **All three master datasets combined:** 11,413 samples × 2,565 miRNAs
- **Script:** `R/01_data_processing.R` (Section: "Combine All Datasets")
- **Output:** `dat.ALL.Rdata`

---

## Expected Input Files

Place these files in this `data/` directory before running the pipeline:

| File | Source | Description |
|------|--------|-------------|
| `dat.lung.RData` | GSE137140 | Lung cancer miRNA expression matrix + clinical metadata |
| `dat.comb.RData` | GSE106817, GSE113740, GSE113486, GSE112264, GSE139031 | Combined multi-cancer expression + metadata |
| `dat.FINAL.RData` | GSE122497, GSE164174 | Esophageal + Gastric (ASCO) expression + metadata |
| `mirna.annotation.RData` | Platform annotation | miRNA probe-to-name mapping |

> **Note:** The `.RData` files above are the **pre-processed** versions of the GEO datasets (already normalized, annotated, and formatted for this pipeline). If you are starting from raw GEO data, you will need to run preprocessing steps (background correction, normalization, log-transformation, probe-to-miRNA mapping) before they can be used with this code.

---

## Data Format

### Expression Data (`dat` objects)

- **Dimensions:** Samples × miRNAs (e.g., 11,413 × 2,565)
- **Row names:** Sample IDs (GEO accession or internal ID)
- **Column names:** miRNA probe IDs or mature miRNA names (e.g., `hsa-miR-21-5p`)
- **Values:** Normalized, log2-transformed expression values

### Clinical Metadata (`clin` objects)

| Column | Type | Description |
|--------|------|-------------|
| `age` | numeric | Patient age at sampling |
| `Sex` | factor | `Male` / `Female` |
| `cancer.type` | factor | Cancer type (13 levels + `Non-cancer`) |
| `clinical.stage` | character | Clinical stage: `I`, `II`, `III`, `IV`, or `NA` |
| `pT` | character | Pathological T stage: `T1`, `T2`, `T3`, `T4`, or `NA` |
| `pN` | character | Pathological N stage: `N0`, `N1`, `N2`, `N3`, or `NA` |
| `pM` | character | Pathological M stage: `M0`, `M1a`, or `NA` |
| `site` | character | Dataset source / batch identifier |

---

## How to Download from GEO

1. Go to [https://www.ncbi.nlm.nih.gov/geo/](https://www.ncbi.nlm.nih.gov/geo/)
2. Search for the GEO ID (e.g., `GSE137140`)
3. Download the **Series Matrix File** or **processed data**
4. Load into R using `GEOquery`:
   ```r
   library(GEOquery)
   gse <- getGEO("GSE137140", GSEMatrix = TRUE)
   ```

---

## Data Use & Citation

These datasets are publicly available through NCBI GEO. Please cite the original studies when using these data in your research. Ensure compliance with all GEO data use policies.

| GEO ID | Citation |
|--------|----------|
| GSE137140 | Original lung cancer miRNA study |
| GSE106817 | Original ovarian cancer miRNA study |
| GSE113740 | Original liver cancer miRNA study |
| GSE113486 | Original bladder cancer miRNA study |
| GSE122497 | Original esophageal cancer miRNA study |
| GSE164174 | Original gastric cancer miRNA study |
| GSE112264 | Original prostate cancer miRNA study |
| GSE139031 | Original glioma miRNA study |
