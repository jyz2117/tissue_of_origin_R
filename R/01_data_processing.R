# =============================================================================
# 01_data_processing.R
# =============================================================================
# Data harmonization and train/test split for multi-cancer miRNA classifier.
#
# This script processes three independent microarray datasets, harmonizes
# clinical variables, merges them into a unified dataset, and creates
# stratified train/test splits.
#
# Input:  Raw .RData files (see data/README.md)
# Output: dat.ALL.Rdata (merged data + clinical metadata + train/test IDs)
# =============================================================================

library(dplyr)

# =============================================================================
# Dataset 1: Lung Cancer Dataset
# =============================================================================

load("data/dat.lung.RData")

# --- Clinical stage harmonization ---
clin.lung <- clin.lung %>%
  mutate(clinical.stage = stage2)

# Remove stage "0" (unknown/invalid)
clin.lung <- clin.lung %>%
  mutate(clinical.stage = case_when(
    stage2 == "0" ~ NA_character_,
    TRUE          ~ as.character(clinical.stage)
  ))

# --- pT stage grouping ---
clin.lung <- clin.lung %>%
  mutate(pT = case_match(
    pT,
    c("T1a", "T1b") ~ "T1",
    c("T2a", "T2b") ~ "T2",
    .default        = pT
  ))

# --- Disease state → cancer type ---
clin.lung <- clin.lung %>%
  mutate(cancer.type = case_match(
    disease.state,
    "Non-cancer control"         ~ "Non-cancer",
    "Lung cancer, pre-operation" ~ "Lung Cancer",
    .default                     = disease.state
  ))

# Select harmonized columns
clin.lung <- clin.lung %>%
  select(age, Sex, cancer.type, clinical.stage, pT, pN, pM, site)

save(dat.lung, clin.lung, file = "data/dat.og.lung.Rdata")


# =============================================================================
# Dataset 2: Combined Dataset 1
# =============================================================================

load("data/dat.comb.RData")

# --- Clinical stage cleaning ---
samples.comb <- samples.comb %>%
  mutate(clinical.stage = case_match(
    clinical.stage,
    c("NA", "X", "XX") ~ NA_character_,
    .default           = as.character(clinical.stage)
  ))

# --- Age and sex harmonization ---
samples.comb <- samples.comb %>%
  mutate(
    age = as.numeric(age),
    Sex = case_match(
      sex,
      "F"      ~ "Female",
      "M"      ~ "Male",
      .default = sex
    )
  )

# --- pT stage grouping ---
samples.comb <- samples.comb %>%
  mutate(pT = case_match(
    T.stage,
    "<pT2"   ~ "T1",
    ">=pT2"  ~ "T2+",
    .default = T.stage
  ))

# pN and pM not available in this dataset
samples.comb$pN <- NA
samples.comb$pM <- NA

# --- Cancer type ---
samples.comb <- samples.comb %>%
  mutate(cancer.type = disease.state2) %>%
  select(age, Sex, cancer.type, clinical.stage, pT, pN, pM, site)

save(dat.comb, samples.comb, file = "data/dat.og.comb.Rdata")


# =============================================================================
# Dataset 3: Combined Dataset 2 (ASCO)
# =============================================================================

load("data/dat.FINAL.RData")

# --- Clinical stage cleaning ---
samples <- samples %>%
  mutate(clinical.stage = case_match(
    clinical.stage,
    c("0", "NA") ~ NA_character_,
    .default     = as.character(clinical.stage)
  ))

# --- Age conversion ---
samples <- samples %>% mutate(age = as.numeric(age))

# --- pT stage grouping ---
samples <- samples %>%
  mutate(pT = case_match(
    T.stage,
    "T1c"                  ~ "T1",
    c("T2a", "T2b", "T2c") ~ "T2",
    c("T3a", "T3b")        ~ "T3",
    .default               = T.stage
  ))

# --- pN, pM, and cancer type ---
samples <- samples %>%
  mutate(
    pN          = N.stage,
    pM          = M.stage,
    cancer.type = disease.state
  ) %>%
  select(age, Sex, cancer.type, clinical.stage, pT, pN, pM, site)

save(dat, samples, file = "data/dat.ASCO.Rdata")


# =============================================================================
# Combine All Datasets
# =============================================================================

load("data/dat.og.comb.Rdata")
load("data/dat.og.lung.Rdata")
load("data/dat.ASCO.Rdata")
load("data/mirna.annotation.RData")

# Merge clinical metadata
clin <- rbind(clin.lung, samples.comb, samples)
dim(clin)  # Expected: 11,413 x 8

# Merge expression data
dat <- rbind(dat.lung, dat.comb, dat)
dim(dat)   # Expected: 11,413 x 2,565

# Verify sample alignment
stopifnot(all(rownames(dat) == rownames(clin)))

cat("\n--- Cancer type distribution (all samples) ---\n")
print(table(clin$cancer.type))

save(dat, clin, file = "data/dat.ALL.Rdata")


# =============================================================================
# Stratified Train / Test Split
# =============================================================================

set.seed(42)  # For reproducibility

# Helper: split a vector into train/test by proportion
split_ids <- function(ids, n_train) {
  train <- sample(ids, n_train)
  test  <- setdiff(ids, train)
  list(train = train, test = test)
}

# --- Define splits per cancer type ---
# Biliary Tract: all samples go to train (n = 40)
bt.train.id <- rownames(clin)[clin$cancer.type == "Biliary Tract Cancer"]

# Bladder: 235 train / 157 test
bladder <- split_ids(
  rownames(clin)[clin$cancer.type == "Bladder Cancer"], 235
)

# Breast: 100 train / 35 test
breast <- split_ids(
  rownames(clin)[clin$cancer.type == "Breast Cancer"], 100
)

# Colorectal: 100 train / 55 test
colorectal <- split_ids(
  rownames(clin)[clin$cancer.type == "Colorectal Cancer"], 100
)

# Esophageal: 343 train / 228 test
esophageal <- split_ids(
  rownames(clin)[clin$cancer.type == "Esophageal Cancer"], 343
)

# Gastric: 850 train / 567 test
gastric <- split_ids(
  rownames(clin)[clin$cancer.type == "Gastric Cancer"], 850
)

# Glioma: 142 train / 94 test
glioma <- split_ids(
  rownames(clin)[clin$cancer.type == "Glioma"], 142
)

# Liver: 209 train / 139 test
liver <- split_ids(
  rownames(clin)[clin$cancer.type == "Liver Cancer"], 209
)

# Lung: 940 train / 626 test
lung <- split_ids(
  rownames(clin)[clin$cancer.type == "Lung Cancer"], 940
)

# Ovarian: 200 train / 133 test
ovarian <- split_ids(
  rownames(clin)[clin$cancer.type == "Ovarian Cancer"], 200
)

# Pancreatic: 100 train / 49 test
pancreatic <- split_ids(
  rownames(clin)[clin$cancer.type == "Pancreatic Cancer"], 100
)

# Prostate: 485 train / 324 test
prostate <- split_ids(
  rownames(clin)[clin$cancer.type == "Prostate Cancer"], 485
)

# Sarcoma: 100 train / 32 test
sarcoma <- split_ids(
  rownames(clin)[clin$cancer.type == "Sarcoma"], 100
)

# --- Aggregate train/test IDs ---
train.id <- c(
  bt.train.id,
  bladder$train, breast$train, colorectal$train,
  esophageal$train, gastric$train, glioma$train,
  liver$train, lung$train, ovarian$train,
  pancreatic$train, prostate$train, sarcoma$train
)

test.id <- c(
  bladder$test, breast$test, colorectal$test,
  esophageal$test, gastric$test, glioma$test,
  liver$test, lung$test, ovarian$test,
  pancreatic$test, prostate$test, sarcoma$test
)

# --- Create train/test objects ---
dat.train  <- dat[train.id, ]
dat.test   <- dat[test.id, ]
clin.train <- clin[train.id, ]
clin.test  <- clin[test.id, ]

cat("\n--- Train set ---\n")
print(table(clin.train$cancer.type))

cat("\n--- Test set ---\n")
print(table(clin.test$cancer.type))

# --- Save final dataset ---
save(dat, clin,
     dat.train, dat.test,
     clin.train, clin.test,
     file = "data/dat.ALL.Rdata")

cat("\n✓ Data processing complete. Output saved to data/dat.ALL.Rdata\n")
