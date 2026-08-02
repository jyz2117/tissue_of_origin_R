# =============================================================================
# 02_feature_selection.R
# =============================================================================
# Feature selection pipeline: filtering, normalization, limma DEA, and
# Recursive Feature Elimination (RFE) for multi-cancer miRNA classifier.
#
# Input:  data/dat.ALL.Rdata (from 01_data_processing.R)
# Output: data/dat.ALL.normalized.Rdata (filtered & normalized data)
#         results/RF.2class.summary.Rdata (RFE results for 4 methods)
# =============================================================================

library(caret)
library(limma)
library(dplyr)
library(doParallel)

# =============================================================================
# 1. Load Data
# =============================================================================

load("data/dat.ALL.Rdata")

cat("--- Train set cancer type distribution ---\n")
print(table(clin.train$cancer.type))

cat("\n--- Test set cancer type distribution ---\n")
print(table(clin.test$cancer.type))


# =============================================================================
# 2. Feature Filtering
# =============================================================================

# Remove low-variance features (coefficient of variation > 0.2)
cv <- apply(dat.train, 2, function(x) sd(x) / mean(x))
dat.train <- dat.train[, cv > 0.2]
cat("\nFeatures after CV filtering:", ncol(dat.train), "\n")

# Remove highly correlated features (|r| > 0.75)
datCor <- cor(dat.train)
highCor <- findCorrelation(datCor, cutoff = 0.75)
if (length(highCor) > 0) {
  dat.train <- dat.train[, -highCor]
}
cat("Features after correlation filtering:", ncol(dat.train), "\n")

# Apply same feature set to test set
dat.test <- dat.test[, colnames(dat.train)]

# Convert cancer type to factor
clin.train$cancer.type <- as.factor(clin.train$cancer.type)


# =============================================================================
# 3. Normalization (Center & Scale)
# =============================================================================

normParams <- preProcess(dat.train)

dat.train <- predict(normParams, dat.train) %>% as.data.frame()
dat.test  <- predict(normParams, dat.test)  %>% as.data.frame()

save(dat.train, dat.test, clin.train, clin.test,
     file = "data/dat.ALL.normalized.Rdata")

cat("\n✓ Normalized data saved to data/dat.ALL.normalized.Rdata\n")


# =============================================================================
# 4. limma Differential Expression Analysis (One-vs-All)
# =============================================================================

# Design matrix: one column per cancer type
design <- NULL
for (lvl in levels(clin.train$cancer.type)) {
  design <- cbind(design, as.numeric(clin.train$cancer.type == lvl))
}
colnames(design) <- levels(clin.train$cancer.type)

cat("\nRunning limma...\n")
fit <- lmFit(t(dat.train), design)

# Contrast matrix: each cancer type vs. all others (weighted by sample size)
nLevels <- length(levels(clin.train$cancer.type))
contrast.matrix <- matrix(
  -1 / (nLevels - 1),
  nrow = nLevels,
  ncol = nLevels
)
rownames(contrast.matrix) <- levels(clin.train$cancer.type)
colnames(contrast.matrix) <- levels(clin.train$cancer.type)

for (i in seq_len(nLevels)) {
  tmp <- table(clin.train$cancer.type)
  others <- names(tmp)[names(tmp) != levels(clin.train$cancer.type)[i]]
  weights <- tmp[others] / sum(tmp[others]) * (-1)

  contrast.matrix[i, i] <- 1
  contrast.matrix[names(weights), i] <- weights
}

fit2 <- contrasts.fit(fit, contrast.matrix)
fit2 <- eBayes(fit2)

# Summary of DE results
res <- decideTests(fit2, method = "separate", adjust.method = "none")
cat("\n--- limma DE summary ---\n")
print(summary(res))


# =============================================================================
# 5. Recursive Feature Elimination (RFE) — One-vs-All
# =============================================================================

# RFE subset sizes to evaluate
subsets <- c(10, 25, 50, 75, 100, 125, 150, 250, 500)

# Custom summary function: ROC + standard metrics
fiveStats <- function(...) c(twoClassSummary(...), defaultSummary(...))

# Storage for results
RF.summary      <- list()   # Random Forest
RF.summary.nb   <- list()   # Naive Bayes
RF.summary.bag  <- list()   # Bagged Trees
RF.summary.svm  <- list()   # SVM

# Parallel backend
cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)

set.seed(123)

for (i in seq_along(levels(clin.train$cancer.type))) {

  cancer_name <- levels(clin.train$cancer.type)[i]
  cat("\n========================================\n")
  cat("Processing:", cancer_name, "(", i, "of", nLevels, ")\n")
  cat("========================================\n")

  # Top 500 DE miRNAs for this cancer type
  de_res   <- topTable(fit2, coef = i, number = 500)
  siggenes <- rownames(de_res)
  tmp.train <- dat.train[, siggenes]

  # Binary outcome: this cancer vs. all others
  y <- as.factor(clin.train$cancer.type == cancer_name)

  # --- Random Forest RFE ---
  rfFuncs <- rfFuncs
  rfFuncs$summary <- fiveStats

  ctrl <- rfeControl(
    functions   = rfFuncs,
    method      = "repeatedcv",
    repeats     = 5,
    number      = 5,
    returnResamp = "final",
    verbose     = TRUE
  )

  RF.summary[[cancer_name]] <- rfe(
    tmp.train, y,
    sizes      = subsets,
    metric     = "ROC",
    rfeControl = ctrl
  )

  # --- Naive Bayes RFE ---
  nbFuncs <- nbFuncs
  nbFuncs$summary <- fiveStats

  ctrl <- rfeControl(
    functions   = nbFuncs,
    method      = "repeatedcv",
    repeats     = 5,
    number      = 5,
    returnResamp = "final",
    verbose     = TRUE
  )

  RF.summary.nb[[cancer_name]] <- rfe(
    tmp.train, y,
    sizes      = subsets,
    metric     = "ROC",
    rfeControl = ctrl
  )

  # --- Bagged Tree RFE ---
  bagFuncs <- treebagFuncs
  bagFuncs$summary <- fiveStats

  ctrl <- rfeControl(
    functions   = bagFuncs,
    method      = "repeatedcv",
    repeats     = 5,
    number      = 5,
    returnResamp = "final",
    verbose     = TRUE
  )

  RF.summary.bag[[cancer_name]] <- rfe(
    tmp.train, y,
    sizes      = subsets,
    metric     = "ROC",
    rfeControl = ctrl
  )

  # --- SVM RFE ---
  caretFuncs <- caretFuncs
  caretFuncs$summary <- fiveStats

  ctrl <- rfeControl(
    functions   = caretFuncs,
    method      = "repeatedcv",
    repeats     = 5,
    number      = 5,
    returnResamp = "final",
    verbose     = TRUE
  )

  RF.summary.svm[[cancer_name]] <- rfe(
    tmp.train, y,
    sizes      = subsets,
    metric     = "ROC",
    rfeControl = ctrl,
    method     = "svmLinear"
  )
}

stopCluster(cl)
registerDoSEQ()

save(RF.summary, RF.summary.nb, RF.summary.bag, RF.summary.svm,
     file = "results/RF.2class.summary.Rdata")

cat("\n✓ RFE complete. Results saved to results/RF.2class.summary.Rdata\n")


# =============================================================================
# 6. Feature Set Summary (Random Forest RFE)
# =============================================================================

cat("\n--- Selected features per cancer type (RF-RFE) ---\n")
print(sapply(RF.summary, function(x) length(predictors(x))))

rnas <- unique(do.call(c, lapply(RF.summary, function(x) predictors(x))))
cat("\nTotal unique miRNAs selected:", length(rnas), "\n")

# Overlap matrix
overlap <- matrix(0, nrow = nLevels, ncol = nLevels)
for (i in seq_len(nLevels)) {
  for (j in i:nLevels) {
    x <- predictors(RF.summary[[i]])
    y <- predictors(RF.summary[[j]])
    overlap[i, j] <- length(intersect(x, y))
  }
}
rownames(overlap) <- sub("\\sCancer", "", names(RF.summary))
colnames(overlap) <- sub("\\sCancer", "", names(RF.summary))

cat("\n--- Feature overlap matrix (upper triangle) ---\n")
print(as.data.frame(overlap))
