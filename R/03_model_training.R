# =============================================================================
# 03_model_training.R
# =============================================================================
# One-vs-All binary classifier training for 13 cancer types using 6 ML
# algorithms: SVM, GBM, XGBoost, Ranger, avNNet, and glmnet.
#
# Input:  data/dat.ALL.normalized.Rdata
#         results/RF.2class.summary.Rdata
# Output: results/svm.gbm.xgb.ranger.avnnet.glmnet.models.Rdata
# =============================================================================

library(caret)
library(dplyr)
library(doParallel)

# =============================================================================
# Load Data
# =============================================================================

load("data/dat.ALL.normalized.Rdata")
load("results/RF.2class.summary.Rdata")

# Use Random Forest RFE results for feature selection
# (RF.summary was named RF.2class.summary in the original code)
RF.2class.summary <- RF.summary

# =============================================================================
# Parallel Setup
# =============================================================================

cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)

set.seed(123)

# Storage for trained models
models <- list()

# =============================================================================
# Train One-vs-All Classifiers
# =============================================================================

for (i in seq_along(levels(clin.train$cancer.type))) {

  cancer_name <- levels(clin.train$cancer.type)[i]
  cat("\n========================================\n")
  cat("Training models for:", cancer_name, "(", i, "of",
      length(levels(clin.train$cancer.type)), ")\n")
  cat("========================================\n")

  # --- Feature subset for this cancer type ---
  top.genes <- predictors(RF.2class.summary[[i]])
  tmp.train <- dat.train[, top.genes]
  tmp.test  <- dat.test[, top.genes]

  # --- Train control ---
  fitControl <- trainControl(
    method          = "repeatedcv",
    number          = 10,
    repeats         = 3,
    classProbs      = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = "none"
  )

  # --- Prepare binary outcome ---
  target_level <- levels(clin.train$cancer.type)[i]

  clin.train <- clin.train %>%
    mutate(
      type = if_else(cancer.type == target_level, target_level, "Non.Cancer"),
      type = factor(make.names(type),
                    levels = c("Non.Cancer", make.names(target_level)))
    )

  # --- 1. SVM (Radial Kernel) ---
  cat("  [1/6] Training SVM...\n")
  svmfit <- train(
    tmp.train, clin.train$type,
    method     = "svmRadial",
    trControl  = fitControl,
    tuneLength = 6,
    verbose    = TRUE
  )

  # --- 2. GBM ---
  cat("  [2/6] Training GBM...\n")
  gbm_grid <- expand.grid(
    n.trees          = c(150, 300),
    interaction.depth = c(2, 3),
    shrinkage        = c(0.05, 0.1),
    n.minobsinnode   = 10
  )
  gbmfit <- train(
    tmp.train, clin.train$type,
    method     = "gbm",
    trControl  = fitControl,
    tuneGrid   = gbm_grid,
    verbose    = TRUE
  )

  # --- 3. XGBoost ---
  cat("  [3/6] Training XGBoost...\n")
  xgb_grid <- expand.grid(
    nrounds          = c(100, 200),
    max_depth        = c(3, 5),
    eta              = c(0.05, 0.1),
    gamma            = 0,
    colsample_bytree = 0.8,
    min_child_weight = 1,
    subsample        = 0.8
  )
  xgbfit <- train(
    tmp.train, clin.train$type,
    method     = "xgbTree",
    trControl  = fitControl,
    tuneGrid   = xgb_grid,
    metric     = "ROC",
    verbose    = TRUE
  )

  # --- 4. Ranger (Random Forest) ---
  cat("  [4/6] Training Ranger...\n")
  ranger_grid <- expand.grid(
    mtry           = c(10, 25, 50, 75),
    splitrule      = "gini",
    min.node.size  = c(1, 5, 10)
  )
  rangerfit <- train(
    tmp.train, clin.train$type,
    method      = "ranger",
    trControl   = fitControl,
    tuneGrid    = ranger_grid,
    metric      = "ROC",
    num.trees   = 500,
    importance  = "impurity"
  )

  # --- 5. Averaged Neural Network (avNNet) ---
  cat("  [5/6] Training avNNet...\n")
  nnet_grid <- expand.grid(
    size  = c(3, 5, 10),
    decay = c(0.001, 0.01, 0.1),
    bag   = TRUE
  )
  avnnetfit <- train(
    tmp.train, clin.train$type,
    method    = "avNNet",
    trControl = fitControl,
    tuneGrid  = nnet_grid,
    metric    = "ROC",
    trace     = FALSE,
    MaxNWts   = 10000,
    maxit     = 500
  )

  # --- 6. Elastic Net (glmnet) ---
  cat("  [6/6] Training glmnet...\n")
  # alpha = 0  → ridge (many correlated features contribute)
  # alpha = 1  → lasso (sparse selection)
  # alpha = 0.25–0.75 → elastic net (balance)
  glmnet_grid <- expand.grid(
    alpha  = c(0, 0.5, 1),
    lambda = 10^seq(-4, 1, length = 5)
  )
  glmnetfit <- train(
    tmp.train, clin.train$type,
    method    = "glmnet",
    trControl = fitControl,
    tuneGrid  = glmnet_grid,
    metric    = "ROC",
    family    = "binomial"
  )

  # --- Store all models for this cancer type ---
  models[[names(RF.2class.summary)[i]]] <- list(
    svm    = svmfit,
    gbm    = gbmfit,
    xgb    = xgbfit,
    ranger = rangerfit,
    avnnet = avnnetfit,
    glmnet = glmnetfit
  )

  # Save incrementally
  save(models,
       file = "results/svm.gbm.xgb.ranger.avnnet.glmnet.models.Rdata")
}

stopCluster(cl)
registerDoSEQ()

cat("\n✓ All models trained. Results saved to results/svm.gbm.xgb.ranger.avnnet.glmnet.models.Rdata\n")
