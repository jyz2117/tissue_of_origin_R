# =============================================================================
# 04_model_testing.R
# =============================================================================
# Model evaluation on independent test set and hierarchical pairwise
# refinement for low-confidence predictions.
#
# Input:  data/dat.ALL.normalized.Rdata
#         results/RF.2class.summary.Rdata
#         results/svm.gbm.xgb.ranger.avnnet.glmnet.models.Rdata
# Output: results/FINAL.XGB.model.prediction.testset.Rdata
#         results/pairwise.RFE.XGB.models.Rdata
# =============================================================================

library(caret)
library(ROCR)
library(limma)
library(dplyr)
library(doParallel)

# =============================================================================
# Load Data & Models
# =============================================================================

load("data/dat.ALL.normalized.Rdata")
load("results/RF.2class.summary.Rdata")
load("results/svm.gbm.xgb.ranger.avnnet.glmnet.models.Rdata")

# Use Random Forest RFE results
RF.2class.summary <- RF.summary

# =============================================================================
# Part 1: One-vs-All Prediction on Test Set
# =============================================================================

cat("=== Part 1: One-vs-All Predictions ===\n")

# Initialize probability matrices
svm.pred.prob    <- NULL
gbm.pred.prob    <- NULL
xgb.pred.prob    <- NULL
ranger.pred.prob <- NULL
avnnet.pred.prob <- NULL
glmnet.pred.prob <- NULL
nm <- NULL

# Plot layout for ROC curves
par(mfrow = c(2, 3))

for (i in seq_along(names(RF.2class.summary))) {

  cancer_name <- names(RF.2class.summary)[i]

  # Skip cancer types not present in test set
  if (!(cancer_name %in% unique(clin.test$cancer.type))) next

  cat("Evaluating:", cancer_name, "\n")

  top.genes <- predictors(RF.2class.summary[[i]])
  tmp.test  <- dat.test[, top.genes]
  y_true    <- clin.test$cancer.type == cancer_name

  # --- SVM ---
  probs <- predict(models[[cancer_name]]$svm, newdata = tmp.test, type = "prob")
  svm.pred.prob <- cbind(svm.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "SVM", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  # --- GBM ---
  probs <- predict(models[[cancer_name]]$gbm, newdata = tmp.test, type = "prob")
  gbm.pred.prob <- cbind(gbm.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "GBM", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  # --- XGBoost ---
  probs <- predict(models[[cancer_name]]$xgb, newdata = tmp.test, type = "prob")
  xgb.pred.prob <- cbind(xgb.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "XGB", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  # --- Ranger ---
  probs <- predict(models[[cancer_name]]$ranger, newdata = tmp.test, type = "prob")
  ranger.pred.prob <- cbind(ranger.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "Ranger", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  # --- avNNet ---
  probs <- predict(models[[cancer_name]]$avnnet, newdata = tmp.test, type = "prob")
  avnnet.pred.prob <- cbind(avnnet.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "avNNet", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  # --- glmnet ---
  probs <- predict(models[[cancer_name]]$glmnet, newdata = tmp.test, type = "prob")
  glmnet.pred.prob <- cbind(glmnet.pred.prob, probs[, 2])
  pred <- prediction(probs[, 2], y_true)
  perf <- performance(pred, "tpr", "fpr")
  plot(perf, main = paste(cancer_name, "glmnet", sep = ": "))
  text(0.7, 0.1, paste("AUC =", round(performance(pred, "auc")@y.values[[1]], 3)), cex = 1.1)

  nm <- c(nm, cancer_name)
}

# --- Format prediction data frames ---
format_pred_df <- function(prob_mat, nm_vec, clin) {
  colnames(prob_mat) <- gsub("\\s", "\\.", nm_vec)
  rownames(prob_mat) <- rownames(clin)
  df <- cbind(data.frame(cancer.type = clin$cancer.type), prob_mat)
  df$max.prob <- apply(df[, -1], 1, max)
  df
}

svm.pred.prob    <- format_pred_df(svm.pred.prob,    nm, clin.test)
gbm.pred.prob    <- format_pred_df(gbm.pred.prob,    nm, clin.test)
xgb.pred.prob    <- format_pred_df(xgb.pred.prob,    nm, clin.test)
ranger.pred.prob <- format_pred_df(ranger.pred.prob, nm, clin.test)
avnnet.pred.prob <- format_pred_df(avnnet.pred.prob, nm, clin.test)
glmnet.pred.prob <- format_pred_df(glmnet.pred.prob, nm, clin.test)


# =============================================================================
# Part 2: Overall Accuracy (Max-Probability Voting)
# =============================================================================

cat("\n=== Part 2: Overall Accuracy ===\n")

calc_accuracy <- function(df, nm_vec) {
  pos <- apply(as.matrix(df[, -1]), 1, function(x) {
    nm_vec[rev(order(x))[1]]
  })
  df$pred.type <- pos
  acc <- mean(df$pred.type == df$cancer.type, na.rm = TRUE)
  list(df = df, accuracy = acc)
}

svm.res    <- calc_accuracy(svm.pred.prob,    nm)
gbm.res    <- calc_accuracy(gbm.pred.prob,    nm)
xgb.res    <- calc_accuracy(xgb.pred.prob,    nm)
ranger.res <- calc_accuracy(ranger.pred.prob, nm)
avnnet.res <- calc_accuracy(avnnet.pred.prob, nm)
glmnet.res <- calc_accuracy(glmnet.pred.prob, nm)

svm.pred.prob    <- svm.res$df
gbm.pred.prob    <- gbm.res$df
xgb.pred.prob    <- xgb.res$df
ranger.pred.prob <- ranger.res$df
avnnet.pred.prob <- avnnet.res$df
glmnet.pred.prob <- glmnet.res$df

cat("SVM accuracy:   ", round(svm.res$accuracy,   4), "\n")
cat("GBM accuracy:   ", round(gbm.res$accuracy,   4), "\n")
cat("XGB accuracy:   ", round(xgb.res$accuracy,   4), "\n")
cat("Ranger accuracy:", round(ranger.res$accuracy, 4), "\n")
cat("avNNet accuracy:", round(avnnet.res$accuracy, 4), "\n")
cat("glmnet accuracy:", round(glmnet.res$accuracy, 4), "\n")


# =============================================================================
# Part 3: Per-Cancer Accuracy
# =============================================================================

cat("\n=== Part 3: Per-Cancer Accuracy (XGBoost) ===\n")

xgb.res$df %>%
  group_by(cancer.type) %>%
  summarize(
    correct = sum(pred.type == cancer.type, na.rm = TRUE),
    total   = n(),
    accuracy = mean(pred.type == cancer.type, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)


# =============================================================================
# Part 4: Rank Analysis (Top-2, Top-3 Accuracy)
# =============================================================================

cat("\n=== Part 4: Rank Analysis ===\n")

calc_rank <- function(df, nm_vec) {
  df$rank.match <- apply(df, 1, function(x) {
    true_type <- gsub("\\s", "\\.", x[1])
    probs     <- as.numeric(x[2:(length(nm_vec) + 1)])
    ranked    <- colnames(df)[2:(length(nm_vec) + 1)][order(probs, decreasing = TRUE)]
    which(ranked == true_type)
  })
  df
}

xgb.pred.prob <- calc_rank(xgb.pred.prob, nm)

cat("XGB Top-1 accuracy:", mean(xgb.pred.prob$rank.match == 1), "\n")
cat("XGB Top-2 accuracy:", mean(xgb.pred.prob$rank.match <= 2), "\n")
cat("XGB Top-3 accuracy:", mean(xgb.pred.prob$rank.match <= 3), "\n")


# =============================================================================
# Part 5: Hierarchical Pairwise Refinement (XGBoost)
# =============================================================================

cat("\n=== Part 5: Pairwise Refinement ===\n")

# Clean cancer type names
xgb.pred.prob$cancer.type <- gsub("\\sCancer", "", xgb.pred.prob$cancer.type)

# Extract top-2 and top-3 predictions
xgb.pred.prob$top2pred <- apply(xgb.pred.prob, 1, function(x) {
  probs  <- as.numeric(x[2:(length(nm) + 1)])
  ranked <- colnames(xgb.pred.prob)[2:(length(nm) + 1)][order(probs, decreasing = TRUE)]
  paste(sort(ranked[1:2]), collapse = ",")
})

xgb.pred.prob$top3pred <- apply(xgb.pred.prob, 1, function(x) {
  probs  <- as.numeric(x[2:(length(nm) + 1)])
  ranked <- colnames(xgb.pred.prob)[2:(length(nm) + 1)][order(probs, decreasing = TRUE)]
  paste(sort(ranked[1:3]), collapse = ",")
})

# Identify all pairwise and 3-way combinations
pairwise.types <- unique(xgb.pred.prob$top2pred)

pair3wise.types <- unique(xgb.pred.prob$top3pred)
pair3wise.types <- strsplit(pair3wise.types, ",")
pair3wise.types <- unique(unlist(lapply(pair3wise.types, function(x) {
  c(paste(sort(x[1:2]), collapse = ","),
    paste(sort(x[c(1,3)]), collapse = ","),
    paste(sort(x[2:3]), collapse = ","))
})))

# Add missing pairwise combinations from top-3
pairwise.types <- unique(c(pairwise.types, pair3wise.types))
pairwise.types <- strsplit(pairwise.types, ",")

# --- Train pairwise XGBoost classifiers ---

rf.pair.summary <- list()
xgb.pair.models <- list()

cl <- makeCluster(parallel::detectCores() - 1)
registerDoParallel(cl)

for (i in seq_along(pairwise.types)) {

  types <- pairwise.types[[i]]
  pair_name <- paste(types, collapse = ",")
  cat("\nTraining pairwise model:", pair_name,
      "(", i, "of", length(pairwise.types), ")\n")

  # Subset data to the two cancer types
  mask <- gsub("\\sCancer", "", clin.train$cancer.type) %in% types
  tmp.dat.train  <- dat.train[mask, ]
  tmp.clin.train <- clin.train[mask, ]
  tmp.clin.train$cancer.type <- factor(as.character(tmp.clin.train$cancer.type))

  # limma DEA for this pair
  design <- cbind(1, as.numeric(tmp.clin.train$cancer.type == levels(tmp.clin.train$cancer.type)[2]))
  colnames(design) <- c("intercept", levels(tmp.clin.train$cancer.type)[2])

  fit <- lmFit(t(tmp.dat.train), design)
  fit <- eBayes(fit)

  de_res   <- topTable(fit, coef = 2, number = 500)
  siggenes <- rownames(de_res)
  tmp.dat.train <- tmp.dat.train[, siggenes]

  # RFE with Random Forest
  rfFuncs <- rfFuncs
  rfFuncs$summary <- function(...) c(twoClassSummary(...), defaultSummary(...))

  ctrl <- rfeControl(
    functions    = rfFuncs,
    method       = "repeatedcv",
    repeats      = 3,
    returnResamp = "final",
    verbose      = TRUE
  )

  rf.pair.summary[[pair_name]] <- rfe(
    tmp.dat.train,
    as.factor(tmp.clin.train$cancer.type == levels(tmp.clin.train$cancer.type)[2]),
    sizes      = c(10, 25, 50, 75, 100, 125, 150, 250, 500),
    metric     = "ROC",
    rfeControl = ctrl
  )

  # Train pairwise XGBoost
  top.genes <- predictors(rf.pair.summary[[pair_name]])
  tmp.dat.train <- tmp.dat.train[, top.genes]

  tmp.clin.train <- tmp.clin.train %>%
    mutate(
      type = gsub("\\s", "\\.", as.character(cancer.type)),
      type = factor(type)
    )

  fitControl <- trainControl(
    method          = "repeatedcv",
    number          = 10,
    repeats         = 3,
    classProbs      = TRUE,
    summaryFunction = twoClassSummary,
    savePredictions = "final"
  )

  xgb_grid <- expand.grid(
    nrounds          = c(100, 200),
    max_depth        = c(3, 5, 7),
    eta              = c(0.05, 0.1),
    gamma            = 0,
    colsample_bytree = 0.8,
    min_child_weight = c(1, 3),
    subsample        = 0.8
  )

  xgb.pair.models[[pair_name]] <- train(
    tmp.dat.train, tmp.clin.train$type,
    method     = "xgbTree",
    trControl  = fitControl,
    tuneGrid   = xgb_grid,
    metric     = "ROC",
    verbose    = TRUE
  )

  save(pairwise.types, rf.pair.summary, xgb.pair.models,
       file = "results/pairwise.RFE.XGB.models.Rdata")
}

stopCluster(cl)
registerDoSEQ()


# =============================================================================
# Part 6: Secondary Prediction (Pairwise Refinement)
# =============================================================================

cat("\n=== Part 6: Secondary Prediction ===\n")

# Split by confidence threshold
xgb.above <- subset(xgb.pred.prob, max.prob > 0.5)
xgb.below <- subset(xgb.pred.prob, max.prob <= 0.5)

cat("High-confidence samples (>0.5):", nrow(xgb.above), "\n")
cat("Low-confidence samples (<=0.5):", nrow(xgb.below), "\n")

# --- High-confidence: refine top-2 ---
above.prob <- xgb.above[, 1:(length(nm) + 1)]

for (pair in unique(xgb.above$top2pred)) {
  pts <- rownames(xgb.above)[xgb.above$top2pred == pair]
  if (length(pts) == 0) next

  top.genes <- predictors(rf.pair.summary[[pair]])
  tmp.test  <- dat.test[pts, top.genes]

  probs <- predict(xgb.pair.models[[pair]], newdata = tmp.test, type = "prob")
  rownames(probs) <- pts
  colnames(probs) <- gsub("\\.Cancer", "", colnames(probs))

  above.prob[pts, colnames(probs)] <- probs
}

pos <- apply(as.matrix(above.prob[, -1]), 1, function(x) {
  colnames(above.prob)[-1][which.max(x)]
})
above.prob$pred.type <- pos

# --- Low-confidence: refine top-3 ---

pair3.pred <- function(triple, pts, dt = dat.test) {
  types <- strsplit(triple, ",")[[1]]
  pairs <- c(
    paste(sort(types[1:2]), collapse = ","),
    paste(sort(types[c(1,3)]), collapse = ","),
    paste(sort(types[2:3]), collapse = ",")
  )

  pair.probs <- list()
  for (j in seq_along(pairs)) {
    topgenes <- predictors(rf.pair.summary[[pairs[j]]])
    tmptest  <- dt[pts, topgenes, drop = FALSE]
    pair.probs[[pairs[j]]] <- predict(xgb.pair.models[[pairs[j]]],
                                       newdata = tmptest, type = "prob")
    rownames(pair.probs[[pairs[j]]]) <- pts
    colnames(pair.probs[[pairs[j]]]) <- gsub("\\.Cancer", "",
                                               colnames(pair.probs[[pairs[j]]]))
  }

  # Average probabilities across the three pairwise models
  avg.prob <- sapply(types, function(t) {
    p <- NULL
    for (j in seq_along(pairs)) {
      if (t %in% colnames(pair.probs[[j]])) {
        p <- cbind(p, pair.probs[[j]][, t])
      }
    }
    if (is.null(p)) return(rep(NA, length(pts)))
    apply(as.matrix(p), 1, mean)
  })

  if (length(pts) == 1) {
    avg.prob <- data.frame(t(avg.prob))
    rownames(avg.prob) <- pts
  } else {
    avg.prob <- as.data.frame(avg.prob)
    rownames(avg.prob) <- pts
  }
  avg.prob
}

below.prob <- xgb.below[, 1:(length(nm) + 1)]

for (triple in unique(xgb.below$top3pred)) {
  pts <- rownames(xgb.below)[xgb.below$top3pred == triple]
  if (length(pts) == 0) next

  tmp <- pair3.pred(triple, pts, dt = dat.test)
  below.prob[pts, colnames(tmp)] <- tmp
}

pos <- apply(as.matrix(below.prob[, -1]), 1, function(x) {
  colnames(below.prob)[-1][which.max(x)]
})
below.prob$pred.type <- pos

# --- Combine and evaluate ---
xgb.pair.pred <- rbind(above.prob, below.prob)

final_acc <- mean(xgb.pair.pred$pred.type == xgb.pair.pred$cancer.type, na.rm = TRUE)
cat("\nFinal accuracy after pairwise refinement:", round(final_acc, 4), "\n")

# Accuracy by confidence bin
xgb.pair.pred$max.prob <- apply(as.matrix(xgb.pair.pred[, 2:(length(nm) + 1)]), 1, max)

xgb.pair.pred %>%
  mutate(prob_bin = cut(max.prob, breaks = c(0, 0.5, 0.6, 0.7, 0.8, 0.85, 0.9, 0.95, 1))) %>%
  group_by(prob_bin) %>%
  summarize(
    correct = sum(cancer.type == pred.type, na.rm = TRUE),
    total   = n(),
    prop    = mean(cancer.type == pred.type, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  print(n = Inf)

# Per-cancer accuracy
xgb.pair.pred %>%
  group_by(cancer.type) %>%
  summarize(
    correct  = sum(cancer.type == pred.type, na.rm = TRUE),
    total    = n(),
    accuracy = mean(cancer.type == pred.type, na.rm = TRUE),
    .groups  = "drop"
  ) %>%
  print(n = Inf)

# Save final predictions
save(xgb.pair.pred, xgb.pred.prob, above.prob, below.prob,
     file = "results/FINAL.XGB.model.prediction.testset.Rdata")

cat("\n✓ Model testing complete. Results saved to results/FINAL.XGB.model.prediction.testset.Rdata\n")
