# =============================================================================
# utils.R
# =============================================================================
# Helper functions for the miRNA cancer classifier pipeline.
# =============================================================================

# -----------------------------------------------------------------------------
#' Calculate performance metrics from a confusion matrix
#'
#' @param actual   Vector of true labels
#' @param predicted Vector of predicted labels
#' @return A data frame with accuracy, sensitivity, specificity, PPV, NPV
# -----------------------------------------------------------------------------
calc_metrics <- function(actual, predicted) {
  cm <- table(Predicted = predicted, Actual = actual)

  accuracy <- sum(diag(cm)) / sum(cm)

  # Per-class metrics
  classes <- colnames(cm)
  metrics <- data.frame(
    class      = classes,
    sensitivity = NA,
    specificity = NA,
    PPV         = NA,
    NPV         = NA
  )

  for (cls in classes) {
    tp <- cm[cls, cls]
    fp <- sum(cm[cls, ]) - tp
    fn <- sum(cm[, cls]) - tp
    tn <- sum(cm) - tp - fp - fn

    metrics$sensitivity[metrics$class == cls] <- tp / (tp + fn)
    metrics$specificity[metrics$class == cls] <- tn / (tn + fp)
    metrics$PPV[metrics$class == cls]         <- tp / (tp + fp)
    metrics$NPV[metrics$class == cls]         <- tn / (tn + fn)
  }

  list(confusion_matrix = cm, overall_accuracy = accuracy, per_class = metrics)
}

# -----------------------------------------------------------------------------
#' Plot ROC curves for multiple models
#'
#' @param pred_list  List of prediction objects (from ROCR::prediction)
#' @param model_names Character vector of model names
#' @param title      Plot title
# -----------------------------------------------------------------------------
plot_multi_roc <- function(pred_list, model_names, title = "ROC Curves") {
  colors <- c("red", "blue", "green", "orange", "purple", "brown")

  plot(0, 0, type = "n", xlim = c(0, 1), ylim = c(0, 1),
       xlab = "False Positive Rate", ylab = "True Positive Rate",
       main = title)
  abline(0, 1, lty = 2, col = "gray")

  for (i in seq_along(pred_list)) {
    perf <- performance(pred_list[[i]], "tpr", "fpr")
    auc  <- performance(pred_list[[i]], "auc")@y.values[[1]]
    plot(perf, col = colors[i], add = TRUE, lwd = 2)
  }

  legend("bottomright", legend = paste0(model_names, " (AUC=",
          sapply(pred_list, function(p) round(performance(p, "auc")@y.values[[1]], 3)), ")"),
         col = colors[seq_along(pred_list)], lwd = 2, cex = 0.8)
}

# -----------------------------------------------------------------------------
#' Create a 3D PCA plot using plotly
#'
#' @param expr_data  Expression matrix (samples x features)
#' @param groups     Factor of group labels
#' @param highlight  Character vector of groups to highlight (others = "Others")
#' @param colors     Named vector of colors for each group
# -----------------------------------------------------------------------------
plot_pca_3d <- function(expr_data, groups, highlight = NULL,
                        colors = c("red", "blue", "green", "orange", "#FFFFFF")) {
  library(plotly)

  pca <- prcomp(expr_data, scale. = TRUE)
  pca_df <- as.data.frame(pca$x[, 1:3])
  colnames(pca_df) <- c("PC1", "PC2", "PC3")

  var_exp <- (pca$sdev^2 / sum(pca$sdev^2)) * 100

  if (!is.null(highlight)) {
    pca_df$Group <- as.factor(ifelse(
      groups %in% highlight,
      as.character(groups),
      "Others"
    ))
  } else {
    pca_df$Group <- groups
  }

  plot_ly(
    data   = pca_df,
    x      = ~PC1, y = ~PC2, z = ~PC3,
    color  = ~Group,
    colors = colors,
    type   = "scatter3d",
    mode   = "markers",
    marker = list(size = 3, opacity = 0.9)
  ) %>%
    layout(
      scene = list(
        xaxis = list(title = paste0("PC1 (", round(var_exp[1], 1), "%)")),
        yaxis = list(title = paste0("PC2 (", round(var_exp[2], 1), "%)")),
        zaxis = list(title = paste0("PC3 (", round(var_exp[3], 1), "%)"))
      ),
      legend = list(
        title = list(text = "Group"),
        font  = list(size = 14)
      )
    )
}

# -----------------------------------------------------------------------------
#' Summarize model training results from caret train objects
#'
#' @param model_list Named list of caret train objects
#' @return Data frame with best hyperparameters and performance per model
# -----------------------------------------------------------------------------
summarize_models <- function(model_list) {
  do.call(rbind, lapply(names(model_list), function(name) {
    m <- model_list[[name]]
    data.frame(
      model      = name,
      bestTune   = paste(names(m$bestTune), m$bestTune, collapse = ", "),
      bestROC    = max(m$results$ROC, na.rm = TRUE),
      bestSens   = m$results$Sens[which.max(m$results$ROC)],
      bestSpec   = m$results$Spec[which.max(m$results$ROC)],
      stringsAsFactors = FALSE
    )
  }))
}
