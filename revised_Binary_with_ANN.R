# Revised benchmark. Original preserved in benchmark_support/revised_Binary_with_ANN.original.R
# Run from this project folder: Rscript revised_Binary_with_ANN.R
# minority augmentation, nested 5-fold CV, metrics, feature importance and model benchmarking.

library(readxl)
library(dplyr)
library(ggplot2)
library(corrplot)
library(e1071)        # For SVM
library(nnet)         
library(class)        # For KNN
library(randomForest) 
library(xgboost)      
library(pROC)         # For ROC curves
library(tidyr)
library(gridExtra)
library(MASS)         # For multivariate normal
library(rpart)        # For Decision Trees
library(rpart.plot)   # For Decision Tree plots
library(naivebayes)   
library(openxlsx)     
library(reshape2)     # For data reshaping
library(scales)       # For scaling in plots
library(ggpubr)       # For plots
library(viridis)      # For color scales


if (!requireNamespace("rstanarm", quietly = TRUE)) {
  stop(
    "Package 'rstanarm' is required for bayesian_logistic and robust_bayesian. ",
    "Install it before running this analysis."
  )
}
library(rstanarm)
bayesian_available <- TRUE
stan_cores <- parallel::detectCores(logical = FALSE)
if (!is.finite(stan_cores) || stan_cores < 1) stan_cores <- 1L
stan_cores <- 1L
cat("rstanarm loaded: Bayesian models will be fitted.\n")

# Settings 
set.seed(123)  
input_excel <- "MERGED_DATA.xlsx"
needed_cols <- c("Age", "TAC(mM)", "Disease")

# Augmentation: within each training split, only the minority class is augmented until it matches the majority class.

# ML methods 
ml_models_to_run <- c("logistic_baseline", "svm_linear", "svm_radial", "svm_poly",
                      "ann", "knn", "random_forest", "xgboost",
                      "decision_tree", "naive_bayes", "lda", "qda")


bayesian_models_to_run <- c("bayesian_logistic", "robust_bayesian")

all_models_to_run <- c(
  "ann", "qda", "svm_radial", "naive_bayes", "xgboost",
  "decision_tree", "random_forest", "knn", "lda", "robust_bayesian",
  "logistic_baseline", "bayesian_logistic", "svm_linear", "svm_poly"
)

# Output folders
#if(!dir.exists("plots")) dir.create("plots")
#if(!dir.exists("ROC_plots")) dir.create("ROC_plots")
#if(!dir.exists("feature_importance_plots")) dir.create("feature_importance_plots")
#if(!dir.exists("model_comparison")) dir.create("model_comparison")
#if(!dir.exists("bayesian_diagnostics")) dir.create("bayesian_diagnostics")
if(!dir.exists("excel_output")) dir.create("excel_output")
if(!dir.exists("visual_analysis")) dir.create("visual_analysis")

# manual MCC
mcc_manual <- function(y_pred, y_true){
  y_pred_num <- as.numeric(as.character(y_pred) == "Patient")
  y_true_num <- as.numeric(as.character(y_true) == "Patient")
  TP <- sum(y_pred_num == 1 & y_true_num == 1)
  TN <- sum(y_pred_num == 0 & y_true_num == 0)
  FP <- sum(y_pred_num == 1 & y_true_num == 0)
  FN <- sum(y_pred_num == 0 & y_true_num == 1)
  num <- (TP * TN - FP * FN)
  denom <- sqrt((TP + FP) * (TP + FN) * (TN + FP) * (TN + FN))
  if(denom == 0) return(NA)
  num / denom
}

# Threshold optimization by maximizing MCC on real validation observations.

compute_metrics <- function(probs, y_true, thresholds = NULL){
  probs <- as.numeric(probs)
  y_true <- factor(y_true, levels = c("Control", "Patient"))
  if(length(probs) != length(y_true)) stop("probs and y_true lengths differ")
  if (any(!is.finite(probs))) stop("Non-finite probabilities supplied to threshold selection")
  if (is.null(thresholds)) {
    unique_probs <- sort(unique(probs))
    if (length(unique_probs) > 1) {
      thresholds <- (unique_probs[-1] + unique_probs[-length(unique_probs)]) / 2
      thresholds <- sort(unique(c(0.5, thresholds)))
    } else {
      thresholds <- 0.5
    }
  }
  
  threshold_scores <- lapply(thresholds, function(t){
    pred <- factor(ifelse(probs > t, "Patient", "Control"),
                   levels = c("Control", "Patient"))
    TP <- sum(pred == "Patient" & y_true == "Patient", na.rm = TRUE)
    TN <- sum(pred == "Control" & y_true == "Control", na.rm = TRUE)
    FP <- sum(pred == "Patient" & y_true == "Control", na.rm = TRUE)
    FN <- sum(pred == "Control" & y_true == "Patient", na.rm = TRUE)
    sens <- if ((TP + FN) > 0) TP / (TP + FN) else 0
    spec <- if ((TN + FP) > 0) TN / (TN + FP) else 0
    mcc_value <- mcc_manual(pred, y_true)
   
    if (!is.finite(mcc_value) || length(unique(pred)) < 2) mcc_value <- -Inf
    c(MCC = mcc_value, Balanced_Accuracy = (sens + spec) / 2)
  })
  score_matrix <- do.call(rbind, threshold_scores)
  best_mcc <- max(score_matrix[, "MCC"], na.rm = TRUE)
  if (!is.finite(best_mcc)) {
    best_t <- 0.5
  } else {
    candidates <- which(score_matrix[, "MCC"] == best_mcc)
    best_balanced <- max(score_matrix[candidates, "Balanced_Accuracy"])
    candidates <- candidates[
      score_matrix[candidates, "Balanced_Accuracy"] == best_balanced
    ]
    
    best_t <- thresholds[candidates[which.min(abs(thresholds[candidates] - 0.5))]]
  }
  pred_best <- factor(ifelse(probs > best_t, "Patient", "Control"),
                      levels = c("Control", "Patient"))
  
  TP <- sum(pred_best == "Patient" & y_true == "Patient", na.rm = TRUE)
  TN <- sum(pred_best == "Control" & y_true == "Control", na.rm = TRUE)
  FP <- sum(pred_best == "Patient" & y_true == "Control", na.rm = TRUE)
  FN <- sum(pred_best == "Control" & y_true == "Patient", na.rm = TRUE)
  
  sens <- if((TP + FN) > 0) TP / (TP + FN) else NA
  spec <- if((TN + FP) > 0) TN / (TN + FP) else NA
  accuracy <- (TP + TN) / (TP + TN + FP + FN)
  f1_score <- 2 * TP / (2 * TP + FP + FN)
  mcc  <- mcc_manual(pred_best, y_true)
  
  # calculate AUC
  roc_obj <- tryCatch({
    pROC::roc(y_true, probs, levels = c("Control", "Patient"), direction = "<", quiet = TRUE)
  }, error = function(e) NULL)
  auc_value <- if(!is.null(roc_obj)) as.numeric(pROC::auc(roc_obj)) else NA
  
  list(threshold = best_t, TP = TP, TN = TN, FP = FP, FN = FN,
       Sensitivity = sens, Specificity = spec, Accuracy = accuracy,
       F1_Score = f1_score, MCC = mcc, AUC = auc_value,
       pred_table = table(pred_best, y_true))
}

# scale data based on training set
scale_data <- function(train_data, test_data) {
  train_data <- as.data.frame(lapply(train_data, as.numeric))
  test_data <- as.data.frame(lapply(test_data, as.numeric))
  train_matrix <- data.matrix(train_data)
  test_matrix <- data.matrix(test_data)
  colnames(train_matrix) <- colnames(train_data)
  colnames(test_matrix) <- colnames(test_data)
  if (any(!is.finite(train_matrix)) || any(!is.finite(test_matrix))) {
    stop("Non-finite predictor values detected before scaling.")
  }
  train_means <- colMeans(train_matrix)
  train_sds <- apply(train_matrix, 2, sd)
  
  # handle zero variance columns
  train_sds[train_sds == 0] <- 1
  
  # scale training data
  train_scaled <- as.data.frame(scale(train_matrix, center = train_means, scale = train_sds))
  
  # scale test data using training statistics
  test_scaled <- as.data.frame(scale(test_matrix, center = train_means, scale = train_sds))
  colnames(test_scaled) <- colnames(train_scaled)
  
  return(list(train = train_scaled, test = test_scaled))
}

# Hyperparameter tuning helper function using nested CV
tune_hyperparameters <- function(x_train, y_train, param_grid, train_func, metric = "auc", n_folds = 5) {
  # Create inner CV folds for hyperparameter tuning
  inner_folds <- make_stratified_folds(
    factor(y_train, levels = c("Control", "Patient")),
    k = n_folds, seed = 123
  )
  
  best_score <- -Inf
  best_params <- NULL
  
  # Try each parameter combination
  for (i in 1:nrow(param_grid)) {
    params <- param_grid[i, , drop = FALSE]
    scores <- numeric(n_folds)
    valid_scores <- 0
    
    # Evaluate on inner CV folds
    for (fold in 1:n_folds) {
      inner_train_idx <- which(inner_folds != fold)
      inner_val_idx <- which(inner_folds == fold)
      
      if (length(inner_train_idx) < 2 || length(inner_val_idx) < 1) {
        scores[fold] <- -Inf
        next
      }
      
      x_inner_train <- x_train[inner_train_idx, , drop = FALSE]
      y_inner_train <- y_train[inner_train_idx]
      x_inner_val <- x_train[inner_val_idx, , drop = FALSE]
      y_inner_val <- y_train[inner_val_idx]
      
      tryCatch({
        result <- train_func(x_inner_train, y_inner_train, x_inner_val, params)
        if (is.null(result) || is.null(result$model) || is.null(result$probs) ||
            length(result$probs) != length(y_inner_val) ||
            any(!is.finite(result$probs))) {
          scores[fold] <- -Inf
        } else {
          metrics <- compute_metrics(result$probs, y_inner_val)
          
          if (metric == "mcc") {
            scores[fold] <- ifelse(is.na(metrics$MCC), -Inf, metrics$MCC)
          } else if (metric == "auc") {
            scores[fold] <- ifelse(is.na(metrics$AUC), -Inf, metrics$AUC)
          } else if (metric == "f1") {
            scores[fold] <- ifelse(is.na(metrics$F1_Score), -Inf, metrics$F1_Score)
          } else {
            scores[fold] <- ifelse(is.na(metrics$Accuracy), -Inf, metrics$Accuracy)
          }
          if (scores[fold] > -Inf) valid_scores <- valid_scores + 1
        }
      }, error = function(e) {
        scores[fold] <<- -Inf
      })
    }
    
    # Only consider parameter sets with at least some valid scores
    if (valid_scores > 0) {
      avg_score <- mean(scores[scores > -Inf], na.rm = TRUE)
      if (is.na(avg_score)) avg_score <- -Inf
    } else {
      avg_score <- -Inf
    }
    
    if (avg_score > best_score) {
      best_score <- avg_score
      best_params <- params
    }
  }
  
  # If no valid parameters found, return NULL (caller should use defaults)
  if (is.null(best_params) || best_score == -Inf) {
    return(NULL)
  }
  
  return(best_params)
}

# Load and prepare data 

df_raw <- readxl::read_excel(input_excel)
stopifnot(all(needed_cols %in% names(df_raw)))
valid_labels <- c("control", "aml", "hodgkin", "mds", "non hodgkin")
labels <- tolower(trimws(as.character(df_raw$Disease)))
if(anyNA(labels) || any(!labels %in% valid_labels)) stop("Missing or unexpected Disease label")
if(any(!is.finite(as.numeric(df_raw$Age))) || any(!is.finite(as.numeric(df_raw$`TAC(mM)`))))
  stop("Missing or nonnumeric predictors require an explicit cleaning decision")
for(id_col in intersect(c("REG_No", "Full_Name"),names(df_raw))) {
  ids <- trimws(as.character(df_raw[[id_col]]))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if(anyDuplicated(ids)) stop("Repeated participant identifiers: use grouped CV")
}

df <- df_raw %>%
  dplyr::select(dplyr::all_of(needed_cols)) %>%
  dplyr::rename(TAC_mM = `TAC(mM)`) %>%
  dplyr::mutate(
    Disease = tolower(trimws(as.character(Disease))),
    Disease_bin = factor(
      ifelse(Disease == "control", "Control", "Patient"),
      levels = c("Control", "Patient")
    ),
    Age = as.numeric(Age),
    TAC_mM = as.numeric(TAC_mM)
  ) %>%
  tidyr::drop_na(Age, TAC_mM, Disease_bin)

# disease distribution for verification
cat("\n DISEASE DISTRIBUTION \n")
print(table(df$Disease))
cat("\nBinary classification distribution:\n")
print(table(df$Disease_bin))
cat("\nTotal rows:", nrow(df), "\n")

# Stratified folds are assigned to original observations before augmentation.
predictors <- c("Age", "TAC_mM")
x_all <- as.data.frame(df[, predictors])
colnames(x_all) <- predictors
y_all <- df$Disease_bin

make_stratified_folds <- function(y, k = 5, seed = 123) {
  set.seed(seed)
  out <- integer(length(y))
  for (lev in levels(y)) {
    idx <- sample(which(y == lev))
    out[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  out
}

r_invwishart <- function(df_wishart, scale_matrix) {
  solve(stats::rWishart(1, df = df_wishart,
                        Sigma = solve(scale_matrix))[, , 1])
}

# Normal-Inverse-Wishart posterior-predictive augmentation. 
# Parameters are estimated only from the minority cases in the current training split.
augment_minority_bayesian <- function(x_train_real, y_train_real, seed) {
  y_train_real <- factor(y_train_real, levels = c("Control", "Patient"))
  counts <- table(y_train_real)
  minority_class <- names(which.min(counts))
  n_generate <- as.integer(max(counts) - min(counts))
  if (n_generate <= 0) {
    return(list(x = x_train_real, y = y_train_real,
                synthetic = data.frame(), n_generated = 0L,
                minority_class = minority_class))
  }
  
  minority_x <- as.matrix(x_train_real[y_train_real == minority_class, predictors,
                                       drop = FALSE])
  n <- nrow(minority_x); p <- ncol(minority_x)
  x_bar <- colMeans(minority_x)
  sample_cov <- stats::cov(minority_x) + diag(1e-8, p)
  kappa0 <- 0.01
  nu0 <- p + 2
  mu0 <- x_bar
  lambda0 <- diag(pmax(diag(sample_cov), 1e-6), p)
  kappa_n <- kappa0 + n
  nu_n <- nu0 + n
  mu_n <- (kappa0 * mu0 + n * x_bar) / kappa_n
  centered <- sweep(minority_x, 2, x_bar, "-")
  lambda_n <- lambda0 + crossprod(centered) +
    (kappa0 * n / kappa_n) * tcrossprod(x_bar - mu0)
  
  set.seed(seed)
  draws <- matrix(NA_real_, nrow = n_generate, ncol = p,
                  dimnames = list(NULL, predictors))
  for (i in seq_len(n_generate)) {
    sigma_draw <- r_invwishart(nu_n, lambda_n)
    mu_draw <- MASS::mvrnorm(1, mu = mu_n, Sigma = sigma_draw / kappa_n)
    draws[i, ] <- MASS::mvrnorm(1, mu = mu_draw, Sigma = sigma_draw)
  }
  
  for (j in seq_along(predictors)) {
    lower <- min(x_train_real[[predictors[j]]], na.rm = TRUE)
    upper <- max(x_train_real[[predictors[j]]], na.rm = TRUE)
    draws[, j] <- pmin(pmax(draws[, j], lower), upper)
  }
  # Age is recorded in completed years.
  draws[, "Age"] <- round(draws[, "Age"])
  synthetic <- as.data.frame(draws)
  synthetic$Disease_bin <- factor(minority_class,
                                  levels = c("Control", "Patient"))
  list(
    x = dplyr::bind_rows(x_train_real, synthetic[, predictors]),
    y = factor(c(as.character(y_train_real), rep(minority_class, n_generate)),
               levels = c("Control", "Patient")),
    synthetic = synthetic,
    n_generated = n_generate,
    minority_class = minority_class
  )
}

# Create common stratified 5 folds from real observations only.
n_samples <- nrow(df)
folds <- make_stratified_folds(y_all, k = 5, seed = 123)

# Save the folds for reproducibility
fold_data <- data.frame(Index = 1:n_samples, 
                        Fold = folds,
                        Disease_bin = y_all,
                        Age = x_all$Age,
                        TAC_mM = x_all$TAC_mM)
write.csv(fold_data, "common_cv_folds.csv", row.names = FALSE)

cat("\n FOLD DISTRIBUTION \n")
print(table(folds))
cat("\nFold distribution by class:\n")
for(f in 1:5) {
  cat("  Fold", f, ": ")
  fold_classes <- table(y_all[folds == f])
  cat("Control =", fold_classes["Control"], ", Patient =", fold_classes["Patient"], "\n")
}

# Define model training and prediction functions 

#  ML model functions
train_logistic_baseline <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    train_df <- data.frame(x_train, Disease_bin = y_train)
    test_df <- data.frame(x_test)
    colnames(train_df) <- c(predictors, "Disease_bin")
    colnames(test_df) <- predictors
    fit <- stats::glm(Disease_bin ~ Age + TAC_mM, data = train_df,
                      family = stats::binomial())
    probs <- stats::predict(fit, newdata = test_df, type = "response")
    return(list(probs = as.numeric(probs), model = fit))
  }, error = function(e) {
    cat("Error in logistic baseline:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_svm_linear <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      c_values <- c(0.1, 1, 10, 100)
      param_grid <- expand.grid(C = c_values)
      
      train_func <- function(x, y, x_val, p) {
        inner_scaled <- scale_data(as.data.frame(x), as.data.frame(x_val))
        svm_model <- e1071::svm(x = inner_scaled$train, y = y, type = "C-classification",
                                kernel = "linear", cost = p$C, 
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = inner_scaled$test, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(x_train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "linear", cost = best_params$C,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model, params = best_params))
  }, error = function(e) {
    cat("Error in SVM linear:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_svm_radial <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      c_values <- c(0.1, 1, 10, 100)
      gamma_values <- c(0.001, 0.01, 0.1, 1)
      param_grid <- expand.grid(C = c_values, gamma = gamma_values)
      
      train_func <- function(x, y, x_val, p) {
        inner_scaled <- scale_data(as.data.frame(x), as.data.frame(x_val))
        svm_model <- e1071::svm(x = inner_scaled$train, y = y, type = "C-classification",
                                kernel = "radial", cost = p$C, gamma = p$gamma,
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = inner_scaled$test, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(x_train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1, gamma = 0.1)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "radial", cost = best_params$C, gamma = best_params$gamma,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model, params = best_params))
  }, error = function(e) {
    cat("Error in SVM radial:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_svm_poly <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      c_values <- c(0.1, 1, 10)
      degree_values <- c(2, 3, 4)
      param_grid <- expand.grid(C = c_values, degree = degree_values)
      
      train_func <- function(x, y, x_val, p) {
        inner_scaled <- scale_data(as.data.frame(x), as.data.frame(x_val))
        svm_model <- e1071::svm(x = inner_scaled$train, y = y, type = "C-classification",
                                kernel = "polynomial", cost = p$C, degree = p$degree,
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = inner_scaled$test, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(x_train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1, degree = 3)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "polynomial", cost = best_params$C, degree = best_params$degree,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model, params = best_params))
  }, error = function(e) {
    cat("Error in SVM polynomial:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_knn <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    if (is.null(params)) {
      train_folds <- make_stratified_folds(y_train, 5, seed = 123)
      k_values <- seq(3, 27, by = 2)
      accuracies <- numeric(length(k_values))
      for (i in seq_along(k_values)) {
        k <- k_values[i]
        fold_acc <- numeric(5)
        for (fold in 1:5) {
          train_idx <- which(train_folds != fold)
          val_idx <- which(train_folds == fold)
          inner_scaled <- scale_data(
            x_train[train_idx, , drop = FALSE],
            x_train[val_idx, , drop = FALSE]
          )
          pred <- class::knn(train = inner_scaled$train,
                             test = inner_scaled$test,
                             cl = y_train[train_idx], k = k, prob = TRUE)
          truth <- factor(y_train[val_idx], levels = c("Control", "Patient"))
          pred <- factor(pred, levels = c("Control", "Patient"))
          sensitivity <- mean(pred[truth == "Patient"] == "Patient")
          specificity <- mean(pred[truth == "Control"] == "Control")
          fold_acc[fold] <- mean(c(sensitivity, specificity), na.rm = TRUE)
        }
        accuracies[i] <- mean(fold_acc)
      }
      best_k <- k_values[which.max(accuracies)]
    } else {
      best_k <- params$k
    }
    knn_pred <- class::knn(train = scaled$train, test = scaled$test,
                           cl = y_train, k = best_k, prob = TRUE)
    prob_attr <- attr(knn_pred, "prob")
    probs <- ifelse(knn_pred == "Patient", prob_attr, 1 - prob_attr)
    
    return(list(probs = probs, model = list(k = best_k, train_data = scaled$train,
                                            train_labels = y_train),
                params = list(k = best_k)))
  }, error = function(e) {
    cat("Error in KNN:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_random_forest <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    x_train_df <- as.data.frame(x_train); x_test_df <- as.data.frame(x_test)
    colnames(x_train_df) <- predictors; colnames(x_test_df) <- predictors
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      mtry_values <- unique(c(1, floor(sqrt(ncol(x_train_df))), ncol(x_train_df)))
      nodesize_values <- c(1, 5, 10)
      param_grid <- expand.grid(mtry = mtry_values, nodesize = nodesize_values)
      
      train_func <- function(x, y, x_val, p) {
        x_df <- as.data.frame(x); x_val_df <- as.data.frame(x_val)
        colnames(x_df) <- predictors; colnames(x_val_df) <- predictors
        rf_model <- randomForest::randomForest(x = x_df, y = y, ntree = 300,
                                               importance = FALSE, mtry = p$mtry, nodesize = p$nodesize)
        probs <- predict(rf_model, newdata = x_val_df, type = "prob")[, "Patient"]
        return(list(probs = probs, model = rf_model))
      }
      
      best_params <- tune_hyperparameters(x_train_df, y_train, param_grid, train_func)
      if (is.null(best_params)) {
        best_params <- data.frame(mtry = floor(sqrt(ncol(x_train_df))), nodesize = 5)
      }
    } else {
      best_params <- params
    }
    
    rf_model <- randomForest::randomForest(x = x_train_df, y = y_train, ntree = 600,
                                           importance = TRUE, 
                                           mtry = best_params$mtry, 
                                           nodesize = best_params$nodesize)
    probs <- predict(rf_model, newdata = x_test_df, type = "prob")[, "Patient"]
    return(list(probs = probs, model = rf_model, params = best_params))
  }, error = function(e) {
    cat("Error in random forest:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_xgboost <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    y_train_num <- as.numeric(y_train == "Patient")
    x_train_mat <- as.matrix(x_train); x_test_mat <- as.matrix(x_test)
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      max_depth_values <- c(2, 3, 4, 5)
      eta_values <- c(0.01, 0.1, 0.3)
      subsample_values <- c(0.6, 0.8, 1.0)
      nrounds_values <- c(50, 100, 200)
      param_grid <- expand.grid(max_depth = max_depth_values, eta = eta_values, 
                                subsample = subsample_values,
                                nrounds = nrounds_values)
      
      train_func <- function(x, y, x_val, p) {
        y_num <- as.numeric(y == "Patient")
        x_mat <- as.matrix(x); x_val_mat <- as.matrix(x_val)
        dtrain <- xgboost::xgb.DMatrix(data = x_mat, label = y_num)
        dval <- xgboost::xgb.DMatrix(data = x_val_mat)
        params_inner <- list(objective = "binary:logistic", eval_metric = "logloss",
                             max_depth = p$max_depth, eta = p$eta, subsample = p$subsample,
                             colsample_bytree = 1.0, min_child_weight = 3, nthread = 1)
        xgb_model <- xgboost::xgb.train(params = params_inner, data = dtrain, 
                                        nrounds = p$nrounds, verbose = 0)
        probs <- predict(xgb_model, dval)
        return(list(probs = probs, model = xgb_model))
      }
      
      best_params <- tune_hyperparameters(x_train_mat, y_train, param_grid, train_func)
      if (is.null(best_params)) {
        best_params <- data.frame(max_depth = 3, eta = 0.01,
                                  subsample = 0.8, nrounds = 100)
      }
    } else {
      best_params <- params
    }
    
    dtrain <- xgboost::xgb.DMatrix(data = x_train_mat, label = y_train_num)
    dtest <- xgboost::xgb.DMatrix(data = x_test_mat)
    params <- list(objective = "binary:logistic", eval_metric = "logloss",
                   max_depth = best_params$max_depth, eta = best_params$eta, 
                   subsample = best_params$subsample,
                   colsample_bytree = 1.0, min_child_weight = 3, nthread = 1)
    final_nrounds <- if (!is.null(best_params$nrounds)) best_params$nrounds else 100
    xgb_model <- xgboost::xgb.train(params = params, data = dtrain,
                                    nrounds = final_nrounds, verbose = 0)
    probs <- predict(xgb_model, dtest)
    return(list(probs = probs, model = xgb_model, params = best_params))
  }, error = function(e) {
    cat("Error in XGBoost:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}


train_decision_tree <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    train_data <- data.frame(x_train, Disease_bin = y_train)
    colnames(train_data) <- c(predictors, "Disease_bin")
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      cp_values <- c(0.001, 0.01, 0.1)
      minsplit_values <- c(5, 10, 20)
      maxdepth_values <- c(5, 10, 15)
      param_grid <- expand.grid(cp = cp_values, minsplit = minsplit_values, 
                                maxdepth = maxdepth_values)
      
      train_func <- function(x, y, x_val, p) {
        train_df <- data.frame(x, Disease_bin = y)
        colnames(train_df) <- c(predictors, "Disease_bin")
        test_df <- data.frame(x_val)
        colnames(test_df) <- predictors
        tree_model <- rpart::rpart(Disease_bin ~ ., data = train_df, method = "class",
                                   control = rpart::rpart.control(cp = p$cp, 
                                                                  minsplit = p$minsplit,
                                                                  maxdepth = p$maxdepth))
        probs <- predict(tree_model, newdata = test_df, type = "prob")[, "Patient"]
        return(list(probs = probs, model = tree_model))
      }
      
      best_params <- tune_hyperparameters(x_train, y_train, param_grid, train_func)
      if (is.null(best_params)) {
        best_params <- data.frame(cp = 0.01, minsplit = 5, maxdepth = 10)
      }
    } else {
      best_params <- params
    }
    
    tree_model <- rpart::rpart(Disease_bin ~ ., data = train_data, method = "class",
                               control = rpart::rpart.control(cp = best_params$cp, 
                                                              minsplit = best_params$minsplit,
                                                              maxdepth = best_params$maxdepth))
    test_data <- data.frame(x_test); colnames(test_data) <- predictors
    probs <- predict(tree_model, newdata = test_data, type = "prob")[, "Patient"]
    return(list(probs = probs, model = tree_model, params = best_params))
  }, error = function(e) {
    cat("Error in decision tree:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_naive_bayes <- function(x_train, y_train, x_test) {
  tryCatch({
    x_train_df <- as.data.frame(x_train); x_test_df <- as.data.frame(x_test)
    colnames(x_train_df) <- predictors; colnames(x_test_df) <- predictors
    nb_model <- naivebayes::naive_bayes(x = x_train_df, y = y_train, usekernel = TRUE)
    probs <- predict(nb_model, newdata = x_test_df, type = "prob")[, "Patient"]
    return(list(probs = probs, model = nb_model))
  }, error = function(e) {
    cat("Error in naive bayes:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_lda <- function(x_train, y_train, x_test) {
  tryCatch({
    train_data <- data.frame(x_train, Disease_bin = y_train)
    colnames(train_data) <- c(predictors, "Disease_bin")
    lda_model <- MASS::lda(Disease_bin ~ ., data = train_data)
    test_data <- data.frame(x_test); colnames(test_data) <- predictors
    pred <- predict(lda_model, newdata = test_data)
    probs <- pred$posterior[, "Patient"]
    return(list(probs = probs, model = lda_model))
  }, error = function(e) {
    cat("Error in LDA:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_qda <- function(x_train, y_train, x_test) {
  tryCatch({
    train_data <- data.frame(x_train, Disease_bin = y_train)
    colnames(train_data) <- c(predictors, "Disease_bin")
    qda_model <- MASS::qda(Disease_bin ~ ., data = train_data)
    test_data <- data.frame(x_test); colnames(test_data) <- predictors
    pred <- predict(qda_model, newdata = test_data)
    probs <- pred$posterior[, "Patient"]
    return(list(probs = probs, model = qda_model))
  }, error = function(e) {
    cat("Error in QDA:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

#bayesian

validate_stan_fit <- function(fit, model_name) {
  diagnostics <- as.matrix(summary(fit))
  if ("Rhat" %in% colnames(diagnostics)) {
    bad_rhat <- diagnostics[, "Rhat"]
    bad_rhat <- bad_rhat[is.finite(bad_rhat)]
    if (length(bad_rhat) > 0 && any(bad_rhat > 1.05)) {
      stop(model_name, " failed convergence check: Rhat > 1.05")
    }
  }
  if ("n_eff" %in% colnames(diagnostics)) {
    low_neff <- diagnostics[, "n_eff"]
    low_neff <- low_neff[is.finite(low_neff)]
    if (length(low_neff) > 0 && any(low_neff < 100)) {
      stop(model_name, " failed sampling check: effective sample size < 100")
    }
  }
  invisible(TRUE)
}

if (bayesian_available) {
  train_bayesian_logistic <- function(x_train, y_train, x_test, groups_train = NULL) {
    tryCatch({
      train_data <- data.frame(x_train, Disease_bin = y_train)
      test_data <- data.frame(x_test)
      colnames(train_data) <- c(predictors, "Disease_bin")
      colnames(test_data) <- predictors
      
      train_data$Disease_num <- as.numeric(train_data$Disease_bin == "Patient")
      
      # Scale predictors
      train_scaled <- train_data
      test_scaled <- test_data
      
      for (pred in predictors) {
        mean_pred <- mean(train_data[[pred]])
        sd_pred <- sd(train_data[[pred]])
        if (sd_pred > 0) {
          train_scaled[[pred]] <- (train_data[[pred]] - mean_pred) / sd_pred
          test_scaled[[pred]] <- (test_data[[pred]] - mean_pred) / sd_pred
        }
      }
      
      cat(" Fitting Bayesian Logistic Regression...")
      bayes_model <- rstanarm::stan_glm(
        Disease_num ~ Age + TAC_mM,
        data = train_scaled,
        family = binomial(link = "logit"),
        prior = rstanarm::normal(location = 0, scale = 2.5, autoscale = TRUE),
        prior_intercept = rstanarm::normal(location = 0, scale = 2.5, autoscale = TRUE),
        chains = 4,
        iter = 2000,
        warmup = 1000,
        seed = 123,
        refresh = 0,
        adapt_delta = 0.98,
        cores = stan_cores
      )
      validate_stan_fit(bayes_model, "bayesian_logistic")
      cat(" Done.\n")
      
      probs <- rstanarm::posterior_epred(bayes_model, newdata = test_scaled, seed = 123)
      probs <- colMeans(probs)
      
      return(list(probs = probs, model = bayes_model))
    }, error = function(e) {
      cat("Error in Bayesian Logistic Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
  
  train_robust_bayesian <- function(x_train, y_train, x_test, groups_train = NULL) {
    tryCatch({
      train_data <- data.frame(x_train, Disease_bin = y_train)
      test_data <- data.frame(x_test)
      colnames(train_data) <- c(predictors, "Disease_bin")
      colnames(test_data) <- predictors
      
      train_data$Disease_num <- as.numeric(train_data$Disease_bin == "Patient")
      
      # scale predictors
      train_scaled <- train_data
      test_scaled <- test_data
      
      for (pred in predictors) {
        mean_pred <- mean(train_data[[pred]])
        sd_pred <- sd(train_data[[pred]])
        if (sd_pred > 0) {
          train_scaled[[pred]] <- (train_data[[pred]] - mean_pred) / sd_pred
          test_scaled[[pred]] <- (test_data[[pred]] - mean_pred) / sd_pred
        }
      }
      
      cat(" Fitting Robust Bayesian Logistic Regression...")
      robust_model <- rstanarm::stan_glm(
        Disease_num ~ Age + TAC_mM,
        data = train_scaled,
        family = binomial(link = "logit"),
        prior = rstanarm::student_t(df = 7, location = 0, scale = 2.5, autoscale = TRUE),
        prior_intercept = rstanarm::student_t(df = 7, location = 0, scale = 2.5, autoscale = TRUE),
        chains = 4,
        iter = 2000,
        warmup = 1000,
        seed = 123,
        refresh = 0,
        adapt_delta = 0.96,
        cores = stan_cores
      )
      validate_stan_fit(robust_model, "robust_bayesian")
      cat(" Done.\n")
      
      probs <- rstanarm::posterior_epred(robust_model, newdata = test_scaled, seed = 123)
      probs <- colMeans(probs)
      
      return(list(probs = probs, model = robust_model))
    }, error = function(e) {
      cat("Error in Robust Bayesian Logistic Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
  
}


run_model <- function(model_name, x_train, y_train, x_test, params = NULL) {
  result <- switch(model_name,
                   "logistic_baseline" = train_logistic_baseline(x_train, y_train, x_test),
                   "svm_linear" = train_svm_linear(x_train, y_train, x_test, params),
                   "svm_radial" = train_svm_radial(x_train, y_train, x_test, params),
                   "svm_poly" = train_svm_poly(x_train, y_train, x_test, params),
                   "ann" = train_ann(x_train, y_train, x_test, params),
                   "knn" = train_knn(x_train, y_train, x_test, params),
                   "random_forest" = train_random_forest(x_train, y_train, x_test, params),
                   "xgboost" = train_xgboost(x_train, y_train, x_test, params),
                   "decision_tree" = train_decision_tree(x_train, y_train, x_test, params),
                   "naive_bayes" = train_naive_bayes(x_train, y_train, x_test),
                   "lda" = train_lda(x_train, y_train, x_test),
                   "qda" = train_qda(x_train, y_train, x_test),
                   "bayesian_logistic" = train_bayesian_logistic(x_train, y_train, x_test),
                   "robust_bayesian" = train_robust_bayesian(x_train, y_train, x_test))
  if (is.null(result) || is.null(result$model) || is.null(result$probs) ||
      length(result$probs) != nrow(x_test) || any(!is.finite(result$probs))) {
    stop("Invalid fit or predictions returned by model: ", model_name)
  }
  result$probs <- pmin(pmax(as.numeric(result$probs), 0), 1)
  result
}

source("benchmark_support/benchmark_engine.R")
