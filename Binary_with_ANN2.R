
# Bayesian SMOTE-like Augmentation, 5-fold CV, metrics, feature importance
# with hyperparameter tuning for ML models (SVM, Neural Networks, Random Forest, XGBoost, Decision Tree, Logistic Regression)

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
library(glmnet)       # For Logistic Regression with regularization
library(rpart)        # For Decision Trees
library(rpart.plot)   # For Decision Tree plots
library(naivebayes)   
library(openxlsx)     
library(reshape2)     # For data reshaping
library(scales)       # For scaling in plots
library(ggpubr)       # For plots
library(viridis)      # For color scales
library(neuralnet)    # For ANN model 

# check and install Bayesian packages 
install_if_missing <- function(pkg) {
  if (!require(pkg, character.only = TRUE)) {
    install.packages(pkg, dependencies = TRUE)
    library(pkg, character.only = TRUE)
  }
}

# load Bayesian packages 
try_bayesian <- function() {
  bayesian_packages <- c("rstanarm", "bayesplot", "loo")
  
  for (pkg in bayesian_packages) {
    if (!require(pkg, character.only = TRUE, quietly = TRUE)) {
      cat(pkg, "not available. Using simplified Bayesian models.\n")
      return(FALSE)
    }
  }
  return(TRUE)
}

bayesian_available <- try_bayesian()

if (bayesian_available) {
  library(rstanarm)
  library(bayesplot)
  library(loo)
  cat("Bayesian packages loaded successfully.\n")
} else {
  cat("Using simplified Bayesian models without rstanarm.\n")
}

# Settings 
set.seed(123)  
input_excel <- "MERGED_DATA.xlsx"
needed_cols <- c("Age", "TAC(mM)", "Disease")

# synthetic samples per class 
n_synthetic_per_class <- 150

# ML methods 
ml_models_to_run <- c("logistic", "svm_linear", "svm_radial", "svm_poly",
                      "neural_net", "ann", "knn", "random_forest", "xgboost",
                      "decision_tree", "naive_bayes", "lda", "qda")

# Bayesian models 
if (bayesian_available) {
  bayesian_models_to_run <- c("bayesian_logistic", "bayesian_hierarchical", 
                              "robust_bayesian")
} else {
  bayesian_models_to_run <- c("simple_bayesian_logistic", "simple_bayesian_ridge")
}

all_models_to_run <- c(ml_models_to_run, bayesian_models_to_run)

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

# threshold optimization by maximizing F1 on given probs and true labels
compute_metrics <- function(probs, y_true, thresholds = seq(0.1, 0.9, by = 0.01)){
  probs <- as.numeric(probs)
  y_true <- factor(y_true, levels = c("Control", "Patient"))
  if(length(probs) != length(y_true)) stop("probs and y_true lengths differ")
  
  f1s <- sapply(thresholds, function(t){
    pred <- factor(ifelse(probs > t, "Patient", "Control"),
                   levels = c("Control", "Patient"))
    TP <- sum(pred == "Patient" & y_true == "Patient", na.rm = TRUE)
    FP <- sum(pred == "Patient" & y_true == "Control", na.rm = TRUE)
    FN <- sum(pred == "Control" & y_true == "Patient", na.rm = TRUE)
    prec <- if((TP + FP) > 0) TP / (TP + FP) else 0
    rec  <- if((TP + FN) > 0) TP / (TP + FN) else 0
    if(prec + rec == 0) return(0) else return(2 * prec * rec / (prec + rec))
  })
  
  best_t <- thresholds[which.max(f1s)]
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
    pROC::roc(y_true, probs, levels = c("Control", "Patient"), quiet = TRUE)
  }, error = function(e) NULL)
  auc_value <- if(!is.null(roc_obj)) as.numeric(pROC::auc(roc_obj)) else NA
  
  list(threshold = best_t, TP = TP, TN = TN, FP = FP, FN = FN,
       Sensitivity = sens, Specificity = spec, Accuracy = accuracy,
       F1_Score = f1_score, MCC = mcc, AUC = auc_value,
       pred_table = table(pred_best, y_true))
}

# scale data based on training set
scale_data <- function(train_data, test_data) {
  train_means <- colMeans(train_data)
  train_sds <- apply(train_data, 2, sd)
  
  # handle zero variance columns
  train_sds[train_sds == 0] <- 1
  
  # scale training data
  train_scaled <- as.data.frame(scale(train_data, center = train_means, scale = train_sds))
  
  # scale test data using training statistics
  test_scaled <- as.data.frame(matrix(NA, nrow = nrow(test_data), ncol = ncol(test_data)))
  colnames(test_scaled) <- colnames(test_data)
  for (col in colnames(test_data)) {
    test_scaled[, col] <- (test_data[, col] - train_means[col]) / train_sds[col]
  }
  
  return(list(train = train_scaled, test = test_scaled))
}

# Hyperparameter tuning helper function using nested CV
tune_hyperparameters <- function(x_train, y_train, param_grid, train_func, metric = "mcc", n_folds = 5) {
  # Create inner CV folds for hyperparameter tuning
  set.seed(123)
  inner_folds <- sample(rep(1:n_folds, length.out = nrow(x_train)))
  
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
        if (is.null(result) || is.null(result$probs) || any(is.na(result$probs))) {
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
    TAC_mM = as.numeric(TAC_mM),
    # for Bayesian hierarchical model, a group variable
    Group = NA_integer_
  ) %>%
  tidyr::drop_na(Age, TAC_mM, Disease_bin)

# disease distribution for verification
cat("\n=== DISEASE DISTRIBUTION ===\n")
print(table(df$Disease))
cat("\nBinary classification distribution:\n")
print(table(df$Disease_bin))
cat("\nTotal rows:", nrow(df), "\n")

# SYNTHETIC SMOTE CREATOR (Bayesian-style) 
controls <- df[df$Disease_bin == "Control", c("Age", "TAC_mM")]
patients <- df[df$Disease_bin == "Patient", c("Age", "TAC_mM")]

mu_ctrl  <- colMeans(controls)
cov_ctrl <- cov(controls) + diag(rep(1e-8, ncol(controls)))
mu_pat   <- colMeans(patients)
cov_pat  <- cov(patients) + diag(rep(1e-8, ncol(patients)))

set.seed(123)
synthetic_ctrl <- MASS::mvrnorm(n = n_synthetic_per_class,
                                mu = mu_ctrl, Sigma = cov_ctrl)
synthetic_pat  <- MASS::mvrnorm(n = n_synthetic_per_class,
                                mu = mu_pat, Sigma = cov_pat)

colnames(synthetic_ctrl) <- colnames(controls)
colnames(synthetic_pat)  <- colnames(patients)

synthetic_df <- rbind(
  data.frame(synthetic_ctrl,
             Disease_bin = factor("Control", levels = c("Control", "Patient")),
             Group = NA_integer_),
  data.frame(synthetic_pat,
             Disease_bin = factor("Patient", levels = c("Control", "Patient")),
             Group = NA_integer_)
)

cat("\n=== SYNTHETIC DATA GENERATION ===\n")
cat("Synthetic samples generated: total =", nrow(synthetic_df),
    "(Control:", sum(synthetic_df$Disease_bin == "Control"),
    "Patient:", sum(synthetic_df$Disease_bin == "Patient"), ")\n")

# augment dataset by concatenation 

augmented_df <- dplyr::bind_rows(
  df %>% dplyr::select(Age, TAC_mM, Disease_bin, Group),
  synthetic_df %>% dplyr::select(Age, TAC_mM, Disease_bin, Group)
) %>%
  dplyr::mutate(Disease_bin = factor(Disease_bin, levels = c("Control", "Patient")))

write.csv(synthetic_df, "synthetic_data_generated.csv", row.names = FALSE)
write.csv(augmented_df, "augmented_full_dataset.csv", row.names = FALSE)

cat("\n=== AUGMENTED DATASET ===\n")
cat("Augmented dataset size:", nrow(augmented_df),
    "\nClass counts:\n")
print(table(augmented_df$Disease_bin))

# create common folds for all models 
predictors <- c("Age", "TAC_mM")
x_all <- as.data.frame(augmented_df[, predictors])
colnames(x_all) <- predictors
y_all <- augmented_df$Disease_bin

# create common 5 folds for all models
set.seed(123)  
n_samples <- nrow(augmented_df)
folds <- sample(rep(1:5, length.out = n_samples))

# Add fold information to augmented_df for hierarchical modeling
augmented_df$Group <- folds

# Save the folds for reproducibility
fold_data <- data.frame(Index = 1:n_samples, 
                        Fold = folds,
                        Disease_bin = y_all,
                        Age = x_all$Age,
                        TAC_mM = x_all$TAC_mM)
write.csv(fold_data, "common_cv_folds.csv", row.names = FALSE)

cat("\n=== FOLD DISTRIBUTION ===\n")
print(table(folds))
cat("\nFold distribution by class:\n")
for(f in 1:5) {
  cat("  Fold", f, ": ")
  fold_classes <- table(y_all[folds == f])
  cat("Control =", fold_classes["Control"], ", Patient =", fold_classes["Patient"], "\n")
}

# Define model training and prediction functions 

#  ML model functions
train_logistic <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    x_train_mat <- as.matrix(x_train); x_test_mat <- as.matrix(x_test)
    y_train_num <- as.numeric(y_train == "Patient")
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      alpha_values <- c(0, 0.25, 0.5, 0.75, 1)  # 0 = ridge, 1 = lasso, 0.5 = elastic net
      param_grid <- expand.grid(alpha = alpha_values)
      
      train_func <- function(x, y, x_val, p) {
        y_num <- as.numeric(y == "Patient")
        cv_fit <- glmnet::cv.glmnet(x, y_num, family = "binomial", 
                                    alpha = p$alpha, type.measure = "auc", nfolds = 5)
        probs <- predict(cv_fit, newx = x_val, s = "lambda.min", type = "response")
        return(list(probs = as.numeric(probs), model = cv_fit))
      }
      
      best_params <- tune_hyperparameters(x_train_mat, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(alpha = 0.5)
    } else {
      best_params <- params
    }
    
    cv_fit <- glmnet::cv.glmnet(x_train_mat, y_train_num, family = "binomial", 
                                alpha = best_params$alpha, type.measure = "auc", nfolds = 5)
    probs <- predict(cv_fit, newx = x_test_mat, s = "lambda.min", type = "response")
    return(list(probs = as.numeric(probs), model = cv_fit))
  }, error = function(e) {
    cat("Error in logistic regression:", e$message, "\n")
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
        svm_model <- e1071::svm(x = x, y = y, type = "C-classification",
                                kernel = "linear", cost = p$C, 
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = x_val, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(scaled$train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "linear", cost = best_params$C,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model))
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
        svm_model <- e1071::svm(x = x, y = y, type = "C-classification",
                                kernel = "radial", cost = p$C, gamma = p$gamma,
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = x_val, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(scaled$train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1, gamma = 0.1)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "radial", cost = best_params$C, gamma = best_params$gamma,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model))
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
        svm_model <- e1071::svm(x = x, y = y, type = "C-classification",
                                kernel = "polynomial", cost = p$C, degree = p$degree,
                                probability = TRUE, scale = FALSE)
        pred <- predict(svm_model, newdata = x_val, probability = TRUE)
        probs <- attr(pred, "probabilities")[, "Patient"]
        return(list(probs = probs, model = svm_model))
      }
      
      best_params <- tune_hyperparameters(scaled$train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(C = 1, degree = 3)
    } else {
      best_params <- params
    }
    
    svm_model <- e1071::svm(x = scaled$train, y = y_train, type = "C-classification",
                            kernel = "polynomial", cost = best_params$C, degree = best_params$degree,
                            probability = TRUE, scale = FALSE)
    pred <- predict(svm_model, newdata = scaled$test, probability = TRUE)
    probs <- attr(pred, "probabilities")[, "Patient"]
    return(list(probs = probs, model = svm_model))
  }, error = function(e) {
    cat("Error in SVM polynomial:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_neural_net <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    y_train_mat <- class.ind(y_train)
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      size_values <- c(3, 5, 7, 10)
      decay_values <- c(0.001, 0.01, 0.1)
      param_grid <- expand.grid(size = size_values, decay = decay_values)
      
      train_func <- function(x, y, x_val, p) {
        y_mat <- class.ind(y)
        nn_model <- nnet::nnet(x = x, y = y_mat, size = p$size,
                               maxit = 500, decay = p$decay, trace = FALSE)
        probs <- predict(nn_model, newdata = x_val, type = "raw")
        if(is.matrix(probs)) probs <- probs[, "Patient"]
        return(list(probs = probs, model = nn_model))
      }
      
      best_params <- tune_hyperparameters(scaled$train, y_train, param_grid, train_func)
      if (is.null(best_params)) best_params <- data.frame(size = 5, decay = 0.01)
    } else {
      best_params <- params
    }
    
    nn_model <- nnet::nnet(x = scaled$train, y = y_train_mat, size = best_params$size,
                           maxit = 750, decay = best_params$decay, trace = FALSE)
    probs <- predict(nn_model, newdata = scaled$test, type = "raw")
    if(is.matrix(probs)) probs <- probs[, "Patient"]
    return(list(probs = probs, model = nn_model))
  }, error = function(e) {
    cat("Error in neural network:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}


train_ann <- function(x_train, y_train, x_test, params = NULL) {
  tryCatch({
    # Scale data
    scaled <- scale_data(x_train, x_test)
    
    train_data <- as.data.frame(scaled$train)
    test_data <- as.data.frame(scaled$test)
    
    # convert y to numeric binary
    y_train_num <- as.numeric(y_train == "Patient")
    
    # combine data
    train_df <- cbind(train_data, Disease_bin = y_train_num)
    
    # create formula
    formula <- as.formula(paste("Disease_bin ~", paste(colnames(train_data), collapse = " + ")))
    
    # Hyperparameter tuning if params not provided
    if (is.null(params)) {
      hidden_configs <- list(c(3), c(5), c(7), c(5, 3), c(7, 3), c(5, 5))
      param_grid <- data.frame(hidden_idx = 1:length(hidden_configs))
      
      train_func <- function(x, y, x_val, p) {
        train_df_inner <- cbind(as.data.frame(x), Disease_bin = as.numeric(y == "Patient"))
        formula_inner <- as.formula(paste("Disease_bin ~", paste(colnames(x), collapse = " + ")))
        
        hidden_layers <- hidden_configs[[p$hidden_idx]]
        ann_model <- neuralnet::neuralnet(
          formula_inner,
          data = train_df_inner,
          hidden = hidden_layers,
          linear.output = FALSE,
          act.fct = "logistic",
          threshold = 0.01,
          stepmax = 1e4,
          lifesign = "none"
        )
        probs <- neuralnet::compute(ann_model, as.data.frame(x_val))$net.result[, 1]
        return(list(probs = probs, model = ann_model))
      }
      
      best_params <- tune_hyperparameters(scaled$train, y_train, param_grid, train_func)
      if (is.null(best_params)) {
        best_hidden <- c(5, 3)
      } else {
        best_hidden <- hidden_configs[[best_params$hidden_idx]]
      }
    } else {
      best_hidden <- params$hidden
    }
    
    # train ANN with tuned hyperparameters
    ann_model <- neuralnet::neuralnet(
      formula,
      data = train_df,
      hidden = best_hidden,
      linear.output = FALSE,  # for classification
      act.fct = "logistic",  # sigmoid activation
      threshold = 0.01,      # stopping threshold
      stepmax = 1e5,         # maximum steps
      lifesign = "none"      # no verbose output
    )
    
    # Predict probabilities
    probs <- neuralnet::compute(ann_model, test_data)$net.result[, 1]
    
    return(list(probs = probs, model = ann_model))
  }, error = function(e) {
    cat("Error in ANN:", e$message, "\n")
    return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
  })
}

train_knn <- function(x_train, y_train, x_test) {
  tryCatch({
    scaled <- scale_data(x_train, x_test)
    train_folds <- sample(rep(1:5, length.out = nrow(x_train)))
    k_values <- seq(3, 27, by = 2)
    accuracies <- numeric(length(k_values))
    
    for (i in seq_along(k_values)) {
      k <- k_values[i]
      fold_acc <- numeric(5)
      for (fold in 1:5) {
        train_idx <- which(train_folds != fold)
        val_idx <- which(train_folds == fold)
        pred <- class::knn(train = scaled$train[train_idx, , drop = FALSE],
                           test = scaled$train[val_idx, , drop = FALSE],
                           cl = y_train[train_idx], k = k, prob = TRUE)
        fold_acc[fold] <- mean(pred == y_train[val_idx])
      }
      accuracies[i] <- mean(fold_acc)
    }
    
    best_k <- k_values[which.max(accuracies)]
    knn_pred <- class::knn(train = scaled$train, test = scaled$test,
                           cl = y_train, k = best_k, prob = TRUE)
    prob_attr <- attr(knn_pred, "prob")
    probs <- ifelse(knn_pred == "Patient", prob_attr, 1 - prob_attr)
    
    return(list(probs = probs, model = list(k = best_k, train_data = scaled$train, 
                                            train_labels = y_train)))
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
      mtry_values <- c(1, floor(sqrt(ncol(x_train_df))), ncol(x_train_df))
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
    return(list(probs = probs, model = rf_model))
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
      param_grid <- expand.grid(max_depth = max_depth_values, eta = eta_values, 
                                subsample = subsample_values)
      
      train_func <- function(x, y, x_val, p) {
        y_num <- as.numeric(y == "Patient")
        x_mat <- as.matrix(x); x_val_mat <- as.matrix(x_val)
        dtrain <- xgboost::xgb.DMatrix(data = x_mat, label = y_num)
        dval <- xgboost::xgb.DMatrix(data = x_val_mat)
        params_inner <- list(objective = "binary:logistic", eval_metric = "logloss",
                            max_depth = p$max_depth, eta = p$eta, subsample = p$subsample,
                            colsample_bytree = 1.0, min_child_weight = 3)
        xgb_model <- xgboost::xgb.train(params = params_inner, data = dtrain, 
                                        nrounds = 200, verbose = 0)
        probs <- predict(xgb_model, dval)
        return(list(probs = probs, model = xgb_model))
      }
      
      best_params <- tune_hyperparameters(x_train_mat, y_train, param_grid, train_func)
      if (is.null(best_params)) {
        best_params <- data.frame(max_depth = 3, eta = 0.01, subsample = 0.8)
      }
    } else {
      best_params <- params
    }
    
    dtrain <- xgboost::xgb.DMatrix(data = x_train_mat, label = y_train_num)
    dtest <- xgboost::xgb.DMatrix(data = x_test_mat)
    params <- list(objective = "binary:logistic", eval_metric = "logloss",
                   max_depth = best_params$max_depth, eta = best_params$eta, 
                   subsample = best_params$subsample,
                   colsample_bytree = 1.0, min_child_weight = 3)
    xgb_model <- xgboost::xgb.train(params = params, data = dtrain, nrounds = 300, verbose = 0)
    probs <- predict(xgb_model, dtest)
    return(list(probs = probs, model = xgb_model))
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
    return(list(probs = probs, model = tree_model))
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
        chains = 2,
        iter = 2000,
        warmup = 1000,
        seed = 123,
        refresh = 0,
        adapt_delta = 0.98,
        cores = 1
      )
      cat(" Done.\n")
      
      probs <- rstanarm::posterior_epred(bayes_model, newdata = test_scaled, seed = 123)
      probs <- colMeans(probs)
      
      return(list(probs = probs, model = bayes_model))
    }, error = function(e) {
      cat("Error in Bayesian Logistic Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
  
  train_bayesian_hierarchical <- function(x_train, y_train, x_test, groups_train) {
    tryCatch({
      train_data <- data.frame(x_train, Disease_bin = y_train, Group = as.factor(groups_train))
      test_data <- data.frame(x_test)
      colnames(train_data) <- c(predictors, "Disease_bin", "Group")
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
      
      cat(" Fitting Bayesian Hierarchical Logistic Regression...")
      hierarchical_model <- rstanarm::stan_glmer(
        Disease_num ~ Age + TAC_mM + (1 | Group),
        data = train_scaled,
        family = binomial(link = "logit"),
        prior = rstanarm::normal(location = 0, scale = 2.5, autoscale = TRUE),
        prior_intercept = rstanarm::normal(location = 0, scale = 2.5, autoscale = TRUE),
        chains = 2,
        iter = 1500,
        warmup = 750,
        seed = 123,
        refresh = 0,
        adapt_delta = 0.98,
        cores = 1
      )
      cat(" Done.\n")
      
      probs <- rstanarm::posterior_epred(hierarchical_model, 
                                         newdata = test_scaled,
                                         re.form = NA,
                                         seed = 123)
      probs <- colMeans(probs)
      
      return(list(probs = probs, model = hierarchical_model))
    }, error = function(e) {
      cat("Error in Bayesian Hierarchical Logistic Regression:", e$message, "\n")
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
        chains = 2,
        iter = 2000,
        warmup = 1000,
        seed = 123,
        refresh = 0,
        adapt_delta = 0.96,
        cores = 1
      )
      cat(" Done.\n")
      
      probs <- rstanarm::posterior_epred(robust_model, newdata = test_scaled, seed = 123)
      probs <- colMeans(probs)
      
      return(list(probs = probs, model = robust_model))
    }, error = function(e) {
      cat("Error in Robust Bayesian Logistic Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
  
} else {
  train_simple_bayesian_logistic <- function(x_train, y_train, x_test, groups_train = NULL) {
    tryCatch({
      train_data <- data.frame(x_train, Disease_bin = y_train)
      test_data <- data.frame(x_test)
      colnames(train_data) <- c(predictors, "Disease_bin")
      colnames(test_data) <- predictors
      
      train_data$Disease_num <- as.numeric(train_data$Disease_bin == "Patient")
      
      scaled <- scale_data(x_train, x_test)
      train_scaled <- scaled$train
      test_scaled <- scaled$test
      train_scaled$Disease_num <- train_data$Disease_num
      
      bayes_approx <- stats::glm(Disease_num ~ ., data = train_scaled, family = stats::binomial())
      
      probs <- predict(bayes_approx, newdata = test_scaled, type = "response")
      
      cat(" Simple Bayesian Logistic Regression completed.\n")
      return(list(probs = probs, model = bayes_approx))
    }, error = function(e) {
      cat("Error in Simple Bayesian Logistic Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
  
  train_simple_bayesian_ridge <- function(x_train, y_train, x_test, groups_train = NULL) {
    tryCatch({
      y_train_num <- as.numeric(y_train == "Patient")
      
      cv_fit <- glmnet::cv.glmnet(as.matrix(x_train), y_train_num, 
                                  family = "binomial", alpha = 0,
                                  type.measure = "auc", nfolds = 5)
      
      probs <- predict(cv_fit, newx = as.matrix(x_test), s = "lambda.min", type = "response")
      
      cat("    Simple Bayesian Ridge Regression completed.\n")
      return(list(probs = as.numeric(probs), model = cv_fit))
    }, error = function(e) {
      cat("Error in Simple Bayesian Ridge Regression:", e$message, "\n")
      return(list(probs = rep(0.5, nrow(x_test)), model = NULL))
    })
  }
}

#  5-fold CV for all models with the same
cat("\n=== STARTING MODEL TRAINING ===\n")
cat("Using COMMON folds for ALL models for fair comparison.\n")

results <- list()
all_fold_metrics <- data.frame()
all_predictions <- data.frame()

for (model_name in all_models_to_run) {
  cat("\n--- Training model:", model_name, "---\n")
  
  # initialize storage for out-of-fold predictions
  oof_probs <- rep(NA, nrow(augmented_df))
  models_list <- list()
  fold_metrics_list <- list()
  
  # perform 5-fold CV using common folds
  for (fold in 1:5) {
    cat("  Fold", fold, "... ")
    
    # split data using common folds
    test_idx <- which(folds == fold)
    train_idx <- which(folds != fold)
    
    x_train <- x_all[train_idx, , drop = FALSE]
    y_train <- y_all[train_idx]
    x_test <- x_all[test_idx, , drop = FALSE]
    y_test <- y_all[test_idx]
    
    # get group information for hierarchical model
    groups_train <- folds[train_idx]
    
    # ensure data frames have proper column names
    x_train_df <- as.data.frame(x_train)
    x_test_df <- as.data.frame(x_test)
    colnames(x_train_df) <- predictors
    colnames(x_test_df) <- predictors
    
    # train model based on model name
    if (model_name %in% ml_models_to_run) {
      model_result <- switch(model_name,
                             "logistic" = train_logistic(x_train_df, y_train, x_test_df),
                             "svm_linear" = train_svm_linear(x_train_df, y_train, x_test_df),
                             "svm_radial" = train_svm_radial(x_train_df, y_train, x_test_df),
                             "svm_poly" = train_svm_poly(x_train_df, y_train, x_test_df),
                             "neural_net" = train_neural_net(x_train_df, y_train, x_test_df),
                             "ann" = train_ann(x_train_df, y_train, x_test_df),  # ADDED ANN
                             "knn" = train_knn(x_train_df, y_train, x_test_df),
                             "random_forest" = train_random_forest(x_train_df, y_train, x_test_df),
                             "xgboost" = train_xgboost(x_train_df, y_train, x_test_df),
                             "decision_tree" = train_decision_tree(x_train_df, y_train, x_test_df),
                             "naive_bayes" = train_naive_bayes(x_train_df, y_train, x_test_df),
                             "lda" = train_lda(x_train_df, y_train, x_test_df),
                             "qda" = train_qda(x_train_df, y_train, x_test_df)
      )
    } else {
      if (bayesian_available) {
        model_result <- switch(model_name,
                               "bayesian_logistic" = train_bayesian_logistic(x_train_df, y_train, x_test_df),
                               "bayesian_hierarchical" = train_bayesian_hierarchical(x_train_df, y_train, x_test_df, groups_train),
                               "robust_bayesian" = train_robust_bayesian(x_train_df, y_train, x_test_df)
        )
      } else {
        model_result <- switch(model_name,
                               "simple_bayesian_logistic" = train_simple_bayesian_logistic(x_train_df, y_train, x_test_df),
                               "simple_bayesian_ridge" = train_simple_bayesian_ridge(x_train_df, y_train, x_test_df)
        )
      }
    }
    
    # Store predictions
    oof_probs[test_idx] <- model_result$probs
    models_list[[fold]] <- model_result$model
    
    # Calculate metrics for this fold
    fold_met <- compute_metrics(model_result$probs, y_test)
    
    # calculate AUC for this fold
    roc_fold <- tryCatch({
      pROC::roc(response = y_test, 
                predictor = model_result$probs,
                levels = c("Control", "Patient"),
                quiet = TRUE)
    }, error = function(e) {
      cat("Error in ROC calculation: ", e$message, "\n")
      return(NULL)
    })
    
    auc_value <- if(!is.null(roc_fold)) as.numeric(pROC::auc(roc_fold)) else NA
    
    # Store fold metrics
    fold_df <- data.frame(Model = model_name,
                          Fold = fold,
                          Sensitivity = fold_met$Sensitivity,
                          Specificity = fold_met$Specificity,
                          Accuracy = fold_met$Accuracy,
                          F1_Score = fold_met$F1_Score,
                          MCC = fold_met$MCC,
                          AUC = auc_value,
                          stringsAsFactors = FALSE)
    
    fold_metrics_list[[fold]] <- fold_df
    
    cat("Sens=", round(fold_met$Sensitivity, 3),
        ", Spec=", round(fold_met$Specificity, 3),
        ", MCC=", round(fold_met$MCC, 3), "\n")
  }
  
  # combine fold metrics for this model
  model_fold_metrics <- do.call(rbind, fold_metrics_list)
  all_fold_metrics <- rbind(all_fold_metrics, model_fold_metrics)
  
  # handle NA values in predictions
  if (any(is.na(oof_probs))) {
    cat("Warning: NA values found in predictions for", model_name, ". Replacing with median.\n")
    oof_probs[is.na(oof_probs)] <- median(oof_probs, na.rm = TRUE)
  }
  
  # Compute overall metrics on augmented data
  metrics_all <- compute_metrics(oof_probs, augmented_df$Disease_bin)
  
  # store results
  results[[model_name]] <- list(
    models = models_list,
    probs_vec = oof_probs,
    metrics_all = metrics_all,
    fold_metrics = model_fold_metrics
  )
  
  # store predictions for this model
  pred_df <- data.frame(
    Model = model_name,
    Index = 1:nrow(augmented_df),
    Actual = as.character(augmented_df$Disease_bin),
    Predicted_Probability = oof_probs,
    Fold = folds,
    Age = augmented_df$Age,
    TAC_mM = augmented_df$TAC_mM
  )
  pred_df$Predicted_Class <- ifelse(pred_df$Predicted_Probability > metrics_all$threshold, "Patient", "Control")
  
  all_predictions <- rbind(all_predictions, pred_df)
  
  # Calculate average metrics across folds
  avg_metrics <- colMeans(model_fold_metrics[, c("Sensitivity", "Specificity", "Accuracy", "MCC", "AUC")], na.rm = TRUE)
  
  cat("  Average across 5 folds:\n")
  cat("    Sensitivity:", round(avg_metrics["Sensitivity"], 3), "\n")
  cat("    Specificity:", round(avg_metrics["Specificity"], 3), "\n")
  cat("    Accuracy:", round(avg_metrics["Accuracy"], 3), "\n")
  cat("    MCC:", round(avg_metrics["MCC"], 3), "\n")
  cat("    AUC:", round(avg_metrics["AUC"], 3), "\n")
  
  cat("  Model", model_name, "COMPLETED successfully.\n")
}

# Create comprehensive model comparison 

# Calculate summary statistics for each model 
model_summary <- all_fold_metrics %>%
  dplyr::group_by(Model) %>%
  dplyr::summarise(
    Sensitivity = mean(Sensitivity, na.rm = TRUE),
    Specificity = mean(Specificity, na.rm = TRUE),
    Accuracy = mean(Accuracy, na.rm = TRUE),
    F1_Score = mean(F1_Score, na.rm = TRUE),
    MCC = mean(MCC, na.rm = TRUE),
    AUC = mean(AUC, na.rm = TRUE),
    .groups = 'drop'
  ) %>%
  dplyr::mutate(
    Model_Type = ifelse(Model %in% ml_models_to_run, "ML", "Bayesian"),
    Overall_Score = (Sensitivity + Specificity + Accuracy + F1_Score + MCC + AUC) / 6
  ) %>%
  dplyr::arrange(desc(Overall_Score))

# separate ML and Bayesian summaries
ml_summary <- model_summary %>% 
  dplyr::filter(Model_Type == "ML") %>%
  dplyr::arrange(desc(Overall_Score))

bayesian_summary <- model_summary %>% 
  dplyr::filter(Model_Type == "Bayesian") %>%
  dplyr::arrange(desc(Overall_Score))

# calculate rankings
model_summary$Overall_Rank <- rank(-model_summary$Overall_Score, ties.method = "min")
model_summary$MCC_Rank <- rank(-model_summary$MCC, ties.method = "min")
model_summary$AUC_Rank <- rank(-model_summary$AUC, ties.method = "min")
model_summary$Accuracy_Rank <- rank(-model_summary$Accuracy, ties.method = "min")

# comprehensive visual analysis 

# Performance comparison across all models
metrics_long <- all_fold_metrics %>%
  tidyr::pivot_longer(cols = c(Sensitivity, Specificity, Accuracy, F1_Score, MCC, AUC),
                      names_to = "Metric", values_to = "Value")

# Boxplot of performance metrics
p_boxplot <- ggplot(metrics_long, aes(x = Model, y = Value, fill = Metric)) +
  geom_boxplot(alpha = 0.7) +
  facet_wrap(~ Metric, scales = "free_y", ncol = 3) +
  scale_fill_viridis_d() +
  labs(title = "Distribution of Performance Metrics Across Models",
       subtitle = "Based on 5-Fold Cross-Validation ",
       x = "Model", y = "Metric Value") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 14),
        plot.subtitle = element_text(size = 10),
        legend.position = "none")

# heatmap of average performance
heatmap_data <- model_summary %>%
  dplyr::select(Model, Sensitivity, Specificity, Accuracy, F1_Score, MCC, AUC) %>%
  tidyr::pivot_longer(cols = -Model, names_to = "Metric", values_to = "Value") %>%
  dplyr::mutate(Metric = factor(Metric, levels = c("Sensitivity", "Specificity", "Accuracy", 
                                                   "F1_Score", "MCC", "AUC"),
                                labels = c("Sensitivity", "Specificity", "Accuracy", 
                                           "F1 Score", "MCC", "AUC")))

p_heatmap <- ggplot(heatmap_data, aes(x = Metric, y = reorder(Model, Value), fill = Value)) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = round(Value, 3)), color = "black", size = 3) +
  scale_fill_gradient2(low = "red", mid = "white", high = "blue", midpoint = 0.5,
                       limits = c(0, 1), name = "Score") +
  labs(title = "Model Performance Heatmap",
       subtitle = "Average Scores Across 5-Fold CV",
       x = "Performance Metric", y = "Model") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 14))

# radar chart for top models
create_radar_data <- function(model_names, n_top = 5) {
  top_models <- head(model_names, n_top)
  radar_data <- model_summary %>%
    dplyr::filter(Model %in% top_models) %>%
    dplyr::select(Model, Sensitivity, Specificity, Accuracy, F1_Score, MCC, AUC) %>%
    dplyr::rename(`F1 Score` = F1_Score)
  
  # normalize to 0-1 scale for radar chart
  radar_normalized <- as.data.frame(radar_data)
  for(col in 2:ncol(radar_normalized)) {
    radar_normalized[, col] <- (radar_normalized[, col] - min(radar_normalized[, col])) / 
      (max(radar_normalized[, col]) - min(radar_normalized[, col]))
  }
  
  return(list(raw = radar_data, normalized = radar_normalized))
}

radar_data <- create_radar_data(model_summary$Model, 5)
write.csv(radar_data$raw, "visual_analysis/radar_chart_top_models.csv", row.names = FALSE)

# Benchmarking: ML vs Bayesian
comparison_stats <- metrics_long %>%
  dplyr::mutate(Model_Type = ifelse(Model %in% ml_models_to_run, "ML", "Bayesian")) %>%
  dplyr::group_by(Model_Type, Metric) %>%
  dplyr::summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    Min = min(Value, na.rm = TRUE),
    Max = max(Value, na.rm = TRUE),
    .groups = 'drop'
  )

p_ml_vs_bayes <- ggplot(comparison_stats, aes(x = Metric, y = Mean, fill = Model_Type)) +
  geom_bar(stat = "identity", position = position_dodge(), alpha = 0.8) +
  scale_fill_manual(values = c("ML" = "steelblue", "Bayesian" = "darkgreen")) +
  labs(title = "ML vs Bayesian Models: Performance Comparison",
       subtitle = "Mean Scores",
       x = "Performance Metric", y = "Score", fill = "Model Type") +
  theme_minimal() +
  theme(plot.title = element_text(face = "bold", size = 14),
        axis.text.x = element_text(angle = 45, hjust = 1))


# Ranking analysis
ranking_data <- model_summary %>%
  dplyr::select(Model, Model_Type, Overall_Rank, MCC_Rank, AUC_Rank, Accuracy_Rank) %>%
  tidyr::pivot_longer(cols = dplyr::contains("Rank"), names_to = "Rank_Type", values_to = "Rank") %>%
  dplyr::mutate(Rank_Type = factor(Rank_Type, 
                                   levels = c("Overall_Rank", "MCC_Rank", "AUC_Rank", "Accuracy_Rank"),
                                   labels = c("Overall", "MCC", "AUC", "Accuracy")))

p_ranking <- ggplot(ranking_data, aes(x = Model, y = Rank, color = Model_Type, shape = Rank_Type)) +
  geom_point(size = 4, alpha = 0.8) +
  geom_line(aes(group = Model), alpha = 0.3) +
  scale_y_reverse(breaks = 1:max(ranking_data$Rank)) +
  scale_color_manual(values = c("ML" = "steelblue", "Bayesian" = "darkgreen")) +
  labs(title = "Model Rankings Across Different Metrics",
       subtitle = "Lower Rank Number = Better Performance",
       x = "Model", y = "Rank", color = "Model Type", shape = "Ranking Metric") +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        plot.title = element_text(face = "bold", size = 14))

# Statistical testing
# paired t-test for ML vs Bayesian
ml_vals <- metrics_long %>% 
  dplyr::filter(Model %in% ml_models_to_run) %>% 
  dplyr::pull(Value)
bayesian_vals <- metrics_long %>% 
  dplyr::filter(Model %in% bayesian_models_to_run) %>% 
  dplyr::pull(Value)

if(length(ml_vals) > 1 && length(bayesian_vals) > 1) {
  t_test_result <- stats::t.test(ml_vals, bayesian_vals, paired = FALSE)
  wilcox_test_result <- stats::wilcox.test(ml_vals, bayesian_vals, exact = FALSE)
  
  statistical_tests <- data.frame(
    Test = c("t-test", "Wilcoxon Rank Sum"),
    Statistic = c(t_test_result$statistic, wilcox_test_result$statistic),
    P_Value = c(t_test_result$p.value, wilcox_test_result$p.value),
    Mean_ML = mean(ml_vals, na.rm = TRUE),
    Mean_Bayesian = mean(bayesian_vals, na.rm = TRUE),
    Difference = mean(bayesian_vals, na.rm = TRUE) - mean(ml_vals, na.rm = TRUE)
  )
} else {
  statistical_tests <- data.frame(
    Test = c("Insufficient data"),
    Statistic = NA,
    P_Value = NA,
    Mean_ML = NA,
    Mean_Bayesian = NA,
    Difference = NA
  )
}

# correlation between metrics
metric_correlation <- all_fold_metrics %>%
  dplyr::select(Sensitivity, Specificity, Accuracy, F1_Score, MCC, AUC) %>%
  stats::cor(use = "complete.obs")

# Save all plots
ggsave("visual_analysis/performance_boxplots.png", p_boxplot, width = 14, height = 10, dpi = 300)
ggsave("visual_analysis/performance_heatmap.png", p_heatmap, width = 12, height = 10, dpi = 300)
ggsave("visual_analysis/ml_vs_bayesian.png", p_ml_vs_bayes, width = 12, height = 8, dpi = 300)
ggsave("visual_analysis/model_rankings.png", p_ranking, width = 14, height = 8, dpi = 300)

# save correlation plot
png("visual_analysis/metric_correlation.png", width = 800, height = 800)
corrplot::corrplot(metric_correlation, 
                   method = "color",
                   type = "upper",
                   tl.col = "black",
                   tl.srt = 45,
                   title = "Correlation Between Performance Metrics",
                   mar = c(0, 0, 2, 0))
dev.off()

# Excel document with all results 

# create a new workbook
wb <- openxlsx::createWorkbook()

# helper function to add worksheet with data
add_sheet_with_data <- function(wb, sheet_name, data) {
  openxlsx::addWorksheet(wb, sheet_name)
  openxlsx::writeData(wb, sheet_name, data, startRow = 1, startCol = 1)
}

# model summary
add_sheet_with_data(wb, "Model_Summary", model_summary)

# detailed fold metrics
add_sheet_with_data(wb, "Detailed_Fold_Metrics", all_fold_metrics)

# predictions
add_sheet_with_data(wb, "All_Predictions", all_predictions)

# ML Models 
add_sheet_with_data(wb, "ML_Models_Summary", ml_summary)

# Bayesian Models 
add_sheet_with_data(wb, "Bayesian_Models_Summary", bayesian_summary)

# statistical tests
add_sheet_with_data(wb, "Statistical_Tests", statistical_tests)

# metric correlation matrix
corr_df <- as.data.frame(metric_correlation)
corr_df$Metric <- rownames(corr_df)
corr_df <- corr_df %>% dplyr::select(Metric, dplyr::everything())
add_sheet_with_data(wb, "Metric_Correlation", corr_df)

# comparison statistics (ML vs Bayesian)
add_sheet_with_data(wb, "ML_vs_Bayesian_Comparison", comparison_stats)

# Rankings
add_sheet_with_data(wb, "Model_Rankings", ranking_data)

# Original Data
add_sheet_with_data(wb, "Original_Data", df)

# Augmented Data
add_sheet_with_data(wb, "Augmented_Data", augmented_df)

# Synthetic Data
add_sheet_with_data(wb, "Synthetic_Data", synthetic_df)

# CV Folds
add_sheet_with_data(wb, "CV_Folds", fold_data)

# Overall Metrics from metrics_all
overall_metrics_list <- lapply(names(results), function(model_name) {
  metrics <- results[[model_name]]$metrics_all
  data.frame(
    Model = model_name,
    Threshold = metrics$threshold,
    TP = metrics$TP,
    TN = metrics$TN,
    FP = metrics$FP,
    FN = metrics$FN,
    Sensitivity = metrics$Sensitivity,
    Specificity = metrics$Specificity,
    Accuracy = metrics$Accuracy,
    F1_Score = metrics$F1_Score,
    MCC = metrics$MCC,
    AUC = metrics$AUC,
    stringsAsFactors = FALSE
  )
})
overall_metrics_df <- do.call(rbind, overall_metrics_list)
add_sheet_with_data(wb, "Overall_Metrics", overall_metrics_df)

# summary
executive_summary <- data.frame(
  Section = c("Total Models Evaluated", 
              "ML Models", 
              "Bayesian Models", 
              "Best Overall Model",
              "Best ML Model", 
              "Best Bayesian Model",
              "Highest MCC",
              "Highest AUC",
              "Patient Groups Included",
              "Date of Analysis"),
  Value = c(
    length(all_models_to_run),
    length(ml_models_to_run),
    length(bayesian_models_to_run),
    ifelse(nrow(model_summary) > 0, paste(model_summary$Model[1], 
                                          "(Score:", round(model_summary$Overall_Score[1], 3), ")"), "N/A"),
    ifelse(nrow(ml_summary) > 0, paste(ml_summary$Model[1], 
                                       "(MCC:", round(ml_summary$MCC[1], 3), ")"), "N/A"),
    ifelse(nrow(bayesian_summary) > 0, paste(bayesian_summary$Model[1], 
                                             "(MCC:", round(bayesian_summary$MCC[1], 3), ")"), "N/A"),
    ifelse(nrow(model_summary) > 0, paste(model_summary$Model[which.max(model_summary$MCC)], 
                                          "(MCC:", round(max(model_summary$MCC), 3), ")"), "N/A"),
    ifelse(nrow(model_summary) > 0, paste(model_summary$Model[which.max(model_summary$AUC)], 
                                          "(AUC:", round(max(model_summary$AUC), 3), ")"), "N/A"),
    "AML, HL, NHL, MDS (all as 'Patient' group)",
    as.character(Sys.Date())
  )
)
add_sheet_with_data(wb, "Executive_Summary", executive_summary)

# Performance by Model Type 
model_type_summary <- model_summary %>%
  dplyr::group_by(Model_Type) %>%
  dplyr::summarise(
    Count = n(),
    Avg_MCC = mean(MCC, na.rm = TRUE),
    Avg_AUC = mean(AUC, na.rm = TRUE),
    Avg_Accuracy = mean(Accuracy, na.rm = TRUE),
    Best_Model = Model[which.max(Overall_Score)],
    Best_MCC = max(MCC, na.rm = TRUE),
    .groups = 'drop'
  )
add_sheet_with_data(wb, "Performance_by_Model_Type", model_type_summary)

# save the workbook
excel_file <- "excel_output/Comprehensive_Model_Analysis_with_MDS.xlsx"
openxlsx::saveWorkbook(wb, excel_file, overwrite = TRUE)
cat("\nExcel file saved:", excel_file, "\n")

# Generate comprehensive report 

sink("visual_analysis/Comprehensive_Analysis_Report_with_MDS.txt")

cat("COMPREHENSIVE MODEL ANALYSIS REPORT\n")
cat("ML Models + Bayesian Models on SAME 5-Fold CV\n")
cat("Date:", Sys.Date(), "\n")

cat(" EXECUTIVE SUMMARY\n")
cat("   Total models evaluated:", length(all_models_to_run), "\n")
cat("   ML Models:", length(ml_models_to_run), "\n")
cat("   Bayesian Models:", length(bayesian_models_to_run), "\n")

cat(" DATA SUMMARY\n")
cat("   Original data rows:", nrow(df), "\n")
cat("   Control samples:", sum(df$Disease_bin == "Control"), "\n")
cat("   Patient samples (AML+HL+NHL+MDS):", sum(df$Disease_bin == "Patient"), "\n")
cat("   Augmented dataset size:", nrow(augmented_df), "\n")
cat("   Synthetic samples per class:", n_synthetic_per_class, "\n\n")

cat(" TOP PERFORMING MODELS\n")
if (nrow(model_summary) > 0) {
  cat("   Overall Best Model:", model_summary$Model[1], 
      "(Score:", round(model_summary$Overall_Score[1], 3), ")\n")
  cat("   Best by MCC:", model_summary$Model[which.max(model_summary$MCC)],
      "(MCC:", round(max(model_summary$MCC), 3), ")\n")
  cat("   Best by AUC:", model_summary$Model[which.max(model_summary$AUC)],
      "(AUC:", round(max(model_summary$AUC), 3), ")\n")
}
if (nrow(ml_summary) > 0) {
  cat("   Best ML Model:", ml_summary$Model[1], 
      "(MCC:", round(ml_summary$MCC[1], 3), ")\n")
}
if (nrow(bayesian_summary) > 0) {
  cat("   Best Bayesian Model:", bayesian_summary$Model[1], 
      "(MCC:", round(bayesian_summary$MCC[1], 3), ")\n")
}
cat("\n")

cat(" KEY FINDINGS\n")
if (nrow(model_summary) > 0) {
  # Calculate performance ranges
  mcc_range <- range(model_summary$MCC, na.rm = TRUE)
  auc_range <- range(model_summary$AUC, na.rm = TRUE)
  
  cat("   MCC ranges from", round(mcc_range[1], 3), "to", round(mcc_range[2], 3), "\n")
  cat("   AUC ranges from", round(auc_range[1], 3), "to", round(auc_range[2], 3), "\n")
  
  # if Bayesian models outperform ML
  ml_avg <- mean(ml_summary$MCC, na.rm = TRUE)
  bayes_avg <- mean(bayesian_summary$MCC, na.rm = TRUE)
  
  if (bayes_avg > ml_avg) {
    cat("   Bayesian models slightly outperform ML models on average (MCC:", 
        round(bayes_avg, 3), "vs", round(ml_avg, 3), ")\n")
  } else {
    cat("   ML models slightly outperform Bayesian models on average (MCC:", 
        round(ml_avg, 3), "vs", round(bayes_avg, 3), ")\n")
  }
}
cat("\n")

cat(" STATISTICAL COMPARISON\n")
if (exists("t_test_result")) {
  cat("   t-test p-value:", round(t_test_result$p.value, 4), "\n")
  cat("   Wilcoxon test p-value:", round(wilcox_test_result$p.value, 4), "\n")
  if (t_test_result$p.value < 0.05) {
    cat("   Significant difference between ML and Bayesian models (p < 0.05)\n")
  } else {
    cat("   No significant difference between ML and Bayesian models\n")
  }
}
cat("\n")

cat("   Excel Output:\n")
cat("     - Comprehensive_Model_Analysis_with_MDS.xlsx: All results\n")
cat("     - Contains", length(wb$sheet_names), "worksheets with detailed analysis\n")
cat("   Visual Analysis:\n")
cat("     - performance_boxplots.png: Distribution of metrics\n")
cat("     - performance_heatmap.png: Heatmap of model performance\n")
cat("     - ml_vs_bayesian.png: Comparison of model types\n")
cat("     - model_rankings.png: Ranking analysis\n")
cat("     - metric_correlation.png: Correlation between metrics\n")
cat("\n")

if (nrow(model_summary) > 0) {
  top_3 <- head(model_summary, 3)
  cat("   Based on comprehensive analysis, the top 3 models are:\n")
  for (i in 1:nrow(top_3)) {
    cat("   ", i, ".", top_3$Model[i], 
        "(Overall Score:", round(top_3$Overall_Score[i], 3),
        ", MCC:", round(top_3$MCC[i], 3),
        ", AUC:", round(top_3$AUC[i], 3), ")\n")
  }
  
  cat("\n   For production use, consider:\n")
  cat("   -", top_3$Model[1], "for best overall performance\n")
  cat("   -", model_summary$Model[which.max(model_summary$MCC)], 
      "for highest MCC\n")
  cat("   -", model_summary$Model[which.max(model_summary$AUC)], 
      "for highest AUC\n")
}

sink()

# Final output summary
cat("Key outputs:\n")
cat(" Single Excel file with", length(wb$sheet_names), "worksheets\n")
cat(" Comprehensive visual analysis in 'visual_analysis/' folder\n")
cat(" Statistical comparisons\n")
cat(" Model rankings and benchmarking\n")
cat("\nTop 5 models overall:\n")
print(head(model_summary[, c("Model", "Overall_Score", "MCC", "AUC", "Overall_Rank")], 5))

cat("\nPerformance comparison (ML vs Bayesian):\n")
print(model_type_summary[, c("Model_Type", "Count", "Avg_MCC", "Avg_AUC", "Best_Model")])

cat("\nAll results in: excel_output/Comprehensive_Model_Analysis_with_MDS.xlsx\n")
cat("Report saved as: visual_analysis/Comprehensive_Analysis_Report_with_MDS.txt\n")

# Summary of data inclusion
cat("\n=== DATA INCLUSION SUMMARY ===\n")
disease_counts <- table(df$Disease)
cat("Disease distribution in original data:\n")
for(disease in names(disease_counts)) {
  cat("  ", disease, ":", disease_counts[disease], "\n")
}
cat("\nBinary classification:\n")
cat("  Control:", sum(df$Disease_bin == "Control"), "\n")
cat("  Patient (AML+HL+NHL+MDS):", sum(df$Disease_bin == "Patient"), "\n")
cat("Total samples:", nrow(df), "\n")