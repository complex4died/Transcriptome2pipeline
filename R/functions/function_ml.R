# ==============================================================================
# Module 04: Machine Learning Feature Selection & Diagnostic Modeling (R)
# ==============================================================================

suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(glmnet)
  library(randomForest)
  library(pROC)
})

#' Extract key module genes from Rebuild/R run_wgcna() output
extract_wgcna_key_genes <- function(wgcna_res, trait_col = NULL) {
  if (is.null(wgcna_res)) return(character(0))
  if (!is.null(wgcna_res$key_module_genes)) return(wgcna_res$key_module_genes)

  if (!is.null(wgcna_res$module_trait_cor) && !is.null(wgcna_res$module_colors) && !is.null(wgcna_res$dat_expr)) {
    cor_mat <- wgcna_res$module_trait_cor
    col_idx <- if (!is.null(trait_col) && trait_col %in% colnames(cor_mat)) trait_col else 1
    cor_vec <- cor_mat[, col_idx]
    # Exclude grey module if other modules exist
    non_grey <- setdiff(names(cor_vec), "MEgrey")
    if (length(non_grey) > 0) cor_vec <- cor_vec[non_grey]
    best_me <- names(which.max(abs(cor_vec)))
    best_color <- sub("^ME", "", best_me)
    gene_names <- colnames(wgcna_res$dat_expr)
    return(gene_names[wgcna_res$module_colors == best_color])
  }
  character(0)
}

#' Run Machine Learning Feature Selection (LASSO, RF, SVM, XGBoost) & Diagnostic Modeling
#'
#' @param expr_data Either a log2 expression matrix (genes x samples) OR a list(norm_expr = ..., meta = ...)
#' @param sample_info Sample metadata data.frame (optional if expr_data is a list with $meta)
#' @param candidate_genes Optional character vector of candidate genes (e.g. DEGs or DEGs ∩ WGCNA)
#' @param deg_res Optional output from run_deg() (used if candidate_genes is NULL)
#' @param wgcna_res Optional output from run_wgcna() (used to intersect with DEGs if candidate_genes is NULL)
#' @param sample_col Sample ID column name in sample_info (default "Sample_ID")
#' @param group_col Group column name in sample_info (default "Groups")
#' @param case_group Positive/case group name (default "sepsis")
#' @param control_group Control/baseline group name (default "healthy")
#' @param out_dir Output directory for tables and PDF plots (default "results_ml")
#' @param train_ratio Stratified train split ratio (default 0.7)
#' @param cv_folds K-fold cross-validation folds (default 5)
#' @param top_features_per_algo Top N features from RF/SVM/XGBoost (default 10)
#' @param diagnostic_models Character vector of diagnostic models to benchmark
#' @param cfg Optional YAML config list (overrides defaults if provided)
#' @return A list with candidate_genes, lasso_genes, rf_genes, svm_genes, xgb_genes, biomarkers, auc, best_model, diagnostic_metrics
run_machine_learning <- function(
    expr_data,
    sample_info = NULL,
    candidate_genes = NULL,
    deg_res = NULL,
    wgcna_res = NULL,
    sample_col = "Sample_ID",
    group_col = "Groups",
    case_group = "sepsis",
    control_group = "healthy",
    out_dir = "results_ml",
    train_ratio = 0.7,
    cv_folds = 5,
    top_features_per_algo = 10,
    diagnostic_models = c("logistic", "ridge", "elastic_net", "random_forest",
                          "svm_rbf", "lda", "naive_bayes", "knn", "mlp", "xgboost"),
    plot_individual_roc = TRUE,
    plot_calibration = TRUE,
    plot_dca = TRUE,
    plot_shap = TRUE,
    cfg = NULL
) {
  message(">>> [04_ml] Starting Machine Learning Feature Selection & Diagnostic Modeling...")

  # Support passing cfg list as in Transcriptome2Reset
  if (!is.null(cfg)) {
    if (!is.null(cfg$output$subdirs$ml)) out_dir <- cfg$output$subdirs$ml
    if (!is.null(cfg$data$sample_col)) sample_col <- cfg$data$sample_col
    if (!is.null(cfg$data$group_col)) group_col <- cfg$data$group_col
    if (!is.null(cfg$data$case_group)) case_group <- cfg$data$case_group
    if (!is.null(cfg$data$control_group)) control_group <- cfg$data$control_group
    if (!is.null(cfg$ml$train_ratio)) train_ratio <- cfg$ml$train_ratio
    if (!is.null(cfg$ml$cv_folds)) cv_folds <- cfg$ml$cv_folds
    if (!is.null(cfg$ml$top_features_per_algo)) top_features_per_algo <- cfg$ml$top_features_per_algo
    if (!is.null(cfg$ml$diagnostic_models)) diagnostic_models <- cfg$ml$diagnostic_models
    if (!is.null(cfg$ml$plot_individual_roc)) plot_individual_roc <- cfg$ml$plot_individual_roc
    if (!is.null(cfg$ml$plot_calibration)) plot_calibration <- cfg$ml$plot_calibration
    if (!is.null(cfg$ml$plot_dca)) plot_dca <- cfg$ml$plot_dca
    if (!is.null(cfg$ml$plot_shap)) plot_shap <- cfg$ml$plot_shap
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  # Unpack expr_data (accepts matrix directly or list(norm_expr, meta))
  if (is.list(expr_data) && !is.data.frame(expr_data) && !is.null(expr_data$norm_expr)) {
    norm_expr <- as.matrix(expr_data$norm_expr)
    meta <- if (!is.null(sample_info)) as.data.frame(sample_info) else as.data.frame(expr_data$meta)
  } else {
    norm_expr <- as.matrix(expr_data)
    if (is.null(sample_info)) stop("sample_info must be provided when expr_data is a matrix.")
    meta <- as.data.frame(sample_info)
  }

  # Align samples between norm_expr and meta
  common_samples <- intersect(colnames(norm_expr), meta[[sample_col]])
  if (length(common_samples) == 0) {
    stop("No overlapping sample IDs between expression matrix columns and sample_info$", sample_col)
  }
  norm_expr <- norm_expr[, common_samples, drop = FALSE]
  meta <- meta[match(common_samples, meta[[sample_col]]), , drop = FALSE]

  # 1. Determine Candidate Genes
  if (is.null(candidate_genes) || length(candidate_genes) == 0) {
    deg_genes <- character(0)
    if (!is.null(deg_res)) {
      if (!is.null(deg_res$sig_genes)) deg_genes <- deg_res$sig_genes
      else if (!is.null(deg_res$table) && exists("get_sig_genes")) deg_genes <- get_sig_genes(deg_res$table, direction = "both")
    }
    wgcna_genes <- extract_wgcna_key_genes(wgcna_res, trait_col = group_col)

    message(sprintf("DEG significant genes: %d | WGCNA key module genes: %d",
                    length(deg_genes), length(wgcna_genes)))

    if (length(deg_genes) > 0 && length(wgcna_genes) > 0) {
      candidate_genes <- intersect(deg_genes, wgcna_genes)
      message(sprintf("Intersection (DEGs ∩ WGCNA): %d genes.", length(candidate_genes)))
    }
    if (length(candidate_genes) < 3) {
      if (length(deg_genes) >= 3) {
        candidate_genes <- deg_genes[1:min(100, length(deg_genes))]
      } else {
        warning("Fewer than 3 candidate genes available. Using top 50 variance genes.")
        candidate_genes <- names(sort(apply(norm_expr, 1, var), decreasing = TRUE))[1:min(50, nrow(norm_expr))]
      }
    }
  }

  candidate_genes <- intersect(candidate_genes, rownames(norm_expr))
  message(sprintf("Final candidate feature set size: %d genes.", length(candidate_genes)))
  write.csv(data.frame(gene_symbol = candidate_genes),
            file.path(out_dir, "candidate_genes_input.csv"), row.names = FALSE, quote = FALSE)

  # 2. Prepare Feature Matrix X and Target Y
  X <- t(norm_expr[candidate_genes, , drop = FALSE])
  Y_raw <- as.character(meta[[group_col]])
  keep_idx <- Y_raw %in% c(case_group, control_group)
  if (sum(keep_idx) < length(Y_raw)) {
    warning(sprintf("Filtered out %d samples not matching '%s' or '%s'.",
                    length(Y_raw) - sum(keep_idx), case_group, control_group))
    X <- X[keep_idx, , drop = FALSE]
    Y_raw <- Y_raw[keep_idx]
  }
  Y_bin <- as.numeric(Y_raw == case_group)
  Y_factor <- factor(ifelse(Y_bin == 1, "Case", "Control"), levels = c("Control", "Case"))

  # 3. Algorithm 1: LASSO
  message("Running LASSO (glmnet) with cross-validation...")
  cv_lasso <- tryCatch({
    glmnet::cv.glmnet(x = as.matrix(X), y = Y_bin, family = "binomial", alpha = 1, nfolds = cv_folds)
  }, error = function(e) {
    warning("LASSO cv.glmnet error: ", e$message)
    NULL
  })

  lasso_genes <- character(0)
  if (!is.null(cv_lasso)) {
    lasso_pdf <- file.path(out_dir, "lasso_cv_trajectory.pdf")
    pdf(lasso_pdf, width = 6.5, height = 5)
    plot(cv_lasso)
    title("LASSO Cross-Validation Lambda Selection", line = 2.5)
    dev.off()

    coef_min <- coef(cv_lasso, s = "lambda.min")
    coef_df <- data.frame(gene_symbol = rownames(coef_min), coefficient = as.numeric(coef_min)) %>%
      dplyr::filter(gene_symbol != "(Intercept)" & coefficient != 0) %>%
      dplyr::arrange(desc(abs(coefficient)))
    lasso_genes <- coef_df$gene_symbol
    write.csv(coef_df, file.path(out_dir, "lasso_selected_genes.csv"), row.names = FALSE, quote = FALSE)
    message(sprintf("LASSO selected %d non-zero feature genes at lambda.min.", length(lasso_genes)))
  }

  # 4. Algorithm 2: Random Forest
  message("Running Random Forest for feature importance ranking...")
  rf_model <- tryCatch({
    randomForest::randomForest(x = as.data.frame(X), y = Y_factor, ntree = 500, importance = TRUE)
  }, error = function(e) {
    warning("Random Forest error: ", e$message)
    NULL
  })

  rf_genes <- character(0)
  if (!is.null(rf_model)) {
    imp <- randomForest::importance(rf_model)
    imp_col <- if ("MeanDecreaseGini" %in% colnames(imp)) "MeanDecreaseGini" else colnames(imp)[1]
    rf_imp_df <- data.frame(gene_symbol = rownames(imp), importance = imp[, imp_col]) %>%
      dplyr::arrange(desc(importance))
    top_k <- min(top_features_per_algo, nrow(rf_imp_df))
    rf_genes <- rf_imp_df$gene_symbol[1:top_k]
    write.csv(rf_imp_df, file.path(out_dir, "random_forest_importance.csv"), row.names = FALSE, quote = FALSE)

    p_rf <- ggplot(rf_imp_df[1:top_k, ], aes(x = reorder(gene_symbol, importance), y = importance)) +
      geom_bar(stat = "identity", fill = "#00468BB2", width = 0.65) +
      coord_flip() +
      labs(title = sprintf("Top %d Random Forest Features", top_k), x = "Gene Symbol", y = imp_col) +
      theme_bw(base_size = 11) +
      theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(out_dir, "random_forest_importance.pdf"), plot = p_rf, width = 6.5, height = 5)
  }

  # 5. Algorithm 3: Linear SVM
  svm_genes <- character(0)
  if (requireNamespace("e1071", quietly = TRUE)) {
    message("Running Support Vector Machine (Linear SVM) feature ranking...")
    svm_fit <- tryCatch({
      e1071::svm(x = as.matrix(X), y = Y_factor, kernel = "linear", scale = TRUE)
    }, error = function(e) NULL)
    if (!is.null(svm_fit) && !is.null(svm_fit$coefs)) {
      weights <- as.vector(t(svm_fit$coefs) %*% svm_fit$SV)
      names(weights) <- colnames(X)
      svm_df <- data.frame(gene_symbol = names(weights), weight = abs(weights)) %>%
        dplyr::arrange(desc(weight))
      top_k <- min(top_features_per_algo, nrow(svm_df))
      svm_genes <- svm_df$gene_symbol[1:top_k]
      write.csv(svm_df, file.path(out_dir, "svm_feature_weights.csv"), row.names = FALSE, quote = FALSE)
      message(sprintf("SVM ranking selected top %d features.", length(svm_genes)))
    }
  }

  # 5b. Algorithm 4: XGBoost Feature Importance
  xgb_genes <- character(0)
  if (requireNamespace("xgboost", quietly = TRUE)) {
    message("Running XGBoost for feature importance ranking...")
    xgb_fit <- tryCatch({
      dmat <- xgboost::xgb.DMatrix(data = as.matrix(X), label = Y_bin)
      xgboost::xgb.train(
        params = list(objective = "binary:logistic", max_depth = 3, eta = 0.1),
        data = dmat, nrounds = 50, verbose = 0
      )
    }, error = function(e) NULL)
    if (!is.null(xgb_fit)) {
      xgb_imp <- tryCatch(xgboost::xgb.importance(feature_names = colnames(X), model = xgb_fit), error = function(e) NULL)
      if (!is.null(xgb_imp) && nrow(xgb_imp) > 0) {
        xgb_imp_df <- as.data.frame(xgb_imp) %>%
          dplyr::rename(gene_symbol = Feature) %>%
          dplyr::arrange(dplyr::desc(Gain))
        top_k <- min(top_features_per_algo, nrow(xgb_imp_df))
        xgb_genes <- xgb_imp_df$gene_symbol[1:top_k]
        write.csv(xgb_imp_df, file.path(out_dir, "xgboost_feature_importance.csv"), row.names = FALSE, quote = FALSE)
        p_xgb <- ggplot(xgb_imp_df[1:top_k, ], aes(x = reorder(gene_symbol, Gain), y = Gain)) +
          geom_bar(stat = "identity", fill = "#E64B35CC", width = 0.65) +
          coord_flip() +
          labs(title = sprintf("Top %d XGBoost Features (Gain)", top_k), x = "Gene Symbol", y = "Gain") +
          theme_bw(base_size = 11) +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
        ggsave(file.path(out_dir, "xgboost_feature_importance.pdf"), plot = p_xgb, width = 6.5, height = 5)
      }
    }
  }

  # 6. Consensus Biomarkers
  core_biomarkers <- intersect(lasso_genes, rf_genes)
  if (length(core_biomarkers) == 0) {
    core_biomarkers <- unique(c(lasso_genes[1:min(3, length(lasso_genes))],
                                rf_genes[1:min(3, length(rf_genes))]))
  }
  message("=================================================================")
  message(sprintf(">>> Final Consensus Biomarkers (%d genes): %s",
                  length(core_biomarkers), paste(core_biomarkers, collapse = ", ")))
  message("=================================================================")
  write.csv(data.frame(biomarker = core_biomarkers),
            file.path(out_dir, "final_consensus_biomarkers.csv"), row.names = FALSE, quote = FALSE)

  # 7. Diagnostic Modeling & Multi-Algorithm Evaluation
  diag_res <- NULL
  if (length(core_biomarkers) >= 1) {
    diag_res <- run_diagnostic_modeling(
      X_all = X[, core_biomarkers, drop = FALSE],
      Y_bin = Y_bin,
      out_dir = out_dir,
      diagnostic_models = diagnostic_models,
      train_ratio = train_ratio,
      cv_folds = cv_folds,
      plot_individual_roc = plot_individual_roc,
      plot_calibration = plot_calibration,
      plot_dca = plot_dca,
      plot_shap = plot_shap
    )
  }

  list(
    candidate_genes = candidate_genes,
    lasso_genes = lasso_genes,
    rf_genes = rf_genes,
    svm_genes = svm_genes,
    xgb_genes = xgb_genes,
    biomarkers = core_biomarkers,
    auc = if (!is.null(diag_res)) diag_res$best_cv_auc else NA,
    diagnostic_metrics = if (!is.null(diag_res)) diag_res$metrics else NULL,
    best_model = if (!is.null(diag_res)) diag_res$best_model else NA
  )
}

# ==============================================================================
# Diagnostic Modeling Helpers
# ==============================================================================

create_stratified_split <- function(y_bin, train_ratio = 0.7) {
  idx_pos <- which(y_bin == 1)
  idx_neg <- which(y_bin == 0)
  n_train_pos <- max(2, min(length(idx_pos) - 1, floor(length(idx_pos) * train_ratio)))
  n_train_neg <- max(2, min(length(idx_neg) - 1, floor(length(idx_neg) * train_ratio)))
  train_idx <- sort(c(sample(idx_pos, n_train_pos), sample(idx_neg, n_train_neg)))
  list(train = train_idx, test = setdiff(seq_along(y_bin), train_idx))
}

create_stratified_folds <- function(y_bin, k = 5) {
  k <- max(2, min(k, sum(y_bin == 1), sum(y_bin == 0)))
  folds <- integer(length(y_bin))
  for (cls in c(0, 1)) {
    idx <- sample(which(y_bin == cls))
    folds[idx] <- rep(seq_len(k), length.out = length(idx))
  }
  folds
}

train_predict_diagnostic_model <- function(model_name, X_train, y_train, X_test) {
  df_train <- as.data.frame(X_train)
  df_test <- as.data.frame(X_test)
  y_factor <- factor(ifelse(y_train == 1, "Case", "Control"), levels = c("Control", "Case"))

  means <- colMeans(X_train)
  sds <- apply(X_train, 2, sd)
  sds[is.na(sds) | sds == 0] <- 1
  X_train_sc <- scale(X_train, center = means, scale = sds)
  X_test_sc <- scale(X_test, center = means, scale = sds)

  probs <- tryCatch({
    if (model_name == "logistic") {
      df_tr <- df_train; df_tr$target <- y_train
      fit <- suppressWarnings(glm(target ~ ., data = df_tr, family = binomial()))
      as.numeric(suppressWarnings(predict(fit, newdata = df_test, type = "response")))
    } else if (model_name %in% c("ridge", "elastic_net")) {
      if (ncol(X_train_sc) < 2) return(NULL)
      alpha_val <- if (model_name == "ridge") 0 else 0.5
      nfolds_inner <- max(3, min(5, sum(y_train == 1), sum(y_train == 0)))
      fit <- glmnet::cv.glmnet(x = as.matrix(X_train_sc), y = y_train,
                               family = "binomial", alpha = alpha_val, nfolds = nfolds_inner)
      as.numeric(predict(fit, newx = as.matrix(X_test_sc), s = "lambda.min", type = "response"))
    } else if (model_name == "random_forest") {
      fit <- randomForest::randomForest(x = df_train, y = y_factor, ntree = 500)
      as.numeric(predict(fit, newdata = df_test, type = "prob")[, "Case"])
    } else if (model_name == "svm_rbf") {
      if (!requireNamespace("e1071", quietly = TRUE)) return(NULL)
      fit <- e1071::svm(x = X_train_sc, y = y_factor, kernel = "radial", probability = TRUE)
      pred <- predict(fit, newdata = X_test_sc, probability = TRUE)
      as.numeric(attr(pred, "probabilities")[, "Case"])
    } else if (model_name == "lda") {
      if (!requireNamespace("MASS", quietly = TRUE)) return(NULL)
      fit <- suppressWarnings(MASS::lda(x = X_train_sc, grouping = y_factor))
      as.numeric(predict(fit, newdata = X_test_sc)$posterior[, "Case"])
    } else if (model_name == "naive_bayes") {
      if (!requireNamespace("e1071", quietly = TRUE)) return(NULL)
      fit <- e1071::naiveBayes(x = df_train, y = y_factor)
      as.numeric(predict(fit, newdata = df_test, type = "raw")[, "Case"])
    } else if (model_name == "knn") {
      if (!requireNamespace("caret", quietly = TRUE)) return(NULL)
      k_val <- min(5, max(1, floor(nrow(X_train_sc) / 3)))
      if (k_val %% 2 == 0 && k_val > 1) k_val <- k_val - 1
      fit <- caret::knn3(x = X_train_sc, y = y_factor, k = k_val)
      as.numeric(predict(fit, newdata = X_test_sc, type = "prob")[, "Case"])
    } else if (model_name == "mlp") {
      if (!requireNamespace("nnet", quietly = TRUE)) return(NULL)
      df_tr <- as.data.frame(X_train_sc); df_tr$target <- y_factor
      fit <- nnet::nnet(target ~ ., data = df_tr, size = 4, decay = 0.01, maxit = 300, trace = FALSE)
      as.numeric(predict(fit, newdata = as.data.frame(X_test_sc), type = "raw"))
    } else if (model_name == "xgboost") {
      if (!requireNamespace("xgboost", quietly = TRUE)) return(NULL)
      dtrain <- xgboost::xgb.DMatrix(data = as.matrix(X_train), label = y_train)
      dtest <- xgboost::xgb.DMatrix(data = as.matrix(X_test))
      fit <- xgboost::xgb.train(params = list(objective = "binary:logistic", max_depth = 3, eta = 0.1),
                                data = dtrain, nrounds = 50, verbose = 0)
      as.numeric(predict(fit, dtest))
    } else {
      NULL
    }
  }, error = function(e) {
    warning(sprintf("Diagnostic model '%s' failed: %s", model_name, e$message))
    NULL
  })

  if (!is.null(probs)) probs <- pmin(pmax(probs, 1e-6), 1 - 1e-6)
  probs
}

compute_diagnostic_metrics <- function(y_true, probs, threshold = 0.5) {
  roc_obj <- pROC::roc(y_true, probs, quiet = TRUE)
  auc_val <- as.numeric(pROC::auc(roc_obj))
  ci_val <- tryCatch(as.numeric(pROC::ci.auc(roc_obj, quiet = TRUE)), error = function(e) c(NA, auc_val, NA))

  pred_cls <- ifelse(probs >= threshold, 1, 0)
  tp <- sum(pred_cls == 1 & y_true == 1)
  tn <- sum(pred_cls == 0 & y_true == 0)
  fp <- sum(pred_cls == 1 & y_true == 0)
  fn <- sum(pred_cls == 0 & y_true == 1)

  acc <- (tp + tn) / length(y_true)
  sens <- if ((tp + fn) > 0) tp / (tp + fn) else NA
  spec <- if ((tn + fp) > 0) tn / (tn + fp) else NA
  prec <- if ((tp + fp) > 0) tp / (tp + fp) else NA
  f1 <- if (!is.na(prec) && !is.na(sens) && (prec + sens) > 0) 2 * prec * sens / (prec + sens) else 0
  brier <- mean((probs - y_true)^2)

  list(
    roc_obj = roc_obj,
    metrics = data.frame(
      AUC = round(auc_val, 4), AUC_CI_Low = round(ci_val[1], 4), AUC_CI_High = round(ci_val[3], 4),
      Accuracy = round(acc, 4), Sensitivity = round(sens, 4), Specificity = round(spec, 4),
      Precision = round(prec, 4), F1_Score = round(f1, 4), Brier_Score = round(brier, 4),
      stringsAsFactors = FALSE
    )
  )
}

run_diagnostic_modeling <- function(
    X_all, Y_bin, out_dir = "results_ml",
    diagnostic_models = c("logistic", "ridge", "elastic_net", "random_forest",
                          "svm_rbf", "lda", "naive_bayes", "knn", "mlp", "xgboost"),
    train_ratio = 0.7, cv_folds = 5,
    plot_individual_roc = TRUE, plot_calibration = TRUE, plot_dca = TRUE, plot_shap = TRUE
) {
  message(">>> Running Multi-Model Diagnostic Benchmark & Evaluation...")
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  split_idx <- create_stratified_split(Y_bin, train_ratio = train_ratio)
  X_train <- X_all[split_idx$train, , drop = FALSE]; y_train <- Y_bin[split_idx$train]
  X_test <- X_all[split_idx$test, , drop = FALSE];   y_test <- Y_bin[split_idx$test]

  message(sprintf("Stratified split: Train = %d (Case=%d, Ctrl=%d) | Test = %d (Case=%d, Ctrl=%d)",
                  length(y_train), sum(y_train == 1), sum(y_train == 0),
                  length(y_test), sum(y_test == 1), sum(y_test == 0)))

  folds <- create_stratified_folds(Y_bin, k = cv_folds)
  metrics_list <- list()
  cv_probs_map <- list()

  for (m in diagnostic_models) {
    oof_probs <- rep(NA_real_, length(Y_bin))
    ok_cv <- TRUE
    for (f in sort(unique(folds))) {
      val_mask <- (folds == f)
      p_val <- train_predict_diagnostic_model(m, X_all[!val_mask, , drop = FALSE], Y_bin[!val_mask], X_all[val_mask, , drop = FALSE])
      if (is.null(p_val)) { ok_cv <- FALSE; break }
      oof_probs[val_mask] <- p_val
    }
    if (ok_cv && !any(is.na(oof_probs))) {
      cv_eval <- compute_diagnostic_metrics(Y_bin, oof_probs)
      metrics_list[[paste0(m, "_cv")]] <- cbind(Model = m, Split = sprintf("%dFold_CV", length(unique(folds))), cv_eval$metrics)
      cv_probs_map[[m]] <- oof_probs
    }
    p_test <- train_predict_diagnostic_model(m, X_train, y_train, X_test)
    if (!is.null(p_test)) {
      test_eval <- compute_diagnostic_metrics(y_test, p_test)
      metrics_list[[paste0(m, "_test")]] <- cbind(Model = m, Split = "Test", test_eval$metrics)
    }
  }

  if (length(metrics_list) == 0) return(NULL)
  metrics_df <- dplyr::bind_rows(metrics_list) %>% dplyr::arrange(Split, dplyr::desc(AUC))
  write.csv(metrics_df, file.path(out_dir, "diagnostic_model_metrics.csv"), row.names = FALSE, quote = FALSE)

  cv_only <- metrics_df %>% dplyr::filter(Split != "Test") %>% dplyr::arrange(dplyr::desc(AUC))
  best_model <- cv_only$Model[1]
  best_cv_auc <- cv_only$AUC[1]
  message(sprintf(">>> Best Diagnostic Model (CV): %s (AUC = %.4f)", best_model, best_cv_auc))

  if (!is.null(cv_probs_map[[best_model]])) {
    pred_df <- data.frame(sample_id = rownames(X_all), true_label = Y_bin,
                          pred_prob = round(cv_probs_map[[best_model]], 5),
                          pred_class = ifelse(cv_probs_map[[best_model]] >= 0.5, 1, 0))
    write.csv(pred_df, file.path(out_dir, "diagnostic_best_model_predictions.csv"), row.names = FALSE, quote = FALSE)
  }

  if (length(cv_probs_map) >= 1) {
    plot_multi_roc(cv_probs_map, Y_bin, file.path(out_dir, "diagnostic_roc_comparison.pdf"),
                   title = sprintf("Diagnostic Models ROC Comparison (%d-Fold CV)", length(unique(folds))))
  }
  plot_model_comparison_bar(cv_only, file.path(out_dir, "diagnostic_model_comparison.pdf"))
  if (isTRUE(plot_calibration) && length(cv_probs_map) >= 1) {
    plot_calibration_curve(cv_probs_map[head(cv_only$Model, 4)], Y_bin, file.path(out_dir, "diagnostic_calibration_curve.pdf"))
  }
  if (isTRUE(plot_dca) && length(cv_probs_map) >= 1) {
    plot_dca_curve(cv_probs_map[head(cv_only$Model, 4)], Y_bin, file.path(out_dir, "diagnostic_dca_curve.pdf"))
  }
  if (isTRUE(plot_individual_roc) && ncol(X_all) >= 1) {
    plot_individual_biomarker_roc(X_all, Y_bin, file.path(out_dir, "biomarker_individual_roc.pdf"))
  }
  if (isTRUE(plot_shap) && requireNamespace("xgboost", quietly = TRUE) && ncol(X_all) >= 1) {
    plot_xgboost_shap(X_all, Y_bin, out_dir)
  }

  list(metrics = metrics_df, best_model = best_model, best_cv_auc = best_cv_auc)
}

plot_multi_roc <- function(probs_map, y_true, out_pdf, title = "ROC Comparison") {
  roc_df <- dplyr::bind_rows(lapply(names(probs_map), function(m) {
    r <- pROC::roc(y_true, probs_map[[m]], quiet = TRUE)
    data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities,
               Model = sprintf("%s (AUC = %.3f)", m, as.numeric(pROC::auc(r))), stringsAsFactors = FALSE) %>%
      dplyr::arrange(FPR, TPR)
  }))
  p <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Model)) +
    geom_line(linewidth = 1.0) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(title = title, x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
    theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(out_pdf, plot = p, width = 8, height = 5.5)
}

plot_model_comparison_bar <- function(cv_df, out_pdf) {
  metric_cols <- c("AUC", "Accuracy", "Sensitivity", "Specificity", "F1_Score")
  plot_df <- dplyr::bind_rows(lapply(metric_cols, function(col_name) {
    data.frame(Model = cv_df$Model, Metric = col_name, Value = cv_df[[col_name]], stringsAsFactors = FALSE)
  }))
  p <- ggplot(plot_df, aes(x = reorder(Model, Value), y = Value, fill = Metric)) +
    geom_col(position = position_dodge(width = 0.8), width = 0.7) +
    coord_flip() + ylim(0, 1.05) +
    labs(title = "Diagnostic Model Performance Comparison (CV)", x = "Model", y = "Score") +
    theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(out_pdf, plot = p, width = 8.5, height = 5.5)
}

plot_calibration_curve <- function(probs_map, y_true, out_pdf, n_bins = 5) {
  cal_df <- dplyr::bind_rows(lapply(names(probs_map), function(m) {
    p <- probs_map[[m]]; brier <- mean((p - y_true)^2)
    breaks <- unique(quantile(p, probs = seq(0, 1, length.out = n_bins + 1)))
    if (length(breaks) < 3) breaks <- seq(0, 1, length.out = min(n_bins + 1, 4))
    bins <- cut(p, breaks = breaks, include.lowest = TRUE)
    data.frame(prob = p, y = y_true, bin = bins) %>%
      dplyr::group_by(bin) %>%
      dplyr::summarise(mean_pred = mean(prob), obs_frac = mean(y), .groups = "drop") %>%
      dplyr::mutate(Model = sprintf("%s (Brier = %.3f)", m, brier))
  }))
  p <- ggplot(cal_df, aes(x = mean_pred, y = obs_frac, color = Model)) +
    geom_line(linewidth = 1.0) + geom_point(size = 2.5) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
    xlim(0, 1) + ylim(0, 1) +
    labs(title = "Diagnostic Calibration Curve", x = "Mean Predicted Probability", y = "Observed Fraction of Positives") +
    theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
}

plot_dca_curve <- function(probs_map, y_true, out_pdf) {
  thresholds <- seq(0.05, 0.95, by = 0.02)
  n <- length(y_true); prevalence <- mean(y_true)
  dca_list <- lapply(names(probs_map), function(m) {
    p <- probs_map[[m]]
    nb <- sapply(thresholds, function(pt) (sum(p >= pt & y_true == 1) / n) - (sum(p >= pt & y_true == 0) / n) * (pt / (1 - pt)))
    data.frame(Threshold = thresholds, NetBenefit = nb, Strategy = m, stringsAsFactors = FALSE)
  })
  dca_list[["Treat_All"]] <- data.frame(Threshold = thresholds, NetBenefit = sapply(thresholds, function(pt) prevalence - (1 - prevalence) * (pt / (1 - pt))), Strategy = "Treat All", stringsAsFactors = FALSE)
  dca_list[["Treat_None"]] <- data.frame(Threshold = thresholds, NetBenefit = 0, Strategy = "Treat None", stringsAsFactors = FALSE)
  p <- ggplot(dplyr::bind_rows(dca_list), aes(x = Threshold, y = NetBenefit, color = Strategy)) +
    geom_line(linewidth = 0.95) +
    coord_cartesian(ylim = c(-0.05, max(prevalence + 0.05, 0.5))) +
    labs(title = "Decision Curve Analysis (DCA)", x = "High Risk Threshold Probability", y = "Net Benefit") +
    theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
}

plot_individual_biomarker_roc <- function(X_all, y_true, out_pdf) {
  roc_df <- dplyr::bind_rows(lapply(colnames(X_all), function(g) {
    r <- pROC::roc(y_true, as.numeric(X_all[, g]), quiet = TRUE)
    data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities,
               Biomarker = sprintf("%s (AUC = %.3f)", g, as.numeric(pROC::auc(r))), stringsAsFactors = FALSE) %>%
      dplyr::arrange(FPR, TPR)
  }))
  p <- ggplot(roc_df, aes(x = FPR, y = TPR, color = Biomarker)) +
    geom_line(linewidth = 1.0) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    labs(title = "Individual Biomarker Diagnostic ROC", x = "1 - Specificity", y = "Sensitivity") +
    theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
  ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
}

plot_xgboost_shap <- function(X_all, y_true, out_dir) {
  tryCatch({
    dmat <- xgboost::xgb.DMatrix(data = as.matrix(X_all), label = y_true)
    xgb_fit <- xgboost::xgb.train(params = list(objective = "binary:logistic", max_depth = 3, eta = 0.1),
                                  data = dmat, nrounds = 50, verbose = 0)
    shap_mat <- predict(xgb_fit, newdata = dmat, predcontrib = TRUE)
    gene_cols <- colnames(X_all)
    shap_genes <- shap_mat[, gene_cols, drop = FALSE]

    shap_df_out <- as.data.frame(shap_genes)
    shap_df_out$sample_id <- rownames(X_all); shap_df_out$true_label <- y_true
    write.csv(shap_df_out, file.path(out_dir, "xgboost_shap_values.csv"), row.names = FALSE, quote = FALSE)

    ordered_genes <- names(sort(colMeans(abs(shap_genes)), decreasing = FALSE))
    plot_df <- dplyr::bind_rows(lapply(gene_cols, function(g) {
      vals <- as.numeric(X_all[, g]); rng <- range(vals, na.rm = TRUE)
      scaled_val <- if (rng[2] > rng[1]) (vals - rng[1]) / (rng[2] - rng[1]) else rep(0.5, length(vals))
      data.frame(Gene = factor(g, levels = ordered_genes), SHAP = as.numeric(shap_genes[, g]),
                 FeatureValue = scaled_val, stringsAsFactors = FALSE)
    }))
    p <- ggplot(plot_df, aes(x = SHAP, y = Gene, color = FeatureValue)) +
      geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      geom_jitter(height = 0.18, width = 0, size = 2.4, alpha = 0.85) +
      scale_color_gradient(low = "#3B4992", high = "#EE0000", name = "Normalized\nExpression") +
      labs(title = "XGBoost TreeSHAP Summary (Diagnostic Biomarkers)",
           x = "SHAP Value (Impact on Case Log-Odds)", y = "Biomarker") +
      theme_bw(base_size = 11) + theme(plot.title = element_text(hjust = 0.5, face = "bold"))
    ggsave(file.path(out_dir, "xgboost_shap_summary.pdf"), plot = p,
           width = 7.5, height = max(4, 1.2 + 0.6 * length(gene_cols)))
  }, error = function(e) warning("XGBoost SHAP computation failed: ", e$message))
}
