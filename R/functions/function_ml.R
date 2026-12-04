# Binary transcriptomic classification. See README_ml.md for examples and migration.
# No packages are attached when this file is sourced.

.ml_require <- function(packages) {
  missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing)) stop("Install required packages: ", paste(missing, collapse = ", "), call. = FALSE)
}

.ml_matrix <- function(x) {
  x <- as.matrix(x)
  if (!is.numeric(x) || !length(x) || any(!is.finite(x)))
    stop("Expression data must be a nonempty numeric matrix with finite values.")
  for (ids in list(rownames(x), colnames(x))) {
    if (is.null(ids) || anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids))
      stop("Expression gene and sample names must be nonempty and unique.")
  }
  x
}

.ml_scalar <- function(x, name, lower, upper = Inf, integer = FALSE) {
  if (!is.numeric(x) || length(x) != 1L || !is.finite(x) || x < lower || x > upper ||
      (integer && x != floor(x))) stop("Invalid ", name, ".")
}

.ml_rng <- function() {
  if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE))
    get(".Random.seed", envir = .GlobalEnv) else NULL
}

.ml_restore_rng <- function(state) {
  if (is.null(state)) {
    if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) rm(".Random.seed", envir = .GlobalEnv)
  } else assign(".Random.seed", state, envir = .GlobalEnv)
}

#' Default, deliberately small tuning grids; each row is one candidate.
ml_default_grid <- function(model) {
  switch(model,
    logistic = data.frame(.config = 1L),
    lda = data.frame(.config = 1L),
    naive_bayes = data.frame(laplace = c(0, 1)),
    knn = data.frame(neighbors = c(3L, 5L)),
    mlp = data.frame(hidden_units = c(3L, 5L), penalty = 0.01, epochs = 200L),
    lasso = data.frame(penalty = c(0.01, 0.1, 1)),
    ridge = data.frame(penalty = c(0.01, 0.1, 1)),
    elastic_net = expand.grid(penalty = c(0.01, 0.1, 1), mixture = c(0.25, 0.75)),
    random_forest = data.frame(trees = 500L, min_n = c(2L, 5L)),
    svm_rbf = expand.grid(cost = c(0.1, 1, 10), rbf_sigma = c(0.01, 0.1)),
    xgboost = data.frame(trees = 100L, tree_depth = c(2L, 4L), learn_rate = 0.05),
    stop("Unsupported model: ", model))
}

.ml_grid <- function(model, grid) {
  defaults <- ml_default_grid(model)
  if (is.null(grid)) return(defaults)
  if (!is.data.frame(grid) || !nrow(grid) || anyDuplicated(names(grid)) ||
      any(!names(grid) %in% c(names(defaults), if (model == "random_forest") "mtry")))
    stop("Invalid tuning_grid for ", model, "; see ml_default_grid().")
  for (nm in setdiff(names(defaults), names(grid))) grid[[nm]] <- defaults[[nm]][1]
  for (nm in names(grid)) {
    values <- grid[[nm]]
    if (!is.numeric(values) || anyNA(values) || any(!is.finite(values)) ||
        (if (nm %in% c("mixture", "laplace")) any(values < 0) else any(values <= 0)) || (nm %in% c("mixture", "learn_rate") && any(values > 1)) ||
        (nm %in% c("trees", "tree_depth", "min_n", "mtry", "neighbors", "hidden_units", "epochs") && any(values != floor(values))))
      stop("Invalid tuning parameter ", nm, " for ", model, ".")
  }
  grid
}

.ml_dependencies <- function(backend, models, shap = FALSE) {
  packages <- c("rsample", "pROC")
  packages <- c(packages, if (backend == "tidymodels") c("recipes", "parsnip", "workflows")
              else c("mlr3", "mlr3learners", "mlr3pipelines"))
  if (any(models %in% c("lasso", "ridge", "elastic_net"))) packages <- c(packages, "glmnet")
  if ("random_forest" %in% models) packages <- c(packages, "ranger")
  if ("svm_rbf" %in% models) packages <- c(packages, if (backend == "tidymodels") "kernlab" else "e1071")
  if ("xgboost" %in% models) packages <- c(packages, "xgboost")
  if (any(models %in% c("lda", "naive_bayes")) && backend == "tidymodels") packages <- c(packages, "discrim")
  if ("lda" %in% models) packages <- c(packages, "MASS")
  if ("naive_bayes" %in% models) packages <- c(packages, if (backend == "tidymodels") "naivebayes" else "e1071")
  if ("knn" %in% models) packages <- c(packages, "kknn")
  if ("mlp" %in% models) packages <- c(packages, "nnet")
  if (shap) packages <- c(packages, "fastshap")
  .ml_require(unique(packages))
  if (backend == "mlr3" && "xgboost" %in% models &&
      utils::packageVersion("mlr3learners") >= "0.16.0" && utils::packageVersion("xgboost") < "3.2.0.1")
    stop("mlr3learners >= 0.16.0 requires xgboost >= 3.2.0.1. Update xgboost or omit that model; no fallback is performed.")
}

.ml_features <- function(x, meta, selector, max_features) {
  genes <- rownames(x)
  if (!is.null(selector)) {
    genes <- selector(expr_data = x, sample_info = meta)
    if (!is.character(genes) || !length(genes) || anyNA(genes) || anyDuplicated(genes) ||
        any(!genes %in% rownames(x)))
      stop("feature_selector must return unique gene names present in its training matrix.")
  }
  variances <- apply(x[genes, , drop = FALSE], 1L, stats::var)
  genes <- genes[is.finite(variances) & variances > 0]
  if (!length(genes)) stop("No nonconstant training features remain.")
  if (!is.null(max_features)) genes <- head(genes[order(-variances[genes], genes)], max_features)
  genes
}

.ml_frame <- function(x, genes) {
  df <- as.data.frame(t(x[genes, , drop = FALSE]), check.names = FALSE)
  # Stable synthetic names preserve symbols such as IL-6 / IL.6 without collisions.
  names(df) <- paste0("feature_", seq_along(genes))
  df
}

.ml_fit <- function(x, y, genes, backend, model, params, seed) {
  set.seed(seed)
  train <- .ml_frame(x, genes)
  train$.outcome <- factor(y, levels = c("Control", "Case"))
  if (model %in% c("lasso", "ridge", "elastic_net") && length(genes) < 2L)
    stop("glmnet requires at least two nonconstant training features.")
  if (model == "random_forest") {
    if (is.null(params$mtry)) params$mtry <- max(1L, floor(sqrt(length(genes))))
    if (params$mtry > length(genes)) stop("mtry exceeds the number of selected features.")
  }
  alpha <- switch(model, lasso = 1, ridge = 0, elastic_net = params$mixture, NULL)
  if (backend == "tidymodels") {
    spec <- switch(model,
      lda = parsnip::set_engine(parsnip::discrim_linear(), "MASS"),
      naive_bayes = parsnip::set_engine(parsnip::naive_Bayes(Laplace = params$laplace), "naivebayes"),
      knn = parsnip::set_engine(parsnip::nearest_neighbor(neighbors = params$neighbors, weight_func = "rectangular"), "kknn", scale = FALSE),
      mlp = parsnip::set_engine(parsnip::mlp(hidden_units = params$hidden_units, penalty = params$penalty,
        epochs = params$epochs), "nnet", trace = FALSE, MaxNWts = 10000),
      logistic = parsnip::set_engine(parsnip::logistic_reg(), "glm"),
      lasso =, ridge =, elastic_net = parsnip::set_engine(
        parsnip::logistic_reg(penalty = params$penalty, mixture = alpha), "glmnet", standardize = FALSE),
      random_forest = parsnip::set_engine(parsnip::rand_forest(
        mtry = params$mtry, trees = params$trees, min_n = params$min_n),
        "ranger", num.threads = 1, seed = seed),
      svm_rbf = parsnip::set_engine(parsnip::svm_rbf(cost = params$cost, rbf_sigma = params$rbf_sigma),
                                   "kernlab", scaled = FALSE),
      xgboost = parsnip::set_engine(parsnip::boost_tree(trees = params$trees,
        tree_depth = params$tree_depth, learn_rate = params$learn_rate), "xgboost", nthread = 1, verbose = 0))
    spec <- parsnip::set_mode(spec, "classification")
    recipe <- recipes::recipe(.outcome ~ ., data = train)
    recipe <- recipes::step_normalize(recipe, recipes::all_numeric_predictors())
    workflow <- workflows::add_recipe(workflows::workflow(), recipe)
    workflow <- workflows::add_model(workflow, spec)
    fitted <- parsnip::fit(workflow, data = train)
  } else {
    learner <- switch(model,
      lda = mlr3::lrn("classif.lda", predict_type = "prob"),
      naive_bayes = mlr3::lrn("classif.naive_bayes", predict_type = "prob", laplace = params$laplace),
      knn = mlr3::lrn("classif.kknn", predict_type = "prob", k = params$neighbors, kernel = "rectangular", scale = FALSE),
      mlp = mlr3::lrn("classif.nnet", predict_type = "prob", size = params$hidden_units, decay = params$penalty,
        maxit = params$epochs, trace = FALSE, MaxNWts = 10000),
      logistic = mlr3::lrn("classif.log_reg", predict_type = "prob"),
      lasso =, ridge =, elastic_net = mlr3::lrn("classif.glmnet", predict_type = "prob",
        alpha = alpha, s = params$penalty, standardize = FALSE),
      random_forest = mlr3::lrn("classif.ranger", predict_type = "prob", mtry = params$mtry,
        num.trees = params$trees, min.node.size = params$min_n, num.threads = 1, seed = seed),
      svm_rbf = mlr3::lrn("classif.svm", predict_type = "prob", kernel = "radial", type = "C-classification",
        cost = params$cost, gamma = params$rbf_sigma, scale = FALSE),
      xgboost = mlr3::lrn("classif.xgboost", predict_type = "prob", nrounds = params$trees,
        max_depth = params$tree_depth, eta = params$learn_rate, nthread = 1))
    graph <- mlr3pipelines::po("scale")
    graph <- mlr3pipelines::`%>>%`(graph, learner)
    fitted <- mlr3pipelines::GraphLearner$new(graph)
    task <- mlr3::TaskClassif$new("expression", backend = train, target = ".outcome", positive = "Case")
    fitted$train(task)
  }
  structure(list(backend = backend, algorithm = model, parameters = params,
                 genes = genes, fit = fitted), class = "rebuild_ml_model")
}

.ml_predict <- function(object, x) {
  df <- .ml_frame(x, object$genes)
  p <- if (object$backend == "tidymodels") {
    stats::predict(object$fit, new_data = df, type = "prob")$.pred_Case
  } else object$fit$predict_newdata(df)$prob[, "Case"]
  if (length(p) != ncol(x) || any(!is.finite(p)) || any(p < 0 | p > 1))
    stop("Model returned invalid Case probabilities.")
  as.numeric(p)
}

#' Predict Case probabilities from a returned result or a saved fitted_model.rds.
#' expr_data must have the same expression units as training, genes x samples.
predict_machine_learning <- function(object, expr_data, threshold = NULL) {
  if (inherits(object, "rebuild_ml_result")) object <- object$fitted_model
  if (!inherits(object, "rebuild_ml_model")) stop("Use a fitted model returned by run_machine_learning().")
  x <- .ml_matrix(expr_data)
  absent <- setdiff(object$genes, rownames(x))
  if (length(absent)) stop("Missing model genes: ", paste(absent, collapse = ", "))
  if (is.null(threshold)) threshold <- object$threshold
  .ml_scalar(threshold, "threshold", 0, 1)
  .ml_dependencies(object$backend, object$algorithm)
  rng <- .ml_rng(); on.exit(.ml_restore_rng(rng), add = TRUE)
  p <- .ml_predict(object, x)
  data.frame(sample_id = colnames(x), pred_prob = p,
             pred_class = ifelse(p >= threshold, object$case_group, object$control_group),
             stringsAsFactors = FALSE)
}

compute_diagnostic_metrics <- function(y_true, probs, threshold = 0.5) {
  .ml_require("pROC")
  if (!is.numeric(y_true) || !setequal(unique(y_true), c(0, 1)) ||
      length(y_true) != length(probs) || any(!is.finite(probs)) || any(probs < 0 | probs > 1))
    stop("Metrics require both binary classes and finite probabilities in [0, 1].")
  .ml_scalar(threshold, "threshold", 0, 1)
  r <- pROC::roc(y_true, probs, levels = c(0, 1), direction = "<", quiet = TRUE)
  auc <- as.numeric(pROC::auc(r))
  pred <- probs >= threshold
  tp <- sum(pred & y_true == 1); tn <- sum(!pred & y_true == 0)
  fp <- sum(pred & y_true == 0); fn <- sum(!pred & y_true == 1)
  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  list(roc_obj = r, metrics = data.frame(AUC = auc,
    Accuracy = (tp + tn) / length(y_true), Sensitivity = tp / (tp + fn),
    Specificity = tn / (tn + fp), Precision = precision,
    F1_Score = if (2 * tp + fp + fn > 0) 2 * tp / (2 * tp + fp + fn) else 0,
    Brier_Score = mean((probs - y_true)^2)))
}

#' Unified binary classification with a genuinely held-out test set.
#' model_type chooses a framework; models chooses algorithms.
#' feature_selector(expr_data, sample_info) receives training samples ONLY.
#' candidate_genes is for an independently fixed list, never full-cohort DEGs.
#' CV scores are development/tuning scores, not nested-CV generalization estimates.
run_machine_learning <- function(
    expr_data, sample_info = NULL, candidate_genes = NULL,
    deg_res = NULL, wgcna_res = NULL,
    sample_col = "Sample_ID", group_col = "Groups",
    case_group = "sepsis", control_group = "healthy",
    out_dir = "results_ml", train_ratio = 0.7, cv_folds = 5,
    model_type = c("tidymodels", "mlr3"),
    models = c("elastic_net", "random_forest", "svm_rbf"),
    feature_selector = NULL, max_features = 100L, tuning_grid = NULL,
    seed = 42L, threshold = 0.5, plots = TRUE,
    plot_individual_roc = FALSE, plot_calibration = TRUE, plot_dca = TRUE,
    plot_shap = FALSE, shap_nsim = 50L, diagnostic_models = NULL, cfg = NULL
) {
  if (!is.null(cfg)) {
    stop("cfg is no longer accepted; pass named arguments directly. See README_ml.md.")
  }
  model_type <- match.arg(model_type)
  if (!is.null(diagnostic_models)) {
    if (!missing(models)) stop("Supply models OR diagnostic_models, not both.")
    models <- diagnostic_models
  }
  if (!is.null(deg_res) || !is.null(wgcna_res))
    stop("Precomputed deg_res/wgcna_res may leak assessment data. Use feature_selector for fold-local selection; see README_ml.md.")
  supported <- c("logistic", "lasso", "ridge", "elastic_net", "random_forest", "svm_rbf", "xgboost", "lda", "naive_bayes", "knn", "mlp")
  if (!is.character(models) || !length(models) || anyNA(models) || anyDuplicated(models) || any(!models %in% supported))
    stop("models must contain unique supported names: ", paste(supported, collapse = ", "))
  if (!is.null(feature_selector) && !is.function(feature_selector)) stop("feature_selector must be a function.")
  .ml_scalar(train_ratio, "train_ratio", .Machine$double.eps, 1 - .Machine$double.eps)
  .ml_scalar(cv_folds, "cv_folds", 2, integer = TRUE)
  .ml_scalar(seed, "seed", 0, .Machine$integer.max - 100000, integer = TRUE)
  .ml_scalar(threshold, "threshold", 0, 1)
  .ml_scalar(shap_nsim, "shap_nsim", 2, integer = TRUE)
  if (!is.null(max_features)) .ml_scalar(max_features, "max_features", 1, integer = TRUE)
  for (flag in list(plots, plot_individual_roc, plot_calibration, plot_dca, plot_shap))
    if (!is.logical(flag) || length(flag) != 1L || is.na(flag)) stop("Plot flags must be TRUE or FALSE.")
  if (plot_shap && (!plots || is.null(out_dir))) stop("plot_shap requires plots = TRUE and out_dir.")
  if (!is.null(out_dir) && (!is.character(out_dir) || length(out_dir) != 1L || is.na(out_dir) || !nzchar(out_dir)))
    stop("out_dir must be a path or NULL.")
  if (!is.null(tuning_grid) && (!is.list(tuning_grid) || is.null(names(tuning_grid)) ||
      anyDuplicated(names(tuning_grid)) || any(!names(tuning_grid) %in% models)))
    stop("tuning_grid must be a named list for the requested models.")
  grids <- setNames(lapply(models, function(m) .ml_grid(m, tuning_grid[[m]])), models)
  .ml_dependencies(model_type, models, plot_shap)
  if (plots && !is.null(out_dir)) .ml_require(c("ggplot2", "dplyr"))
  if (is.list(expr_data) && !is.data.frame(expr_data) && !is.null(expr_data$norm_expr)) {
    if (is.null(sample_info)) sample_info <- expr_data$meta
    expr_data <- expr_data$norm_expr
  }
  x <- .ml_matrix(expr_data)
  if (!is.data.frame(sample_info) || !all(c(sample_col, group_col) %in% names(sample_info)))
    stop("sample_info must contain ", sample_col, " and ", group_col, ".")
  ids <- as.character(sample_info[[sample_col]])
  if (anyNA(ids) || any(!nzchar(ids)) || anyDuplicated(ids)) stop("Metadata sample IDs must be nonempty and unique.")
  if (any(!colnames(x) %in% ids)) stop("Every expression sample must have metadata.")
  labels <- c(case_group, control_group)
  if (!is.character(case_group) || length(case_group) != 1L ||
      !is.character(control_group) || length(control_group) != 1L ||
      anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels))
    stop("case_group and control_group must be distinct names.")
  meta <- as.data.frame(sample_info[match(colnames(x), ids), , drop = FALSE])
  raw <- as.character(meta[[group_col]])
  if (anyNA(raw) || any(!raw %in% labels)) stop("Subset the data to case_group/control_group before modeling.")
  y <- factor(ifelse(raw == case_group, "Case", "Control"), levels = c("Control", "Case"))
  if (any(table(y) < 4L)) stop("At least four samples per class are required; more may be needed for cv_folds.")
  if (!is.null(candidate_genes)) {
    if (!is.character(candidate_genes) || !length(candidate_genes) || anyNA(candidate_genes) ||
        anyDuplicated(candidate_genes) || any(!candidate_genes %in% rownames(x)))
      stop("candidate_genes must be a nonempty unique subset of expression gene names.")
    x <- x[candidate_genes, , drop = FALSE]
  }
  rng <- .ml_rng(); on.exit(.ml_restore_rng(rng), add = TRUE)
  set.seed(seed)
  index <- data.frame(row = seq_len(ncol(x)), outcome = y)
  split <- rsample::initial_split(index, prop = train_ratio, strata = outcome, pool = 0)
  train_index <- rsample::training(split)
  test_index <- rsample::testing(split)
  if (any(table(train_index$outcome) < cv_folds) || any(table(test_index$outcome) < 1L))
    stop("Too few samples per class for train_ratio/cv_folds; reduce cv_folds or adjust the split.")
  cv <- rsample::vfold_cv(train_index, v = cv_folds, strata = outcome, pool = 0)
  folds <- vector("list", cv_folds)
  feature_log <- vector("list", cv_folds + 1L)
  fold_membership <- vector("list", cv_folds)
  for (f in seq_len(cv_folds)) {
    tr <- rsample::analysis(cv$splits[[f]])$row
    va <- rsample::assessment(cv$splits[[f]])$row
    genes <- .ml_features(x[, tr, drop = FALSE], meta[tr, , drop = FALSE], feature_selector, max_features)
    folds[[f]] <- list(train = tr, validation = va, genes = genes)
    feature_log[[f]] <- data.frame(Fold = as.character(f), gene_symbol = genes)
    fold_membership[[f]] <- data.frame(sample_id = colnames(x)[va], fold = f)
  }
  config_metrics <- list(); cv_predictions <- list(); winners <- list()
  for (m in models) {
    grid <- grids[[m]]; scores <- numeric(nrow(grid)); model_predictions <- vector("list", nrow(grid))
    message("[", model_type, "] ", m, ": ", nrow(grid), " configurations x ", cv_folds, " folds")
    for (g in seq_len(nrow(grid))) {
      p <- rep(NA_real_, ncol(x))
      for (f in seq_len(cv_folds)) {
        fold <- folds[[f]]
        fit <- tryCatch(.ml_fit(x[, fold$train, drop = FALSE], y[fold$train], fold$genes,
          model_type, m, as.list(grid[g, , drop = FALSE]), seed + f),
          error = function(e) stop(m, " configuration ", g, " fold ", f, ": ", conditionMessage(e), call. = FALSE))
        p[fold$validation] <- .ml_predict(fit, x[, fold$validation, drop = FALSE])
      }
      tr <- train_index$row
      metric <- compute_diagnostic_metrics(as.numeric(y[tr] == "Case"), p[tr], threshold)$metrics
      scores[g] <- metric$AUC
      config_metrics[[length(config_metrics) + 1L]] <- cbind(Model = m, Configuration = g,
        Parameters = paste(names(grid), unlist(grid[g, ]), sep = "=", collapse = ";"), metric)
      model_predictions[[g]] <- data.frame(Model = m, sample_id = colnames(x)[tr],
        true_label = as.numeric(y[tr] == "Case"), pred_prob = p[tr], pred_class = as.integer(p[tr] >= threshold))
    }
    chosen <- which.max(scores)
    winners[[m]] <- list(configuration = chosen, parameters = as.list(grid[chosen, , drop = FALSE]), auc = scores[chosen])
    cv_predictions[[m]] <- model_predictions[[chosen]]
  }
  tuning_results <- do.call(rbind, config_metrics)
  cv_metrics <- do.call(rbind, lapply(models, function(m) {
    row <- tuning_results[tuning_results$Model == m & tuning_results$Configuration == winners[[m]]$configuration, ]
    cbind(Split = "Train_CV", row)
  }))
  best <- models[which.max(vapply(winners, function(w) w$auc, numeric(1)))]
  tr <- train_index$row; te <- test_index$row
  genes <- .ml_features(x[, tr, drop = FALSE], meta[tr, , drop = FALSE], feature_selector, max_features)
  feature_log[[cv_folds + 1L]] <- data.frame(Fold = "Final_train", gene_symbol = genes)
  fitted <- .ml_fit(x[, tr, drop = FALSE], y[tr], genes, model_type, best, winners[[best]]$parameters, seed)
  fitted$case_group <- case_group; fitted$control_group <- control_group; fitted$threshold <- threshold
  p_test <- .ml_predict(fitted, x[, te, drop = FALSE])
  test_predictions <- data.frame(Model = best, sample_id = colnames(x)[te],
    true_label = as.numeric(y[te] == "Case"), pred_prob = p_test, pred_class = as.integer(p_test >= threshold))
  test_eval <- compute_diagnostic_metrics(test_predictions$true_label, p_test, threshold)
  test_metrics <- cbind(Split = "Test", Model = best, Configuration = winners[[best]]$configuration,
    Parameters = cv_metrics$Parameters[cv_metrics$Model == best], test_eval$metrics)
  membership <- data.frame(sample_id = colnames(x), partition = ifelse(seq_len(ncol(x)) %in% tr, "Train", "Test"))
  result <- structure(list(model_type = model_type, best_model = best, fitted_model = fitted,
    best_parameters = winners[[best]]$parameters, features = genes, biomarkers = genes,
    candidate_genes = rownames(x), auc = winners[[best]]$auc, best_cv_auc = winners[[best]]$auc,
    test_auc = test_eval$metrics$AUC, diagnostic_metrics = rbind(cv_metrics, test_metrics),
    tuning_results = tuning_results, cv_predictions = do.call(rbind, cv_predictions),
    test_predictions = test_predictions, split = membership, folds = do.call(rbind, fold_membership),
    feature_selection = do.call(rbind, feature_log), seed = seed,
    evaluation_note = "Train_CV is used for tuning/model selection; Test is evaluated only for the selected model. This is not nested CV.",
    session_info = utils::sessionInfo()), class = "rebuild_ml_result")
  if (!is.null(out_dir)) {
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(out_dir)) stop("Cannot create output directory: ", out_dir)
    # Keep each run separate so old model plots cannot masquerade as new output.
    run_dir <- tempfile(paste0(model_type, "_"), tmpdir = out_dir)
    if (!dir.create(run_dir)) stop("Cannot create run directory: ", run_dir)
    result$output_dir <- normalizePath(run_dir)
    tables <- list(diagnostic_model_metrics = result$diagnostic_metrics,
      tuning_results = result$tuning_results, train_cv_predictions = result$cv_predictions,
      diagnostic_best_model_predictions = test_predictions, sample_split = membership,
      cv_folds = result$folds, feature_selection = result$feature_selection,
      final_model_features = data.frame(gene_symbol = genes))
    for (nm in names(tables)) utils::write.csv(tables[[nm]], file.path(run_dir, paste0(nm, ".csv")), row.names = FALSE)
    saveRDS(fitted, file.path(run_dir, "fitted_model.rds"))
    saveRDS(result, file.path(run_dir, "ml_result.rds"))
    writeLines(c(result$evaluation_note, capture.output(result$session_info)), file.path(run_dir, "session_info.txt"))
    if (plots) .ml_plots(result, x, y, tr, te, run_dir, plot_individual_roc, plot_calibration, plot_dca, plot_shap, shap_nsim)
    message("Results: ", result$output_dir)
  }
  result
}

#' Compatibility entry point for independently specified feature matrices.
run_diagnostic_modeling <- function(X_all, Y_bin, out_dir = "results_ml",
    diagnostic_models = c("elastic_net", "random_forest", "svm_rbf"),
    train_ratio = 0.7, cv_folds = 5, plot_individual_roc = FALSE,
    plot_calibration = TRUE, plot_dca = TRUE, plot_shap = FALSE,
    model_type = c("tidymodels", "mlr3"), ...) {
  if (!setequal(unique(Y_bin), c(0, 1)) || length(Y_bin) != nrow(X_all)) stop("Y_bin must contain both binary classes and match X_all.")
  if (is.null(rownames(X_all))) rownames(X_all) <- paste0("sample_", seq_len(nrow(X_all)))
  meta <- data.frame(Sample_ID = rownames(X_all), Groups = ifelse(Y_bin == 1, "Case", "Control"))
  result <- run_machine_learning(t(X_all), meta, case_group = "Case", control_group = "Control",
    out_dir = out_dir, models = diagnostic_models, train_ratio = train_ratio, cv_folds = cv_folds,
    plot_individual_roc = plot_individual_roc, plot_calibration = plot_calibration,
    plot_dca = plot_dca, plot_shap = plot_shap, model_type = match.arg(model_type), ...)
  result$metrics <- result$diagnostic_metrics
  result
}

.ml_plots <- function(result, x, y, tr, te, out_dir, individual, calibration, dca, shap, nsim) {
  train_probs <- split(result$cv_predictions$pred_prob, result$cv_predictions$Model)
  # split() preserves each model's prediction order (the common training order).
  plot_multi_roc(train_probs, as.numeric(y[tr] == "Case"), file.path(out_dir, "train_cv_roc.pdf"), "Training CV (model selection)")
  test_probs <- setNames(list(result$test_predictions$pred_prob), result$best_model)
  truth <- as.numeric(y[te] == "Case")
  plot_multi_roc(test_probs, truth, file.path(out_dir, "test_roc.pdf"), "Held-out test: selected model")
  plot_model_comparison_bar(result$diagnostic_metrics[result$diagnostic_metrics$Split == "Train_CV", ], file.path(out_dir, "train_cv_comparison.pdf"))
  if (calibration) plot_calibration_curve(test_probs, truth, file.path(out_dir, "test_calibration.pdf"))
  if (dca) plot_dca_curve(test_probs, truth, file.path(out_dir, "test_dca.pdf"))
  if (individual) plot_individual_biomarker_roc(t(x[result$features, tr, drop = FALSE]),
    as.numeric(y[tr] == "Case"), file.path(out_dir, "exploratory_train_gene_roc.pdf"))
  if (shap) {
    model <- result$fitted_model
    background <- .ml_frame(x[, tr, drop = FALSE], model$genes)
    assessment <- .ml_frame(x[, te, drop = FALSE], model$genes)
    wrapper <- function(object, newdata) {
      input <- t(as.matrix(newdata)); rownames(input) <- object$genes
      .ml_predict(object, input)
    }
    set.seed(result$seed)
    values <- fastshap::explain(model, X = background, newdata = assessment,
      pred_wrapper = wrapper, nsim = nsim, adjust = TRUE, shap_only = TRUE)
    colnames(values) <- model$genes
    utils::write.csv(data.frame(sample_id = colnames(x)[te], values, check.names = FALSE),
                     file.path(out_dir, "best_model_test_shap.csv"), row.names = FALSE)
    importance <- data.frame(Gene = model$genes, MeanAbsoluteSHAP = colMeans(abs(values)))
    p <- ggplot2::ggplot(importance, ggplot2::aes(x = reorder(Gene, MeanAbsoluteSHAP), y = MeanAbsoluteSHAP)) +
      ggplot2::geom_col(fill = "#00468B") + ggplot2::coord_flip() + ggplot2::theme_bw() +
      ggplot2::labs(title = paste("Held-out SHAP:", result$best_model), x = NULL, y = "Mean absolute contribution to P(Case)")
    ggplot2::ggsave(file.path(out_dir, "best_model_test_shap.pdf"), p, width = 7, height = 5)
  }
}

plot_multi_roc <- function(probs_map, y_true, out_pdf, title = "ROC Comparison") {
  roc_df <- dplyr::bind_rows(lapply(names(probs_map), function(m) {
    r <- pROC::roc(y_true, probs_map[[m]], levels = c(0, 1), direction = "<", quiet = TRUE)
    data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities,
               Model = sprintf("%s (AUC = %.3f)", m, as.numeric(pROC::auc(r))), stringsAsFactors = FALSE) |>
      dplyr::arrange(FPR, TPR)
  }))
  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = FPR, y = TPR, color = Model)) +
    ggplot2::geom_line(linewidth = 1.0) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    ggplot2::labs(title = title, x = "1 - Specificity (False Positive Rate)", y = "Sensitivity (True Positive Rate)") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  ggplot2::ggsave(out_pdf, plot = p, width = 8, height = 5.5)
}

plot_model_comparison_bar <- function(cv_df, out_pdf) {
  metric_cols <- c("AUC", "Accuracy", "Sensitivity", "Specificity", "F1_Score")
  plot_df <- dplyr::bind_rows(lapply(metric_cols, function(col_name) {
    data.frame(Model = cv_df$Model, Metric = col_name, Value = cv_df[[col_name]], stringsAsFactors = FALSE)
  }))
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = reorder(Model, Value), y = Value, fill = Metric)) +
    ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.8), width = 0.7) +
    ggplot2::coord_flip() + ggplot2::ylim(0, 1.05) +
    ggplot2::labs(title = "Diagnostic Model Performance Comparison (CV)", x = "Model", y = "Score") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  ggplot2::ggsave(out_pdf, plot = p, width = 8.5, height = 5.5)
}

plot_calibration_curve <- function(probs_map, y_true, out_pdf, n_bins = 5) {
  cal_df <- dplyr::bind_rows(lapply(names(probs_map), function(m) {
    p <- probs_map[[m]]; brier <- mean((p - y_true)^2)
    breaks <- unique(quantile(p, probs = seq(0, 1, length.out = n_bins + 1)))
    if (length(breaks) < 3) breaks <- seq(0, 1, length.out = min(n_bins + 1, 4))
    bins <- cut(p, breaks = breaks, include.lowest = TRUE)
    data.frame(prob = p, y = y_true, bin = bins) |>
      dplyr::group_by(bin) |>
      dplyr::summarise(mean_pred = mean(prob), obs_frac = mean(y), .groups = "drop") |>
      dplyr::mutate(Model = sprintf("%s (Brier = %.3f)", m, brier))
  }))
  p <- ggplot2::ggplot(cal_df, ggplot2::aes(x = mean_pred, y = obs_frac, color = Model)) +
    ggplot2::geom_line(linewidth = 1.0) + ggplot2::geom_point(size = 2.5) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray40") +
    ggplot2::xlim(0, 1) + ggplot2::ylim(0, 1) +
    ggplot2::labs(title = "Diagnostic Calibration Curve", x = "Mean Predicted Probability", y = "Observed Fraction of Positives") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  ggplot2::ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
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
  p <- ggplot2::ggplot(dplyr::bind_rows(dca_list), ggplot2::aes(x = Threshold, y = NetBenefit, color = Strategy)) +
    ggplot2::geom_line(linewidth = 0.95) +
    ggplot2::coord_cartesian(ylim = c(-0.05, max(prevalence + 0.05, 0.5))) +
    ggplot2::labs(title = "Decision Curve Analysis (DCA)", x = "High Risk Threshold Probability", y = "Net Benefit") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  ggplot2::ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
}

plot_individual_biomarker_roc <- function(X_all, y_true, out_pdf) {
  roc_df <- dplyr::bind_rows(lapply(colnames(X_all), function(g) {
    r <- pROC::roc(y_true, as.numeric(X_all[, g]), quiet = TRUE)
    data.frame(FPR = 1 - r$specificities, TPR = r$sensitivities,
               Biomarker = sprintf("%s (AUC = %.3f)", g, as.numeric(pROC::auc(r))), stringsAsFactors = FALSE) |>
      dplyr::arrange(FPR, TPR)
  }))
  p <- ggplot2::ggplot(roc_df, ggplot2::aes(x = FPR, y = TPR, color = Biomarker)) +
    ggplot2::geom_line(linewidth = 1.0) +
    ggplot2::geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray50") +
    ggplot2::labs(title = "Exploratory training gene ROC", x = "1 - Specificity", y = "Sensitivity") +
    ggplot2::theme_bw(base_size = 11) + ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
  ggplot2::ggsave(out_pdf, plot = p, width = 7.5, height = 5.5)
}
