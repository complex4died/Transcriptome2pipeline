library(testthat)
source(file.path(Sys.getenv("REBUILD_ML_DIR", normalizePath("..")), "function_ml.R"))
fixture <- function() {
  set.seed(314)
  y <- rep(c("healthy", "sepsis"), each = 24)
  x <- matrix(rnorm(8 * 48), 8, 48,
              dimnames = list(c("IL-6", "IL.6", paste0("g", 3:8)), paste0("s", 1:48)))
  x[1, ] <- x[1, ] + 1.2 * (y == "sepsis")
  list(x = x, meta = data.frame(Sample_ID = colnames(x), Groups = y))
}
run_small <- function(d, backend = "tidymodels", ...) {
  run_machine_learning(d$x, d$meta, model_type = backend,
    models = "ridge", tuning_grid = list(ridge = data.frame(penalty = 0.1)),
    cv_folds = 3, seed = 42, max_features = 5,
    out_dir = NULL, plots = FALSE, ...)
}

test_that("input errors are explicit and precomputed cohort selection is rejected", {
  d <- fixture()
  expect_error(run_small(d, deg_res = list(sig_genes = "IL-6")), "feature_selector")
  d2 <- d; rownames(d2$x)[2] <- rownames(d2$x)[1]
  expect_error(run_small(d2), "unique")
  d2 <- d; d2$x[1, 1] <- Inf
  expect_error(run_small(d2), "finite")
  d2 <- d; d2$meta$Sample_ID[2] <- d2$meta$Sample_ID[1]
  expect_error(run_small(d2), "unique")
  expect_error(run_small(d, candidate_genes = "missing"), "candidate_genes")
})

test_that("both backends isolate holdout, preserve RNG and survive serialization", {
  d <- fixture(); fits <- list()
  for (backend in c("tidymodels", "mlr3")) {
    seen <- list()
    selector <- function(expr_data, sample_info) {
      seen[[length(seen) + 1L]] <<- colnames(expr_data)
      rownames(expr_data)[1:4]
    }
    set.seed(98); rng <- .Random.seed
    r <- run_small(d, backend, feature_selector = selector)
    expect_identical(.Random.seed, rng)
    expect_true(inherits(r$fitted_model, "rebuild_ml_model"))
    train <- r$split$sample_id[r$split$partition == "Train"]
    test <- r$split$sample_id[r$split$partition == "Test"]
    expect_length(intersect(train, test), 0)
    expect_length(seen, 4)
    expect_true(all(vapply(seen, function(s) !any(s %in% test), logical(1))))
    for (f in seq_len(3)) {
      validation <- r$folds$sample_id[r$folds$fold == f]
      expect_length(intersect(seen[[f]], validation), 0)
    }
    expect_setequal(r$cv_predictions$sample_id, train)
    expect_setequal(r$test_predictions$sample_id, test)
    expect_equal(sum(r$diagnostic_metrics$Split == "Test"), 1)
    expect_true(all(r$test_predictions$pred_prob >= 0 & r$test_predictions$pred_prob <= 1))
    pred <- predict_machine_learning(r, d$x[, test, drop = FALSE])
    expect_equal(pred$pred_prob, r$test_predictions$pred_prob)
    path <- tempfile(fileext = ".rds"); saveRDS(r$fitted_model, path)
    restored <- readRDS(path)
    reordered <- d$x[rev(seq_len(nrow(d$x))), test, drop = FALSE]
    expect_equal(predict_machine_learning(restored, reordered)$pred_prob, pred$pred_prob)
    expect_error(predict_machine_learning(restored, d$x[-1, , drop = FALSE]), "Missing")
    fits[[backend]] <- r
  }
  expect_identical(fits[[1]]$split, fits[[2]]$split)
  expect_identical(fits[[1]]$folds, fits[[2]]$folds)
})

test_that("holdout expression cannot influence fitted model or CV predictions", {
  d <- fixture(); r <- run_small(d)
  test <- r$split$sample_id[r$split$partition == "Test"]
  d$x[, test] <- d$x[, test] * 50 + 100
  changed <- run_small(d)
  expect_identical(r$features, changed$features)
  expect_equal(r$cv_predictions, changed$cv_predictions)
  expect_equal(predict_machine_learning(r, fixture()$x)$pred_prob,
               predict_machine_learning(changed, fixture()$x)$pred_prob)
})

test_that("AUC uses fixed Case direction even for inverse predictions", {
  expect_equal(compute_diagnostic_metrics(c(0, 0, 1, 1), c(.9, .8, .2, .1))$metrics$AUC, 0)
})

for (backend_name in c("tidymodels", "mlr3")) {
  for (algorithm_name in c("logistic", "lasso", "ridge", "elastic_net", "random_forest",
                           "svm_rbf", "xgboost", "lda", "naive_bayes", "knn", "mlp")) {
    local({
      backend <- backend_name; algorithm <- algorithm_name
      test_that(paste(backend, algorithm, "trains and predicts"), {
        dependency_error <- tryCatch({.ml_dependencies(backend, algorithm); NULL},
                                     error = function(e) conditionMessage(e))
        if (!is.null(dependency_error)) skip(dependency_error)
        d <- fixture()
        grid <- ml_default_grid(algorithm)[1, , drop = FALSE]
        if (algorithm == "random_forest") grid$trees <- 20L
        if (algorithm == "xgboost") grid$trees <- 5L
        r <- run_machine_learning(d$x, d$meta, model_type = backend, models = algorithm,
          tuning_grid = setNames(list(grid), algorithm), cv_folds = 3, max_features = 2,
          out_dir = NULL, plots = FALSE)
        expect_equal(r$best_model, algorithm)
        expect_equal(nrow(r$cv_predictions), sum(r$split$partition == "Train"))
        expect_true(all(is.finite(r$diagnostic_metrics$AUC)))
      })
    })
  }
}

test_that("multiple algorithms and configurations compete on training CV only", {
  d <- fixture()
  r <- run_machine_learning(d$x, d$meta, models = c("ridge", "random_forest"),
    tuning_grid = list(ridge = data.frame(penalty = c(.01, .1)),
                       random_forest = data.frame(trees = 20L, min_n = 2L)),
    cv_folds = 3, max_features = 3, out_dir = NULL, plots = FALSE)
  expect_equal(nrow(r$tuning_results), 3)
  expect_equal(nrow(r$diagnostic_metrics), 3)
  expect_equal(sum(r$diagnostic_metrics$Split == "Test"), 1)
  expect_setequal(unique(r$cv_predictions$Model), c("ridge", "random_forest"))
})

test_that("output contains reloadable model, audit tables and plots", {
  d <- fixture(); out <- tempfile(); dir.create(out)
  on.exit(unlink(out, recursive = TRUE))
  r <- run_machine_learning(d$x, d$meta, models = "ridge", cv_folds = 3,
    tuning_grid = list(ridge = data.frame(penalty = 0.1)), max_features = 4,
    out_dir = out, plots = TRUE, plot_individual_roc = TRUE)
  expected <- c("fitted_model.rds", "ml_result.rds", "sample_split.csv", "cv_folds.csv",
    "feature_selection.csv", "session_info.txt", "test_roc.pdf", "test_calibration.pdf",
    "test_dca.pdf", "train_cv_roc.pdf", "train_cv_comparison.pdf", "exploratory_train_gene_roc.pdf")
  expect_true(all(file.exists(file.path(r$output_dir, expected))))
  expect_true(all(file.info(file.path(r$output_dir, expected))$size > 0))
  model <- readRDS(file.path(r$output_dir, "fitted_model.rds"))
  expect_equal(predict_machine_learning(model, d$x), predict_machine_learning(r, d$x))
})

test_that("boundary checks and diagnostic wrapper have useful behavior", {
  d <- fixture()
  shuffled <- d; shuffled$meta <- d$meta[48:1, ]
  expect_equal(run_small(d)$cv_predictions, run_small(shuffled)$cv_predictions)
  expect_error(run_small(d, feature_selector = function(expr_data, sample_info) character()), "feature_selector")
  d2 <- d; d2$x[,] <- 1
  expect_error(run_small(d2), "nonconstant")
  d2 <- d; d2$meta$Groups[1] <- "other"
  expect_error(run_small(d2), "Subset")
  expect_error(run_machine_learning(d$x, d$meta, cv_folds = 100, out_dir = NULL), "Too few")
  expect_error(run_machine_learning(d$x, d$meta, models = "unknown"), "supported")
  r <- run_diagnostic_modeling(t(d$x), as.numeric(d$meta$Groups == "sepsis"),
    diagnostic_models = "ridge", out_dir = NULL, plots = FALSE, cv_folds = 3,
    tuning_grid = list(ridge = data.frame(penalty = 0.1)))
  expect_equal(r$metrics, r$diagnostic_metrics)
})


test_that("SHAP explains the stored winning model and uses test sample rows", {
  skip_if_not_installed("fastshap")
  d <- fixture(); out <- tempfile(); dir.create(out)
  on.exit(unlink(out, recursive = TRUE))
  for (backend in c("tidymodels", "mlr3")) {
    r <- run_machine_learning(d$x, d$meta, model_type = backend, models = "ridge", cv_folds = 3,
      tuning_grid = list(ridge = data.frame(penalty = 0.1)), max_features = 3,
      out_dir = out, plots = TRUE, plot_shap = TRUE, shap_nsim = 4)
    shap <- read.csv(file.path(r$output_dir, "best_model_test_shap.csv"), check.names = FALSE)
    expect_equal(shap$sample_id, r$test_predictions$sample_id)
    expect_equal(names(shap)[-1], r$features)
    expect_true(all(is.finite(as.matrix(shap[-1]))))
  }
})

test_that("class names must each be scalar", {
  d <- fixture()
  expect_error(run_small(d, case_group = c("sepsis", "healthy"), control_group = character()), "distinct names")
})
