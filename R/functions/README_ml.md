# 机器学习：tidymodels / mlr3 双后端

`function_ml.R` 可单独 source；不会自动安装或 attach 包，也不依赖其他文件的加载顺序。
输入为 **已完成 log 转换的基因 × 样本数值矩阵**。当前只支持二分类。

## 快速使用

```r
source("~/Desktop/Project/Rebuild/R/functions/function_ml.R")

ml_res <- run_machine_learning(
  expr_data = log2cpm_mat,
  sample_info = sample_info,
  model_type = "tidymodels",       # 改成 "mlr3" 即切换框架
  models = c("elastic_net", "random_forest", "svm_rbf"),
  case_group = "sepsis",
  control_group = "healthy",
  max_features = 100,              # 在每个训练折内保留方差最大的 100 个非恒定基因
  cv_folds = 5,
  seed = 42,
  out_dir = "results_ml"
)

ml_res$diagnostic_metrics
ml_res$best_model
ml_res$test_auc
ml_res$output_dir

# 保存的模型带有基因顺序、标准化状态、类别定义和分类阈值。
model <- readRDS(file.path(ml_res$output_dir, "fitted_model.rds"))
pred <- predict_machine_learning(model, new_log2cpm_mat)
```

`model_type = c("tidymodels", "mlr3")` 是函数定义中的可选值列表；调用时传一个字符串。
默认使用 tidymodels。`models` 才是算法名称；两者不是同一层概念。
`diagnostic_models` 是 `models` 的兼容别名，不可同时传入。

## 依赖

仅安装所选后端和算法需要的包；不必安装 `tidymodels` 总入口包或 `tune`。

```r
# 两个后端共用；绘图还需要 ggplot2 和 dplyr。
install.packages(c("rsample", "pROC", "ggplot2", "dplyr"))
# tidymodels 后端
install.packages(c("recipes", "parsnip", "workflows"))
# mlr3 后端
install.packages(c("mlr3", "mlr3learners", "mlr3pipelines"))
# 默认三种算法
install.packages(c("glmnet", "ranger", "kernlab", "e1071"))
```

| models 名称 | tidymodels 引擎 | mlr3 learner / 引擎 |
|---|---|---|
| logistic | glm / stats | classif.log_reg / stats |
| lasso、ridge、elastic_net | glmnet | classif.glmnet / glmnet |
| random_forest | ranger | classif.ranger / ranger |
| svm_rbf | kernlab | classif.svm / e1071 |
| xgboost | xgboost | classif.xgboost / xgboost |
| lda | discrim + MASS | classif.lda / MASS |
| naive_bayes | discrim + naivebayes | classif.naive_bayes / e1071 |
| knn | kknn | classif.kknn / kknn |
| mlp | nnet | classif.nnet / nnet |

额外算法按需安装相应包。`mlr3learners >= 0.16.0` 的 XGBoost learner 要求
`xgboost >= 3.2.0.1`；若版本不兼容，函数在训练前报错，不会偷偷切换算法。
SHAP 是可选功能，使用 `fastshap`；安装后设 `plot_shap = TRUE`。

## 训练、筛选和评估

1. 按分组分层划分训练集和保留测试集。
2. 只在训练集内部生成分层 CV，两个后端使用相同种子时共享相同划分。
3. 在每折训练部分执行 `feature_selector`（若提供）、去除恒定基因和方差筛选。
4. 由后端的 recipe / pipeline 学习该折的标准化参数，再拟合算法。
5. 对每种算法的候选参数生成折外预测，以训练 CV AUC 选参数和算法。
6. 在完整训练集重新筛选特征、拟合获胜配置；仅对这个模型评估保留测试集。

自定义筛选在同一折内只运行一次，不因算法或参数候选重复执行。
当前提供的是 **独立 holdout + 训练 CV 调参**，不是嵌套 CV。
`Train_CV` / `auc` / `best_cv_auc` 用于模型选择，可能存在选择偏差；不要当成无偏泛化性能。
`Test` / `test_auc` 才是本次保留测试集结果。反复根据 Test 改流程也会破坏其独立性。

每次在 `out_dir` 下创建单独运行子目录，避免上次的图表混入本次输出。
`out_dir = NULL` 完全关闭文件输出，`plots = FALSE` 只导出表格和 RDS。
输出含划分、折号、每折基因、所有配置指标、训练 CV 预测、最佳模型测试预测、模型 RDS、sessionInfo。
`biomarkers` 为兼容字段，与 `features` 相同，表示最终模型输入基因，**不表示已确认生物标志物，也不表示 LASSO 非零系数**。
`pred_prob` 始终是 `case_group` 概率；CSV 的 `true_label/pred_class` 用 1 表示 Case。
`predict_machine_learning()` 的 `pred_class` 返回原始分组名称。

## 自定义调参范围

```r
ml_default_grid("elastic_net")

ml_res <- run_machine_learning(
  log2cpm_mat, sample_info,
  model_type = "mlr3",
  models = c("ridge", "random_forest"),
  tuning_grid = list(
    ridge = data.frame(penalty = c(0.001, 0.01, 0.1)),
    random_forest = expand.grid(trees = 500L, min_n = c(2L, 5L))
  ),
  out_dir = "results_ml"
)
```

调参采用共享的小型显式网格循环，训练和预处理由各后端执行。没有使用
`tune_grid()` / `AutoTuner` 自动搜索。这样自定义 DEG/WGCNA 筛选可以准确接收每折训练数据。
所有算法在相同 CV 划分下比较；相同框架、参数和版本应可复现，两个框架的预测不保证逐值相同。
例如 SVM 使用不同引擎及概率校准实现。缺少包或任一配置训练失败会明确报错，不会静默遗漏模型。

## 接入 DEG / WGCNA 筛选

旧调用中的 `deg_res` / `wgcna_res` 通常来自全部样本，会泄漏测试信息，新入口会拒绝它们。
`R/test.R` 和 `R/dir_temp/test.R` 第 10 步已迁移为新的安全默认调用；你自己的旧脚本也需移除这两个参数。不要把同批数据的 `sig_genes`
改名传入 `candidate_genes`。后者只适合独立研究事先固定的列表。

以项目现有 `run_deg_limma()` 为例（此处输入已 log 转换，不能传给 DESeq2）：

```r
source("~/Desktop/Project/Rebuild/R/functions/TPM_degs.R")
select_degs <- function(expr_data, sample_info) {
  deg <- run_deg_limma(
    expr_matrix = expr_data,
    sample_info = sample_info,
    group_col = "Groups", case = "sepsis", control = "healthy",
    log2_transform = FALSE
  )
  if (length(deg$sig_genes) < 2) stop("该训练折显著基因不足，请事先调整筛选方案。")
  deg$sig_genes
}
ml_res <- run_machine_learning(
  log2cpm_mat, sample_info,
  model_type = "tidymodels",
  feature_selector = select_degs,
  max_features = 100,
  out_dir = "results_ml"
)
```

WGCNA 同理：在回调内部用收到的 `expr_data` 和 `sample_info` 调用 `run_wgcna()`，
在该训练折内选取目标性状相关模块，与该折 DEG 取交集后返回基因名。
不要在回调内引用全队列 `deg_res`、`wgcna_res` 或全队列标签。
需要 Raw Counts 的筛选可在回调中仅按 `colnames(expr_data)` 提取对应训练样本 Counts。
训练折内筛选为空会报错，不会自动退回全队列基因或偷偷改变筛选策略。

## 兼容性和限制

- 保留 `run_machine_learning()`、`run_diagnostic_modeling()`、`best_model`、`auc` 和 `diagnostic_metrics`。
- `best_model` 仍是算法名，实际可预测模型为 `fitted_model`；支持保存和跨 R 会话读取。
- 默认由旧版十算法改为三种算法；仍提供原有十算法，另加 lasso。
- 不再使用“LASSO ∩ RF”强制筛选，也不生成旧的四种算法基因排行榜；改由训练折内回调与模型正则化实现。
- `cfg`、`top_features_per_algo` 的旧配置方式不再支持，请显式传入新接口参数。
- 单基因 ROC 默认关闭；开启后仅是训练集探索图，不是独立验证结果。
- SHAP 默认关闭；开启后解释真实获胜模型在测试样本上的 Case 概率，以训练数据为背景，不会重训另一个 XGBoost。
- AUC 固定 Case 方向，不会自动翻转差模型。没有为调参 CV 给出容易误读的普通 DeLong 置信区间。
- 所有输入必须为有限数值；不自动填补缺失值。基因与样本名必须唯一，预测基因和训练单位必须一致。
- 按样本分层，假定样本独立；重复患者/多中心外部验证需先设计相应分组划分，当前接口未实现分组 CV。
- 默认 top-100 方差筛选只是可调整的起点，最终性能取决于数据与设计；小样本下未正则化 logistic 可能完全分离。

## 验证

```sh
REBUILD_ML_DIR="$HOME/Desktop/Project/Rebuild/R/functions" \
Rscript -e 'testthat::test_file(file.path(Sys.getenv("REBUILD_ML_DIR"), "tests/test-ml.R"), reporter="summary", stop_on_failure=TRUE)'
```

参考：[tidymodels recipes](https://www.tidymodels.org/start/recipes/)、
[mlr3 pipelines](https://mlr3pipelines.mlr-org.com/)、
[mlr3 glmnet](https://mlr3learners.mlr-org.com/reference/mlr_learners_classif.glmnet.html)。

## 本次环境验证说明

2026-12-04：在 R 4.3.3 中验证。默认三个算法所需的两个后端核心包均已安装。
额外算法与 SHAP 的验证依赖安装在 `/tmp` 临时库，未修改现有 R 包库。
本机 `mlr3learners 0.16.0` 与 `xgboost 1.7.11.1` 不兼容；该组合目前不能运行。
尝试在临时库编译新版 XGBoost 时，遇到本机 OpenMP 动态库缺少符号的问题，
因此该条算法路径未通过本机运行验证。其余算法及两个后端的 SHAP 已运行测试。
使用可选算法/SHAP 前仍需按上表在你常用的 R 库中安装对应依赖。
