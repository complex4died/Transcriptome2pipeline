rm(list = ls())

path_origin <- normalizePath("R", mustWork = FALSE)   # 在项目根目录下运行 Rscript R/test.R
if (!dir.exists(path_origin)) {
  stop("未找到 R/ 目录，请在项目根目录（Rebuild/）下运行本脚本")
}
setwd(file.path(path_origin, "dir_temp"))

library(data.table)
library(tidyverse)

# 1. 读入数据 ---------------------------------------------------------------
exp         <- fread(file.path(path_origin, "datas", "exp_count.csv"))
sample_info <- fread(file.path(path_origin, "datas", "sample_info.csv"))

# 2. 载入全部自定义函数 -----------------------------------------------------
func_dir <- file.path(path_origin, "functions")
for (f in list.files(func_dir, full.names = TRUE, pattern = "\\.R$")) {
  source(f)
}

# 3. 构建纯数值 count 矩阵（行名=基因 symbol，列名=样本 ID）------------------
count_mat <- as.matrix(exp[, -1, with = FALSE])
rownames(count_mat) <- exp$symbol
storage.mode(count_mat) <- "integer"

# 4. 标准化：log2(CPM + 1)，用于 PCA / 热图 ---------------------------------
log2cpm_mat <- convert_counts(count_mat, target = "log2cpm")

# 5. PCA --------------------------------------------------------------------
p_pca <- plot_pca(log2cpm_mat, sample_info,
                  group_col = "Groups", case = "sepsis", control = "healthy",
                  title = "PCA Plot (sepsis vs healthy)")
print(p_pca)

# 6. 差异分析（样本量 392，自动走 limma-voom）-------------------------------
deg_res <- run_deg(count_mat, sample_info,
                   group_col = "Groups", case = "sepsis", control = "healthy",
                   covariates = NULL,
                   logfc_cutoff = 1.5, pval_cutoff = 0.05,
                   pval_type = "padj", method = "auto")
deg_res$summary

# 7. 差异结果绘图：火山图 + 热图 --------------------------------------------
p_volcano <- plot_volcano(deg_res$table,
                          pval_type = "padj", pval_cutoff = 0.05,
                          logfc_cutoff = 1.5, top_n = 10,
                          title = "Volcano Plot (sepsis vs healthy)")
print(p_volcano)

ht <- plot_heatmap(log2cpm_mat, deg_res$table, sample_info,
                   group_col = "Groups", case = "sepsis", control = "healthy",
                   top_n = 25, title = "Top DEGs Heatmap (sepsis vs healthy)")
ComplexHeatmap::draw(ht)

# 8. 富集分析（GO / KEGG × ORA / GSEA）--------------------------------------
enrich_pval_type <- "padj"   # "padj" 或 "pvalue"（padj 无结果时改这里即可全局切换）
enrich_colors    <- c("#00468BB2", "white", "#ED0000B2")

sig_genes <- get_sig_genes(deg_res$table, direction = "both")   # Up+Down 合并
universe  <- get_universe(count_mat)                             # 全部基因作背景
ranked    <- rank_genes(deg_res$table)                           # 全基因按 log2FC 降序

go_ora        <- enrich_go(sig_genes, universe, ont = "ALL", pval_type = enrich_pval_type)
gsea_go_res   <- gsea_go(ranked, pval_type = enrich_pval_type)
kegg_ora      <- enrich_kegg(sig_genes, universe, pval_type = enrich_pval_type)
gsea_kegg_res <- gsea_kegg(ranked, pval_type = enrich_pval_type)

if (nrow(go_ora$table) > 0) {
  print(plot_enrich(go_ora$object, p_type = "dot", n = 5, ont = "ALL",
                    pval_type = enrich_pval_type, colors = enrich_colors, facet_nrow = 3,
                    title = "GO Over-Representation (Dotplot)"))
  print(plot_enrich(go_ora$object, p_type = "bar", n = 5, ont = "ALL",
                    pval_type = enrich_pval_type, colors = enrich_colors, facet_nrow = 3,
                    title = "GO Over-Representation (Barplot)"))
}

if (nrow(gsea_go_res$table) > 0) {
  print(plot_enrich(gsea_go_res$object, p_type = "dot", n = 5,
                    pval_type = enrich_pval_type, colors = enrich_colors,
                    title = "GO GSEA (BP)"))
}

if (nrow(kegg_ora$table) > 0) {
  print(plot_enrich(kegg_ora$object, p_type = "dot", n = 10,
                    pval_type = enrich_pval_type, colors = enrich_colors,
                    title = "KEGG Over-Representation (Dotplot)"))
  print(plot_enrich(kegg_ora$object, p_type = "bar", n = 10,
                    pval_type = enrich_pval_type, colors = enrich_colors,
                    title = "KEGG Over-Representation (Barplot)"))
}

if (nrow(gsea_kegg_res$table) > 0) {
  print(plot_enrich(gsea_kegg_res$object, p_type = "dot", n = 10,
                    pval_type = enrich_pval_type, colors = enrich_colors,
                    title = "KEGG GSEA"))
}

# 9. WGCNA 共表达网络 ---------------------------------------------------------
wgcna_res <- run_wgcna(log2cpm_mat, sample_info,
                       group_col = "Groups", case = "sepsis", control = "healthy",
                       trait_cols = c("Age", "Gender"),
                       n_var_genes = 8000,           # 保留方差最大的前 8000 基因
                       network_type = "signed",
                       soft_power = NULL,            # NULL = 按无标度拓扑自动选择（偏低时建议手动设 6-8）
                       n_threads = 4,                # WGCNA 并行线程数
                       min_module_size = 30,
                       merge_cut_height = 0.25)

cat(">>> soft power =", wgcna_res$soft_power, "\n")
print(table(wgcna_res$module_colors))

plot_module_trait(wgcna_res, title = "WGCNA Module-Trait Relationships (sepsis vs healthy)")



# 10. 机器学习特征筛选与诊断模型 --------------------------------------------
# 注：第 2 步已自动 source functions/function_ml.R，无需再外部 source 或依赖 yaml
set.seed(42)

# 方式 A：训练折内筛选 + 后端切换；完整用法见 functions/README_ml.md
ml_res <- run_machine_learning(
  expr_data     = log2cpm_mat,      # 已 log2 处理好的矩阵（行=基因，列=样本）
  sample_info   = sample_info,      # 临床分组表
  model_type    = "tidymodels",     # 或 "mlr3"
  models        = c("elastic_net", "random_forest", "svm_rbf"),
  seed          = 42,
  sample_col    = "Sample_ID",
  group_col     = "Groups",
  case_group    = "sepsis",
  control_group = "healthy",
  out_dir       = file.path(path_origin, "dir_temp", "results_ml")
)

# 方式 B：只传独立研究事先固定的基因列表；同队列 DEG/WGCNA 请使用训练折内 feature_selector
# ml_res <- run_machine_learning(
#   expr_data       = log2cpm_mat,
#   sample_info     = sample_info,
#   candidate_genes = external_gene_panel,
#   sample_col      = "Sample_ID",
#   group_col       = "Groups",
#   case_group      = "sepsis",
#   control_group   = "healthy",
#   out_dir         = file.path(path_origin, "dir_temp", "results_ml")
# )

# 方式 C：直接用保存的完整模型预测新样本，不重新筛选或训练。
# model <- readRDS(file.path(ml_res$output_dir, "fitted_model.rds"))
# new_predictions <- predict_machine_learning(model, new_log2cpm_mat)

# 查看最终筛选的标志物与各诊断模型性能汇总
cat(">>> 最终模型输入基因:", paste(ml_res$features, collapse = ", "), "\n")
cat(">>> 最优诊断模型:", ml_res$best_model, "| 训练 CV AUC =", ml_res$auc, "| 独立测试 AUC =", ml_res$test_auc, "\n")
print(ml_res$diagnostic_metrics)

