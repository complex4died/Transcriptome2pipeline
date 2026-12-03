rm(list = ls())

path_origin <- "/Users/latterday/Desktop/Project/Rebuild/R/"
path_origin <- path.expand(path_origin)   # 展开 ~，避免部分文件函数不识别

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

# 方式 A（推荐）：联合差异基因 sig_genes 与 WGCNA 关键模块基因（DEGs ∩ WGCNA）
ml_res <- run_machine_learning(
  expr_data     = log2cpm_mat,      # 已 log2 处理好的矩阵（行=基因，列=样本）
  sample_info   = sample_info,      # 临床分组表
  deg_res       = list(sig_genes = sig_genes),
  wgcna_res     = wgcna_res,        # 若不做 WGCNA，传 NULL 即可
  sample_col    = "Sample_ID",
  group_col     = "Groups",
  case_group    = "sepsis",
  control_group = "healthy",
  out_dir       = file.path(path_origin, "dir_temp", "results_ml")
)

# 方式 B：直接传入自定义候选基因列表（如仅用 sig_genes 或手动指定基因）
# ml_res <- run_machine_learning(
#   expr_data       = log2cpm_mat,
#   sample_info     = sample_info,
#   candidate_genes = sig_genes,
#   sample_col      = "Sample_ID",
#   group_col       = "Groups",
#   case_group      = "sepsis",
#   control_group   = "healthy",
#   out_dir         = file.path(path_origin, "dir_temp", "results_ml")
# )

# 方式 C：已有最终生物标志物，跳过特征筛选，直接跑 10 种诊断模型对比 + ROC/校准/DCA/SHAP
# biomarkers <- ml_res$biomarkers
# X_bio <- t(log2cpm_mat[biomarkers, , drop = FALSE])
# Y_bin <- as.numeric(sample_info$Groups[match(rownames(X_bio), sample_info$Sample_ID)] == "sepsis")
# diag_res <- run_diagnostic_modeling(X_bio, Y_bin, out_dir = file.path(path_origin, "dir_temp", "results_ml"))

# 查看最终筛选的标志物与各诊断模型性能汇总
cat(">>> 共识标志物:", paste(ml_res$biomarkers, collapse = ", "), "\n")
cat(">>> 最优诊断模型:", ml_res$best_model, "| CV AUC =", ml_res$auc, "\n")
print(ml_res$diagnostic_metrics)

