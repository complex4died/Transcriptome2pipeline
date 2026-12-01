library(limma)
library(dplyr)

#' 标准 limma 差异表达分析模块（适用于 TPM / FPKM / 芯片等连续表达矩阵）
#'
#' @param expr_matrix 纯数值表达矩阵（行名为基因，列名为样本）
#' @param sample_info 临床信息数据框（需包含 Sample_ID 列与分组列）
#' @param group_col 分组列名，如 "Groups"
#' @param case 实验组/疾病组名称，如 "Tumor"
#' @param control 对照组/健康组名称，如 "Normal"
#' @param covariates 协变量向量（如 c("Age", "Gender")，NULL 为不校正）
#' @param log2_transform 是否对矩阵执行 log2(x + log2_offset) 转换，默认 FALSE（假设输入已 log2 化）
#' @param log2_offset log2_transform = TRUE 时添加的伪计数偏移量，默认 1
#' @param trend 是否在 eBayes 中开启均值-方差趋势估计（TPM/FPKM 推荐 TRUE），默认 TRUE
#' @param robust 是否在 eBayes 中开启稳健经验贝叶斯估计，默认 FALSE
#' @param logfc_cutoff log2FC 绝对值阈值，默认 1.5
#' @param pval_cutoff P值筛选阈值，默认 0.05
#' @param pval_type 筛选使用的统计指标："padj"（默认，FDR校正P值）或 "pvalue"（原始P值）
#' @return list 包含 3 个元素：table, summary, sig_genes（与 run_deg 完全一致，可直接衔接火山图/热图/富集分析）
run_deg_limma <- function(expr_matrix,
                          sample_info,
                          group_col      = "Groups",
                          case           = "sepsis",
                          control        = "healthy",
                          covariates     = NULL,
                          log2_transform = FALSE,
                          log2_offset    = 1,
                          trend          = TRUE,
                          robust         = FALSE,
                          logfc_cutoff   = 1.5,
                          pval_cutoff    = 0.05,
                          pval_type      = c("padj", "pvalue")) {

  pval_type <- match.arg(pval_type)

  # -------------------------------------------------------------------------
  # 1. 样本对齐与合法性检查
  # -------------------------------------------------------------------------
  common_samples <- intersect(colnames(expr_matrix), sample_info$Sample_ID)
  if (length(common_samples) == 0) {
    stop("表达矩阵列名与 sample_info 的 Sample_ID 无任何重合！请核对样本名。")
  }

  mat  <- as.matrix(expr_matrix[, common_samples, drop = FALSE])
  meta <- sample_info[match(common_samples, sample_info$Sample_ID), , drop = FALSE]

  # 确保基准水平（control 在前，case 在后）
  meta[[group_col]] <- factor(meta[[group_col]], levels = c(control, case))

  # -------------------------------------------------------------------------
  # 2. 协变量缺失值处理
  # -------------------------------------------------------------------------
  if (!is.null(covariates)) {
    valid_covs <- intersect(covariates, colnames(meta))
    if (length(valid_covs) != length(covariates)) {
      warning("部分协变量未找到，仅使用有效协变量: ", paste(valid_covs, collapse = ", "))
    }
    complete_idx <- complete.cases(meta[, c(group_col, valid_covs), drop = FALSE])
    if (sum(!complete_idx) > 0) {
      message(sprintf(">>> 检测到协变量存在 NA，已自动剔除 %d 个样本...", sum(!complete_idx)))
      mat  <- mat[, complete_idx, drop = FALSE]
      meta <- meta[complete_idx, , drop = FALSE]
    }
    covariates <- valid_covs
  }

  # -------------------------------------------------------------------------
  # 3. 可选 log2 转换开关（默认 FALSE）与零方差基因过滤
  # -------------------------------------------------------------------------
  if (isTRUE(log2_transform)) {
    if (any(mat < 0, na.rm = TRUE)) {
      stop("表达矩阵存在负值，无法执行 log2(x + offset) 转换，请检查输入数据或关闭 log2_transform。")
    }
    message(sprintf(">>> [limma] 已开启 log2 转换: log2(x + %g)", log2_offset))
    mat <- log2(mat + log2_offset)
  } else {
    max_val <- suppressWarnings(max(mat, na.rm = TRUE))
    if (is.finite(max_val) && max_val > 100) {
      warning(sprintf("检测到表达矩阵最大值高达 %.2f，疑似尚未做 log2 转换；若输入为原始 TPM，请设置 log2_transform = TRUE。", max_val))
    }
  }

  keep_genes <- apply(mat, 1, function(x) {
    vals <- x[!is.na(x)]
    length(vals) >= 2 && stats::var(vals) > 0
  })
  if (sum(!keep_genes) > 0) {
    message(sprintf(">>> [limma] 已过滤 %d 个零方差或缺失基因...", sum(!keep_genes)))
    mat <- mat[keep_genes, , drop = FALSE]
  }

  message(sprintf(">>> [DEG] 样本量: %d | 算法: limma (log2_transform = %s, trend = %s) | 比较组: %s (Case) vs %s (Control)",
                  ncol(mat), as.character(log2_transform), as.character(trend), case, control))
  if (!is.null(covariates) && length(covariates) > 0) {
    message(">>> [DEG] 纳入多因素校正: ", paste(covariates, collapse = " + "))
  }

  # -------------------------------------------------------------------------
  # 4. limma 线性模型拟合与经验贝叶斯检验
  # -------------------------------------------------------------------------
  if (!is.null(covariates) && length(covariates) > 0) {
    formula_str <- paste("~ 0 +", group_col, "+", paste(covariates, collapse = " + "))
  } else {
    formula_str <- paste("~ 0 +", group_col)
  }
  design <- model.matrix(as.formula(formula_str), data = meta)

  colnames(design) <- make.names(colnames(design))
  col_case    <- make.names(paste0(group_col, case))
  col_control <- make.names(paste0(group_col, control))

  fit          <- lmFit(mat, design)
  contrast_str <- paste0(col_case, " - ", col_control)
  contrast_mat <- makeContrasts(contrasts = contrast_str, levels = design)

  fit2 <- contrasts.fit(fit, contrast_mat)
  fit2 <- eBayes(fit2, trend = trend, robust = robust)

  raw_deg <- topTable(fit2, number = Inf, adjust.method = "BH") %>%
    tibble::rownames_to_column(var = "symbol") %>%
    dplyr::rename(
      log2FC  = logFC,
      AveExpr = AveExpr,
      pvalue  = P.Value,
      padj    = adj.P.Val
    )

  # -------------------------------------------------------------------------
  # 5. 核心清洗：根据 pval_type 进行 Change 标注 + 绝对值降序排列
  # -------------------------------------------------------------------------
  stat_col <- if (pval_type == "padj") "padj" else "pvalue"

  deg_clean <- raw_deg %>%
    mutate(
      Change = case_when(
        !is.na(.data[[stat_col]]) & .data[[stat_col]] < pval_cutoff & log2FC >= logfc_cutoff  ~ "Up",
        !is.na(.data[[stat_col]]) & .data[[stat_col]] < pval_cutoff & log2FC <= -logfc_cutoff ~ "Down",
        TRUE ~ "Stable"
      )
    ) %>%
    arrange(desc(abs(log2FC))) %>%
    dplyr::select(symbol, log2FC, AveExpr, pvalue, padj, Change, everything())

  # -------------------------------------------------------------------------
  # 6. 统计与多元素打包返回
  # -------------------------------------------------------------------------
  n_up     <- sum(deg_clean$Change == "Up")
  n_down   <- sum(deg_clean$Change == "Down")
  n_stable <- sum(deg_clean$Change == "Stable")

  message("=================================================================")
  message(sprintf(">>> [统计摘要] 总基因数: %d | Up: %d | Down: %d | Stable: %d",
                  nrow(deg_clean), n_up, n_down, n_stable))
  message(sprintf(">>> [当前阈值] |log2FC| >= %.2f 且 %s < %.3f",
                  logfc_cutoff, pval_type, pval_cutoff))

  if (n_up + n_down == 0 && pval_type == "padj") {
    message(">>> [提示] 当前在 padj 严格阈值下未筛选出显著基因，建议尝试传入 pval_type = 'pvalue' 进行探索！")
  }
  message("=================================================================")

  summary_counts <- c(
    Total  = nrow(deg_clean),
    Up     = n_up,
    Down   = n_down,
    Stable = n_stable
  )

  sig_genes_vec <- deg_clean %>%
    dplyr::filter(Change %in% c("Up", "Down")) %>%
    dplyr::pull(symbol)

  return(list(
    table     = deg_clean,
    summary   = summary_counts,
    sig_genes = sig_genes_vec
  ))
}
