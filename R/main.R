#!/usr/bin/env Rscript
# ==============================================================================
# 转录组分析工具箱 · 主入口（一键跑通全流程并落盘）
#
# 用法：
#   Rscript R/main.R [--参数=值 ...]
#
# 参数：
#   --data-dir=DIR     输入目录，需含 exp_count.csv 与 sample_info.csv（默认 R/datas）
#   --out-dir=DIR      结果目录（默认 <项目根>/Results）
#   --case=NAME        实验组标签（默认 sepsis）
#   --control=NAME     对照组标签（默认 healthy）
#   --covariates=A,B   协变量列，留空表示不校正（默认空）
#   --logfc=1.5        |log2FC| 筛选阈值
#   --pval=0.05        P 值筛选阈值
#   --pval-type=padj   padj 或 pvalue
#   --skip=a,b         跳过指定步骤，可选 pca/heatmap/enrichment/kegg/wgcna/ml
#   --help             打印帮助
#
# 输出结构：
#   Results/Degs/        deg_table.csv、deg_summary.csv、volcano.pdf、heatmap.pdf
#   Results/QC/          pca.pdf
#   Results/Enrichment/  *_table.csv、*_dot.pdf
#   Results/WGCNA/       module_colors.csv、module_trait_cor.csv、module_trait.pdf
#   Results/ML/          run_machine_learning() 的独立运行子目录
#   Results/session_info.txt  运行配置 + sessionInfo()
# ==============================================================================

# ------------------------------------------------------------------------------
# 0. 基础工具（仅服务于本入口脚本）
# ------------------------------------------------------------------------------

# 脚本所在目录：兼容 Rscript 与 source()，避免硬编码绝对路径
script_dir <- function() {
  file_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(file_arg) == 1L) {
    return(dirname(normalizePath(sub("^--file=", "", file_arg))))
  }
  normalizePath("R", mustWork = FALSE)
}

print_help <- function() {
  cat(readLines(normalizePath(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1]),
                              mustWork = FALSE)),
      sep = "\n")
}

run_step <- function(label, code) {
  message("\n>>> [", label, "] 开始 ...")
  t0 <- Sys.time()
  out <- force(code)
  message(">>> [", label, "] 完成，用时 ",
          round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1), " 秒")
  out
}

# ggplot 对象落盘：PDF 必出，PNG 尽力而为
save_gg <- function(p, file_base, width = 7, height = 5.5) {
  ggplot2::ggsave(paste0(file_base, ".pdf"), plot = p, width = width, height = height)
  try(ggplot2::ggsave(paste0(file_base, ".png"), plot = p, width = width, height = height, dpi = 300),
      silent = TRUE)
  invisible(paste0(file_base, ".pdf"))
}

# 设备型绘图落盘（ComplexHeatmap / WGCNA labeledHeatmap）
save_device_plot <- function(plot_fun, file_base, width = 8, height = 6, res = 300) {
  grDevices::pdf(paste0(file_base, ".pdf"), width = width, height = height)
  tryCatch(plot_fun(), finally = grDevices::dev.off())
  tryCatch({
    grDevices::png(paste0(file_base, ".png"), width = width, height = height, units = "in", res = res)
    plot_fun()
  }, error = function(e) {
    message(">>> [Plot] PNG 导出失败，已保留 PDF：", conditionMessage(e))
  }, finally = {
    if (grDevices::dev.cur() > 1L) grDevices::dev.off()
  })
  invisible(paste0(file_base, ".pdf"))
}

write_csv <- function(x, path) {
  utils::write.csv(x, path, row.names = FALSE, fileEncoding = "UTF-8")
  invisible(path)
}

# ------------------------------------------------------------------------------
# 1. 参数解析
# ------------------------------------------------------------------------------
parse_args <- function(argv, root) {
  opts <- list(
    data_dir   = file.path(root, "datas"),
    out_dir    = file.path(dirname(root), "Results"),
    case       = "sepsis",
    control    = "healthy",
    covariates = "",
    logfc      = 1.5,
    pval       = 0.05,
    pval_type  = "padj",
    skip       = ""
  )

  if (any(argv %in% c("--help", "-h"))) {
    print_help()
    quit(save = "no", status = 0)
  }

  key_map <- c("data-dir" = "data_dir", "out-dir" = "out_dir", "case" = "case",
               "control" = "control", "covariates" = "covariates", "logfc" = "logfc",
               "pval" = "pval", "pval-type" = "pval_type", "skip" = "skip")

  for (a in argv) {
    if (!startsWith(a, "--")) {
      stop("无法识别的参数：", a, "（参数须以 -- 开头，见 Rscript R/main.R --help）", call. = FALSE)
    }
    kv  <- strsplit(sub("^--", "", a), "=", fixed = TRUE)[[1]]
    key <- kv[1]
    val <- if (length(kv) > 1L) paste(kv[-1], collapse = "=") else "TRUE"
    if (!key %in% names(key_map)) {
      stop("未知参数 --", key, "（见 Rscript R/main.R --help）", call. = FALSE)
    }
    opts[[key_map[[key]]]] <- val
  }

  split_opt <- function(x) {
    x <- trimws(strsplit(x, ",", fixed = TRUE)[[1]])
    x[nzchar(x)]
  }
  opts$covariates <- split_opt(opts$covariates)
  opts$skip       <- split_opt(opts$skip)
  opts$logfc      <- as.numeric(opts$logfc)
  opts$pval       <- as.numeric(opts$pval)

  if (length(opts$logfc) != 1L || !is.finite(opts$logfc) || opts$logfc < 0) {
    stop("--logfc 必须为非负数值", call. = FALSE)
  }
  if (length(opts$pval) != 1L || !is.finite(opts$pval) || opts$pval <= 0 || opts$pval > 1) {
    stop("--pval 必须位于 (0, 1] 区间", call. = FALSE)
  }
  if (!opts$pval_type %in% c("padj", "pvalue")) {
    stop("--pval-type 只支持 padj 或 pvalue", call. = FALSE)
  }
  valid_skip <- c("pca", "heatmap", "enrichment", "kegg", "wgcna", "ml")
  bad <- setdiff(opts$skip, valid_skip)
  if (length(bad)) {
    stop("--skip 含未知步骤：", paste(bad, collapse = ", "),
         "（可选：", paste(valid_skip, collapse = ", "), "）", call. = FALSE)
  }
  opts
}

# ------------------------------------------------------------------------------
# 2. 主流程
# ------------------------------------------------------------------------------
main <- function() {
  root <- script_dir()
  opts <- parse_args(commandArgs(trailingOnly = TRUE), root)

  message(">>> [Init] 项目根目录：", dirname(root))
  message(">>> [Init] 输入目录：", opts$data_dir)
  message(">>> [Init] 输出目录：", opts$out_dir)

  func_dir <- file.path(root, "functions")
  funcs <- list.files(func_dir, pattern = "\\.R$", full.names = TRUE)
  if (!length(funcs)) stop("未找到功能模块：", func_dir, call. = FALSE)
  invisible(lapply(funcs, source))

  # ---- 读取输入 --------------------------------------------------------------
  exp_file  <- file.path(opts$data_dir, "exp_count.csv")
  info_file <- file.path(opts$data_dir, "sample_info.csv")
  for (f in c(exp_file, info_file)) {
    if (!file.exists(f)) stop("缺少输入文件：", f, call. = FALSE)
  }

  exp_tbl     <- data.table::fread(exp_file)
  sample_info <- as.data.frame(data.table::fread(info_file))

  gene_ids <- as.character(exp_tbl[[1]])
  if (anyNA(gene_ids) || any(!nzchar(gene_ids))) stop("表达矩阵第一列存在空基因名", call. = FALSE)
  dup <- unique(gene_ids[duplicated(gene_ids)])
  if (length(dup)) {
    stop("表达矩阵存在重复基因名：", paste(utils::head(dup, 5), collapse = ", "), call. = FALSE)
  }

  count_mat <- as.matrix(exp_tbl[, -1, with = FALSE])
  rownames(count_mat) <- gene_ids
  storage.mode(count_mat) <- "double"
  if (anyNA(count_mat)) stop("表达矩阵存在缺失值（NA），请先检查输入", call. = FALSE)

  miss <- setdiff(c("Sample_ID", "Groups"), colnames(sample_info))
  if (length(miss)) stop("sample_info.csv 缺少列：", paste(miss, collapse = ", "), call. = FALSE)

  common <- intersect(colnames(count_mat), sample_info$Sample_ID)
  if (!length(common)) stop("表达矩阵列名与 sample_info$Sample_ID 无任何重合", call. = FALSE)
  if (length(common) < ncol(count_mat)) {
    message(sprintf(">>> [Data] %d 个样本缺少临床信息，已排除", ncol(count_mat) - length(common)))
  }
  count_mat <- count_mat[, common, drop = FALSE]

  groups <- as.character(sample_info$Groups[match(common, sample_info$Sample_ID)])
  if (anyNA(groups)) stop("部分样本的 Groups 为空，请先补齐分组信息", call. = FALSE)
  if (!all(c(opts$case, opts$control) %in% groups)) {
    stop("Groups 中找不到 --case / --control 指定的组：", opts$case, " / ", opts$control,
         "（实际分组：", paste(sort(unique(groups)), collapse = ", "), "）", call. = FALSE)
  }
  cov_missing <- setdiff(opts$covariates, colnames(sample_info))
  if (length(cov_missing)) {
    stop("sample_info.csv 缺少协变量列：", paste(cov_missing, collapse = ", "), call. = FALSE)
  }

  message(sprintf(">>> [Data] %d 基因 × %d 样本 | %s: %d | %s: %d",
                  nrow(count_mat), ncol(count_mat),
                  opts$control, sum(groups == opts$control),
                  opts$case, sum(groups == opts$case)))

  # ---- 输出目录 --------------------------------------------------------------
  dirs <- list(
    degs   = file.path(opts$out_dir, "Degs"),
    qc     = file.path(opts$out_dir, "QC"),
    enrich = file.path(opts$out_dir, "Enrichment"),
    wgcna  = file.path(opts$out_dir, "WGCNA"),
    ml     = file.path(opts$out_dir, "ML")
  )
  for (d in dirs) dir.create(d, recursive = TRUE, showWarnings = FALSE)

  t_start <- Sys.time()

  # ---- 1. 标准化 -------------------------------------------------------------
  log2cpm <- run_step("Convert", convert_counts(count_mat, target = "log2cpm"))

  # ---- 2. PCA ----------------------------------------------------------------
  if (!"pca" %in% opts$skip) {
    p_pca <- run_step("PCA", plot_pca(log2cpm, sample_info,
                                      group_col = "Groups",
                                      case      = opts$case,
                                      control   = opts$control,
                                      title     = sprintf("PCA: %s vs %s", opts$case, opts$control)))
    save_gg(p_pca, file.path(dirs$qc, "pca"))
  }

  # ---- 3. 差异分析 -----------------------------------------------------------
  deg <- run_step("DEG", run_deg(count_mat, sample_info,
                                 group_col    = "Groups",
                                 case         = opts$case,
                                 control      = opts$control,
                                 covariates   = if (length(opts$covariates)) opts$covariates else NULL,
                                 logfc_cutoff = opts$logfc,
                                 pval_cutoff  = opts$pval,
                                 pval_type    = opts$pval_type,
                                 method       = "auto",
                                 n_cores      = 4))
  write_csv(deg$table, file.path(dirs$degs, "deg_table.csv"))
  write_csv(data.frame(Metric = names(deg$summary), Count = as.integer(deg$summary)),
            file.path(dirs$degs, "deg_summary.csv"))

  p_volcano <- run_step("Volcano", plot_volcano(deg$table,
                                                pval_type    = opts$pval_type,
                                                pval_cutoff  = opts$pval,
                                                logfc_cutoff = opts$logfc,
                                                title = sprintf("Volcano: %s vs %s", opts$case, opts$control)))
  save_gg(p_volcano, file.path(dirs$degs, "volcano"))

  if (!"heatmap" %in% opts$skip) {
    ht <- run_step("Heatmap", plot_heatmap(log2cpm, deg$table, sample_info,
                                           group_col = "Groups",
                                           case      = opts$case,
                                           control   = opts$control,
                                           top_n     = 25,
                                           title     = sprintf("Top DEGs: %s vs %s", opts$case, opts$control)))
    save_device_plot(function() ComplexHeatmap::draw(ht),
                     file.path(dirs$degs, "heatmap"), width = 10, height = 8)
  }

  # ---- 4. 富集分析 -----------------------------------------------------------
  save_enrich <- function(res, prefix, title) {
    write_csv(res$table, file.path(dirs$enrich, paste0(prefix, "_table.csv")))
    if (is.null(res$object) || !nrow(res$table)) {
      message(">>> [", prefix, "] 无显著结果，仅保留空表")
      return(invisible(NULL))
    }
    p <- try(plot_enrich(res$object, p_type = "dot", n = 10, ont = "ALL",
                         pval_type = opts$pval_type, title = title), silent = TRUE)
    if (inherits(p, "try-error")) {
      message(">>> [", prefix, "] 绘图失败：", conditionMessage(attr(p, "condition")))
    } else {
      save_gg(p, file.path(dirs$enrich, paste0(prefix, "_dot")))
    }
    invisible(NULL)
  }

  if (!"enrichment" %in% opts$skip) {
    sig      <- get_sig_genes(deg$table, direction = "both")
    universe <- get_universe(count_mat)
    ranked   <- rank_genes(deg$table)

    go_ora <- run_step("GO ORA", enrich_go(sig, universe, ont = "ALL", pval_type = opts$pval_type))
    save_enrich(go_ora, "go_ora", "GO Over-Representation (ORA)")

    gsea_go_res <- run_step("GSEA GO", gsea_go(ranked, pval_type = opts$pval_type))
    save_enrich(gsea_go_res, "gsea_go", "GO GSEA")

    if (!"kegg" %in% opts$skip) {
      kegg_ora <- tryCatch(run_step("KEGG ORA", enrich_kegg(sig, universe, pval_type = opts$pval_type)),
                           error = function(e) {
                             warning("KEGG ORA 失败（依赖在线 REST API）：", conditionMessage(e), call. = FALSE)
                             NULL
                           })
      if (!is.null(kegg_ora)) save_enrich(kegg_ora, "kegg_ora", "KEGG Over-Representation (ORA)")

      gsea_kegg_res <- tryCatch(run_step("GSEA KEGG", gsea_kegg(ranked, pval_type = opts$pval_type)),
                                error = function(e) {
                                  warning("KEGG GSEA 失败（依赖在线 REST API）：", conditionMessage(e), call. = FALSE)
                                  NULL
                                })
      if (!is.null(gsea_kegg_res)) save_enrich(gsea_kegg_res, "gsea_kegg", "KEGG GSEA")
    }
  }

  # ---- 5. WGCNA --------------------------------------------------------------
  if (!"wgcna" %in% opts$skip) {
    trait_cols <- intersect(c("Age", "Gender"), colnames(sample_info))
    wgcna_res <- run_step("WGCNA", run_wgcna(log2cpm, sample_info,
                                             group_col    = "Groups",
                                             case         = opts$case,
                                             control      = opts$control,
                                             trait_cols   = trait_cols,
                                             n_var_genes  = 8000,
                                             soft_power   = NULL,
                                             n_threads    = 4))
    gene_names <- colnames(wgcna_res$dat_expr)
    if (length(gene_names) != length(wgcna_res$module_colors)) {
      stop("WGCNA 模块数与基因数不一致，无法导出 module_colors.csv", call. = FALSE)
    }
    write_csv(data.frame(gene   = gene_names,
                         label  = unname(wgcna_res$module_labels),
                         module = unname(wgcna_res$module_colors),
                         stringsAsFactors = FALSE),
              file.path(dirs$wgcna, "module_colors.csv"))
    write_csv(data.frame(module = rownames(wgcna_res$module_trait_cor),
                         wgcna_res$module_trait_cor, check.names = FALSE),
              file.path(dirs$wgcna, "module_trait_cor.csv"))
    write_csv(data.frame(module = rownames(wgcna_res$module_trait_pval),
                         wgcna_res$module_trait_pval, check.names = FALSE),
              file.path(dirs$wgcna, "module_trait_pval.csv"))
    save_device_plot(function() plot_module_trait(wgcna_res),
                     file.path(dirs$wgcna, "module_trait"), width = 9, height = 7)
    message(">>> [WGCNA] soft power = ", wgcna_res$soft_power,
            " | 模块数 = ", length(unique(wgcna_res$module_colors)) - 1L)
  }

  # ---- 6. 机器学习 -----------------------------------------------------------
  if (!"ml" %in% opts$skip) {
    ml_res <- tryCatch(
      run_step("ML", run_machine_learning(
        expr_data     = log2cpm,
        sample_info   = sample_info,
        model_type    = "tidymodels",
        models        = c("elastic_net", "random_forest", "svm_rbf"),
        case_group    = opts$case,
        control_group = opts$control,
        out_dir       = dirs$ml,
        seed          = 42)),
      error = function(e) {
        warning("机器学习步骤失败：", conditionMessage(e), call. = FALSE)
        NULL
      })
    if (!is.null(ml_res)) {
      message(sprintf(">>> [ML] 最优模型：%s | 训练 CV AUC = %.3f | 独立测试 AUC = %.3f",
                      ml_res$best_model, ml_res$auc, ml_res$test_auc))
    }
  }

  # ---- 7. 运行记录 -----------------------------------------------------------
  writeLines(c(
    paste("run_time:", format(Sys.time(), "%Y-%m-%d %H:%M:%S")),
    paste("data_dir:", opts$data_dir),
    paste("case/control:", opts$case, "/", opts$control),
    paste("covariates:", if (length(opts$covariates)) paste(opts$covariates, collapse = ",") else "none"),
    paste("logfc_cutoff:", opts$logfc),
    paste("pval_cutoff:", opts$pval, "(", opts$pval_type, ")"),
    paste("skipped_steps:", if (length(opts$skip)) paste(opts$skip, collapse = ",") else "none"),
    paste("samples:", ncol(count_mat), " genes:", nrow(count_mat)),
    "",
    capture.output(utils::sessionInfo())
  ), file.path(opts$out_dir, "session_info.txt"))

  message(sprintf("\n>>> [Done] 全流程完成，总用时 %.1f 分钟",
                  as.numeric(difftime(Sys.time(), t_start, units = "mins"))))
  message(">>> [Done] 结果目录：", normalizePath(opts$out_dir))
  invisible(opts$out_dir)
}

if (sys.nframe() == 0L) main()