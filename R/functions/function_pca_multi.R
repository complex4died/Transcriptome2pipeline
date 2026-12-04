# 已合并至 function_pca.R：plot_pca() 现在原生支持多分组与自定义配色。
# 本文件仅保留兼容别名，可安全删除。

#' @deprecated 请使用 function_pca.R 中的 plot_pca()
#' @export
plot_pca_multi <- function(...) {
  warning("plot_pca_multi() 已合并到 plot_pca()，请改用 plot_pca()。", call. = FALSE)
  plot_pca(...)
}