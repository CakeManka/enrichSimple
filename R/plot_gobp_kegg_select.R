#' Run GO BP and KEGG enrichment analysis
#'
#' @param x A character vector of genes or a named list of character vectors.
#' @param file Output xlsx file path.
#' @param timeout Timeout in seconds for online KEGG queries.
#'
#' @return A list containing GO BP results, KEGG results, gene ID mapping,
#' merged tables, summary, output file path, and timeout.
#' @export
run_gobp_kegg <- function(x, file = "enrichment_results.xlsx", timeout = 300) {
  ...
}

plot_gobp_kegg_selected <- function(
    res,
    gene_set,
    type = c("GO_BP", "KEGG"),
    selected,
    file = "selected_enrichment_barplot.pdf",
    title = NULL,
    low_color = "#E8D9F3",
    high_color = "#8E63B0",
    width = 8.8,
    height = 5.8
) {

  # =========================
  # 依赖检查
  # =========================
  required_pkgs <- c("ggplot2")
  missing_pkgs <- required_pkgs[!vapply(required_pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing_pkgs) > 0) {
    stop(
      "Missing required packages: ",
      paste(missing_pkgs, collapse = ", "),
      call. = FALSE
    )
  }

  # =========================
  # 参数检查
  # =========================
  type <- match.arg(type)

  if (!is.list(res)) {
    stop("'res' must be the result object returned by run_gobp_kegg().", call. = FALSE)
  }

  if (!is.character(gene_set) || length(gene_set) != 1 || is.na(gene_set) || gene_set == "") {
    stop("'gene_set' must be a single non-empty character string.", call. = FALSE)
  }

  if (missing(selected) || is.null(selected)) {
    stop("'selected' must be provided as a character vector of IDs or Descriptions.", call. = FALSE)
  }

  if (!is.character(selected)) {
    stop("'selected' must be a character vector of IDs or Descriptions.", call. = FALSE)
  }

  if (!is.character(file) || length(file) != 1 || is.na(file) || file == "") {
    stop("'file' must be a non-empty character string.", call. = FALSE)
  }

  if (!is.numeric(width) || length(width) != 1 || is.na(width) || width <= 0) {
    stop("'width' must be a positive number.", call. = FALSE)
  }

  if (!is.numeric(height) || length(height) != 1 || is.na(height) || height <= 0) {
    stop("'height' must be a positive number.", call. = FALSE)
  }

  # =========================
  # 选择数据源
  # =========================
  if (type == "GO_BP") {
    if (is.null(res$go_bp)) {
      stop("Result object does not contain 'go_bp'.", call. = FALSE)
    }
    data_list <- res$go_bp
  } else {
    if (is.null(res$kegg)) {
      stop("Result object does not contain 'kegg'.", call. = FALSE)
    }
    data_list <- res$kegg
  }

  if (is.null(names(data_list)) || !(gene_set %in% names(data_list))) {
    stop(sprintf("Gene set '%s' not found in result object.", gene_set), call. = FALSE)
  }

  df <- data_list[[gene_set]]

  if (is.null(df) || nrow(df) == 0) {
    stop(sprintf("No %s enrichment results found for gene set '%s'.", type, gene_set), call. = FALSE)
  }

  required_cols <- c("ID", "Description", "p.adjust", "Count")
  missing_cols <- setdiff(required_cols, colnames(df))
  if (length(missing_cols) > 0) {
    stop(
      sprintf(
        "The result table for gene set '%s' is missing required columns: %s",
        gene_set, paste(missing_cols, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # =========================
  # 清洗与排序
  # =========================
  df <- as.data.frame(df, stringsAsFactors = FALSE)
  df <- df[!is.na(df$ID) & df$ID != "", , drop = FALSE]
  df <- df[!is.na(df$Description) & df$Description != "", , drop = FALSE]
  df <- df[!is.na(df$p.adjust), , drop = FALSE]

  if (nrow(df) == 0) {
    stop(sprintf("No valid %s rows available for plotting in gene set '%s'.", type, gene_set), call. = FALSE)
  }

  df <- df[order(df$p.adjust, decreasing = FALSE), , drop = FALSE]
  rownames(df) <- NULL

  # =========================
  # selected 仅支持：
  # 1. ID
  # 2. Description
  # 自动判断优先级：
  #   先匹配 ID
  #   再匹配 Description
  # =========================
  selected <- unique(trimws(as.character(selected)))
  selected <- selected[!is.na(selected)]
  selected <- selected[selected != ""]

  if (length(selected) == 0) {
    stop("No valid values found in 'selected'.", call. = FALSE)
  }

  selected_in_id <- selected[selected %in% df$ID]
  selected_in_desc <- selected[selected %in% df$Description]

  if (length(selected_in_id) > 0 && length(selected_in_desc) > 0) {
    message("Selected values matched both 'ID' and 'Description'; using ID matching first.")
  }

  if (length(selected_in_id) > 0) {
    plot_df <- df[df$ID %in% selected_in_id, , drop = FALSE]

    # 按用户输入顺序排列
    plot_df$ID <- factor(plot_df$ID, levels = selected[selected %in% plot_df$ID])
    plot_df <- plot_df[order(plot_df$ID), , drop = FALSE]
    plot_df$ID <- as.character(plot_df$ID)

  } else if (length(selected_in_desc) > 0) {
    plot_df <- df[df$Description %in% selected_in_desc, , drop = FALSE]

    # 按用户输入顺序排列
    plot_df$Description <- factor(
      plot_df$Description,
      levels = selected[selected %in% plot_df$Description]
    )
    plot_df <- plot_df[order(plot_df$Description), , drop = FALSE]
    plot_df$Description <- as.character(plot_df$Description)

  } else {
    stop("None of the selected IDs or Descriptions were found in the enrichment results.", call. = FALSE)
  }

  if (nrow(plot_df) == 0) {
    stop("No pathways available for plotting.", call. = FALSE)
  }

  # =========================
  # 构造绘图数据
  # y 轴统一用 Description 显示
  # =========================
  plot_df$log10Padj <- -log10(plot_df$p.adjust)

  finite_vals <- plot_df$log10Padj[is.finite(plot_df$log10Padj)]
  if (length(finite_vals) == 0) {
    stop("All -log10(p.adjust) values are non-finite; cannot plot.", call. = FALSE)
  }

  max_finite <- max(finite_vals, na.rm = TRUE)
  plot_df$log10Padj[!is.finite(plot_df$log10Padj)] <- max_finite + 1

  plot_df <- plot_df[order(plot_df$log10Padj, decreasing = FALSE), , drop = FALSE]
  plot_df$Description <- factor(plot_df$Description, levels = plot_df$Description)

  if (is.null(title)) {
    title <- sprintf("%s enrichment - %s", type, gene_set)
  }

  x_max <- max(plot_df$log10Padj, na.rm = TRUE)
  x_limit <- x_max * 1.15
  if (!is.finite(x_limit) || x_limit <= 0) {
    x_limit <- x_max + 1
  }

  # =========================
  # 绘图
  # =========================
  p <- ggplot2::ggplot(
    plot_df,
    ggplot2::aes(x = log10Padj, y = Description, fill = log10Padj)
  ) +
    ggplot2::geom_col(width = 0.72) +
    ggplot2::geom_text(
      ggplot2::aes(label = Count),
      hjust = -0.2,
      size = 4
    ) +
    ggplot2::scale_fill_gradient(
      low = low_color,
      high = high_color
    ) +
    ggplot2::labs(
      title = title,
      x = expression(-log[10](adjusted~P)),
      y = NULL
    ) +
    ggplot2::theme_classic(base_size = 14) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
      axis.text.y = ggplot2::element_text(size = 11, face = "bold"),
      axis.text.x = ggplot2::element_text(color = "black"),
      axis.title.x = ggplot2::element_text(face = "bold"),
      legend.position = "none"
    ) +
    ggplot2::expand_limits(x = x_limit)

  ggplot2::ggsave(
    filename = file,
    plot = p,
    width = width,
    height = height
  )

  message(sprintf("Saved: %s", file))

  return(p)
}
