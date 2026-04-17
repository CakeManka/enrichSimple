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

plot_gobp_kegg_top_batch <- function(
    res,
    type = c("GO_BP", "KEGG"),
    top_n = 8,
    outdir = ".",
    prefix = "enrich",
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

  if (!is.numeric(top_n) || length(top_n) != 1 || is.na(top_n) || top_n <= 0) {
    stop("'top_n' must be a positive number.", call. = FALSE)
  }
  top_n <- as.integer(top_n)

  if (!is.character(outdir) || length(outdir) != 1 || is.na(outdir) || outdir == "") {
    stop("'outdir' must be a non-empty character string.", call. = FALSE)
  }

  if (!dir.exists(outdir)) {
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  }

  if (!is.character(prefix) || length(prefix) != 1 || is.na(prefix)) {
    stop("'prefix' must be a character string.", call. = FALSE)
  }
  if (prefix == "") {
    prefix <- "enrich"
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

  if (length(data_list) == 0) {
    stop(sprintf("No %s results found in result object.", type), call. = FALSE)
  }

  # =========================
  # 工具函数
  # =========================
  make_safe_filename <- function(x) {
    x <- as.character(x)
    x <- trimws(x)
    x <- gsub("[\\\\/:*?\"<>|]", "_", x)
    x <- gsub("\\s+", "_", x)
    x <- gsub("_+", "_", x)
    x <- gsub("^_+|_+$", "", x)
    if (x == "") x <- "plot"
    x
  }

  build_title <- function(type, set_name, n_terms) {
    sprintf("%s enrichment - %s (top %d)", type, set_name, n_terms)
  }

  empty_summary_row <- function(set_name, status, n_total = 0, n_plot = 0, file = NA_character_) {
    data.frame(
      gene_set = set_name,
      type = type,
      status = status,
      total_terms = n_total,
      plotted_terms = n_plot,
      file = file,
      stringsAsFactors = FALSE
    )
  }

  # =========================
  # 批量作图
  # =========================
  plot_list <- list()
  file_list <- list()
  summary_list <- list()

  for (set_name in names(data_list)) {

    df <- data_list[[set_name]]

    if (is.null(df) || nrow(df) == 0) {
      message(sprintf("Skip '%s' (%s): no enrichment results.", set_name, type))
      summary_list[[set_name]] <- empty_summary_row(
        set_name = set_name,
        status = "no_results",
        n_total = 0,
        n_plot = 0,
        file = NA_character_
      )
      next
    }

    required_cols <- c("Description", "p.adjust", "Count")
    missing_cols <- setdiff(required_cols, colnames(df))
    if (length(missing_cols) > 0) {
      message(sprintf(
        "Skip '%s' (%s): missing required columns: %s",
        set_name, type, paste(missing_cols, collapse = ", ")
      ))
      summary_list[[set_name]] <- empty_summary_row(
        set_name = set_name,
        status = "missing_columns",
        n_total = nrow(df),
        n_plot = 0,
        file = NA_character_
      )
      next
    }

    df <- as.data.frame(df, stringsAsFactors = FALSE)
    df <- df[!is.na(df$Description) & trimws(df$Description) != "", , drop = FALSE]
    df <- df[!is.na(df$p.adjust), , drop = FALSE]

    if (nrow(df) == 0) {
      message(sprintf("Skip '%s' (%s): no valid rows after filtering.", set_name, type))
      summary_list[[set_name]] <- empty_summary_row(
        set_name = set_name,
        status = "no_valid_rows",
        n_total = 0,
        n_plot = 0,
        file = NA_character_
      )
      next
    }

    df <- df[order(df$p.adjust, decreasing = FALSE), , drop = FALSE]
    rownames(df) <- NULL

    n_total <- nrow(df)
    plot_df <- utils::head(df, top_n)

    if (nrow(plot_df) == 0) {
      message(sprintf("Skip '%s' (%s): no rows available for plotting.", set_name, type))
      summary_list[[set_name]] <- empty_summary_row(
        set_name = set_name,
        status = "no_plot_rows",
        n_total = n_total,
        n_plot = 0,
        file = NA_character_
      )
      next
    }

    plot_df$log10Padj <- suppressWarnings(-log10(plot_df$p.adjust))

    finite_vals <- plot_df$log10Padj[is.finite(plot_df$log10Padj)]
    if (length(finite_vals) == 0) {
      message(sprintf("Skip '%s' (%s): all -log10(p.adjust) values are non-finite.", set_name, type))
      summary_list[[set_name]] <- empty_summary_row(
        set_name = set_name,
        status = "non_finite_log10",
        n_total = n_total,
        n_plot = 0,
        file = NA_character_
      )
      next
    }

    max_finite <- max(finite_vals, na.rm = TRUE)
    plot_df$log10Padj[!is.finite(plot_df$log10Padj)] <- max_finite + 1

    # 从小到大排，图顶端显示更显著的条目
    plot_df <- plot_df[order(plot_df$log10Padj, decreasing = FALSE), , drop = FALSE]
    plot_df$Description <- factor(plot_df$Description, levels = plot_df$Description)

    x_max <- max(plot_df$log10Padj, na.rm = TRUE)
    x_limit <- x_max * 1.15
    if (!is.finite(x_limit) || x_limit <= 0) {
      x_limit <- x_max + 1
    }

    title_text <- build_title(type, set_name, nrow(plot_df))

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
        title = title_text,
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

    pdf_file <- file.path(
      outdir,
      sprintf(
        "%s_%s_%s_top%d.pdf",
        make_safe_filename(prefix),
        make_safe_filename(type),
        make_safe_filename(set_name),
        top_n
      )
    )

    ggplot2::ggsave(
      filename = pdf_file,
      plot = p,
      width = width,
      height = height
    )

    plot_list[[set_name]] <- p
    file_list[[set_name]] <- pdf_file
    summary_list[[set_name]] <- empty_summary_row(
      set_name = set_name,
      status = "saved",
      n_total = n_total,
      n_plot = nrow(plot_df),
      file = pdf_file
    )

    message(sprintf("Saved: %s", pdf_file))
  }

  summary_df <- do.call(rbind, summary_list)

  if (length(plot_list) == 0) {
    warning(sprintf("No %s plots were generated.", type), call. = FALSE)
  }

  return(list(
    plots = plot_list,
    files = file_list,
    summary = summary_df,
    type = type,
    top_n = top_n,
    outdir = outdir,
    prefix = prefix
  ))
}
