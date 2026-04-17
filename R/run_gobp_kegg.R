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

run_gobp_kegg <- function(x, file = "enrichment_results.xlsx", timeout = 300) {

  # =========================
  # 依赖检查
  # =========================
  required_pkgs <- c(
    "clusterProfiler",
    "org.Hs.eg.db",
    "openxlsx"
  )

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
  if (!is.numeric(timeout) || length(timeout) != 1 || is.na(timeout) || timeout <= 0) {
    stop("'timeout' must be a positive number.", call. = FALSE)
  }

  # =========================
  # 输入标准化
  # =========================
  if (is.character(x)) {
    x <- list(input = x)
  } else if (is.list(x)) {
    if (length(x) == 0) {
      stop("Input list 'x' is empty.", call. = FALSE)
    }
    is_all_char <- vapply(x, is.character, logical(1))
    if (!all(is_all_char)) {
      stop("When 'x' is a list, every element must be a character vector.", call. = FALSE)
    }
    if (is.null(names(x))) {
      names(x) <- paste0("set", seq_along(x))
    } else {
      empty_name_idx <- which(is.na(names(x)) | names(x) == "")
      if (length(empty_name_idx) > 0) {
        names(x)[empty_name_idx] <- paste0("set", empty_name_idx)
      }
    }
  } else {
    stop("Input 'x' must be a character vector or a list of character vectors.", call. = FALSE)
  }

  # =========================
  # timeout 设置
  # =========================
  old_timeout <- getOption("timeout")
  options(timeout = timeout)
  on.exit(options(timeout = old_timeout), add = TRUE)

  # =========================
  # 工具函数
  # =========================
  clean_genes <- function(genes) {
    genes <- as.character(genes)
    genes <- trimws(genes)
    genes <- genes[!is.na(genes)]
    genes <- genes[genes != ""]
    unique(genes)
  }

  safe_df <- function(obj) {
    if (is.null(obj)) return(data.frame())
    df <- tryCatch(as.data.frame(obj), error = function(e) data.frame())
    if (is.null(df) || nrow(df) == 0) return(data.frame())
    df
  }

  empty_enrich_df <- function() {
    data.frame(
      gene_set = character(),
      ID = character(),
      Description = character(),
      GeneRatio = character(),
      BgRatio = character(),
      pvalue = numeric(),
      p.adjust = numeric(),
      qvalue = numeric(),
      geneID = character(),
      Count = numeric(),
      stringsAsFactors = FALSE
    )
  }

  empty_map_df <- function() {
    data.frame(
      gene_set = character(),
      SYMBOL = character(),
      ENTREZID = character(),
      stringsAsFactors = FALSE
    )
  }

  # =========================
  # 初始化
  # =========================
  go_list <- list()
  kegg_list <- list()
  map_list <- list()
  summary_list <- vector("list", length(x))

  # =========================
  # 主循环
  # =========================
  for (i in seq_along(x)) {

    set_name <- names(x)[i]
    genes <- clean_genes(x[[i]])
    input_n <- length(genes)

    if (input_n == 0) {
      go_list[[set_name]] <- empty_enrich_df()
      kegg_list[[set_name]] <- empty_enrich_df()
      map_list[[set_name]] <- empty_map_df()

      summary_list[[i]] <- data.frame(
        gene_set = set_name,
        input_genes = 0,
        mapped_genes = 0,
        go_terms = 0,
        kegg_terms = 0,
        stringsAsFactors = FALSE
      )
      next
    }

    # SYMBOL -> ENTREZID
    map_df <- tryCatch(
      clusterProfiler::bitr(
        genes,
        fromType = "SYMBOL",
        toType = "ENTREZID",
        OrgDb = org.Hs.eg.db::org.Hs.eg.db
      ),
      error = function(e) data.frame()
    )

    if (nrow(map_df) > 0) {
      map_df <- unique(map_df)
      entrez <- unique(map_df$ENTREZID)
      map_df$gene_set <- set_name
      map_df <- map_df[, c("gene_set", "SYMBOL", "ENTREZID"), drop = FALSE]
    } else {
      entrez <- character(0)
      map_df <- empty_map_df()
    }

    mapped_n <- length(entrez)

    go_df <- empty_enrich_df()
    kegg_df <- empty_enrich_df()

    if (mapped_n > 0) {

      # GO BP
      go_res <- tryCatch(
        clusterProfiler::enrichGO(
          gene = entrez,
          OrgDb = org.Hs.eg.db::org.Hs.eg.db,
          keyType = "ENTREZID",
          ont = "BP",
          pvalueCutoff = 0.05,
          qvalueCutoff = 0.2,
          readable = TRUE
        ),
        error = function(e) NULL
      )

      go_df0 <- safe_df(go_res)
      if (nrow(go_df0) > 0) {
        go_df <- go_df0
        go_df$gene_set <- set_name
        go_df <- go_df[, c("gene_set", setdiff(colnames(go_df), "gene_set")), drop = FALSE]
      }

      # KEGG：仅尝试在线，不再 fallback KEGG.db
      kegg_res <- tryCatch(
        clusterProfiler::enrichKEGG(
          gene = entrez,
          organism = "hsa",
          keyType = "ncbi-geneid",
          pvalueCutoff = 0.05,
          qvalueCutoff = 0.2
        ),
        error = function(e) {
          message(sprintf(
            "Online KEGG failed for '%s': %s",
            set_name, e$message
          ))
          NULL
        }
      )

      kegg_df0 <- safe_df(kegg_res)
      if (nrow(kegg_df0) > 0) {
        kegg_df <- kegg_df0
        kegg_df$gene_set <- set_name
        kegg_df <- kegg_df[, c("gene_set", setdiff(colnames(kegg_df), "gene_set")), drop = FALSE]
      }
    }

    go_list[[set_name]] <- go_df
    kegg_list[[set_name]] <- kegg_df
    map_list[[set_name]] <- map_df

    summary_list[[i]] <- data.frame(
      gene_set = set_name,
      input_genes = input_n,
      mapped_genes = mapped_n,
      go_terms = nrow(go_df),
      kegg_terms = nrow(kegg_df),
      stringsAsFactors = FALSE
    )
  }

  # =========================
  # 合并
  # =========================
  go_all <- do.call(
    rbind,
    lapply(go_list, function(df) if (is.null(df) || nrow(df) == 0) empty_enrich_df() else df)
  )
  kegg_all <- do.call(
    rbind,
    lapply(kegg_list, function(df) if (is.null(df) || nrow(df) == 0) empty_enrich_df() else df)
  )
  map_all <- do.call(
    rbind,
    lapply(map_list, function(df) if (is.null(df) || nrow(df) == 0) empty_map_df() else df)
  )
  summary_df <- do.call(rbind, summary_list)

  if (is.null(go_all)) go_all <- empty_enrich_df()
  if (is.null(kegg_all)) kegg_all <- empty_enrich_df()
  if (is.null(map_all)) map_all <- empty_map_df()

  # =========================
  # 导出 xlsx
  # =========================
  wb <- openxlsx::createWorkbook()

  openxlsx::addWorksheet(wb, "GO_BP")
  openxlsx::writeData(wb, "GO_BP", go_all)

  openxlsx::addWorksheet(wb, "KEGG")
  openxlsx::writeData(wb, "KEGG", kegg_all)

  openxlsx::addWorksheet(wb, "gene_id_map")
  openxlsx::writeData(wb, "gene_id_map", map_all)

  openxlsx::saveWorkbook(wb, file, overwrite = TRUE)

  # =========================
  # print summary
  # =========================
  for (i in seq_len(nrow(summary_df))) {
    s <- summary_df[i, ]
    cat(
      sprintf("[%d] Gene set: %s\n", i, s$gene_set),
      sprintf("    Input genes: %d\n", s$input_genes),
      sprintf("    Mapped genes: %d\n", s$mapped_genes),
      sprintf("    GO BP enriched terms: %d\n", s$go_terms),
      sprintf("    KEGG enriched terms: %d\n\n", s$kegg_terms)
    )
  }

  return(list(
    go_bp = go_list,
    kegg = kegg_list,
    gene_id_map = map_list,
    merged_tables = list(
      go_bp = go_all,
      kegg = kegg_all,
      gene_id_map = map_all
    ),
    summary = summary_df,
    file = file,
    timeout = timeout
  ))
}
