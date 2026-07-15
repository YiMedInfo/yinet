suppressPackageStartupMessages(library(readxl))

args <- commandArgs(trailingOnly = TRUE)

get_arg_value <- function(flag, default = NULL) {
  idx <- which(args == flag)
  if (length(idx) == 0) return(default)
  if (idx == length(args)) return(default)
  return(args[idx + 1])
}

virus_file <- get_arg_value("--virus",
  "D:/DEG_selected_20260618/YIOMICS00001DEG.csv"
)

herb_file <- get_arg_value("--herb",
  "D:/YiNet_herb_ingredient_260617/HerbIngredient_combine/HBIN001991.human_deg_combineP.txt"
)

out_file <- get_arg_value("--out",
  "D:/cmap_demo_result.csv"
)

virus_padj <- as.numeric(get_arg_value("--virus_padj", "0.05"))

virus_logfc <- as.numeric(get_arg_value("--virus_logfc", "0.5"))

top_n_raw <- get_arg_value("--top_n", "ALL")

if (is.null(top_n_raw) || toupper(top_n_raw) %in% c("NULL", "ALL") || top_n_raw == "0") {
  top_n <- NULL
} else {
  top_n <- as.integer(top_n_raw)
  if (is.na(top_n) || top_n <= 0) {
    top_n <- NULL
  }
}

lookup_file <- get_arg_value("--lookup",
  "D:/YIBNWID_Virus2herb_20260618.xlsx"
)

standardize_gene_symbol <- function(gene) {
  if (is.na(gene)) return(NA_character_)
  gene2 <- toupper(trimws(as.character(gene)))
  if (gene2 == "") return(NA_character_)
  return(gene2)
}


read_table_auto <- function(file_path) {
  
  first_lines <- readLines(file_path, n = 5, warn = FALSE)
  first_line <- first_lines[1]

  if (grepl("\t", first_line)) {
    df <- read.table(file_path, header = TRUE, sep = "\t", quote = "",
                     comment.char = "", stringsAsFactors = FALSE,
                     check.names = FALSE)
  } else if (grepl(",", first_line)) {
    df <- read.csv(file_path, header = TRUE, stringsAsFactors = FALSE,
                   check.names = FALSE)
  } else {
    df <- read.table(file_path, header = TRUE, sep = "", quote = "",
                     comment.char = "", stringsAsFactors = FALSE,
                     check.names = FALSE)
  }
  return(df)
}


extract_omics_id <- function(virus_filename) {
  m <- regexpr("YIOMICS\\d+", virus_filename)
  if (m[1] == -1) return(NA_character_)
  return(regmatches(virus_filename, m))
}

extract_ingredient_id <- function(herb_filename) {
  parts <- strsplit(herb_filename, ".", fixed = TRUE)[[1]]
  hbin <- parts[1]
  if (grepl("^HBIN\\d+$", hbin)) {
    return(hbin)
  }
  return(NA_character_)
}

load_lookup_table <- function(lookup_file) {
  df <- read_excel(lookup_file, sheet = 1)
  required <- c("YiNetID", "YIVIRUS_ID", "YiNetworkID", "Organisms ")
  missing_cols <- setdiff(required, colnames(df))

  if (length(missing_cols) > 0) {
    if ("Organisms " %in% missing_cols && "Organisms" %in% colnames(df)) {
      colnames(df)[colnames(df) == "Organisms"] <- "Organisms "
      missing_cols <- setdiff(required, colnames(df))
    }
  }

  if (length(missing_cols) > 0) {
    stop("查找表缺少必要列: ", paste(missing_cols, collapse = ", "))
  }

  lookup <- list()
  for (i in seq_len(nrow(df))) {
    omics_id <- as.character(df$YiNetID[i])
    if (is.na(omics_id) || omics_id == "") next

    lookup[[omics_id]] <- list(
      virusID  = as.character(df$YIVIRUS_ID[i]),
      BNWID    = as.character(df$YiNetworkID[i]),
      organism = as.character(df[["Organisms "]][i])
    )
  }

  return(lookup)
}

lookup_omics_info <- function(omics_id, lookup_table) {
  if (is.na(omics_id) || is.null(lookup_table[[omics_id]])) {
    return(list(virusID = NA_character_, BNWID = NA_character_, organism = NA_character_))
  }
  return(lookup_table[[omics_id]])
}

load_virus_deg <- function(file_path) {

  df <- read_table_auto(file_path)

  old_names <- colnames(df)
  new_names <- old_names

  for (i in seq_along(old_names)) {
    c <- trimws(old_names[i])
    lower_c <- tolower(c)

    if (c == "gene") {
      new_names[i] <- "gene"
    } else if (lower_c == "logfc") {
      new_names[i] <- "logFC"
    } else if (c %in% c("P. Value", "P.Value", "pvalue", "P_value")) {
      new_names[i] <- "pvalue"
    } else if (c %in% c("adj. P. Val", "adj.P.Val", "padj",
                         "P_adjust(BH)", "adj_p")) {
      new_names[i] <- "padj"
    } else if (lower_c == "group") {
      new_names[i] <- "group"
    }
  }

  colnames(df) <- new_names

  if (!("gene" %in% colnames(df))) {
    stop("病毒 DEG 文件缺少必要列: gene (基因名列)")
  }
  if (!("logFC" %in% colnames(df))) {
    stop("病毒 DEG 文件缺少必要列: logFC (log2 Fold Change 列)")
  }

  if (!("padj" %in% colnames(df))) {
    cat("  [警告] 未找到 adjusted p-value 列, 补为 1.0 (即不筛选)\n")
    df$padj <- 1.0
  }
  if (!("pvalue" %in% colnames(df))) {
    df$pvalue <- NA_real_
  }
  if (!("group" %in% colnames(df))) {
    df$group <- ""
  }

  df$gene <- vapply(df$gene, standardize_gene_symbol, character(1))
  df$logFC  <- as.numeric(df$logFC)
  df$padj   <- as.numeric(df$padj)
  df$pvalue <- as.numeric(df$pvalue)

  n_before <- nrow(df)
  df <- df[!is.na(df$gene) & !is.na(df$logFC), , drop = FALSE]

  return(df)
}

load_herb_deg <- function(file_path) {
  cat("\n>>> 步骤 5: 读取中药/成分 DEG 文件\n")

  df <- read_table_auto(file_path)

  old_names <- colnames(df)
  new_names <- old_names

  for (i in seq_along(old_names)) {
    c <- trimws(old_names[i])

    if (c %in% c("Gene_name", "gene", "Gene", "SYMBOL")) {
      new_names[i] <- "gene"
    } else if (c %in% c("Regulation", "regulation")) {
      new_names[i] <- "regulation"
    } else if (c %in% c("LogFC_average", "logFC", "avg_logFC", "logFC_average")) {
      new_names[i] <- "logFC"
    } else if (c %in% c("P_value", "P. Value", "pvalue", "P.Value")) {
      new_names[i] <- "pvalue"
    } else if (c %in% c("P_adjust(BH)", "adj. P. Val", "padj", "adj_p", "P_adjust")) {
      new_names[i] <- "padj"
    }
  }

  colnames(df) <- new_names
  cat("  标准化后列名: ", paste(colnames(df), collapse = ", "), "\n", sep = "")

  if (!("gene" %in% colnames(df))) {
    stop("中药 DEG 文件缺少必要列: gene / Gene_name (基因名列)")
  }
  if (!("logFC" %in% colnames(df))) {
    stop("中药 DEG 文件缺少必要列: logFC / LogFC_average (log2 Fold Change 列)")
  }

  if (!("regulation" %in% colnames(df))) {
    df$logFC_num <- as.numeric(df$logFC)
    df$regulation <- ifelse(df$logFC_num >= 0, "up", "down")
    df$logFC_num <- NULL
    cat("  regulation 列 (根据 logFC 正负)\n")
  }

  if (!("padj" %in% colnames(df))) {
    df$padj <- 1.0
  }
  if (!("pvalue" %in% colnames(df))) {
    df$pvalue <- NA_real_
  }

  df$gene <- vapply(df$gene, standardize_gene_symbol, character(1))
  df$logFC  <- as.numeric(df$logFC)
  df$padj   <- as.numeric(df$padj)
  df$pvalue <- as.numeric(df$pvalue)

  n_before <- nrow(df)
  df <- df[!is.na(df$gene) & !is.na(df$logFC), , drop = FALSE]

  df$abs_logFC <- abs(df$logFC)
  df <- df[order(-df$abs_logFC), , drop = FALSE]
  n_dup <- sum(duplicated(df$gene))
  df <- df[!duplicated(df$gene), , drop = FALSE]
  df$abs_logFC <- NULL

  if (n_dup > 0) {
    cat("  去重: 移除 ", n_dup, " 个重复基因 (保留 |logFC| 最大者)\n", sep = "")
  }

  cat("  最终用于排序的基因数: ", nrow(df), "\n", sep = "")
  cat("  Up 基因数: ", sum(df$regulation == "up"),
      ", Down 基因数: ", sum(df$regulation == "down"), "\n", sep = "")

  return(df)
}

build_virus_signature <- function(virus_df,
                                  padj_cutoff = 0.05,
                                  logfc_cutoff = 1.0,
                                  top_n = NULL) {
  
  df <- virus_df

  n_total <- nrow(df)
  df <- df[which(df$padj <= padj_cutoff), , drop = FALSE]
  cat("  padj <= ", padj_cutoff, ": ", nrow(df), " 个显著基因 (总基因 ",
      n_total, ", 其中 ", n_total - nrow(df), " 个被过滤)\n", sep = "")

  up_df   <- df[which(df$logFC >= logfc_cutoff), , drop = FALSE]
  down_df <- df[which(df$logFC <= -logfc_cutoff), , drop = FALSE]
  cat("  |logFC| >= ", logfc_cutoff, ": up=", nrow(up_df),
      ", down=", nrow(down_df), "\n", sep = "")

  if (nrow(up_df) > 0) {
    up_df <- up_df[order(-up_df$logFC, up_df$padj), , drop = FALSE]
  }
  if (nrow(down_df) > 0) {
    down_df <- down_df[order(down_df$logFC, down_df$padj), , drop = FALSE]
  }

  if (!is.null(top_n)) {
    if (nrow(up_df) > top_n) {
      cat("  Up 基因从 ", nrow(up_df), " 截断到 top ", top_n, "\n", sep = "")
      up_df <- up_df[seq_len(top_n), , drop = FALSE]
    }
    if (nrow(down_df) > top_n) {
      cat("  Down 基因从 ", nrow(down_df), " 截断到 top ", top_n, "\n", sep = "")
      down_df <- down_df[seq_len(top_n), , drop = FALSE]
    }
  } else {
    cat("  top_n = ALL: 不截断，纳入全部满足阈值的 virus up/down 基因\n")
  }

  virus_up   <- up_df$gene
  virus_down <- down_df$gene

  if (length(virus_up) > 0) {
    cat("  Top 5 UP 基因: ",
        paste(head(virus_up, 5), collapse = ", "), "\n", sep = "")
    cat("    (logFC: ",
        paste(round(head(up_df$logFC, 5), 2), collapse = ", "), ")\n", sep = "")
  }
  if (length(virus_down) > 0) {
    cat("  Top 5 DOWN 基因: ",
        paste(head(virus_down, 5), collapse = ", "), "\n", sep = "")
    cat("    (logFC: ",
        paste(round(head(down_df$logFC, 5), 2), collapse = ", "), ")\n", sep = "")
  }

  return(list(up = virus_up, down = virus_down))
}

# 计算 KS-like Enrichment Score
compute_enrichment_score <- function(gene_set, ranked_genes) {
  ranked_genes <- as.character(ranked_genes)
  gene_set     <- unique(as.character(gene_set))

  hits <- ranked_genes %in% gene_set

  n  <- length(ranked_genes)
  nh <- sum(hits)

  if (nh == 0) {
    return(list(es = NA_real_, n_overlap = 0L, reason = "无重叠基因"))
  }
  if (nh == n) {
    return(list(es = NA_real_, n_overlap = nh, reason = "全部覆盖"))
  }

  hit_score  <- 1.0 / nh
  miss_score <- 1.0 / (n - nh)

  running_sum    <- 0.0
  running_values <- numeric(n)

  for (i in seq_len(n)) {
    if (hits[i]) {
      running_sum <- running_sum + hit_score
    } else {
      running_sum <- running_sum - miss_score
    }
    running_values[i] <- running_sum
  }

  max_es <- max(running_values)
  min_es <- min(running_values)
  es <- if (abs(max_es) >= abs(min_es)) max_es else min_es

  return(list(es = as.numeric(es), n_overlap = as.integer(nh), reason = "正常计算"))
}

compute_cmap_score <- function(virus_up, virus_down, herb_df) {

  herb_ranked <- herb_df[order(-herb_df$logFC), , drop = FALSE]
  ranked_genes <- herb_ranked$gene
  
  res_up <- compute_enrichment_score(virus_up, ranked_genes)
  es_up  <- res_up$es
  n_up   <- res_up$n_overlap
  
  res_down <- compute_enrichment_score(virus_down, ranked_genes)
  es_down  <- res_down$es
  n_down   <- res_down$n_overlap

  if (is.na(es_up) && is.na(es_down)) {
    summary_score <- NA_real_
  } else {
    rev_up   <- ifelse(is.na(es_up),   0.0, -es_up)
    rev_down <- ifelse(is.na(es_down), 0.0,  es_down)
    reversal_strength <- (rev_up + rev_down) / 2.0
    summary_score <- -100.0 * reversal_strength
    summary_score <- max(-100.0, min(100.0, summary_score))
  }

  return(list(
    ES_up           = es_up,
    ES_down         = es_down,
    n_overlap_up    = n_up,
    n_overlap_down  = n_down,
    summary_score   = summary_score
  ))
}

#  主流程：串联所有步骤
run_analysis <- function(virus_file, herb_file, out_file,
                         virus_padj = 0.05,
                         virus_logfc = 1.0,
                         top_n = 150,
                         lookup_table = NULL) {

  virus_df <- load_virus_deg(virus_file)
  herb_df  <- load_herb_deg(herb_file)

  sig <- build_virus_signature(
    virus_df     = virus_df,
    padj_cutoff  = virus_padj,
    logfc_cutoff = virus_logfc,
    top_n        = top_n
  )

  virus_up   <- sig$up
  virus_down <- sig$down

  if (length(virus_up) == 0 && length(virus_down) == 0) {
    stop("病毒 signature 为空! 请尝试放宽阈值。")
  }

  score_res <- compute_cmap_score(
    virus_up   = virus_up,
    virus_down = virus_down,
    herb_df    = herb_df
  )

  virus_basename <- basename(virus_file)
  herb_basename  <- basename(herb_file)

  omics_id <- extract_omics_id(virus_basename)
  cat("\n  提取 OMICSID: ", ifelse(is.na(omics_id), "未识别", omics_id), "\n", sep = "")

  ingredient_id <- extract_ingredient_id(herb_basename)
  cat("  提取 Ingredient ID: ", ifelse(is.na(ingredient_id), "未识别", ingredient_id), "\n", sep = "")

  if (!is.null(lookup_table) && !is.na(omics_id)) {
    info <- lookup_omics_info(omics_id, lookup_table)
    cat("  查找结果 -> virusID: ", info$virusID,
        ", BNWID: ", info$BNWID,
        ", organism: ", info$organism, "\n", sep = "")
  } else {
    info <- list(virusID = NA_character_, BNWID = NA_character_, organism = NA_character_)
    if (is.null(lookup_table)) {
      cat("  [提示] 未提供查找表, virusID/BNWID/organism 列为 NA\n")
    }
  }

  result_df <- data.frame(
    virus_file      = virus_basename,
    herb_file       = herb_basename,
    OMICSID         = omics_id,
    virusID         = info$virusID,
    BNWID           = info$BNWID,
    organism        = info$organism,
    ingredient_id   = ingredient_id,
    virus_up_size   = length(virus_up),
    virus_down_size = length(virus_down),
    herb_gene_size  = length(unique(herb_df$gene)),
    ES_up           = ifelse(is.na(score_res$ES_up), NA, round(score_res$ES_up, 6)),
    ES_down         = ifelse(is.na(score_res$ES_down), NA, round(score_res$ES_down, 6)),
    n_overlap_up    = score_res$n_overlap_up,
    n_overlap_down  = score_res$n_overlap_down,
    summary_score   = ifelse(is.na(score_res$summary_score), NA,
                             round(score_res$summary_score, 4)),
    virus_padj_cut  = virus_padj,
    virus_logfc_cut = virus_logfc,
    top_n           = ifelse(is.null(top_n), "ALL", as.character(top_n)),
    stringsAsFactors = FALSE
  )

  write.csv(result_df, out_file, row.names = FALSE, quote = FALSE)

  return(invisible(result_df))
}


cat("开始 CMap 分析...\n")

lookup_table <- load_lookup_table(lookup_file)

result <- run_analysis(
  virus_file   = virus_file,
  herb_file    = herb_file,
  out_file     = out_file,
  virus_padj   = virus_padj,
  virus_logfc  = virus_logfc,
  top_n        = top_n,
  lookup_table = lookup_table
)
