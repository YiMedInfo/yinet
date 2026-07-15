
suppressPackageStartupMessages({
  library(readxl)
  library(tools)
})

virus_dir   <- "DEG_selected_20260618"
herb_dir    <- "YiNet_herb_ingredient_260617/HerbIngredient_combine"
lookup_file <- "YIBNWID_Virus2herb_20260618.xlsx"

out_file_herb_int       <- "hypergeom_herb_intersection_result.csv"
out_file_herb_uni       <- "hypergeom_herb_union_result.csv"
out_file_ingredient_int <- "hypergeom_ingredient_intersection_result.csv"
out_file_ingredient_uni <- "hypergeom_ingredient_union_result.csv"
out_checkpoint          <- "hypergeom_checkpoint.csv"

# 阈值
virus_padj_cutoff  <- 0.05
virus_logfc_cutoff <- 0.5
herb_padj_cutoff   <- 0.05

# Summary Score 缩放参数
summary_score_scale <- 5

save_overlap_genes <- TRUE

save_interval <- 20

find_col <- function(df, candidates) {
  for (cand in candidates) {
    if (cand %in% colnames(df)) return(cand)
  }
  return(NA_character_)
}

std_gene <- function(x) {
  x <- toupper(trimws(as.character(x)))
  x[is.na(x) | x == ""] <- NA_character_
  x
}

read_table_auto <- function(file_path) {
  first_line <- readLines(file_path, n = 3, warn = FALSE)
  test_line <- paste(first_line, collapse = "\n")

  if (grepl("\t", test_line)) {
    df <- read.delim(file_path, stringsAsFactors = FALSE, check.names = FALSE,
                     quote = "", comment.char = "")
  } else {
    df <- read.csv(file_path, stringsAsFactors = FALSE, check.names = FALSE)
  }
  colnames(df) <- trimws(colnames(df))
  return(df)
}

read_virus_deg <- function(file_path) {
  df <- read_table_auto(file_path)

  gene_col  <- find_col(df, c("gene", "Gene", "symbol", "SYMBOL", "GeneSymbol"))
  logfc_col <- find_col(df, c("logFC", "log2FC", "avg_log2FC", "LFC"))
  padj_col  <- find_col(df, c("adj.P.Val", "padj", "FDR", "qvalue", "p_adj",
                               "P_adjust(BH)", "adj_p"))
  pval_col  <- find_col(df, c("P.Value", "pvalue", "p_val", "p", "P_value"))

  if (is.na(gene_col))  stop("Virus file missing gene column: ", file_path)
  if (is.na(logfc_col)) stop("Virus file missing logFC column: ", file_path)

  if (is.na(padj_col) && is.na(pval_col)) {
    df$.__padj__ <- 1
    padj_col <- ".__padj__"
  } else if (is.na(padj_col)) {
    padj_col <- pval_col
  }

  out <- data.frame(
    gene  = std_gene(df[[gene_col]]),
    logFC = suppressWarnings(as.numeric(df[[logfc_col]])),
    padj  = suppressWarnings(as.numeric(df[[padj_col]])),
    stringsAsFactors = FALSE
  )

  out <- out[!is.na(out$gene) & !is.na(out$logFC) & !is.na(out$padj), , drop = FALSE]

  out$abs_logFC <- abs(out$logFC)
  out <- out[order(out$gene, out$padj, -out$abs_logFC), , drop = FALSE]
  out <- out[!duplicated(out$gene), , drop = FALSE]
  out$abs_logFC <- NULL

  return(out)
}

read_herb_deg <- function(file_path) {
  df <- read_table_auto(file_path)

  gene_col <- find_col(df, c("Gene_name", "gene", "Gene", "SYMBOL", "GeneSymbol"))
  reg_col  <- find_col(df, c("Regulation", "regulation", "Group", "group"))
  logfc_col <- find_col(df, c("LogFC_average", "logFC", "avg_logFC", "log2FC", "LFC"))
  padj_col <- find_col(df, c("P_adjust(BH)", "adj.P.Val", "padj", "FDR",
                              "qvalue", "adj_p", "p_adj"))
  pval_col <- find_col(df, c("P_value", "P.Value", "pvalue", "p_val", "p"))

  if (is.na(gene_col))  stop("Herb file missing gene column: ", file_path)
  if (is.na(logfc_col)) stop("Herb file missing logFC column: ", file_path)

  if (!is.na(reg_col)) {
    regulation <- tolower(trimws(as.character(df[[reg_col]])))
  } else {
    regulation <- rep(NA_character_, nrow(df))
  }

  if (is.na(padj_col) && is.na(pval_col)) {
    df$.__padj__ <- 1
    padj_col <- ".__padj__"
  } else if (is.na(padj_col)) {
    padj_col <- pval_col
  }

  out <- data.frame(
    gene       = std_gene(df[[gene_col]]),
    logFC      = suppressWarnings(as.numeric(df[[logfc_col]])),
    padj       = suppressWarnings(as.numeric(df[[padj_col]])),
    regulation = regulation,
    stringsAsFactors = FALSE
  )

  out <- out[!is.na(out$gene) & !is.na(out$logFC) & !is.na(out$padj), , drop = FALSE]

  out$abs_logFC <- abs(out$logFC)
  out <- out[order(out$gene, out$padj, -out$abs_logFC), , drop = FALSE]
  out <- out[!duplicated(out$gene), , drop = FALSE]
  out$abs_logFC <- NULL

  return(out)
}

extract_id <- function(filename, pattern) {
  base <- basename(filename)
  m <- regmatches(base, regexpr(pattern, base, ignore.case = TRUE))
  if (length(m) == 0) return(NA_character_)
  return(m)
}

define_virus_sets <- function(df, padj_cut, logfc_cut, universe_genes) {
  df <- df[df$gene %in% universe_genes, , drop = FALSE]
  sig <- df[df$padj <= padj_cut & abs(df$logFC) >= logfc_cut, , drop = FALSE]
  list(
    up   = unique(sig$gene[sig$logFC >= logfc_cut]),
    down = unique(sig$gene[sig$logFC <= -logfc_cut]),
    all  = unique(df$gene)
  )
}

define_herb_sets <- function(herb_data, padj_cut, universe_genes) {
  keep <- herb_data$gene %in% universe_genes
  g <- herb_data$gene[keep]
  l <- herb_data$logFC[keep]
  p <- herb_data$padj[keep]
  r <- herb_data$regulation[keep]

  sig_idx <- which(p <= padj_cut)

  if (length(sig_idx) == 0) {
    return(list(up = character(0), down = character(0), all = unique(g)))
  }

  sig_g <- g[sig_idx]
  sig_r <- r[sig_idx]
  sig_l <- l[sig_idx]

  has_reg <- any(c("up", "down") %in% sig_r)

  if (has_reg) {
    up_genes   <- unique(sig_g[sig_r == "up"])
    down_genes <- unique(sig_g[sig_r == "down"])
  } else {
    up_genes   <- unique(sig_g[sig_l > 0])
    down_genes <- unique(sig_g[sig_l < 0])
  }

  list(
    up   = up_genes,
    down = down_genes,
    all  = unique(g)
  )
}

# 1i. 超几何检验
hypergeom_p_over <- function(k, K, n, N) {
  if (is.na(N) || N <= 0 || is.na(K) || K < 0 || is.na(n) || n < 0 || is.na(k) || k < 0) {
    return(NA_real_)
  }
  if (K > N || n > N) return(NA_real_)
  if (k == 0) return(1)
  if (k > min(K, n)) return(0)
  phyper(q = k - 1, m = K, n = N - K, k = n, lower.tail = FALSE)
}

fisher_combine_p <- function(pvals) {
  pvals <- as.numeric(pvals)
  pvals <- pvals[!is.na(pvals) & pvals > 0]
  if (length(pvals) == 0) return(NA_real_)
  pvals[pvals < .Machine$double.xmin] <- .Machine$double.xmin
  stat <- -2 * sum(log(pvals))
  df   <- 2 * length(pvals)
  pchisq(stat, df = df, lower.tail = FALSE)
}

safe_neglog10 <- function(p) {
  p <- as.numeric(p)
  p[is.na(p)] <- 1
  p <- pmax(pmin(p, 1), .Machine$double.xmin)
  -log10(p)
}

hypergeom_summary_score <- function(p_reverse, p_forward, scale = 3) {
  e_reverse <- safe_neglog10(p_reverse)
  e_forward <- safe_neglog10(p_forward)
  delta <- e_reverse - e_forward
  score <- -100 * tanh(delta / scale)
  score <- pmax(pmin(score, 100), -100)
  round(score, 2)
}

assign_direction <- function(ss) {
  if (is.na(ss)) return("unmapped")
  if (ss < 0) return("negative_mapped")
  if (ss > 0) return("positive_mapped")
  return("unmapped")
}

load_lookup_table <- function(lookup_file) {
  cat("  Reading Excel lookup table...\n")
  df <- read_excel(lookup_file, sheet = 1)
  cat(sprintf("    Rows: %d, Cols: %d\n", nrow(df), ncol(df)))

  org_col <- NULL
  for (cn in colnames(df)) {
    if (trimws(cn) == "Organisms") { org_col <- cn; break }
  }
  if (is.null(org_col)) stop("Organisms column not found in Excel!")

  safe_char <- function(val) {
    if (is.null(val) || length(val) == 0) return(NA_character_)
    v <- as.character(val)
    if (is.na(v) || v == "") return(NA_character_)
    return(v)
  }

  organism_by_omics <- list()
  info_by_omics     <- list()

  for (i in seq_len(nrow(df))) {
    omics_id <- safe_char(df$YiNetID[i])
    if (is.na(omics_id) || omics_id == "") next

    org_val <- safe_char(df[[org_col]][i])
    organism_by_omics[[omics_id]] <- org_val
    info_by_omics[[omics_id]] <- list(
      virusID  = safe_char(df$YIVIRUS_ID[i]),
      BNWID    = safe_char(df$YiNetworkID[i]),
      organism = org_val
    )
  }

  cat(sprintf("    OMICSIDs: %d\n", length(organism_by_omics)))

  herb_species_by_omics <- list()
  for (oid in names(organism_by_omics)) {
    org <- organism_by_omics[[oid]]
    if (is.na(org)) { herb_species_by_omics[[oid]] <- NA_character_; next }
    if (org == "Homo sapiens")   { herb_species_by_omics[[oid]] <- "human"; next }
    if (org == "Mus musculus")   { herb_species_by_omics[[oid]] <- "mouse"; next }
    if (org == "Macaca mulatta") { herb_species_by_omics[[oid]] <- "human"; next }
    herb_species_by_omics[[oid]] <- NA_character_  # 食蟹猴等
  }

  n_human <- sum(vapply(herb_species_by_omics, function(x) identical(x, "human"), logical(1)))
  n_mouse <- sum(vapply(herb_species_by_omics, function(x) identical(x, "mouse"), logical(1)))
  n_skip  <- sum(vapply(herb_species_by_omics, function(x) is.na(x), logical(1)))
  cat(sprintf("    → human_deg: %d, mouse_deg: %d, skip: %d\n", n_human, n_mouse, n_skip))

  return(list(
    info_by_omics        = info_by_omics,
    organism_by_omics    = organism_by_omics,
    herb_species_by_omics = herb_species_by_omics
  ))
}

analyze_one_pair <- function(virus_df, herb_data, bg_mode, score_scale) {
  v_genes <- virus_df$gene
  h_genes <- herb_data$gene

  if (bg_mode == "intersection") {
    universe <- intersect(v_genes, h_genes)
  } else {
    universe <- union(v_genes, h_genes)
  }

  N <- length(universe)

  empty_row <- function() {
    data.frame(
      virus_up_size = NA_integer_, virus_down_size = NA_integer_,
      herb_up_size = NA_integer_, herb_down_size = NA_integer_,
      background_size = N, background_mode = bg_mode,
      overlap_up_down = NA_integer_, overlap_down_up = NA_integer_,
      overlap_up_up = NA_integer_, overlap_down_down = NA_integer_,
      p_reverse_up_down = NA_real_, p_reverse_down_up = NA_real_,
      p_forward_up_up = NA_real_, p_forward_down_down = NA_real_,
      p_reverse_combined = NA_real_, p_forward_combined = NA_real_,
      p_reverse_adj = NA_real_, p_forward_adj = NA_real_,
      summary_score = NA_real_, direction = "unmapped",
      overlap_genes_reverse = NA_character_,
      stringsAsFactors = FALSE
    )
  }

  if (N == 0) return(empty_row())

  vsets <- define_virus_sets(virus_df, virus_padj_cutoff, virus_logfc_cutoff, universe)
  hsets <- define_herb_sets(herb_data, herb_padj_cutoff, universe)

  Vup   <- vsets$up
  Vdown <- vsets$down
  Hup   <- hsets$up
  Hdown <- hsets$down

  K_up   <- length(Vup)
  K_down <- length(Vdown)
  n_up   <- length(Hup)
  n_down <- length(Hdown)

  g_up_down   <- intersect(Vup, Hdown);   k_up_down   <- length(g_up_down)
  g_down_up   <- intersect(Vdown, Hup);   k_down_up   <- length(g_down_up)
  g_up_up     <- intersect(Vup, Hup);     k_up_up     <- length(g_up_up)
  g_down_down <- intersect(Vdown, Hdown); k_down_down <- length(g_down_down)

  p_up_down   <- hypergeom_p_over(k_up_down,   K_up,   n_down, N)
  p_down_up   <- hypergeom_p_over(k_down_up,   K_down, n_up,   N)
  p_up_up     <- hypergeom_p_over(k_up_up,     K_up,   n_up,   N)
  p_down_down <- hypergeom_p_over(k_down_down, K_down, n_down, N)

  p_rev <- fisher_combine_p(c(p_up_down, p_down_up))
  p_fwd <- fisher_combine_p(c(p_up_up, p_down_down))

  ss  <- hypergeom_summary_score(p_rev, p_fwd, scale = score_scale)
  dir <- assign_direction(ss)

  rev_genes <- unique(c(g_up_down, g_down_up))
  rev_genes_str <- if (save_overlap_genes && length(rev_genes) > 0) {
    paste(sort(rev_genes), collapse = ",")
  } else {
    NA_character_
  }

  data.frame(
    virus_up_size       = K_up,
    virus_down_size     = K_down,
    herb_up_size        = n_up,
    herb_down_size      = n_down,
    background_size     = N,
    background_mode     = bg_mode,
    overlap_up_down     = k_up_down,
    overlap_down_up     = k_down_up,
    overlap_up_up       = k_up_up,
    overlap_down_down   = k_down_down,
    p_reverse_up_down   = p_up_down,
    p_reverse_down_up   = p_down_up,
    p_forward_up_up     = p_up_up,
    p_forward_down_down = p_down_down,
    p_reverse_combined  = p_rev,
    p_forward_combined  = p_fwd,
    p_reverse_adj       = NA_real_,
    p_forward_adj       = NA_real_,
    summary_score       = ss,
    direction           = dir,
    overlap_genes_reverse = rev_genes_str,
    stringsAsFactors    = FALSE
  )
}

# 数据加载完整流程
lookup <- load_lookup_table(lookup_file)
info_by_omics         <- lookup$info_by_omics
organism_by_omics     <- lookup$organism_by_omics
herb_species_by_omics <- lookup$herb_species_by_omics

herb_paths <- list.files(herb_dir, pattern = "\\.txt$",
                          full.names = TRUE, ignore.case = TRUE)
n_herb <- length(herb_paths)
cat(sprintf("\n  Herb files found: %d\n", n_herb))

cat("  Pre-loading herb files (separating by species)...\n")
human_herbs <- list()
mouse_herbs <- list()
skipped_herb <- 0

for (i in seq_along(herb_paths)) {
  hpath <- herb_paths[i]
  hname <- basename(hpath)

  is_human <- grepl("\\.human_deg", hname)
  is_mouse <- grepl("\\.mouse_deg", hname)

  if (!is_human && !is_mouse) {
    skipped_herb <- skipped_herb + 1
    next
  }

  hdata <- tryCatch({
    read_herb_deg(hpath)
  }, error = function(e) {
    warning("Failed to read herb file: ", hname, " — ", e$message)
    return(NULL)
  })

  if (is.null(hdata)) next

  entry <- list(gene = hdata$gene, logFC = hdata$logFC,
                padj = hdata$padj, regulation = hdata$regulation)

  if (is_human) {
    human_herbs[[hname]] <- entry
  } else {
    mouse_herbs[[hname]] <- entry
  }

  if (i %% 50 == 0) cat(sprintf("    Loaded %d/%d herb files...\n", i, n_herb))
}

cat(sprintf("    Done. Human: %d, Mouse: %d, Skipped: %d\n",
            length(human_herbs), length(mouse_herbs), skipped_herb))

virus_paths <- list.files(virus_dir, pattern = "DEG\\.csv$",
                           full.names = TRUE, ignore.case = TRUE)
virus_paths <- sort(virus_paths)
n_virus <- length(virus_paths)
cat(sprintf("  Virus files found: %d\n", n_virus))

human_virus_paths <- character(0)
mouse_virus_paths <- character(0)
skipped_noinfo    <- 0L
skipped_species   <- 0L

for (vp in virus_paths) {
  omics_id <- extract_id(basename(vp), "^YIOMICS\\d+")
  if (is.na(omics_id)) { skipped_noinfo <- skipped_noinfo + 1; next }

  info <- info_by_omics[[omics_id]]
  if (is.null(info) || is.na(info$organism)) { skipped_noinfo <- skipped_noinfo + 1; next }

  herb_sp <- herb_species_by_omics[[omics_id]]
  if (is.na(herb_sp)) { skipped_species <- skipped_species + 1; next }

  if (herb_sp == "human") {
    human_virus_paths <- c(human_virus_paths, vp)
  } else if (herb_sp == "mouse") {
    mouse_virus_paths <- c(mouse_virus_paths, vp)
  }
}

n_human_v <- length(human_virus_paths)
n_mouse_v <- length(mouse_virus_paths)
cat(sprintf("    → human_deg: %d virus × %d herbs  = %d pairs\n",
            n_human_v, length(human_herbs), n_human_v * length(human_herbs)))
cat(sprintf("    → mouse_deg: %d virus × %d herbs  = %d pairs\n",
            n_mouse_v, length(mouse_herbs), n_mouse_v * length(mouse_herbs)))
cat(sprintf("    Skipped (no info): %d, Skipped (species): %d\n",
            skipped_noinfo, skipped_species))

total_pairs <- n_human_v * length(human_herbs) + n_mouse_v * length(mouse_herbs)
total_comparisons <- total_pairs * 2
cat(sprintf("  Total pairs: %d, Total comparisons (×2 bg): %d\n",
            total_pairs, total_comparisons))

cat(sprintf("  Virus cutoff: padj<=%.2f, |logFC|>=%.2f\n",
            virus_padj_cutoff, virus_logfc_cutoff))
cat(sprintf("  Herb cutoff : padj<=%.2f\n", herb_padj_cutoff))
cat(sprintf("  Summary Score scale: %d\n", summary_score_scale))
cat("------------------------------------------------------------\n")

out_columns <- c(
  "virus_file", "herb_file", "OMICSID", "virusID", "BNWID",
  "organism", "ingredient_id",
  "virus_up_size", "virus_down_size", "herb_up_size", "herb_down_size",
  "background_size", "background_mode",
  "overlap_up_down", "overlap_down_up", "overlap_up_up", "overlap_down_down",
  "p_reverse_up_down", "p_reverse_down_up", "p_forward_up_up", "p_forward_down_down",
  "p_reverse_combined", "p_forward_combined",
  "p_reverse_adj", "p_forward_adj",
  "summary_score", "direction", "overlap_genes_reverse",
  "virus_padj_cut", "virus_logfc_cut", "herb_padj_cut"
)

all_results <- list()
start_time <- Sys.time()
total_processed_virus <- 0L
skipped_empty_sig <- 0L
total_virus_count <- n_human_v + n_mouse_v

process_one_virus <- function(v_path, herb_list) {
  v_name <- basename(v_path)
  omics_id <- extract_id(v_name, "^YIOMICS\\d+")

  info <- info_by_omics[[omics_id]]
  vid   <- if (!is.null(info) && !is.na(info$virusID)) info$virusID else NA_character_
  bnwid <- if (!is.null(info) && !is.na(info$BNWID))   info$BNWID   else NA_character_
  organism <- if (!is.null(info) && !is.na(info$organism)) info$organism else "Unknown"

  vdf <- tryCatch({
    read_virus_deg(v_path)
  }, error = function(e) {
    warning("Failed to read virus: ", v_name, " — ", e$message)
    return(NULL)
  })
  if (is.null(vdf)) return(NULL)

  sig_genes <- vdf$gene[vdf$padj <= virus_padj_cutoff &
                          abs(vdf$logFC) >= virus_logfc_cutoff]
  if (length(sig_genes) == 0) {
    skipped_empty_sig <<- skipped_empty_sig + 1L
    return(NULL)
  }

  herb_names <- names(herb_list)
  nh <- length(herb_names)
  pair_results <- vector("list", nh)

  for (hj in seq_len(nh)) {
    hname <- herb_names[hj]
    hdata <- herb_list[[hname]]
    if (is.null(hdata)) next

    ingr_id <- extract_id(hname, "^HERB\\d+|^HBIN\\d+")

    res_int <- analyze_one_pair(vdf, hdata, "intersection", summary_score_scale)
    res_uni <- analyze_one_pair(vdf, hdata, "union",        summary_score_scale)

    meta <- data.frame(
      virus_file    = v_name,
      herb_file     = hname,
      OMICSID       = omics_id,
      virusID       = vid,
      BNWID         = bnwid,
      organism      = organism,
      ingredient_id = ingr_id,
      virus_padj_cut  = virus_padj_cutoff,
      virus_logfc_cut = virus_logfc_cutoff,
      herb_padj_cut   = herb_padj_cutoff,
      stringsAsFactors = FALSE
    )

    pair_results[[hj]] <- list(
      int = cbind(meta, res_int),
      uni = cbind(meta, res_uni)
    )
  }

  int_rows <- do.call(rbind, lapply(pair_results, `[[`, "int"))
  uni_rows <- do.call(rbind, lapply(pair_results, `[[`, "uni"))
  rbind(int_rows, uni_rows)
}

cat("\n--- Phase 1: Human+Macaca virus × Human herb ---\n")
for (vi in seq_along(human_virus_paths)) {
  total_processed_virus <- total_processed_virus + 1L
  v_path <- human_virus_paths[vi]
  v_name <- basename(v_path)

  if (total_processed_virus %% 10 == 0 || total_processed_virus == 1) {
    elapsed <- difftime(Sys.time(), start_time, units = "mins")
    rate <- (total_processed_virus - 1) / max(1, as.numeric(elapsed))
    eta  <- (total_virus_count - total_processed_virus + 1) / max(0.001, rate)
    cat(sprintf("  [%d/%d] %s (human_deg) × %d herbs, %.1f min, ETA %.1f min\n",
                total_processed_virus, total_virus_count, v_name,
                length(human_herbs), as.numeric(elapsed), eta))
  }

  res <- process_one_virus(v_path, human_herbs)
  n_rows <- if (is.null(res)) 0 else nrow(res)
  all_results[[length(all_results) + 1]] <- res

  if (total_processed_virus %% save_interval == 0) {
    tmp <- do.call(rbind, all_results[!vapply(all_results, is.null, logical(1))])
    write.csv(tmp, out_checkpoint, row.names = FALSE)
    elapsed <- difftime(Sys.time(), start_time, units = "mins")
    cat(sprintf("    [checkpoint after %.1f min, %d rows]\n",
                as.numeric(elapsed), nrow(tmp)))
    rm(tmp); gc(FALSE)
  }
}

cat("\n--- Phase 2: Mouse virus × Mouse herb ---\n")
for (vi in seq_along(mouse_virus_paths)) {
  total_processed_virus <- total_processed_virus + 1L
  v_path <- mouse_virus_paths[vi]
  v_name <- basename(v_path)

  if (total_processed_virus %% 10 == 0) {
    elapsed <- difftime(Sys.time(), start_time, units = "mins")
    rate <- (total_processed_virus - 1) / max(1, as.numeric(elapsed))
    eta  <- (total_virus_count - total_processed_virus + 1) / max(0.001, rate)
    cat(sprintf("  [%d/%d] %s (mouse_deg) × %d herbs, %.1f min, ETA %.1f min\n",
                total_processed_virus, total_virus_count, v_name,
                length(mouse_herbs), as.numeric(elapsed), eta))
  }

  res <- process_one_virus(v_path, mouse_herbs)
  all_results[[length(all_results) + 1]] <- res

  if (total_processed_virus %% save_interval == 0) {
    tmp <- do.call(rbind, all_results[!vapply(all_results, is.null, logical(1))])
    write.csv(tmp, out_checkpoint, row.names = FALSE)
    elapsed <- difftime(Sys.time(), start_time, units = "mins")
    cat(sprintf("    [checkpoint after %.1f min, %d rows]\n",
                as.numeric(elapsed), nrow(tmp)))
    rm(tmp); gc(FALSE)
  }
}

elapsed_total <- difftime(Sys.time(), start_time, units = "mins")
cat(sprintf("\n  All %d viruses attempted in %.1f min.\n",
            total_processed_virus, as.numeric(elapsed_total)))
if (skipped_empty_sig > 0) {
  cat(sprintf("  Skipped (empty DEG signature): %d\n", skipped_empty_sig))
}


cat("\n--- Post-processing ---\n")

cat("  Merging results...\n")
result_df <- do.call(rbind, all_results[!sapply(all_results, is.null)])
cat(sprintf("  Total rows: %d\n", nrow(result_df)))

write.csv(result_df, out_checkpoint, row.names = FALSE)

cat("  BH adjustment (per background mode)...\n")

int_idx <- result_df$background_mode == "intersection"
uni_idx <- result_df$background_mode == "union"

if (sum(int_idx) > 0) {
  result_df$p_reverse_adj[int_idx] <- p.adjust(
    result_df$p_reverse_combined[int_idx], method = "BH")
  result_df$p_forward_adj[int_idx] <- p.adjust(
    result_df$p_forward_combined[int_idx], method = "BH")
}
if (sum(uni_idx) > 0) {
  result_df$p_reverse_adj[uni_idx] <- p.adjust(
    result_df$p_reverse_combined[uni_idx], method = "BH")
  result_df$p_forward_adj[uni_idx] <- p.adjust(
    result_df$p_forward_combined[uni_idx], method = "BH")
}

# 排序
result_df <- result_df[order(
  result_df$direction != "negative_mapped",
  result_df$summary_score
), , drop = FALSE]

rownames(result_df) <- NULL
result_df <- result_df[, out_columns, drop = FALSE]

cat("\n--- Output (4 files) ---\n")

is_herb  <- grepl("^HERB", result_df$herb_file, ignore.case = TRUE)
is_ingr  <- grepl("^HBIN", result_df$herb_file, ignore.case = TRUE)
is_int   <- result_df$background_mode == "intersection"
is_uni   <- result_df$background_mode == "union"

herb_int       <- result_df[is_herb & is_int, , drop = FALSE]
herb_uni       <- result_df[is_herb & is_uni, , drop = FALSE]
ingredient_int <- result_df[is_ingr & is_int, , drop = FALSE]
ingredient_uni <- result_df[is_ingr & is_uni, , drop = FALSE]
other_df       <- result_df[!(is_herb | is_ingr), , drop = FALSE]

cat(sprintf("  Herb × Intersection : %d\n", nrow(herb_int)))
cat(sprintf("  Herb × Union       : %d\n", nrow(herb_uni)))
cat(sprintf("  Ingredient × Intersection : %d\n", nrow(ingredient_int)))
cat(sprintf("  Ingredient × Union       : %d\n", nrow(ingredient_uni)))
if (nrow(other_df) > 0) cat(sprintf("  Other: %d\n", nrow(other_df)))

write_and_summarize <- function(df, label, out_path) {
  if (nrow(df) == 0) {
    cat(sprintf("\n  [%s] No rows.\n", label))
    return()
  }
  write.csv(df, out_path, row.names = FALSE)
  cat(sprintf("\n  --- %s ---\n", label))
  cat(sprintf("  文件: %s\n", out_path))
  cat(sprintf("  行数: %d, 大小: %.1f MB\n", nrow(df), file.info(out_path)$size / 1e6))
  cat(sprintf("  negative_mapped : %d\n", sum(df$direction == "negative_mapped")))
  cat(sprintf("  positive_mapped : %d\n", sum(df$direction == "positive_mapped")))
  cat(sprintf("  unmapped        : %d\n", sum(df$direction == "unmapped")))
  # Organism distribution
  cat("  Organism:\n")
  org_table <- table(df$organism)
  for (oname in names(org_table)) {
    cat(sprintf("    %-25s %d\n", oname, org_table[oname]))
  }
}

write_and_summarize(herb_int,       "Herb × Intersection",      out_file_herb_int)
write_and_summarize(herb_uni,       "Herb × Union",             out_file_herb_uni)
write_and_summarize(ingredient_int, "Ingredient × Intersection", out_file_ingredient_int)
write_and_summarize(ingredient_uni, "Ingredient × Union",        out_file_ingredient_uni)

if (nrow(other_df) > 0) {
  write.csv(other_df, "hypergeom_other_result.csv", row.names = FALSE)
}
