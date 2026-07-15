run_gsva_analysis <- function(expr,
                              p.data, 
                              species = "human", 
                              geneset_path = NULL,
                              group_col = 'group') {
  library(GSVA)
  library(limma)
  library(clusterProfiler)
  library(dplyr)
  library(tibble)
  library(data.table)
  library(AnnotationDbi)

  if (is.null(geneset_path)) {
    stop("请提供 geneset_path 参数，指定基因集 .gmt 文件所在目录路径")
  }

  gsva_dir <- "4.GSVA"
  if (!dir.exists(gsva_dir)) dir.create(gsva_dir)

  # ========== 样本对齐 ==========
  expr <- as.matrix(expr)

  # 确保 p.data 有 sample 列
  if (!"sample" %in% colnames(p.data)) {
    if (!is.null(rownames(p.data))) {
      p.data$sample <- rownames(p.data)
    } else {
      stop("p.data 中既没有 'sample' 列，也没有行名，无法对齐样本")
    }
  }

  # 用 p.data 的样本来筛选 expr（只分析选中的样本）
  selected_samples <- p.data$sample
  if (!all(selected_samples %in% colnames(expr))) {
    miss <- setdiff(selected_samples, colnames(expr))
    stop("p.data 中的以下样本在 expr 中找不到: ", paste(miss, collapse = ", "))
  }
  expr <- expr[, selected_samples, drop = FALSE]
  rownames(p.data) <- p.data$sample

  message("样本对齐完成：expr 筛选为 ", ncol(expr), " 列, p.data ", nrow(p.data), " 行")

  # ========== 根据物种处理基因集 ==========
  if (species == "human") {
    hallmark.set <- clusterProfiler::read.gmt(file.path(geneset_path, "h.all.v2025.1.Hs.symbols.gmt"))
  } else if (species == "mouse") {
    hallmark.set <- clusterProfiler::read.gmt(file.path(geneset_path, "mh.all.v2025.1.Mm.symbols.gmt"))
  } else {
    orgdb_map <- list(
      rat = "org.Rn.eg.db",
      rhesus = "org.Mmu.eg.db"
    )
    if (!(species %in% names(orgdb_map))) stop("目前仅支持 human / mouse / rat / rhesus")
    if (!requireNamespace(orgdb_map[[species]], quietly = TRUE)) {
      stop(paste0("请先安装 ", orgdb_map[[species]], "：BiocManager::install('", orgdb_map[[species]], "')"))
    }
    orgdb_species <- get(orgdb_map[[species]])
    convert <- bitr(rownames(expr), fromType = "SYMBOL", toType = "ENTREZID", OrgDb = orgdb_species)
    if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
      stop("请先安装 org.Hs.eg.db：BiocManager::install('org.Hs.eg.db')")
    }
    human_map <- bitr(convert$ENTREZID, fromType = "ENTREZID", toType = "SYMBOL", OrgDb = org.Hs.eg.db)
    final_map <- convert %>%
      left_join(human_map, by = "ENTREZID") %>%
      filter(!is.na(SYMBOL.y)) %>%
      distinct(SYMBOL.y, .keep_all = TRUE)
    expr <- expr[final_map$SYMBOL.x, , drop = FALSE]
    rownames(expr) <- final_map$SYMBOL.y
    hallmark.set <- clusterProfiler::read.gmt(file.path(geneset_path, "h.all.v2025.1.Hs.symbols.gmt"))
  }

  # ========== 构建基因集列表 ==========
  gene_sets <- split(hallmark.set$gene, hallmark.set$term)

  # ========== 预处理表达矩阵：过滤常值行 ==========
  row_vars <- apply(expr, 1, var, na.rm = TRUE)
  n_const <- sum(row_vars == 0, na.rm = TRUE)
  if (n_const > 0) {
    message("手动过滤 ", n_const, " 行常值基因（方差为0）")
    expr <- expr[row_vars > 0, , drop = FALSE]
  }

  # ========== 预处理基因集：只保留有匹配基因的 ==========
  expr_genes <- rownames(expr)
  gene_sets <- lapply(gene_sets, function(gs) intersect(gs, expr_genes))
  gene_sets <- gene_sets[sapply(gene_sets, length) >= 1]
  message("有效基因集数量：", length(gene_sets))

  # ========== 执行 GSVA ==========
  param <- gsvaParam(expr, gene_sets, kcdf = "Poisson", minSize = 1, maxSize = Inf,
                     filterRows = FALSE)
  gsva_matrix <- gsva(param)

  # 确保 gsva_matrix 是 matrix
  gsva_matrix <- as.matrix(gsva_matrix)

  # ========== 诊断信息 ==========
  message("GSVA 结果维度：", nrow(gsva_matrix), " x ", ncol(gsva_matrix))
  message("GSVA 样本名：", paste(colnames(gsva_matrix), collapse = ", "))
  message("p.data 行名：", paste(rownames(p.data), collapse = ", "))

  # ========== GSVA 后再次对齐 p.data ==========
  gsva_samples <- colnames(gsva_matrix)
  if (!all(gsva_samples %in% rownames(p.data))) {
    miss <- setdiff(gsva_samples, rownames(p.data))
    stop("GSVA 结果中的以下样本在 p.data 中找不到: ", paste(miss, collapse = ", "))
  }
  p.data <- p.data[gsva_samples, , drop = FALSE]

  # ========== 差异分析 ==========
  group_list <- p.data[[group_col]]
  group_levels <- levels(factor(group_list))

  if (length(group_levels) != 2) {
    stop("分组必须恰好有 2 个水平，当前有：", paste(group_levels, collapse = ", "))
  }

  design <- model.matrix(~0 + factor(group_list))
  colnames(design) <- group_levels
  rownames(design) <- gsva_samples

  # 自动构建对比：第二个水平 vs 第一个水平
  contrast_str <- paste0(group_levels[2], "-", group_levels[1])
  message("差异对比：", contrast_str)

  fit <- lmFit(gsva_matrix, design)
  cont.matrix <- makeContrasts(contrasts = contrast_str, levels = design)
  fit2 <- contrasts.fit(fit, cont.matrix)
  fit2 <- eBayes(fit2)

  gsva_deg <- topTable(fit2, coef = 1, n = Inf, adjust = "BH", sort.by = "t") %>%
    na.omit() %>%
    rownames_to_column(var = "pathway")

  # 保存结果
  fwrite(gsva_deg, file = file.path(gsva_dir, "GSVA.txt"), sep = "\t", quote = FALSE)

  message("GSVA 分析完成，共 ", nrow(gsva_deg), " 条通路")

  return(gsva_deg)
}
