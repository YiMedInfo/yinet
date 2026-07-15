run_DE_analysis <- function(p.data, expr, group_col = "group", 
                            logFC_cutoff = 0.5, pval_cutoff = 0.05,
                            outdir = "1.DEG_res", output_file = "DEGs.csv") {
  
  suppressPackageStartupMessages({
    library(dplyr)
    library(tibble)
    library(data.table)
    library(magrittr)
  })
  # 创建输出文件夹
  if (!file.exists(outdir)) {
    dir.create(outdir)
  }

  p.data <- as.data.frame(p.data)
  group_list <- p.data[[group_col]]

  is_integer_expr <- all(expr %% 1 == 0, na.rm = TRUE)
  
  if (is_integer_expr) {
    message("使用 DESeq2 进行差异分析")
    suppressMessages({
      library(DESeq2)
      dds <- DESeqDataSetFromMatrix(countData = expr, colData = p.data, design = as.formula(paste0("~", group_col)))
      dds <- DESeq(dds)
      levels_group <- levels(factor(group_list))
      if (!all(c("case", "control") %in% levels_group)) {
        stop("DESeq2分析中，分组必须包含 'case' 和 'control'")
      }
      res <- results(dds, contrast = c(group_col, "case", "control"))
      table <- res %>%
        as.data.frame() %>%
        dplyr::mutate(Group = dplyr::case_when(
          log2FoldChange <= -logFC_cutoff & pvalue < pval_cutoff ~ "Down",
          log2FoldChange >=  logFC_cutoff & pvalue < pval_cutoff ~ "Up",
          TRUE ~ "NOT"
        )) %>%
        tibble::rownames_to_column(var = "gene") %>%
        dplyr::select(gene, log2FoldChange, pvalue, padj, Group) %>%
        setNames(c("gene", "logFC", "P.Value", "adj.P.Val", "Group"))

      data.table::fwrite(table, file.path(outdir, output_file), quote = FALSE)
      return(table)
    })
  } else {
    message("使用 limma 进行差异分析")
    suppressMessages({
      library(limma)
      design <- model.matrix(~0 + factor(group_list))
      colnames(design) <- levels(factor(group_list))
      rownames(design) <- colnames(expr)
      fit <- lmFit(expr, design)
      cont.matrix <- makeContrasts('case-control', levels = design)
      fit2 <- contrasts.fit(fit, cont.matrix)
      fit2 <- eBayes(fit2)
      tempOutput <- topTable(fit2, coef = 1, n = Inf, adjust = "BH")
      nrDEG <- na.omit(tempOutput) %>% tibble::rownames_to_column(var = "gene")
      table <- nrDEG %>%
        dplyr::mutate(Group = dplyr::case_when(
          logFC <= -logFC_cutoff & P.Value < pval_cutoff ~ "Down",
          logFC >=  logFC_cutoff & P.Value < pval_cutoff ~ "Up",
          TRUE ~ "NOT"
        )) %>%
        dplyr::select(gene, logFC, P.Value, adj.P.Val, Group)
      data.table::fwrite(table, file.path(outdir, output_file), quote = FALSE)
      return(table)
    })
  }
}
