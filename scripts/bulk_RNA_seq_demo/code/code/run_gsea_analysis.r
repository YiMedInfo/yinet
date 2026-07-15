run_gsea_analysis <- function(deg_table,
                              species = "human",
                              gene_col = "gene",
                              logfc_col = "logFC",
                              outdir = "3.GSEA",
                              p_cutoff = 1,
                              min_gs_size = 3,
                              max_gs_size = 1000) {
  # 设置物种参数
  deg_table = na.omit(deg_table)
  species <- tolower(species)
  org_db <- switch(species,
                   human = "org.Hs.eg.db",
                   mouse = "org.Mm.eg.db",
                   rat   = "org.Rn.eg.db",
                   rhesus = "org.Mmu.eg.db",
                   stop("Unsupported species: choose one of 'human', 'mouse', 'rat', 'rhesus'"))
  organism <- switch(species,
                     human = "hsa",
                     mouse = "mmu",
                     rat   = "rno",
                     rhesus = "mcc")

  suppressPackageStartupMessages({
    require(clusterProfiler)
    require(data.table)
    require(dplyr)
    require(magrittr)
    require(rlang)
    require(org_db, character.only = TRUE)
  })

  # 创建输出目录
  if (!dir.exists(outdir)) dir.create(outdir)

  gene_info <- clusterProfiler::bitr(deg_table[[gene_col]],
                                     fromType = "SYMBOL",
                                     toType = c("ENTREZID", "ENSEMBL"),
                                     OrgDb = get(org_db), drop = TRUE)

  merged <- merge(gene_info,
                  deg_table[, c(gene_col, logfc_col)],
                  by.x = "SYMBOL", by.y = gene_col) %>%
    arrange(desc(!!sym(logfc_col)))

  geneList <- merged[[logfc_col]]
  names(geneList) <- merged[["ENTREZID"]]
  geneList <- geneList[!duplicated(names(geneList))]

  gsea_res <- gseKEGG(geneList = geneList,
                      organism = organism,
                      pvalueCutoff = p_cutoff,
                      minGSSize = min_gs_size,
                      maxGSSize = max_gs_size)

  # 保存结果
  gsea_df <- as.data.frame(gsea_res)
  fwrite(gsea_df, file.path(outdir, "GSEA.txt"), sep = "\t", quote = FALSE)

  # 返回结果对象
  return(gsea_res)
}
