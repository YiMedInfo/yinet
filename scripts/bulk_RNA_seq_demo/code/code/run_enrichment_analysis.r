run_enrichment_analysis <- function(degs_df, species = "human", #human,mouse,rat,rhesus
                                    group_col = "Group",
                                    gene_col = "gene",
                                    outdir = "2.Enrichment",
                                    go_cutoff = 1,
                                    kegg_cutoff = 1) {
  # 设置物种参数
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
    require(DOSE)
    require(data.table)
    require(dplyr)
    require(magrittr)
    require(rlang)
    require(org_db, character.only = TRUE)
  })

  # 筛选差异基因
  degs <- degs_df %>%
    dplyr::filter(!!sym(group_col) %in% c("Up", "Down")) %>%
    pull(!!sym(gene_col)) %>%
    unique()

  if (length(degs) == 0) {
    warning("未找到差异基因（Up/Down），跳过富集分析。请检查 logFC/pvalue 阈值是否过严。")
    if (!dir.exists(outdir)) dir.create(outdir)
    fwrite(data.frame(), file.path(outdir, "GO.txt"), sep = "\t", quote = FALSE)
    fwrite(data.frame(), file.path(outdir, "KEGG.txt"), sep = "\t", quote = FALSE)
    return(list(GO = data.frame(), KEGG = data.frame()))
  }

  if (!dir.exists(outdir)) dir.create(outdir)

  id_mapping <- clusterProfiler::bitr(degs, fromType = "SYMBOL",
                                      toType = c("ENTREZID", "ENSEMBL"),
                                      OrgDb = get(org_db), drop = TRUE)

  if (nrow(id_mapping) == 0) {
    warning("ID转换后无有效基因，跳过富集分析。")
    fwrite(data.frame(), file.path(outdir, "GO.txt"), sep = "\t", quote = FALSE)
    fwrite(data.frame(), file.path(outdir, "KEGG.txt"), sep = "\t", quote = FALSE)
    return(list(GO = data.frame(), KEGG = data.frame()))
  }

  # GO富集分析
  go_res <- clusterProfiler::enrichGO(gene = id_mapping$ENTREZID,
                                      OrgDb = get(org_db),
                                      ont = "ALL",
                                      pAdjustMethod = "BH",
                                      pvalueCutoff = go_cutoff,
                                      qvalueCutoff = go_cutoff,
                                      keyType = "ENTREZID",
                                      readable = TRUE) %>%
    as.data.frame()

  # 保存GO结果
  fwrite(go_res, file.path(outdir, "GO.txt"), sep = "\t", quote = FALSE)

  # KEGG富集分析
  kegg_res <- clusterProfiler::enrichKEGG(gene = id_mapping$ENTREZID,
                                          organism = organism,
                                          keyType = "kegg",
                                          pvalueCutoff = kegg_cutoff,
                                          qvalueCutoff = kegg_cutoff,
                                          pAdjustMethod = "BH") %>%
    DOSE::setReadable(OrgDb = get(org_db), keyType = "ENTREZID") %>%
    as.data.frame()

  # 保存KEGG结果
  fwrite(kegg_res, file.path(outdir, "KEGG.txt"), sep = "\t", quote = FALSE)

  # 返回结果列表
  return(list(GO = go_res, KEGG = kegg_res))
}
