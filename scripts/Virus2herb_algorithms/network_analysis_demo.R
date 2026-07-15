deg_file <- "DEG_selected_20260618/YIOMICS00001DEG.csv"
sample_id <- "YIOMICS00001"
out_dir <- file.path("results", sample_id)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)

FC_CUTOFF <- 0.5
P_CUTOFF  <- 0.05

suppressPackageStartupMessages({
  library(pathlinkR)
  library(org.Hs.eg.db)
  library(dplyr)
  library(ggplot2)
  library(ggraph)
  library(igraph)
  library(tidyr)
})

deg <- read.csv(deg_file, stringsAsFactors = FALSE, na.strings = c("", "NA", "NULL"))

if (!("P.Value" %in% colnames(deg)) && "PValue" %in% colnames(deg)) {
  deg <- deg %>% rename(P.Value = PValue)
}

if (any(grepl("^ENSG", as.character(deg$gene)), na.rm = TRUE)) {
  cat("Detected human ENSEMBL IDs, converting to SYMBOL...
")
  symbol_map <- mapIds(
    org.Hs.eg.db,
    keys = as.character(deg$gene),
    column = "SYMBOL",
    keytype = "ENSEMBL",
    multiVals = "first"
  )
  deg$gene <- symbol_map
}

cat("原始 DEG 行数:", nrow(deg), "\n")

deg <- deg %>%
  rename(
    hgnc_symbol = gene,
    log2FoldChange = logFC,
    pvalue = P.Value,
    padj = adj.P.Val
  ) %>%
  mutate(
    padj = ifelse(is.na(padj), pvalue, as.numeric(padj)),
    padj = ifelse(is.na(padj), 1, padj)
  )

ensembl_map <- mapIds(
  org.Hs.eg.db,
  keys = as.character(deg$hgnc_symbol),
  column = "ENSEMBL",
  keytype = "SYMBOL",
  multiVals = "first"
)
deg$ensembl_gene_id <- ensembl_map

deg <- deg %>% filter(!is.na(ensembl_gene_id))

deg <- deg %>%
  group_by(ensembl_gene_id) %>%
  slice_min(order_by = padj, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  as.data.frame()

cat("去重后 ENSEMBL 基因数:", nrow(deg), "\n")

deg_ensembl <- deg
rownames(deg_ensembl) <- deg_ensembl$ensembl_gene_id

deg_ensembl <- deg_ensembl %>%
  mutate(significant = ifelse(abs(log2FoldChange) > FC_CUTOFF & padj < P_CUTOFF, "Significant", "NotSig"))

deg_list <- list("YIOMICS00001" = deg_ensembl)

gene_universe_entrez <- mapIds(
  org.Hs.eg.db,
  keys = as.character(deg_ensembl$ensembl_gene_id),
  column = "ENTREZID",
  keytype = "ENSEMBL",
  multiVals = "first"
)
gene_universe_entrez <- na.omit(unique(gene_universe_entrez))

p_volcano <- eruption(
  rnaseqResult = deg_ensembl,
  columnFC = "log2FoldChange",
  columnP = "padj",
  pCutoff = P_CUTOFF,
  fcCutoff = FC_CUTOFF,
  title = paste(sample_id, "Volcano Plot"),
  label = "auto",
  n = 15
)
ggsave(file.path(out_dir, "01_volcano_plot.pdf"), plot = p_volcano, width = 10, height = 8)
ggsave(file.path(out_dir, "01_volcano_plot.png"), plot = p_volcano, width = 10, height = 8, dpi = 300)

ppi_sig <- ppiBuildNetwork(
  rnaseqResult = deg_ensembl,
  filterInput = TRUE,
  columnFC = "log2FoldChange",
  columnP = "padj",
  pCutoff = P_CUTOFF,
  fcCutoff = FC_CUTOFF,
  order = "zero",
  hubMeasure = "betweenness"
)

saveRDS(ppi_sig, file.path(out_dir, "02_ppi_network_significant.rds"))

ppi_nodes <- as.data.frame(igraph::vertex_attr(igraph::as.igraph(ppi_sig)))
ppi_edges <- as.data.frame(igraph::edge_attr(igraph::as.igraph(ppi_sig)))
write.csv(ppi_nodes, file.path(out_dir, "02_ppi_network_significant_nodes.csv"), row.names = FALSE)
write.csv(ppi_edges, file.path(out_dir, "02_ppi_network_significant_edges.csv"), row.names = FALSE)

p_ppi <- ppiPlotNetwork(
  network = ppi_sig,
  title = paste(sample_id, "PPI Network (Significant DEGs)"),
  fillColumn = LogFoldChange,
  fillType = "foldChange",
  label = TRUE,
  labelColumn = hgncSymbol,
  legend = TRUE,
  labelFilter = 3
)
ggsave(file.path(out_dir, "02_ppi_network_significant.pdf"), plot = p_ppi, width = 12, height = 10)
ggsave(file.path(out_dir, "02_ppi_network_significant.png"), plot = p_ppi, width = 12, height = 10, dpi = 300)

# 最大连通子网络
ig <- igraph::as.igraph(ppi_sig)
cl <- igraph::components(ig)
max_cl_id <- which.max(cl$csize)
max_cl_nodes <- names(cl$membership[cl$membership == max_cl_id])
ppi_lcc <- igraph::induced_subgraph(ig, max_cl_nodes)
ppi_lcc_tidy <- tidygraph::as_tbl_graph(ppi_lcc)

saveRDS(ppi_lcc_tidy, file.path(out_dir, "02_ppi_network_lcc.rds"))
write.csv(as.data.frame(igraph::vertex_attr(ppi_lcc)), file.path(out_dir, "02_ppi_network_lcc_nodes.csv"), row.names = FALSE)

p_ppi_lcc <- ppiPlotNetwork(
  network = ppi_lcc_tidy,
  title = paste(sample_id, "PPI Network (Largest Connected Component)"),
  fillColumn = LogFoldChange,
  fillType = "foldChange",
  label = TRUE,
  labelColumn = hgncSymbol,
  legend = TRUE,
  labelFilter = 2
)
ggsave(file.path(out_dir, "02_ppi_network_lcc.pdf"), plot = p_ppi_lcc, width = 12, height = 10)
ggsave(file.path(out_dir, "02_ppi_network_lcc.png"), plot = p_ppi_lcc, width = 12, height = 10, dpi = 300)

pathway_reactome <- pathwayEnrichment(
  inputList = deg_list,
  columnFC = "log2FoldChange",
  columnP = "padj",
  filterInput = TRUE,
  pCutoff = P_CUTOFF,
  fcCutoff = FC_CUTOFF,
  split = TRUE,
  analysis = "reactome",
  filterResults = "default",
  geneUniverse = gene_universe_entrez,
  verbose = TRUE
)
write.csv(pathway_reactome, file.path(out_dir, "03_pathway_enrichment_reactome.csv"), row.names = FALSE)

pathway_hallmark <- pathwayEnrichment(
  inputList = deg_list,
  columnFC = "log2FoldChange",
  columnP = "padj",
  filterInput = TRUE,
  pCutoff = P_CUTOFF,
  fcCutoff = FC_CUTOFF,
  split = TRUE,
  analysis = "hallmark",
  filterResults = "default",
  geneUniverse = rownames(deg_ensembl),
  verbose = TRUE
)
write.csv(pathway_hallmark, file.path(out_dir, "03_pathway_enrichment_hallmark.csv"), row.names = FALSE)

if (nrow(pathway_reactome) > 0) {
  p_path_reactome <- pathwayPlots(pathway_reactome)
  ggsave(file.path(out_dir, "03_pathway_enrichment_reactome_plots.pdf"), plot = p_path_reactome, width = 14, height = 10)
  ggsave(file.path(out_dir, "03_pathway_enrichment_reactome_plots.png"), plot = p_path_reactome, width = 14, height = 10, dpi = 300)
}

if (nrow(pathway_hallmark) > 0) {
  p_path_hallmark <- pathwayPlots(pathway_hallmark)
  ggsave(file.path(out_dir, "03_pathway_enrichment_hallmark_plots.pdf"), plot = p_path_hallmark, width = 14, height = 10)
  ggsave(file.path(out_dir, "03_pathway_enrichment_hallmark_plots.png"), plot = p_path_hallmark, width = 14, height = 10, dpi = 300)
}

if (nrow(pathway_reactome) > 0) {
  data("sigoraDatabase", package = "pathlinkR")
  
  pathway_distances <- getPathwayDistances(pathwayData = sigoraDatabase, distMethod = "jaccard")
  pathway_foundation <- pathnetFoundation(mat = pathway_distances, maxDistance = 0.8)
  
  pathway_net <- pathnetCreate(
    pathwayEnrichmentResult = pathway_reactome,
    columnId = "pathwayId",
    columnP = "pValueAdjusted",
    foundation = pathway_foundation,
    trim = TRUE,
    trimOrder = 1
  )
  
  saveRDS(pathway_net, file.path(out_dir, "04_pathway_network_reactome.rds"))
  
  net_nodes <- as.data.frame(igraph::vertex_attr(igraph::as.igraph(pathway_net)))
  net_edges <- as.data.frame(igraph::edge_attr(igraph::as.igraph(pathway_net)))
  write.csv(net_nodes, file.path(out_dir, "04_pathway_network_reactome_nodes.csv"), row.names = FALSE)
  write.csv(net_edges, file.path(out_dir, "04_pathway_network_reactome_edges.csv"), row.names = FALSE)
  
  cat("进行通路网络聚类...\n")
  ig_path <- igraph::as.igraph(pathway_net)
  path_communities <- igraph::cluster_louvain(ig_path)
  net_nodes$cluster <- membership(path_communities)
  write.csv(net_nodes, file.path(out_dir, "04_pathway_network_reactome_clusters.csv"), row.names = FALSE)
  
  p_pathnet <- pathnetGGraph(
    network = pathway_net,
    labelProp = 0.2,
    nodeLabelSize = 4,
    nodeLabelOverlaps = 8,
    segColour = "red",
    themeBaseSize = 14
  )
  ggsave(file.path(out_dir, "04_pathway_network_reactome.pdf"), plot = p_pathnet, width = 14, height = 12)
  ggsave(file.path(out_dir, "04_pathway_network_reactome.png"), plot = p_pathnet, width = 14, height = 12, dpi = 300)
} else {
  cat("Reactome 富集结果为空，跳过通路网络构建。\n")
}

ppi_pathways <- ppiEnrichNetwork(
  network = ppi_sig,
  analysis = "hallmark",
  filterResults = "default",
  geneUniverse = rownames(deg_ensembl)
)
write.csv(ppi_pathways, file.path(out_dir, "05_ppi_network_hallmark_enrichment.csv"), row.names = FALSE)

if (nrow(ppi_pathways) > 0) {
  top_pathway <- ppi_pathways$pathwayName[1]
  cat("Top enriched pathway in PPI network:", top_pathway, "\n")
  
  ppi_sub_path <- ppiExtractSubnetwork(
    network = ppi_sig,
    pathwayEnrichmentResult = ppi_pathways,
    pathwayToExtract = top_pathway
  )
  
  saveRDS(ppi_sub_path, file.path(out_dir, "05_ppi_subnetwork_top_pathway.rds"))
  
  p_ppi_sub <- ppiPlotNetwork(
    network = ppi_sub_path,
    title = paste(sample_id, "PPI Subnetwork:", top_pathway),
    fillColumn = LogFoldChange,
    fillType = "foldChange",
    label = TRUE,
    labelColumn = hgncSymbol,
    legend = TRUE
  )
  ggsave(file.path(out_dir, "05_ppi_subnetwork_top_pathway.pdf"), plot = p_ppi_sub, width = 12, height = 10)
  ggsave(file.path(out_dir, "05_ppi_subnetwork_top_pathway.png"), plot = p_ppi_sub, width = 12, height = 10, dpi = 300)
}
