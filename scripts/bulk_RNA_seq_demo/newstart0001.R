library(magrittr)
library(data.table)
library(dplyr)
library(clusterProfiler)
library(limma)
library(edgeR)
library(org.Hs.eg.db)
library(GSVA)
library(GEOquery)

root_dir = "D:/example"
geneset_dir = file.path(root_dir, "probe", "probe")
code_dir = file.path(root_dir, "code", "code")
task_dir = file.path(root_dir, "YIOMICS00001")
rawdata_dir = file.path(task_dir, "rawdata")

dir.create(task_dir, recursive = T, showWarnings = F)
dir.create(rawdata_dir, recursive = T, showWarnings = F)
setwd(task_dir)

probe = fread(file.path(geneset_dir, "Human.GRCh38.p13.annot.tsv")) %>%
  select(GeneID, Symbol) %>%
  filter(nchar(GeneID) > 0)
probe$GeneID = as.character(probe$GeneID)

expr_raw = fread(file.path(root_dir, "GSE250155_raw_counts_GRCh38.p13_NCBI.tsv.gz"))
colnames(expr_raw)[1] = "GeneID"
expr_raw$GeneID = as.character(expr_raw$GeneID)

expr = expr_raw %>%
  inner_join(probe, by = "GeneID") %>%
  select(-GeneID) %>%
  filter(!duplicated(Symbol)) %>%
  column_to_rownames("Symbol") %>%
  as.matrix()
mode(expr) = "numeric"

source(file.path(code_dir, "run_DE_analysis.r"), encoding = "UTF-8")
source(file.path(code_dir, "run_enrichment_analysis.r"), encoding = "UTF-8")
source(file.path(code_dir, "run_gsea_analysis.r"), encoding = "UTF-8")
source(file.path(code_dir, "run_gsva_analysis.r"), encoding = "UTF-8")

gse = getGEO("GSE250155", destdir = rawdata_dir, GMatrix = T, getGPL = F)
pdata = pData(gse[[1]]) %>%
  mutate(
    group = case_when(
      grepl("mock infected", title, ignore.case = T) ~ "control",
      grepl("WA/01", title, ignore.case = T) ~ "WA01",
      grepl("Alpha", title, ignore.case = T) ~ "Alpha",
      grepl("Beta", title, ignore.case = T) ~ "Beta",
      grepl("Delta", title, ignore.case = T) ~ "Delta",
      grepl("Omicron", title, ignore.case = T) ~ "Omicron",
      T ~ "unknown"
    ),
    sample = geo_accession
  ) %>%
  select(sample, group, title)
write.csv(pdata, file.path(rawdata_dir, "GSE250155_sample_groups.csv"), row.names = F)

p.data = pdata %>%
  filter(group %in% c("control", "WA01")) %>%
  mutate(group = factor(ifelse(group == "WA01", "case", "control"), levels = c("control", "case"))) %>%
  arrange(group, sample)

expr_sub = expr[, p.data$sample, drop = F]
keep = rowSums(expr_sub >= 3) >= 2
expr_sub = expr_sub[keep, , drop = F]

deg = run_DE_analysis(p.data, expr_sub)
deg = deg %>%
  mutate(Group = case_when(
    P.Value < 0.05 & logFC > 0.5  ~ "Up",
    P.Value < 0.05 & logFC < -0.5 ~ "Down",
    T ~ "NotSig"
  ))

run_enrichment_analysis(deg)
run_gsea_analysis(deg)
run_gsva_analysis(expr, p.data, geneset_path = geneset_dir)