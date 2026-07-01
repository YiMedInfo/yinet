# Data Repository Datasets

This directory contains metadata tables for the YiNet **Data Repository** module, which comprises host transcriptomic datasets, real-world TCM clinical cases, and TCM clinical studies.

## Files

| File | Sheets | Rows | Columns | Description | Format |
|------|--------|------|---------|-------------|--------|
| `Omics_metadata.xlsx` | 2 | 1,675 (1,658 + 17) | 25+ | Transcriptomic task metadata: bulk RNA-seq/microarray (Sheet1) and scRNA-seq (Sheet2) | Excel |
| `README.md` | — | — | — | This file | — |

## Omics_metadata.xlsx

### Sheet 1: Bulk Transcriptomics (1,658 tasks)

| Column | Description | Example |
|--------|-------------|---------|
| `YiNetID` | Unique YiNet task identifier | YIOMICS00001 |
| `Virus_Name` | Virus name | Severe acute respiratory syndrome coronavirus 2 |
| `YIVIRUS_ID` | YiNet-standardized virus identifier | YIVIRUS128 |
| `GEO_ID` | GEO Series accession | GSE250155 |
| `raw_count_available` | Raw count data availability | yes / no |
| `input_type` | Input data type | raw_counts / processed_expression |
| `DE_method` | Differential expression method | DESeq2 / limma |
| `comparable_level` | Cross-study comparability | high / moderate / no |
| `source_note` | Data source description | gene-level raw counts from GEO supplementary files |
| `Organisms` | Host species | Homo sapiens |
| `GPL` | GEO platform identifier | GPL16791 |
| `control_infor` | Control group description | mock infected |
| `control` | Control GSM sample IDs | GSM7974828;GSM7974829;GSM7974830 |
| `treat_infor` | Treatment group description | SARS-CoV-2 WA infected |
| `treatment` | Treatment GSM sample IDs | GSM7974831;GSM7974832;GSM7974833 |
| `durg_or_vaccine_or_other_treatment` | Additional intervention | no |
| `virus_subtypes` | Virus subtype/strain | SARS-CoV-2 WA |
| `strain` | Specific strain info | no |
| `tissue` | Tissue source | no |
| `cell_type` | Cell type | nasal epithelium |
| `cell_line` | Cell line | Primary nasal |
| `age` | Age information | no |
| `gender` | Gender information | no |
| `testing_point` | Time point post-infection | 4 dpi |
| `study type` | Experiment type | RNA-seq |

### Sheet 2: scRNA-seq (17 tasks)

| Column | Description | Example |
|--------|-------------|---------|
| `YiNetID` | Unique scRNA-seq task identifier | YIOMICS01659 |
| `Virus_Name` | Virus name | — |
| `Virus_ID` | YiNet-standardized virus identifier | — |
| `GSE` | GEO Series accession | — |
| `Organism` | Host species | Homo sapiens / Mus musculus |
| `Tissue` | Tissue source | — |
| `GSM_number` | Number of GSM samples (single-cell libraries) | — |

## Data Quality Summary

| Metric | Bulk (Sheet1) | scRNA-seq (Sheet2) |
|--------|--------------|-------------------|
| Total tasks | 1,658 | 17 |
| Raw counts available | ~75% | — |
| DESeq2 used | ~75% | — |
| limma used | ~25% | — |
| Unique platforms | 98 | — |
| Host species | 18 | 2 (*Homo sapiens*, *Mus musculus*) |

## Species Coverage (Bulk)

| Species | Approximate proportion |
|---------|----------------------|
| *Homo sapiens* | ~60% |
| *Mus musculus* | ~19% |
| *Mesocricetus auratus* | ~7% |
| *Macaca* | ~6% |
| Others (ferret, pig, chicken, rat, mosquito, bat, etc.) | ~8% |

## Standardized Analysis Workflow (R 4.5.3)

1. **Data collection & QC**: Manual metadata curation, duplicate removal, grouping verification
2. **Differential expression**: DESeq2 (count-based) or limma (microarray/normalized), P<0.05, |log₂FC|>0.5
3. **Functional enrichment**: clusterProfiler (GO/KEGG), GSVA (pathway activity), GSEA
4. **scRNA-seq**: Seurat v5 (QC: 300–5,000 features, <10% mt, PCA→UMAP, CellChat)
5. **Network construction**: Virus-host interaction networks from DEGs + integrated resources

## Clinical Data

Clinical case and study data are managed separately and documented in `docs/data_repository/`.

- **Real-world TCM cases**: 2,567 cases (ancient + modern + COVID-19)
- **TCM clinical studies**: 207 RCTs and prospective cohorts (2000–2024)

See `docs/data_repository/README.md` for detailed metadata specifications and clinical data collection strategies.
