# Data Repository Documentation

This directory contains documentation related to the YiNet **Data Repository** module, which comprises three complementary components: host transcriptomic datasets, real-world TCM clinical cases, and TCM clinical studies.

## Files

| File | Description |
|------|-------------|
| `Omics Data Analysis Workflow.docx` | Standardized analysis workflow for bulk RNA-seq and microarray data processing |
| `TableS1_Omics_Metadata.xlsx` | Omics metadata field definitions (S1–S5): core identification, data quality, biological sample, experimental design, scRNA-seq fields |
| `TableS2_TCM_Metadata_Specification.xlsx` | TCM epidemic literature metadata specification (T/STRSA 027—2026): 6 categories of data elements for clinical case and study datasets |
| `Clinical Study Inclusion, Exclusion, and Screening Criteria.docx` | Clinical study eligibility criteria, screening protocol, and structured data extraction standards |
| `README.md` | This file |

## Data Repository Components

### 1. Host Transcriptomic Datasets

| Metric | Value |
|--------|-------|
| Bulk datasets | 1,658 (Sheet1 in `Omics_metadata.xlsx`) |
| scRNA-seq datasets | 17 (Sheet2 in `Omics_metadata.xlsx`) |
| Total | 1,675 |
| Viruses covered | 68 |
| Host species | 18 |
| GEO series | 381 |
| Platforms | 98 unique |

**Standardized Workflow** (R 4.5.3):
- **Step 1**: Data collection & QC — manual metadata curation, duplicate removal, grouping verification
- **Step 2**: Differential expression — DESeq2 (count-based) or limma (microarray/normalized), P<0.05, |log₂FC|>0.5
- **Step 3**: Functional enrichment — clusterProfiler (GO/KEGG), GSVA (pathway activity), GSEA
- **Step 4**: scRNA-seq — Seurat v5 (QC: 300–5,000 features, <10% mt, PCA→UMAP, CellChat)
- **Step 5**: Network construction — virus-host interaction networks from DEGs + integrated resources

### 2. Real-World TCM Clinical Cases

| Source | Cases | Period |
|--------|-------|--------|
| Ancient epidemic records | 514 | Antiquity–late Qing |
| Modern epidemic records | 1,492 | 20th century–present |
| COVID-19 records | 553 | 2020–2022 |
| **Total after deduplication** | **2,567** | — |

**Inclusion criteria**: Definite epidemic diagnosis; ≥3 core elements (demographics, symptoms, syndrome, prescription, outcome); authoritative sources only.

**QC workflow**: Two-tier "manual verification—expert final review" protocol.

### 3. TCM Clinical Studies

| Metric | Value |
|--------|-------|
| Total studies | 207 |
| Design | RCTs and prospective cohorts |
| Sources | PubMed, CNKI, Wanfang, monographs |
| Period | 2000–2024 |
| Languages | Chinese, English |

**Screening protocol**: Systematic search → title/abstract screening → full-text evaluation → dual independent structured extraction → expert final review.

**24 structured data elements**: Study metadata → Disease/symptom info → Intervention → Efficacy evaluation → Safety info.

## Metadata Tables

The actual metadata tables for the Data Repository are located in `datasets/data_repository/`:

| Table | File | Description |
|-------|------|-------------|
| Omics metadata | `Omics_metadata.xlsx` | 1,658 bulk + 17 scRNA-seq transcriptomic tasks with YiNetID, virus, GEO ID, organism, tissue, cell type, DE method, and experimental design |

### Omics Metadata Field Categories (Table S1)

| Category | Fields | Description |
|----------|--------|-------------|
| **Core Identification** | YiNetID, Virus_Name, YIVIRUS_ID, GEO_ID | Unique identifiers and virus mapping |
| **Data Quality** | raw_count_available, input_type, DE_method, comparable_level | Data format and quality assessment |
| **Biological Sample** | Organisms, Tissue, Cell_type, Cell_line, Age, Gender | Host and sample characteristics |
| **Experimental Design** | control_infor, control, treat_infor, treatment, virus_subtypes, strain, testing_point | Group definition and experimental conditions |
| **Intervention** | durg_or_vaccine_or_other_treatment | Additional treatments applied |

## Metadata Standards

The TCM epidemic literature metadata specification (`TableS2_TCM_Metadata_Specification.xlsx`) defines six categories of data elements following the professional association standard **T/STRSA 027—2026**:

1. Literature basic information
2. Epidemic disease and syndrome classification
3. Therapeutic methods and formula information
4. Efficacy and safety evaluation
5. Literature quality and credibility assessment
6. Data identification and interoperability

## Data Quality Notes

- **Transcriptomics**: ~75% of bulk tasks have raw integer counts; DESeq2 used in ~75% of tasks; 98 unique platforms across all tasks
- **Clinical cases**: Two-tier "manual verification—expert final review" protocol applied
- **Cross-study comparability**: Rated as high (raw counts, same GPL, consistent design), moderate (processed counts, matched platform), or no (unavailable format)
- **Species coverage**: *Homo sapiens* (~60%), *Mus musculus* (~19%), *Mesocricetus auratus* (~7%), *Macaca* (~6%), plus ferret, pig, chicken, rat, mosquito, bat, etc.
