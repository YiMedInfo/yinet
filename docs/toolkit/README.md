# Toolkit Documentation

This directory contains documentation related to the YiNet **Toolkit** module, which supports three application scenarios: prescription evaluation, mechanism resolution, and antiviral screening.

## Files

| File | Description |
|------|-------------|
| `The Algorithm Formulation Involved in the YiNet.pdf` | Complete mathematical formulations for Virus2Herb and Formula Miner algorithms |
| `TableS3_Influenza_Case_Studies.xlsx` | Influenza case study results (Tables S12–S17): herb rankings, formula similarities, co-regulatory targets, GO/KEGG enrichment |
| `demo_Influenza Case Study Overview.docx` | Influenza case study methodology and overview documentation |
| `formula_miner_demo_herb_name.tsv` | Demo input file: herb name list for Formula Miner (TSV format) |
| `formula_miner_demo_TCMsymptom_name.tsv` | Demo input file: TCM symptom name list for Formula Miner (TSV format) |
| `README.md` | This file |

## Core Tools

### 1. Virus2Herb

**Purpose**: Prioritize herbs and ingredients with potential antiviral activity by analyzing host transcriptomic responses to viral infection.

**Core hypothesis** (CMap paradigm): If a herbal treatment induces gene expression changes directionally opposite to those induced by viral infection, the herb may reverse the pathological transcriptional state.

**Two hierarchical prediction levels**:
- **HERB**: Whole-herb level predictions
- **HBIN**: Fine-grained molecular component (ingredient) level predictions

**Two complementary scoring methods**:

| Method | Type | Principle | Score Range |
|--------|------|-----------|-------------|
| **CMap Connectivity** | Rank-based | Kolmogorov–Smirnov-like running-sum enrichment of virus DEGs in herb-ranked profiles | −100 to +100 |
| **Hypergeometric Overlap** | Set-based | Fisher's exact test on directional DEG overlaps between virus and herb | −100 to +100 |

**Three built-in target prioritization strategies**:
- **Random Walk with Restart** (λ=0.2): Simulates drug diffusion in molecular interaction networks
- **PageRank** (d=0.85): Evaluates topological centrality of nodes in biological networks
- **Degree**: Classical network topology metric for node importance

**Network pharmacology analysis**:
- Herb–target–disease ternary network construction
- Protein-protein interactions and TF-target relationships from POINT
- Herb-target associations from HERB 2.0
- VID-associated genes from DisGeNET, MalaCards, etc.
- GO/KEGG enrichment (FDR-corrected P < 0.05)

### 2. Formula Miner

**Purpose**: Extract core herb combinations and prescription patterns from real-world clinical case data.

**Framework**: Built on the FangNet framework using a weighted symptom–herb bipartite network.

**Four core analyses**:

| Analysis | Method | Output |
|----------|--------|--------|
| **Herb Hub Scores** | PageRank + piecewise linear regression | Core (driver) vs. adjuvant (passenger) herbs |
| **Herb Co-occurrence** | Jaccard index + Fisher's exact test | Nine-level score (−4 to +4): synergistic → antagonistic |
| **Symptom–Herb Association** | Conditional probability P(Herb\|Symptom) | High-confidence symptom-herb links |
| **Formula Similarity** | Jaccard similarity coefficient FS(Lq, Li) | Comparison with cataloged formulas in Knowledge Base |

**Input requirements** (minimum 50 records):
- Separate "Patient ID–Symptom List" file (see `formula_miner_demo_TCMsymptom_name.tsv` for format)
- Separate "Patient ID–Herbal Prescription" file (see `formula_miner_demo_herb_name.tsv` for format)

## Influenza Case Study Results

The `TableS3_Influenza_Case_Studies.xlsx` file contains complete analytical results for the 120-case influenza proof-of-concept study:

- **Table S12**: Top 30 herbs identified by Formula Miner (甘草/桔梗/黄芩/连翘/金银花/杏仁/柴胡/茯苓/陈皮 etc.)
- **Table S13**: Top 10 similar formulas (清气化毒饮, 透解祛瘟颗粒, 柴银口服液, 小儿肺热咳喘口服液 etc.)
- **Table S14**: Co-regulatory targets of 16 TCM herbs and influenza
- **Table S15**: Protein-coding gene target prediction scores (CD86, FCER2, MAPK14, NRAS, RXRA, VTN, IL2)
- **Table S16**: GO enrichment results (RIG-I-like receptor, JAK-STAT, Toll-like receptor signaling)
- **Table S17**: KEGG enrichment results (NOD-like receptor, PI3K-Akt, MAPK signaling)

## Algorithm Formulations

All mathematical formulations are detailed in `The Algorithm Formulation Involved in the YiNet.pdf`, including:

- CMap running-sum enrichment score (Equation 1)
- Reversal strength and summary score (Equations 2–3)
- Hypergeometric P-value (Equation 4)
- Fisher's method for P-value combination (Equation 5)
- Hyperbolic tangent transform for score normalization (Equation 6)
- Random Walk with Restart (Equation 7)
- PageRank algorithm (Equation 8)
- Jaccard index for herb–herb interactions (Equation 9)
- Confidence score for symptom–herb associations (Equation 10)
- Initial node values (Equations 11–12)
- Formula similarity (FS) score (Equation 13)
