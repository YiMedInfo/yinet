# YiNet: An Integrated Traditional Chinese and Western Medicine Platform for Viral Infectious Diseases

YiNet (疫病大数据平台) is a dedicated traditional Chinese and Western medicine platform for viral infectious diseases (VIDs) that integrates TCM knowledge, clinical evidence, transcriptomic resources, and analytical tools for mechanistic studies and antiviral discovery.

## Overview

Viral infectious diseases (VIDs) remain a major threat to global public health. In 2021, six VIDs accounted for 12.8% of global all-cause mortality, with COVID-19 causing approximately 9.42 million deaths that year. Amid globalization, ecological disruption, and rapid viral mutation, emerging outbreaks are increasingly frequent. Although vaccines remain central to prevention, their effectiveness may be limited by delayed adaptation to new variants and reduced protection in vulnerable populations. Antiviral therapies are effective for only a limited number of viruses and face challenges from viral evolution, drug resistance, and the absence of treatments for many VIDs. Moreover, single-target antivirals are often inadequate to address the complex host dysregulation underlying severe disease.

Traditional Chinese medicine (TCM), shaped by millennia of clinical practice, has accumulated substantial experience in epidemic prevention and treatment. Classical medical texts document extensive anti-infective knowledge, and the use of *Artemisia annua* recorded by Ge Hong directly inspired the discovery of artemisinin. Contemporary clinical studies further support the value of TCM in viral infections. However, TCM modernization is hampered by limited mechanistic understanding. Herbal formulas act through multiple components, targets, and pathways, making their pharmacological basis difficult to resolve with reductionist approaches.

Recent advances in omics and information science have created new opportunities for mechanistic studies of TCM in antiviral research. High-throughput transcriptomics and bioinformatics enable comprehensive characterization of host–virus interactions, while network pharmacology and artificial intelligence facilitate multi-target analysis and candidate prioritization. Together, these approaches provide the technical foundation for an integrated framework linking clinical phenotypes, molecular mechanisms, and drug discovery.

Since the COVID-19 pandemic, several viral infectious disease databases and TCM platforms have been developed. However, existing resources remain limited in three respects: they focus primarily on individual diseases rather than a broad spectrum of VIDs; they rarely integrate TCM clinical evidence with virus–host transcriptomic data; and they lack systematic support for constructing virus–host–herb interaction networks, hindering investigation of the multi-target, holistic characteristics of TCM.

**YiNet** addresses these gaps by combining TCM empirical knowledge, clinical evidence, transcriptomic resources, and analytical tools within a unified framework. It supports formula evaluation, mechanistic dissection, and antiviral candidate discovery, thereby establishing an end-to-end workflow from TCM clinical prescriptions to mechanistic interpretation and drug screening.

## Platform Design

YiNet is organized into a **five-layer architecture** (Figure 1):

```
┌─────────────────────────────────────────────────────────────┐
│ Layer 5: Output & User Value                                 │
│  Searchable pages · Downloadable datasets · Interactive views│
├─────────────────────────────────────────────────────────────┤
│ Layer 4: Task-Driven Analysis Workflows                      │
│  Virus2Herb · Formula Miner · Network Pharmacology          │
├─────────────────────────────────────────────────────────────┤
│ Layer 3: Core Platform Modules                               │
│  ┌──────────────┐  ┌────────────────┐  ┌──────────┐         │
│  │ Knowledge    │  │ Data Repository │  │ Toolkit  │         │
│  │ Base         │  │                 │  │          │         │
│  └──────────────┘  └────────────────┘  └──────────┘         │
├─────────────────────────────────────────────────────────────┤
│ Layer 2: Standardization & Quality Control                   │
│  Terminology normalization · Deduplication · Curation       │
│  Sample filtering · Transcriptomic preprocessing · DEG      │
├─────────────────────────────────────────────────────────────┤
│ Layer 1: Data Sources Input                                   │
│  Knowledge & literature · Clinical evidence · Omics datasets  │
│  External biomedical databases                               │
└─────────────────────────────────────────────────────────────┘
```

### Three Core Modules

#### 1. Knowledge Base

The Knowledge Base covers **51 viral infectious diseases** and links viral characteristics, host phenotypes, Western medicines, and TCM interventions. It curates seven categories of VID-related entities from authoritative databases, pharmacopoeias, guidelines, and medical literature:

| Entity | Content |
|--------|---------|
| Diseases | 51 VIDs |
| Viruses | 147 species |
| TCM Symptoms | 971 |
| Modern Symptoms | 445 |
| Antiviral Drugs | 223 |
| Herbs | 6,421 |
| Ingredients | 44,537 |
| Formulas | 4,544 |

Records underwent source tracing, terminology normalization, deduplication, manual verification, and cross-database annotation. Herb/ingredient–virus associations derived from transcriptomic signature-matching additionally bridge traditional pharmacology with data-driven antiviral prioritization.

#### 2. Data Repository

The Data Repository comprises three complementary components representing mechanistic, practice-based, and evidence-based dimensions:

- **Host Transcriptomic Datasets**: 1,658 infection-related transcriptomic datasets (bulk RNA-seq + microarray, with representative scRNA-seq) processed through standardized workflows including metadata harmonization, quality control, differential expression analysis, functional enrichment, and virus–host network construction.

- **Real-World TCM Clinical Cases**: 2,567 cases sourced from bibliographic databases and monographs, screened using predefined inclusion/exclusion criteria, and subjected to structured extraction, standardization, and manual review.

- **TCM Clinical Studies**: 207 clinical studies systematically retrieved from PubMed, CNKI, Wanfang, and other core databases, with full-text screening and dual independent structured extraction.

#### 3. Toolkit

The Toolkit supports three main application scenarios: **prescription evaluation**, **mechanism resolution**, and **antiviral screening**.

**Virus2Herb** prioritizes candidate antiviral herbs and ingredients by integrating virus-induced host transcriptional signatures with herb/ingredient perturbation profiles using rank-based Connectivity Map (CMap) and hypergeometric overlap analyses. Network pharmacology analyses further characterize multi-target antiviral mechanisms by constructing herb–target–viral disease ternary networks.

**Formula Miner**, built on the FangNet framework, identifies recurrent and potentially synergistic herb combinations from clinical prescription data. It constructs a weighted symptom–herb bipartite network, computes herb hub scores via PageRank, and performs co-occurrence and association analysis.

## Future Directions & Update Strategy

YiNet will follow a **structured update strategy** that combines **semiannual major releases** with **interim updates** for high-priority evidence:

- **Major releases** will incorporate newly published clinical studies, real-world case data, omics datasets, and synchronized annotations from external resources, all processed through standardized quality control and expert curation.
- **Outbreak-related evidence** and high-value datasets will be added between major releases when necessary.
- Each release will be **versioned and documented** with update records.
- We will integrate **artificial intelligence tools** for literature mining and knowledge graph expansion, supported by multidisciplinary collaboration, to further develop YiNet as a trustworthy open knowledge infrastructure for emerging infectious diseases.

## Platform Access

YiNet is freely accessible at **http://yinet.gene.ac/** without user registration. The navigation bar provides direct access to the three core modules—Knowledge Base, Data Repository, and Toolkit. A task-oriented User Guide organizes platform usage into three workflows: antiviral herb discovery, prescription pattern mining, and comprehensive disease investigation.

## Repository Contents

This repository contains the project documentation, metadata tables, and methodological descriptions for the YiNet platform.

```
yinet/
├── README.md
├── LICENSE
├── .gitignore
├── docs/
│   ├── knowledgebase/
│   ├── data_repository/
│   └── toolkit/
└── datasets/
    ├── knowledgebase/
    └── data_repository/
```

### `docs/` — Documentation

| Subdirectory | Contents |
|--------------|----------|
| `docs/knowledgebase/` | Knowledge Base documentation |
| `docs/data_repository/` | Data Repository documentation and metadata specifications |
| `docs/toolkit/` | Toolkit documentation, algorithm formulations, and case study materials |

### `datasets/` — Metadata Tables

| Subdirectory | File | Description |
|--------------|------|-------------|
| `datasets/knowledgebase/` | `disease.csv` | 51 viral infectious diseases with standard names and aliases |
| `datasets/knowledgebase/` | `virus.csv` | 147 virus species with ICTV taxonomy, genome type, and host information |
| `datasets/knowledgebase/` | `symptom.csv` | 1,416 symptoms (TCM + modern) with Chinese/English/pinyin names, definitions, and SymMap IDs |
| `datasets/knowledgebase/` | `drug.csv` | 223 antiviral drugs with Disease and DrugBank associations |
| `datasets/knowledgebase/` | `herb.xlsx` | 6,421 herbs with Chinese/pinyin/English/latin names, properties, meridians, and external IDs |
| `datasets/knowledgebase/` | `formula.xlsx` | 4,544 formulas with Chinese/pinyin/full names and formula IDs |
| `datasets/knowledgebase/` | `ingredient.txt` | 44,537 ingredients with molecular formula, SMILES, OB scores, and cross-database IDs |
| `datasets/data_repository/` | `Omics_metadata.xlsx` | 1,658 bulk + 17 scRNA-seq transcriptomic tasks (2 sheets: Sheet1=bulk, Sheet2=scRNA-seq) with YiNetID, virus, GEO ID, organism, tissue, cell type, DE method, and experimental design |

## Citation

If you use YiNet in your research, please cite:

> Dong F, Liu L, Qu X, et al. YiNet: An Integrated Traditional Chinese and Western Medicine Platform for Viral Infectious Diseases. (in submission).

## Funding

This work was supported by:
- Science & Technology Fundamental Resources Investigation Program (Grant No. 2022FY102000, 2022FY102005)
- High-level Traditional Chinese Medicine Key Subjects Construction Project (No. zyyzdxk-2023264)
- Innovation Team and Talents Cultivation Program of National Administration of TCM (No. ZYYCXTD-C-202006)
- Innovation Fund of Institute of Computing Technology, CAS (E161080, E161030)
- National Natural Science Foundation of China (32000439)

## License

This project is licensed under the MIT License. See the [LICENSE](LICENSE) file for details.

## Contact

For questions, collaborations, or data contributions, please contact the YiNet development team or open an issue in this repository.

---

**Note**: This repository contains the project documentation, metadata tables, and methodological descriptions. Full platform deployment requires additional backend infrastructure not included in this public release. YiNet is actively maintained and updated; please refer to the platform website for the latest data release.
