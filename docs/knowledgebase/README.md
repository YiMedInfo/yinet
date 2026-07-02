# Knowledge Base Documentation

This directory contains documentation related to the YiNet **Knowledge Base** module.

## Contents

The Knowledge Base currently includes documentation files describing data curation strategies and collection methodologies.

| File | Description |
|------|-------------|
| `README.md` | This file |

## Knowledge Base Overview

The Knowledge Base covers **51 viral infectious diseases** and links viral characteristics, host phenotypes, Western medicines, and TCM interventions. It curates seven categories of VID-related entities from authoritative databases, pharmacopoeias, guidelines, and medical literature.

| Entity | Content | Primary Sources |
|--------|---------|-----------------|
| Diseases | 51 VIDs | MalaCards, public disease resources |
| Viruses | 147 species | ICTV, NCBI Taxonomy |
| TCM Symptoms | 971 | Curated literature, SymMap |
| Modern Symptoms | 445 | Curated literature, SymMap |
| Antiviral Drugs | 223 | DrugBank |
| Herbs | 6,421 | HERB 2.0, curated formula records |
| Ingredients | 44,537 | HERB 2.0 |
| Formulas | 4,544 | 476 ancient texts, Pharmacopoeia, guidelines |

## Curation Workflow

1. **Source tracing** — identify authoritative sources for each entity type
2. **Terminology normalization** — standardize names, map synonyms, link to ontologies
3. **Deduplication** — remove redundant records across sources
4. **Manual verification** — expert review of critical records
5. **Cross-database annotation** — link entities across databases (e.g., herb→HERB ID, disease→MONDO/CUI)

## Metadata Tables

The actual metadata tables for the Knowledge Base are located in `datasets/knowledgebase/`:

| Table | File | Description |
|-------|------|-------------|
| Disease | `disease.csv` | 51 viral infectious diseases with standard names, aliases, and related virus IDs |
| Virus | `virus.csv` | 147 virus species with ICTV taxonomy, genome type, and host information |
| Symptom | `symptom.csv` | 1,416 symptoms (TCM + modern) with Chinese/English/pinyin names, definitions, and SymMap IDs |
| Drug | `drug.csv` | 223 antiviral drugs with Disease and DrugBank associations |
| Herb | `herb.xlsx` | 6,421 herbs with Chinese/pinyin/English/latin names, properties, meridians, and external IDs |
| Formula | `formula.xlsx` | 4,544 formulas with Chinese/pinyin/full names and formula IDs |
| Ingredient | `ingredient.txt` | 44,537 ingredients with molecular formula, SMILES, OB scores, and cross-database IDs |

