# Knowledge Base Datasets

This directory contains metadata tables for the YiNet **Knowledge Base** module, which organizes seven categories of VID-related entities.

## Files

| File | Rows | Columns | Description | Format |
|------|------|---------|-------------|--------|
| `disease.csv` | 51 | 5 | Viral infectious diseases master list with Disease_ID, Disease_Name, Alias, Related_Virus, Related_Virus_ID | CSV |
| `virus.csv` | 147 | 12 | Virus species with Virus_ID, Virus_Name, Acronym, Alias, Rank, Order_infor, Family, Subfamily, Genus, Species, Genome_type, Related_Host | CSV |
| `symptom.csv` | 1,416 | 8 | Symptoms (TCM + modern) with Symptom_ID, Chinese_Name, English_Name, PinYin_Name, Synonym, Definition, Source, SymMap_ID | CSV |
| `drug.csv` | 223 | 5 | Antiviral drugs with Drug_ID, Drug_Name, Disease_Name, Disease_ID, DrugBank_ID | CSV |
| `herb.xlsx` | 6,421 | 12 | Herbs with TCMHerb_ID, Herb_cn_name, Herb_alias_name, Herb_pinyin_name, Herb_en_name, Herb_latin_name, Properties, Meridians, UsePart, Function, TCMSP_id, HERB_id | Excel |
| `formula.xlsx` | 4,544 | 4 | Formulas with Formula_ID, Formula_Chinese_Name, Formula_PinYin_Name, Formula_Chinese_full_Name | Excel |
| `ingredient.txt` | 44,537 | 14 | Ingredients with Ingredient_id, Ingredient_name, Alias, Molecular_formula, Ingredient_Smile, Ingredient_weight, OB_score, CAS_id, SymMap_id, TCMID_id, TCMSP_id, PubChem_id, DrugBank_id, HERB_id | TSV |
| `README.md` | — | — | This file | — |

## Schema Details

### disease.csv

| Column | Description | Example |
|--------|-------------|---------|
| `Disease_ID` | YiNet standardized disease identifier | YIDIS0001 |
| `Disease_Name` | Standard English disease name | Acquired Immunodeficiency Syndrome |
| `Alias` | Alternative names (semicolon-separated) | AIDS; Acquired Immune Deficiency |
| `Related_Virus` | Associated virus names (semicolon-separated) | Human immunodeficiency virus; HIV-1 |
| `Related_Virus_ID` | YiNet virus identifiers (semicolon-separated) | YIVIRUS066; YIVIRUS067 |

### virus.csv

| Column | Description | Example |
|--------|-------------|---------|
| `Virus_ID` | YiNet standardized virus identifier | YIVIRUS001 |
| `Virus_Name` | Standard virus name | Adeno-associated virus |
| `Acronym` | Common abbreviation | AAV |
| `Alias` | Alternative names | — |
| `Rank` | Taxonomic rank | species |
| `Order_infor` | Viral order | Parvovirales |
| `Family` | Viral family | Parvoviridae |
| `Subfamily` | Viral subfamily | — |
| `Genus` | Viral genus | Dependoparvovirus |
| `Species` | Viral species | — |
| `Genome_type` | Genome type | ssDNA(+/-) |
| `Related_Host` | Known host(s) | human; vertebrates |

### symptom.csv

| Column | Description | Example |
|--------|-------------|---------|
| `Symptom_ID` | YiNet standardized symptom identifier | YISYM0001 |
| `Symptom_Chinese_Name` | Chinese symptom name | 嗳气 |
| `Symptom_English_Name` | English translation | Belching |
| `Symptom_PinYin_Name` | Pinyin transliteration | Ai Qi |
| `Synonym` | Alternative names | NA |
| `Symptom_Definition` | Clinical definition | The ejection of gas or air through the mouth... |
| `Source` | Data source | SymMap; TCM diagnostic textbooks |
| `SymMap_ID` | SymMap database identifier | SMMS00755 |

### drug.csv

| Column | Description | Example |
|--------|-------------|---------|
| `Drug_ID` | YiNet standardized drug identifier | YIDRUG0001 |
| `Drug_Name` | Standard drug name | 1-deoxymannojirimycin |
| `Disease_Name` | Associated disease name(s) | AIDS |
| `Disease_ID` | YiNet disease identifier(s) | YIDIS0001 |
| `DrugBank_ID` | DrugBank database identifier | DB03955 |

### herb.xlsx

| Column | Description | Example |
|--------|-------------|---------|
| `TCMHerb_ID` | YiNet standardized herb identifier | YIHERB0001 |
| `Herb_cn_name` | Chinese herb name | 阿比西尼亚刺桐 |
| `Herb_alias_name` | Alternative names | — |
| `Herb_pinyin_name` | Pinyin transliteration | A Bi Xi Ni Ya Ci Tong |
| `Herb_en_name` | English name | Abyssinia Coralbean |
| `Herb_latin_name` | Botanical name | Erythrina Abyssinica |
| `Properties` | TCM properties (四气五味) | — |
| `Meridians` | Meridians (归经) | — |
| `UsePart` | Medicinal part | — |
| `Function` | TCM function description | — |
| `TCMSP_id` | TCMSP database identifier | — |
| `HERB_id` | HERB database identifier | HERB000001 |

### formula.xlsx

| Column | Description | Example |
|--------|-------------|---------|
| `Formula ID` | YiNet standardized formula identifier | YIFANG00001 |
| `Formula Chienese Name` | Chinese formula name | 醉仙散（宝鉴） |
| `Formula PinYin Name` | Pinyin transliteration | Zui Xian San (Bao Jian) |
| `Formula Chinese full Name` | Full Chinese name | 醉仙散（宝鉴） |

### ingredient.txt

| Column | Description | Example |
|--------|-------------|---------|
| `Ingredient_id` | YiNet standardized ingredient identifier | YIIN000001 |
| `Ingredient_name` | Ingredient name | Oleanolic acid-3-o-beta-d-xylopyranoside |
| `Alias` | Alternative names | Songoroside A; 61617-29-6 |
| `Molecular_formula` | Chemical formula | C35H56O7 |
| `Ingredient_Smile` | SMILES notation | CC1(CCC2...) |
| `Ingredient_weight` | Molecular weight | 588.826 |
| `OB_score` | Oral bioavailability score | 43.636 |
| `CAS_id` | CAS Registry Number | 552-70-5 |
| `SymMap_id` | SymMap identifier | SMIT10430 |
| `TCMID_id` | TCMID identifier | 36493; 22823 |
| `TCMSP_id` | TCMSP identifier | MOL009271 |
| `PubChem_id` | PubChem CID | 13878128 |
| `DrugBank_id` | DrugBank identifier | — |
| `HERB_id` | HERB database identifier | HBIN000001 |

## Data Provenance

- **Herbs & Ingredients**: Primary source HERB 2.0 (Gao et al., *Nucleic Acids Research* 2025); cross-referencing and manual verification applied
- **Formulas**: 476 ancient texts, *Dictionary of Traditional Chinese Medicine Formulas*, *Pharmacopoeia of the People's Republic of China*, official guidelines
- **Disease Targets**: Integration from 5 databases (DisGeNET, MalaCards, OpenTargets, TTD, PharmGKB) via a 7-step pipeline

## Standardization Notes

- Herb names retained in Chinese with pinyin for international accessibility; standardized against Pharmacopoeia
- Disease names manually harmonized; associated viruses, host genes, and intervention information integrated
- Gene symbols unified to uppercase human gene symbols; cross-species mapping via BioMart + NCBI Homologene
