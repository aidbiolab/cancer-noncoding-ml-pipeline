# A Classroom-Driven Machine Learning Pipeline Uncovers Convergent Noncoding Signatures Across Histologically Discordant Cancers

**Author Pipeline:** Fabian Tobar-Tosse  
**Institution:** Pontificia Universidad Javeriana Cali, and Aidbio (Bioinformatics and Data Science Solutions)  
**ORCID:** 0000-0001-5334-4286  
**Contact:** ftobar@javerianacali.edu.co | [Aidbio](https://www.aidbio.com.co/)

## Overview

This repository contains the complete **bioinformatics + machine learning pipeline** developed during the “Bioinformatics and Artificial Intelligence for the study of the human genome” consortium course at Pontificia Universidad Javeriana (Cali, Colombia).

The pipeline integrates **coding-region structural features** with **5 kb upstream and downstream noncoding flanking regions** for 1,699 genes associated with three histologically discordant cancers — Breast Invasive Carcinoma (BIC/M), Prostate Adenocarcinoma (PC/P), and Glioblastoma Multiforme (GBM/G) — plus two control groups: constitutively expressed housekeeping genes (H) and genes implicated in metabolic/cognitive disorders (X).  

Using Random Forest models, we demonstrate that noncoding architecture (especially upstream Alu density and promoter-proximal regulatory features) provides substantial non-redundant predictive power for mutational vulnerability, transcriptional intensity, oncogene classification, and genomic pleiotropy.

## Key Results (from manuscript)
- Random Forest regression: R² ≈ 0.41 (mutational vulnerability) and R² ≈ 0.40 (transcriptional intensity)
- Classification accuracy: 82 % (oncogene/TSG/housekeeping) and **88 %** (pleiotropy, ROC AUC 0.84)
- Discovery of high-confidence pleiotropic candidates (e.g., WDFY3, DNAH8, DRD1)

## Full Directory Structure (Current State)

```bash
GitHub_Deployment
├── 01_Data_Retrieval
│   ├── 01_ucscDB_files_processing.py
│   ├── 02_sample_counts2matrix.py
│   ├── data
│   │   ├── db
│   │   │   ├── cancerGeneList_OncoKB.tsv
│   │   │   ├── coding
│   │   │   │   ├── G_UniProtVariants.txt
│   │   │   │   ├── G_gint.txt
│   │   │   │   ├── G_hmc.txt
│   │   │   │   ├── G_tcgaGeneExpr.txt
│   │   │   │   ├── H_UniProtVariants.txt
│   │   │   │   ├── H_gint.txt
│   │   │   │   ├── H_hmc.txt
│   │   │   │   ├── H_tcgaGeneExpr.txt
│   │   │   │   ├── M_UniProtVariants.txt
│   │   │   │   ├── M_gint.txt
│   │   │   │   ├── M_hmc.txt
│   │   │   │   ├── M_tcgaGeneExpr.txt
│   │   │   │   ├── P_UniProtVariants.txt
│   │   │   │   ├── P_gint.txt
│   │   │   │   ├── P_hmc.txt
│   │   │   │   ├── P_tcgaGeneExpr.txt
│   │   │   │   ├── X_UniProtVariants.txt
│   │   │   │   ├── X_gint.txt
│   │   │   │   ├── X_hmc.txt
│   │   │   │   └── X_tcgaGeneExpr.txt
│   │   │   ├── dws
│   │   │   │   ├── G_DNase_D.txt
│   │   │   │   ├── G_RecomAvg_D.txt
│   │   │   │   ├── G_Reps_D.txt
│   │   │   │   ├── G_cpg_D.txt
│   │   │   │   ├── G_jTF_D.txt
│   │   │   │   ├── H_DNase_D.txt
│   │   │   │   ├── H_RecomAvg_D.txt
│   │   │   │   ├── H_Reps_D.txt
│   │   │   │   ├── H_cpg_D.txt
│   │   │   │   ├── H_jTF_D.txt
│   │   │   │   ├── M_DNase_D.txt
│   │   │   │   ├── M_RecomAvg_D.txt
│   │   │   │   ├── M_Reps_D.txt
│   │   │   │   ├── M_cpg_D.txt
│   │   │   │   ├── M_jTF_D.txt
│   │   │   │   ├── P_DNase_D.txt
│   │   │   │   ├── P_RecomAvg_D.txt
│   │   │   │   ├── P_Reps_D.txt
│   │   │   │   ├── P_cpg_D.txt
│   │   │   │   ├── P_jTF_D.txt
│   │   │   │   ├── dws_X_DNase_D.count.tsv
│   │   │   │   ├── dws_X_RecomAvg_D.count.tsv
│   │   │   │   ├── dws_X_Reps_U.count.tsv
│   │   │   │   ├── dws_X_cpg_D.count.tsv
│   │   │   │   └── dws_X_jTF_D.count.tsv
│   │   │   ├── refseq.txt
│   │   │   └── ups
│   │   │       ├── G_DNase_U.txt
│   │   │       ├── G_RecomAvg_U.txt
│   │   │       ├── G_Reps_U.txt
│   │   │       ├── G_cpg_U.txt
│   │   │       ├── G_jTF_U.txt
│   │   │       ├── H_DNase_U.txt
│   │   │       ├── H_RecomAvg_U.txt
│   │   │       ├── H_Reps_U.txt
│   │   │       ├── H_cpg_U.txt
│   │   │       ├── H_jTF_U.txt
│   │   │       ├── M_DNase_U.txt
│   │   │       ├── M_RecomAvg_U.txt
│   │   │       ├── M_Reps_U.txt
│   │   │       ├── M_cpg_U.txt
│   │   │       ├── M_jTF_U.txt
│   │   │       ├── P_DNase_U.txt
│   │   │       ├── P_RecomAvg_U.txt
│   │   │       ├── P_Reps_U.txt
│   │   │       ├── P_cpg_U.txt
│   │   │       ├── P_jTF_U.txt
│   │   │       ├── ups_X_DNase_U.count.tsv
│   │   │       ├── ups_X_RecomAvg_U.count.tsv
│   │   │       ├── ups_X_Reps_U.count.tsv
│   │   │       ├── ups_X_cpg_U.count.tsv
│   │   │       └── ups_X_jTF_U.count.tsv
│   │   └── glist
│   │       ├── ALL.tsv
│   │       ├── gene_G_list.txt
│   │       ├── gene_H_list.txt
│   │       ├── gene_M_list.txt
│   │       ├── gene_P_list.txt
│   │       └── gene_X_list.txt
│   ├── outputs_files_processing
│   │   ├── coding_G_UniProtVariants.count.tsv
│   │   ├── coding_G_gint.count.tsv
│   │   ├── coding_G_hmc.count.tsv
│   │   ├── coding_G_tcgaGeneExpr.count.tsv
│   │   ├── coding_H_UniProtVariants.count.tsv
│   │   ├── coding_H_gint.count.tsv
│   │   ├── coding_H_hmc.count.tsv
│   │   ├── coding_H_tcgaGeneExpr.count.tsv
│   │   ├── coding_M_UniProtVariants.count.tsv
│   │   ├── coding_M_gint.count.tsv
│   │   ├── coding_M_hmc.count.tsv
│   │   ├── coding_M_tcgaGeneExpr.count.tsv
│   │   ├── coding_P_UniProtVariants.count.tsv
│   │   ├── coding_P_gint.count.tsv
│   │   ├── coding_P_hmc.count.tsv
│   │   ├── coding_P_tcgaGeneExpr.count.tsv
│   │   ├── coding_X_UniProtVariants.count.tsv
│   │   ├── coding_X_gint.count.tsv
│   │   ├── coding_X_hmc.count.tsv
│   │   ├── coding_X_tcgaGeneExpr.count.tsv
│   │   ├── dws_G_DNase_D.count.tsv
│   │   ├── dws_G_RecomAvg_D.count.tsv
│   │   ├── dws_G_Reps_D.count.tsv
│   │   ├── dws_G_cpg_D.count.tsv
│   │   ├── dws_G_jTF_D.count.tsv
│   │   ├── dws_H_DNase_D.count.tsv
│   │   ├── dws_H_RecomAvg_D.count.tsv
│   │   ├── dws_H_Reps_D.count.tsv
│   │   ├── dws_H_cpg_D.count.tsv
│   │   ├── dws_H_jTF_D.count.tsv
│   │   ├── dws_M_DNase_D.count.tsv
│   │   ├── dws_M_RecomAvg_D.count.tsv
│   │   ├── dws_M_Reps_D.count.tsv
│   │   ├── dws_M_cpg_D.count.tsv
│   │   ├── dws_M_jTF_D.count.tsv
│   │   ├── dws_P_DNase_D.count.tsv
│   │   ├── dws_P_RecomAvg_D.count.tsv
│   │   ├── dws_P_Reps_D.count.tsv
│   │   ├── dws_P_cpg_D.count.tsv
│   │   ├── dws_P_jTF_D.count.tsv
│   │   ├── dws_X_DNase_D.count.tsv
│   │   ├── dws_X_RecomAvg_D.count.tsv
│   │   ├── dws_X_Reps_U.count.tsv
│   │   ├── dws_X_cpg_D.count.tsv
│   │   ├── dws_X_jTF_D.count.tsv
│   │   ├── gene_G_list.info.tsv
│   │   ├── gene_H_list.info.tsv
│   │   ├── gene_M_list.info.tsv
│   │   ├── gene_P_list.info.tsv
│   │   ├── gene_X_list.info.tsv
│   │   ├── ups_G_DNase_U.count.tsv
│   │   ├── ups_G_RecomAvg_U.count.tsv
│   │   ├── ups_G_Reps_U.count.tsv
│   │   ├── ups_G_cpg_U.count.tsv
│   │   ├── ups_G_jTF_U.count.tsv
│   │   ├── ups_H_DNase_U.count.tsv
│   │   ├── ups_H_RecomAvg_U.count.tsv
│   │   ├── ups_H_Reps_U.count.tsv
│   │   ├── ups_H_cpg_U.count.tsv
│   │   ├── ups_H_jTF_U.count.tsv
│   │   ├── ups_M_DNase_U.count.tsv
│   │   ├── ups_M_RecomAvg_U.count.tsv
│   │   ├── ups_M_Reps_U.count.tsv
│   │   ├── ups_M_cpg_U.count.tsv
│   │   ├── ups_M_jTF_U.count.tsv
│   │   ├── ups_P_DNase_U.count.tsv
│   │   ├── ups_P_RecomAvg_U.count.tsv
│   │   ├── ups_P_Reps_U.count.tsv
│   │   ├── ups_P_cpg_U.count.tsv
│   │   ├── ups_P_jTF_U.count.tsv
│   │   ├── ups_X_DNase_U.count.tsv
│   │   ├── ups_X_RecomAvg_U.count.tsv
│   │   ├── ups_X_Reps_U.count.tsv
│   │   ├── ups_X_cpg_U.count.tsv
│   │   └── ups_X_jTF_U.count.tsv
│   └── outputs_matrix2join
│       ├── G_joindata.tsv
│       ├── H_joindata.tsv
│       ├── M_joindata.tsv
│       ├── P_joindata.tsv
│       └── X_joindata.tsv
├── 02_ML_Analysis
│   ├── data_matrix.csv
│   ├── figures
│   │   ├── Figure1A_biological_groups_distribution.png
│   │   ├── Figure1B_correlation_heatmap_full.png
│   │   ├── Figure2A_rf_feature_importance.png
│   │   ├── Figure2B_oncotype_classification_importance.png
│   │   ├── Figure3A_expression_feature_importance.png
│   │   ├── Figure3B_expression_real_vs_predicted_log.png
│   │   ├── Figure4B_pleiotropy_feature_importance.png
│   │   ├── Figure6_shared_genes_correlation_heatmap.png
│   │   ├── Figure7A_pleiotropy_probability_distribution.png
│   │   ├── Figure7B_top_pleiotropic_candidates.png
│   │   ├── Supplementary_Figure01_histograms_genomic_features.png
│   │   ├── Supplementary_Figure2A_uniprot_variants_coefficients.png
│   │   └── Supplementary_Figure2B_uniprot_real_vs_predicted.png
│   └── mlcode.py
├── README.md
├── requirements.txt
└── .gitignore
```

### Requirements
```bash
pip install -r requirements.txt
```

### How to Run the Pipeline
Important: Large raw data, intermediate outputs, and data_matrix.csv are excluded via .gitignore for a clean, lightweight repository.

Data Retrieval & Feature Extraction
```bash
cd 01_Data_Retrieval
python3 01_ucscDB_files_processing.py 
```
Follow the interactive prompts. Place gene lists, refseq.txt, and cancerGeneList_OncoKB.tsv in the correct data/ subfolders. You will also manually download annotation tracks from the UCSC Genome Browser (Data Integrator tool) as instructed by the script.

Matrix Construction
```bash
python3 02_sample_counts2matrix.py
```

Final Data Matrix
Combine the joined outputs (from outputs_matrix2join/) into data_matrix.csv and move it to 02_ML_Analysis/.

Machine Learning Analysis & Figures
```bash
cd ../02_ML_Analysis
python3 mlcode.py 
```
This loads the matrix, runs all models, and automatically saves all figures to the figures/ folder.

A supplementary multi-model comparison (Random Forest, Gradient Boosting, XGBoost, LightGBM, Elastic Net, and MLP) that uses the same data_matrix.csv and evaluation protocol is available in 02_ML_Analysis/
```bash
multi_model_comparison.py
```


Detailed methods and feature descriptions are in the manuscript (Sections “Data Acquisition and Global Matrix Construction” and “Machine Learning Based Data Analysis”).

### Data Sources

Cancer genes: cBioPortal + OncoKB
Housekeeping genes: MSigDB
X list: MalaCards (April 2026 version)
Genomic annotations: UCSC Genome Browser (hg38) – RefSeq, RepeatMasker, DNase, JASPAR TFBS, etc.
Additional: UniProt variants, TCGA expression

### Citation
If you use this pipeline or code, please cite:
Tobar-Tosse F, Mosquera AJ, Correa Martínez V, et al. (2026). A Classroom-Driven machine learning pipeline uncovers convergent noncoding signatures across histologically discordant cancers. Manuscript in preparation / under review.

### License
This project is licensed under the MIT License — see the LICENSE file for details.

### Contact / Corresponding Author
Fabian Tobar-Tosse
ftobar@javerianacali.edu.co
Department of Basic Health Sciences, Pontificia Universidad Javeriana, Cali – Colombia
