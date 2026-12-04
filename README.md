# Codependencies_CDK_Cyclin

<p align="center">
  <b>A reference map of CDK–cyclin dependencies across human cancers</b><br>
  <i>Cell Reports (2026)</i>
</p>

<p align="center">
  <a href="LINK_TO_PAPER"><img src="https://img.shields.io/badge/Paper-Cell%20Reports-0b5394?style=for-the-badge" alt="Paper"></a>
  <a href="https://malumbreslab.org/cdk-cyclin-classifier/"><img src="https://img.shields.io/badge/Web%20app-CDK--cyclin%20classifier-2e7d32?style=for-the-badge" alt="Web classifier"></a>
  <a href="https://depmap.org/portal/"><img src="https://img.shields.io/badge/Data-DepMap%2025Q3-6a1b9a?style=for-the-badge" alt="DepMap"></a>
  <img src="https://img.shields.io/badge/R-%E2%89%A5%204.x-276DC3?style=for-the-badge&logo=r&logoColor=white" alt="R">
  <img src="https://img.shields.io/badge/Python-3.x-3776AB?style=for-the-badge&logo=python&logoColor=white" alt="Python">
</p>

---

## Overview

This repository contains the analysis code used in **"A reference map of CDK–cyclin dependencies across human cancers"**, published in *Cell Reports*.

This atlas provides a resource to stratify CDK–cyclin vulnerabilities and nominate context-specific therapeutic strategies in human cancer.

<!-- Optional: add a graphical abstract or summary figure -->
<!-- <p align="center"><img src="figures/graphical_abstract.png" width="700"></p> -->

## 🌐 CDK–cyclin dependency classifier (web app)

We provide an interactive web application to classify new samples according to their CDK–cyclin dependency profile using the expression-based classifier described in the paper.

<p align="center">
  <a href="https://malumbreslab.org/cdk-cyclin-classifier/"><b>➡️ Open the CDK–cyclin dependency classifier</b></a>
</p>

**What it does**

- **Input:** a gene expression matrix (e.g. TPM / log2(TPM+1)), samples in columns and genes in rows.
- **Output:** the predicted CDK–cyclin dependency cluster for each sample, with associated vulnerabilities and candidate CDK inhibitors.

<!-- Optional: screenshot of the app -->
<!-- <p align="center"><img src="figures/web_classifier_screenshot.png" width="700"></p> -->

## Table of contents

- [Overview](#overview)
- [CDK–cyclin dependency classifier (web app)](#-cdkcyclin-dependency-classifier-web-app)
- [Data](#data)
- [Repository structure](#repository-structure)
- [Scripts](#scripts)
- [Requirements](#requirements)
- [Citation](#citation)
- [Authors](#authors)
- [Contact](#contact)

## Data

| Dataset | Source | Identifier / access |
|---|---|---|
| DepMap Public 25Q3 (metadata, transcriptomics, CRISPR gene effect, copy number, mutations) | DepMap Portal (Broad Institute, 2025) | [depmap.org/portal](https://depmap.org/portal/) |
| PRISM Repurposing 19Q4 | DepMap Portal; Corsello et al., 2020 | [depmap.org/portal](https://depmap.org/portal/) |
| TCGA-BRCA | The Cancer Genome Atlas Program | dbGaP: [phs000178](https://www.ncbi.nlm.nih.gov/projects/gap/cgi-bin/study.cgi?study_id=phs000178); [GDC portal](https://portal.gdc.cancer.gov) |
| Palbociclib-resistant ER+ breast cancer cells, RNA-seq | Lypova et al. | GEO: [GSE130437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130437) |
| Palbociclib-resistant HR+ breast cancer models, RNA-seq | Navarro-Yepes et al. | GEO: [GSE222367](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222367) |
| CDK4/6i-resistant ER+ breast cancer cells, RNA-seq | De Angelis et al. | GEO: [GSE150997](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150997) |
| HR+/HER2− metastatic breast cancer under CDK4/6i, scRNA-seq | Luo et al. | GEO: [GSE262288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262288) |

All data needed to evaluate the conclusions in the paper are present in the paper and/or the Supplementary Materials.

## Repository structure

```
Codependencies_CDK_Cyclin/
├── scripts/
│   ├── A_Codependencies_and_clustering.R
│   ├── B_PRISM_screening.R
│   ├── C_Efficacy_and_selectivity.R
│   ├── D_Comparisons.R
│   ├── E_GSEA_analysis_only.ipynb
│   ├── F_TCGA_validation.ipynb
│   ├── G_GSE_validation.ipynb
│   └── H_Extra_analysis.R
└── README.md
```

## Scripts

Scripts are numbered in the order they should be run.

| Step | Script | Language | Description |
|:---:|---|:---:|---|
| **A** | [A_Codependencies_and_clustering.R](/scripts/A_Codependencies_and_clustering.R) | R | Codependency analysis on gene effect data, clustering of cell lines, cluster characterization and extraction of expression markers. |
| **B** | [B_PRISM_screening.R](/scripts/B_PRISM_screening.R) | R | Analysis of CDK inhibitor (CDKi) sensitivity profiles across cell lines. |
| **C** | [C_Efficacy_and_selectivity.R](/scripts/C_Efficacy_and_selectivity.R) | R | Efficacy and selectivity of each gene in each cluster or group of interest, based on previous studies. |
| **D** | [D_Comparisons.R](/scripts/D_Comparisons.R) | R | Comparisons and plots between groups of interest and clusters. |
| **E** | [E_GSEA_analysis_only.ipynb](/scripts/E_GSEA_analysis_only.ipynb) | Python | Functional analysis with GSEApy. |
| **F** | [F_TCGA_validation.ipynb](/scripts/F_TCGA_validation.ipynb) | Python | Validation of pan-cancer cluster markers in TCGA data. |
| **G** | [G_GSE_validation.ipynb](/scripts/G_GSE_validation.ipynb) | Python | Validation of breast cancer cluster markers in published BRCA datasets. |
| **H** | [H_Extra_analysis.R](/scripts/H_Extra_analysis.R) | R | Adjustment of CDK–cyclin codependencies for confounding factors and validation of the expression-based classifier in DepMap. |

## Requirements

**R** (≥ 4.x) — main packages: `tidyverse`, `...` <!-- complete with the packages you use -->

**Python** (≥ 3.x) — main packages: `pandas`, `numpy`, `gseapy`, `...`

```bash
# Clone the repository
git clone https://github.com/USER/Codependencies_CDK_Cyclin.git
cd Codependencies_CDK_Cyclin
```

## Citation

If you use this code, the atlas or the web classifier, please cite:

> Sánchez-Belmonte A, Malumbres M. *A reference map of CDK–cyclin dependencies across human cancers.* Cell Reports (2026). DOI: [XX.XXXX/j.celrep.2026.XXXXXX](LINK_TO_PAPER)

```bibtex
@article{SanchezBelmonte2026,
  title   = {A reference map of CDK--cyclin dependencies across human cancers},
  author  = {S{\'a}nchez-Belmonte, Agust{\'i}n and Malumbres, Marcos},
  journal = {Cell Reports},
  year    = {2026},
  doi     = {XX.XXXX/j.celrep.2026.XXXXXX}
}
```

## Authors

- **Agustín Sánchez-Belmonte**
- **Marcos Malumbres**

## Contact

For questions about the code or the web classifier, please open an [issue](../../issues) or contact `EMAIL`.
