# Codependencies_CDK_Cyclin

<p align="center">
  <b>A reference map of CDK–cyclin dependencies across human cancers</b><br>
  <i>Cell Reports 45(12), 118458 (2026)</i>
</p>

<p align="center">
  <a href="https://doi.org/10.1016/j.celrep.2026.118458"><img src="https://img.shields.io/badge/Paper-Cell%20Reports-0b5394?style=for-the-badge" alt="Paper"></a>
  <a href="https://doi.org/10.1016/j.celrep.2026.118458"><img src="https://img.shields.io/badge/DOI-10.1016%2Fj.celrep.2026.118458-blue?style=for-the-badge" alt="DOI"></a>
  <a href="https://malumbreslab.org/cdk-cyclin-classifier/"><img src="https://img.shields.io/badge/Web%20app-CDK--cyclin%20classifier-2e7d32?style=for-the-badge" alt="Web classifier"></a>
  <a href="https://depmap.org/portal/"><img src="https://img.shields.io/badge/Data-DepMap%2025Q3-6a1b9a?style=for-the-badge" alt="DepMap"></a>
</p>

---

## Overview

This repository contains the analysis code used in **"A reference map of CDK–cyclin dependencies across human cancers"**, published open access in *Cell Reports* ([doi:10.1016/j.celrep.2026.118458](https://doi.org/10.1016/j.celrep.2026.118458)).

This atlas provides a resource to stratify CDK–cyclin vulnerabilities and nominate context-specific therapeutic strategies in human cancer.

- 📄 **Full text (Cell Press):** [cell.com/cell-reports/fulltext/S2211-1247(26)01537-8](https://www.cell.com/cell-reports/fulltext/S2211-1247(26)01537-8)
- 📄 **ScienceDirect:** [S2211124726015378](https://www.sciencedirect.com/science/article/pii/S2211124726015378)
- 🗓️ Received April 7, 2026 · Revised October 26, 2026 · Accepted November 23, 2026 · Published online December 7, 2026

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
| TCGA | The Cancer Genome Atlas Program |  [GDC portal](https://portal.gdc.cancer.gov) |
| Palbociclib-resistant ER+ breast cancer cells, RNA-seq | Lypova et al. | GEO: [GSE130437](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE130437) |
| Palbociclib-resistant HR+ breast cancer models, RNA-seq | Navarro-Yepes et al. | GEO: [GSE222367](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE222367) |
| CDK4/6i-resistant ER+ breast cancer cells, RNA-seq | De Angelis et al. | GEO: [GSE150997](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE150997) |
| HR+/HER2− metastatic breast cancer under CDK4/6i, scRNA-seq | Luo et al. | GEO: [GSE262288](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE262288) |

All data needed to evaluate the conclusions in the paper are present in the [paper](https://doi.org/10.1016/j.celrep.2026.118458) and/or its Supplemental Information.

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

> Sánchez-Belmonte A, Malumbres M. A reference map of CDK–cyclin dependencies across human cancers. *Cell Reports* **45**(12), 118458 (2026). https://doi.org/10.1016/j.celrep.2026.118458

```bibtex
@article{SanchezBelmonte2026,
  title   = {A reference map of CDK--cyclin dependencies across human cancers},
  author  = {S{\'a}nchez-Belmonte, Agust{\'i}n and Malumbres, Marcos},
  journal = {Cell Reports},
  volume  = {45},
  number  = {12},
  pages   = {118458},
  year    = {2026},
  doi     = {10.1016/j.celrep.2026.118458},
  url     = {https://doi.org/10.1016/j.celrep.2026.118458}
}
```

## License

The article is published open access under a [Creative Commons Attribution–NonCommercial (CC BY-NC 4.0)](http://creativecommons.org/licenses/by-nc/4.0/) license. <!-- Add the license for this code repository if different -->

## Authors

- **Agustín Sánchez-Belmonte**
- **Alexis P. Pérez**
- **Marcos Malumbres**

## Contact

For questions about the code or the web classifier, please open an [issue](../../issues) or contact `EMAIL`.
