# TNBC_Endothelial_Heterogeneity

Code for the publication:  
**“Distinct Endothelial Phenotypes Associate with Macrophage Heterogeneity in Triple-Negative Breast Cancer”**  
Luis Becerra Domínguez et al., 2025.

This repository contains analysis scripts used to process and visualize single-cell RNA sequencing data from murine TNBC models and publicly available human TNBC datasets. The analyses explore how immune microenvironment differences, particularly macrophage enrichment, correspond to endothelial phenotypic diversity in TNBC.

---

### 📂 Repository Contents

| File | Description |
|------|-------------|
| `mouse_pymt_endothelial_TNBC.R` | Processing and analysis of endothelial cells from murine TNBC scRNA-seq, including clustering, differential expression, gene set analysis, and visualization. |
| `human_endothelial_TNBC.R` | Processing and analysis of human TNBC endothelial cells from publicly available datasets (Xu et al. 2024), including subsetting, QC, clustering, and transcriptomic comparison with murine models. |

---

### 🧬 **Data Sources**

- **Mouse scRNA-seq:** Raw count matrices are deposited at GEO under accession **GEO:XXXXXX** (to be updated upon acceptance).
- **Human TNBC scRNA-seq:** Publicly available data as described in **Xu et al. (2024)**.  
  Data acquisition details are included in the Methods section of the manuscript.

---

### 🔧 **Requirements**

This analysis was performed in **R (v ≥ 4.2)** using:

- Seurat (v5)  — *RRID:SCR_016341*

To install Seurat:

```r
install.packages("Seurat")
