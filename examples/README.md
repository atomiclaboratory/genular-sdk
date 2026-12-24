# Genular Bioinformatics Recipes (Python & R)

Five self-contained, end-to-end workflows in both **Python** and **R** built around the core purpose of the **Cell Significance Index (CSI)**: quantifying calibrated, multi-cohort replicated, context-aware gene-to-cell significance across human organs and diseases.

## Prerequisites

Register for a free academic API key (instant activation for verified academic emails and ORCID) at <https://genular.atomic-lab.org/register>, then export it:

```bash
export GENULAR_API_KEY="your_api_key_here"
```

## Recipes

| # | Workflow | Core Scientific Question Answered by CSI | Python | R |
| :---: | :--- | :--- | :--- | :--- |
| **01** | **Gene-to-Cell Significance Mapping (`primary` / `sibling` / `lineage`)** | Separates calibrated biological significance from raw expression abundance on `CD8A`, `FOXP3`, and `MS4A1`, attaches immutable release provenance, and plots Class A/B replicated markers for `CL0000625`. | [`01_csi_baselines_and_marker_discovery.py`](01_csi_baselines_and_marker_discovery.py) | [`01_csi_baselines_and_marker_discovery.R`](01_csi_baselines_and_marker_discovery.R) |
| **02** | **Calibrating Local Single-Cell Discoveries & Cohort ΔCSI Shift** | Plugs into real 10x PBMC 3k (`Scanpy`) and `Seurat v5` (`pbmc_small`) with zero-dependency fallback: separates replicated anchors from ribosomal, ambient RNA, and stress DE artifacts, maps Cell Ontology references, and quantifies 26-donor COVID-19 `+ΔCSI` disease programs. | [`02_scanpy_seurat_csi_audit_and_annotation.py`](02_scanpy_seurat_csi_audit_and_annotation.py) | [`02_scanpy_seurat_csi_audit_and_annotation.R`](02_scanpy_seurat_csi_audit_and_annotation.R) |
| **03** | **Whole-Body Parenchymal Target Safety & Rescue Logic Gates** | Quantifies healthy solid-organ off-tumor liability across 12 human organ systems (`MS4A1` safe control vs. `MSLN` rescued by `MSLN AND ITGB6` vs. `ERBB2` healthy airway secretory drilldown), with surface-marker panel synthesis. | [`03_cart_target_safety_and_logic_gates.py`](03_cart_target_safety_and_logic_gates.py) | [`03_cart_target_safety_and_logic_gates.R`](03_cart_target_safety_and_logic_gates.R) |
| **04** | **Same-Organ Disease-to-Health State Restoration & Pharmacology** | Contrasts matched adult cell states strictly inside the same organ (Ulcerative Colitis in Colon; Pulmonary Fibrosis in Lung) to rank directional clinical drugs, compare 12-organ Hill therapeutic windows (`FIBOFLAPON`, `CANAKINUMAB`, `BASILIXIMAB`), and inspect `IL1B` modality routing. | [`04_disease_state_restoration_drug_repurposing.py`](04_disease_state_restoration_drug_repurposing.py) | [`04_disease_state_restoration_drug_repurposing.R`](04_disease_state_restoration_drug_repurposing.R) |
| **05** | **Cross-Organ Cellular Plasticity, Contextual PPIs & CSI Signatures** | Maps tissue-imprinted macrophage (`CL0000235`) specialization across Lung, Ileum, Liver, and Kidney; builds CSI-weighted contextual STRING PPI networks (`NetworkX` / `igraph`); exports Class A/B `.gmt` sets for `gseapy`/`fgsea`; and verifies CSI bulk deconvolution. | [`05_cell_plasticity_gsea_deconvolution_networks.py`](05_cell_plasticity_gsea_deconvolution_networks.py) | [`05_cell_plasticity_gsea_deconvolution_networks.R`](05_cell_plasticity_gsea_deconvolution_networks.R) |

## Running All Recipes

```bash
# Python (install optional plotting & graph extras for figures + NetworkX)
pip install "./python[sc,graph]"
python examples/01_csi_baselines_and_marker_discovery.py
python examples/02_scanpy_seurat_csi_audit_and_annotation.py
python examples/03_cart_target_safety_and_logic_gates.py
python examples/04_disease_state_restoration_drug_repurposing.py
python examples/05_cell_plasticity_gsea_deconvolution_networks.py

# R (install ggplot2 and igraph for figures + network graphs)
Rscript examples/01_csi_baselines_and_marker_discovery.R
Rscript examples/02_scanpy_seurat_csi_audit_and_annotation.R
Rscript examples/03_cart_target_safety_and_logic_gates.R
Rscript examples/04_disease_state_restoration_drug_repurposing.R
Rscript examples/05_cell_plasticity_gsea_deconvolution_networks.R
```

Generated figures and `.gmt` signature files are written to `./output/`.
