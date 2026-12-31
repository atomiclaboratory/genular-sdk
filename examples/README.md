# Genular Bioinformatics Recipes (Python & R)

Twelve self-contained, end-to-end workflows in both **Python** and **R** built around the **Cell Significance Index (CSI)** and Genular's integrated multi-omic knowledgebase: quantifying calibrated, multi-cohort replicated, context-aware gene-to-cell significance across human organs and diseases, and resolving everyday single-cell, proteomics, clinical genetics, and wet-lab panel bottlenecks.

## Prerequisites

Register for a free academic API key (instant activation for verified academic emails and ORCID) at <https://genular.atomic-lab.org/register?src=github-sdk>, then export it:

```bash
export GENULAR_API_KEY="your_api_key_here"
```

## Recipes

| # | Workflow | Core Scientific Question Answered | Python | R |
| :---: | :--- | :--- | :--- | :--- |
| **01** | **Gene-to-Cell Significance Mapping (`primary` / `sibling` / `lineage`)** | Separates calibrated biological significance from raw expression abundance on `CD8A`, `FOXP3`, and `MS4A1`, attaches immutable release provenance, and plots Class A/B replicated markers for `CL0000625`. | [`01_csi_baselines_and_marker_discovery.py`](01_csi_baselines_and_marker_discovery.py) | [`01_csi_baselines_and_marker_discovery.R`](01_csi_baselines_and_marker_discovery.R) |
| **02** | **Calibrating Local Single-Cell Discoveries & Cohort ΔCSI Shift** | Plugs into real 10x PBMC 3k (`Scanpy`) and `Seurat v5` (`pbmc_small`) with zero-dependency fallback: separates replicated anchors from ribosomal, ambient RNA, and stress DE artifacts, maps Cell Ontology references, and quantifies 26-donor COVID-19 `+ΔCSI` disease programs. | [`02_scanpy_seurat_csi_audit_and_annotation.py`](02_scanpy_seurat_csi_audit_and_annotation.py) | [`02_scanpy_seurat_csi_audit_and_annotation.R`](02_scanpy_seurat_csi_audit_and_annotation.R) |
| **03** | **Whole-Body Parenchymal Target Safety & Rescue Logic Gates** | Quantifies healthy solid-organ off-tumor liability across 12 human organ systems (`MS4A1` safe control vs. `MSLN` rescued by `MSLN AND ITGB6` vs. `ERBB2` healthy airway secretory drilldown), with surface-marker panel synthesis. | [`03_cart_target_safety_and_logic_gates.py`](03_cart_target_safety_and_logic_gates.py) | [`03_cart_target_safety_and_logic_gates.R`](03_cart_target_safety_and_logic_gates.R) |
| **04** | **Same-Organ Disease-to-Health State Restoration & Pharmacology** | Contrasts matched adult cell states strictly inside the same organ (Ulcerative Colitis in Colon; Pulmonary Fibrosis in Lung) to rank directional clinical drugs, compare 12-organ Hill therapeutic windows (`FIBOFLAPON`, `CANAKINUMAB`, `BASILIXIMAB`), and inspect `IL1B` modality routing. | [`04_disease_state_restoration_drug_repurposing.py`](04_disease_state_restoration_drug_repurposing.py) | [`04_disease_state_restoration_drug_repurposing.R`](04_disease_state_restoration_drug_repurposing.R) |
| **05** | **Cross-Organ Cellular Plasticity, Contextual PPIs & CSI Signatures** | Maps tissue-imprinted macrophage (`CL0000235`) specialization across Lung, Ileum, Liver, and Kidney; builds CSI-weighted contextual STRING PPI networks (`NetworkX` / `igraph`); exports Class A/B `.gmt` sets for `gseapy`/`fgsea`; and verifies CSI bulk deconvolution. | [`05_cell_plasticity_gsea_deconvolution_networks.py`](05_cell_plasticity_gsea_deconvolution_networks.py) | [`05_cell_plasticity_gsea_deconvolution_networks.R`](05_cell_plasticity_gsea_deconvolution_networks.R) |
| **06** | **Messy-ID Harmonization & AnnData / Seurat Bridge** | Batch-resolves versioned Ensembl IDs, obsolete HGNC symbols (`C10orf54`, `MARCH1`), CD/protein aliases (`CD20`, `HER2`), UniProt FASTA/isoform tokens, MANE RefSeq, mouse `MGI:` orthologs, and Excel date-mangled symbols (`1-Mar`, `2-Sep`), then harmonizes sparse `AnnData` / `Seurat` matrices cleanly. | [`06_messy_id_harmonization_and_singlecell_bridge.py`](06_messy_id_harmonization_and_singlecell_bridge.py) | [`06_messy_id_harmonization_and_singlecell_bridge.R`](06_messy_id_harmonization_and_singlecell_bridge.R) |
| **07** | **Multi-Omic Hit-List Triage & Prioritization Matrix** | Enriches a 25-gene GWAS/CRISPR screen hit list in one fast call joining peak CSI cell states, 12-organ vital-organ safety, clinical drugs, ClinGen dosage/validity, ClinVar pathogenic burden, and rodent orthologs across `therapeutic_target` vs. `clinical_genetics` modes. | [`07_multiomic_hit_list_triage.py`](07_multiomic_hit_list_triage.py) | [`07_multiomic_hit_list_triage.R`](07_multiomic_hit_list_triage.R) |
| **08** | **Proteomics & Plasma Secretome -> Single-Cell Origin Bridge** | Splits DIA-NN / MaxQuant UniProt protein groups with `log2FC`, annotates signal peptides, TM helices, soluble-sink risks, and peak CSI cell states, and runs exact hypergeometric BH FDR cellular-origin enrichment across all 19,290 human proteins. | [`08_proteomics_secretome_cell_origin.py`](08_proteomics_secretome_cell_origin.py) | [`08_proteomics_secretome_cell_origin.R`](08_proteomics_secretome_cell_origin.R) |
| **09** | **GRCh38 Genomic Locus & HPO Phenotypes -> Causal Cell Types** | Maps the `chr17:39500000-40000000` (`17q12-q21.1`) ERBB2/asthma locus and primary immunodeficiency + neutropenia HPO terms (`HP:0002721`, `HP:0001875`) to overlapping/disease genes and FDR-ranked converging human cell states. | [`09_genomic_locus_and_hpo_phenotype_to_cells.py`](09_genomic_locus_and_hpo_phenotype_to_cells.py) | [`09_genomic_locus_and_hpo_phenotype_to_cells.R`](09_genomic_locus_and_hpo_phenotype_to_cells.R) |
| **10** | **Tri-Modal Verification (Genular CSI x Esther x Leonore)** | Orthogonally verifies canonical lineage and therapeutic markers across Genular CSI, Esther held-out scRNA & Xenium-377 spatial cohorts, and Leonore 13 live flow cytometry cohorts, plus Cell Profile verification (`CL0000625`). | [`10_trimodal_cross_platform_verification.py`](10_trimodal_cross_platform_verification.py) | [`10_trimodal_cross_platform_verification.R`](10_trimodal_cross_platform_verification.R) |
| **11** | **CITE-seq / Flow Antibody Panel & Mouse Ortholog Audit** | Translates a 14-marker spectral flow / CITE-seq antibody panel to canonical RNA/protein IDs, flags multi-subunit complexes (`CD3`, `CD16`, `HLA-DR`), attaches Leonore cytometry cohort counts, and flags human-specific targets lacking mouse orthologs (`CEACAM8` / `CD66b`). | [`11_citeseq_flow_panel_and_mouse_ortholog_check.py`](11_citeseq_flow_panel_and_mouse_ortholog_check.py) | [`11_citeseq_flow_panel_and_mouse_ortholog_check.R`](11_citeseq_flow_panel_and_mouse_ortholog_check.R) |
| **12** | **Shareable Cohort Audit Report (Scanpy / Seurat -> Web + PDF)** | Audits a Scanpy `rank_genes_groups` or Seurat `FindAllMarkers` marker table in one call, separating replicated canonical anchors, cohort-specific (`+ΔCSI`) programs, and technical/ambient artifacts into a shareable, optionally password-protected web and printable PDF report on `genular.atomic-lab.org`. | [`12_shareable_cohort_audit_report.py`](12_shareable_cohort_audit_report.py) | [`12_shareable_cohort_audit_report.R`](12_shareable_cohort_audit_report.R) |

## Running All Recipes

```bash
# Python (install optional plotting & graph extras for figures + NetworkX)
pip install "./python[sc,graph]"
for f in examples/0[1-9]_*.py examples/1[0-2]_*.py; do python "$f"; done

# R (install ggplot2 and igraph for figures + network graphs)
for f in examples/0[1-9]_*.R examples/1[0-2]_*.R; do Rscript "$f"; done
```

Generated figures and `.gmt` signature files are written to `./output/`.
