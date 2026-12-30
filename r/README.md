# `genular` R SDK (v2.3.0)

Programmatic R interface to the **Genular Human Single-Cell Atlas powered by the Cell Significance Index (CSI)**, **Target Search**, **Disease-to-Health State Restoration**, **Expression Explorer**, **Tissue Atlas**, **Cross-Axis Discovery Atlases**, **Proteome x CSI Atlas**, **Cohort Analysis**, and **Multi-Omic Clinical Knowledgebase**, with native **`Seurat`** and **`SingleCellExperiment`** bridges.

The **Cell Significance Index (CSI)** provides a calibrated, multi-cohort replicated, context-aware coordinate system of human cellular identity and perturbation, enabling causal gene-to-cell mapping, cross-organ cellular plasticity and disease rewiring (ΔCSI), whole-body parenchymal target de-risking, same-organ State Restoration, and statistical calibration of local `Seurat` / `SingleCellExperiment` discoveries against replicated human baselines.

- **Platform:** <https://genular.atomic-lab.org>
- **API Documentation:** <https://genular.atomic-lab.org/api-docs/>
- **Source Repository:** <https://github.com/atomiclaboratory/genular-sdk>
- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)

---

## Installation

```r
remotes::install_github("atomiclaboratory/genular-sdk", subdir = "r", ref = "master")
```

---

## Authentication (`GENULAR_API_KEY`)

Register at <https://genular.atomic-lab.org/register?src=r-sdk> to obtain a personal API key, then set `GENULAR_API_KEY` in `~/.Renviron` or authenticate in R:

```r
library(genular)

genular_auth(api_key = Sys.getenv("GENULAR_API_KEY"))
genular_whoami()
genular_release()
```

Local RDS disk caches are partitioned by release digest and authentication scope so anonymous preview responses never collide with authenticated API-key results.

---

## 3-Line Shareable Cohort Audit Report (Seurat & SCE)

```r
library(genular)
markers <- Seurat::FindAllMarkers(seurat_obj, only.pos = TRUE)  # or pass `seurat_obj` directly
report <- genular::audit(markers, title = "COVID-19 PBMC Cohort", password = "optional")
report$url              # -> https://genular.atomic-lab.org/audit/aud_...
report$cohort_specific  # Cohort-specific (+Delta-CSI) candidates
report$replicated       # Replicated canonical anchors
report$artifacts        # Flagged ribosomal, mitochondrial & ambient RNA confounders
```

## Quickstart Across Key Bioinformatics Workflows

```r
# 1. Gene -> Cell CSI associations, target modality, multi-omic profile & archival lookup
cd8a <- get_gene_associations("CD8A", context = "overall", limit = 25)
genular_provenance(cd8a)
egfr_mod <- get_gene_modality("EGFR")
tp53_clinical <- get_gene_multiomic("TP53")
archival_rows <- lookup_archival_csi("CD8A", cell_id = "CL0000907", limit = 10)

# 2. Cell -> Evidence-tiered markers, ontology hierarchy, GMT export & plasticity
tcm_markers <- get_cell_markers("CL0000907", limit = 25)
hierarchy <- get_cell_hierarchy_map()
gmt_sets <- as_gmt(c("CL0000907", "CL0000236", "CL0000815"), top_n = 50)
plasticity <- analyze_cell_plasticity(
  "CL0000907",
  contexts = c("UBERON0000178|PATO0000461", "UBERON0000178|MONDO0100096")
)

# 3. State Restoration, Drug Safety & 12-Organ Dose Simulation
ecosystems <- list_restoration_ecosystems(search = "influenza")
plan <- compute_state_restoration("MONDO0005812", tissue_id = "UBERON0000178", max_drugs = 10)
imatinib <- get_drug_profile("CHEMBL941")
sim <- simulate_drug_dose("CHEMBL941", pC = 6.5)

# 4. Expression Explorer (Hybrid Atlas + Single-Study Dotplot & Organ Profile)
dot_tbl <- query_expression_dotplot(
  c("CD3D", "CD8A", "MS4A1", "NKG7"),
  tissue = "UBERON0000178",
  max_cell_types = 15
)
cd8a_organs <- get_expression_dot_profile("CD8A", "CL0000907")

# 5. Target Search (CAR-T Logic Gates, Single-Cell Verification & Whole-Body Safety Audit)
cart_gate <- design_therapeutic_gate(
  cell_id = "CL0000236",
  context = "UBERON0000178|PATO0000461"
)
sc_ver <- verify_cell_address_single_cell(c("CD8A", "CD3D"), gate_type = "AND", cell_id = "CL0000907")
her2_audit <- audit_gene_safety("ERBB2")

# 6. Tissues, Diseases, Pathways & Cross-Axis Discovery Atlases
lung_vs_blood <- compare_tissues("UBERON0002048", "UBERON0000178", limit = 25)
lung_covid <- get_tissue_disease_rewiring("UBERON0002048", "MONDO0100096")
pw_rewiring <- get_pathway_disease_rewiring("R-HSA-168256", "MONDO0100096")
macro_plasticity <- get_cell_organ_plasticity("CL0000235")
covid_convergence <- get_disease_convergence("MONDO0100096")

# 7. Proteome x CSI Sequence, Peptide Mapping, Table Annotation & Domain Enrichment
egfr_prot <- get_proteome_gene("EGFR")
pep_origin <- map_proteome_peptides(c("MELAALCRWGLLLALLPPGA"), as_tibble = TRUE)
prot_res <- annotate_proteomics_table(df_diann, id_col = "Protein.Group", value_col = "log2FC")
kinase_domains <- get_proteome_domains(query = "kinase", limit = 20)

# 8. Multi-Omic Bottleneck Tools: ID Harmonization, Triage, Locus, HPO, Panel & Tri-Modal
harm <- harmonize_gene_ids(c("ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "MGI:95410"))
triage <- triage_genes(c("ERBB2", "MS4A1", "CD8A", "TP53", "BTK"), ranking_mode = "therapeutic_target")
locus <- locus_to_cells("chr17:39500000-40000000", protein_coding_only = TRUE)
hpo <- phenotype_to_cells(c("HP:0002721", "HP:0001875"))
panel <- translate_marker_panel(c("CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR"))
trimodal <- verify_trimodal_genes(c("CD8A", "MS4A1", "ERBB2"))

# 9. Native Seurat & SingleCellExperiment Bridges
seurat_obj <- harmonize_seurat_genes(seurat_obj, drop_unmapped = TRUE)
seurat_obj <- annotate_seurat_clusters(seurat_obj, top_n = 25)
sce_obj <- annotate_sce_clusters(sce_obj, cluster_col = "label", top_n = 25)
```

## Authors & License

Developed at **aTomic Laboratory** (<https://atomic-lab.org>) by **Ivan Tomic** (`ivan@atomic-lab.org`) and **Adriana Tomic** (`adriana@atomic-lab.org`). Licensed under the MIT License.
