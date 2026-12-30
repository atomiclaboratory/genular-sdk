# `genular` Python SDK & CLI (v2.3.0)

Programmatic Python interface and CLI for the **Genular Human Single-Cell Atlas powered by the Cell Significance Index (CSI)**, **Target Search**, **Disease-to-Health State Restoration**, **Expression Explorer**, **Tissue Atlas**, **Cross-Axis Discovery Atlases**, **Proteome x CSI Atlas**, **Cohort Analysis**, and **Multi-Omic Clinical Knowledgebase**.

The **Cell Significance Index (CSI)** provides a calibrated, multi-cohort replicated, context-aware coordinate system of human cellular identity and perturbation, enabling causal gene-to-cell mapping, cross-organ cellular plasticity and disease rewiring (ΔCSI), whole-body parenchymal target de-risking, same-organ State Restoration, and statistical calibration of local `Scanpy` / `AnnData` discoveries against replicated human baselines.

- **Platform:** <https://genular.atomic-lab.org>
- **API Documentation:** <https://genular.atomic-lab.org/api-docs/>
- **Source Repository:** <https://github.com/atomiclaboratory/genular-sdk>
- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)

---

## Installation

```bash
# Core SDK + CLI from GitHub (pandas, httpx, pydantic, rich, typer)
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"

# With Scanpy / AnnData / Matplotlib / NetworkX single-cell and graph tools
pip install "genular[sc,graph] @ git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"
```

## Authentication (`GENULAR_API_KEY`)

Register at <https://genular.atomic-lab.org/register?src=python-sdk> to obtain a personal API key. Authenticated requests unlock full State Restoration analyses, dose-response and 2-drug safety simulations, cross-organ and pan-disease discovery profiles, tissue/disease/pathway comparators, Expression Explorer paired comparisons, and Cohort Analysis jobs.

```bash
export GENULAR_API_KEY="your_api_key_here"
# Or persist locally (~/.config/genular/credentials.json, chmod 0600):
genular auth login
genular auth status
```

Local disk caches are automatically partitioned by release digest and authentication scope so anonymous preview responses never collide with authenticated API-key results.

---

## 3-Line Shareable Cohort Audit Report (Scanpy & Seurat CSV)

```python
import genular as gn

markers = sc.get.rank_genes_groups_df(adata, group=None)  # or pass `adata` directly
report = gn.audit(markers, title="COVID-19 PBMC Cohort", password="optional")
print(report.url)       # -> https://genular.atomic-lab.org/audit/aud_...
report.cohort_specific  # Cohort-specific (+ΔCSI) candidates
report.replicated       # Replicated canonical anchors
report.artifacts        # Flagged ribosomal, mitochondrial & ambient RNA confounders
```

CLI equivalent:

```bash
genular audit find_all_markers.csv --title "COVID-19 PBMC Cohort" --password "optional"
```

## Quickstart

```python
import genular as gn

# 1. Inspect API key tier and live release provenance
client = gn.GenularClient()  # automatically reads GENULAR_API_KEY
print(client.whoami())
print(client.release_info())

# 2. Gene -> Cell CSI associations, target modality, multi-omic profile & archival lookup
cd8a_cells = client.genes.associations("CD8A", context="overall", limit=25)
egfr_modality = client.genes.modality("EGFR")
tp53_clinical = client.genes.multiomic("TP53")
archival_rows = client.genes.archival_lookup("CD8A", cell_id="CL0000907", limit=10)

# 3. Cell -> Evidence-tiered markers, ontology hierarchy, GMT export & plasticity
tcm_markers = client.cells.markers("CL0000907", context="overall", limit=30)
hierarchy = client.cells.hierarchy_map()
gmt_sets = client.cells.to_gmt(["CL0000907", "CL0000236", "CL0000815"], top_n=50)
plasticity = client.cells.plasticity(
    "CL0000907",
    contexts=["UBERON0000178|PATO0000461", "UBERON0000178|MONDO0100096"],
)

# 4. State Restoration, Drug Profiles & 12-Organ Dose Safety Simulation
ecosystems = client.therapeutics.ecosystems(search="influenza")
plan = client.therapeutics.restore("MONDO0005812", tissue_id="UBERON0000178", max_drugs=10)
imatinib = client.therapeutics.drug_profile("CHEMBL941")
sim = client.therapeutics.simulate_dose("CHEMBL941", pC=6.5)

# 5. Expression Explorer (Hybrid Atlas + Single-Study Dotplot & Organ Breakdown)
dot_df = client.expression.dotplot(
    ["CD3D", "CD8A", "MS4A1", "NKG7"],
    tissue="UBERON0000178",
    max_cell_types=15,
)
cd8a_organs = client.expression.dot_profile("CD8A", "CL0000907")

# 6. Target Search (CAR-T Logic Gates, FACS Panels, Single-Cell Verification & Safety Audit)
cart_gate = client.address.design_therapeutic_gate(
    cell_id="CL0000236",
    context="UBERON0000178|PATO0000461",
)
sc_verify = client.address.verify_single_cell(["CD8A", "CD3D"], gate_type="AND", cell_id="CL0000907")
her2_audit = client.address.audit_gene_safety("ERBB2")

# 7. Tissues, Diseases, Pathways & Cross-Axis Discovery Atlases
lung_vs_blood = client.tissues.compare("UBERON0002048", "UBERON0000178", limit=25)
lung_covid = client.tissues.disease_rewiring("UBERON0002048", "MONDO0100096")
pw_rewiring = client.pathways.disease_rewiring("R-HSA-168256", "MONDO0100096")
macro_plasticity = client.discovery.cell_organ_plasticity("CL0000235")
covid_convergence = client.discovery.disease_convergence("MONDO0100096")

# 8. Proteome x CSI Sequence, Peptide Mapping, Table Annotation & Domain Enrichment
egfr_prot = client.proteome.gene("EGFR")
pep_origin = client.proteome.map_peptides(["MELAALCRWGLLLALLPPGA"], as_dataframe=True)
prot_res = client.proteome.annotate_table(df_diann, id_col="Protein.Group", value_col="log2FC")
kinase_domains = client.proteome.domains(query="kinase", limit=20)

# 9. Multi-Omic Bottleneck Tools: ID Harmonization, Triage, Locus, HPO, Panel & Tri-Modal
harm = client.genes.harmonize(["ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "MGI:95410"])
triage = client.genes.triage(["ERBB2", "MS4A1", "CD8A", "TP53", "BTK"], ranking_mode="therapeutic_target")
locus = client.genes.locus("chr17:39500000-40000000", protein_coding_only=True)
hpo = client.diseases.phenotype_to_cells(["HP:0002721", "HP:0001875"])
panel = client.genes.translate_panel(["CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR"])
trimodal = client.ecosystem.verify_genes(["CD8A", "MS4A1", "ERBB2"])
```

## Scanpy / `AnnData` Integration (`genular.tl` & `genular.pl`)

```python
import scanpy as sc
import genular as gn

# Harmonize messy Ensembl / legacy HGNC / Excel-mangled var_names into unique canonical symbols
adata = gn.tl.harmonize_adata_var(adata, aggregate_duplicates="sum", drop_unmapped=True)

# Annotate Leiden clusters using calibrated CSI profiles and attach release provenance to adata.uns["genular"]
gn.tl.annotate_adata(adata, groupby="leiden", context="overall", top_n=25)

# Score specific Cell Ontology reference signatures across single cells
gn.tl.score_signatures(adata, cell_ids=["CL0000907", "CL0000236", "CL0000815"])

# Deconvolve sample-level pseudobulks directly from AnnData
deconv_df = gn.tl.deconvolve_pseudobulk(adata, sample_key="donor_id")
```

## Authors & License

Developed at **aTomic Laboratory** (<https://atomic-lab.org>) by **Ivan Tomic** (`ivan@atomic-lab.org`) and **Adriana Tomic** (`adriana@atomic-lab.org`). Licensed under the MIT License.
