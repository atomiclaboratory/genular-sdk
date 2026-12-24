# Genular SDKs (Python & R)

Official **Python** and **R** client packages for the **[Genular Human Single-Cell Reference Atlas](https://genular.atomic-lab.org)** powered by the **Cell Significance Index (CSI)**.

- **Web Platform:** <https://genular.atomic-lab.org>
- **Interactive API Docs:** <https://genular.atomic-lab.org/api-docs/>
- **Free Academic API Keys:** <https://genular.atomic-lab.org/register> (instant Free Tier 1 activation for verified academic emails and ORCID)
- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)

---

## Why the Cell Significance Index (CSI)?

Raw single-cell expression atlases conflate transcript abundance with biological significance, letting ubiquitous housekeeping genes, ambient RNA contamination, and cell-level pseudoreplication obscure true cellular identity.

The **Cell Significance Index (CSI)** provides a calibrated, multi-cohort replicated, context-aware quantitative coordinate system linking human genes, cell states, organs, and diseases:
1. **Causal Gene-to-Cell Mapping:** Pinpoint which human cell types any gene (GWAS locus, ClinGen disease gene, uncharacterized protein, or drug target) truly defines, with calibrated posterior probability `P(valid)`, effect size (`Cliff's Δ`), and cross-study replication classes (`A` to `D`).
2. **Cross-Organ Plasticity & Disease Rewiring (ΔCSI):** Measure how the exact same Cell Ontology cell type rewrites its significance program across healthy human organs or between healthy and diseased states inside the same organ.
3. **Whole-Body Target De-Risking & State Restoration:** Audit healthy solid-organ parenchymal risk across 12 human organ systems, synthesize multi-gene rescue logic gates, and rank clinical compounds that reverse same-organ disease ΔCSI signatures toward healthy homeostasis.
4. **Statistical Calibration for Local Single-Cell Cohorts:** Stress-test whether local `Scanpy` / `Seurat` differential-expression hits represent replicated human biology, genuine cohort-induced `+ΔCSI` programs, or single-study ambient/ribosomal/stress artifacts.

---

## Repository Layout

| Directory | Package | Version | Highlights |
| :--- | :--- | :--- | :--- |
| [`python/`](python/) | `genular` (Python >= 3.10) | `2.2.0` | Typed `httpx`/`pandas`/`pydantic` SDK, CLI (`genular`), Scanpy & `AnnData` bridges (`genular.tl`, `genular.pl`), release-bound local disk cache |
| [`r/`](r/) | `genular` (R >= 4.1) | `2.2.0` | `httr2`/`tibble` SDK with `genular_provenance()`, native `Seurat` & `SingleCellExperiment` bridges, `igraph` networks, colorblind-safe `ggplot2` plots |
| [`examples/`](examples/) | Bioinformatics Recipes | `2.2.0` | Five verified Python & R end-to-end pipelines built around CSI significance mapping, local discovery calibration & ΔCSI shifts, whole-body target safety, same-organ State Restoration, and cross-organ cellular plasticity |

---

## Bioinformatics Recipes (`examples/`)

Every recipe is verified end-to-end against the live Genular API in both **Python** and **R**:

| # | Recipe | Core Scientific Question Answered by CSI | Scripts |
| :---: | :--- | :--- | :--- |
| **01** | **Gene-to-Cell Significance Mapping (`primary` / `sibling` / `lineage`)** | Separates true biological significance from raw expression abundance on `CD8A`, `FOXP3`, and `MS4A1`, attaches immutable release provenance, and ranks Class A/B replicated markers for `CL0000625`. | [Python](examples/01_csi_baselines_and_marker_discovery.py) · [R](examples/01_csi_baselines_and_marker_discovery.R) |
| **02** | **Calibrating Local Single-Cell Discoveries & Cohort ΔCSI Shift** | Plugs directly into real 10x PBMC 3k (`Scanpy`) and `Seurat v5` (`pbmc_small`): separates replicated anchors from ribosomal/ambient/stress DE artifacts, maps Cell Ontology references, and quantifies 26-donor COVID-19 `+ΔCSI` disease programs. | [Python](examples/02_scanpy_seurat_csi_audit_and_annotation.py) · [R](examples/02_scanpy_seurat_csi_audit_and_annotation.R) |
| **03** | **Whole-Body Parenchymal Target Safety & Rescue Logic Gates** | Quantifies healthy solid-organ off-tumor liability across 12 human organ systems (`MS4A1` safe control vs. `MSLN` rescued by `MSLN AND ITGB6` vs. `ERBB2` healthy airway secretory drilldown), with optional surface-panel compilation. | [Python](examples/03_cart_target_safety_and_logic_gates.py) · [R](examples/03_cart_target_safety_and_logic_gates.R) |
| **04** | **Same-Organ Disease-to-Health State Restoration & Pharmacology** | Contrasts matched adult cell states strictly inside the same organ (Ulcerative Colitis in Colon; Pulmonary Fibrosis in Lung) to rank directional clinical drugs, compare 12-organ Hill therapeutic windows, and inspect `IL1B` modality routing. | [Python](examples/04_disease_state_restoration_drug_repurposing.py) · [R](examples/04_disease_state_restoration_drug_repurposing.R) |
| **05** | **Cross-Organ Cellular Plasticity, Contextual PPIs & CSI Signatures** | Maps tissue-imprinted macrophage (`CL0000235`) specialization across Lung, Ileum, Liver, and Kidney; builds CSI-weighted contextual STRING PPI networks (`NetworkX` / `igraph`); exports Class A/B `.gmt` sets; and verifies bulk deconvolution. | [Python](examples/05_cell_plasticity_gsea_deconvolution_networks.py) · [R](examples/05_cell_plasticity_gsea_deconvolution_networks.R) |

---

## Capabilities Covered (Both Python & R)

- **Gene & Cell Profiles (Cell Significance Index, CSI):** Calibrated gene-to-cell and cell-to-gene profiles, confidence classes (`A` to `D`), evidence tiers (`supported`, `within_source_provisional`, `exploratory`), ontology hierarchy maps, GMT gene-set export, and multi-context plasticity.
- **Target Search:** CAR-T / ADC surface logic-gate design (`1G`, `2G-AND`, `2G-OR`, `2G-iCAR`, `3G`), whole-body vital-organ off-tumor safety audits, single-cell gate verification, and FACS panel synthesis.
- **Disease-to-Health State Restoration & Pharmacology:** Same-organ matched disease-vs-healthy cell reversal scoring, directional clinical drugs, 12-organ dose-response safety simulations, and target modality profiles.
- **Expression Explorer:** Hybrid atlas and single-study expression dotplots and organ/disease breakdowns.
- **Tissue, Disease, Pathway & Cross-Axis Discovery Atlases:** Tissue comparison, intra-organ disease rewiring, pathway rewiring, organ plasticity zip-codes, and pan-disease convergence.
- **Proteome x CSI Atlas:** Sequence/peptide origin mapping, Pfam/InterPro domain enrichment, and structural/membrane topology metadata.
- **Cohort Analysis:** Custom single-cell cohort differential-expression auditing and donor pseudobulk scoring directly from `AnnData` or `Seurat`.

---

## Installation

### Python

```bash
# Directly from GitHub (master branch)
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"
pip install "genular[sc,graph] @ git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"

# Or from a local clone
pip install "./python"
pip install "./python[sc,graph]"
```

### R

```r
# Directly from GitHub (master branch)
remotes::install_github("atomiclaboratory/genular-sdk", subdir = "r", ref = "master")

# Or from a local clone
remotes::install_local("r")
```

---

## Authentication (`GENULAR_API_KEY`)

Create a free academic account (or sign in with ORCID) at <https://genular.atomic-lab.org/register> to receive a personal REST API key.

**Python:**
```bash
export GENULAR_API_KEY="your_api_key_here"
# Or store locally (~/.config/genular/credentials.json, chmod 0600):
genular auth login
genular auth status
```

**R:**
```r
library(genular)
genular_auth(Sys.getenv("GENULAR_API_KEY"))
genular_whoami()
```

---

## Quickstart Comparison

### Python
```python
import genular as gn

with gn.GenularClient() as client:
    # 1. Inspect live release provenance
    print(client.release_info())

    # 2. Gene -> Cell CSI associations
    cd8a = client.genes.associations("CD8A", context="overall", limit=20)
    print(cd8a.head())

    # 3. Target Search: whole-body vital-organ safety audit
    her2_audit = client.address.audit_gene_safety("ERBB2")

    # 4. Disease-to-Health State Restoration (Ulcerative Colitis in Colon)
    drugs = client.therapeutics.restore_drugs_df("MONDO0005101", tissue_id="UBERON0001155", max_drugs=10)
```

### R
```r
library(genular)

# 1. Inspect live release provenance
genular_release()

# 2. Gene -> Cell CSI associations
cd8a <- get_gene_associations("CD8A", context = "overall", limit = 20)
head(cd8a)
genular_provenance(cd8a)

# 3. Target Search: whole-body vital-organ safety audit
her2_audit <- audit_gene_safety("ERBB2")

# 4. Disease-to-Health State Restoration (Ulcerative Colitis in Colon)
drugs <- get_restoration_drugs("MONDO0005101", tissue_id = "UBERON0001155", max_drugs = 10)
```

See [`python/README.md`](python/README.md), [`r/README.md`](r/README.md), and [`examples/`](examples/) for full documentation and workflows.

---

## Authors

**aTomic Laboratory** (<https://atomic-lab.org>)
- Ivan Tomic (`ivan@atomic-lab.org`)
- Adriana Tomic (`adriana@atomic-lab.org`)

## Licensing

- **Python & R SDK Source Code:** Licensed under the **MIT License** (see [`LICENSE`](LICENSE)).
- **Genular Atlas Data & API Usage:** Free for academic and non-commercial research (CC BY-NC 4.0, For Research Use Only). Commercial and enterprise API/data licensing is available at <https://genular.atomic-lab.org/enterprise-licensing>.
