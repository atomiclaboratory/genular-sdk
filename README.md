# Genular SDKs & MCP Server (Python, R & MCP)

Official **Python**, **R**, and **Model Context Protocol (MCP)** client packages for the **[Genular Human Single-Cell Reference Atlas](https://genular.atomic-lab.org)** powered by the **Cell Significance Index (CSI)**.

- **Web Platform:** <https://genular.atomic-lab.org>
- **Interactive API Docs:** <https://genular.atomic-lab.org/api-docs/>
- **Free Academic API Keys:** <https://genular.atomic-lab.org/register?src=github-sdk> (instant Free Tier 1 activation for verified academic emails and ORCID)
- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)

---

## 3-Line Shareable Cohort Audit Report (Scanpy & Seurat)

Audit any Scanpy `rank_genes_groups` or Seurat `FindAllMarkers` table against Genular's calibrated **Cell Significance Index (CSI)** atlas and get an instant, optionally password-protected, printable/PDF web report separating **Replicated Canonical Anchors**, **Cohort-Specific (`+ΔCSI`) Programs**, and **Flagged Technical/Ambient Artifacts**:

### Python (Scanpy / AnnData)
```python
import genular as gn

markers = sc.get.rank_genes_groups_df(adata, group=None)  # or pass `adata` directly
report = gn.audit(markers, title="COVID-19 PBMC Cohort", password="optional-password")
print(report.url)  # -> https://genular.atomic-lab.org/audit/aud_...
```

### R (Seurat / SingleCellExperiment)
```r
library(genular)
markers <- Seurat::FindAllMarkers(seurat_obj, only.pos = TRUE)  # or pass `seurat_obj` directly
report <- genular::audit(markers, title = "COVID-19 PBMC Cohort", password = "optional-password")
report$url  # -> https://genular.atomic-lab.org/audit/aud_...
```

### CLI
```bash
genular audit find_all_markers.csv --title "COVID-19 PBMC Cohort" --password "optional-password"
```

Pass `donor_key="donor_id"` (Python) or `donor_col = "donor_id"` (R) on an `AnnData` / `Seurat` object to also compute local donor-weighted CP10K pseudobulks and attach exact donor-replicated `±ΔCSI` (zero raw cells uploaded). Default link expiration is `90d` (configurable: `7d`, `30d`, `90d`, `365d`, or `never`), and owners can revoke any link immediately via `report.revoke()` / `revoke_audit_report(report)`.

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
| [`python/`](python/) | `genular` (Python >= 3.10) | `2.3.0` | Typed `httpx`/`pandas`/`pydantic` SDK, CLI (`genular`), Scanpy & `AnnData` bridges (`genular.tl`, `genular.pl`), ID harmonization, multi-omic triage, proteomics cell-origin, locus/HPO & tri-modal verification |
| [`r/`](r/) | `genular` (R >= 4.1) | `2.3.0` | `httr2`/`tibble` SDK with `genular_provenance()`, native `Seurat` & `SingleCellExperiment` bridges, ID harmonization, multi-omic triage, proteomics cell-origin, locus/HPO & tri-modal verification |
| [`mcp/`](mcp/) | `genular-mcp` (Python >= 3.10) | `2.3.0` | Official read-only MCP server (11 tools, 3 resources, 3 prompts) for Claude Desktop, Cursor, Claude Code, and AI coding agents with clickable `https://genular.atomic-lab.org/details-*` citations |
| [`examples/`](examples/) | Bioinformatics Recipes | `2.3.0` | Twelve verified Python & R end-to-end pipelines covering CSI discovery, cohort auditing, target safety, State Restoration, plasticity, ID harmonization, hit-list triage, proteomics, locus/HPO, tri-modal verification, CITE-seq/flow panels, and shareable Cohort Audit Reports |

---

## Bioinformatics Recipes (`examples/`)

Every recipe is verified end-to-end against the live Genular API in both **Python** and **R**:

| # | Recipe | Core Scientific Question Answered | Scripts |
| :---: | :--- | :--- | :--- |
| **01** | **Gene-to-Cell Significance Mapping (`primary` / `sibling` / `lineage`)** | Separates true biological significance from raw expression abundance on `CD8A`, `FOXP3`, and `MS4A1`, attaches immutable release provenance, and ranks Class A/B replicated markers for `CL0000625`. | [Python](examples/01_csi_baselines_and_marker_discovery.py) · [R](examples/01_csi_baselines_and_marker_discovery.R) |
| **02** | **Calibrating Local Single-Cell Discoveries & Cohort ΔCSI Shift** | Plugs directly into real 10x PBMC 3k (`Scanpy`) and `Seurat v5` (`pbmc_small`): separates replicated anchors from ribosomal/ambient/stress DE artifacts, maps Cell Ontology references, and quantifies 26-donor COVID-19 `+ΔCSI` disease programs. | [Python](examples/02_scanpy_seurat_csi_audit_and_annotation.py) · [R](examples/02_scanpy_seurat_csi_audit_and_annotation.R) |
| **03** | **Whole-Body Parenchymal Target Safety & Rescue Logic Gates** | Quantifies healthy solid-organ off-tumor liability across 12 human organ systems (`MS4A1` safe control vs. `MSLN` rescued by `MSLN AND ITGB6` vs. `ERBB2` healthy airway secretory drilldown), with optional surface-panel compilation. | [Python](examples/03_cart_target_safety_and_logic_gates.py) · [R](examples/03_cart_target_safety_and_logic_gates.R) |
| **04** | **Same-Organ Disease-to-Health State Restoration & Pharmacology** | Contrasts matched adult cell states strictly inside the same organ (Ulcerative Colitis in Colon; Pulmonary Fibrosis in Lung) to rank directional clinical drugs, compare 12-organ Hill therapeutic windows, and inspect `IL1B` modality routing. | [Python](examples/04_disease_state_restoration_drug_repurposing.py) · [R](examples/04_disease_state_restoration_drug_repurposing.R) |
| **05** | **Cross-Organ Cellular Plasticity, Contextual PPIs & CSI Signatures** | Maps tissue-imprinted macrophage (`CL0000235`) specialization across Lung, Ileum, Liver, and Kidney; builds CSI-weighted contextual STRING PPI networks (`NetworkX` / `igraph`); exports Class A/B `.gmt` sets; and verifies bulk deconvolution. | [Python](examples/05_cell_plasticity_gsea_deconvolution_networks.py) · [R](examples/05_cell_plasticity_gsea_deconvolution_networks.R) |
| **06** | **Messy-ID Harmonization & AnnData / Seurat Bridge** | Batch-resolves versioned Ensembl IDs, obsolete HGNC symbols (`C10orf54`, `MARCH1`), CD aliases, UniProt FASTA/isoform tokens, MANE RefSeq, mouse `MGI:` orthologs, and Excel date-mangled names (`1-Mar`, `2-Sep`), plus sparse `AnnData` / `Seurat` harmonization. | [Python](examples/06_messy_id_harmonization_and_singlecell_bridge.py) · [R](examples/06_messy_id_harmonization_and_singlecell_bridge.R) |
| **07** | **Multi-Omic Hit-List Triage & Prioritization Matrix** | Batch-enriches 25 GWAS/CRISPR hits with peak CSI cell states, 12-organ safety, clinical drugs, ClinGen dosage/validity, ClinVar pathogenic counts, and rodent orthologs across `therapeutic_target` and `clinical_genetics` modes. | [Python](examples/07_multiomic_hit_list_triage.py) · [R](examples/07_multiomic_hit_list_triage.R) |
| **08** | **Proteomics & Plasma Secretome -> Single-Cell Origin Bridge** | Splits DIA-NN / MaxQuant UniProt protein groups with `log2FC`, annotates membrane/secreted topology & soluble-sink risks, and runs hypergeometric BH FDR cellular-origin enrichment across all human proteins. | [Python](examples/08_proteomics_secretome_cell_origin.py) · [R](examples/08_proteomics_secretome_cell_origin.R) |
| **09** | **GRCh38 Genomic Locus & HPO Phenotypes -> Causal Cell Types** | Maps `chr17:39500000-40000000` (`17q12-q21.1`) and HPO symptoms (`HP:0002721`, `HP:0001875`) to overlapping/disease genes and FDR-ranked converging human cell states. | [Python](examples/09_genomic_locus_and_hpo_phenotype_to_cells.py) · [R](examples/09_genomic_locus_and_hpo_phenotype_to_cells.R) |
| **10** | **Tri-Modal Verification (Genular CSI x Esther x Leonore)** | Orthogonally verifies markers and `CL0000625` across Genular CSI, Esther held-out scRNA & Xenium-377 spatial cohorts, and Leonore 13 live flow cytometry cohorts. | [Python](examples/10_trimodal_cross_platform_verification.py) · [R](examples/10_trimodal_cross_platform_verification.R) |
| **11** | **CITE-seq / Flow Antibody Panel & Mouse Ortholog Audit** | Translates a 14-marker flow/CITE-seq panel, flags multi-subunit complexes (`CD3`, `CD16`, `HLA-DR`), attaches live Leonore cohort counts, and flags human-specific targets lacking mouse orthologs (`CEACAM8` / `CD66b`). | [Python](examples/11_citeseq_flow_panel_and_mouse_ortholog_check.py) · [R](examples/11_citeseq_flow_panel_and_mouse_ortholog_check.R) |
| **12** | **Shareable Cohort Audit Report (Scanpy / Seurat -> Web + PDF)** | Audits a Scanpy `rank_genes_groups` or Seurat `FindAllMarkers` table in one call, separating replicated canonical anchors, cohort-specific (`+ΔCSI`) programs, and ambient/ribosomal artifacts into a shareable, optionally password-protected web and printable PDF report. | [Python](examples/12_shareable_cohort_audit_report.py) · [R](examples/12_shareable_cohort_audit_report.R) |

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

### MCP Server (Claude Desktop, Cursor, Claude Code, Coding Agents)

```bash
# Directly from GitHub (master branch)
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=mcp"

# Verify connectivity and print client config
genular-mcp doctor
genular-mcp print-config --client claude-desktop
```

See [`mcp/README.md`](mcp/README.md) for Claude Desktop, Cursor, Claude Code, and Streamable HTTP setup snippets.

---

## Authentication (`GENULAR_API_KEY`)

Create a free academic account (or sign in with ORCID) at <https://genular.atomic-lab.org/register?src=github-sdk> to receive a personal REST API key.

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

See [`python/README.md`](python/README.md), [`r/README.md`](r/README.md), [`mcp/README.md`](mcp/README.md), and [`examples/`](examples/) for full documentation and workflows.

---

## Authors

**aTomic Laboratory** (<https://atomic-lab.org>)
- Ivan Tomic (`ivan@atomic-lab.org`)
- Adriana Tomic (`adriana@atomic-lab.org`)

## Licensing

- **Python, R & MCP Server Source Code:** Licensed under the **MIT License** (see [`LICENSE`](LICENSE)).
- **Genular Atlas Data & API Usage:** Free for academic and non-commercial research (CC BY-NC 4.0, For Research Use Only). Commercial and enterprise API/data licensing is available at <https://genular.atomic-lab.org/enterprise-licensing>.
