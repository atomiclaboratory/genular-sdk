# genular 2.3.0

* Added six integrated multi-omic workflow tools backed by live Genular endpoints:
  * **Universal Gene & Protein ID Harmonizer** (`harmonize_gene_ids()`, `harmonize_seurat_genes()`): resolves mixed HGNC symbols, legacy aliases, Ensembl IDs (stripping `.version`), NCBI Entrez IDs, UniProt accessions, MGI mouse orthologs, and Excel date-mangled genes (`1-Mar`, `2-Sep`) while collapsing duplicate `Seurat` assay rows.
  * **Multi-Omic Gene List Triage & Causal Cell-Type Convergence** (`triage_genes()`): combines CSI peak cell types, 12-organ healthy parenchymal safety, druggability, surfaceome localization, and degree-matched cell convergence enrichment.
  * **Proteomics Table Annotation & Cell-of-Origin Enrichment** (`infer_proteome_cell_origin()`, `annotate_proteomics_table()`): parses DIA-NN / MaxQuant / FragPipe UniProt protein groups and infers tissue/cell-of-origin and secretome topology.
  * **Genomic Locus & Clinical HPO Phenotype-to-Cell Mapping** (`locus_to_cells()`, `phenotype_to_cells()`): maps GRCh38 intervals and Human Phenotype Ontology (`HP:*`) terms to convergent human cell states.
  * **CITE-seq / Flow Panel Translator & Mouse Ortholog Check** (`translate_marker_panel()`): translates surface-antigen aliases (`CD20`, `CD66b`, `PD-1`, `HLA-DR`) to canonical HGNC genes, antibody availability, and mouse ortholog presence.
  * **Tri-Modal Cross-Platform Ecosystem Verification** (`get_ecosystem_status()`, `verify_trimodal_gene()`, `verify_trimodal_genes()`, `verify_trimodal_cell()`): cross-validates genes and cell types across Genular CSI, Esther foundation/spatial holdouts, and Leonore flow/spectral PBMC cytometry cohorts.
* Hardened HTTP transport (`httr2`) for CRAN Internet-access compliance: network outages, timeouts, and non-JSON gateway responses now fail gracefully with structured `genular_connection_error` / `genular_server_error` conditions, and all remote tests and vignette chunks remain strictly offline during `R CMD check`.
* Resolved all CRAN portability checks (pure ASCII R source with `\u0394` Unicode escapes, clean `textConnectionValue()` handling in `submit_cohort_job()`, wrapped Rd usage/examples, and updated vignette).

# genular 2.2.0

* Added full programmatic support for **Therapeutics, Drug Safety & State Restoration** (`get_modulation_status()`, `get_modulation_benchmark()`, `list_drugs()`, `get_drug_profile()`, `simulate_drug_dose()`, `get_gene_modality()`, `list_restoration_ecosystems()`, `compute_state_restoration()`, `get_restoration_drugs()`).
* Added full support for the **Hybrid Expression Explorer** (`get_expression_status()`, `search_expression_genes()`, `search_expression_cells()`, `search_expression_studies()`, `query_expression_dotplot()`, `get_expression_dot_profile()`).
* Added full support for the **Tissue Atlas & Intra-Organ Disease Rewiring** (`normalize_tissue_id()`, `list_tissues()`, `get_tissue_details()`, `suggest_tissues()`, `get_tissue_disease_rewiring()`, `compare_tissues()`).
* Added **Cross-Axis Discovery Atlases** (`get_discovery_status()`, `get_organ_plasticity_atlas()`, `get_cell_organ_plasticity()`, `get_pan_disease_atlas()`, `get_disease_convergence()`).
* Added **Proteome x CSI Atlas** (`get_proteome_status()`, `get_proteome_gene()`, `map_proteome_peptides()`, `search_proteome_sequence()`, `get_proteome_domains()`, `get_proteome_joint_space()`).
* Added incremental endpoint wrappers: `verify_cell_address_single_cell()`, `get_address_benchmark_summary()`, `get_pathway_disease_rewiring()`, `get_cell_hierarchy_map()`, `export_cohort_preset()`, `get_dataset_provenance()`, `analyze_vcd_cell_plasticity()`, and `enhance_vcd_pathway_comparison()`.
* Partitioned local RDS disk cache keys by authentication scope (`anon` vs. hashed API key) so anonymous preview responses cannot collide with authenticated API-key results, and exposed `reason` on `genular_auth_error` conditions.

# genular 2.0.0

* Complete ground-up v2.0.0 rewrite for the Genular CSI (`csi2_gold_full_r1`) tiered hybrid single-cell atlas (`95.33M` cells, `994` Cell Ontology cell types, `61,600` scored genes, `1,734` tissue/disease contexts).
* Added secure `X-API-Key` header authentication (`GENULAR_API_KEY` / `genular_auth()`), adaptive `X-RateLimit-*` pacing, exponential retry/backoff via `httr2`, and release-bound local disk caching (`tools::R_user_dir("genular", "cache")`).
* Added S3 provenance tracking (`genular_tbl`, `genular_provenance()`) embedding exact `release_id`, `version`, `derived_generation_id`, and `ontology_snapshot_id` on every returned tibble.
* Added full coverage across all 12 Genular scientific domains: System/Census, Genes/Multi-Omic/Bundles/Parquet Archive, Cells/Markers/GMT/Plasticity, Target Search (CAR-T gates, vital-organ safety audits, FACS panels), Virtual Cell Designer (identity projection, bulk deconvolution, trajectories), Diseases, Pathways/ORA/GSEA, and Contextual Interactome (STRING PPI, ChEMBL drugs, Pfam, PROSITE).
* Added native `Seurat` (`annotate_seurat_clusters()`, `score_seurat_csi()`), `SingleCellExperiment` (`annotate_sce_clusters()`), `igraph` (`as_igraph()`), and colorblind-safe `ggplot2` visualizations (`plot_csi_markers()`, `plot_organ_safety()`, `plot_plasticity_heatmap()`, `plot_disease_comparison()`).
