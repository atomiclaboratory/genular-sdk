# Recipe 07: Multi-Omic Hit-List Triage & Prioritization Matrix.
#
# Enriches a realistic 25-gene immune/oncology GWAS and CRISPR screen hit list in a single
# API call, joining Cell Significance Index (CSI) peak cell states, 12-organ vital-organ
# safety, clinical drug phase, ClinGen dosage/validity, ClinVar pathogenic variant counts,
# and mouse/rat orthologs, then compares `therapeutic_target` vs. `clinical_genetics` rankings.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/07_multiomic_hit_list_triage.R

library(genular)

hit_list <- c(
  "ERBB2", "MS4A1", "CD8A", "PDCD1", "CTLA4",
  "IL2RA", "IL7R", "PTPN22", "TYK2", "JAK2",
  "BTK", "TNF", "IL6R", "STAT3", "VSIR",
  "TREM2", "SLC2A1", "TP53", "BRCA1", "EGFR",
  "MET", "CEACAM8", "TNFRSF17", "CD19", "CD3E"
)

# 1. Rank hit list for therapeutic target tractability & safety + cell convergence
tx <- triage_genes(
  hit_list,
  ranking_mode = "therapeutic_target",
  include_convergence = TRUE
)

cat("=== 1. Top 12 Candidates (`therapeutic_target` ranking mode) ===\n")
cols_tx <- intersect(
  c("priority_rank", "symbol", "priority_score", "top_cell_name", "peak_csi",
    "is_surfaceome", "vital_organ_safety_pct", "top_drug_name", "max_clinical_phase", "has_mouse_ortholog"),
  names(tx$genes)
)
print(head(tx$genes[, cols_tx, drop = FALSE], 12L), n = 12)

cat("\n=== 2. Converging Human Cell Types Across the 25-Gene Hit List ===\n")
cols_c <- intersect(
  c("cell_id", "cell_name", "lineage", "n_matched_genes", "fold_enrichment", "fdr_q", "weighted_csi_score"),
  names(tx$cell_convergence)
)
print(head(tx$cell_convergence[, cols_c, drop = FALSE], 8L), n = 8)

# 3. Re-rank the exact same list under `clinical_genetics` mode (ClinGen + ClinVar + HPO)
cg <- triage_genes(hit_list, ranking_mode = "clinical_genetics", as_tibble = TRUE)
cat("\n=== 3. Top 10 Candidates (`clinical_genetics` ranking mode) ===\n")
cols_cg <- intersect(
  c("priority_rank", "symbol", "priority_score", "clingen_top_disease",
    "clingen_hi_score", "clinvar_pathogenic", "hpo_count", "top_cell_name", "peak_csi"),
  names(cg)
)
print(head(cg[, cols_cg, drop = FALSE], 10L), n = 10)
