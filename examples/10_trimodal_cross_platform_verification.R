# Recipe 10: Tri-Modal Cross-Platform Verification (Genular CSI x Esther x Leonore).
#
# Orthogonally validates canonical lineage and therapeutic markers across all three
# aTomic Laboratory platforms:
#   - Genular (multi-cohort Cell Significance Index reference atlas)
#   - Esther  (126.7M-param held-out scRNA-seq & Xenium-377 spatial foundation model)
#   - Leonore (13 live flow & spectral PBMC cytometry reference cohorts)
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/10_trimodal_cross_platform_verification.R

library(genular)

markers <- c("CD8A", "MS4A1", "CD3E", "NKG7", "ERBB2", "IL7R", "CEACAM8")

# 1. Inspect live ecosystem platform status
st <- get_ecosystem_status()
cat("=== 1. aTomic Lab Tri-Platform Ecosystem Status ===\n")
cat(sprintf("Esther: %s | cohorts: %d\n", st$esther$model_version, st$esther$cohorts_count))
cat(sprintf("Leonore: %s | cohorts: %d\n", st$leonore$model_name, st$leonore$total_cohorts))

# 2. Batch-verify 7 markers across Esther & Leonore + join with Genular CSI peak cells
eco_tbl <- verify_trimodal_genes(markers, as_tibble = TRUE)
csi_tbl <- triage_genes(markers, ranking_mode = "biomarker", as_tibble = TRUE)
merged <- dplyr::left_join(
  eco_tbl,
  csi_tbl[, intersect(c("symbol", "top_cell_name", "peak_csi", "top_confidence_class"), names(csi_tbl)), drop = FALSE],
  by = "symbol"
)

cat("\n=== 2. Tri-Modal Gene Verification Matrix ===\n")
cols <- intersect(
  c("symbol", "top_cell_name", "peak_csi", "top_confidence_class",
    "esther_lead_organ", "esther_lead_cell_type", "esther_lead_detect_prob_pct",
    "esther_xenium_cell_type", "leonore_cohort_count"),
  names(merged)
)
print(merged[, cols, drop = FALSE], n = 10)

# 3. Verify a Cell Profile (CD8+ alpha-beta T cell, CL0000625) across Esther + Leonore
cell_res <- verify_trimodal_cell(
  "CL0000625",
  cell_name = "CD8-positive, alpha-beta T cell",
  markers = c("CD8A", "CD8B", "CD3E", "CD3D", "GZMB", "PRF1")
)
cat("\n=== 3. Tri-Modal Cell Profile Audit: CL0000625 ===\n")
cat(sprintf(
  "Esther primary cohort: %s (%s) | matched cohorts=%d | Xenium measured=%d, imputed=%d\n",
  cell_res$esther$primary_cohort_organ,
  cell_res$esther$primary_cohort_id,
  length(cell_res$esther$matched_cohorts),
  cell_res$esther$xenium_measured_count,
  cell_res$esther$xenium_imputed_count
))
cat(sprintf(
  "Leonore live cytometry: %d cohorts | channels=%s | events=%d\n",
  cell_res$leonore$matched_cohort_count,
  paste(unlist(cell_res$leonore$matched_channels), collapse = ", "),
  cell_res$leonore$matched_events_total
))
