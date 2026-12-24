# Recipe 03: Whole-Body Parenchymal Target Safety De-Risking & Multi-Gene Rescue Logic Gates.
#
# Demonstrates CSI-calibrated healthy solid-organ safety screening across 12 human organ systems:
# 1. Safe control: B-cell lineage (`CL0000236`) -> certified single-gene gate (`MS4A1`/CD20).
# 2. Solid-tumor liability #1: `MSLN` (Mesothelin) -> flags mesothelial risk across 4 vital
#    organs and synthesizes a 2-gene rescue logic gate (`MSLN AND ITGB6`).
# 3. Solid-tumor liability #2: `ERBB2` (HER2) -> flags 5 vital organs and drills into healthy
#    airway secretory cells (`lung_respiratory`) driving clinical pulmonary toxicity.
# 4. Bonus translational readout: surface-verified antibody panel for CD8+ T cells (`CL0000625`).
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/03_cart_target_safety_and_logic_gates.R

library(genular)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

vital_organs <- c(
  "brain_cns",
  "heart_cardiovascular",
  "lung_respiratory",
  "liver_hepatobiliary",
  "kidney_renal"
)

# 1. Positive control: CAR-T target design for B cells (CL0000236)
cat("=== 1. Therapeutic Gate Design: B Cell (CL0000236) ===\n")
b_gate <- design_therapeutic_gate(cell_id = "CL0000236", protected_organs = vital_organs)
v_b <- b_gate$verdict %||% list()
cat(sprintf(
  "Status=%s | Gate=%s | Target coverage=%s%% | Vital-organ safety=%s%%\n",
  v_b$status %||% NA, v_b$recommended_expression %||% NA,
  v_b$target_coverage_pct %||% NA, v_b$pan_organ_safety_pct %||% NA
))

# 2. Whole-body safety audit for MSLN (Mesothelin) -> automatic 2-gene AND rescue gate
cat("\n=== 2. Whole-Body Off-Tumor Safety Audit: MSLN (Mesothelin) ===\n")
msln <- audit_gene_safety("MSLN", protected_organs = vital_organs)
v_m <- msln$verdict %||% list()
cat("Verdict:", v_m$single_gene_verdict %||% "", "\n")
cat(sprintf(
  "Recommended rescue gate (%s): %s\n",
  v_m$recommended_gate_type %||% "NONE",
  v_m$recommended_expression %||% "N/A"
))

# 3. Whole-body safety audit + lung parenchymal drilldown for ERBB2 (HER2)
cat("\n=== 3. Whole-Body Off-Tumor Safety Audit: ERBB2 (HER2) ===\n")
erbb2 <- audit_gene_safety("ERBB2", protected_organs = vital_organs)
v_e <- erbb2$verdict %||% list()
cat("Verdict:", v_e$single_gene_verdict %||% "", "\n")

lung_dd <- drilldown_organ_safety("ERBB2", "lung_respiratory")
dd_cols <- intersect(
  c("cell_name", "tissue_label", "gene_a_csi", "gene_a_bio_prev_pct", "effective_risk_score", "gene_a_class"),
  names(lung_dd)
)
cat("\nTop healthy Lung & Airways parenchymal cell types expressing ERBB2:\n")
print(head(as.data.frame(lung_dd[, dd_cols, drop = FALSE]), 5L), row.names = FALSE)

# 4. Surface-verified FACS / CITE-seq antibody panel for CD8+ alpha-beta T cells (CL0000625)
cat("\n=== 4. Surface-Verified FACS Antibody Panel: CD8+ T Cell (CL0000625) ===\n")
panel <- design_facs_panel(cell_id = "CL0000625", panel_size = 8L)
panel_markers <- (panel$csi_clean %||% list())$panel_markers %||% list()
for (i in seq_len(min(8L, length(panel_markers)))) {
  m <- panel_markers[[i]]
  cat(sprintf("  %d. %-10s CSI=%s\n", i, m$symbol %||% "", m$csi_score %||% NA))
}

# 5. Save vital-organ off-tumor safety plot for ERBB2 (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_organ_safety(erbb2, title = "ERBB2 (HER2): Whole-Body Vital-Organ Safety Audit")
  fig_path <- file.path(out_dir, "03_erbb2_vital_organ_safety_r.png")
  ggplot2::ggsave(fig_path, plot = p, width = 7.2, height = 4.6, dpi = 180, bg = "white")
  cat(sprintf("\nSaved figure: %s\n", fig_path))
}
