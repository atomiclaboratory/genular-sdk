#!/usr/bin/env Rscript
# Example 12: 3-Line Shareable Cohort Audit Report (Seurat FindAllMarkers -> Genular Web Report + Print/PDF)
#
# Usage:
#   Sys.setenv(GENULAR_API_KEY = "genular_live_...")
#   Rscript examples/12_shareable_cohort_audit_report.R

library(genular)

if (!nzchar(Sys.getenv("GENULAR_API_KEY"))) {
  stop("Set GENULAR_API_KEY first (free academic keys at https://genular.atomic-lab.org/register).")
}

# Example Seurat::FindAllMarkers() table from a COVID-19 PBMC cohort
markers <- data.frame(
  cluster = c(
    rep("0_CD14_Mono", 9),
    rep("1_CD8_T", 5),
    rep("2_B_Cell", 4)
  ),
  gene = c(
    "CD14", "LYZ", "VCAN", "ISG15", "IFIT1", "IFI6", "MX1", "RPL13", "HBB",
    "CD8A", "CD8B", "CD3D", "GZMK", "MT-CO1",
    "MS4A1", "CD79A", "BANK1", "TCL1A"
  ),
  avg_log2FC = c(
    3.1, 3.6, 2.8, 3.4, 3.1, 2.9, 2.7, 1.4, 2.1,
    3.4, 3.0, 2.7, 2.9, 1.6,
    3.8, 3.5, 2.9, 2.8
  ),
  p_val_adj = c(
    1e-80, 1e-95, 1e-65, 1e-72, 1e-60, 1e-55, 1e-50, 1e-12, 1e-15,
    1e-85, 1e-78, 1e-70, 1e-60, 1e-18,
    1e-90, 1e-88, 1e-65, 1e-50
  ),
  `pct.1` = c(
    0.92, 0.98, 0.85, 0.91, 0.84, 0.87, 0.82, 0.99, 0.45,
    0.88, 0.82, 0.94, 0.72, 0.99,
    0.93, 0.95, 0.80, 0.76
  ),
  `pct.2` = c(
    0.08, 0.14, 0.06, 0.18, 0.09, 0.15, 0.12, 0.95, 0.04,
    0.04, 0.03, 0.18, 0.05, 0.92,
    0.02, 0.03, 0.02, 0.04
  ),
  check.names = FALSE,
  stringsAsFactors = FALSE
)

# Single-call audit + shareable web report (set password = "..." to lock the link)
report <- genular::audit(
  markers,
  title = "COVID-19 PBMC Cohort Marker Audit (Seurat Example)",
  context = "UBERON0000178|PATO0000461",
  expires_in = "90d"
)

print(report)
cat("\nTop Cohort-Specific (+Delta-CSI) Programs:\n")
print(report$cohort_specific[, c("cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "delta_csi_est")])
cat("\nFlagged Technical & Ambient Artifacts:\n")
print(report$artifacts[, c("cluster", "symbol", "artifact_flag", "artifact_reason")])
