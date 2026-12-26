# Recipe 01: Multi-Baseline Cell Significance Index (CSI) Discovery & Provenance.
#
# Demonstrates why CSI separates true lineage-specific markers from broad housekeeping
# transcripts, how CSI baselines (`primary`, `sibling`, `lineage`) resolve cell-type
# granularity, and how release-bound provenance is attached to every tibble.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/01_csi_baselines_and_marker_discovery.R

library(genular)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Inspect active atlas release provenance and account tier quota
rel <- genular_release()
cat(sprintf("Active Genular release: %s (%s)\n", rel$release_id, rel$version))
me <- genular_whoami()
cat(sprintf(
  "Account tier: %s (%s req / %ss, page limit: %s)\n",
  me$tier, me$rate_limit, me$rate_limit_period, me$page_limit
))

# 2. Fetch calibrated CSI cell-type associations for CD8A and export CSV locally
cd8a_assoc <- get_gene_associations("CD8A", context = "overall", baseline = "primary")
csv_path <- file.path(out_dir, "CD8A_csi_associations.csv")
scalar_cols <- vapply(cd8a_assoc, function(col) !is.list(col), logical(1))
utils::write.csv(cd8a_assoc[, scalar_cols, drop = FALSE], file = csv_path, row.names = FALSE)
cat(sprintf("Fetched %d CD8A CSI cell-type associations -> %s\n", nrow(cd8a_assoc), csv_path))

# 3. Compare CSI baselines (primary vs. sibling vs. lineage) on canonical immune markers
for (gene in c("CD8A", "FOXP3", "MS4A1")) {
  cat(sprintf("\n=== %s: CSI Cell Associations by Baseline ===\n", gene))
  for (bl in c("primary", "sibling", "lineage")) {
    tbl <- get_gene_associations(gene, context = "overall", baseline = bl, limit = 5L)
    cols <- intersect(c("cell_name", "cell_id", "score", "confidenceClass", "fdr_q"), names(tbl))
    cat(sprintf("\n  [%s baseline]\n", bl))
    print(head(tbl[, cols, drop = FALSE], 3L))
  }
}

# 3. Retrieve replicated Class A/B CSI markers for CD8+ alpha-beta T cells (CL0000625)
cd8_markers <- get_cell_markers("CL0000625", context = "overall", baseline = "primary", limit = 25L)
prov <- genular_provenance(cd8_markers)
cat("\n=== Top Replicated Markers for CD8+ alpha-beta T cell (CL0000625) ===\n")
cat(sprintf("Provenance: release=%s, version=%s\n", prov$release_id %||% "active", prov$version %||% "CSI"))

cls_col <- if ("confidenceClass" %in% names(cd8_markers)) "confidenceClass" else "confidence_class"
replicated <- if (cls_col %in% names(cd8_markers)) {
  cd8_markers[cd8_markers[[cls_col]] %in% c("A", "B"), , drop = FALSE]
} else {
  cd8_markers
}
show_cols <- intersect(c("symbol", "score", cls_col, "fdr_q", "cliffs_delta"), names(replicated))
print(head(replicated[, show_cols, drop = FALSE], 10L))

# 4. Optional publication-ready lollipop plot (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_csi_markers(
    replicated,
    top_n = 15L,
    title = "CD8+ alpha-beta T cell (CL0000625): Replicated CSI Markers"
  )
  fig_path <- file.path(out_dir, "01_cd8_t_cell_csi_markers_r.png")
  ggplot2::ggsave(fig_path, plot = p, width = 7.5, height = 5.2, dpi = 180, bg = "white")
  cat(sprintf("\nSaved figure: %s\n", fig_path))
}
