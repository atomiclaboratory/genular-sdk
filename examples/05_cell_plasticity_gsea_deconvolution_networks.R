# Recipe 05: Cross-Organ Cell Plasticity, CSI GMT Signatures, Bulk Deconvolution & PPI Networks.
#
# Demonstrates four everyday downstream computational immunology workflows:
# 1. Cross-organ transcriptional plasticity of human tissue macrophages (`CL0000235`) across
#    Healthy Lung, Ileum, Liver, and Kidney, plus the 12-organ macrophage plasticity atlas.
# 2. Evidence-tiered `.gmt` gene-set export ready for `fgsea` / `clusterProfiler`.
# 3. CSI-weighted bulk RNA-seq deconvolution benchmarked on a ground-truth 3-lineage mixture.
# 4. Contextual STRING protein-protein interaction network contrasting CD8+ T vs. B cells.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/05_cell_plasticity_gsea_deconvolution_networks.R

library(genular)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# 1. Cross-organ transcriptional plasticity of tissue macrophages (CL0000235)
cat("=== 1. Cross-Organ Plasticity: Human Tissue Macrophage (CL0000235) ===\n")
mac_contexts <- c(
  "UBERON0002048|PATO0000461",  # Lung + Healthy
  "UBERON0002116|PATO0000461",  # Ileum + Healthy
  "UBERON0002107|PATO0000461",  # Liver + Healthy
  "UBERON0002113|PATO0000461"   # Kidney + Healthy
)
plasticity <- analyze_cell_plasticity("CL0000235", contexts = mac_contexts, top_n = 25L)
hm <- plasticity$heatmap %||% list()
cat(sprintf("Plasticity matrix: %d organ-variable genes x %d organs\n", length(hm$y), length(hm$x)))

mac_org <- get_cell_organ_plasticity("CL0000235")
cat(sprintf(
  "Macrophage (CL0000235) organ plasticity atlas: %s organ systems, plasticity_index=%s, surface_zip_codes=%s\n",
  mac_org$n_organ_systems %||% NA, mac_org$plasticity_index %||% NA, mac_org$n_surface_zip_codes %||% NA
))

# 2. Export evidence-tiered immune lineage GMT gene sets for GSEA (`fgsea` / `clusterProfiler`)
cat("\n=== 2. Export CSI Immune Lineage GMT Signatures ===\n")
immune_cells <- c("CL0000625", "CL0000236", "CL0000623", "CL0000235")
gmt_path <- file.path(out_dir, "05_immune_csi_signatures_r.gmt")
gmts <- as_gmt(immune_cells, top_n = 40L, file = gmt_path)
for (nm in names(gmts)) {
  genes <- gmts[[nm]]
  cat(sprintf("  %-20s (%d genes): %s\n", nm, length(genes), paste(head(genes, 6L), collapse = ", ")))
}
cat(sprintf("Saved GMT file: %s\n", gmt_path))

# 3. CSI-weighted bulk RNA-seq deconvolution on a ground-truth 3-lineage synthetic mixture
# Tip: On full multi-sample bulk/pseudobulk transcriptomes (>500 genes), subtract per-gene
# cross-sample means (`pmax(0, mat - rowMeans(mat))`) before calling `deconvolve_bulk()` so
# shared pan-tissue housekeeping transcripts do not dominate lineage support.
cat("\n=== 3. CSI-Weighted Bulk Deconvolution (Ground-Truth Verification) ===\n")
set.seed(42L)
all_genes <- sort(unique(unlist(gmts[c("CL0000625_overall", "CL0000236_overall", "CL0000235_overall")])))
bulk_mat <- matrix(
  stats::runif(length(all_genes) * 3L, min = 0.1, max = 0.4),
  nrow = length(all_genes),
  ncol = 3L,
  dimnames = list(all_genes, c("Sample_CD8_T", "Sample_B_Cell", "Sample_Macrophage"))
)
bulk_mat[head(gmts[["CL0000625_overall"]], 30L), "Sample_CD8_T"] <-
  bulk_mat[head(gmts[["CL0000625_overall"]], 30L), "Sample_CD8_T"] + 8.0
bulk_mat[head(gmts[["CL0000236_overall"]], 30L), "Sample_B_Cell"] <-
  bulk_mat[head(gmts[["CL0000236_overall"]], 30L), "Sample_B_Cell"] + 8.0
bulk_mat[head(gmts[["CL0000235_overall"]], 30L), "Sample_Macrophage"] <-
  bulk_mat[head(gmts[["CL0000235_overall"]], 30L), "Sample_Macrophage"] + 8.0

deconv <- deconvolve_bulk(bulk_mat, context = "overall", max_results = 5L)
for (sample_name in c("Sample_CD8_T", "Sample_B_Cell", "Sample_Macrophage")) {
  sub <- deconv[deconv$sample == sample_name, , drop = FALSE]
  cat(sprintf("\n  Top deconvolved lineages for %s:\n", sample_name))
  print(head(as.data.frame(sub[, c("cell_id", "cell_name", "weighted_marker_support", "matched_gene_count")]), 2L), row.names = FALSE)
}

# 4. Contextual STRING PPI network contrasting CD8+ T cells vs. B cells
cat("\n=== 4. Contextual STRING PPI Network: CD8A (CD8+ T vs. B Cell) ===\n")
net <- get_contextual_network(
  "CD8A",
  target_cell = "CL0000625",
  baseline_cell = "CL0000236",
  interaction_source = "STRING",
  max_top_genes = 15L
)
cat(sprintf("Contextual network: %d nodes, %d STRING edges\n", nrow(net$nodes), nrow(net$edges)))
if (requireNamespace("igraph", quietly = TRUE)) {
  g <- as_igraph(net)
  deg <- sort(igraph::degree(g), decreasing = TRUE)
  top_ids <- names(head(deg, 6L))
  labels <- igraph::vertex_attr(g, "label", index = top_ids)
  csi_t <- igraph::vertex_attr(g, "csiTarget", index = top_ids)
  roles <- igraph::vertex_attr(g, "moduleRole", index = top_ids)
  hubs_txt <- vapply(seq_along(top_ids), function(i) {
    lbl <- if (!is.null(labels) && !is.na(labels[i]) && nzchar(labels[i])) labels[i] else top_ids[i]
    sprintf("%s (deg=%d, CSI=%s, role=%s)", lbl, deg[[top_ids[i]]], csi_t[i] %||% "NA", roles[i] %||% "NA")
  }, character(1))
  cat("Top contextual PPI hubs:", paste(hubs_txt, collapse = "; "), "\n")
}

# 5. Save cross-organ macrophage plasticity heatmap (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p <- plot_plasticity_heatmap(plasticity, title = "Human Tissue Macrophage (CL0000235): Cross-Organ CSI Plasticity")
  fig_path <- file.path(out_dir, "05_macrophage_organ_plasticity_heatmap_r.png")
  ggplot2::ggsave(fig_path, plot = p, width = 7.2, height = 6.8, dpi = 180, bg = "white")
  cat(sprintf("\nSaved figure: %s\n", fig_path))
}
