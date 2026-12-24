# Recipe 02: Calibrating Local Single-Cell Discoveries & Quantifying Cohort Delta-CSI Shift (Seurat).
#
# Stress-tests local differential-expression findings (`Seurat::FindAllMarkers()`) against
# Genular's replicated human Cell Significance Index (CSI) reference:
# 1. When `Seurat` and `SeuratObject` are installed (default), loads the bundled real 10x
#    PBMC subset (`SeuratObject::pbmc_small`), computes `Seurat::FindAllMarkers()`, and runs
#    `audit_seurat_markers()` (encrypted + 1-click crypto-shredded) to separate replicated
#    lineage anchors from technical/ambient confounders, alongside Cell Ontology mapping via
#    `annotate_seurat_clusters_csi()`.
# 2. If `Seurat` is not installed (or `GENULAR_USE_SYNTHETIC_DEMO=1`), falls back seamlessly
#    to a zero-dependency PBMC marker `data.frame` with spiked ambient/stress artifacts.
# 3. Inspects the curated 26-donor COVID-19 PBMC Delta-CSI benchmark to quantify genuine
#    disease-induced `+Delta-CSI` programs vs. conserved core cellular identity, and saves
#    Okabe-Ito colorblind-safe quadrant and Delta-CSI diagnostic figures.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/02_scanpy_seurat_csi_audit_and_annotation.R

library(genular)

out_dir <- "output"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

build_fallback_pbmc_markers <- function() {
  data.frame(
    cluster = c(rep("Cluster_CD8_T", 10L), rep("Cluster_B_Cell", 7L)),
    gene = c(
      "CD8A", "CD8B", "CD3D", "GZMH", "NKG7", "PRF1",
      "HBB", "MALAT1", "RPS27", "FOS",
      "MS4A1", "CD79A", "CD79B", "CD19", "BANK1",
      "HBA2", "MT-CO1"
    ),
    log2fc = c(
      3.4, 3.1, 2.9, 3.6, 3.3, 2.8,
      4.2, 2.6, 2.4, 2.7,
      3.8, 3.6, 3.2, 3.0, 2.9,
      3.9, 2.5
    ),
    pval_adj = c(
      1e-80, 1e-72, 1e-65, 1e-70, 1e-68, 1e-55,
      1e-95, 1e-50, 1e-45, 1e-48,
      1e-90, 1e-85, 1e-75, 1e-62, 1e-58,
      1e-88, 1e-40
    ),
    stringsAsFactors = FALSE
  )
}

use_seurat <- !identical(Sys.getenv("GENULAR_USE_SYNTHETIC_DEMO", "0"), "1") &&
  requireNamespace("Seurat", quietly = TRUE) &&
  requireNamespace("SeuratObject", quietly = TRUE)

if (use_seurat) {
  cat("=== 1. Real Seurat PBMC (`pbmc_small`) -> Genular CSI Audit & Annotation ===\n")
  env_tmp <- new.env(parent = emptyenv())
  utils::data("pbmc_small", package = "SeuratObject", envir = env_tmp)
  pbmc_legacy <- suppressWarnings(SeuratObject::UpdateSeuratObject(env_tmp$pbmc_small))
  pbmc <- SeuratObject::CreateSeuratObject(
    counts = SeuratObject::GetAssayData(pbmc_legacy, layer = "counts"),
    meta.data = pbmc_legacy@meta.data
  )
  pbmc <- Seurat::NormalizeData(pbmc, verbose = FALSE)
  Seurat::Idents(pbmc) <- pbmc$RNA_snn_res.1

  markers_df <- suppressWarnings(Seurat::FindAllMarkers(
    pbmc,
    only.pos = TRUE,
    min.pct = 0.1,
    logfc.threshold = 0.25,
    verbose = FALSE
  ))
  cat(sprintf(
    "Seurat (%s): %d genes x %d cells, FindAllMarkers returned %d positive markers across %d clusters\n",
    class(pbmc[["RNA"]])[1], nrow(pbmc), ncol(pbmc), nrow(markers_df), length(unique(markers_df$cluster))
  ))

  # Use context="overall" for fast consensus; pass e.g. "UBERON0000178|PATO0000461" for tissue-specific baselines
  audit_tbl <- audit_seurat_markers(
    pbmc,
    markers_df = markers_df,
    context = "overall",
    shred_after_fetch = TRUE
  )
  cat("\nMarker Audit quadrant breakdown:\n")
  print(table(audit_tbl$quadrant))

  cat("\n=== 2. Cell Ontology Annotation (written directly to pbmc@meta.data) ===\n")
  pbmc <- annotate_seurat_clusters_csi(
    pbmc,
    markers_df = markers_df,
    context = "overall",
    shred_after_fetch = TRUE
  )
  added <- grep("^genular_csi_", names(pbmc@meta.data), value = TRUE)
  cat("Added Seurat metadata columns (ready for DimPlot):", paste(added, collapse = ", "), "\n")
  print(unique(pbmc@meta.data[, c("RNA_snn_res.1", added), drop = FALSE]), row.names = FALSE)
  quad_title <- "Seurat PBMC (FindAllMarkers) Marker Audit vs. Genular CSI"
} else {
  cat("=== 1. Cluster Marker Audit (Zero-Dependency PBMC Marker Table) ===\n")
  markers <- build_fallback_pbmc_markers()
  audit_tbl <- audit_cluster_markers(
    markers,
    context = "overall",
    shred_after_fetch = TRUE
  )
  audit_cols <- intersect(
    c("cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "quadrant", "artifact_flag"),
    names(audit_tbl)
  )
  print(as.data.frame(audit_tbl[, audit_cols, drop = FALSE]), row.names = FALSE)

  cat("\n=== 2. Cell Ontology Annotation ===\n")
  anno_tbl <- annotate_clusters_csi(
    markers,
    context = "overall",
    shred_after_fetch = TRUE
  )
  anno_cols <- intersect(
    c("cluster", "assigned_cell_id", "assigned_cell_name", "confidence_tier", "calibrated_probability"),
    names(anno_tbl)
  )
  print(as.data.frame(anno_tbl[, anno_cols, drop = FALSE]), row.names = FALSE)
  quad_title <- "PBMC Cluster Marker Audit vs. Genular CSI"
}

# 3. Curated 26-donor COVID-19 PBMC Delta-CSI Shift benchmark preset
cat("\n=== 3. Reference Cohort Benchmark: 26-Donor COVID-19 PBMC Delta-CSI Shift ===\n")
preset <- get_cohort_preset("covid19_pbmc_donor_csi_shift")
s <- preset$summary %||% list()
cat(sprintf(
  "Donors=%s, Clusters=%s, Conserved core=%s, COVID-induced gains=%s, Loss of canonical=%s, Suspected artifacts=%s\n",
  s$n_donors %||% NA, s$n_clusters %||% NA, s$n_conserved_core %||% NA,
  s$n_cohort_induced_gain %||% NA, s$n_loss_of_canonical %||% NA, s$n_suspected_artifact %||% NA
))

comps <- preset$comparisons %||% list()
shift_df <- if (length(comps) > 0L) {
  do.call(rbind, lapply(comps, function(r) {
    data.frame(
      cluster = as.character(r$cluster %||% ""),
      symbol = as.character(r$symbol %||% ""),
      atlas_csi_score = as.numeric(r$atlas_csi_score %||% NA_real_),
      local_csi_score = as.numeric(r$local_csi_score %||% NA_real_),
      delta_csi = as.numeric(r$delta_csi %||% NA_real_),
      shift_class = as.character(r$shift_class %||% ""),
      shift_label = as.character(r$shift_label %||% ""),
      stringsAsFactors = FALSE
    )
  }))
} else {
  data.frame()
}

if (nrow(shift_df) > 0L) {
  gains <- shift_df[shift_df$shift_class == "cohort_induced_gain", , drop = FALSE]
  gains <- gains[order(-gains$delta_csi), , drop = FALSE]
  cat("\nTop COVID-19 cohort-induced (+Delta-CSI) programs:\n")
  print(head(gains[, c("cluster", "symbol", "atlas_csi_score", "local_csi_score", "delta_csi")], 8L), row.names = FALSE)
}

# 4. Save Okabe-Ito colorblind-safe diagnostic figures (requires ggplot2)
if (requireNamespace("ggplot2", quietly = TRUE)) {
  p1 <- plot_marker_audit_quadrant(audit_tbl, title = quad_title)
  f1 <- file.path(out_dir, "02_marker_audit_quadrant_r.png")
  ggplot2::ggsave(f1, plot = p1, width = 7.5, height = 5.2, dpi = 180, bg = "white")

  if (nrow(shift_df) > 0L) {
    p2 <- plot_cohort_csi_shift(shift_df, title = "26-Donor COVID-19 PBMC vs. Healthy Atlas Delta-CSI Shift")
    f2 <- file.path(out_dir, "02_covid19_delta_csi_shift_r.png")
    ggplot2::ggsave(f2, plot = p2, width = 7.5, height = 5.6, dpi = 180, bg = "white")
    cat(sprintf("\nSaved figures: %s, %s\n", f1, f2))
  }
}
