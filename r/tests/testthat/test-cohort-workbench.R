test_that("local donor pseudobulk summarizer computes CP10K and detection counts without network", {
  set.seed(42)
  genes <- c("CD8A", "GZMB", "MS4A1", "CD79A", "CD14", "S100A8")
  mat <- matrix(rpois(6 * 60, lambda = 1), nrow = 6, dimnames = list(genes, paste0("c", 1:60)))
  mat[1:2, 1:30] <- mat[1:2, 1:30] + 20
  mat[3:4, 31:60] <- mat[3:4, 31:60] + 20
  donors <- rep(c("D1", "D2", "D3"), length.out = 60)
  clusters <- c(rep("CD8_T", 30), rep("B_Cell", 30))

  pb <- genular:::.extract_donor_pseudobulk_from_matrix(mat, donors, clusters, min_cells = 5L)
  expect_true(all(c("donor_id", "cluster", "gene", "mean_cp10k", "n_detected", "n_cells") %in% names(pb)))
  expect_equal(length(unique(pb$donor_id)), 3L)
  expect_equal(length(unique(pb$cluster)), 2L)
})

test_that("live Cohort CSI presets, quota, and encrypted workflows work end-to-end", {
  base_url <- Sys.getenv("GENULAR_LIVE_BASE_URL", "")
  skip_if(!nzchar(base_url), "Set GENULAR_LIVE_BASE_URL to run live Cohort CSI tests")

  old_url <- genular_base_url()
  old_key <- genular_api_key()
  on.exit({
    genular_auth(api_key = old_key, base_url = old_url, persist_renviron = FALSE)
  }, add = TRUE)

  # 1. Guest access to free curated reference presets
  saved_env_key <- Sys.getenv("GENULAR_API_KEY", "")
  Sys.unsetenv("GENULAR_API_KEY")
  genular_auth(api_key = "", base_url = base_url, persist_renviron = FALSE)
  presets <- cohort_presets()
  expect_equal(nrow(presets), 3L)
  p1 <- get_cohort_preset("pbmc_immune_10x_audit")
  expect_equal(p1$workflow, "marker_audit")
  q_guest <- cohort_quota()
  expect_false(isTRUE(q_guest$can_submit_jobs))
  if (nzchar(saved_env_key)) Sys.setenv(GENULAR_API_KEY = saved_env_key)

  api_key <- Sys.getenv("GENULAR_API_KEY", "")
  skip_if(!nzchar(api_key), "Set GENULAR_API_KEY to run authenticated Cohort CSI workflow tests")

  # 2. Authenticated Marker Audit + Ontology Annotator + Donor CSI + Crypto-Shred
  genular_auth(api_key = api_key, base_url = base_url, persist_renviron = FALSE)
  q_auth <- cohort_quota()
  expect_true(isTRUE(q_auth$authenticated))
  expect_true(isTRUE(q_auth$can_submit_jobs))

  markers_df <- data.frame(
    cluster = c(rep("CD8_T", 5), rep("B_Cell", 4)),
    gene = c("CD8A", "CD8B", "GZMB", "HBB", "RPS12", "MS4A1", "CD79A", "BANK1", "MT-CO1"),
    avg_log2FC = c(3.6, 3.2, 2.9, 1.8, 1.4, 3.8, 3.5, 2.8, 1.5),
    p_val_adj = rep(1e-20, 9),
    stringsAsFactors = FALSE
  )

  audit_tbl <- audit_cluster_markers(
    markers_df,
    retention_ttl = "1h",
    passphrase = "RTestZkPassphrase!2026",
    shred_after_fetch = TRUE
  )
  expect_true(nrow(audit_tbl) >= 8L)
  expect_true("technical_or_ambient_artifact" %in% audit_tbl$quadrant)

  ann_tbl <- annotate_clusters_csi(markers_df, retention_ttl = "1h", shred_after_fetch = TRUE)
  expect_equal(nrow(ann_tbl), 2L)
  expect_true(all(nzchar(ann_tbl$assigned_cell_id)))

  pb_df <- data.frame(
    donor_id = rep(c("D1", "D2", "D3"), times = 8),
    cluster = rep(c(rep("CD8_T", 12), rep("B_Cell", 12))),
    gene = rep(c("CD8A", "GZMB", "ISG15", "MS4A1", "CD8A", "GZMB", "ISG15", "MS4A1"), each = 3),
    mean_cp10k = c(
      40, 38, 44, 35, 32, 39, 55, 50, 60, 0.1, 0.0, 0.1,
      0.1, 0.0, 0.1, 0.0, 0.1, 0.0, 1.0, 0.8, 1.2, 58, 52, 61
    ),
    n_detected = c(
      95, 90, 98, 82, 78, 88, 96, 92, 99, 1, 0, 1,
      1, 0, 1, 0, 1, 0, 5, 4, 6, 102, 98, 106
    ),
    n_cells = rep(110L, 24),
    stringsAsFactors = FALSE
  )
  shift_tbl <- score_cohort_csi(pb_df, retention_ttl = "1h", shred_after_fetch = TRUE)
  expect_true(nrow(shift_tbl) >= 6L)
  expect_true("delta_csi" %in% names(shift_tbl))
})
