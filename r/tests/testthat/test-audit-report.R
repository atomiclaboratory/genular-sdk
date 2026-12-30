test_that(".prepare_markers_for_audit normalizes Seurat FindAllMarkers and Scanpy tables", {
  seurat_df <- data.frame(
    p_val = c(0, 0, 0, 0.5),
    avg_log2FC = c(3.1, 3.4, -2.1, 0.9),
    `pct.1` = c(0.92, 0.91, 0.10, 0.20),
    `pct.2` = c(0.08, 0.18, 0.75, 0.19),
    p_val_adj = c(1e-80, 1e-72, 1e-12, 0.65),
    cluster = c("0_Mono", "0_Mono", "0_Mono", "0_Mono"),
    gene = c("CD14", "ISG15", "DOWN1", "NONSIG1"),
    check.names = FALSE,
    stringsAsFactors = FALSE
  )

  prep <- genular:::.prepare_markers_for_audit(seurat_df)
  expect_identical(prep$source_tool, "seurat")
  expect_identical(prep$input_stats$n_raw_rows, 4L)
  expect_identical(prep$input_stats$n_filtered_rows, 2L)
  expect_setequal(prep$markers$gene, c("CD14", "ISG15"))
  expect_true(all(c("pct_in", "pct_out") %in% names(prep$markers)))

  # Scanpy rank_genes_groups_df format
  scanpy_df <- data.frame(
    group = c("B_Cell", "B_Cell"),
    names = c("MS4A1", "NEG2"),
    logfoldchanges = c(3.8, -1.5),
    pvals_adj = c(1e-90, 1e-10),
    pct_nz_group = c(0.93, 0.05),
    pct_nz_reference = c(0.02, 0.40),
    stringsAsFactors = FALSE
  )
  prep_sc <- genular:::.prepare_markers_for_audit(scanpy_df)
  expect_identical(prep_sc$source_tool, "scanpy")
  expect_identical(prep_sc$markers$gene, "MS4A1")

  # Seurat FindMarkers format with gene symbols in rownames
  rn_df <- data.frame(
    avg_log2FC = c(3.2, 2.8),
    p_val_adj = c(1e-40, 1e-30),
    row.names = c("CD8A", "GZMK")
  )
  prep_rn <- genular:::.prepare_markers_for_audit(rn_df)
  expect_setequal(prep_rn$markers$gene, c("CD8A", "GZMK"))
})

test_that("genular_audit_report S3 print and as.data.frame methods work cleanly", {
  rep <- structure(
    list(
      url = "https://genular.atomic-lab.org/audit/aud_0123456789abcdef",
      slug = "aud_0123456789abcdef",
      title = "COVID-19 PBMC Audit",
      password_protected = TRUE,
      retention = "90d",
      delta_csi_mode = "de_estimated",
      context = "overall",
      markers = tibble::tibble(cluster = "0_Mono", symbol = c("CD14", "ISG15"), delta_csi_est = c(6.9, 51.5)),
      clusters = tibble::tibble(cluster = "0_Mono", inferred_cell_name = "monocyte"),
      replicated = tibble::tibble(cluster = "0_Mono", symbol = "CD14"),
      cohort_specific = tibble::tibble(cluster = "0_Mono", symbol = "ISG15"),
      artifacts = tibble::tibble(),
      clean_markers = tibble::tibble(cluster = "0_Mono", symbol = c("CD14", "ISG15")),
      donor_shifts = NULL,
      summary = list(
        n_clusters = 1L,
        n_markers_audited = 2L,
        n_canonical_replicated = 1L,
        n_context_shifted_or_novel = 1L,
        n_technical_or_ambient_artifact = 0L,
        mean_purity_before = 70.0,
        mean_purity_after = 92.5
      ),
      provenance = list(release_id = "csi2_gold_full_uncapped_v2_8_r1")
    ),
    class = "genular_audit_report"
  )

  out <- capture.output(print(rep))
  joined <- paste(out, collapse = "\n")
  expect_match(joined, "aud_0123456789abcdef")
  expect_match(joined, "password-protected")
  expect_match(joined, "Purity 70.0% -> 92.5%")

  df <- as.data.frame(rep)
  expect_s3_class(df, "data.frame")
  expect_equal(nrow(df), 2L)
})
