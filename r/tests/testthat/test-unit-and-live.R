test_that("API key masking, configuration, normalizers, cache, and igraph work offline", {
  secret <- "abcdef0123456789abcdef0123456789abcdef0123456789abcdef9999"
  expect_identical(genular_mask_key(NULL), "<unset>")
  expect_identical(genular_mask_key("short"), "***")
  masked <- genular_mask_key(secret)
  expect_identical(masked, "abcdef...9999")
  expect_false(grepl(secret, masked, fixed = TRUE))

  expect_identical(normalize_cell_id("CL:0000907"), "CL0000907")
  expect_identical(normalize_cell_id(" cl0000236 "), "CL0000236")
  expect_identical(normalize_disease_id("MONDO:0100096"), "MONDO0100096")

  ua <- genular:::.genular_user_agent()
  expect_true(grepl("^genular-r/[0-9]+\\.[0-9]+\\.[0-9]+ \\(R/[0-9]+\\.[0-9]+; ", ua))
  expect_true(grepl("\\+https://genular\\.atomic-lab\\.org\\)$", ua))

  old_cache_dir <- Sys.getenv("GENULAR_CACHE_DIR", unset = NA_character_)
  tmp_cache <- tempfile("gn_cache_")
  Sys.setenv(GENULAR_CACHE_DIR = tmp_cache)
  on.exit({
    if (is.na(old_cache_dir)) Sys.unsetenv("GENULAR_CACHE_DIR") else Sys.setenv(GENULAR_CACHE_DIR = old_cache_dir)
    unlink(tmp_cache, recursive = TRUE, force = TRUE)
  }, add = TRUE)

  info <- genular_cache_info()
  expect_s3_class(info, "tbl_df")
  expect_identical(genular_cache_clear(), 0L)

  if (requireNamespace("igraph", quietly = TRUE)) {
    fake_net <- structure(
      list(
        nodes = tibble::tibble(id = c("G1", "G2"), label = c("CD8A", "CD8B")),
        edges = tibble::tibble(source = "G1", target = "G2", score = 999),
        provenance = list(release_id = "csi2_gold_full_r1", version = "CSI2.6.0")
      ),
      class = c("genular_network", "list")
    )
    g <- as_igraph(fake_net)
    expect_s3_class(g, "igraph")
    expect_equal(igraph::vcount(g), 2L)
    expect_equal(igraph::ecount(g), 1L)
  }

  # Verify graceful failure when the API host is unreachable (CRAN Internet policy)
  old_url <- genular_base_url()
  old_timeout <- genular:::.genular_env$timeout
  old_retries <- genular:::.genular_env$max_retries
  old_cache_flag <- genular:::.genular_env$enable_cache
  on.exit({
    genular_auth(
      base_url = old_url,
      timeout = old_timeout,
      max_retries = old_retries,
      enable_cache = old_cache_flag,
      persist_renviron = FALSE
    )
  }, add = TRUE)
  genular_auth(
    base_url = "http://127.0.0.1:1",
    timeout = 2,
    max_retries = 0L,
    enable_cache = FALSE,
    persist_renviron = FALSE
  )
  expect_error(genular_overview(use_cache = FALSE), class = "genular_connection_error")
})

test_that("live CSI API domains, Seurat, SingleCellExperiment, and ggplot2 bridges succeed", {
  api_key <- trimws(Sys.getenv("GENULAR_API_KEY", unset = ""))
  skip_if_not(nzchar(api_key), "GENULAR_API_KEY not set; skipping live server integration tests.")

  who <- genular_whoami()
  expect_true(who$valid)
  expect_gt(who$rate_limit, 0L)

  rel <- genular_release()
  expect_true(startsWith(as.character(rel$release_id[1]), "csi2_"))
  expect_true(startsWith(as.character(rel$version[1]), "CSI"))

  # Genes, Multi-Omic, Archival, Bundle
  cd8 <- get_gene_associations("CD8A", limit = 10L)
  expect_s3_class(cd8, "genular_tbl")
  expect_gt(nrow(cd8), 0L)
  expect_identical(genular_provenance(cd8)$release_id, as.character(rel$release_id[1]))

  mo <- get_gene_multiomic("TP53")
  expect_identical(mo$symbol, "TP53")
  expect_equal(mo$geneId, 7157L)

  arch <- lookup_archival_csi("CD8A", cell_id = "CL0000907", limit = 5L)
  expect_gt(nrow(arch), 0L)

  bdir <- download_gene_bundle("CD8A", dest = tempfile("bundle_"), extract = TRUE)
  expect_true(file.exists(file.path(bdir, "manifest.json")))
  expect_true(file.exists(file.path(bdir, "gene_metadata.json")))
  expect_true(file.exists(file.path(bdir, "reproduce_analysis.R")))
  expect_true(file.exists(file.path(bdir, "reproduce_analysis.py")))
  expect_false(file.exists(file.path(bdir, "csi2_associations.csv")))

  # Cells, GMT, Plasticity, Target Search, Diseases, Pathways, Interactome
  mk <- get_cell_markers("CL0000907", limit = 10L)
  expect_gt(nrow(mk), 0L)

  plast <- analyze_cell_plasticity(
    "CL0000625",
    c("UBERON0000178|PATO0000461", "UBERON0000178|MONDO0100096"),
    top_n = 8L
  )
  expect_true(is.list(plast$heatmap))

  audit <- audit_gene_safety("ERBB2")
  expect_identical(audit$status, "success")
  dd <- drilldown_organ_safety("ERBB2", "lung_respiratory")
  expect_gt(nrow(dd), 0L)

  cmp <- compare_diseases("MONDO0100096", "PATO0000461", limit = 10L)
  expect_gt(nrow(cmp), 0L)

  if (requireNamespace("ggplot2", quietly = TRUE)) {
    expect_s3_class(plot_csi_markers(mk, top_n = 8L), "ggplot")
    expect_s3_class(plot_organ_safety(audit), "ggplot")
    expect_s3_class(plot_plasticity_heatmap(plast), "ggplot")
    expect_s3_class(plot_disease_comparison(cmp, top_n = 8L), "ggplot")
  }

  # Real Seurat v5 + SingleCellExperiment single-cell cluster annotation & deconvolution
  if (requireNamespace("Seurat", quietly = TRUE) &&
      requireNamespace("SeuratObject", quietly = TRUE) &&
      requireNamespace("SingleCellExperiment", quietly = TRUE) &&
      requireNamespace("Matrix", quietly = TRUE)) {
    b_genes <- c("MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5")
    t_genes <- c("CD8A", "CD8B", "GZMB", "PRF1", "NKG7", "CD3D")
    m_genes <- c("CD14", "LYZ", "S100A8", "S100A9", "FCN1", "VCAN")
    all_genes <- c(b_genes, t_genes, m_genes)

    set.seed(42)
    mat <- matrix(rpois(length(all_genes) * 30L, lambda = 1), nrow = length(all_genes), ncol = 30L)
    mat[1:6, 1:10] <- mat[1:6, 1:10] + 15L
    mat[7:12, 11:20] <- mat[7:12, 11:20] + 15L
    mat[13:18, 21:30] <- mat[13:18, 21:30] + 15L
    rownames(mat) <- all_genes
    colnames(mat) <- paste0("Cell_", seq_len(30L))
    cl_vec <- factor(rep(c("C0_B", "C1_CD8", "C2_Mono"), each = 10L))
    names(cl_vec) <- colnames(mat)

    seu <- suppressWarnings(SeuratObject::CreateSeuratObject(counts = Matrix::Matrix(mat, sparse = TRUE)))
    SeuratObject::Idents(seu) <- cl_vec
    seu <- annotate_seurat_clusters(seu, top_n = 6L)
    seu <- score_seurat_csi(seu, cell_ids = c("CL0000236", "CL0000907"), top_n = 25L)

    expect_true("genular_cell_type" %in% colnames(seu[[]]))
    expect_true(grepl("b cell|b lineage", tolower(seu[[]]$genular_cell_type[1])))
    expect_gt(mean(seu[[]]$csi_CL0000236[1:10]), mean(seu[[]]$csi_CL0000236[11:20]))
    expect_identical(SeuratObject::Misc(seu, "genular")$provenance$release_id, as.character(rel$release_id[1]))

    sce <- SingleCellExperiment::SingleCellExperiment(
      assays = list(logcounts = mat),
      colData = data.frame(cluster = as.character(cl_vec), row.names = colnames(mat))
    )
    sce <- annotate_sce_clusters(sce, cluster_col = "cluster", top_n = 6L)
    expect_true("genular_cell_id" %in% colnames(SummarizedExperiment::colData(sce)))
    expect_identical(S4Vectors::metadata(sce)$genular$provenance$release_id, as.character(rel$release_id[1]))

    dec <- deconvolve_bulk(sce, max_results = 5L)
    expect_gt(nrow(dec), 0L)
  }
})
