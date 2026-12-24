test_that("v2.3.0 workflow input validation guards empty and invalid parameters", {
  expect_error(harmonize_gene_ids(character(0)), class = "genular_validation_error")
  expect_error(triage_genes("ERBB2", ranking_mode = "invalid_mode"), class = "genular_validation_error")
  expect_error(locus_to_cells(), class = "genular_validation_error")
  expect_error(phenotype_to_cells("HP:0002721", match_mode = "bad"), class = "genular_validation_error")
  expect_error(translate_marker_panel(character(0)), class = "genular_validation_error")
  expect_error(infer_proteome_cell_origin(character(0)), class = "genular_validation_error")
  expect_error(annotate_proteomics_table(data.frame(a = "P02768"), id_col = "missing"), class = "genular_validation_error")
  expect_error(verify_trimodal_genes(character(0)), class = "genular_validation_error")
})

test_that("live API tests for all six v2.3.0 workflows + Seurat harmonization bridge", {
  skip_if(!nzchar(Sys.getenv("GENULAR_API_KEY")), "GENULAR_API_KEY not set")
  genular_auth(api_key = Sys.getenv("GENULAR_API_KEY"), persist_renviron = FALSE)

  # 1. Harmonize messy IDs
  h <- harmonize_gene_ids(
    c("ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "2-Sep", "MGI:95410", "CD16", "CD66b"),
    use_cache = FALSE
  )
  expect_s3_class(h, "genular_tbl")
  by_in <- stats::setNames(h$symbol, h$input)
  expect_equal(unname(by_in["ENSG00000141736.16"]), "ERBB2")
  expect_equal(unname(by_in["C10orf54"]), "VSIR")
  expect_equal(unname(by_in["CD20"]), "MS4A1")
  expect_equal(unname(by_in["1-Mar"]), "MARCHF1")
  expect_equal(unname(by_in["2-Sep"]), "SEPTIN2")
  expect_equal(unname(by_in["MGI:95410"]), "ERBB2")
  expect_equal(unname(by_in["CD66b"]), "CEACAM8")

  # 2. Triage with convergence
  tri <- triage_genes(
    c("ERBB2", "MS4A1", "CD8A", "TP53", "BTK"),
    ranking_mode = "therapeutic_target",
    include_convergence = TRUE,
    use_cache = FALSE
  )
  expect_equal(nrow(tri$genes), 5L)
  expect_gt(nrow(tri$cell_convergence), 0L)

  # 3. Proteomics table annotation & cell-of-origin enrichment
  prot_df <- data.frame(
    Protein.Group = c(
      "P02768;P02768-2", "P04114", "P02671", "P01009", "P02741",
      "sp|P01732|CD8A_HUMAN", "P10144", "P14222"
    ),
    log2FC = c(3.6, 2.9, 2.5, 2.2, 4.1, 2.8, 3.3, 3.0),
    stringsAsFactors = FALSE
  )
  ann <- annotate_proteomics_table(prot_df, id_col = "Protein.Group", value_col = "log2FC", use_cache = FALSE)
  expect_equal(nrow(ann$annotated), 8L)
  expect_gt(nrow(ann$cell_origins), 0L)
  expect_true(any(grepl("hepatocyte", tolower(utils::head(ann$cell_origins$cell_name, 5L)))))

  # 4. Genomic locus & HPO phenotypes
  loc <- locus_to_cells("chr17:39500000-40000000", protein_coding_only = TRUE, use_cache = FALSE)
  expect_true("ERBB2" %in% loc$genes$symbol)
  expect_gt(nrow(loc$cell_convergence), 0L)

  hpo <- phenotype_to_cells(c("HP:0002721", "HP:0001875"), use_cache = FALSE)
  expect_gt(nrow(hpo$genes), 50L)
  expect_gt(nrow(hpo$cell_convergence), 0L)

  # 5. Tri-modal cross-platform verification
  eco_st <- get_ecosystem_status(use_cache = FALSE)
  expect_true(isTRUE(eco_st$available))
  eco <- verify_trimodal_genes(c("CD8A", "MS4A1", "ERBB2"), use_cache = FALSE)
  expect_equal(nrow(eco), 3L)

  # 6. CITE-seq / flow panel & mouse ortholog readiness
  pan <- translate_marker_panel(c("CD3", "CD16", "CD20", "CD66b", "PD-1", "HLA-DR"), use_cache = FALSE)
  expect_equal(nrow(pan), 6L)
  row_66b <- pan[pan$input_marker == "CD66b", , drop = FALSE]
  expect_equal(row_66b$canonical_symbol[1], "CEACAM8")
  expect_false(isTRUE(row_66b$has_mouse_ortholog[1]))

  # 7. Seurat harmonization bridge (if SeuratObject is installed)
  if (requireNamespace("SeuratObject", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
    mat <- Matrix::Matrix(
      matrix(c(3, 2, 5, 1, 1, 4, 0, 2), nrow = 4, ncol = 2,
             dimnames = list(c("HER2", "ENSG00000141736.16", "C10orf54", "CD20"), c("cell1", "cell2"))),
      sparse = TRUE
    )
    sobj <- SeuratObject::CreateSeuratObject(counts = mat)
    clean_obj <- harmonize_seurat_genes(sobj, use_cache = FALSE)
    expect_equal(rownames(clean_obj), c("ERBB2", "VSIR", "MS4A1"))
    new_counts <- SeuratObject::LayerData(clean_obj, layer = "counts")
    expect_equal(as.numeric(new_counts["ERBB2", ]), c(5, 5))
  }
})
