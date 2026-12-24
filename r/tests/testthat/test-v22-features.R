test_that("v2.2.0 tissue normalizer and auth-scoped cache isolation work offline", {
  expect_equal(normalize_tissue_id("UBERON:0002048"), "UBERON0002048")
  expect_equal(normalize_tissue_id(" uberon0000178 "), "UBERON0000178")
  expect_equal(
    normalize_tissue_id("UBERON0002048|MONDO0100096"),
    "UBERON0002048|MONDO0100096"
  )

  k_anon <- genular:::.make_cache_hash(
    base_url = "https://genular.atomic-lab.org",
    method = "GET",
    path = "/api/v1/drug/CHEMBL941",
    query = NULL,
    body = NULL,
    release_tag = "r1",
    auth_scope = "anon"
  )
  k_member <- genular:::.make_cache_hash(
    base_url = "https://genular.atomic-lab.org",
    method = "GET",
    path = "/api/v1/drug/CHEMBL941",
    query = NULL,
    body = NULL,
    release_tag = "r1",
    auth_scope = "key:0123456789abcdef"
  )
  expect_false(identical(k_anon, k_member))
})

test_that("live v2.2.0 workflows work end-to-end across all new Genular domains", {
  live_key <- trimws(Sys.getenv("GENULAR_API_KEY", unset = ""))
  live_url <- trimws(Sys.getenv("GENULAR_BASE_URL", unset = "https://genular.atomic-lab.org"))
  skip_if(!nzchar(live_key), "Set GENULAR_API_KEY to run live Genular R v2.2.0 workflow tests.")

  tmp_cache <- tempfile("genular_r_v22_cache_")
  dir.create(tmp_cache, recursive = TRUE, showWarnings = FALSE)
  old_cache_dir <- Sys.getenv("GENULAR_CACHE_DIR", unset = NA_character_)
  old_key <- Sys.getenv("GENULAR_API_KEY", unset = NA_character_)
  on.exit({
    if (is.na(old_cache_dir)) Sys.unsetenv("GENULAR_CACHE_DIR") else Sys.setenv(GENULAR_CACHE_DIR = old_cache_dir)
    if (is.na(old_key)) Sys.unsetenv("GENULAR_API_KEY") else Sys.setenv(GENULAR_API_KEY = old_key)
    unlink(tmp_cache, recursive = TRUE, force = TRUE)
  }, add = TRUE)
  Sys.setenv(GENULAR_CACHE_DIR = tmp_cache)

  # 1. Guest call -> teaser payload + 403 auth_required on dose simulator
  Sys.setenv(GENULAR_API_KEY = "")
  genular_auth(api_key = "", base_url = live_url, enable_cache = TRUE)
  guest_drug <- get_drug_profile("CHEMBL941")
  expect_true(isTRUE(guest_drug$available))
  expect_false(isTRUE(guest_drug$access$authenticated))
  expect_true(isTRUE(guest_drug$dose_simulation$locked))

  err <- tryCatch(
    {
      simulate_drug_dose("CHEMBL941", pC = 6.5)
      NULL
    },
    genular_auth_error = function(e) e
  )
  expect_true(inherits(err, "genular_auth_error"))
  expect_equal(err$status_code, 403L)
  expect_equal(err$reason, "drug_dose_simulator")

  # 2. Authenticate -> same cache directory must NOT return stale guest teaser
  Sys.setenv(GENULAR_API_KEY = live_key)
  genular_auth(api_key = live_key, base_url = live_url, enable_cache = TRUE)

  member_drug <- get_drug_profile("CHEMBL941")
  expect_true(isTRUE(member_drug$available))
  expect_true(isTRUE(member_drug$access$authenticated))
  expect_false(isTRUE(member_drug$dose_simulation$locked))
  expect_gt(length(member_drug$targets), 5L)

  # 3. Therapeutics & State Restoration workflow
  expect_true(isTRUE(get_modulation_status()$available))
  expect_true(isTRUE(get_modulation_benchmark()$available))
  drugs_tbl <- list_drugs(search = "imatinib", per_page = 5L)
  expect_true(tibble::is_tibble(drugs_tbl) && nrow(drugs_tbl) >= 1L)
  eco_tbl <- list_restoration_ecosystems(search = "influenza", per_page = 5L)
  expect_true(tibble::is_tibble(eco_tbl) && nrow(eco_tbl) >= 1L)

  plan <- compute_state_restoration("MONDO0005812", tissue_id = "UBERON0000178", max_drugs = 10L)
  expect_true(isTRUE(plan$available))
  expect_true(isTRUE(plan$access$authenticated))
  tier1 <- get_restoration_drugs("MONDO0005812", tissue_id = "UBERON0000178", max_drugs = 10L)
  expect_true(tibble::is_tibble(tier1) && nrow(tier1) >= 3L)

  sim <- simulate_drug_dose(tier1$chembl_id[1], pC = 6.5)
  expect_true(isTRUE(sim$available))
  expect_equal(length(sim$organs), 12L)

  mod <- get_gene_modality("EGFR")
  expect_true(isTRUE(mod$available))
  expect_false(isTRUE(mod$locked))
  expect_gt(length(mod$drugs), 0L)

  # 4. Expression Explorer workflow
  expect_true(isTRUE(get_expression_status()$available))
  expect_gt(nrow(search_expression_genes("CD8A", limit = 5L)), 0L)
  expect_gt(nrow(search_expression_cells("T cell", limit = 5L)), 0L)
  expect_gt(nrow(search_expression_studies("covid", limit = 5L)), 0L)

  dot_tbl <- query_expression_dotplot(
    c("CD3D", "CD8A", "MS4A1", "NKG7"),
    tissue = "UBERON0000178",
    max_cell_types = 10L
  )
  expect_true(tibble::is_tibble(dot_tbl) && nrow(dot_tbl) > 0L)
  expect_true(all(c("cell_id", "symbol", "pct", "expr_all", "csi") %in% names(dot_tbl)))

  dp <- get_expression_dot_profile("CD8A", "CL0000907")
  expect_equal(dp$status, "success")
  expect_gt(length(dp$organs), 0L)

  # 5. Tissues + Pathway Disease Rewiring
  expect_gt(nrow(list_tissues(search = "lung", limit = 5L)), 0L)
  expect_gt(nrow(suggest_tissues("blood", limit = 5L)), 0L)
  tdet <- get_tissue_details("UBERON0002048", limit = 25L)
  expect_equal(tdet$tissue$cleanId, "UBERON0002048")
  trw <- get_tissue_disease_rewiring("UBERON0002048", "MONDO0100096")
  expect_gt(trw$matchedCellCount, 0L)
  tcmp <- compare_tissues("UBERON0002048", "UBERON0000178", limit = 15L)
  expect_true(tibble::is_tibble(tcmp) && nrow(tcmp) > 0L)
  pwrw <- get_pathway_disease_rewiring("R-HSA-168256", "MONDO0100096")
  expect_gt(pwrw$matchedCellCount, 0L)

  # 6. Cross-Axis Discovery Atlases
  expect_true(isTRUE(get_discovery_status()$available))
  expect_gt(nrow(get_organ_plasticity_atlas(as_tibble = TRUE)), 0L)
  macro <- get_cell_organ_plasticity("CL0000235")
  expect_true(isTRUE(macro$available))
  expect_false(isTRUE(macro$locked))
  expect_gt(nrow(get_pan_disease_atlas(as_tibble = TRUE)), 0L)
  cov_conv <- get_disease_convergence("MONDO0100096")
  expect_true(isTRUE(cov_conv$available))
  expect_false(isTRUE(cov_conv$locked))

  # 7. Proteome x CSI
  expect_true(isTRUE(get_proteome_status()$ready))
  expect_equal(get_proteome_gene("EGFR")$status, "success")
  expect_gt(nrow(map_proteome_peptides(c("MELAALCRWGLLLALLPPGA"), as_tibble = TRUE)), 0L)
  expect_gt(nrow(get_proteome_domains(query = "kinase", limit = 10L)), 0L)
  expect_equal(get_proteome_joint_space(limit_pairs = 5L)$status, "success")

  # 8. Incremental additions: Target Search sc-verify + benchmark, hierarchy map, dataset provenance
  q_tbl <- get_address_quota()
  expect_true(isTRUE(q_tbl$authenticated[1]))
  expect_true(isTRUE(q_tbl$unlimited[1]))
  expect_equal(get_address_benchmark_summary()$status, "success")
  sc_ver <- verify_cell_address_single_cell(c("CD8A", "CD3D"), gate_type = "AND", cell_id = "CL0000907")
  expect_equal(sc_ver$status, "success")
  expect_gt(get_cell_hierarchy_map()$scored_count, 100L)
  expect_gt(nrow(get_dataset_provenance(entity_type = "gene", entity_id = "925", limit = 5L)), 0L)
})
