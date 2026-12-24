# Recipe 11: CITE-seq / Flow Cytometry Antibody Panel Translator & Mouse Ortholog Audit.
#
# Translates a real-world 14-marker human PBMC spectral flow / CITE-seq antibody panel
# into canonical HGNC, Ensembl, and UniProt records. Explicitly flags multi-subunit
# complexes (CD3, CD16, HLA-DR), splice-isoform antibodies (CD45RA), live Leonore
# cytometry cohort coverage, and human-specific markers lacking 1:1 mouse/rat orthologs
# (such as neutrophil CD66b / CEACAM8) before preclinical mouse modeling.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/11_citeseq_flow_panel_and_mouse_ortholog_check.R

library(genular)

panel <- c(
  "CD3", "CD4", "CD8", "CD16", "CD19", "CD20", "CD25",
  "CD45RA", "CD56", "CD66b", "CD127", "PD-1", "HLA-DR", "4-1BB"
)

tbl <- translate_marker_panel(panel, as_tibble = TRUE)

cat("=== 1. Panel Translation Summary ===\n")
print(unlist(attr(tbl, "panel_summary")))

cat("\n=== 2. Antibody <-> RNA, Surface Topology, Leonore & Rodent Ortholog Table ===\n")
cols <- intersect(
  c("input_marker", "canonical_symbol", "uniprot_id", "multi_subunit_complex",
    "is_surfaceome", "top_cell_name", "peak_csi",
    "leonore_cohorts_count", "mgi_id", "preclinical_readiness"),
  names(tbl)
)
print(tbl[, cols, drop = FALSE], n = 20)

complexes <- tbl[isTRUE_vec <- vapply(tbl$multi_subunit_complex, isTRUE, logical(1)), , drop = FALSE]
if (nrow(complexes) > 0L) {
  cat("\n=== 3. Multi-Subunit Complexes (Do Not Map 1:1 to a Single Transcript) ===\n")
  print(complexes[, c("input_marker", "canonical_symbol", "warning"), drop = FALSE], n = 10)
}

no_mouse <- tbl[!vapply(tbl$has_mouse_ortholog, isTRUE, logical(1)), , drop = FALSE]
if (nrow(no_mouse) > 0L) {
  cat("\n=== 4. Human-Specific Targets Lacking Mouse Orthologs (Preclinical Warning) ===\n")
  print(no_mouse[, c("input_marker", "canonical_symbol", "preclinical_readiness", "warning"), drop = FALSE], n = 10)
}
