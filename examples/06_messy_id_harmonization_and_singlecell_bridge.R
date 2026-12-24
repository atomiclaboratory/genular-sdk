# Recipe 06: Universal Messy-ID Harmonization & Seurat Single-Cell Bridge.
#
# Demonstrates batch-resolving heterogeneous real-world identifiers (versioned Ensembl IDs,
# obsolete HGNC symbols, CD/protein aliases, UniProt FASTA headers & isoforms, MANE RefSeq,
# mouse MGI orthologs, multi-subunit complexes, and Excel date-corrupted gene names) into
# canonical human records, followed by harmonized sparse Seurat matrix cleanup.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/06_messy_id_harmonization_and_singlecell_bridge.R

library(genular)

messy_ids <- c(
  "ENSG00000141736.16",      # Versioned Ensembl gene ID (ERBB2)
  "C10orf54",                # Obsolete HGNC symbol (VSIR / VISTA)
  "MARCH1",                  # Obsolete HGNC symbol (MARCHF1)
  "CD20",                    # CD designation (MS4A1)
  "HER2",                    # Protein alias (ERBB2)
  "P04626",                  # Primary UniProt accession (ERBB2)
  "sp|P01732|CD8A_HUMAN",    # Swiss-Prot FASTA header (CD8A)
  "P04626-2",                # UniProt splice isoform suffix (ERBB2)
  "NM_004448.4",             # MANE Select RefSeq transcript (ERBB2)
  "MGI:95410",               # Mouse MGI ortholog ID (ERBB2)
  "HGNC:7315",               # Official HGNC ID (MS4A1)
  "7157",                    # NCBI Entrez Gene ID (TP53)
  "1-Mar",                   # Excel date-mangled gene (MARCHF1)
  "2-Sep",                   # Excel date-mangled gene (SEPTIN2)
  "CD16",                    # Multi-subunit / paralog antibody complex (FCGR3A/FCGR3B)
  "CD66b",                   # Neutrophil CD alias lacking mouse ortholog (CEACAM8)
  "NOT_A_REAL_GENE_XYZ"      # Intentional unmapped sentinel
)

# 1. Batch-harmonize heterogeneous identifiers in one fast API call
harm <- harmonize_gene_ids(messy_ids, fix_excel_dates = TRUE, include_mane = TRUE)

cat("=== 1. Harmonized Identifier Table ===\n")
cols <- intersect(
  c("input", "status", "matched_via", "symbol", "ncbi_gene_id", "ensembl_id", "uniprot_id", "mane_refseq", "mgi_id", "has_csi"),
  names(harm)
)
print(harm[, cols, drop = FALSE], n = 20)

flagged <- harm[!is.na(harm$warning) & nzchar(harm$warning), c("input", "symbol", "matched_via", "warning"), drop = FALSE]
if (nrow(flagged) > 0L) {
  cat("\n=== Automated Warnings & Rescues ===\n")
  print(flagged, n = 10)
}

# 2. Harmonize a Seurat object with mixed Ensembl, legacy aliases, and duplicate rows
if (requireNamespace("SeuratObject", quietly = TRUE) && requireNamespace("Matrix", quietly = TRUE)) {
  raw_mat <- Matrix::Matrix(
    matrix(
      c(4, 3, 8, 2, 5, 1,
        1, 2, 0, 6, 3, 0,
        0, 5, 4, 1, 0, 2),
      nrow = 6, ncol = 3,
      dimnames = list(
        c("HER2", "ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "INVALID-SPIKE"),
        c("cell_1", "cell_2", "cell_3")
      )
    ),
    sparse = TRUE
  )
  sobj <- SeuratObject::CreateSeuratObject(counts = raw_mat)
  clean_obj <- harmonize_seurat_genes(sobj, drop_unmapped = TRUE)
  meta <- SeuratObject::Misc(clean_obj, slot = "genular_harmonize")

  cat("\n=== 2. Seurat Harmonization Bridge (`harmonize_seurat_genes`) ===\n")
  cat(sprintf(
    "Input features: %d -> Canonical unique features: %d (duplicates collapsed: %d)\n",
    meta$n_input_features, meta$n_output_features, meta$n_duplicates_collapsed
  ))
  cat("Canonical rownames:", paste(rownames(clean_obj), collapse = ", "), "\n")
  counts_clean <- SeuratObject::LayerData(clean_obj, layer = "counts")
  cat("Aggregated ERBB2 counts (HER2 + ENSG00000141736.16):", paste(as.numeric(counts_clean["ERBB2", ]), collapse = ", "), "\n")
} else {
  cat("\nInstall `SeuratObject` and `Matrix` to run the Seurat bridge section.\n")
}
