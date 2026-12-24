# Recipe 08: Proteomics & Plasma Secretome -> Single-Cell Origin Bridge.
#
# Takes a realistic DIA-NN / MaxQuant-style differential proteomics table with semicolon-
# delimited UniProt protein groups, FASTA headers, isoform suffixes, and log2 fold changes
# (mixing hepatocyte acute-phase secreted proteins with cytotoxic T/NK granule effectors).
# Annotates membrane/secreted topology, soluble-sink risks, and peak CSI cell states, then
# computes exact hypergeometric BH FDR cellular-origin enrichment across all human proteins.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/08_proteomics_secretome_cell_origin.R

library(genular)

proteomics_df <- data.frame(
  Protein.Group = c(
    # Hepatocyte plasma / acute-phase secretome
    "sp|P02768|ALBU_HUMAN;P02768-2",
    "P04114",
    "P02671;P02671-2",
    "P02675",
    "P02741",
    "P01009;P01009-2",
    "P00738",
    "P00734",
    "P02787",
    "P02751;P02751-10",
    # Cytotoxic T / NK effector proteins
    "sp|P10144|GRAB_HUMAN",
    "P14222",
    "Q16617",
    "P01732;P01732-2",
    "P22749",
    "P12544",
    "P51124",
    "P07766"
  ),
  log2FC = c(
    3.6, 2.9, 2.5, 2.4, 4.2, 2.3, 3.1, 2.1, 1.9, 1.7,
    3.4, 3.1, 2.8, 2.7, 3.0, 2.6, 2.2, 2.0
  ),
  adj_p_val = c(
    1e-9, 2e-7, 4e-6, 7e-6, 3e-11, 9e-6, 1e-8, 3e-5, 8e-5, 2e-4,
    5e-9, 2e-8, 6e-7, 1e-6, 4e-7, 2e-6, 5e-5, 9e-5
  ),
  stringsAsFactors = FALSE
)

res <- annotate_proteomics_table(
  proteomics_df,
  id_col = "Protein.Group",
  value_col = "log2FC",
  split_delim = ";",
  top_cells = 15L,
  min_csi = 30
)

cat("=== 1. Secretome & Membrane Topology Breakdown ===\n")
print(unlist(res$secretome_summary))

cat("\n=== 2. Annotated Differential Proteomics Table (First 12 Rows) ===\n")
cols_a <- intersect(
  c("canonical_symbol", "uniprot_id", "log2FC", "protein_group_size",
    "has_signal_peptide", "tm_count", "topology_label", "top_cell_name", "peak_csi"),
  names(res$annotated)
)
print(head(res$annotated[, cols_a, drop = FALSE], 12L), n = 12)

cat("\n=== 3. Inferred Single-Cell Origins (Hypergeometric BH FDR + Weighted CSI) ===\n")
cols_o <- intersect(
  c("cell_id", "cell_name", "lineage", "n_matched_genes",
    "background_genes", "fold_enrichment", "fdr_q", "weighted_csi_score"),
  names(res$cell_origins)
)
print(head(res$cell_origins[, cols_o, drop = FALSE], 10L), n = 10)
