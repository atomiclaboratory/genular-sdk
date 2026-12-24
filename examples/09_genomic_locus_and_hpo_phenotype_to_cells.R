# Recipe 09: GRCh38 Genomic Locus / CNV & HPO Clinical Phenotypes -> Causal Cell Types.
#
# Demonstrates two clinical genomics workflows:
#   Part A: Mapping the 17q12-q21.1 genomic interval (`chr17:39500000-40000000`, housing the
#           ERBB2 breast-cancer amplicon and the IKZF3/GSDMB/ORMDL3 asthma GWAS locus) to
#           overlapping human genes, ClinGen/ClinVar annotations, drugs, and CSI cell states.
#   Part B: Mapping Human Phenotype Ontology (HPO) primary immunodeficiency + neutropenia
#           terms (`HP:0002721`, `HP:0001875`) to disease genes and converging causal cell types.
#
# Run:
#   export GENULAR_API_KEY="your_api_key"
#   Rscript examples/09_genomic_locus_and_hpo_phenotype_to_cells.R

library(genular)

# Part A: GRCh38 genomic interval -> overlapping genes & converging cell states
locus <- locus_to_cells(
  region = "chr17:39500000-40000000",
  flanking_kb = 25,
  protein_coding_only = TRUE,
  top_cells = 12L
)

cat("=== Part A: GRCh38 Locus chr17:39500000-40000000 (+/- 25 kb) ===\n")
print(unlist(locus$locus))

cols_g <- intersect(
  c("symbol", "grch38_start", "cytoband", "top_cell_name", "peak_csi",
    "clinvar_pathogenic", "top_drug_name", "is_approved_drug"),
  names(locus$genes)
)
cat("\nOverlapping protein-coding genes:\n")
print(locus$genes[, cols_g, drop = FALSE], n = 25)

cols_c <- intersect(
  c("cell_id", "cell_name", "lineage", "n_matched_genes", "fold_enrichment", "fdr_q"),
  names(locus$cell_convergence)
)
cat("\nConverging CSI cell types in 17q12-q21.1:\n")
print(head(locus$cell_convergence[, cols_c, drop = FALSE], 8L), n = 8)

# Part B: HPO clinical phenotypes -> disease genes & converging causal human cell types
hpo <- phenotype_to_cells(
  c("HP:0002721", "HP:0001875"),
  match_mode = "union",
  top_cells = 15L
)

cat("\n=== Part B: HPO Phenotypes (HP:0002721 + HP:0001875) -> Causal Cell Types ===\n")
print(hpo$resolved_phenotypes)
print(unlist(hpo$summary))

cols_hg <- intersect(
  c("symbol", "n_hpo_matched", "clingen_top_disease",
    "clinvar_pathogenic", "top_cell_name", "peak_csi", "top_drug_name"),
  names(hpo$genes)
)
cat("\nTop prioritized HPO disease genes (matching both symptoms first):\n")
print(head(hpo$genes[, cols_hg, drop = FALSE], 12L), n = 12)

cat("\nConverging causal human cell types (FDR-ranked):\n")
print(head(hpo$cell_convergence[, cols_c, drop = FALSE], 10L), n = 10)
