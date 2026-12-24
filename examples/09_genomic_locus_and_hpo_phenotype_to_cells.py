"""Recipe 09: GRCh38 Genomic Locus / CNV & HPO Clinical Phenotypes -> Causal Cell Types.

Demonstrates two clinical genomics workflows:
  Part A: Mapping the 17q12-q21.1 genomic interval (`chr17:39500000-40000000`, housing the
          ERBB2 breast-cancer amplicon and the IKZF3/GSDMB/ORMDL3 asthma GWAS locus) to
          overlapping human genes, ClinGen/ClinVar annotations, drugs, and CSI cell states.
  Part B: Mapping Human Phenotype Ontology (HPO) primary immunodeficiency + neutropenia
          terms (`HP:0002721`, `HP:0001875`) to disease genes and converging causal cell types.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/09_genomic_locus_and_hpo_phenotype_to_cells.py
"""

from __future__ import annotations

import genular as gn


def main() -> None:
    with gn.GenularClient() as client:
        # Part A: GRCh38 genomic interval -> overlapping genes & converging cell states
        locus = client.genes.locus(
            "chr17:39500000-40000000",
            flanking_kb=25.0,
            protein_coding_only=True,
            top_cells=12,
        )
        assert isinstance(locus, dict)
        print("=== Part A: GRCh38 Locus chr17:39500000-40000000 (+/- 25 kb) ===")
        print("Locus summary:", locus["locus"])

        lg = locus["genes"]
        cols_g = [
            c for c in (
                "symbol", "grch38_start", "cytoband", "top_cell_name", "peak_csi",
                "clinvar_pathogenic", "top_drug_name", "is_approved_drug",
            ) if c in lg.columns
        ]
        print("\nOverlapping protein-coding genes:")
        print(lg[cols_g].to_string(index=False))

        lc = locus["cell_convergence"]
        cols_c = [c for c in ("cell_id", "cell_name", "lineage", "n_matched_genes", "fold_enrichment", "fdr_q") if c in lc.columns]
        print("\nConverging CSI cell types in 17q12-q21.1:")
        print(lc[cols_c].head(8).to_string(index=False))

        # Part B: HPO clinical phenotypes -> disease genes & converging causal human cell types
        hpo = client.diseases.phenotype_to_cells(
            ["HP:0002721", "HP:0001875"],  # Immunodeficiency + Neutropenia
            match_mode="union",
            top_cells=15,
        )
        assert isinstance(hpo, dict)
        print("\n=== Part B: HPO Phenotypes (HP:0002721 + HP:0001875) -> Causal Cell Types ===")
        print("Resolved HPO terms:")
        print(hpo["resolved_phenotypes"].to_string(index=False))
        print("Summary:", hpo["summary"])

        hg = hpo["genes"]
        cols_hg = [
            c for c in (
                "symbol", "n_hpo_matched", "clingen_top_disease",
                "clinvar_pathogenic", "top_cell_name", "peak_csi", "top_drug_name",
            ) if c in hg.columns
        ]
        print("\nTop prioritized HPO disease genes (matching both symptoms first):")
        print(hg[cols_hg].head(12).to_string(index=False))

        hc = hpo["cell_convergence"]
        print("\nConverging causal human cell types (FDR-ranked):")
        print(hc[cols_c].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
