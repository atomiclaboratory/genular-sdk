"""Recipe 08: Proteomics & Plasma Secretome -> Single-Cell Origin Bridge.

Takes a realistic DIA-NN / MaxQuant-style differential proteomics table with semicolon-
delimited UniProt protein groups, FASTA headers, isoform suffixes, and log2 fold changes
(mixing hepatocyte acute-phase secreted proteins with cytotoxic T/NK granule effectors).
Annotates membrane/secreted topology, soluble-sink risks, and peak CSI cell states, then
computes exact hypergeometric BH FDR cellular-origin enrichment across all human proteins.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/08_proteomics_secretome_cell_origin.py
"""

from __future__ import annotations

import pandas as pd

import genular as gn


def main() -> None:
    # Realistic DIA-NN / MaxQuant protein-group differential expression table
    proteomics_df = pd.DataFrame(
        {
            "Protein.Group": [
                # Hepatocyte plasma / acute-phase secretome
                "sp|P02768|ALBU_HUMAN;P02768-2",   # ALB
                "P04114",                          # APOB
                "P02671;P02671-2",                 # FGA
                "P02675",                          # FGB
                "P02741",                          # CRP
                "P01009;P01009-2",                 # SERPINA1
                "P00738",                          # HP
                "P00734",                          # F2 (prothrombin)
                "P02787",                          # TF (transferrin)
                "P02751;P02751-10",                # FN1
                # Cytotoxic T / NK effector proteins
                "sp|P10144|GRAB_HUMAN",            # GZMB
                "P14222",                          # PRF1
                "Q16617",                          # NKG7
                "P01732;P01732-2",                 # CD8A
                "P22749",                          # GNLY
                "P12544",                          # GZMA
                "P51124",                          # GZMM
                "P07766",                          # CD3E
            ],
            "log2FC": [
                3.6, 2.9, 2.5, 2.4, 4.2, 2.3, 3.1, 2.1, 1.9, 1.7,
                3.4, 3.1, 2.8, 2.7, 3.0, 2.6, 2.2, 2.0,
            ],
            "adj_p_val": [
                1e-9, 2e-7, 4e-6, 7e-6, 3e-11, 9e-6, 1e-8, 3e-5, 8e-5, 2e-4,
                5e-9, 2e-8, 6e-7, 1e-6, 4e-7, 2e-6, 5e-5, 9e-5,
            ],
        }
    )

    with gn.GenularClient() as client:
        res = client.proteome.annotate_table(
            proteomics_df,
            id_col="Protein.Group",
            value_col="log2FC",
            split_delim=";",
            top_cells=15,
            min_csi=30.0,
        )

        print("=== 1. Secretome & Membrane Topology Breakdown ===")
        print(res["secretome_summary"])

        print("\n=== 2. Annotated Differential Proteomics Table (First 12 Rows) ===")
        ann = res["annotated"]
        cols_a = [
            c for c in (
                "canonical_symbol", "uniprot_id", "log2FC", "protein_group_size",
                "has_signal_peptide", "tm_count", "topology_label", "top_cell_name", "peak_csi",
            ) if c in ann.columns
        ]
        print(ann[cols_a].head(12).to_string(index=False))

        print("\n=== 3. Inferred Single-Cell Origins (Hypergeometric BH FDR + Weighted CSI) ===")
        origins = res["cell_origins"]
        cols_o = [
            c for c in (
                "cell_id", "cell_name", "lineage", "n_matched_genes",
                "background_genes", "fold_enrichment", "fdr_q", "weighted_csi_score",
            ) if c in origins.columns
        ]
        print(origins[cols_o].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
