"""Recipe 06: Universal Messy-ID Harmonization & AnnData Single-Cell Bridge.

Demonstrates batch-resolving heterogeneous real-world identifiers (versioned Ensembl IDs,
obsolete HGNC symbols, CD/protein aliases, UniProt FASTA headers & isoforms, MANE RefSeq,
mouse MGI orthologs, multi-subunit complexes, and Excel date-corrupted gene names) into
canonical human records, followed by harmonized sparse `AnnData` matrix cleanup.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/06_messy_id_harmonization_and_singlecell_bridge.py
"""

from __future__ import annotations

import numpy as np
import pandas as pd

import genular as gn


def main() -> None:
    messy_ids = [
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
        "NOT_A_REAL_GENE_XYZ",     # Intentional unmapped sentinel
    ]

    with gn.GenularClient() as client:
        # 1. Batch-harmonize heterogeneous identifiers in one fast API call
        harm = client.genes.harmonize(messy_ids, fix_excel_dates=True, include_mane=True)
        assert isinstance(harm, pd.DataFrame)

        print("=== 1. Harmonized Identifier Table ===")
        print(f"Summary: {harm.attrs.get('harmonize_summary')}")
        cols = [
            c for c in (
                "input", "status", "matched_via", "symbol",
                "ncbi_gene_id", "ensembl_id", "uniprot_id", "mane_refseq", "mgi_id", "has_csi",
            ) if c in harm.columns
        ]
        print(harm[cols].to_string(index=False))

        flagged = harm[harm["warning"].notna()]
        if not flagged.empty:
            print("\n=== Automated Warnings & Rescues ===")
            print(flagged[["input", "symbol", "matched_via", "warning"]].to_string(index=False))

        # 2. Harmonize an AnnData object with mixed Ensembl, legacy aliases, and duplicate rows
        try:
            import anndata as ad
            from scipy import sparse

            X = sparse.csr_matrix(
                np.array(
                    [
                        [4.0, 3.0, 8.0, 2.0, 5.0, 1.0],
                        [1.0, 2.0, 0.0, 6.0, 3.0, 0.0],
                        [0.0, 5.0, 4.0, 1.0, 0.0, 2.0],
                    ],
                    dtype=np.float32,
                )
            )
            adata = ad.AnnData(
                X=X,
                obs=pd.DataFrame({"donor": ["D1", "D1", "D2"]}, index=["cell_1", "cell_2", "cell_3"]),
                var=pd.DataFrame(
                    index=["HER2", "ENSG00000141736.16", "C10orf54", "CD20", "1-Mar", "INVALID_SPIKE"]
                ),
            )
            clean_adata = gn.tl.harmonize_adata_var(
                adata,
                aggregate_duplicates="sum",
                drop_unmapped=True,
                client=client,
            )
            meta = clean_adata.uns["genular_harmonize"]
            print("\n=== 2. AnnData Harmonization Bridge (`gn.tl.harmonize_adata_var`) ===")
            print(
                f"Input features: {meta['n_input_features']} -> Canonical unique features: "
                f"{meta['n_output_features']} (duplicates collapsed: {meta['n_duplicates_collapsed']})"
            )
            print("Canonical var_names:", list(clean_adata.var_names))
            print("Aggregated ERBB2 counts (HER2 + ENSG00000141736.16):", clean_adata[:, "ERBB2"].X.toarray().ravel().tolist())
        except ImportError:
            print("\nInstall `anndata` (`pip install 'genular[sc]'`) to run the AnnData bridge section.")


if __name__ == "__main__":
    main()
