"""Recipe 11: CITE-seq / Flow Cytometry Antibody Panel Translator & Mouse Ortholog Audit.

Translates a real-world 14-marker human PBMC spectral flow / CITE-seq antibody panel
into canonical HGNC, Ensembl, and UniProt records. Explicitly flags multi-subunit
complexes (CD3, CD16, HLA-DR), splice-isoform antibodies (CD45RA), live Leonore
cytometry cohort coverage, and human-specific markers lacking 1:1 mouse/rat orthologs
(such as neutrophil CD66b / CEACAM8) before preclinical mouse modeling.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/11_citeseq_flow_panel_and_mouse_ortholog_check.py
"""

from __future__ import annotations

import pandas as pd

import genular as gn


def main() -> None:
    panel = [
        "CD3", "CD4", "CD8", "CD16", "CD19", "CD20", "CD25",
        "CD45RA", "CD56", "CD66b", "CD127", "PD-1", "HLA-DR", "4-1BB",
    ]

    with gn.GenularClient() as client:
        df = client.genes.translate_panel(panel, as_dataframe=True)
        assert isinstance(df, pd.DataFrame)

        print("=== 1. Panel Translation Summary ===")
        print(df.attrs.get("panel_summary"))

        print("\n=== 2. Antibody <-> RNA, Surface Topology, Leonore & Rodent Ortholog Table ===")
        cols = [
            c for c in (
                "input_marker", "canonical_symbol", "uniprot_id", "multi_subunit_complex",
                "is_surfaceome", "top_cell_name", "peak_csi",
                "leonore_cohorts_count", "mgi_id", "preclinical_readiness",
            ) if c in df.columns
        ]
        print(df[cols].to_string(index=False))

        # Highlight actionable wet-lab and preclinical warnings
        complexes = df[df["multi_subunit_complex"] == True]  # noqa: E712
        if not complexes.empty:
            print("\n=== 3. Multi-Subunit Complexes (Do Not Map 1:1 to a Single Transcript) ===")
            print(complexes[["input_marker", "canonical_symbol", "candidate_symbols", "warning"]].to_string(index=False))

        no_mouse = df[df["has_mouse_ortholog"] == False]  # noqa: E712
        if not no_mouse.empty:
            print("\n=== 4. Human-Specific Targets Lacking Mouse Orthologs (Preclinical Warning) ===")
            print(no_mouse[["input_marker", "canonical_symbol", "preclinical_readiness", "warning"]].to_string(index=False))


if __name__ == "__main__":
    main()
