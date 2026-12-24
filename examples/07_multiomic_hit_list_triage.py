"""Recipe 07: Multi-Omic Hit-List Triage & Prioritization Matrix.

Enriches a realistic 25-gene immune/oncology GWAS and CRISPR screen hit list in a single
API call, joining Cell Significance Index (CSI) peak cell states, 12-organ vital-organ
safety, clinical drug phase, ClinGen dosage/validity, ClinVar pathogenic variant counts,
and mouse/rat orthologs, then compares `therapeutic_target` vs. `clinical_genetics` rankings.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/07_multiomic_hit_list_triage.py
"""

from __future__ import annotations

import pandas as pd

import genular as gn


def main() -> None:
    hit_list = [
        "ERBB2", "MS4A1", "CD8A", "PDCD1", "CTLA4",
        "IL2RA", "IL7R", "PTPN22", "TYK2", "JAK2",
        "BTK", "TNF", "IL6R", "STAT3", "VSIR",
        "TREM2", "SLC2A1", "TP53", "BRCA1", "EGFR",
        "MET", "CEACAM8", "TNFRSF17", "CD19", "CD3E",
    ]

    with gn.GenularClient() as client:
        # 1. Rank hit list for therapeutic target tractability & safety + cell convergence
        tx = client.genes.triage(
            hit_list,
            ranking_mode="therapeutic_target",
            include_convergence=True,
        )
        assert isinstance(tx, dict)
        tx_genes = tx["genes"]
        tx_conv = tx["cell_convergence"]

        print("=== 1. Top 12 Candidates (`therapeutic_target` ranking mode) ===")
        cols_tx = [
            c for c in (
                "priority_rank", "symbol", "priority_score", "top_cell_name", "peak_csi",
                "is_surfaceome", "vital_organ_safety_pct", "top_drug_name", "max_clinical_phase", "has_mouse_ortholog",
            ) if c in tx_genes.columns
        ]
        print(tx_genes[cols_tx].head(12).to_string(index=False))

        print("\n=== 2. Converging Human Cell Types Across the 25-Gene Hit List ===")
        cols_c = [
            c for c in (
                "cell_id", "cell_name", "lineage", "n_matched_genes",
                "fold_enrichment", "fdr_q", "weighted_csi_score",
            ) if c in tx_conv.columns
        ]
        print(tx_conv[cols_c].head(8).to_string(index=False))

        # 3. Re-rank the exact same list under `clinical_genetics` mode (ClinGen + ClinVar + HPO)
        cg = client.genes.triage(hit_list, ranking_mode="clinical_genetics", as_dataframe=True)
        assert isinstance(cg, pd.DataFrame)
        print("\n=== 3. Top 10 Candidates (`clinical_genetics` ranking mode) ===")
        cols_cg = [
            c for c in (
                "priority_rank", "symbol", "priority_score", "clingen_top_disease",
                "clingen_hi_score", "clinvar_pathogenic", "hpo_count", "top_cell_name", "peak_csi",
            ) if c in cg.columns
        ]
        print(cg[cols_cg].head(10).to_string(index=False))


if __name__ == "__main__":
    main()
