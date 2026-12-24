"""Recipe 10: Tri-Modal Cross-Platform Verification (Genular CSI x Esther x Leonore).

Orthogonally validates canonical lineage and therapeutic markers across all three
aTomic Laboratory platforms:
  - Genular (multi-cohort Cell Significance Index reference atlas)
  - Esther  (126.7M-param held-out scRNA-seq & Xenium-377 spatial foundation model)
  - Leonore (13 live flow & spectral PBMC cytometry reference cohorts)

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/10_trimodal_cross_platform_verification.py
"""

from __future__ import annotations

import pandas as pd

import genular as gn


def main() -> None:
    markers = ["CD8A", "MS4A1", "CD3E", "NKG7", "ERBB2", "IL7R", "CEACAM8"]

    with gn.GenularClient() as client:
        # 1. Inspect live ecosystem platform status
        st = client.ecosystem.status()
        print("=== 1. aTomic Lab Tri-Platform Ecosystem Status ===")
        print("Esther:", st.get("esther", {}).get("model_version"), "| cohorts:", st.get("esther", {}).get("cohorts_count"))
        print("Leonore:", st.get("leonore", {}).get("model_name"), "| cohorts:", st.get("leonore", {}).get("total_cohorts"))

        # 2. Batch-verify 7 markers across Esther & Leonore in a single parallel wave
        eco_df = client.ecosystem.verify_genes(markers, as_dataframe=True)
        assert isinstance(eco_df, pd.DataFrame)

        # Pair with Genular CSI peak cell from triage for complete 3-platform side-by-side table
        csi_df = client.genes.triage(markers, ranking_mode="biomarker", as_dataframe=True)
        assert isinstance(csi_df, pd.DataFrame)
        merged = eco_df.merge(
            csi_df[["symbol", "top_cell_name", "peak_csi", "top_confidence_class"]],
            on="symbol",
            how="left",
        )

        print("\n=== 2. Tri-Modal Gene Verification Matrix ===")
        cols = [
            c for c in (
                "symbol", "top_cell_name", "peak_csi", "top_confidence_class",
                "esther_lead_organ", "esther_lead_cell_type", "esther_lead_detect_prob_pct",
                "esther_xenium_cell_type", "leonore_channels", "leonore_cohort_count",
            ) if c in merged.columns
        ]
        print(merged[cols].to_string(index=False))

        # 3. Verify a Cell Profile (CD8+ alpha-beta T cell, CL0000625) across Esther + Leonore
        cell_res = client.ecosystem.verify_cell(
            "CL0000625",
            cell_name="CD8-positive, alpha-beta T cell",
            markers=["CD8A", "CD8B", "CD3E", "CD3D", "GZMB", "PRF1"],
        )
        print("\n=== 3. Tri-Modal Cell Profile Audit: CL0000625 ===")
        es = cell_res.get("esther") or {}
        print(
            f"Esther primary cohort: {es.get('primary_cohort_organ')} ({es.get('primary_cohort_id')}) | "
            f"matched cohorts={len(es.get('matched_cohorts') or [])} | "
            f"Xenium measured={es.get('xenium_measured_count')}, imputed={es.get('xenium_imputed_count')}"
        )
        leo = cell_res.get("leonore") or {}
        print(
            f"Leonore live cytometry: {leo.get('matched_cohort_count')} cohorts | "
            f"channels={leo.get('matched_channels')} | events={leo.get('matched_events_total')}"
        )


if __name__ == "__main__":
    main()
