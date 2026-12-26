"""Recipe 01: Multi-Baseline Cell Significance Index (CSI) Discovery & Provenance.

Demonstrates why CSI separates true lineage-specific markers from broad housekeeping
transcripts, how CSI baselines (`primary`, `sibling`, `lineage`) resolve cell-type
granularity, and how release-bound provenance is attached to every DataFrame.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/01_csi_baselines_and_marker_discovery.py
"""

from __future__ import annotations

from pathlib import Path

import genular as gn

OUT_DIR = Path("output")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    with gn.GenularClient() as client:
        # 1. Inspect active atlas release provenance and account tier quota
        rel = client.release_info()
        print(f"Active Genular release: {rel.release_id} ({rel.version})")
        me = client.whoami()
        print(
            f"Account tier: {me.tier} ({me.rate_limit} req / {me.rate_limit_period}s, "
            f"page limit: {me.page_limit})"
        )

        # 2. Fetch calibrated CSI cell-type associations for CD8A and export CSV locally
        cd8a_assoc = client.genes.associations("CD8A", context="overall", baseline="primary")
        csv_path = OUT_DIR / "CD8A_csi_associations.csv"
        cd8a_assoc.to_csv(csv_path, index=False)
        print(f"Fetched {len(cd8a_assoc)} CD8A CSI cell-type associations -> {csv_path}")

        # 3. Compare CSI baselines (primary vs. sibling vs. lineage) on canonical immune markers
        for gene in ("CD8A", "FOXP3", "MS4A1"):
            print(f"\n=== {gene}: CSI Cell Associations by Baseline ===")
            for baseline in ("primary", "sibling", "lineage"):
                df = client.genes.associations(gene, context="overall", baseline=baseline, limit=5)
                cols = [c for c in ("cell_name", "cell_id", "score", "confidenceClass", "fdr_q") if c in df.columns]
                print(f"\n  [{baseline} baseline]")
                print(df[cols].head(3).to_string(index=False))

        # 3. Retrieve replicated Class A/B CSI markers for CD8+ alpha-beta T cells (CL0000625)
        cd8_markers = client.cells.markers("CL0000625", context="overall", baseline="primary", limit=25)
        prov = cd8_markers.attrs.get("genular_provenance", {})
        print("\n=== Top Replicated Markers for CD8+ alpha-beta T cell (CL0000625) ===")
        print(f"Provenance: release={prov.get('release_id')}, version={prov.get('version')}")

        cls_col = "confidenceClass" if "confidenceClass" in cd8_markers.columns else "confidence_class"
        replicated = cd8_markers[cd8_markers[cls_col].isin(["A", "B"])] if cls_col in cd8_markers.columns else cd8_markers
        show_cols = [c for c in ("symbol", "score", cls_col, "fdr_q", "cliffs_delta") if c in replicated.columns]
        print(replicated[show_cols].head(10).to_string(index=False))

        # 4. Optional publication-ready lollipop plot (requires matplotlib)
        try:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            ax = gn.pl.markers(
                replicated,
                top_n=15,
                title="CD8+ alpha-beta T cell (CL0000625): Replicated CSI Markers",
            )
            fig_path = OUT_DIR / "01_cd8_t_cell_csi_markers.png"
            ax.figure.tight_layout()
            ax.figure.savefig(fig_path, dpi=180)
            plt.close(ax.figure)
            print(f"\nSaved figure: {fig_path}")
        except ImportError:
            print("\nInstall matplotlib (`pip install 'genular[sc]'`) to save the CSI marker figure.")


if __name__ == "__main__":
    main()
