"""Recipe 02: Calibrating Local Single-Cell Discoveries & Quantifying Cohort Delta-CSI Shift (Scanpy).

Stress-tests local differential-expression findings (`sc.tl.rank_genes_groups()`) against
Genular's replicated human Cell Significance Index (CSI) reference:
1. When `scanpy` is installed (default), loads the real 10x Genomics PBMC 3k dataset
   (`2,638` human cells, `8` clusters), computes Wilcoxon differential expression locally,
   and runs `genular.tl.audit_markers()` (encrypted + 1-click crypto-shredded) to separate
   replicated lineage anchors from single-study ribosomal bleed (`RPS27`, `RPL31`, ...) and
   ambient/stress confounders, alongside Cell Ontology mapping via `annotate_clusters_csi()`.
2. If `scanpy` is not installed (or `GENULAR_USE_SYNTHETIC_DEMO=1`), falls back seamlessly
   to a zero-dependency PBMC marker table with spiked ambient/stress artifacts.
3. Inspects the curated 26-donor COVID-19 PBMC Delta-CSI benchmark to quantify genuine
   disease-induced `+Delta-CSI` programs vs. conserved core cellular identity, and saves
   Okabe-Ito colorblind-safe quadrant and Delta-CSI diagnostic figures.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/02_scanpy_seurat_csi_audit_and_annotation.py
"""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd

import genular as gn

OUT_DIR = Path("output")


def build_fallback_pbmc_markers() -> pd.DataFrame:
    """Zero-dependency PBMC marker table used when `scanpy` is not installed."""
    return pd.DataFrame(
        [
            {"cluster": "Cluster_CD8_T", "gene": "CD8A", "log2fc": 3.4, "pval_adj": 1e-80},
            {"cluster": "Cluster_CD8_T", "gene": "CD8B", "log2fc": 3.1, "pval_adj": 1e-72},
            {"cluster": "Cluster_CD8_T", "gene": "CD3D", "log2fc": 2.9, "pval_adj": 1e-65},
            {"cluster": "Cluster_CD8_T", "gene": "GZMH", "log2fc": 3.6, "pval_adj": 1e-70},
            {"cluster": "Cluster_CD8_T", "gene": "NKG7", "log2fc": 3.3, "pval_adj": 1e-68},
            {"cluster": "Cluster_CD8_T", "gene": "PRF1", "log2fc": 2.8, "pval_adj": 1e-55},
            {"cluster": "Cluster_CD8_T", "gene": "HBB", "log2fc": 4.2, "pval_adj": 1e-95},
            {"cluster": "Cluster_CD8_T", "gene": "MALAT1", "log2fc": 2.6, "pval_adj": 1e-50},
            {"cluster": "Cluster_CD8_T", "gene": "RPS27", "log2fc": 2.4, "pval_adj": 1e-45},
            {"cluster": "Cluster_CD8_T", "gene": "FOS", "log2fc": 2.7, "pval_adj": 1e-48},
            {"cluster": "Cluster_B_Cell", "gene": "MS4A1", "log2fc": 3.8, "pval_adj": 1e-90},
            {"cluster": "Cluster_B_Cell", "gene": "CD79A", "log2fc": 3.6, "pval_adj": 1e-85},
            {"cluster": "Cluster_B_Cell", "gene": "CD79B", "log2fc": 3.2, "pval_adj": 1e-75},
            {"cluster": "Cluster_B_Cell", "gene": "CD19", "log2fc": 3.0, "pval_adj": 1e-62},
            {"cluster": "Cluster_B_Cell", "gene": "BANK1", "log2fc": 2.9, "pval_adj": 1e-58},
            {"cluster": "Cluster_B_Cell", "gene": "HBA2", "log2fc": 3.9, "pval_adj": 1e-88},
            {"cluster": "Cluster_B_Cell", "gene": "MT-CO1", "log2fc": 2.5, "pval_adj": 1e-40},
        ]
    )


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    use_scanpy = os.environ.get("GENULAR_USE_SYNTHETIC_DEMO", "0") != "1"
    sc = None
    if use_scanpy:
        try:
            import scanpy as _sc

            sc = _sc
        except ImportError:
            sc = None

    with gn.GenularClient() as client:
        if sc is not None:
            # Real 10x Genomics PBMC 3k dataset (2,638 human cells, 8 published clusters)
            print("=== 1. Real 10x PBMC 3k (Scanpy AnnData -> Genular CSI Audit & Annotation) ===")
            adata = sc.datasets.pbmc3k_processed()
            adata_de = adata.raw.to_adata() if adata.raw is not None else adata.copy()
            adata_de.obs["louvain"] = adata.obs["louvain"].values
            sc.tl.rank_genes_groups(adata_de, groupby="louvain", method="wilcoxon")
            print(f"Loaded pbmc3k: {adata_de.n_obs} cells x {adata_de.n_vars} genes across {adata_de.obs['louvain'].nunique()} clusters")

            # Use context="overall" for fast consensus; pass e.g. "UBERON0000178|PATO0000461" for tissue-specific baselines
            audit_df = gn.tl.audit_markers(
                adata_de,
                groupby="louvain",
                top_n=20,
                context="overall",
                shred_after_fetch=True,
                client=client,
            )
            print("\nMarker Audit quadrant breakdown:", audit_df["quadrant"].value_counts().to_dict())
            flagged = audit_df[audit_df["quadrant"] == "technical_or_ambient_artifact"][
                ["cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "artifact_flag"]
            ]
            print("\nReal PBMC 3k artifacts caught by CSI (top 10):")
            print(flagged.head(10).to_string(index=False))

            print("\n=== 2. Cell Ontology Annotation (written directly to adata.obs) ===")
            gn.tl.annotate_clusters_csi(
                adata_de,
                groupby="louvain",
                top_n=25,
                context="overall",
                shred_after_fetch=True,
                client=client,
            )
            anno_df = adata_de.uns["genular_csi"]["annotations"]
            anno_cols = [
                c
                for c in ("cluster", "assigned_cell_id", "assigned_cell_name", "confidence_tier", "calibrated_probability")
                if c in anno_df.columns
            ]
            print(anno_df[anno_cols].to_string(index=False))
            added_cols = [c for c in adata_de.obs.columns if c.startswith("genular_csi_")]
            print("Added AnnData `.obs` columns (ready for sc.pl.umap):", added_cols)
            quad_title = "10x PBMC 3k (Scanpy Wilcoxon) Marker Audit vs. Genular CSI"
        else:
            print("=== 1. Cluster Marker Audit (Zero-Dependency PBMC Marker Table) ===")
            markers = build_fallback_pbmc_markers()
            audit_df = client.cohort.audit_markers(
                markers,
                context="overall",
                shred_after_fetch=True,
            )
            cols = [
                c
                for c in ("cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "quadrant", "artifact_flag")
                if c in audit_df.columns
            ]
            print(audit_df[cols].to_string(index=False))

            print("\n=== 2. Cell Ontology Annotation ===")
            anno_df = client.cohort.annotate_clusters(
                markers,
                context="overall",
                shred_after_fetch=True,
            )
            anno_cols = [
                c
                for c in ("cluster", "assigned_cell_id", "assigned_cell_name", "confidence_tier", "calibrated_probability")
                if c in anno_df.columns
            ]
            print(anno_df[anno_cols].to_string(index=False))
            quad_title = "PBMC Cluster Marker Audit vs. Genular CSI"

        # 3. Curated 26-donor COVID-19 PBMC Delta-CSI Shift benchmark preset
        print("\n=== 3. Reference Cohort Benchmark: 26-Donor COVID-19 PBMC Delta-CSI Shift ===")
        preset = client.cohort.get_preset("covid19_pbmc_donor_csi_shift")
        summary = preset.get("summary") or {}
        print(
            f"Donors={summary.get('n_donors')}, Clusters={summary.get('n_clusters')}, "
            f"Conserved core={summary.get('n_conserved_core')}, "
            f"COVID-induced gains={summary.get('n_cohort_induced_gain')}, "
            f"Loss of canonical={summary.get('n_loss_of_canonical')}, "
            f"Suspected artifacts={summary.get('n_suspected_artifact')}"
        )
        shift_df = pd.DataFrame(preset.get("comparisons") or [])
        if not shift_df.empty and "delta_csi" in shift_df.columns:
            gains = shift_df[shift_df.get("shift_class", "") == "cohort_induced_gain"].sort_values("delta_csi", ascending=False)
            show_shift = [c for c in ("cluster", "symbol", "atlas_csi_score", "local_csi_score", "delta_csi") if c in gains.columns]
            print("\nTop COVID-19 cohort-induced (+Delta-CSI) programs:")
            print(gains[show_shift].head(8).to_string(index=False))

        # 4. Save Okabe-Ito colorblind-safe diagnostic figures (requires matplotlib)
        try:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            ax1 = gn.pl.marker_audit_quadrant(audit_df, title=quad_title)
            p1 = OUT_DIR / "02_marker_audit_quadrant.png"
            ax1.figure.tight_layout()
            ax1.figure.savefig(p1, dpi=180)
            plt.close(ax1.figure)

            if not shift_df.empty:
                ax2 = gn.pl.cohort_csi_shift(shift_df, title="26-Donor COVID-19 PBMC vs. Healthy Atlas Delta-CSI Shift")
                p2 = OUT_DIR / "02_covid19_delta_csi_shift.png"
                ax2.figure.tight_layout()
                ax2.figure.savefig(p2, dpi=180)
                plt.close(ax2.figure)
                print(f"\nSaved figures: {p1}, {p2}")
        except ImportError:
            print("\nInstall matplotlib (`pip install 'genular[sc]'`) to save quadrant and Delta-CSI plots.")


if __name__ == "__main__":
    main()
