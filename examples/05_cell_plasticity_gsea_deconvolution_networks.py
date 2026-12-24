"""Recipe 05: Cross-Organ Cell Plasticity, CSI GMT Signatures, Bulk Deconvolution & PPI Networks.

Demonstrates four everyday downstream computational immunology workflows:
1. Cross-organ transcriptional plasticity of human tissue macrophages (`CL0000235`) across
   Healthy Lung, Ileum, Liver, and Kidney, plus the 12-organ macrophage plasticity atlas.
2. Evidence-tiered `.gmt` gene-set export ready for `gseapy` / `fgsea`.
3. CSI-weighted bulk RNA-seq deconvolution benchmarked on a ground-truth 3-lineage mixture.
4. Contextual STRING protein-protein interaction network contrasting CD8+ T vs. B cells.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/05_cell_plasticity_gsea_deconvolution_networks.py
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

import genular as gn

OUT_DIR = Path("output")


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    with gn.GenularClient() as client:
        # 1. Cross-organ transcriptional plasticity of tissue macrophages (CL0000235)
        print("=== 1. Cross-Organ Plasticity: Human Tissue Macrophage (CL0000235) ===")
        mac_contexts = [
            "UBERON0002048|PATO0000461",  # Lung + Healthy
            "UBERON0002116|PATO0000461",  # Ileum + Healthy
            "UBERON0002107|PATO0000461",  # Liver + Healthy
            "UBERON0002113|PATO0000461",  # Kidney + Healthy
        ]
        plasticity = client.cells.plasticity("CL0000235", mac_contexts, top_n=25)
        hm = plasticity.get("heatmap") or {}
        print(f"Plasticity matrix: {len(hm.get('y') or [])} organ-variable genes x {len(hm.get('x') or [])} organs")

        mac_org = client.discovery.cell_organ_plasticity("CL0000235")
        print(
            f"Macrophage (CL0000235) organ plasticity atlas: "
            f"{mac_org.get('n_organ_systems')} organ systems, "
            f"plasticity_index={mac_org.get('plasticity_index')}, "
            f"surface_zip_codes={mac_org.get('n_surface_zip_codes')}"
        )

        # 2. Export evidence-tiered immune lineage GMT gene sets for GSEA (`gseapy` / `fgsea`)
        print("\n=== 2. Export CSI Immune Lineage GMT Signatures ===")
        immune_cells = {
            "CD8_T": "CL0000625",
            "B_Cell": "CL0000236",
            "NK_Cell": "CL0000623",
            "Macrophage": "CL0000235",
        }
        gmt_path = OUT_DIR / "05_immune_csi_signatures.gmt"
        gmts = client.cells.to_gmt(list(immune_cells.values()), top_n=40, save_path=gmt_path)
        for set_name, genes in gmts.items():
            print(f"  {set_name:<20} ({len(genes)} genes): {', '.join(genes[:6])}")
        print(f"Saved GMT file: {gmt_path}")

        # 3. CSI-weighted bulk RNA-seq deconvolution on a ground-truth 3-lineage synthetic mixture
        # Tip: On full multi-sample bulk/pseudobulk transcriptomes (>500 genes), subtract the
        # per-gene cross-sample mean (`df.sub(df.mean(axis=1), axis=0).clip(lower=0)`) so shared
        # pan-tissue housekeeping genes do not dominate lineage support (`genular.tl.deconvolve_pseudobulk`
        # applies this automatically via `center=True`).
        print("\n=== 3. CSI-Weighted Bulk Deconvolution (Ground-Truth Verification) ===")
        all_genes = sorted({g for gl in gmts.values() for g in gl})
        rng = np.random.default_rng(42)
        bulk_expr = pd.DataFrame(
            rng.uniform(0.1, 0.4, size=(len(all_genes), 3)),
            index=all_genes,
            columns=["Sample_CD8_T", "Sample_B_Cell", "Sample_Macrophage"],
        )
        bulk_expr.loc[gmts["CL0000625_overall"][:30], "Sample_CD8_T"] += 8.0
        bulk_expr.loc[gmts["CL0000236_overall"][:30], "Sample_B_Cell"] += 8.0
        bulk_expr.loc[gmts["CL0000235_overall"][:30], "Sample_Macrophage"] += 8.0

        deconv = client.vcd.deconvolve_bulk(bulk_expr, context="overall", max_results=5)
        for sample_name in ("Sample_CD8_T", "Sample_B_Cell", "Sample_Macrophage"):
            top_row = deconv[deconv["sample"] == sample_name].head(2)
            print(f"\n  Top deconvolved lineages for {sample_name}:")
            print(top_row[["cell_id", "cell_name", "weighted_marker_support", "matched_gene_count"]].to_string(index=False))

        # 4. Contextual STRING PPI network contrasting CD8+ T cells vs. B cells
        print("\n=== 4. Contextual STRING PPI Network: CD8A (CD8+ T vs. B Cell) ===")
        net = client.interactome.contextual_network(
            "CD8A",
            target_cell="CL0000625",
            baseline_cell="CL0000236",
            interaction_source="STRING",
            max_top_genes=15,
        )
        print(f"Contextual network: {len(net.nodes)} nodes, {len(net.edges)} STRING edges")
        try:
            G = net.to_networkx()
            deg = sorted(G.degree(), key=lambda x: x[1], reverse=True)[:6]
            hubs_fmt = [
                f"{G.nodes[n].get('label', n)} (deg={d}, CSI={G.nodes[n].get('csiTarget')}, role={G.nodes[n].get('moduleRole')})"
                for n, d in deg
            ]
            print("Top contextual PPI hubs:", "; ".join(hubs_fmt))
        except ImportError:
            print("Install networkx (`pip install 'genular[graph]'`) to export NetworkX graph.")

        # 5. Save cross-organ macrophage plasticity heatmap (requires matplotlib)
        try:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            ax = gn.pl.plasticity_heatmap(plasticity)
            fig_path = OUT_DIR / "05_macrophage_organ_plasticity_heatmap.png"
            ax.figure.tight_layout()
            ax.figure.savefig(fig_path, dpi=180)
            plt.close(ax.figure)
            print(f"\nSaved figure: {fig_path}")
        except ImportError:
            print("\nInstall matplotlib (`pip install 'genular[sc]'`) to save the plasticity heatmap.")


if __name__ == "__main__":
    main()
