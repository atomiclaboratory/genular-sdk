"""Recipe 03: Whole-Body Parenchymal Target Safety De-Risking & Multi-Gene Rescue Logic Gates.

Demonstrates CSI-calibrated healthy solid-organ safety screening across 12 human organ systems:
1. Safe control: B-cell lineage (`CL0000236`) -> certified single-gene gate (`MS4A1`/CD20).
2. Solid-tumor liability #1: `MSLN` (Mesothelin) -> flags mesothelial risk across 4 vital
   organs and synthesizes a 2-gene rescue logic gate (`MSLN AND ITGB6`).
3. Solid-tumor liability #2: `ERBB2` (HER2) -> flags 5 vital organs and drills into healthy
   airway secretory cells (`lung_respiratory`) driving clinical pulmonary toxicity.
4. Bonus translational readout: surface-verified antibody panel for CD8+ T cells (`CL0000625`).

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/03_cart_target_safety_and_logic_gates.py
"""

from __future__ import annotations

from pathlib import Path

import genular as gn

OUT_DIR = Path("output")
VITAL_ORGANS = [
    "brain_cns",
    "heart_cardiovascular",
    "lung_respiratory",
    "liver_hepatobiliary",
    "kidney_renal",
]


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    with gn.GenularClient() as client:
        # 1. Positive control: CAR-T target design for B cells (CL0000236)
        print("=== 1. Therapeutic Gate Design: B Cell (CL0000236) ===")
        b_gate = client.address.design_therapeutic_gate(cell_id="CL0000236", protected_organs=VITAL_ORGANS)
        v_b = b_gate.get("verdict") or {}
        print(
            f"Status={v_b.get('status')} | Gate={v_b.get('recommended_expression')} "
            f"| Target coverage={v_b.get('target_coverage_pct')}% "
            f"| Vital-organ safety={v_b.get('pan_organ_safety_pct')}%"
        )

        # 2. Whole-body safety audit for MSLN (Mesothelin) -> automatic 2-gene AND rescue gate
        print("\n=== 2. Whole-Body Off-Tumor Safety Audit: MSLN (Mesothelin) ===")
        msln = client.address.audit_gene_safety("MSLN", protected_organs=VITAL_ORGANS)
        v_m = msln.get("verdict") or {}
        print(f"Verdict: {v_m.get('single_gene_verdict')}")
        print(f"Recommended rescue gate ({v_m.get('recommended_gate_type')}): {v_m.get('recommended_expression')}")

        # 3. Whole-body safety audit + lung parenchymal drilldown for ERBB2 (HER2)
        print("\n=== 3. Whole-Body Off-Tumor Safety Audit: ERBB2 (HER2) ===")
        erbb2 = client.address.audit_gene_safety("ERBB2", protected_organs=VITAL_ORGANS)
        v_e = erbb2.get("verdict") or {}
        print(f"Verdict: {v_e.get('single_gene_verdict')}")

        lung_dd = client.address.organ_drilldown("ERBB2", "lung_respiratory")
        dd_cols = [
            c
            for c in ("cell_name", "tissue_label", "gene_a_csi", "gene_a_bio_prev_pct", "effective_risk_score", "gene_a_class")
            if c in lung_dd.columns
        ]
        print("\nTop healthy Lung & Airways parenchymal cell types expressing ERBB2:")
        print(lung_dd[dd_cols].head(5).to_string(index=False))

        # 4. Surface-verified FACS / CITE-seq antibody panel for CD8+ alpha-beta T cells (CL0000625)
        print("\n=== 4. Surface-Verified FACS Antibody Panel: CD8+ T Cell (CL0000625) ===")
        panel = client.address.design_panel(cell_id="CL0000625", panel_size=8)
        panel_markers = (panel.get("csi_clean") or {}).get("panel_markers") or []
        for idx, m in enumerate(panel_markers[:8], 1):
            print(f"  {idx}. {m.get('symbol'):<10} CSI={m.get('csi_score')}")

        # 5. Save vital-organ off-tumor safety plot for ERBB2 (requires matplotlib)
        try:
            import matplotlib

            matplotlib.use("Agg")
            import matplotlib.pyplot as plt

            ax = gn.pl.organ_safety(erbb2, title="ERBB2 (HER2): Whole-Body Vital-Organ Safety Audit")
            fig_path = OUT_DIR / "03_erbb2_vital_organ_safety.png"
            ax.figure.tight_layout()
            ax.figure.savefig(fig_path, dpi=180)
            plt.close(ax.figure)
            print(f"\nSaved figure: {fig_path}")
        except ImportError:
            print("\nInstall matplotlib (`pip install 'genular[sc]'`) to save the vital-organ safety figure.")


if __name__ == "__main__":
    main()
