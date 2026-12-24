"""Recipe 04: Same-Organ Disease-to-Health State Restoration & 12-Organ Dose Simulation.

Contrasts matched adult cell types strictly inside the same anatomical organ (Disease vs.
Healthy CSI shift) to rank directional clinical compounds, inspect drug mechanisms and
target modality routing, and simulate Hill target occupancy vs. 12-organ single-cell hazard.

Run:
    export GENULAR_API_KEY="your_api_key"
    python examples/04_disease_state_restoration_drug_repurposing.py
"""

from __future__ import annotations

import genular as gn


def main() -> None:
    with gn.GenularClient() as client:
        # 1. Ulcerative Colitis (MONDO0005101) in Colon (UBERON0001155)
        print("=== 1. Same-Organ State Restoration: Ulcerative Colitis in Colon ===")
        uc_drugs = client.therapeutics.restore_drugs_df(
            "MONDO0005101",
            tissue_id="UBERON0001155",
            min_phase=2.0,
            max_drugs=8,
        )
        cols = [
            c
            for c in ("name", "chembl_id", "max_phase", "molecule_type", "restoration_score", "primary_action_type", "worst_vital_organ")
            if c in uc_drugs.columns
        ]
        print(uc_drugs[cols].head(6).to_string(index=False))

        # 2. Pulmonary Fibrosis (MONDO0002771) in Lung (UBERON0002048)
        print("\n=== 2. Same-Organ State Restoration: Pulmonary Fibrosis in Lung ===")
        pf_drugs = client.therapeutics.restore_drugs_df(
            "MONDO0002771",
            tissue_id="UBERON0002048",
            min_phase=2.0,
            max_drugs=8,
        )
        cols_pf = [
            c
            for c in ("name", "chembl_id", "max_phase", "molecule_type", "restoration_score", "primary_action_type", "worst_vital_organ")
            if c in pf_drugs.columns
        ]
        print(pf_drugs[cols_pf].head(6).to_string(index=False))

        # 3. Compare therapeutic window across top Ulcerative Colitis candidates (10 nM vs. 100 nM)
        print("\n=== 3. Clinical Profiles & 12-Organ Hill Dose-Response Comparison ===")
        for _, row in uc_drugs.head(3).iterrows():
            cid = str(row["chembl_id"])
            nm = str(row["name"])
            prof = client.therapeutics.drug_profile(cid)
            sim10 = client.therapeutics.simulate_dose(cid, conc_nm=10.0)
            sim100 = client.therapeutics.simulate_dose(cid, conc_nm=100.0)
            print(
                f"  {nm:<12} ({cid}) | Phase={int(row['max_phase'])} | Approved={prof.get('is_approved')} "
                f"| pEC50={sim10.get('pEC50_primary')} | pTD25_vital={sim10.get('pTD25_vital')} "
                f"| Vital hazard @10nM={sim10.get('max_vital_hazard_pct')}% / @100nM={sim100.get('max_vital_hazard_pct')}%"
            )

        # 4. Target modality routing for IL1B (canonical mucosal inflammatory cytokine)
        print("\n=== 4. Target Modality Routing: IL1B ===")
        mod = client.therapeutics.gene_modality("IL1B")
        drugs_list = mod.get("drugs") or []
        top_drug_names = [str(d.get("name") or d.get("chembl_id")) for d in drugs_list[:5] if isinstance(d, dict)]
        print(
            f"Gene=IL1B | Tractable domain={mod.get('has_tractable_domain')} "
            f"| Cytoprotective={mod.get('is_cytoprotective')} "
            f"| Indexed clinical drugs={len(drugs_list)} ({', '.join(top_drug_names)})"
        )


if __name__ == "__main__":
    main()
