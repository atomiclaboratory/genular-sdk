#!/usr/bin/env python3
"""Example 12: 3-Line Shareable Cohort Audit Report (Scanpy / Seurat -> Genular Web Report + Print/PDF).

Demonstrates auditing a Scanpy `rank_genes_groups` marker table against the calibrated
Genular Cell Significance Index (CSI) atlas, separating Replicated Canonical Anchors
from Cohort-Specific (+ΔCSI) programs and Flagged Technical/Ambient Artifacts, and
publishing an optionally password-protected shareable report URL on genular.atomic-lab.org.

Usage:
    export GENULAR_API_KEY="genular_live_..."
    python examples/12_shareable_cohort_audit_report.py
"""

from __future__ import annotations

import os

import pandas as pd

import genular as gn


def main() -> None:
    if not os.environ.get("GENULAR_API_KEY"):
        raise SystemExit("Set GENULAR_API_KEY first (free academic keys at https://genular.atomic-lab.org/register).")

    # Example Scanpy `sc.get.rank_genes_groups_df(adata, group=None)` output from a COVID-19 PBMC cohort
    markers = pd.DataFrame(
        {
            "group": [
                "0_CD14_Mono", "0_CD14_Mono", "0_CD14_Mono", "0_CD14_Mono", "0_CD14_Mono",
                "0_CD14_Mono", "0_CD14_Mono", "0_CD14_Mono", "0_CD14_Mono",
                "1_CD8_T", "1_CD8_T", "1_CD8_T", "1_CD8_T", "1_CD8_T",
                "2_B_Cell", "2_B_Cell", "2_B_Cell", "2_B_Cell",
            ],
            "names": [
                "CD14", "LYZ", "VCAN", "ISG15", "IFIT1", "IFI6", "MX1", "RPL13", "HBB",
                "CD8A", "CD8B", "CD3D", "GZMK", "MT-CO1",
                "MS4A1", "CD79A", "BANK1", "TCL1A",
            ],
            "logfoldchanges": [
                3.1, 3.6, 2.8, 3.4, 3.1, 2.9, 2.7, 1.4, 2.1,
                3.4, 3.0, 2.7, 2.9, 1.6,
                3.8, 3.5, 2.9, 2.8,
            ],
            "pvals_adj": [
                1e-80, 1e-95, 1e-65, 1e-72, 1e-60, 1e-55, 1e-50, 1e-12, 1e-15,
                1e-85, 1e-78, 1e-70, 1e-60, 1e-18,
                1e-90, 1e-88, 1e-65, 1e-50,
            ],
            "pct_nz_group": [
                0.92, 0.98, 0.85, 0.91, 0.84, 0.87, 0.82, 0.99, 0.45,
                0.88, 0.82, 0.94, 0.72, 0.99,
                0.93, 0.95, 0.80, 0.76,
            ],
            "pct_nz_reference": [
                0.08, 0.14, 0.06, 0.18, 0.09, 0.15, 0.12, 0.95, 0.04,
                0.04, 0.03, 0.18, 0.05, 0.92,
                0.02, 0.03, 0.02, 0.04,
            ],
        }
    )

    # Single-call audit + shareable web report (set password="..." to lock the link)
    report = gn.audit(
        markers,
        title="COVID-19 PBMC Cohort Marker Audit (Scanpy Example)",
        context="UBERON0000178|PATO0000461",
        expires_in="90d",
    )
    print(report)
    print("\nTop Cohort-Specific (+ΔCSI) Programs:")
    print(report.cohort_specific[["cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "delta_csi_est"]].to_string(index=False))
    print("\nFlagged Technical & Ambient Artifacts:")
    print(report.artifacts[["cluster", "symbol", "artifact_flag", "artifact_reason"]].to_string(index=False))


if __name__ == "__main__":
    main()
