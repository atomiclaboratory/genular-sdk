"""Unit tests for the 3-line `genular.audit()` workflow, `AuditReport`, and shareable report API."""

from __future__ import annotations

import json

import httpx
import pandas as pd
import pytest

import genular as gn
from genular import AuditReport, GenularClient


def test_prepare_markers_normalizes_scanpy_and_seurat_tables():
    # 1. Scanpy rank_genes_groups_df output (includes downregulated + non-sig rows)
    scanpy_df = pd.DataFrame(
        {
            "group": ["0_Mono", "0_Mono", "0_Mono", "0_Mono", "1_B"],
            "names": ["CD14", "ISG15", "DOWN_GENE", "NONSIG_GENE", "MS4A1"],
            "scores": [18.5, 16.2, -9.4, 2.1, 21.0],
            "logfoldchanges": [3.1, 3.4, -2.5, 0.9, 3.8],
            "pvals_adj": [1e-80, 1e-72, 1e-20, 0.42, 1e-90],
            "pct_nz_group": [0.92, 0.91, 0.12, 0.30, 0.93],
            "pct_nz_reference": [0.08, 0.18, 0.65, 0.28, 0.02],
        }
    )
    norm_sc, src_sc, stats_sc = gn.tl.prepare_markers_for_audit(scanpy_df)
    assert src_sc == "scanpy"
    assert stats_sc["n_raw_rows"] == 5
    assert stats_sc["n_filtered_rows"] == 3
    assert set(norm_sc["gene"]) == {"CD14", "ISG15", "MS4A1"}
    assert "pct_in" in norm_sc.columns and "pct_out" in norm_sc.columns
    assert float(norm_sc[norm_sc["gene"] == "ISG15"]["pct_in"].iloc[0]) == pytest.approx(0.91)

    # 2. Seurat FindAllMarkers output
    seurat_df = pd.DataFrame(
        {
            "p_val": [0.0, 0.0, 0.0],
            "avg_log2FC": [3.5, 2.9, -1.8],
            "pct.1": [0.95, 0.84, 0.10],
            "pct.2": [0.03, 0.09, 0.70],
            "p_val_adj": [1e-85, 1e-60, 1e-12],
            "cluster": ["CD8_T", "Mono", "Mono"],
            "gene": ["CD8A", "IFIT1", "NEG1"],
        }
    )
    norm_sr, src_sr, stats_sr = gn.tl.prepare_markers_for_audit(seurat_df)
    assert src_sr == "seurat"
    assert stats_sr["n_filtered_rows"] == 2
    assert set(norm_sr["gene"]) == {"CD8A", "IFIT1"}


def test_audit_report_workflow_and_revoke_mocked_transport():
    calls: list[tuple[str, str, dict | None]] = []

    def handler(request: httpx.Request) -> httpx.Response:
        path = request.url.path
        body = json.loads(request.content.decode("utf-8")) if request.content else None
        calls.append((request.method, path, body))

        if request.method == "POST" and path == "/api/v1/csi2/jobs":
            return httpx.Response(
                202,
                json={"status": "queued", "job": {"job_id": "csi_20261230_abc123", "status": "queued"}},
            )
        if request.method == "GET" and path == "/api/v1/csi2/jobs/csi_20261230_abc123":
            return httpx.Response(
                200,
                json={
                    "job_id": "csi_20261230_abc123",
                    "status": "completed",
                    "result": {
                        "workflow": "marker_audit",
                        "context_requested": "overall",
                        "provenance": {"version": "CSI2.8.0", "release_id": "csi2_gold_full_uncapped_v2_8_r1"},
                        "summary": {
                            "n_clusters": 1,
                            "n_markers_audited": 3,
                            "n_canonical_replicated": 1,
                            "n_context_shifted_or_novel": 1,
                            "n_technical_or_ambient_artifact": 1,
                            "mean_purity_before": 55.0,
                            "mean_purity_after": 92.0,
                            "delta_csi_mode": "de_estimated",
                        },
                        "cluster_summaries": [
                            {
                                "cluster": "0_Mono",
                                "inferred_cell_id": "CL0000576",
                                "inferred_cell_name": "monocyte",
                                "cluster_purity_score": 55.0,
                                "cluster_purity_after_filter": 92.0,
                                "top_cohort_specific": ["ISG15 (+51.5)"],
                            }
                        ],
                        "audited_markers": [
                            {
                                "cluster": "0_Mono",
                                "symbol": "CD14",
                                "cohort_log2fc": 3.1,
                                "atlas_target_csi_score": 79.0,
                                "delta_csi_est": 6.9,
                                "quadrant": "canonical_replicated",
                                "quadrant_label": "Replicated Canonical Anchor",
                                "artifact_flag": None,
                            },
                            {
                                "cluster": "0_Mono",
                                "symbol": "ISG15",
                                "cohort_log2fc": 3.4,
                                "atlas_target_csi_score": 32.3,
                                "delta_csi_est": 51.5,
                                "quadrant": "context_shifted_or_novel",
                                "quadrant_label": "Cohort-Specific / Context-Shifted Candidate",
                                "artifact_flag": None,
                            },
                            {
                                "cluster": "0_Mono",
                                "symbol": "RPL13",
                                "cohort_log2fc": 1.4,
                                "atlas_target_csi_score": 6.4,
                                "delta_csi_est": 3.4,
                                "quadrant": "technical_or_ambient_artifact",
                                "quadrant_label": "Artifact / Confounder Alert",
                                "artifact_flag": "ribosomal_biogenesis",
                            },
                        ],
                    },
                },
            )
        if request.method == "POST" and path == "/api/v1/csi2/reports":
            assert body is not None
            assert body["job_id"] == "csi_20261230_abc123"
            assert body["password"] == "lab2026"
            assert body["expires_in"] == "never"
            assert body["shred_source_job"] is True
            return httpx.Response(
                201,
                json={
                    "status": "ok",
                    "slug": "aud_0123456789abcdef",
                    "url": "https://genular.atomic-lab.org/audit/aud_0123456789abcdef",
                    "title": "COVID-19 PBMC Audit",
                    "is_password_protected": True,
                    "delta_csi_mode": "de_estimated",
                    "retention": "never",
                    "created_at": "2026-12-30T07:00:00+00:00",
                    "expires_at": None,
                    "provenance": {"version": "CSI2.8.0", "release_id": "csi2_gold_full_uncapped_v2_8_r1"},
                },
            )
        if request.method == "DELETE" and path == "/api/v1/csi2/reports/aud_0123456789abcdef":
            return httpx.Response(200, json={"status": "revoked", "slug": "aud_0123456789abcdef"})
        raise AssertionError(f"Unexpected request: {request.method} {path}")

    transport = httpx.MockTransport(handler)
    client = GenularClient(api_key="genular_live_0123456789abcdef", base_url="https://genular.atomic-lab.org", enable_cache=False)
    client._transport._client = httpx.Client(transport=transport, base_url="https://genular.atomic-lab.org")

    markers = pd.DataFrame(
        {
            "group": ["0_Mono", "0_Mono", "0_Mono"],
            "names": ["CD14", "ISG15", "RPL13"],
            "logfoldchanges": [3.1, 3.4, 1.4],
            "pvals_adj": [1e-80, 1e-72, 1e-12],
            "pct_nz_group": [0.92, 0.91, 0.99],
            "pct_nz_reference": [0.08, 0.18, 0.95],
        }
    )

    rep = gn.audit(
        markers,
        title="COVID-19 PBMC Audit",
        password="lab2026",
        expires_in="never",
        client=client,
    )
    assert isinstance(rep, AuditReport)
    assert rep.url == "https://genular.atomic-lab.org/audit/aud_0123456789abcdef"
    assert rep.password_protected is True
    assert rep.retention == "never"
    assert list(rep.replicated["symbol"]) == ["CD14"]
    assert list(rep.cohort_specific["symbol"]) == ["ISG15"]
    assert list(rep.artifacts["symbol"]) == ["RPL13"]
    assert set(rep.clean_df["symbol"]) == {"CD14", "ISG15"}
    assert isinstance(rep.intelligence, dict)
    assert isinstance(rep.executive_brief, list)
    assert isinstance(rep.pathway_impact, dict)
    assert isinstance(rep.validation_panels, dict)
    assert isinstance(rep.translational_actionability, dict)
    assert isinstance(rep.clinical_genetics, dict)
    assert isinstance(rep.reproducibility_kit, dict)
    assert "aud_0123456789abcdef" in repr(rep)
    assert "https://genular.atomic-lab.org/audit/aud_0123456789abcdef" in rep._repr_html_()

    revoked = rep.revoke()
    assert revoked["status"] == "revoked"
    client.close()
