"""Unit and live integration tests for Cohort Analysis endpoints and AnnData workflows."""

from __future__ import annotations

import os

import numpy as np
import pandas as pd
import pytest

import genular
from genular import GenularClient


def _make_synthetic_adata():
    anndata = pytest.importorskip("anndata")
    rng = np.random.default_rng(42)
    genes = [
        "CD8A", "CD8B", "GZMB", "PRF1", "NKG7", "CD3D", "ISG15", "HBB", "RPS12",
        "MS4A1", "CD79A", "CD79B", "BANK1", "PAX5", "CD19", "MT-CO1",
        "CD14", "S100A8", "S100A9", "LYZ", "VCAN", "FCN1",
    ]
    n_cells = 180
    donors = [f"Donor_{i % 3 + 1}" for i in range(n_cells)]
    clusters = (["CD8_T"] * 60) + (["B_Cell"] * 60) + (["Mono"] * 60)
    X = rng.poisson(0.2, size=(n_cells, len(genes))).astype(np.float32)
    X[:60, 0:7] += rng.poisson(18, size=(60, 7))
    X[:60, 7:9] += rng.poisson(6, size=(60, 2))  # simulated ambient HBB + RPS12
    X[60:120, 9:15] += rng.poisson(18, size=(60, 6))
    X[60:120, 15] += rng.poisson(5, size=60)
    X[120:, 16:22] += rng.poisson(20, size=(60, 6))

    obs = pd.DataFrame({"leiden": clusters, "donor_id": donors}, index=[f"cell_{i}" for i in range(n_cells)])
    var = pd.DataFrame(index=genes)
    return anndata.AnnData(X=X, obs=obs, var=var)


def test_local_adata_extractors_zero_network():
    adata = _make_synthetic_adata()
    markers_df = genular.tl.extract_adata_markers_table(adata, groupby="leiden", top_n=10)
    assert set(["cluster", "gene", "log2fc", "pval_adj"]).issubset(markers_df.columns)
    assert set(markers_df["cluster"].unique()) == {"CD8_T", "B_Cell", "Mono"}

    pb_df = genular.tl.extract_adata_donor_pseudobulk(adata, donor_key="donor_id", groupby="leiden", min_cells_per_group=5)
    assert set(["donor_id", "cluster", "gene", "mean_cp10k", "n_detected", "n_cells"]).issubset(pb_df.columns)
    assert pb_df["donor_id"].nunique() == 3
    assert pb_df["cluster"].nunique() == 3

    # Verify Scanpy structured-array rank_genes_groups extraction (pvals_adj ndarray + positive LFC filter)
    adata.uns["rank_genes_groups"] = {
        "names": np.rec.fromarrays([["CD8A", "CD8B", "HBB"], ["MS4A1", "CD79A", "CD8A"]], names=["CD8_T", "B_Cell"]),
        "logfoldchanges": np.rec.fromarrays([[3.2, 2.8, -1.5], [3.5, 3.1, -2.0]], names=["CD8_T", "B_Cell"]),
        "pvals_adj": np.rec.fromarrays([[1e-20, 1e-18, 0.4], [1e-25, 1e-22, 0.8]], names=["CD8_T", "B_Cell"]),
    }
    rgg_df = genular.tl.extract_adata_markers_table(adata, groupby="leiden", top_n=10)
    assert list(rgg_df[rgg_df["cluster"] == "CD8_T"]["gene"]) == ["CD8A", "CD8B"]
    assert list(rgg_df[rgg_df["cluster"] == "B_Cell"]["gene"]) == ["MS4A1", "CD79A"]
    assert (rgg_df["log2fc"] > 0).all()


@pytest.mark.skipif(not os.environ.get("GENULAR_LIVE_BASE_URL"), reason="Set GENULAR_LIVE_BASE_URL to run live tests")
def test_live_cohort_presets_and_workflows():
    base_url = os.environ["GENULAR_LIVE_BASE_URL"]
    api_key = os.environ.get("GENULAR_API_KEY", "")

    # 1. Guest preset access (no API key required)
    with GenularClient(api_key="", base_url=base_url, enable_cache=False) as guest:
        presets = guest.cohort.presets()
        assert len(presets) == 3
        p1 = guest.cohort.get_preset("pbmc_immune_10x_audit")
        assert p1["workflow"] == "marker_audit"
        q_guest = guest.cohort.quota()
        assert q_guest.tier == "guest" and not q_guest.can_submit_jobs

    if not api_key:
        return

    # 2. Authenticated AnnData workflows + Zero-Knowledge passphrase + auto Crypto-Shred
    adata = _make_synthetic_adata()
    with GenularClient(api_key=api_key, base_url=base_url, enable_cache=False) as client:
        q = client.cohort.quota()
        assert q.authenticated and q.can_submit_jobs and q.daily_jobs_limit > 0

        audit_df = genular.tl.audit_markers(
            adata,
            groupby="leiden",
            retention_ttl="1h",
            passphrase="PyTestZkPassphrase!2026",
            shred_after_fetch=True,
            client=client,
        )
        assert not audit_df.empty
        assert "technical_or_ambient_artifact" in set(audit_df["quadrant"])
        assert audit_df.attrs.get("genular_provenance", {}).get("release_id")

        genular.tl.annotate_clusters_csi(
            adata,
            groupby="leiden",
            retention_ttl="1h",
            shred_after_fetch=True,
            client=client,
        )
        assert "genular_csi_cell_id" in adata.obs.columns
        assert adata.obs["genular_csi_cell_id"].nunique() >= 2

        shift_df = genular.tl.score_cohort_csi(
            adata,
            donor_key="donor_id",
            groupby="leiden",
            retention_ttl="1h",
            shred_after_fetch=True,
            client=client,
        )
        assert not shift_df.empty
        assert "delta_csi" in shift_df.columns
