"""Unit, CLI, live 12-domain API, and AnnData/Scanpy single-cell integration tests for genular v2.2.0."""

from __future__ import annotations

import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from typer.testing import CliRunner

import genular as gn
from genular._cache import ReleaseBoundCache
from genular.cli import app as cli_app
from genular.config import GenularConfig, clear_saved_credentials, mask_api_key, save_credentials
from genular.endpoints.cells import normalize_cell_id
from genular.endpoints.diseases import normalize_disease_id
from genular.models import ContextualNetworkResult, ReleaseProvenance

LIVE_KEY = os.environ.get("GENULAR_API_KEY", "").strip()
LIVE_URL = os.environ.get("GENULAR_BASE_URL", "https://genular.atomic-lab.org").strip()
requires_live_api = pytest.mark.skipif(
    not LIVE_KEY,
    reason="Set GENULAR_API_KEY to run live Genular CSI integration & Scanpy tests.",
)


# ---------------------------------------------------------------------------
# 1. Fast Offline Unit & Security Invariant Tests
# ---------------------------------------------------------------------------


def test_api_key_masking_and_config_redaction(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    secret = "deadbeef0123456789abcdef0123456789abcdef0123456789abcdef9876"
    assert mask_api_key(None) == "<unset>"
    assert mask_api_key("short") == "***"
    masked = mask_api_key(secret)
    assert masked == "deadbe...9876"
    assert secret not in masked

    monkeypatch.delenv("GENULAR_API_KEY", raising=False)
    monkeypatch.setenv("GENULAR_CONFIG_DIR", str(tmp_path / "cfg"))
    cred_file = save_credentials(api_key=secret, base_url="http://127.0.0.1")
    assert cred_file.is_file()
    assert oct(cred_file.stat().st_mode & 0o777) == "0o600"

    cfg = GenularConfig.resolve()
    assert cfg.api_key == secret
    assert secret not in repr(cfg)

    # Verify GENULAR_API_KEY environment variable takes precedence over saved credentials
    monkeypatch.setenv("GENULAR_API_KEY", "env_override_token_1234567890")
    assert GenularConfig.resolve().api_key == "env_override_token_1234567890"

    assert clear_saved_credentials() is True
    assert not cred_file.exists()


def test_ontology_normalizers_and_provenance_extraction() -> None:
    assert normalize_cell_id("CL:0000907") == "CL0000907"
    assert normalize_cell_id(" cl0000236 ") == "CL0000236"
    assert normalize_disease_id("MONDO:0100096") == "MONDO0100096"
    assert normalize_disease_id("UBERON0000178|MONDO0100096") == "UBERON0000178|MONDO0100096"

    prov = ReleaseProvenance.from_api_payload(
        {
            "metric": "csi2_score",
            "baselineSelector": "primary",
            "release": {
                "csiReleaseId": "csi2_gold_full_r1",
                "csiDerivedGenerationId": "csi2_gold_full_r1_v4_gen1",
                "csiOntologySnapshotId": "snap123",
                "csiVersion": "CSI2.6.0",
            },
        }
    )
    assert prov.release_id == "csi2_gold_full_r1"
    assert prov.version == "CSI2.6.0"
    assert prov.ontology_snapshot_id == "snap123"


def test_release_bound_sqlite_cache_ttl_and_invalidation(tmp_path: Path) -> None:
    cache = ReleaseBoundCache(cache_dir=tmp_path)
    k_v1 = ReleaseBoundCache.make_key(
        base_url="http://127.0.0.1",
        method="POST",
        path="/api/v1/gene/search",
        params=None,
        json_body={"q": "CD8A"},
        release_tag="r1",
    )
    k_v2 = ReleaseBoundCache.make_key(
        base_url="http://127.0.0.1",
        method="POST",
        path="/api/v1/gene/search",
        params=None,
        json_body={"q": "CD8A"},
        release_tag="r2",
    )
    assert k_v1 != k_v2
    cache.set(k_v1, {"ok": True}, ttl_seconds=60, release_tag="r1")
    assert cache.get(k_v1) == {"ok": True}
    assert cache.get(k_v2) is None
    assert cache.stats()["entries"] == 1
    assert cache.clear() == 1
    assert cache.get(k_v1) is None


def test_contextual_network_result_structure() -> None:
    res = ContextualNetworkResult(
        nodes=[
            {"id": "ENSG00000153563", "label": "CD8A", "scoreTarget": 87.3},
            {"id": "ENSG00000172116", "label": "CD8B", "scoreTarget": 85.1},
        ],
        edges=[{"source": "ENSG00000153563", "target": "ENSG00000172116", "score": 999}],
        provenance=ReleaseProvenance(release_id="csi2_gold_full_r1", version="CSI2.6.0"),
    )
    assert len(res.nodes) == 2
    assert len(res.edges) == 1
    assert res.nodes_df().shape[0] == 2
    assert res.edges_df().shape[0] == 1


def test_contextual_network_to_networkx() -> None:
    pytest.importorskip("networkx")
    res = ContextualNetworkResult(
        nodes=[
            {"id": "ENSG00000153563", "label": "CD8A", "scoreTarget": 87.3},
            {"id": "ENSG00000172116", "label": "CD8B", "scoreTarget": 85.1},
        ],
        edges=[{"source": "ENSG00000153563", "target": "ENSG00000172116", "score": 999}],
        provenance=ReleaseProvenance(release_id="csi2_gold_full_r1", version="CSI2.6.0"),
    )
    G = res.to_networkx()
    assert G.number_of_nodes() == 2
    assert G.number_of_edges() == 1
    assert G.nodes["ENSG00000153563"]["label"] == "CD8A"


def test_cli_version_and_help() -> None:
    from genular._http import build_user_agent

    ua_sdk = build_user_agent("sdk")
    ua_cli = build_user_agent("cli")
    assert ua_sdk.startswith(f"genular-python/{gn.__version__} (Python/")
    assert "; sdk; +https://genular.atomic-lab.org)" in ua_sdk
    assert "; cli; +https://genular.atomic-lab.org)" in ua_cli
    assert ua_sdk.isascii() and ua_cli.isascii()

    runner = CliRunner()
    r_ver = runner.invoke(cli_app, ["--version"])
    assert r_ver.exit_code == 0
    assert gn.__version__ in r_ver.stdout

    r_help = runner.invoke(cli_app, ["--help"])
    assert r_help.exit_code == 0
    for cmd in ("release", "gene", "cell", "address", "safety", "audit", "disease", "predict", "auth"):
        assert cmd in r_help.stdout


# ---------------------------------------------------------------------------
# 2. Live CSI End-to-End API, Scanpy/AnnData & Visualization Tests
# ---------------------------------------------------------------------------


@requires_live_api
def test_live_all_domains_and_cli(tmp_path: Path) -> None:
    with gn.GenularClient(api_key=LIVE_KEY, base_url=LIVE_URL) as client:
        who = client.whoami()
        assert who.valid is True
        assert who.rate_limit > 0

        rel = client.release_info()
        assert rel.release_id and rel.release_id.startswith("csi2_")
        assert rel.version and rel.version.startswith("CSI")

        cells_3d = client.system.csi_insights_cells_df(space="cells")
        assert len(cells_3d) >= 900

        # Genes + Multi-Omic + Archival + Reproducibility Bundle
        cd8_df = client.genes.associations("CD8A", limit=15)
        assert not cd8_df.empty
        assert cd8_df.attrs["genular_provenance"]["release_id"] == rel.release_id

        tp53_mo = client.genes.multiomic("TP53")
        assert tp53_mo["symbol"] == "TP53"
        assert tp53_mo["geneId"] == 7157

        arch = client.genes.archival_lookup("CD8A", cell_id="CL0000907", limit=5)
        assert not arch.empty

        bdir = client.genes.download_bundle("CD8A", tmp_path, extract=True)
        assert (bdir / "manifest.json").is_file()
        assert (bdir / "gene_metadata.json").is_file()
        assert (bdir / "reproduce_analysis.R").is_file()
        assert (bdir / "reproduce_analysis.py").is_file()
        assert not (bdir / "csi2_associations.csv").exists()

        # Cells + GMT + Plasticity
        mk = client.cells.markers("CL0000907", limit=10)
        assert "LTB" in mk["symbol"].tolist() or "IL7R" in mk["symbol"].tolist()
        gmt_file = tmp_path / "sigs.gmt"
        gmt = client.cells.to_gmt(["CL0000907", "CL0000236"], top_n=10, save_path=gmt_file)
        assert len(gmt) == 2 and gmt_file.is_file()

        plast = client.cells.plasticity(
            "CL0000625",
            ["UBERON0000178|PATO0000461", "UBERON0000178|MONDO0100096"],
            top_n=10,
        )
        assert "heatmap" in plast

        # Target Search
        quota = client.address.quota()
        assert quota["unlimited"] is True
        audit = client.address.audit_gene_safety("ERBB2")
        assert audit["status"] == "success"
        dd = client.address.organ_drilldown("ERBB2", "lung_respiratory")
        assert isinstance(dd, pd.DataFrame) and not dd.empty

        # Disease + Pathway + Interactome
        cmp_df = client.diseases.compare("MONDO0100096", "PATO0000461", limit=10)
        assert not cmp_df.empty
        ora_df = client.pathways.enrich_ora({"CD8": ["CD8A", "CD8B", "CD3D", "LCK"]}, pathway_source="reactome")
        assert not ora_df.empty
        net = client.interactome.contextual_network("CL0000907")
        assert net.to_networkx().number_of_nodes() >= 5
        assert not client.interactome.protein_drugs("EGFR").empty

        # Matplotlib plots smoke verification (non-interactive Agg backend)
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        ax1 = gn.pl.markers(mk, top_n=8)
        ax2 = gn.pl.organ_safety(audit)
        ax3 = gn.pl.plasticity_heatmap(plast)
        ax4 = gn.pl.disease_comparison(cmp_df, top_n=8)
        assert all(ax is not None for ax in (ax1, ax2, ax3, ax4))
        plt.close("all")

    # CLI live check
    runner = CliRunner()
    env = {"GENULAR_API_KEY": LIVE_KEY, "GENULAR_BASE_URL": LIVE_URL}
    res = runner.invoke(cli_app, ["predict", "MS4A1,CD79A,CD79B,CD19", "-n", "3"], env=env)
    assert res.exit_code == 0
    assert "CL0000236" in res.stdout or "B cell" in res.stdout


@requires_live_api
def test_live_scanpy_anndata_cluster_annotation_and_deconvolution() -> None:
    import anndata as ad
    import scanpy as sc

    rng = np.random.default_rng(42)
    b_genes = ["MS4A1", "CD79A", "CD79B", "CD19", "BANK1", "PAX5"]
    cd8_genes = ["CD8A", "CD8B", "GZMB", "PRF1", "NKG7", "CD3D"]
    mono_genes = ["CD14", "LYZ", "S100A8", "S100A9", "FCN1", "VCAN"]
    bg_genes = ["ACTB", "GAPDH", "B2M", "MALAT1", "EEF1A1", "PTPRC"]
    all_genes = b_genes + cd8_genes + mono_genes + bg_genes

    n_per = 20
    X = rng.poisson(0.2, size=(n_per * 3, len(all_genes))).astype(np.float32)
    X[0:n_per, 0:6] += 8.0          # Cluster 0: B cells
    X[n_per : 2 * n_per, 6:12] += 8.0   # Cluster 1: CD8 cytotoxic T cells
    X[2 * n_per : 3 * n_per, 12:18] += 8.0  # Cluster 2: Monocytes

    obs = pd.DataFrame(
        {
            "leiden": pd.Categorical(["0"] * n_per + ["1"] * n_per + ["2"] * n_per),
            "donor": ["D1", "D2"] * (3 * n_per // 2),
        },
        index=[f"cell_{i}" for i in range(3 * n_per)],
    )
    adata = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=all_genes))
    sc.tl.rank_genes_groups(adata, groupby="leiden", method="wilcoxon")

    with gn.GenularClient(api_key=LIVE_KEY, base_url=LIVE_URL) as client:
        gn.tl.annotate_adata(adata, groupby="leiden", top_n=6, client=client)
        gn.tl.score_signatures(adata, ["CL0000236", "CL0000907"], top_n=25, client=client)
        deconv_df = gn.tl.deconvolve_pseudobulk(adata, sample_key="donor", max_results=5, client=client)

    assert "genular_cell_type" in adata.obs.columns
    assert "genular_cell_id" in adata.obs.columns
    prov_rid = str(adata.uns["genular"]["provenance"].get("release_id") or "")
    assert prov_rid.startswith("csi2_")

    c0_label = str(adata.obs.loc[adata.obs["leiden"] == "0", "genular_cell_type"].iloc[0]).lower()
    assert "b cell" in c0_label or "b lineage" in c0_label

    # Verify CSI signature scores are significantly higher on their cognate cluster
    b_score_in_c0 = adata.obs.loc[adata.obs["leiden"] == "0", "csi_CL0000236"].mean()
    b_score_in_c1 = adata.obs.loc[adata.obs["leiden"] == "1", "csi_CL0000236"].mean()
    assert b_score_in_c0 > b_score_in_c1
    assert isinstance(deconv_df, pd.DataFrame) and not deconv_df.empty
