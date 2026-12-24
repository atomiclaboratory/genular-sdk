"""Unit, CLI, and live end-to-end scientific workflow tests for Genular Python SDK v2.2.0."""

from __future__ import annotations

import os
from pathlib import Path

import pandas as pd
import pytest
from typer.testing import CliRunner

import genular as gn
from genular._cache import ReleaseBoundCache
from genular.cli import app as cli_app
from genular.endpoints.tissues import normalize_tissue_id
from genular.exceptions import GenularAuthError

LIVE_KEY = os.environ.get("GENULAR_API_KEY", "").strip()
LIVE_URL = os.environ.get("GENULAR_BASE_URL", "https://genular.atomic-lab.org").strip()
requires_live_api = pytest.mark.skipif(
    not LIVE_KEY,
    reason="Set GENULAR_API_KEY to run live Genular v2.2.0 API & workflow tests.",
)


# ---------------------------------------------------------------------------
# 1. Fast Offline Unit Tests
# ---------------------------------------------------------------------------


def test_v22_version_and_namespaces() -> None:
    assert gn.__version__ == "2.3.0"
    with gn.GenularClient(base_url="http://127.0.0.1", enable_cache=False) as client:
        for ns in (
            "system",
            "genes",
            "cells",
            "tissues",
            "address",
            "cohort",
            "vcd",
            "diseases",
            "pathways",
            "interactome",
            "therapeutics",
            "expression",
            "discovery",
            "ecosystem",
            "proteome",
        ):
            assert hasattr(client, ns), f"Missing namespace client.{ns}"


def test_tissue_normalizer() -> None:
    assert normalize_tissue_id("UBERON:0002048") == "UBERON0002048"
    assert normalize_tissue_id(" uberon0000178 ") == "UBERON0000178"
    assert normalize_tissue_id("UBERON0002048|MONDO0100096") == "UBERON0002048|MONDO0100096"


def test_cache_key_isolates_guest_vs_authenticated_scopes(tmp_path: Path) -> None:
    cache = ReleaseBoundCache(cache_dir=tmp_path)
    k_anon = ReleaseBoundCache.make_key(
        base_url="https://genular.atomic-lab.org",
        method="GET",
        path="/api/v1/drug/CHEMBL941",
        params=None,
        json_body=None,
        release_tag="r1",
        auth_scope="anon",
    )
    k_member = ReleaseBoundCache.make_key(
        base_url="https://genular.atomic-lab.org",
        method="GET",
        path="/api/v1/drug/CHEMBL941",
        params=None,
        json_body=None,
        release_tag="r1",
        auth_scope="key:abcdef123456",
    )
    assert k_anon != k_member
    cache.set(k_anon, {"locked": True}, ttl_seconds=60, release_tag="r1")
    cache.set(k_member, {"locked": False}, ttl_seconds=60, release_tag="r1")
    assert cache.get(k_anon) == {"locked": True}
    assert cache.get(k_member) == {"locked": False}


def test_auth_error_exposes_reason_and_locked_counts() -> None:
    err = GenularAuthError(
        "Auth required",
        status_code=403,
        endpoint="/api/v1/modulation/restore",
        payload={"status": "auth_required", "reason": "custom_ecosystem", "locked_counts": {"total_drugs": 20}},
    )
    assert err.reason == "custom_ecosystem"
    assert err.locked_counts == {"total_drugs": 20}


def test_cli_exposes_v22_subcommands() -> None:
    runner = CliRunner()
    res = runner.invoke(cli_app, ["--help"])
    assert res.exit_code == 0
    for cmd in ("restore", "drug", "expression", "tissue"):
        assert cmd in res.output


# ---------------------------------------------------------------------------
# 2. Live API Parity & End-to-End Scientific Workflows
# ---------------------------------------------------------------------------


@requires_live_api
def test_live_workflow_therapeutics_and_state_restoration(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv("GENULAR_CACHE_DIR", str(tmp_path / "cache_therapeutics"))

    # Guest preview vs. authenticated member isolation on identical cache directory
    with gn.GenularClient(api_key="", base_url=LIVE_URL, enable_cache=True) as guest:
        guest_drug = guest.therapeutics.drug_profile("CHEMBL941")
        assert guest_drug["available"] is True
        assert guest_drug.get("access", {}).get("authenticated") is False
        assert guest_drug.get("dose_simulation", {}).get("locked") is True

        with pytest.raises(GenularAuthError) as exc_info:
            guest.therapeutics.simulate_dose("CHEMBL941", pC=6.5)
        assert exc_info.value.status_code == 403
        assert exc_info.value.reason == "drug_dose_simulator"

    with gn.GenularClient(api_key=LIVE_KEY, base_url=LIVE_URL, enable_cache=True) as client:
        # 1. Status & benchmark
        st = client.therapeutics.status()
        assert st.get("available") is True
        bm = client.therapeutics.benchmark()
        assert bm.get("available") is True

        # 2. Drug profile must NOT return stale guest cached teaser
        member_drug = client.therapeutics.drug_profile("CHEMBL941")
        assert member_drug["available"] is True
        assert member_drug.get("access", {}).get("authenticated") is True
        assert not member_drug.get("dose_simulation", {}).get("locked", False)
        assert len(member_drug.get("targets") or []) > 5

        # 3. Drug directory search
        drugs_df = client.therapeutics.list_drugs(search="imatinib", per_page=5)
        assert isinstance(drugs_df, pd.DataFrame) and not drugs_df.empty

        # 4. Matched ecosystems -> State Restoration -> Top candidate dose simulation
        eco_df = client.therapeutics.ecosystems(search="influenza", per_page=5)
        assert isinstance(eco_df, pd.DataFrame) and not eco_df.empty

        plan = client.therapeutics.restore(
            "MONDO0005812",
            tissue_id="UBERON0000178",
            max_drugs=10,
            evidence_mode="all",
        )
        assert plan.get("available") is True
        assert plan.get("access", {}).get("authenticated") is True
        tier1 = plan.get("restoration_plan", {}).get("tier1_drugs") or []
        assert len(tier1) >= 3

        top_chembl = tier1[0]["chembl_id"]
        sim = client.therapeutics.simulate_dose(top_chembl, pC=6.5)
        assert sim.get("available") is True
        assert len(sim.get("organs") or []) == 12

        # 5. Gene modality routing via both namespaces
        mod = client.genes.modality("EGFR")
        assert mod.get("available") is True
        assert not mod.get("locked", False)
        assert len(mod.get("drugs") or []) > 0


@requires_live_api
def test_live_workflow_expression_tissues_discovery_proteome_and_sc_verify() -> None:
    with gn.GenularClient(api_key=LIVE_KEY, base_url=LIVE_URL, enable_cache=False) as client:
        # 1. Expression Explorer: status, search, multi-gene dotplot, paired healthy comparison, dot profile
        exp_st = client.expression.status()
        assert exp_st.get("available") is True
        exp_genes = client.expression.search_genes("CD8A", limit=5)
        assert isinstance(exp_genes, pd.DataFrame) and not exp_genes.empty
        exp_cells = client.expression.search_cells("T cell", limit=5)
        assert isinstance(exp_cells, pd.DataFrame) and not exp_cells.empty
        exp_studies = client.expression.search_studies("covid", limit=5)
        assert isinstance(exp_studies, pd.DataFrame) and not exp_studies.empty

        dot_df = client.expression.dotplot(
            ["CD3D", "CD8A", "MS4A1", "NKG7"],
            tissue="UBERON0000178",
            max_cell_types=10,
        )
        assert isinstance(dot_df, pd.DataFrame) and not dot_df.empty
        assert {"cell_id", "symbol", "pct", "expr_all", "csi"}.issubset(dot_df.columns)

        dp = client.expression.dot_profile("CD8A", "CL0000907")
        assert dp.get("status") == "success"
        assert len(dp.get("organs") or []) > 0

        # 2. Tissues: browse, suggest, details, disease rewiring, compare
        t_df = client.tissues.list(search="lung", limit=5)
        assert isinstance(t_df, pd.DataFrame) and not t_df.empty
        t_sug = client.tissues.suggest("blood", limit=5)
        assert isinstance(t_sug, pd.DataFrame) and not t_sug.empty
        t_det = client.tissues.details("UBERON0002048", limit=25)
        assert t_det.get("tissue", {}).get("cleanId") == "UBERON0002048"
        t_rw = client.tissues.disease_rewiring("UBERON0002048", "MONDO0100096")
        assert t_rw.get("matchedCellCount", 0) > 0
        t_cmp = client.tissues.compare("UBERON0002048", "UBERON0000178", limit=15)
        assert isinstance(t_cmp, pd.DataFrame) and not t_cmp.empty

        # 3. Pathway disease rewiring
        pw_rw = client.pathways.disease_rewiring("R-HSA-168256", "MONDO0100096")
        assert pw_rw.get("matchedCellCount", 0) > 0

        # 4. Cross-Axis Discovery Atlases (authenticated unlocked)
        d_st = client.discovery.status()
        assert d_st.get("available") is True
        org_lb = client.discovery.organ_plasticity_atlas(as_dataframe=True)
        assert isinstance(org_lb, pd.DataFrame) and not org_lb.empty
        macro = client.discovery.cell_organ_plasticity("CL0000235")
        assert macro.get("available") is True
        assert not macro.get("locked", False)
        assert len(macro.get("organs") or []) >= 4
        pan_df = client.discovery.pan_disease_atlas(as_dataframe=True)
        assert isinstance(pan_df, pd.DataFrame) and not pan_df.empty
        cov_conv = client.discovery.disease_convergence("MONDO0100096")
        assert cov_conv.get("available") is True
        assert not cov_conv.get("locked", False)

        # 5. Proteome x CSI
        p_st = client.proteome.status()
        assert p_st.get("ready") is True
        p_gene = client.proteome.gene("EGFR")
        assert p_gene.get("status") == "success"
        p_pep = client.proteome.map_peptides(["MELAALCRWGLLLALLPPGA"], as_dataframe=True)
        assert isinstance(p_pep, pd.DataFrame) and not p_pep.empty
        p_dom = client.proteome.domains(query="kinase", limit=10)
        assert isinstance(p_dom, pd.DataFrame) and not p_dom.empty
        p_js = client.proteome.joint_space(limit_pairs=5)
        assert p_js.get("status") == "success"

        # 6. Incremental additions: Target Search sc-verify + benchmark, cell hierarchy, dataset provenance, cohort preset export
        quota = client.address.quota()
        assert quota.get("authenticated") is True
        assert quota.get("unlimited") is True
        bm_addr = client.address.benchmark_summary()
        assert bm_addr.get("status") == "success"
        sc_ver = client.address.verify_single_cell(["CD8A", "CD3D"], gate_type="AND", cell_id="CL0000907")
        assert sc_ver.get("status") == "success"
        hmap = client.cells.hierarchy_map()
        assert hmap.get("scored_count", 0) > 100
        prov_df = client.system.dataset_provenance(entity_type="gene", entity_id="925", limit=5)
        assert isinstance(prov_df, pd.DataFrame) and not prov_df.empty
