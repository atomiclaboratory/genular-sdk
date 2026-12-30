"""Comprehensive offline unit tests for all 11 Genular MCP tools, 3 resources, 3 prompts, and CLI."""

from __future__ import annotations

import asyncio
import json
from types import SimpleNamespace
from typing import Any

import pandas as pd
import pytest
from genular._http import build_user_agent
from genular.exceptions import (
    GenularAuthError,
    GenularNotFoundError,
    GenularQuotaExceededError,
    GenularRateLimitError,
    GenularValidationError,
)
from genular.models import ApiKeyStatus

from genular_mcp import cli, server


def _attach_prov(df: pd.DataFrame, release_id: str = "csi2_test_r1") -> pd.DataFrame:
    df.attrs["genular_provenance"] = {"release_id": release_id, "version": "CSI-Test"}
    return df


class _FakeClient:
    """Deterministic fake GenularClient exercising all MCP tool paths offline."""

    def __init__(self, *, authenticated: bool = True) -> None:
        self.authenticated = authenticated
        self.config = SimpleNamespace(
            base_url="https://genular.atomic-lab.org",
            api_key="gnl_secret_abcdef123456" if authenticated else None,
            enable_cache=True,
        )
        self.system = self._System(self)
        self.genes = self._Genes(self)
        self.cells = self._Cells(self)
        self.address = self._Address(self)
        self.vcd = self._Vcd(self)
        self.therapeutics = self._Therapeutics(self)
        self.diseases = self._Diseases(self)
        self.pathways = self._Pathways(self)
        self.ecosystem = self._Ecosystem(self)

    class _System:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def overview(self, *, use_cache: bool = True) -> dict[str, Any]:
            return {
                "status": "success",
                "release": {"release_id": "csi2_test_r1", "version": "TestRelease"},
                "metrics": {"scored_genes": 20000, "cell_types": 990},
            }

        def validate_key(self) -> ApiKeyStatus:
            return ApiKeyStatus(
                valid=True,
                name="Test User",
                username="test_mcp",
                organization="aTomic Laboratory",
                tier="academic",
                active=True,
                rate_limit=60,
                rate_limit_period=60,
                page_limit=500,
            )

        def citation(self) -> dict[str, Any]:
            return {
                "citation_text": "Tomic et al., Genular (aTomic Lab)",
                "bibtex": "@article{genular2024}",
            }

    class _Genes:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def resolve_gene(self, identifier: int | str) -> dict[str, Any]:
            raw = str(identifier).strip().upper()
            if raw == "UNKNOWN_XYZ":
                raise GenularNotFoundError(f"Gene '{identifier}' could not be resolved.")
            if raw in {"925", "CD8A"}:
                return {
                    "ncbi_gene_id": 925,
                    "symbol": "CD8A",
                    "name": "CD8 subunit alpha",
                    "ensembl_id": "ENSG00000153563",
                    "ensembl_ids": ["ENSG00000153563"],
                }
            return {
                "ncbi_gene_id": 931,
                "symbol": raw,
                "name": f"{raw} mock gene",
                "ensembl_id": "ENSG00000156738",
                "ensembl_ids": ["ENSG00000156738"],
            }

        def associations(self, gene_id: int | str, **kwargs: Any) -> pd.DataFrame:
            df = pd.DataFrame(
                [
                    {
                        "cell_id": "CL0000910",
                        "cell_name": "cytotoxic T cell",
                        "context": kwargs.get("context", "overall"),
                        "score": 87.3,
                        "calibratedProbability": 0.985,
                        "confidenceClass": "B",
                        "evidenceTier": "supported",
                        "q": 1e-12,
                        "cliffDelta": 0.95,
                        "prevalenceTarget": 0.654,
                        "prevalenceBaseline": 0.101,
                        "baselineMode": "lineage",
                    },
                    {
                        "cell_id": "CL0000625",
                        "cell_name": "CD8-positive, alpha-beta T cell",
                        "context": kwargs.get("context", "overall"),
                        "score": 73.1,
                        "calibratedProbability": 0.997,
                        "confidenceClass": "A",
                        "evidenceTier": "supported",
                        "q": 2e-55,
                        "cliffDelta": 0.86,
                        "prevalenceTarget": 0.756,
                        "prevalenceBaseline": 0.34,
                        "baselineMode": "sibling",
                    },
                ]
            )
            return _attach_prov(df)

        def contexts(self, gene_ids: Any, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame(
                    [
                        {"context": "UBERON0000178|PATO0000461", "label": "Blood | Healthy", "max_score": 86.1},
                    ]
                )
            )

        def harmonize(self, identifiers: list[str], **kwargs: Any) -> pd.DataFrame:
            if not self._p.authenticated:
                raise GenularAuthError("API key required", status_code=401)
            rows = [
                {
                    "input": x,
                    "status": "matched",
                    "matched_via": "canonical_symbol",
                    "ncbi_gene_id": 900 + i,
                    "symbol": "MS4A1" if x.upper() == "CD20" else x.upper(),
                    "ensembl_id": f"ENSG0000000{900 + i}",
                    "has_csi": True,
                }
                for i, x in enumerate(identifiers)
            ]
            df = _attach_prov(pd.DataFrame(rows))
            df.attrs["harmonize_summary"] = {"total_input": len(identifiers), "matched": len(identifiers)}
            return df

        def triage(self, identifiers: list[str], **kwargs: Any) -> dict[str, Any]:
            if not self._p.authenticated:
                raise GenularAuthError("API key required", status_code=401)
            df_g = _attach_prov(
                pd.DataFrame(
                    [
                        {
                            "ncbi_gene_id": 925,
                            "symbol": "CD8A",
                            "peak_csi": 87.3,
                            "confidence_class": "A",
                            "priority_score": 0.94,
                        },
                        {
                            "ncbi_gene_id": 378938,
                            "symbol": "MALAT1",
                            "peak_csi": 18.2,
                            "confidence_class": "D",
                            "priority_score": 0.12,
                        },
                    ]
                )
            )
            df_c = _attach_prov(
                pd.DataFrame(
                    [
                        {"cell_id": "CL0000625", "cell_name": "CD8-positive, alpha-beta T cell", "fdr_q": 1e-8},
                    ]
                )
            )
            return {"genes": df_g, "cell_convergence": df_c, "unmapped": []}

        def search(self, query_values: Any, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame(
                    [
                        {
                            "ncbi_gene_id": 925,
                            "symbol": "CD8A",
                            "top_cell_id": "CL0000625",
                            "top_cell_name": "CD8-positive, alpha-beta T cell",
                            "top_csi_score": 87.3,
                            "top_confidence_class": "A",
                        },
                        {
                            "ncbi_gene_id": 378938,
                            "symbol": "MALAT1",
                            "top_cell_id": "CL0000084",
                            "top_cell_name": "T cell",
                            "top_csi_score": 18.2,
                            "top_confidence_class": "D",
                        },
                    ]
                )
            )

    class _Cells:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def resolve_cell_id(self, cell_or_query: str) -> str:
            if cell_or_query.upper().startswith("CL"):
                return cell_or_query.upper().replace(":", "")
            return "CL0000625"

        def markers(self, cell_ids: Any, **kwargs: Any) -> pd.DataFrame:
            rows = [
                {
                    "symbol": "CD8A",
                    "ncbi_gene_id": 925,
                    "score": 87.3,
                    "calibratedProbability": 0.99,
                    "confidenceClass": "A",
                    "direction": "positive",
                },
                {
                    "symbol": "CD8B",
                    "ncbi_gene_id": 926,
                    "score": 85.0,
                    "calibratedProbability": 0.98,
                    "confidenceClass": "A",
                    "direction": "positive",
                },
            ]
            if kwargs.get("direction") in {"bottom", "both"}:
                rows.append(
                    {
                        "symbol": "MS4A1",
                        "ncbi_gene_id": 931,
                        "score": 4.2,
                        "calibratedProbability": 0.95,
                        "confidenceClass": "B",
                        "direction": "depleted",
                    }
                )
            return _attach_prov(pd.DataFrame(rows))

        def anchors(self, cell_ids: Any, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(pd.DataFrame([{"symbol": "CD8A", "ncbi_gene_id": 925, "score": 87.3}]))

        def contexts(self, cell_ids: Any, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame(
                    [
                        {"cell_id": "CL0000625", "context": "UBERON0000178|PATO0000461", "label": "Blood | Healthy", "max_score": 86.2},
                        {"cell_id": "CL0000625", "context": "UBERON0000178|MONDO0100096", "label": "Blood | COVID-19", "max_score": 91.4},
                    ]
                )
            )

    class _Address:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def quota(self) -> dict[str, Any]:
            return {"authenticated": self._p.authenticated, "unlimited": self._p.authenticated, "remaining": 15}

        def audit_gene_safety(self, gene: str, **kwargs: Any) -> dict[str, Any]:
            return {
                "resolved": {"gene": {"ncbi_gene_id": 931, "symbol": gene.upper(), "name": "MS4A1"}},
                "verdict": {
                    "status": "CONDITIONAL_LINEAGE_RESTRICTED",
                    "single_gene_safe": True,
                    "recommended_gate_type": "AND",
                    "recommended_expression": f"{gene.upper()} AND CD83",
                    "single_gene_safety_pct": 95.0,
                    "pan_organ_safety_pct": 100.0,
                    "summary_sentence": f"{gene.upper()} spares vital solid organs.",
                },
                "csi_clean": {
                    "organ_safety_map": {
                        "brain_cns": {"label": "Brain & CNS", "risk_level": "safe", "safety_pct": 100.0}
                    },
                    "rescue_gate": {
                        "partner_gene": {"ncbi_gene_id": 9308, "symbol": "CD83", "modal_row": {"huge": True}},
                        "gate_expression": f"{gene.upper()} AND CD83",
                    },
                    "rescue_icar": {},
                    "surface_alternatives": [
                        {"symbol": "CTLA4", "ncbi_gene_id": 1493, "csi_score": 88.9, "leonore_cd": "CD152"}
                    ],
                    "top_healthy_liabilities": [
                        {
                            "cell_id": "CL0000236",
                            "cell_name": "B cell",
                            "tissue_id": "UBERON0000178",
                            "tissue_label": "blood",
                            "organ_id": "hematopoietic_blood_bm",
                            "csi_score": 88.4,
                        }
                    ],
                    "top_disease_indications": [],
                },
                "release_provenance": {"release_id": "csi2_test_r1"},
                "quota": {"unlimited": self._p.authenticated},
            }

        def organ_drilldown(self, gene_a: str, organ_id: str, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame([{"cell_id": "CL0000236", "cell_name": "B cell", "csi_score": 88.4}])
            )

        def design_therapeutic_gate(self, **kwargs: Any) -> dict[str, Any]:
            return {
                "resolved": {"processed_query": {"mode": "therapeutic", "entity_id": "CL0000907"}},
                "verdict": {
                    "recommended_expression": "CD8B AND IL7R",
                    "pan_organ_safety_pct": 100.0,
                    "summary_sentence": "Pairing as CD8B AND IL7R achieves 100.0% vital-organ safety.",
                },
                "csi_clean": {
                    "winner": {
                        "gene_a": {"ncbi_gene_id": 926, "symbol": "CD8B", "modal_row": {"huge": True}},
                        "gene_b": {"ncbi_gene_id": 3575, "symbol": "IL7R", "organ_map": {"huge": True}},
                        "gate_type": "AND",
                    },
                    "best_single": {"gene": {"ncbi_gene_id": 926, "symbol": "CD8B"}},
                    "best_and": {"gene_a": "CD8B", "gene_b": "IL7R"},
                    "top_singles": [{"gene": "CD8B"}],
                    "top_and_gates": [{"gene_a": "CD8B", "gene_b": "IL7R"}],
                },
                "release_provenance": {"release_id": "csi2_test_r1"},
            }

        def design_panel(self, **kwargs: Any) -> dict[str, Any]:
            return {
                "resolved": {"processed_query": {"mode": "panel"}},
                "verdict": {"summary_sentence": "Compiled 8-marker FACS panel."},
                "csi_clean": {
                    "panel_markers": [
                        {"symbol": "IL2RA", "ncbi_gene_id": 3559, "csi_score": 77.4},
                        {"symbol": "CTLA4", "ncbi_gene_id": 1493, "csi_score": 75.1},
                    ]
                },
                "release_provenance": {"release_id": "csi2_test_r1"},
            }

    class _Vcd:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def predict_cell_identity(self, genes: list[str], **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame(
                    [
                        {
                            "cell_id": "CL0000625",
                            "cell_name": "CD8-positive, alpha-beta T cell",
                            "association_score": 82.1,
                            "calibrated_probability": 0.98,
                            "confidence_class": "A",
                            "fdr_q": 1e-30,
                            "coverage": 1.0,
                            "matched_gene_count": len(genes),
                            "matched_markers": ", ".join(genes[:3]),
                            "rank_score": 0.91,
                        }
                    ]
                )
            )

        def compare_cell_states(self, cell_a: str, ctx_a: str, cell_b: str, ctx_b: str, **kwargs: Any) -> dict[str, Any]:
            return {
                "side_A": {"cell_id": cell_a, "context": ctx_a, "context_label": "Blood | Healthy"},
                "side_B": {"cell_id": cell_b, "context": ctx_b, "context_label": "Blood | COVID-19"},
                "cosine_similarity": 0.6537,
                "transcriptional_distance": 0.3463,
                "divergence_count": 30,
                "summary": {"comparable_genes": 1500},
                "higherProbabilityInA": [{"symbol": "CCR7", "ncbi_gene_id": 1236, "delta": -0.22}],
                "higherProbabilityInB": [{"symbol": "ISG15", "ncbi_gene_id": 9636, "delta": 0.41}],
                "sharedHighProbability": [{"symbol": "CD8A", "ncbi_gene_id": 925, "delta": 0.01}],
                "largestProbabilityDifferencesClean": [{"symbol": "ISG15", "ncbi_gene_id": 9636, "delta": 0.41}],
                "provenance": {"release_id": "csi2_test_r1"},
            }

    class _Therapeutics:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def list_drugs(self, search: str = "", **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(pd.DataFrame([{"chembl_id": "CHEMBL941", "name": "IMATINIB"}]))

        def drug_profile(self, chembl_id: str) -> dict[str, Any]:
            return {
                "chembl_id": chembl_id,
                "name": "IMATINIB",
                "molecule_type": "Small molecule",
                "max_phase": 4,
                "is_approved": True,
                "n_total_targets": 12,
                "safety_summary": {"overall_risk": "moderate"},
                "targets": [
                    {
                        "symbol": "ABL1",
                        "ncbi_gene_id": 25,
                        "action_type": "INHIBITOR",
                        "is_mechanism": True,
                        "pchembl": 7.8,
                    }
                ],
                "top_restoration_matches": [
                    {"disease_id": "MONDO0005101", "disease_label": "ulcerative colitis", "score": 0.81}
                ],
                "access": {"authenticated": self._p.authenticated, "mode": "full" if self._p.authenticated else "preview"},
                "release_id": "csi2_test_r1",
            }

        def simulate_dose(self, chembl_id: str, **kwargs: Any) -> dict[str, Any]:
            if not self._p.authenticated:
                raise GenularAuthError("Dose simulator locked", status_code=403, payload={"reason": "drug_dose_simulator"})
            return {"available": True, "chembl_id": chembl_id, "organs": [{"organ_id": "brain_cns", "hazard": 0.05}]}

        def restore(self, disease_id: str, **kwargs: Any) -> dict[str, Any]:
            if not self._p.authenticated:
                raise GenularAuthError("Custom ecosystem locked", status_code=403, payload={"reason": "custom_ecosystem"})
            return {
                "available": True,
                "disease_id": disease_id,
                "restoration_plan": {
                    "tier1_drugs": [
                        {"chembl_id": "CHEMBL941", "name": "IMATINIB", "restoration_score": 0.84, "max_phase": 4}
                    ]
                },
                "release": {"release_id": "csi2_test_r1"},
            }

        def ecosystems(self, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame([{"disease_id": "MONDO0005101", "tissue_id": "UBERON0001155", "label": "Colon"}])
            )

    class _Diseases:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def search(self, query: str = "", **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(pd.DataFrame([{"disease_id": "MONDO0005101", "label": "ulcerative colitis"}]))

        def details(self, disease_id: str, **kwargs: Any) -> dict[str, Any]:
            return {
                "disease_id": disease_id,
                "label": "ulcerative colitis",
                "top_genes": [{"ncbi_gene_id": 3553, "symbol": "IL1B", "score": 88.2, "confidenceClass": "A"}],
                "top_cells": [{"_id": "CL0000235", "cell_name": "macrophage", "score": 84.0}],
                "clingen_validity": [],
                "release": {"release_id": "csi2_test_r1"},
            }

    class _Pathways:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def list(self, **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame([{"id": "R-HSA-168256", "name": "Immune System", "source": "Reactome", "geneCount": 2000}])
            )

        def from_genes(self, genes: list[str], **kwargs: Any) -> pd.DataFrame:
            return _attach_prov(
                pd.DataFrame([{"id": "R-HSA-168256", "name": "Immune System", "source": "Reactome"}])
            )

        def details(self, pathway_id: str, **kwargs: Any) -> dict[str, Any]:
            return {
                "pathway": {"id": pathway_id, "name": "Immune System", "source": "Reactome", "geneCount": 2000},
                "totalMembers": 2000,
                "members": [{"ncbi_gene_id": 925, "symbol": "CD8A", "topCellId": "CL0000625", "topScore": 87.3}],
                "enrichedCells": [{"cell_id": "CL0000625", "cell_name": "CD8-positive, alpha-beta T cell", "meanScore": 72.1}],
                "relatedDiseases": [{"id": "MONDO:0005101", "label": "ulcerative colitis", "geneCount": 12}],
                "release": {"release_id": "csi2_test_r1"},
            }

    class _Ecosystem:
        def __init__(self, parent: _FakeClient) -> None:
            self._p = parent

        def verify_gene(self, symbol: str, organ: str = "") -> dict[str, Any]:
            return {"available": True, "symbol": symbol, "esther": {"supported": True}, "leonore": {"cohorts": 13}}

        def verify_cell(self, cell_id: str, markers: list[str] | None = None, organ: str = "") -> dict[str, Any]:
            return {"available": True, "cell_id": cell_id, "esther": {"supported": True}, "leonore": {"cohorts": 13}}


def _patch_client(monkeypatch: pytest.MonkeyPatch, *, authenticated: bool = True) -> _FakeClient:
    fake = _FakeClient(authenticated=authenticated)
    monkeypatch.setattr(server, "get_mcp_client", lambda: fake)
    monkeypatch.setattr(
        server,
        "get_auth_context",
        lambda: {
            "authenticated": authenticated,
            "auth_source": "env:GENULAR_API_KEY" if authenticated else "anonymous",
            "api_key_masked": "gnl_se...3456" if authenticated else "<unset>",
            "base_url": "https://genular.atomic-lab.org",
            "cache_enabled": True,
            "register_url": "https://genular.atomic-lab.org/register?src=genular-mcp",
        },
    )
    return fake


def test_python_sdk_user_agent_supports_mcp_interface() -> None:
    ua = build_user_agent("mcp")
    assert ua.startswith("genular-python/")
    assert "; mcp;" in ua
    assert "+https://genular.atomic-lab.org" in ua


def test_mcp_server_registers_11_readonly_tools_3_resources_3_prompts() -> None:
    async def _inspect() -> tuple[list[Any], list[Any], list[Any]]:
        tools = await server.mcp.list_tools()
        resources = await server.mcp.list_resources()
        prompts = await server.mcp.list_prompts()
        return tools, resources, prompts

    tools, resources, prompts = asyncio.run(_inspect())
    tool_names = {t.name for t in tools}
    assert tool_names == {
        "genular_status_and_quota",
        "search_gene_csi",
        "get_cell_markers",
        "check_organ_safety",
        "design_surface_logic_gate",
        "audit_marker_list",
        "get_drug_single_cell_profile",
        "find_disease_restoration_drugs",
        "compare_cell_contexts",
        "search_pathway_csi",
        "verify_trimodal_ecosystem",
    }
    for t in tools:
        assert t.annotations is not None
        dumped = t.annotations.model_dump(by_alias=True, exclude_none=True)
        assert dumped["readOnlyHint"] is True
        assert dumped["destructiveHint"] is False
        assert dumped["idempotentHint"] is True

    resource_uris = {str(r.uri) for r in resources}
    assert resource_uris == {
        "genular://overview",
        "genular://citation",
        "genular://methodology/csi",
    }

    prompt_names = {p.name for p in prompts}
    assert prompt_names == {
        "audit_target_safety",
        "audit_scrna_cluster_markers",
        "drug_repurposing_brief",
    }


def test_all_11_tools_authenticated_and_clickable_citations(monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_client(monkeypatch, authenticated=True)

    r1 = server.genular_status_and_quota()
    assert r1["status"] == "ok"
    assert "gnl_secret_abcdef123456" not in json.dumps(r1)
    assert r1["data"]["authentication"]["api_key_masked"] == "gnl_se...3456"

    r2 = server.search_gene_csi("CD8A", include_contexts=True)
    assert r2["status"] == "ok"
    assert any(c["url"] == "https://genular.atomic-lab.org/details-gene/925" for c in r2["citations"])
    assert any("/details-cell/CL0000910" in c["url"] for c in r2["citations"])
    assert r2["data"]["available_contexts"]

    r3 = server.get_cell_markers("CD8-positive, alpha-beta T cell", direction="both", limit=1)
    assert r3["status"] == "ok"
    assert any(c["url"] == "https://genular.atomic-lab.org/details-cell/CL0000625" for c in r3["citations"])
    assert any(c["url"] == "https://genular.atomic-lab.org/details-gene/925" for c in r3["citations"])
    assert {m["direction"] for m in r3["data"]["markers"]} == {"positive", "depleted"}

    r4 = server.check_organ_safety("MS4A1", drilldown_organ="hematopoietic_blood_bm")
    assert r4["status"] == "ok"
    assert any("/details-gene/931" in c["url"] for c in r4["citations"])
    assert any("/details-gene/9308" in c["url"] for c in r4["citations"])
    assert any("/details-gene/1493" in c["url"] for c in r4["citations"])
    assert len(r4["data"]["surface_alternatives"]) == 1
    assert all("%7B" not in c["url"] for c in r4["citations"])
    assert any("/details-tissue/UBERON0000178" in c["url"] for c in r4["citations"])
    assert r4["data"]["organ_drilldown"]["organ_id"] == "hematopoietic_blood_bm"

    r5 = server.design_surface_logic_gate(cell="CL0000907", mode="therapeutic")
    assert r5["status"] == "ok"
    assert any("/details-cell/CL0000907" in c["url"] for c in r5["citations"])
    assert any("/details-gene/926" in c["url"] for c in r5["citations"])
    assert any("/details-gene/3575" in c["url"] for c in r5["citations"])
    assert all("%7B" not in c["url"] for c in r5["citations"])

    r5_panel = server.design_surface_logic_gate(cell="CL0000907", mode="panel")
    assert r5_panel["status"] == "ok"
    assert r5_panel["data"]["mode"] == "panel"
    assert len(r5_panel["data"]["panel_markers"]) == 2
    assert any("/details-gene/3559" in c["url"] for c in r5_panel["citations"])

    r6 = server.audit_marker_list(["CD8A", "CD20", "MALAT1"])
    assert r6["status"] == "ok"
    assert r6["data"]["mode"] == "full_multiomic_triage"
    assert "CD8A" in r6["data"]["replicated_class_ab_markers"]
    assert "MALAT1" in r6["data"]["other_or_exploratory_markers"]
    assert any("/cohort-studio" in c["url"] for c in r6["citations"])

    r7 = server.get_drug_single_cell_profile("imatinib", pC=6.5)
    assert r7["status"] == "ok"
    assert any(c["url"] == "https://genular.atomic-lab.org/details-drug/CHEMBL941" for c in r7["citations"])
    assert any(c["url"] == "https://genular.atomic-lab.org/details-gene/25" for c in r7["citations"])
    assert r7["data"]["custom_dose_simulation"]["available"] is True

    r8 = server.find_disease_restoration_drugs("ulcerative colitis", tissue_id="UBERON:0001155")
    assert r8["status"] == "ok"
    assert any(c["url"] == "https://genular.atomic-lab.org/details-disease/MONDO:0005101" for c in r8["citations"])
    assert any(c["url"] == "https://genular.atomic-lab.org/details-drug/CHEMBL941" for c in r8["citations"])

    r9_list = server.compare_cell_contexts("CL0000625")
    assert r9_list["status"] == "ok"
    assert len(r9_list["data"]["available_contexts"]) == 2

    r9_cmp = server.compare_cell_contexts(
        "CL0000625",
        context_a="UBERON0000178|PATO0000461",
        context_b="UBERON0000178|MONDO0100096",
    )
    assert r9_cmp["status"] == "ok"
    assert r9_cmp["data"]["cosine_similarity"] == 0.6537
    assert any("/details-gene/9636" in c["url"] for c in r9_cmp["citations"])

    r10_id = server.search_pathway_csi(pathway_id="R-HSA-168256")
    assert r10_id["status"] == "ok"
    assert any(c["url"] == "https://genular.atomic-lab.org/details-pathway/R-HSA-168256" for c in r10_id["citations"])

    r10_q = server.search_pathway_csi(query="immune")
    assert r10_q["status"] == "ok"
    assert r10_q["data"]["mode"] == "search"

    r10_g = server.search_pathway_csi(genes=["CD8A", "CD3E"])
    assert r10_g["status"] == "ok"
    assert r10_g["data"]["mode"] == "from_genes"

    r11_gene = server.verify_trimodal_ecosystem(gene="CD8A")
    assert r11_gene["status"] == "ok"
    assert any("esther.atomic-lab.org" in c["url"] for c in r11_gene["citations"])
    assert any("leonore.atomic-lab.org" in c["url"] for c in r11_gene["citations"])

    r11_cell = server.verify_trimodal_ecosystem(cell="CL:0000625")
    assert r11_cell["status"] == "ok"
    assert any("/details-cell/CL0000625" in c["url"] for c in r11_cell["citations"])


def test_anonymous_graceful_fallbacks_and_error_envelopes(monkeypatch: pytest.MonkeyPatch) -> None:
    fake = _patch_client(monkeypatch, authenticated=False)

    st = server.genular_status_and_quota()
    assert st["status"] == "ok"
    assert "register?src=genular-mcp" in (st.get("auth_note") or "")

    audit = server.audit_marker_list(["CD8A", "MALAT1"])
    assert audit["status"] == "ok"
    assert audit["data"]["mode"] == "anonymous_csi_audit"
    assert "register?src=genular-mcp" in (audit.get("auth_note") or "")

    drug = server.get_drug_single_cell_profile("CHEMBL941", conc_nm=100.0)
    assert drug["status"] == "ok"
    assert "register?src=genular-mcp" in (drug.get("auth_note") or "")

    rest = server.find_disease_restoration_drugs("MONDO:0005101")
    assert rest["status"] == "ok"
    assert "register?src=genular-mcp" in (rest.get("auth_note") or "")
    assert len(rest["data"]["top_disease_genes"]) == 1

    nf = server.search_gene_csi("UNKNOWN_XYZ")
    assert nf["status"] == "not_found"

    # Rate limit and quota exceeded return structured non-crashing envelopes
    def _raise_429(*args: Any, **kwargs: Any) -> Any:
        raise GenularRateLimitError("Too many requests", retry_after=12.0, status_code=429)

    monkeypatch.setattr(fake.genes, "resolve_gene", _raise_429)
    rl = server.search_gene_csi("CD8A")
    assert rl["status"] == "rate_limited"
    assert "register?src=genular-mcp" in (rl.get("auth_note") or "")

    def _raise_quota(*args: Any, **kwargs: Any) -> Any:
        raise GenularQuotaExceededError("Daily guest quota exceeded", status_code=429)

    monkeypatch.setattr(fake.address, "audit_gene_safety", _raise_quota)
    qe = server.check_organ_safety("MS4A1")
    assert qe["status"] == "quota_exceeded"
    assert "register?src=genular-mcp" in (qe.get("auth_note") or "")


def test_resources_and_prompts_offline(monkeypatch: pytest.MonkeyPatch) -> None:
    _patch_client(monkeypatch, authenticated=True)
    ov = json.loads(server.resource_overview())
    assert ov["release"]["release_id"] == "csi2_test_r1"
    cit = json.loads(server.resource_citation())
    assert "bibtex" in cit
    meth = server.resource_methodology_csi()
    assert "Cell Significance Index (CSI)" in meth
    assert "esther.atomic-lab.org" in meth
    assert "leonore.atomic-lab.org" in meth

    p1 = server.audit_target_safety("MSLN")
    assert "MSLN" in p1 and "check_organ_safety" in p1
    p2 = server.audit_scrna_cluster_markers("CD8A, CD3E, GZMB")
    assert "audit_marker_list" in p2
    p3 = server.drug_repurposing_brief("ulcerative colitis")
    assert "find_disease_restoration_drugs" in p3


def test_cli_print_config_and_doctor(monkeypatch: pytest.MonkeyPatch, capsys: pytest.CaptureFixture[str]) -> None:
    rc = cli.main(["print-config", "--client", "antigravity", "--direct"])
    assert rc == 0
    out_agy = json.loads(capsys.readouterr().out)
    assert out_agy["config_path"] == "~/.gemini/config/mcp_config.json"
    assert out_agy["mcpServers"]["genular"]["command"] == "genular-mcp"

    rc_gem = cli.main(["print-config", "--client", "gemini-cli", "--direct"])
    assert rc_gem == 0
    out_gem = json.loads(capsys.readouterr().out)
    assert out_gem["config_path"] == "~/.gemini/settings.json"
    assert "gemini mcp add" in out_gem["cli_command"]

    rc_cd = cli.main(["print-config", "--client", "claude-desktop"])
    assert rc_cd == 0
    out = json.loads(capsys.readouterr().out)
    assert out["mcpServers"]["genular"]["command"] == "uvx"

    rc2 = cli.main(["print-config", "--client", "cursor", "--direct"])
    assert rc2 == 0
    out2 = json.loads(capsys.readouterr().out)
    assert out2["mcpServers"]["genular"]["command"] == "genular-mcp"

    fake = _FakeClient(authenticated=True)
    monkeypatch.setattr(cli, "get_mcp_client", lambda: fake)
    monkeypatch.setattr(
        cli,
        "get_auth_context",
        lambda: {
            "authenticated": True,
            "auth_source": "env:GENULAR_API_KEY",
            "api_key_masked": "gnl_se...3456",
            "base_url": "https://genular.atomic-lab.org",
            "cache_enabled": True,
            "register_url": "https://genular.atomic-lab.org/register?src=genular-mcp",
        },
    )
    rc3 = cli.main(["doctor"])
    assert rc3 == 0
    doc = json.loads(capsys.readouterr().out)
    assert doc["api_reachable"] is True
    assert doc["key_valid"] is True
    assert doc["release_id"] == "csi2_test_r1"


def test_compare_cell_contexts_separates_exploratory_and_explains_replication_guard(
    monkeypatch: pytest.MonkeyPatch,
) -> None:
    fake = _FakeClient(authenticated=True)

    def _mixed_contexts(cell_ids: str, **_: Any) -> pd.DataFrame:
        return pd.DataFrame(
            [
                {
                    "cell_id": "CL0000813",
                    "cell_name": "memory T cell",
                    "context": "UBERON0000178|PATO0000461",
                    "label": "Blood + Healthy",
                    "max_score": 59.99,
                    "n_cells": 7291,
                    "n_datasets": 10,
                    "n_samples": 24,
                    "n_prob_eligible_genes": 2462,
                    "n_supported_genes": 0,
                    "comparable": True,
                },
                {
                    "cell_id": "CL0000813",
                    "cell_name": "memory T cell",
                    "context": "UBERON0002048|PATO0000461",
                    "label": "Lung + Healthy",
                    "max_score": 75.5,
                    "n_cells": 1339,
                    "n_datasets": 1,
                    "n_samples": 1,
                    "n_prob_eligible_genes": 0,
                    "n_supported_genes": 0,
                    "comparable": False,
                },
            ]
        )

    def _reject_exploratory(*_: Any, **__: Any) -> dict[str, Any]:
        raise GenularValidationError(
            "No probability-eligible CSI reference vector was found for Side A (memory T cell in Lung + Healthy).",
            status_code=400,
        )

    monkeypatch.setattr(fake.cells, "resolve_cell_id", lambda q: "CL0000813")
    monkeypatch.setattr(fake.cells, "contexts", _mixed_contexts)
    monkeypatch.setattr(fake.vcd, "compare_cell_states", _reject_exploratory)
    monkeypatch.setattr(server, "get_mcp_client", lambda: fake)
    monkeypatch.setattr(
        server,
        "get_auth_context",
        lambda: {"authenticated": True, "auth_source": "env", "api_key_masked": "x", "base_url": "https://genular.atomic-lab.org", "cache_enabled": False, "register_url": "https://genular.atomic-lab.org/register?src=genular-mcp"},
    )

    listed = server.compare_cell_contexts("memory T cell")
    assert listed["status"] == "ok"
    assert len(listed["data"]["comparable_contexts"]) == 1
    assert listed["data"]["comparable_contexts"][0]["context"] == "UBERON0000178|PATO0000461"
    assert len(listed["data"]["exploratory_only_contexts"]) == 1
    assert listed["data"]["exploratory_only_contexts"][0]["context"] == "UBERON0002048|PATO0000461"
    assert "anti-pseudoreplication" in listed["data"]["replication_note"]

    cmp_blocked = server.compare_cell_contexts(
        "memory T cell",
        context_a="UBERON0002048|PATO0000461",
        context_b="UBERON0000178|PATO0000461",
    )
    assert cmp_blocked["status"] == "insufficient_replication"
    assert cmp_blocked["data"]["reason"] == "insufficient_biological_replication"
    assert cmp_blocked["data"]["side_A_context_metadata"]["n_samples"] == 1
    assert cmp_blocked["data"]["side_A_context_metadata"]["n_prob_eligible_genes"] == 0
    assert len(cmp_blocked["data"]["comparable_contexts"]) == 1
    assert "n_samples=1" in cmp_blocked["summary"]
    assert "anti-pseudoreplication" in cmp_blocked["summary"]
