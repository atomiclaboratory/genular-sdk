"""Pathway & Gene Ontology Hub (20,813 pathways) + Over-Representation Analysis (ORA) & Cell-State GSEA."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .cells import normalize_cell_id


class PathwaysEndpoint:
    """Programmatic client for 20,813 Reactome + GO pathways, CSI cell enrichment, ORA, and GSEA."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def list(
        self,
        *,
        search: str = "",
        source: str = "all",
        aspect: str = "all",
        sort: str = "genes_desc",
        page: int = 1,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Browse and filter the catalog of 20,813 Reactome pathways and GO terms (`GET /api/v1/pathways`)."""
        params = {
            "page": max(1, int(page)),
            "limit": max(1, min(100, int(limit))),
            "search": search.strip(),
            "source": source,
            "aspect": aspect,
            "sort": sort,
        }
        data = self._t.request_json("GET", "/api/v1/pathways", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/pathways")

    def details(self, pathway_id: str, *, member_limit: int = 250) -> dict[str, Any]:
        """Retrieve pathway profile: ranked member genes, CSI enriched cell types, and related diseases."""
        pid = pathway_id.strip()
        if not pid:
            raise GenularValidationError("pathway_id is required.")
        encoded = quote(pid, safe=":")
        return self._t.request_json(
            "GET",
            f"/api/v1/pathway/{encoded}",
            params={"limit": max(10, min(500, int(member_limit)))},
        )

    def associations(self, pathway_id: str, *, target: str = "cells", member_limit: int = 250) -> pd.DataFrame:
        """Retrieve a tidy DataFrame of CSI enriched `'cells'`, `'members'`, or `'diseases'` for a pathway."""
        data = self.details(pathway_id, member_limit=member_limit)
        if target == "members":
            rows = data.get("members") or []
        elif target == "diseases":
            rows = data.get("relatedDiseases") or []
        else:
            rows = data.get("enrichedCells") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint=f"/api/v1/pathway/{pathway_id}")

    def suggest(
        self,
        query: str,
        *,
        source: str = "both",
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Autocomplete Reactome pathways or GO terms (`POST /api/v1/pathways/suggest`)."""
        data = self._t.request_json(
            "POST",
            "/api/v1/pathways/suggest",
            json_body={"query": query.strip(), "source": source, "limit": max(1, min(100, int(limit)))},
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/pathways/suggest")

    def contexts(
        self,
        pathway_id: str,
        *,
        limit: int = 15,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve CSI tissue|disease contexts enriched across a pathway's top cell compartments."""
        data = self._t.request_json(
            "POST",
            "/api/v1/pathways/contexts",
            json_body={"pathway_id": pathway_id.strip(), "limit": max(1, min(50, int(limit)))},
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("contexts") or [])
        return attach_provenance(df, data, endpoint="/api/v1/pathways/contexts")

    def from_genes(
        self,
        gene_symbols: list[str],
        *,
        source: str = "both",
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Map a list of HGNC gene symbols to all containing Reactome pathways and GO terms."""
        clean = [str(g).strip().upper() for g in gene_symbols if str(g).strip()]
        if not clean:
            raise GenularValidationError("gene_symbols must be a non-empty list.")
        data = self._t.request_json(
            "POST",
            "/api/v1/pathways/from-genes",
            json_body={"geneSymbols": clean, "type": source},
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/pathways/from-genes")

    def enrich_ora(
        self,
        gene_sets: list[str] | dict[str, list[str]],
        *,
        pathway_source: str = "both",
        pathway_ids: list[str] | None = None,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Run Over-Representation Analysis (ORA) for one or multiple user gene sets (`POST /api/v1/cell-forge/pathway-analysis`)."""
        if isinstance(gene_sets, list):
            named_sets = {"query_set": [str(g).strip().upper() for g in gene_sets if str(g).strip()]}
        else:
            named_sets = {
                str(k): [str(g).strip().upper() for g in v if str(g).strip()]
                for k, v in gene_sets.items()
            }
        body: dict[str, Any] = {"userGeneSets": named_sets, "pathwaySource": pathway_source}
        if pathway_ids:
            body["pathwayIds"] = list(pathway_ids)
        data = self._t.request_json("POST", "/api/v1/cell-forge/pathway-analysis", json_body=body)
        if not as_dataframe or not isinstance(data, dict):
            return data
        rows: list[dict[str, Any]] = []
        for set_name, items in data.items():
            if isinstance(items, list):
                for item in items:
                    if isinstance(item, dict):
                        rows.append({"gene_set": set_name, **item})
        return pd.DataFrame(rows)

    def profile_state(
        self,
        cell_id: str,
        context: str = "overall",
        *,
        top_n_genes: int = 100,
        pathway_source: str = "both",
        baseline: str = "primary",
        gene_set: str = "all",
    ) -> dict[str, Any]:
        """Build an ORA pathway enrichment profile directly from a CSI `(cell_id, context)` state."""
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/pathway-profile-from-state",
            json_body={
                "cell_id": normalize_cell_id(cell_id),
                "context": context,
                "top_n_genes": max(5, min(500, int(top_n_genes))),
                "pathwaySource": pathway_source,
                "baselineSelector": baseline,
                "geneSet": gene_set,
            },
        )

    def compare_profiles(
        self,
        groups: dict[str, list[str]] | list[dict[str, Any]],
        *,
        pathway_source: str = "both",
    ) -> dict[str, Any]:
        """Compare pathway enrichment profiles across multiple gene groups or cell states."""
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/compare-pathway-profiles",
            json_body={"groups": groups, "pathwaySource": pathway_source},
        )

    def gsea_details(
        self,
        cell_id: str,
        pathway_id: str,
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
    ) -> dict[str, Any]:
        """Compute running GSEA enrichment curve & leading-edge genes for a `(cell_id, context, pathway_id)` triad."""
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/gsea-details",
            json_body={
                "cell_id": normalize_cell_id(cell_id),
                "context": context,
                "pathway_id": pathway_id.strip(),
                "baselineSelector": baseline,
                "geneSet": gene_set,
            },
        )

    def disease_rewiring(self, pathway_id: str, disease_id: str) -> dict[str, Any]:
        """Compare a pathway's member gene CSI scores between a disease and matched healthy contexts."""
        pid = str(pathway_id or "").strip()
        did = str(disease_id or "").strip().upper().replace(":", "")
        if not pid or not did:
            raise GenularValidationError("Both pathway_id and disease_id are required.")
        return self._t.request_json(
            "POST",
            "/api/v1/pathways/disease-rewiring",
            json_body={"pathwayId": pid, "diseaseId": did},
        )
