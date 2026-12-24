"""Diseases: browse curated CSI and ClinGen diseases, disease biomarkers, and differential comparisons."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance


def normalize_disease_id(disease_id: str) -> str:
    """Normalize `'MONDO:0100096'` or `'mondo0100096'` into canonical uppercase `'MONDO0100096'`."""
    clean = disease_id.strip()
    if "|" in clean:
        return clean
    return clean.upper().replace(":", "")


class DiseasesEndpoint:
    """Programmatic client for the Genular Disease Atlas (`/api/v1/disease/*`)."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def search(
        self,
        query: str = "",
        *,
        order_by: str = "gene_count",
        sort_direction: str = "desc",
        baseline: str = "primary",
        page: int = 1,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search and browse CSI single-cell & ClinGen curated diseases (`POST /api/v1/disease/search`)."""
        data = self._t.request_json(
            "POST",
            "/api/v1/disease/search",
            json_body={
                "query": query.strip(),
                "orderBy": order_by,
                "sortDirection": sort_direction,
                "baselineSelector": baseline,
                "page": max(1, int(page)),
                "limit": max(1, min(500, int(limit))),
            },
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/disease/search")

    def details(
        self,
        disease_id: str,
        *,
        limit: int = 50,
        baseline: str = "primary",
    ) -> dict[str, Any]:
        """Retrieve complete disease profile: top CSI genes, top altered cells, ClinGen validity/dosage, and pathways."""
        did = normalize_disease_id(disease_id)
        if not did:
            raise GenularValidationError("disease_id is required.")
        return self._t.request_json(
            "POST",
            "/api/v1/disease/details",
            json_body={
                "disease_id": did,
                "limit": max(1, min(500, int(limit))),
                "baselineSelector": baseline,
            },
        )

    def associations(
        self,
        disease_id: str,
        *,
        limit: int = 50,
        baseline: str = "primary",
        target: str = "genes",
    ) -> pd.DataFrame:
        """Retrieve a tidy DataFrame of top CSI disease-associated `'genes'`, `'cells'`, or `'clingen'` entries."""
        data = self.details(disease_id, limit=limit, baseline=baseline)
        if target == "cells":
            rows = data.get("top_cells") or []
        elif target == "clingen":
            rows = data.get("clingen_validity") or []
        elif target == "pathways":
            rows = data.get("enriched_pathways") or []
        else:
            rows = data.get("top_genes") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/disease/details")

    def compare(
        self,
        disease_id_1: str,
        disease_id_2: str = "PATO0000461",
        *,
        limit: int = 50,
        baseline: str = "primary",
        bucket: str = "differential",
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Compare CSI marker gene landscapes between two diseases (defaults comparator to Healthy `PATO0000461`)."""
        d1 = normalize_disease_id(disease_id_1)
        d2 = normalize_disease_id(disease_id_2)
        if not d1 or not d2:
            raise GenularValidationError("Both disease_id_1 and disease_id_2 are required.")
        data = self._t.request_json(
            "POST",
            "/api/v1/disease/compare",
            json_body={
                "disease_id_1": d1,
                "disease_id_2": d2,
                "limit": max(1, min(500, int(limit))),
                "baselineSelector": baseline,
            },
        )
        if not as_dataframe:
            return data
        if bucket not in {"differential", "unique1", "unique2", "common"}:
            raise GenularValidationError("bucket must be 'differential', 'unique1', 'unique2', or 'common'.")
        df = pd.DataFrame(data.get(bucket) or [])
        return attach_provenance(df, data, endpoint="/api/v1/disease/compare")

    def contexts(
        self,
        disease_id: str,
        *,
        query: str | None = None,
        limit: int = 20,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Find related disease contexts ranked by shared top CSI marker genes (`POST /api/v1/disease/contexts`)."""
        did = normalize_disease_id(disease_id)
        body: dict[str, Any] = {"disease_id": did, "limit": max(1, min(100, int(limit)))}
        if query:
            body["query"] = query.strip()
        data = self._t.request_json("POST", "/api/v1/disease/contexts", json_body=body)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/disease/contexts")

    def phenotype_to_cells(
        self,
        phenotypes: list[str] | str,
        *,
        match_mode: str = "union",
        min_term_matches: int = 1,
        top_cells: int = 30,
        as_dataframe: bool = False,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Map HPO phenotype IDs (`['HP:0002721', 'HP:0001875']`) or clinical symptom names to disease genes and converging CSI cell types."""
        if isinstance(phenotypes, str):
            terms = [t.strip() for t in phenotypes.split(",") if t.strip()]
        else:
            terms = [str(t).strip() for t in phenotypes if str(t).strip()]
        if not terms:
            raise GenularValidationError("Provide at least one HPO ID (e.g. 'HP:0002721') or phenotype name.")
        if match_mode not in {"union", "intersection"}:
            raise GenularValidationError("match_mode must be 'union' or 'intersection'.")

        data = self._t.request_json(
            "POST",
            "/api/v1/phenotypes/to-cells",
            json_body={
                "phenotypes": terms[:25],
                "match_mode": match_mode,
                "min_term_matches": max(1, int(min_term_matches)),
                "top_cells": max(1, min(100, int(top_cells))),
            },
            use_cache=use_cache,
        )
        df_cells = attach_provenance(
            pd.DataFrame(data.get("cell_convergence") or []),
            data,
            endpoint="/api/v1/phenotypes/to-cells",
        )
        if as_dataframe:
            return df_cells
        df_genes = attach_provenance(
            pd.DataFrame(data.get("genes") or []),
            data,
            endpoint="/api/v1/phenotypes/to-cells",
        )
        return {
            "summary": data.get("summary") or {},
            "resolved_phenotypes": pd.DataFrame(data.get("resolved_phenotypes") or []),
            "unresolved_phenotypes": list(data.get("unresolved_phenotypes") or []),
            "genes": df_genes,
            "cell_convergence": df_cells,
            "release_id": data.get("release_id"),
            "compute_ms": data.get("compute_ms"),
        }
