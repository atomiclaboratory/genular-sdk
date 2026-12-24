"""Tissue & Organ Atlas endpoints (`/api/v1/tissues`, `/api/v1/tissue/*`)."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .diseases import normalize_disease_id


def normalize_tissue_id(tissue_id: str) -> str:
    """Normalize `'UBERON:0002048'` or `'uberon0002048'` into canonical `'UBERON0002048'`."""
    clean = str(tissue_id or "").strip()
    if "|" in clean:
        return clean
    return clean.upper().replace(":", "")


class TissuesEndpoint:
    """Programmatic client for UBERON human tissues, organ ecosystems, and intra-organ disease rewiring."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def list(
        self,
        *,
        search: str = "",
        system: str = "all",
        filter: str = "all",
        sort: str = "recommended",
        page: int = 1,
        limit: int = 24,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Browse and filter CSI-profiled UBERON human tissues and organs (`GET /api/v1/tissues`)."""
        params: dict[str, Any] = {
            "page": max(1, int(page)),
            "limit": max(1, min(100, int(limit))),
            "search": search.strip(),
            "system": system,
            "filter": filter,
            "sort": sort,
        }
        data = self._t.request_json("GET", "/api/v1/tissues", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/tissues")

    def details(self, tissue_id: str, *, limit: int = 250) -> dict[str, Any]:
        """Retrieve cellular ecosystem, organ-exclusive markers, pathways, and disease summary for a tissue."""
        tid = normalize_tissue_id(tissue_id)
        if not tid:
            raise GenularValidationError("tissue_id is required.")
        enc = quote(tid, safe="")
        return self._t.request_json(
            "GET",
            f"/api/v1/tissue/{enc}",
            params={"limit": max(20, min(500, int(limit)))},
        )

    def suggest(
        self,
        query: str = "",
        *,
        limit: int = 12,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Autocomplete CSI-profiled UBERON human tissues (`POST /api/v1/tissues/suggest`)."""
        data = self._t.request_json(
            "POST",
            "/api/v1/tissues/suggest",
            json_body={"query": query.strip(), "limit": max(1, min(30, int(limit)))},
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/tissues/suggest")

    def disease_rewiring(self, tissue_id: str, disease_id: str) -> dict[str, Any]:
        """Compute matched resident-cell disease-vs.-healthy CSI shifts inside a single UBERON tissue."""
        tid = normalize_tissue_id(tissue_id)
        did = normalize_disease_id(disease_id)
        if not tid or not did:
            raise GenularValidationError("Both tissue_id and disease_id are required.")
        return self._t.request_json(
            "POST",
            "/api/v1/tissue/disease-rewiring",
            json_body={"tissueId": tid, "diseaseId": did},
        )

    def compare(
        self,
        tissue_id_1: str,
        tissue_id_2: str,
        *,
        limit: int = 50,
        exclude_housekeeping: bool = True,
        bucket: str = "differential",
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Compare two human UBERON tissues across shared resident cells and markers (`POST /api/v1/tissue/compare`)."""
        t1 = normalize_tissue_id(tissue_id_1)
        t2 = normalize_tissue_id(tissue_id_2)
        if not t1 or not t2:
            raise GenularValidationError("Both tissue_id_1 and tissue_id_2 are required.")
        data = self._t.request_json(
            "POST",
            "/api/v1/tissue/compare",
            json_body={
                "tissue_id_1": t1,
                "tissue_id_2": t2,
                "limit": max(1, min(500, int(limit))),
                "excludeHousekeeping": bool(exclude_housekeeping),
            },
        )
        if not as_dataframe:
            return data
        rows = data.get(bucket) or data.get("differential") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/tissue/compare")
