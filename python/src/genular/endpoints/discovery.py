"""Cross-Axis Discovery Atlases: Organ Plasticity & Surface Zip-Codes and Pan-Disease Convergence."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .cells import normalize_cell_id
from .diseases import normalize_disease_id


class DiscoveryEndpoint:
    """Programmatic client for Genular Cross-Axis Discovery Atlases (`/api/v1/discovery/*`)."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def status(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve availability and summary metrics for Cross-Axis Discovery Atlases."""
        return self._t.request_json("GET", "/api/v1/discovery/status", use_cache=use_cache)

    def organ_plasticity_atlas(
        self,
        *,
        cell_id: str | None = None,
        as_dataframe: bool = False,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve the cross-organ cell plasticity leaderboard and optional selected cell profile."""
        params: dict[str, Any] | None = None
        if cell_id and str(cell_id).strip():
            params = {"cell_id": normalize_cell_id(cell_id)}
        data = self._t.request_json(
            "GET",
            "/api/v1/discovery/organ-plasticity",
            params=params,
            use_cache=use_cache,
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("leaderboard") or [])
        return attach_provenance(df, data, endpoint="/api/v1/discovery/organ-plasticity")

    def cell_organ_plasticity(self, cell_id: str, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve cross-organ plasticity and organ-restricted surface zip-codes for one cell type."""
        cid = normalize_cell_id(cell_id)
        if not cid:
            raise GenularValidationError("cell_id is required.")
        enc = quote(cid, safe="")
        return self._t.request_json(
            "GET",
            f"/api/v1/discovery/organ-plasticity/{enc}",
            use_cache=use_cache,
        )

    def pan_disease_atlas(
        self,
        *,
        pair: str | None = None,
        as_dataframe: bool = False,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve the pan-disease convergence atlas, cross-organ disease pairs, and shared surface targets."""
        params: dict[str, Any] | None = {"pair": pair.strip()} if pair and pair.strip() else None
        data = self._t.request_json(
            "GET",
            "/api/v1/discovery/pan-disease-convergence",
            params=params,
            use_cache=use_cache,
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("top_cross_organ_pairs") or [])
        return attach_provenance(df, data, endpoint="/api/v1/discovery/pan-disease-convergence")

    def disease_convergence(self, disease_id: str, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve convergent partner diseases and shared target leads for a specific disease."""
        did = normalize_disease_id(disease_id)
        if not did:
            raise GenularValidationError("disease_id is required.")
        enc = quote(did, safe="")
        return self._t.request_json(
            "GET",
            f"/api/v1/discovery/pan-disease-convergence/{enc}",
            use_cache=use_cache,
        )
