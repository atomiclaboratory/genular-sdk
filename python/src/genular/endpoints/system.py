"""System, authentication verification, census, citation, omnibox search, and 3D CSI geometry endpoints."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..models import ApiKeyStatus, ReleaseProvenance, attach_provenance


class SystemEndpoint:
    """System-wide release provenance, API key verification, census statistics, and CSI insights."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def validate_key(self, api_key: str | None = None) -> ApiKeyStatus:
        """Verify the configured (or explicitly passed) API key and inspect tier rate/page limits."""
        hdrs = {"X-API-Key": api_key.strip()} if api_key else None
        resp = self._t.request_raw("GET", "/api/v1/validate_key", headers=hdrs)
        data = resp.json() if resp.content else {}
        valid = bool(data.get("valid", False))
        details = data.get("details") if isinstance(data.get("details"), dict) else {}
        return ApiKeyStatus(valid=valid, **details)

    def overview(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve active Genular platform overview, release metadata, and atlas metrics."""
        return self._t.request_json("GET", "/api/v1/system/overview", use_cache=use_cache)

    def release(self, *, use_cache: bool = True) -> ReleaseProvenance:
        """Retrieve active CSI release provenance (`release_id`, `version`, `ontology_snapshot_id`)."""
        ov = self.overview(use_cache=use_cache)
        rel = ov.get("release") if isinstance(ov.get("release"), dict) else ov
        return ReleaseProvenance(
            release_id=rel.get("release_id") or ov.get("release_id"),
            derived_generation_id=rel.get("derived_generation_id") or ov.get("derived_generation_id"),
            ontology_snapshot_id=rel.get("ontology_snapshot_id") or ov.get("ontology_snapshot_id"),
            version=rel.get("version") or ov.get("version"),
        )

    def census(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve verified single-cell atlas census counts (cells, datasets, genes, contexts, diseases)."""
        return self._t.request_json("GET", "/api/v1/system/census-stats", use_cache=use_cache)

    def citation(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve official Genular & CSI academic citation metadata and BibTeX entries."""
        return self._t.request_json("GET", "/api/v1/system/citation", use_cache=use_cache)

    def csi_insights(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve 3D PCA / t-SNE human cell & marker-complex geometry and empirical CSI findings."""
        return self._t.request_json("GET", "/api/v1/system/csi-insights", use_cache=use_cache)

    def csi_insights_cells_df(self, *, space: str = "cells", use_cache: bool = True) -> pd.DataFrame:
        """Return 3D embedding coordinates (`space='cells'` or `space='genes'`) from `/api/v1/system/csi-insights`."""
        data = self.csi_insights(use_cache=use_cache)
        geom = data.get("geometry") if isinstance(data.get("geometry"), dict) else {}
        block = (geom.get("genes_3d") or geom.get("genes")) if space == "genes" else (geom.get("cells_3d") or geom.get("cells"))
        pts = block.get("points") if isinstance(block, dict) else block
        df = pd.DataFrame(pts if isinstance(pts, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/system/csi-insights")

    def suggest(
        self,
        query: str,
        *,
        category: str | None = None,
        limit: int = 15,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Unified Omnibox entity search across genes, cell types, diseases, and pathways."""
        params: dict[str, Any] = {"q": query.strip(), "limit": max(1, min(100, int(limit)))}
        if category:
            params["category"] = category
        data = self._t.request_json("GET", "/api/v1/search/suggest", params=params)
        if not as_dataframe:
            return data
        rows = data.get("results") or data.get("suggestions") or (data if isinstance(data, list) else [])
        df = pd.DataFrame(rows)
        return attach_provenance(df, data if isinstance(data, dict) else {}, endpoint="/api/v1/search/suggest")

    def dataset_provenance(
        self,
        *,
        entity_type: str = "atlas",
        entity_id: str = "",
        context: str = "",
        source_db: str = "",
        query: str = "",
        limit: int = 100,
        offset: int = 0,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve contributing single-cell study provenance (`GET /api/v1/provenance/datasets`)."""
        params: dict[str, Any] = {
            "entity_type": str(entity_type or "atlas").strip().lower(),
            "limit": max(1, min(500, int(limit))),
            "offset": max(0, int(offset)),
        }
        if entity_id:
            params["entity_id"] = str(entity_id).strip()
        if context:
            params["context"] = str(context).strip()
        if source_db:
            params["source_db"] = str(source_db).strip()
        if query:
            params["q"] = str(query).strip()
        data = self._t.request_json("GET", "/api/v1/provenance/datasets", params=params, use_cache=use_cache)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("studies") or [])
        return attach_provenance(df, data, endpoint="/api/v1/provenance/datasets")
