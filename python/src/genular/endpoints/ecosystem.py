"""aTomic Lab Tri-Platform Ecosystem verification (Genular CSI x Esther x Leonore)."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance


class EcosystemEndpoint:
    """Programmatic client for Tri-Modal cross-platform verification (`/api/v1/ecosystem/*`).

    Verifies genes and cell types orthogonally across:
      - **Genular** (Cell Significance Index multi-cohort reference atlas)
      - **Esther** (held-out scRNA-seq & Xenium-377 spatial foundation model)
      - **Leonore** (13 live flow & spectral cytometry PBMC reference cohorts)
    """

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def status(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Inspect live availability and catalog coverage across Genular, Esther, and Leonore."""
        return self._t.request_json("GET", "/api/v1/ecosystem/status", use_cache=use_cache)

    def verify_gene(
        self,
        symbol: str,
        *,
        organ: str = "",
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Retrieve live tri-modal verification for a single HGNC gene symbol (`GET /api/v1/ecosystem/tri-modal`)."""
        sym = str(symbol or "").strip().upper()
        if not sym:
            raise GenularValidationError("symbol is required.")
        params: dict[str, Any] = {"symbol": sym}
        if organ.strip():
            params["organ"] = organ.strip()
        return self._t.request_json("GET", "/api/v1/ecosystem/tri-modal", params=params, use_cache=use_cache)

    def verify_genes(
        self,
        symbols: list[str],
        *,
        organ: str = "",
        chunk_size: int = 25,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Batch-verify a list of HGNC symbols across Esther and Leonore (`POST /api/v1/ecosystem/tri-modal/batch`).

        Automatically chunks lists larger than 25 symbols.
        """
        clean = [str(s).strip().upper() for s in symbols if str(s).strip()]
        if not clean:
            raise GenularValidationError("Provide at least one HGNC gene symbol.")
        # Preserve input order while deduplicating
        dedup = list(dict.fromkeys(clean))
        step = max(1, min(25, int(chunk_size)))

        all_rows: list[dict[str, Any]] = []
        all_details: dict[str, Any] = {}
        last_data: dict[str, Any] = {}
        total_hits = 0
        total_live = 0

        for i in range(0, len(dedup), step):
            batch = dedup[i : i + step]
            body: dict[str, Any] = {"symbols": batch}
            if organ.strip():
                body["organ"] = organ.strip()
            data = self._t.request_json(
                "POST",
                "/api/v1/ecosystem/tri-modal/batch",
                json_body=body,
                use_cache=use_cache,
            )
            last_data = data
            total_hits += int(data.get("n_cache_hits") or 0)
            total_live += int(data.get("n_live_fetched") or 0)
            rows = data.get("results") or []
            if isinstance(rows, list):
                all_rows.extend(rows)
            det = data.get("details") or {}
            if isinstance(det, dict):
                all_details.update(det)

        if not as_dataframe:
            return {
                "available": True,
                "mode": "gene_batch",
                "n_requested": len(dedup),
                "n_cache_hits": total_hits,
                "n_live_fetched": total_live,
                "results": all_rows,
                "details": all_details,
            }
        df = pd.DataFrame(all_rows)
        return attach_provenance(df, last_data, endpoint="/api/v1/ecosystem/tri-modal/batch")

    def verify_cell(
        self,
        cell_id: str,
        *,
        cell_name: str = "",
        markers: list[str] | None = None,
        organ: str = "",
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Verify a Cell Ontology ID (`CL0000625`) across Esther held-out cohorts and Leonore cytometry panels."""
        cid = str(cell_id or "").strip().upper().replace(":", "")
        if not cid:
            raise GenularValidationError("cell_id (e.g. 'CL0000625') is required.")
        params: dict[str, Any] = {"cell_id": cid}
        if cell_name.strip():
            params["cell_name"] = cell_name.strip()
        if markers:
            clean_m = [str(m).strip().upper() for m in markers if str(m).strip()][:12]
            if clean_m:
                params["markers"] = ",".join(clean_m)
        if organ.strip():
            params["organ"] = organ.strip()
        return self._t.request_json("GET", "/api/v1/ecosystem/tri-modal", params=params, use_cache=use_cache)
