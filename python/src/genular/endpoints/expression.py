"""Hybrid Atlas and single-study Expression Explorer endpoints (`/api/v1/expression/*`)."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .cells import normalize_cell_id
from .diseases import normalize_disease_id


class ExpressionEndpoint:
    """Programmatic client for the Genular Expression Explorer (`/api/v1/expression/*`).

    Supports exact cell-weighted multi-gene dotplot/heatmap matrices across the full human
    atlas, tissue/disease slices, paired disease-vs.-healthy comparisons, and external studies.
    """

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def status(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve Expression Explorer census summary, curated starter panels, and top scopes."""
        return self._t.request_json("GET", "/api/v1/expression/status", use_cache=use_cache)

    def search_genes(
        self,
        query: str = "",
        *,
        limit: int = 20,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Autocomplete human genes indexed in the Expression Explorer (`GET /api/v1/expression/genes`)."""
        params = {"q": query.strip(), "limit": max(1, min(100, int(limit)))}
        data = self._t.request_json("GET", "/api/v1/expression/genes", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/expression/genes")

    def search_cells(
        self,
        query: str = "",
        *,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Autocomplete Cell Ontology cell types indexed in the Expression Explorer (`GET /api/v1/expression/cells`)."""
        params = {"q": query.strip(), "limit": max(1, min(100, int(limit)))}
        data = self._t.request_json("GET", "/api/v1/expression/cells", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/expression/cells")

    def search_studies(
        self,
        query: str = "",
        *,
        source_db: str = "",
        tissue_id: str = "",
        disease_id: str = "",
        limit: int = 40,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search external GEO, CELLxGENE, BioStudies, and HCA studies (`GET /api/v1/expression/studies`)."""
        params: dict[str, Any] = {
            "q": query.strip(),
            "limit": max(1, min(100, int(limit))),
        }
        if source_db and source_db.strip():
            params["source_db"] = source_db.strip()
        if tissue_id and tissue_id.strip():
            params["tissue_id"] = tissue_id.strip().upper().replace(":", "")
        if disease_id and disease_id.strip():
            params["disease_id"] = normalize_disease_id(disease_id)
        data = self._t.request_json("GET", "/api/v1/expression/studies", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/expression/studies")

    def dotplot(
        self,
        genes: list[str] | str,
        *,
        mode: str = "atlas",
        study: str | None = None,
        tissue: str | None = None,
        disease: str | None = None,
        lineage: str | None = None,
        split_by: str = "none",
        sort_rows: str | None = None,
        max_cell_types: int = 35,
        min_cells: int | None = None,
        compare_healthy: bool = False,
        focus_cells: list[str] | None = None,
        only_focus_cells: bool = False,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Query multi-gene single-cell expression dotplot/heatmap matrix (`POST /api/v1/expression/dotplot`).

        When `as_dataframe=True`, returns a tidy long-format DataFrame with one row per
        `(cell_type, gene)` dot containing `% expressing`, `expr_all`, `expr_pos`, `csi`,
        `log2fc`, `conf`, and (when `compare_healthy=True`) paired shift columns.
        """
        if isinstance(genes, str):
            gene_list = [g.strip().upper() for g in genes.replace(";", ",").split(",") if g.strip()]
        else:
            gene_list = [str(g).strip().upper() for g in genes if str(g).strip()]
        if not gene_list:
            raise GenularValidationError("At least one HGNC gene symbol is required for dotplot().")

        body: dict[str, Any] = {
            "mode": str(mode or "atlas").strip().lower(),
            "genes": gene_list,
            "split_by": str(split_by or "none").strip().lower(),
            "max_cell_types": max(1, int(max_cell_types)),
            "compare_healthy": bool(compare_healthy),
            "only_focus_cells": bool(only_focus_cells),
        }
        if study:
            body["study"] = str(study).strip()
        if tissue:
            body["tissue"] = str(tissue).strip().upper().replace(":", "")
        if disease:
            body["disease"] = normalize_disease_id(disease)
        if lineage:
            body["lineage"] = str(lineage).strip()
        if sort_rows:
            body["sort_rows"] = str(sort_rows).strip()
        if min_cells is not None:
            body["min_cells"] = max(1, int(min_cells))
        if focus_cells:
            body["focus_cells"] = [normalize_cell_id(c) for c in focus_cells if str(c).strip()]

        data = self._t.request_json(
            "POST",
            "/api/v1/expression/dotplot",
            json_body=body,
            use_cache=use_cache,
        )
        if not as_dataframe:
            return data

        gene_meta = data.get("genes") or []
        rows_out: list[dict[str, Any]] = []
        for row in data.get("rows") or []:
            if not isinstance(row, dict):
                continue
            base = {
                "row_id": row.get("row_id"),
                "cell_id": row.get("cell_id"),
                "cell_label": row.get("cell_label"),
                "lineage": row.get("lineage"),
                "group_id": row.get("group_id"),
                "group_label": row.get("group_label"),
                "n_cells": row.get("n_cells"),
                "row_n_studies": row.get("n_studies"),
            }
            cells_vec = row.get("cells") or []
            for idx, dot in enumerate(cells_vec):
                ginfo = gene_meta[idx] if idx < len(gene_meta) and isinstance(gene_meta[idx], dict) else {}
                rec = {
                    **base,
                    "symbol": ginfo.get("symbol"),
                    "ncbi_gene_id": ginfo.get("ncbi_gene_id"),
                    "gene_id": ginfo.get("gene_id"),
                }
                if isinstance(dot, dict):
                    rec.update(dot)
                rows_out.append(rec)

        df = pd.DataFrame(rows_out)
        return attach_provenance(df, data, endpoint="/api/v1/expression/dotplot")

    def dot_profile(
        self,
        gene: str,
        cell_id: str,
        *,
        min_cells: int = 25,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Retrieve per-organ and disease-vs.-healthy expression breakdown for one `(gene, cell_id)` dot."""
        g = str(gene or "").strip().upper()
        cid = normalize_cell_id(cell_id)
        if not g or not cid:
            raise GenularValidationError("Both gene and cell_id are required.")
        return self._t.request_json(
            "GET",
            "/api/v1/expression/dot-profile",
            params={"gene": g, "cell": cid, "min_cells": max(1, int(min_cells))},
            use_cache=use_cache,
        )
