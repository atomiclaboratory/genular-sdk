"""Cell Ontology search, CSI evidence-tiered markers, anchors, GMT export, and cross-context plasticity."""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularNotFoundError, GenularValidationError
from ..models import attach_provenance

_CL_RE = re.compile(r"^CL:?(\d{7})$", re.IGNORECASE)


def normalize_cell_id(cell_id: str) -> str:
    """Normalize `'CL:0000907'` or `'cl0000907'` into canonical uppercase `'CL0000907'`."""
    clean = cell_id.strip()
    m = _CL_RE.match(clean)
    if m:
        return f"CL{m.group(1)}"
    return clean.upper().replace(":", "")


class CellsEndpoint:
    """Programmatic access to 994 CSI-scored Cell Ontology types, markers, GMT sets, and plasticity."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def resolve_cell_id(self, cell_or_query: str) -> str:
        """Accept a Cell Ontology ID (`'CL0000907'` / `'CL:0000907'`) or resolve a cell name (`'B cell'`) to its CL ID."""
        clean = cell_or_query.strip()
        if _CL_RE.match(clean):
            return normalize_cell_id(clean)
        df = self.search(clean, limit=5, as_dataframe=True)
        assert isinstance(df, pd.DataFrame)
        if df.empty or "cell_id" not in df.columns:
            raise GenularNotFoundError(f"Could not resolve cell type '{cell_or_query}' in Genular Cell Ontology.")
        return normalize_cell_id(str(df.iloc[0]["cell_id"]))

    def search(
        self,
        query: str | list[str] | None = None,
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        require_prob_eligible: bool = False,
        min_prob_contexts: int = 0,
        page: int = 1,
        limit: int = 25,
        flatten_lineage: bool = True,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search or browse CSI-scored Cell Ontology cell types (`POST /api/v1/cells/suggest`)."""
        q_vals: list[str] = []
        if isinstance(query, str) and query.strip():
            q_vals = [query.strip()]
        elif isinstance(query, list):
            q_vals = [str(x).strip() for x in query if str(x).strip()]

        body: dict[str, Any] = {
            "queryValues": q_vals,
            "contextType": [context] if isinstance(context, str) else list(context),
            "baselineSelector": baseline,
            "requireProbEligible": bool(require_prob_eligible),
            "minProbContexts": max(0, int(min_prob_contexts)),
            "page": max(1, int(page)),
            "limit": max(1, min(1000, int(limit))),
        }
        data = self._t.request_json("POST", "/api/v1/cells/suggest", json_body=body)
        if not as_dataframe:
            return data

        rows: list[dict[str, Any]] = []

        def _collect(items: list[dict[str, Any]], depth: int = 0) -> None:
            for item in items:
                ctxs = item.get("contexts") or []
                rows.append(
                    {
                        "cell_id": normalize_cell_id(str(item.get("cell_id") or "")),
                        "cell_name": item.get("cell_name") or item.get("name"),
                        "lineage": item.get("lineage"),
                        "search_score": item.get("search_score"),
                        "context_count": len(ctxs) if isinstance(ctxs, list) else item.get("context_count"),
                        "depth": depth,
                    }
                )
                children = item.get("childs") or item.get("children") or []
                if flatten_lineage and isinstance(children, list) and children:
                    _collect([c for c in children if isinstance(c, dict)], depth + 1)

        _collect([x for x in (data.get("results") or []) if isinstance(x, dict)])
        df = pd.DataFrame(rows)
        if not df.empty:
            df = df.drop_duplicates(subset=["cell_id"], keep="first").reset_index(drop=True)
        return attach_provenance(df, data, endpoint="/api/v1/cells/suggest")

    def contexts(
        self,
        cell_ids: str | list[str],
        *,
        baseline: str = "primary",
        require_prob_eligible: bool = False,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve available CSI tissue|disease contexts for one or more cell types (`POST /api/v1/cells/contexts`)."""
        ids = [cell_ids] if isinstance(cell_ids, str) else list(cell_ids)
        norm_ids = [self.resolve_cell_id(c) for c in ids if str(c).strip()]
        if not norm_ids:
            raise GenularValidationError("At least one Cell Ontology ID is required.")
        data = self._t.request_json(
            "POST",
            "/api/v1/cells/contexts",
            json_body={
                "cellIDs": norm_ids,
                "baselineSelector": baseline,
                "requireProbEligible": bool(require_prob_eligible),
            },
        )
        if not as_dataframe:
            return data

        rows: list[dict[str, Any]] = []
        for entry in data.get("results") or []:
            cid = entry.get("cell_id")
            cname = entry.get("cell_name")
            for ctx in entry.get("contexts") or []:
                raw_prob_elig = ctx.get("nProbEligibleGenes")
                n_prob_elig = int(raw_prob_elig) if isinstance(raw_prob_elig, (int, float)) else None
                is_overall = str(ctx.get("context") or "").strip().lower() == "overall"
                comparable = (
                    (n_prob_elig > 0)
                    if n_prob_elig is not None
                    else (True if is_overall else None)
                )
                rows.append(
                    {
                        "cell_id": cid,
                        "cell_name": cname,
                        "context": ctx.get("context"),
                        "label": ctx.get("label"),
                        "max_score": ctx.get("maxScore"),
                        "n_cells": ctx.get("nCells"),
                        "n_datasets": ctx.get("nDatasets"),
                        "n_samples": ctx.get("nSamples"),
                        "n_eligible_genes": ctx.get("nEligibleGenes"),
                        "n_prob_eligible_genes": n_prob_elig,
                        "n_supported_genes": ctx.get("nSupportedGenes"),
                        "n_provisional_genes": ctx.get("nProvisionalGenes"),
                        "n_class_a": ctx.get("nClassA"),
                        "n_class_b": ctx.get("nClassB"),
                        "n_class_c": ctx.get("nClassC"),
                        "baseline_mode": ctx.get("baselineMode"),
                        "comparable": comparable,
                    }
                )
        df = pd.DataFrame(rows)
        return attach_provenance(df, data, endpoint="/api/v1/cells/contexts")

    def markers(
        self,
        cell_ids: str | list[str],
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        limit: int = 50,
        q_max: float | None = None,
        exclude_housekeeping: bool = True,
        direction: str = "top",
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve evidence-tiered CSI marker genes (`top`, `bottom`, or `both`) for cell type(s)."""
        ids = [cell_ids] if isinstance(cell_ids, str) else list(cell_ids)
        norm_ids = [self.resolve_cell_id(c) for c in ids if str(c).strip()]
        body: dict[str, Any] = {
            "cellIDs": norm_ids,
            "contextType": [context] if isinstance(context, str) else list(context),
            "baselineSelector": baseline,
            "limit": max(1, min(250, int(limit))),
            "excludeHousekeeping": bool(exclude_housekeeping),
        }
        if q_max is not None:
            body["qMax"] = float(q_max)

        data = self._t.request_json("POST", "/api/v1/cells/getTopBottomGenes", json_body=body)
        if not as_dataframe:
            return data

        top_rows = [{**r, "direction": "positive"} for r in (data.get("topGenes") or []) if isinstance(r, dict)]
        bot_rows = [{**r, "direction": "depleted"} for r in (data.get("bottomGenes") or []) if isinstance(r, dict)]
        if direction == "top":
            selected = top_rows
        elif direction == "bottom":
            selected = bot_rows
        else:
            selected = top_rows + bot_rows

        for r in selected:
            r.pop("csi2_details", None)
            xref = r.pop("crossReference", None)
            if isinstance(xref, dict) and not r.get("ensembl_id"):
                r["ensembl_id"] = xref.get("enseGeneID")

        df = pd.DataFrame(selected)
        return attach_provenance(df, data, endpoint="/api/v1/cells/getTopBottomGenes")

    def associations(
        self,
        cell_id: str,
        *,
        context: str = "overall",
        baseline: str = "primary",
        limit: int = 100,
        q_max: float | None = None,
    ) -> pd.DataFrame:
        """Website Reproducibility Code Modal helper: retrieve calibrated CSI gene associations for `cell_id`."""
        return self.export_signature(
            cell_id,
            context=context,
            baseline=baseline,
            limit=limit,
            q_max=q_max,
            output_format="dataframe",
        )  # type: ignore[return-value]

    def marker_symbols(
        self,
        cell_ids: str | list[str],
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        limit: int = 50,
        exclude_housekeeping: bool = True,
    ) -> dict[str, list[str]]:
        """Fast lightweight retrieval of `{'top': [...], 'bottom': [...]}` HGNC marker symbols."""
        ids = [cell_ids] if isinstance(cell_ids, str) else list(cell_ids)
        norm_ids = [self.resolve_cell_id(c) for c in ids if str(c).strip()]
        data = self._t.request_json(
            "POST",
            "/api/v1/cells/getTopBottomGenesSymbol",
            json_body={
                "cellIDs": norm_ids,
                "contextType": [context] if isinstance(context, str) else list(context),
                "baselineSelector": baseline,
                "limit": max(1, min(250, int(limit))),
                "excludeHousekeeping": bool(exclude_housekeeping),
            },
        )
        return {
            "top": [str(x) for x in (data.get("topGenes") or [])],
            "bottom": [str(x) for x in (data.get("bottomGenes") or [])],
        }

    def anchors(
        self,
        cell_ids: str | list[str],
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        limit: int = 15,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Identify high-specificity anchor/identity marker genes for one or more cell types (`POST /api/v1/cells/anchorGenes`)."""
        ids = [cell_ids] if isinstance(cell_ids, str) else list(cell_ids)
        norm_ids = [self.resolve_cell_id(c) for c in ids if str(c).strip()]
        data = self._t.request_json(
            "POST",
            "/api/v1/cells/anchorGenes",
            json_body={
                "cellIDs": norm_ids,
                "contextType": [context] if isinstance(context, str) else list(context),
                "baselineSelector": baseline,
                "limit": max(1, min(100, int(limit))),
            },
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/cells/anchorGenes")

    def genes_by_cells(
        self,
        cell_criteria: list[str] | dict[str, str],
        *,
        context: str | list[str] = "overall",
        baseline: str = "primary",
        search_type: str = "and",
        order_by: str = "maxScore",
        sort_direction: str = "desc",
        page: int = 1,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search genes satisfying multi-cell CSI score thresholds (e.g., `{'CL0000907': '>= 75'}`)."""
        if isinstance(cell_criteria, dict):
            q_vals: Any = {normalize_cell_id(k): v for k, v in cell_criteria.items()}
        else:
            q_vals = [normalize_cell_id(c) for c in cell_criteria]

        body = {
            "queryValues": q_vals,
            "fieldsFilter": ["identity.ncbiGeneId", "identity.symbol", "identity.name", "expression.csi2"],
            "excludeFields": ["variants", "publications", "proteins"],
            "contextType": [context] if isinstance(context, str) else list(context),
            "baselineSelector": baseline,
            "searchType": search_type,
            "orderBy": order_by,
            "sortDirection": sort_direction,
            "page": max(1, int(page)),
            "limit": max(1, int(limit)),
        }
        data = self._t.request_json("POST", "/api/v1/cells/search", json_body=body)
        if not as_dataframe:
            return data

        rows: list[dict[str, Any]] = []
        for doc in data.get("results") or []:
            ident = doc.get("identity") or {}
            scores = ((doc.get("expression") or {}).get("csi2") or {}).get("scores") or doc.get("csi2Scores") or []
            top = scores[0] if isinstance(scores, list) and scores else {}
            rows.append(
                {
                    "ncbi_gene_id": ident.get("ncbiGeneId") or doc.get("geneID"),
                    "symbol": ident.get("symbol") or doc.get("symbol"),
                    "name": ident.get("name"),
                    "max_score": doc.get("maxScore") or top.get("score"),
                    "top_cell_id": top.get("cell_id"),
                    "calibrated_probability": top.get("calibratedProbability"),
                    "confidence_class": top.get("confidenceClass"),
                    "evidence_tier": top.get("evidenceTier"),
                }
            )
        df = pd.DataFrame(rows)
        return attach_provenance(df, data, endpoint="/api/v1/cells/search")

    def export_signature(
        self,
        cell_id: str,
        *,
        context: str = "overall",
        baseline: str = "primary",
        limit: int = 200,
        q_max: float | None = None,
        output_format: str = "dataframe",
        save_path: str | Path | None = None,
    ) -> pd.DataFrame | str | dict[str, Any]:
        """Export calibrated CSI cell signature in `'dataframe'`, `'json'`, `'csv'`, or `'gmt'` format."""
        cid = self.resolve_cell_id(cell_id)
        wire_fmt = "json" if output_format == "dataframe" else output_format.lower()
        if wire_fmt not in {"json", "csv", "gmt"}:
            raise GenularValidationError("output_format must be 'dataframe', 'json', 'csv', or 'gmt'.")

        params: dict[str, Any] = {
            "format": wire_fmt,
            "baseline": baseline,
            "context": context,
            "limit": max(1, min(5000, int(limit))),
        }
        if q_max is not None:
            params["qMax"] = float(q_max)

        if wire_fmt in {"csv", "gmt"}:
            resp = self._t.request_raw("GET", f"/api/v1/cell/{cid}/export", params=params)
            text = resp.text
            if save_path is not None:
                p = Path(save_path).expanduser()
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_text(text, encoding="utf-8")
            return text

        data = self._t.request_json("GET", f"/api/v1/cell/{cid}/export", params=params)
        if output_format == "json":
            return data
        sigs = data.get("signatures") or []
        df = pd.DataFrame(sigs if isinstance(sigs, list) else [])
        if save_path is not None:
            p = Path(save_path).expanduser()
            p.parent.mkdir(parents=True, exist_ok=True)
            df.to_csv(p, index=False)
        return attach_provenance(df, data, endpoint=f"/api/v1/cell/{cid}/export")

    def to_gmt(
        self,
        cell_ids: list[str],
        *,
        context: str = "overall",
        baseline: str = "primary",
        top_n: int = 50,
        save_path: str | Path | None = None,
    ) -> dict[str, list[str]]:
        """Build a multi-cell GMT gene-set dictionary (and optional `.gmt` file) for GSEA / `gseapy` / `fgsea`."""
        gene_sets: dict[str, list[str]] = {}
        gmt_lines: list[str] = []
        for raw_cid in cell_ids:
            cid = self.resolve_cell_id(raw_cid)
            df = self.export_signature(cid, context=context, baseline=baseline, limit=top_n, output_format="dataframe")
            assert isinstance(df, pd.DataFrame)
            if df.empty or "symbol" not in df.columns:
                continue
            genes = [str(s) for s in df["symbol"].dropna().unique().tolist() if str(s).strip()]
            if not genes:
                continue
            set_name = f"{cid}_{context.replace('|', '_')}"
            prov = df.attrs.get("genular_provenance", {})
            desc = f"Genular_{prov.get('version', 'CSI')}_{prov.get('release_id', 'active')}"
            gene_sets[set_name] = genes
            gmt_lines.append("\t".join([set_name, desc, *genes]))

        if save_path is not None:
            p = Path(save_path).expanduser()
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text("\n".join(gmt_lines) + ("\n" if gmt_lines else ""), encoding="utf-8")
        return gene_sets

    def plasticity(
        self,
        cell_id: str,
        contexts: list[str],
        *,
        top_n: int = 25,
    ) -> dict[str, Any]:
        """Compute cross-context transcriptional plasticity across 2 to 6 distinct tissue|disease contexts."""
        if len(contexts) < 2 or len(contexts) > 6:
            raise GenularValidationError("plasticity() requires between 2 and 6 distinct contexts.")
        cid = self.resolve_cell_id(cell_id)
        return self._t.request_json(
            "POST",
            f"/api/v1/cell/{cid}/plasticity",
            json_body={"contexts": list(contexts), "top_n": max(5, min(60, int(top_n)))},
        )

    def hierarchy_map(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve the compact Cell Ontology clade and lineage hierarchy map (`GET /api/v1/cells/hierarchy-map`)."""
        return self._t.request_json("GET", "/api/v1/cells/hierarchy-map", use_cache=use_cache)
