"""Virtual Cell Designer (VCD / Cell Forge): signature projection, bulk deconvolution, state comparison & trajectories."""

from __future__ import annotations

import io
from pathlib import Path
from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .cells import normalize_cell_id


class VcdEndpoint:
    """Programmatic client for the Genular Virtual Cell Designer vector engine (`/api/v1/cell-forge/*`)."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def validate_genes(self, genes: list[str], *, tax_id: int = 9606) -> dict[str, Any]:
        """Validate and normalize HGNC gene symbols / aliases against the Genular lexicon."""
        clean = [str(g).strip() for g in genes if str(g).strip()]
        if not clean:
            raise GenularValidationError("genes must be a non-empty list of gene symbols.")
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/validate-genes",
            json_body={"genes": clean, "taxId": int(tax_id)},
        )

    def predict_cell_identity(
        self,
        genes: list[str],
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        confidence_classes: list[str] | None = None,
        limit: int = 25,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Project a gene signature onto CSI calibrated cell ontology profiles (`POST /api/v1/cell-forge/analyze`)."""
        clean = [str(g).strip().upper() for g in genes if str(g).strip()]
        if not clean or len(clean) > 1000:
            raise GenularValidationError("genes must contain between 1 and 1,000 gene symbols.")

        policy: dict[str, Any] = (
            {"mode": "include_classes", "classes": [c.upper() for c in confidence_classes]}
            if confidence_classes
            else {"mode": "all"}
        )
        body = {
            "genes": clean,
            "context": context,
            "baselineSelector": baseline,
            "geneSet": gene_set,
            "confidencePolicy": policy,
            "limit": max(1, min(500, int(limit))),
        }
        data = self._t.request_json("POST", "/api/v1/cell-forge/analyze", json_body=body)
        if not as_dataframe:
            return data
        rows = data.get("predictions") or data.get("results") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/cell-forge/analyze")

    def compare_signatures(
        self,
        signature_a: list[str],
        signature_b: list[str],
    ) -> dict[str, Any]:
        """Compare two gene signatures with HGNC alias normalization and Jaccard overlap statistics."""
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/compare",
            json_body={"signatureA": list(signature_a), "signatureB": list(signature_b)},
        )

    def compare_cell_states(
        self,
        cell_a: str,
        context_a: str,
        cell_b: str,
        context_b: str,
        *,
        baseline: str = "primary",
        gene_set: str = "all",
        max_q: float | None = None,
        limit: int = 100,
    ) -> dict[str, Any]:
        """Directly contrast two `(cell_id, context)` CSI profiles (`POST /api/v1/cell-forge/compare-cells`)."""
        body: dict[str, Any] = {
            "sideA": {"cell_id": normalize_cell_id(cell_a), "context": context_a},
            "sideB": {"cell_id": normalize_cell_id(cell_b), "context": context_b},
            "baselineSelector": baseline,
            "geneSet": gene_set,
            "limit": max(1, min(1000, int(limit))),
        }
        if max_q is not None:
            body["maxQ"] = float(max_q)
        return self._t.request_json("POST", "/api/v1/cell-forge/compare-cells", json_body=body)

    def query_by_annotation(
        self,
        *,
        tissue_id: str | None = None,
        disease_id: str | None = None,
        cell_id: str | None = None,
        limit: int = 50,
    ) -> dict[str, Any]:
        """Query top CSI markers filtered by ontology tissue, disease, or cell annotations."""
        body: dict[str, Any] = {"limit": max(1, min(500, int(limit)))}
        if tissue_id:
            body["tissue_id"] = tissue_id.strip().upper().replace(":", "")
        if disease_id:
            body["disease_id"] = disease_id.strip().upper().replace(":", "")
        if cell_id:
            body["cell_id"] = normalize_cell_id(cell_id)
        return self._t.request_json("POST", "/api/v1/cell-forge/query-by-annotation", json_body=body)

    def deconvolve_bulk(
        self,
        expression: pd.DataFrame | str | Path,
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        confidence_classes: list[str] | None = None,
        max_results: int = 50,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Deconvolve a bulk RNA-seq or pseudobulk expression matrix (genes x samples DataFrame or CSV path)."""
        if isinstance(expression, (str, Path)):
            path = Path(expression).expanduser()
            if not path.is_file():
                raise GenularValidationError(f"Expression file not found: {path}")
            csv_bytes = path.read_bytes()
            filename = path.name
        elif isinstance(expression, pd.DataFrame):
            if expression.empty:
                raise GenularValidationError("Expression DataFrame cannot be empty.")
            buf = io.StringIO()
            out_df = expression.copy()
            if out_df.index.name is None:
                out_df.index.name = "gene"
            out_df.to_csv(buf, index=True)
            csv_bytes = buf.getvalue().encode("utf-8")
            filename = "expression_matrix.csv"
        else:
            raise GenularValidationError("expression must be a pandas DataFrame (genes x samples) or CSV path.")

        form_data: dict[str, Any] = {
            "context": context,
            "baselineSelector": baseline,
            "geneSet": gene_set,
            "maxResults": str(max(1, min(1000, int(max_results)))),
        }
        files = {"expression_file": (filename, csv_bytes, "text/csv")}
        data = self._t.request_json(
            "POST",
            "/api/v1/cell-forge/deconvolve-bulk",
            data=form_data,
            files=files,
            use_cache=False,
        )
        if not as_dataframe or not isinstance(data, dict):
            return data

        rows = (
            data.get("results")
            or data.get("cell_types")
            or data.get("estimates")
            or data.get("predictions")
            or []
        )
        if not rows and isinstance(data.get("samples"), list):
            flat_samples: list[dict[str, Any]] = []
            for s_obj in data["samples"]:
                if not isinstance(s_obj, dict):
                    continue
                s_name = s_obj.get("sample") or s_obj.get("sample_id") or s_obj.get("name")
                entries = (
                    s_obj.get("components")
                    or s_obj.get("predictions")
                    or s_obj.get("results")
                    or s_obj.get("cell_types")
                    or s_obj.get("estimates")
                )
                if isinstance(entries, list):
                    for ent in entries:
                        if isinstance(ent, dict):
                            flat_samples.append({"sample": s_name, **ent})
                else:
                    flat_samples.append(s_obj)
            rows = flat_samples
        if isinstance(rows, list) and rows:
            df = pd.DataFrame(rows)
            return attach_provenance(df, data, endpoint="/api/v1/cell-forge/deconvolve-bulk")
        return data

    def trajectory(
        self,
        states: list[dict[str, str]],
        *,
        baseline: str = "primary",
        gene_set: str = "all",
        limit: int = 25,
    ) -> dict[str, Any]:
        """Retrieve ranked CSI profiles across an ordered sequence of `(cell_id, context)` states."""
        norm_states = [
            {
                "cell_id": normalize_cell_id(str(s.get("cell_id") or "")),
                "context": str(s.get("context") or "overall"),
            }
            for s in states
        ]
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/trajectory",
            json_body={
                "states": norm_states,
                "baselineSelector": baseline,
                "geneSet": gene_set,
                "limit": max(1, min(500, int(limit))),
            },
        )

    def trajectory_heatmap(
        self,
        states: list[dict[str, str]],
        *,
        baseline: str = "primary",
        gene_set: str = "all",
        top_n: int = 50,
    ) -> dict[str, Any]:
        """Compute multi-state transcriptional trajectory dynamics & heatmap across >=2 ordered cell states."""
        if len(states) < 2:
            raise GenularValidationError("trajectory_heatmap() requires at least 2 ordered states.")
        norm_states = [
            {
                "cell_id": normalize_cell_id(str(s.get("cell_id") or "")),
                "context": str(s.get("context") or "overall"),
            }
            for s in states
        ]
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/trajectory-heatmap",
            json_body={
                "states": norm_states,
                "baselineSelector": baseline,
                "geneSet": gene_set,
                "top_n": max(5, min(5000, int(top_n))),
            },
        )

    def share_session(self, session_state: dict[str, Any]) -> dict[str, Any]:
        """Create a shareable Virtual Cell Designer session permalink (`/api/v1/cell-forge/share`)."""
        return self._t.request_json(
            "POST", "/api/v1/cell-forge/share", json_body=session_state, use_cache=False
        )

    def get_session(self, share_id: str) -> dict[str, Any]:
        """Retrieve a saved Virtual Cell Designer session by `share_id`."""
        return self._t.request_json("GET", f"/api/v1/cell-forge/share/{share_id.strip()}", use_cache=False)

    def cell_plasticity(
        self,
        cell_id: str,
        contexts: list[str],
        *,
        top_n: int = 100,
        baseline: str = "primary",
        gene_set: str = "protein_coding",
    ) -> dict[str, Any]:
        """Compute cross-context plasticity via Virtual Cell Designer (`POST /api/v1/cell-forge/cell-plasticity`)."""
        if len(contexts) < 2:
            raise GenularValidationError("cell_plasticity() requires at least 2 contexts.")
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/cell-plasticity",
            json_body={
                "cell_id": normalize_cell_id(cell_id),
                "contexts": list(contexts),
                "top_n": max(1, min(5000, int(top_n))),
                "baselineSelector": baseline,
                "geneSet": gene_set,
            },
        )

    def enhance_pathway_comparison(self, group_results: dict[str, Any] | list[Any]) -> dict[str, Any]:
        """Compute enhanced comparative pathway statistics (`POST /api/v1/cell-forge/enhance-pathway-comparison`)."""
        if not group_results:
            raise GenularValidationError("group_results is required.")
        return self._t.request_json(
            "POST",
            "/api/v1/cell-forge/enhance-pathway-comparison",
            json_body={"group_results": group_results},
        )
