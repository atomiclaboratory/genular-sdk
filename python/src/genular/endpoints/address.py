"""Target Search: CAR-T logic gates, spectral FACS panels & vital-organ safety audits."""

from __future__ import annotations

from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..models import attach_provenance
from .cells import normalize_cell_id

DEFAULT_PROTECTED_ORGANS = [
    "brain_cns",
    "heart_cardiovascular",
    "lung_respiratory",
    "liver_hepatobiliary",
    "kidney_renal",
]


class AddressEndpoint:
    """Programmatic client for Genular Target Search (`/api/v1/cell-address/*`).

    Registered Genular API key holders bypass the 15-query/day guest quota automatically.
    """

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def presets(self, *, include_default_blueprint: bool = False) -> list[dict[str, Any]]:
        """List curated therapeutic, disease, FACS, and toxicity-audit examples."""
        params = {"include_default": "1" if include_default_blueprint else "0"}
        data = self._t.request_json("GET", "/api/v1/cell-address/presets", params=params)
        return list(data.get("presets") or [])

    def quota(self) -> dict[str, Any]:
        """Inspect live Target Search quota status (`unlimited: True` when authenticated with API key)."""
        data = self._t.request_json("GET", "/api/v1/cell-address/quota", use_cache=False)
        return dict(data.get("quota") or data)

    def suggest(self, query: str, *, limit: int = 8) -> dict[str, Any]:
        """Entity autocomplete and SymSpell typo-correction suggestions for cell-addressing queries."""
        return self._t.request_json(
            "GET",
            "/api/v1/cell-address/suggest",
            params={"q": query.strip(), "limit": max(1, min(25, int(limit)))},
        )

    def compile(
        self,
        query: str | None = None,
        *,
        mode: str | None = None,
        cell_id: str | None = None,
        context: str | None = None,
        gene: str | None = None,
        disease_id: str | None = None,
        tissue_id: str | None = None,
        protected_organs: list[str] | None = None,
        panel_submode: str | None = None,
        panel_size: int | None = None,
        no_cache: bool = False,
        extra_params: dict[str, Any] | None = None,
    ) -> dict[str, Any]:
        """Compile a Cell-Addressing Blueprint from natural language or structured parameters."""
        body: dict[str, Any] = {}
        if query:
            body["query"] = query.strip()
        if mode:
            body["mode"] = mode.strip()
        if cell_id:
            body["cell_id"] = normalize_cell_id(cell_id)
        if context:
            body["context"] = context.strip()
        if gene:
            body["gene"] = gene.strip().upper()
        if disease_id:
            body["disease_id"] = disease_id.strip().upper().replace(":", "")
        if tissue_id:
            body["tissue_id"] = tissue_id.strip().upper().replace(":", "")
        if protected_organs is not None:
            body["protected_organs"] = list(protected_organs)
        if panel_submode:
            body["panel_submode"] = panel_submode
        if panel_size is not None:
            body["panel_size"] = int(panel_size)
        if no_cache:
            body["no_cache"] = True
        if extra_params:
            body.update(extra_params)

        return self._t.request_json(
            "POST",
            "/api/v1/cell-address/compile",
            json_body=body,
            use_cache=not no_cache,
        )

    def design_therapeutic_gate(
        self,
        *,
        cell_id: str | None = None,
        query: str | None = None,
        context: str = "overall",
        protected_organs: list[str] | None = None,
        no_cache: bool = False,
    ) -> dict[str, Any]:
        """Compile 1-gene & 2-gene (`AND` / `NOT`) CAR-T or bispecific therapeutic logic gates sparing vital organs."""
        organs = protected_organs if protected_organs is not None else list(DEFAULT_PROTECTED_ORGANS)
        return self.compile(
            query=query,
            mode="therapeutic",
            cell_id=cell_id,
            context=context if context != "overall" else None,
            protected_organs=organs,
            no_cache=no_cache,
        )

    def audit_gene_safety(
        self,
        gene: str,
        *,
        protected_organs: list[str] | None = None,
        no_cache: bool = False,
    ) -> dict[str, Any]:
        """Run a whole-body off-tumor toxicity audit across vital human organs and synthesize rescue logic gates."""
        organs = protected_organs if protected_organs is not None else [
            *DEFAULT_PROTECTED_ORGANS,
            "hematopoietic_blood_bm",
        ]
        return self.compile(
            mode="audit",
            gene=gene.strip().upper(),
            protected_organs=organs,
            no_cache=no_cache,
        )

    def design_panel(
        self,
        *,
        cell_id: str | None = None,
        query: str | None = None,
        context: str | None = None,
        panel_size: int = 8,
        panel_submode: str = "facs",
        no_cache: bool = False,
    ) -> dict[str, Any]:
        """Compile a surface-verified wet-lab spectral flow cytometry / FACS / CITE-seq antibody panel."""
        return self.compile(
            query=query,
            mode="panel",
            cell_id=cell_id,
            context=context,
            panel_size=panel_size,
            panel_submode=panel_submode,
            no_cache=no_cache,
        )

    def organ_drilldown(
        self,
        gene_a: str,
        organ_id: str,
        *,
        gene_b: str | None = None,
        gate_type: str = "SINGLE",
        view_mode: str = "csi_clean",
        exclude_cell_id: str | None = None,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Drill down into the exact cell types & tissues expressing `gene_a` (and optional `gene_b`) inside a vital organ."""
        body: dict[str, Any] = {
            "gene_a": gene_a.strip().upper(),
            "organ_id": organ_id.strip(),
            "gate_type": gate_type.strip().upper(),
            "view_mode": view_mode.strip().lower(),
        }
        if gene_b:
            body["gene_b"] = gene_b.strip().upper()
        if exclude_cell_id:
            body["exclude_cell_id"] = normalize_cell_id(exclude_cell_id)
        data = self._t.request_json("POST", "/api/v1/cell-address/organ-drilldown", json_body=body)
        if not as_dataframe:
            return data
        rows = data.get("rows") or data.get("cells") or data.get("results") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/cell-address/organ-drilldown")

    def share(self, state: dict[str, Any]) -> dict[str, Any]:
        """Mint an immutable, server-verified short permalink (`/s/<token>`) for a Target Search query."""
        return self._t.request_json(
            "POST",
            "/api/v1/cell-address/share",
            json_body={"state": state},
            use_cache=False,
        )

    def verify_single_cell(
        self,
        genes: list[str] | str,
        *,
        gate_type: str | None = None,
        cell_id: str | None = None,
        cell_name: str | None = None,
        tissue_label: str | None = None,
        disease_label: str | None = None,
        dataset_uuid: str | None = None,
        no_cache: bool = False,
    ) -> dict[str, Any]:
        """Verify empirical single-cell co-expression for 1 to 3 gate genes (`POST /api/v1/cell-address/verify-single-cell`)."""
        if isinstance(genes, str):
            gene_list = [g.strip().upper() for g in genes.replace(";", ",").split(",") if g.strip()][:3]
        else:
            gene_list = [str(g).strip().upper() for g in genes if str(g).strip()][:3]
        body: dict[str, Any] = {"genes": gene_list}
        if gate_type:
            body["gate_type"] = str(gate_type).strip().upper()
        if cell_id:
            body["cell_id"] = normalize_cell_id(cell_id)
        if cell_name:
            body["cell_name"] = str(cell_name).strip()
        if tissue_label:
            body["tissue_label"] = str(tissue_label).strip()
        if disease_label:
            body["disease_label"] = str(disease_label).strip()
        if dataset_uuid:
            body["dataset_uuid"] = str(dataset_uuid).strip()
        if no_cache:
            body["no_cache"] = True
        return self._t.request_json(
            "POST",
            "/api/v1/cell-address/verify-single-cell",
            json_body=body,
            use_cache=not no_cache,
        )

    def benchmark_summary(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve retrospective FDA clinical target-safety benchmark metrics (`GET /api/v1/cell-address/benchmark-summary`)."""
        return self._t.request_json("GET", "/api/v1/cell-address/benchmark-summary", use_cache=use_cache)
