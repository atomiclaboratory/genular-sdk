"""Therapeutics, drug safety simulation, target modality routing, and State Restoration endpoints."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance
from .cells import normalize_cell_id
from .diseases import normalize_disease_id


def _normalize_tissue_id(tissue_id: str | None) -> str | None:
    if tissue_id is None:
        return None
    clean = str(tissue_id).strip()
    if not clean:
        return None
    return clean.upper().replace(":", "")


class TherapeuticsEndpoint:
    """Programmatic client for Genular Therapeutics, Drug Safety, and State Restoration.

    Covers `/api/v1/drugs`, `/api/v1/drug/*`, `/api/v1/gene/{id}/modality`,
    and `/api/v1/modulation/*`.
    """

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def status(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve status, release provenance, and census summary for the Therapeutics index."""
        return self._t.request_json("GET", "/api/v1/modulation/status", use_cache=use_cache)

    def benchmark(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve retrospective clinical indication rediscovery and organ-toxicity benchmark metrics."""
        return self._t.request_json("GET", "/api/v1/modulation/benchmark", use_cache=use_cache)

    def list_drugs(
        self,
        *,
        search: str = "",
        phase: str = "all",
        molecule_type: str = "all",
        atc: str = "all",
        action: str = "all",
        safety: str = "all",
        sort: str = "recommended",
        page: int = 1,
        per_page: int = 24,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search and filter canonical ChEMBL clinical drugs and chemical probes (`GET /api/v1/drugs`)."""
        params: dict[str, Any] = {
            "search": search.strip(),
            "phase": phase,
            "molecule_type": molecule_type,
            "atc": atc,
            "action": action,
            "safety": safety,
            "sort": sort,
            "page": max(1, int(page)),
            "per_page": max(1, min(100, int(per_page))),
        }
        data = self._t.request_json("GET", "/api/v1/drugs", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/drugs")

    def drug_profile(self, chembl_id: str, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve full drug profile, polypharmacology targets, organ hazards, and restoration matches."""
        cid = str(chembl_id or "").strip().upper()
        if not cid:
            raise GenularValidationError("chembl_id is required.")
        enc = quote(cid, safe="")
        return self._t.request_json("GET", f"/api/v1/drug/{enc}", use_cache=use_cache)

    def simulate_dose(
        self,
        chembl_id: str,
        *,
        pC: float | None = None,
        conc_nm: float | None = None,
        partner_chembl_id: str | None = None,
        partner_pC: float | None = None,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Simulate Hill target occupancy and 12-organ single-cell hazard at a custom concentration or drug pair."""
        cid = str(chembl_id or "").strip().upper()
        if not cid:
            raise GenularValidationError("chembl_id is required.")
        body: dict[str, Any] = {}
        if pC is not None:
            body["pC"] = float(pC)
        if conc_nm is not None:
            body["conc_nm"] = float(conc_nm)
        if partner_chembl_id is not None and str(partner_chembl_id).strip():
            body["partner_chembl_id"] = str(partner_chembl_id).strip().upper()
        if partner_pC is not None:
            body["partner_pC"] = float(partner_pC)
        enc = quote(cid, safe="")
        return self._t.request_json(
            "POST",
            f"/api/v1/drug/{enc}/simulate-dose",
            json_body=body,
            use_cache=use_cache,
        )

    def gene_modality(self, gene_id: int | str, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve target modality routing, ChEMBL clinical drugs, and split-address surface partners for a gene."""
        raw = str(gene_id or "").strip()
        if not raw:
            raise GenularValidationError("gene_id (HGNC symbol or NCBI Gene ID) is required.")
        enc = quote(raw, safe="")
        return self._t.request_json("GET", f"/api/v1/gene/{enc}/modality", use_cache=use_cache)

    def ecosystems(
        self,
        *,
        search: str = "",
        organ_system: str = "all",
        disease_id: str = "",
        tissue_id: str = "",
        min_cells: int = 1,
        page: int = 1,
        per_page: int = 30,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Browse matched same-organ Healthy-vs.-Disease ecosystems (`GET /api/v1/modulation/ecosystems`)."""
        params: dict[str, Any] = {
            "search": search.strip(),
            "organ_system": organ_system,
            "min_cells": max(1, int(min_cells)),
            "page": max(1, int(page)),
            "per_page": max(1, min(100, int(per_page))),
        }
        if disease_id and disease_id.strip():
            params["disease_id"] = normalize_disease_id(disease_id)
        if tissue_id and tissue_id.strip():
            params["tissue_id"] = _normalize_tissue_id(tissue_id)
        data = self._t.request_json("GET", "/api/v1/modulation/ecosystems", params=params)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("results") or [])
        return attach_provenance(df, data, endpoint="/api/v1/modulation/ecosystems")

    def restore(
        self,
        disease_id: str,
        *,
        tissue_id: str | None = None,
        cell_id: str | None = None,
        min_phase: float = 0.0,
        max_drugs: int = 20,
        evidence_mode: str = "all",
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Compute a 3-tier same-organ Disease-to-Health State Restoration plan (`POST /api/v1/modulation/restore`)."""
        did = normalize_disease_id(disease_id)
        if not did:
            raise GenularValidationError("disease_id is required.")
        body: dict[str, Any] = {
            "disease_id": did,
            "min_phase": float(min_phase),
            "max_drugs": max(1, min(100, int(max_drugs))),
            "evidence_mode": str(evidence_mode or "all").strip().lower(),
        }
        tid = _normalize_tissue_id(tissue_id)
        if tid:
            body["tissue_id"] = tid
        if cell_id is not None and str(cell_id).strip():
            body["cell_id"] = normalize_cell_id(cell_id)
        return self._t.request_json(
            "POST",
            "/api/v1/modulation/restore",
            json_body=body,
            use_cache=use_cache,
        )

    def restore_drugs_df(
        self,
        disease_id: str,
        *,
        tissue_id: str | None = None,
        cell_id: str | None = None,
        min_phase: float = 0.0,
        max_drugs: int = 20,
        evidence_mode: str = "all",
    ) -> pd.DataFrame:
        """Convenience wrapper returning Tier 1 ranked restoration drug candidates as a tidy DataFrame."""
        data = self.restore(
            disease_id,
            tissue_id=tissue_id,
            cell_id=cell_id,
            min_phase=min_phase,
            max_drugs=max_drugs,
            evidence_mode=evidence_mode,
        )
        plan = data.get("restoration_plan") if isinstance(data.get("restoration_plan"), dict) else {}
        rows = plan.get("tier1_drugs") or []
        df = pd.DataFrame(rows if isinstance(rows, list) else [])
        return attach_provenance(df, data, endpoint="/api/v1/modulation/restore")
