"""Proteome x CSI sequence, topology, peptide mapping, domain enrichment, and joint-space endpoints."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularValidationError
from ..models import attach_provenance


class ProteomeEndpoint:
    """Programmatic client for the Genular Proteome x CSI Atlas (`/api/v1/proteome/*`)."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def status(self, *, use_cache: bool = True) -> dict[str, Any]:
        """Retrieve Proteome x CSI availability and summary metrics."""
        return self._t.request_json("GET", "/api/v1/proteome/status", use_cache=use_cache)

    def gene(
        self,
        gene_or_protein_id: int | str,
        *,
        include_epitope_windows: bool = True,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Retrieve topology, isoforms, paralog cross-reactivity, domains, and unique epitope windows for a gene/protein."""
        raw = str(gene_or_protein_id or "").strip()
        if not raw:
            raise GenularValidationError("gene_or_protein_id (symbol, NCBI Gene ID, or UniProt accession) is required.")
        enc = quote(raw, safe="")
        params = {"include_epitope_windows": "1" if include_epitope_windows else "0"}
        return self._t.request_json("GET", f"/api/v1/proteome/gene/{enc}", params=params, use_cache=use_cache)

    def map_peptides(
        self,
        peptides: list[str] | str,
        *,
        as_dataframe: bool = False,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Map 1 to 200 amino-acid peptides (min 6 residues) to human genes and predicted cell-type origins."""
        if isinstance(peptides, str):
            payload: Any = peptides.strip()
            if not payload:
                raise GenularValidationError("peptides cannot be empty.")
        else:
            cleaned = [str(p).strip() for p in peptides if str(p).strip()]
            if not cleaned:
                raise GenularValidationError("Provide at least one amino-acid peptide.")
            payload = cleaned[:200]
        data = self._t.request_json(
            "POST",
            "/api/v1/proteome/map-peptides",
            json_body={"peptides": payload},
            use_cache=use_cache,
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("cell_type_origin") or [])
        return attach_provenance(df, data, endpoint="/api/v1/proteome/map-peptides")

    def search_sequence(
        self,
        sequence: str,
        *,
        top_k: int = 15,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Search an amino-acid sequence (FASTA or raw, >= 15 aa) against CSI-scored human proteins."""
        seq = str(sequence or "").strip()
        if not seq:
            raise GenularValidationError("sequence is required.")
        data = self._t.request_json(
            "POST",
            "/api/v1/proteome/search-sequence",
            json_body={"sequence": seq, "top_k": max(1, min(30, int(top_k)))},
            use_cache=use_cache,
        )
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("hits") or [])
        return attach_provenance(df, data, endpoint="/api/v1/proteome/search-sequence")

    def domains(
        self,
        *,
        source: str = "all",
        query: str = "",
        lineage: str = "",
        limit: int = 80,
        include_deorphan: bool = True,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Query the Pfam/InterPro domain-to-lineage CSI enrichment atlas (`GET /api/v1/proteome/domains`)."""
        params: dict[str, Any] = {
            "source": source,
            "q": query.strip(),
            "lineage": lineage.strip(),
            "limit": max(1, min(300, int(limit))),
            "include_deorphan": "1" if include_deorphan else "0",
        }
        data = self._t.request_json("GET", "/api/v1/proteome/domains", params=params, use_cache=use_cache)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("domains") or [])
        return attach_provenance(df, data, endpoint="/api/v1/proteome/domains")

    def joint_space(
        self,
        *,
        lineage: str = "",
        limit_pairs: int = 80,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Retrieve joint sequence-vs.-CSI embedding coordinates, convergent modules, and divergent paralogs."""
        params: dict[str, Any] = {
            "lineage": lineage.strip(),
            "limit_pairs": max(1, min(120, int(limit_pairs))),
        }
        return self._t.request_json("GET", "/api/v1/proteome/joint-space", params=params, use_cache=use_cache)
