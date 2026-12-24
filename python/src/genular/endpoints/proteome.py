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

    def cell_origin(
        self,
        identifiers: list[str | int],
        *,
        weights: dict[str, float] | None = None,
        top_cells: int = 30,
        min_csi: float = 30.0,
        include_gene_details: bool = True,
        as_dataframe: bool = True,
        use_cache: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Infer cellular origin of a protein or gene set via in-RAM CSI hypergeometric enrichment (`POST /api/v1/proteome/cell-origin`)."""
        clean = [str(x).strip() for x in identifiers if str(x).strip()][:500]
        if not clean:
            raise GenularValidationError("Provide at least one gene symbol, NCBI Gene ID, or UniProt accession.")
        body: dict[str, Any] = {
            "identifiers": clean,
            "top_cells": max(1, min(100, int(top_cells))),
            "min_csi": max(10.0, min(95.0, float(min_csi))),
            "include_gene_details": bool(include_gene_details),
        }
        if weights:
            body["weights"] = {str(k): float(v) for k, v in weights.items() if v is not None}
        data = self._t.request_json("POST", "/api/v1/proteome/cell-origin", json_body=body, use_cache=use_cache)
        if not as_dataframe:
            return data
        df = pd.DataFrame(data.get("cell_origins") or [])
        df.attrs["secretome_summary"] = data.get("secretome_summary") or {}
        return attach_provenance(df, data, endpoint="/api/v1/proteome/cell-origin")

    def annotate_table(
        self,
        df: pd.DataFrame,
        *,
        id_col: str = "protein_group",
        value_col: str | None = None,
        split_delim: str = ";",
        top_cells: int = 30,
        min_csi: float = 30.0,
        use_cache: bool = True,
    ) -> dict[str, Any]:
        """Annotate a DIA-NN / MaxQuant / Olink / SomaScan proteomics table with topology, surface/secreted status & CSI cell-of-origin.

        Splits semicolon-delimited UniProt protein groups (including `sp|ACC|NAME` FASTA headers and `-2` isoforms),
        harmonizes secondary UniProt accessions when an API key is configured, merges membrane/secreted topology and
        peak CSI cellular annotations back onto `df`, and computes FDR-ranked cellular origins.
        """
        if not isinstance(df, pd.DataFrame) or df.empty:
            raise GenularValidationError("df must be a non-empty pandas DataFrame.")
        if id_col not in df.columns:
            raise GenularValidationError(f"Column '{id_col}' not found in DataFrame.")
        if value_col is not None and value_col not in df.columns:
            raise GenularValidationError(f"Value column '{value_col}' not found in DataFrame.")

        import re as _re

        def _strip_fasta_iso(raw_tok: str) -> str:
            t = raw_tok.strip()
            m_f = _re.match(r"^(?:sp|tr)\|([A-Z0-9]{6,10}(?:-\d+)?)\|[A-Z0-9_]+$", t, _re.IGNORECASE)
            if m_f:
                t = m_f.group(1).upper()
            m_i = _re.match(r"^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})-(\d+)$", t, _re.IGNORECASE)
            if m_i:
                t = m_i.group(1).upper()
            return t

        row_primary_tokens: list[str] = []
        row_group_sizes: list[int] = []
        unique_tokens: list[str] = []
        seen_toks: set[str] = set()

        for val in df[id_col].astype(str).tolist():
            parts = [p.strip() for p in val.split(split_delim) if p.strip()] if split_delim else [val.strip()]
            cleaned_parts = [_strip_fasta_iso(p) for p in parts if p.strip()]
            prim = cleaned_parts[0] if cleaned_parts else ""
            row_primary_tokens.append(prim)
            row_group_sizes.append(len(cleaned_parts))
            if prim and prim not in seen_toks:
                seen_toks.add(prim)
                unique_tokens.append(prim)

        # Harmonize via /api/v1/genes/harmonize if authenticated (catches secondary UniProt & legacy symbols);
        # gracefully fall back to direct cleaned UniProt/symbol resolution when running unauthenticated.
        tok_to_gid: dict[str, int] = {}
        tok_to_sym: dict[str, str] = {}
        if unique_tokens:
            try:
                for i in range(0, len(unique_tokens), 500):
                    batch = unique_tokens[i : i + 500]
                    h_data = self._t.request_json(
                        "POST",
                        "/api/v1/genes/harmonize",
                        json_body={"identifiers": batch, "fix_excel_dates": True, "include_mane": False},
                        use_cache=use_cache,
                    )
                    for hr in h_data.get("results") or []:
                        if hr.get("status") != "unmapped" and hr.get("ncbi_gene_id"):
                            tok_to_gid[str(hr["input"])] = int(hr["ncbi_gene_id"])
                            tok_to_sym[str(hr["input"])] = str(hr.get("symbol") or "")
            except Exception:
                # Fallback: send cleaned tokens directly to /api/v1/proteome/cell-origin
                pass

        # Build deduplicated identifier list & optional absolute effect-size weights for cell-origin enrichment
        resolved_ids: list[str] = []
        seen_res: set[str] = set()
        weights_map: dict[str, float] = {}
        vals_series = pd.to_numeric(df[value_col], errors="coerce").tolist() if value_col else [None] * len(df)

        for prim, val_num in zip(row_primary_tokens, vals_series, strict=True):
            if not prim:
                continue
            target_id = str(tok_to_gid[prim]) if prim in tok_to_gid else prim
            if target_id not in seen_res:
                seen_res.add(target_id)
                resolved_ids.append(target_id)
            if val_num is not None and pd.notna(val_num):
                w = abs(float(val_num))
                if w > 0:
                    weights_map[target_id] = max(weights_map.get(target_id, 0.0), w)

        co_resp = self.cell_origin(
            resolved_ids[:500],
            weights=weights_map or None,
            top_cells=top_cells,
            min_csi=min_csi,
            include_gene_details=True,
            as_dataframe=False,
            use_cache=use_cache,
        )
        assert isinstance(co_resp, dict)

        # Index returned protein annotations by NCBI Gene ID, symbol, and UniProt accession
        prot_by_key: dict[str, dict[str, Any]] = {}
        for p in co_resp.get("proteins") or []:
            if not isinstance(p, dict):
                continue
            if p.get("ncbi_gene_id"):
                prot_by_key[str(int(p["ncbi_gene_id"]))] = p
            if p.get("symbol"):
                prot_by_key[str(p["symbol"]).upper()] = p
            if p.get("uniprot_id"):
                prot_by_key[str(p["uniprot_id"]).upper()] = p

        annot_cols: list[dict[str, Any]] = []
        unmapped: list[str] = []
        for prim, g_sz in zip(row_primary_tokens, row_group_sizes, strict=True):
            target_id = str(tok_to_gid[prim]) if prim in tok_to_gid else prim.upper()
            p = prot_by_key.get(target_id) or prot_by_key.get(prim.upper())
            if p is None:
                if prim:
                    unmapped.append(prim)
                annot_cols.append(
                    {
                        "primary_protein_id": prim or None,
                        "protein_group_size": g_sz,
                        "canonical_symbol": tok_to_sym.get(prim) or None,
                        "ncbi_gene_id": tok_to_gid.get(prim),
                        "uniprot_id": None,
                        "is_surfaceome": None,
                        "is_secreted": None,
                        "has_signal_peptide": None,
                        "tm_count": None,
                        "topology_label": None,
                        "max_ectodomain_aa": None,
                        "soluble_sink_risk": None,
                        "top_cell_id": None,
                        "top_cell_name": None,
                        "primary_lineage": None,
                        "peak_csi": None,
                        "vital_organ_safety_pct": None,
                        "pdb_count": None,
                        "pfam_domains": None,
                    }
                )
            else:
                annot_cols.append(
                    {
                        "primary_protein_id": prim,
                        "protein_group_size": g_sz,
                        "canonical_symbol": p.get("symbol"),
                        "ncbi_gene_id": p.get("ncbi_gene_id"),
                        "uniprot_id": p.get("uniprot_id"),
                        "is_surfaceome": p.get("is_surfaceome"),
                        "is_secreted": p.get("is_secreted"),
                        "has_signal_peptide": p.get("has_signal_peptide"),
                        "tm_count": p.get("tm_count"),
                        "topology_label": p.get("topology_label"),
                        "max_ectodomain_aa": p.get("max_ectodomain_aa"),
                        "soluble_sink_risk": p.get("soluble_sink_risk"),
                        "top_cell_id": p.get("top_cell_id"),
                        "top_cell_name": p.get("top_cell_name"),
                        "primary_lineage": p.get("primary_lineage"),
                        "peak_csi": p.get("max_csi"),
                        "vital_organ_safety_pct": p.get("vital_organ_safety_pct"),
                        "pdb_count": p.get("pdb_count"),
                        "pfam_domains": "; ".join(p.get("pfam_domains") or []),
                    }
                )

        annotated_df = pd.concat(
            [df.reset_index(drop=True), pd.DataFrame(annot_cols)],
            axis=1,
        )
        annotated_df = attach_provenance(annotated_df, co_resp, endpoint="/api/v1/proteome/cell-origin")
        origins_df = attach_provenance(
            pd.DataFrame(co_resp.get("cell_origins") or []),
            co_resp,
            endpoint="/api/v1/proteome/cell-origin",
        )
        lineage_df = pd.DataFrame(co_resp.get("lineage_summary") or [])

        return {
            "annotated": annotated_df,
            "cell_origins": origins_df,
            "lineage_summary": lineage_df,
            "secretome_summary": co_resp.get("secretome_summary") or {},
            "unmapped": sorted(set(unmapped)),
            "compute_ms": co_resp.get("compute_ms"),
        }
