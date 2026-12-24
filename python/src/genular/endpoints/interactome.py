"""Contextual PPI networks (STRING 13.18M+), ChEMBL drug-target pharmacology, Pfam domains & PROSITE motifs."""

from __future__ import annotations

from typing import Any
from urllib.parse import quote

import pandas as pd

from .._http import SyncTransport
from ..models import ContextualNetworkResult, ReleaseProvenance
from .cells import normalize_cell_id


class InteractomeEndpoint:
    """Programmatic client for contextual molecular graphs, STRING PPI, ChEMBL drugs, Pfam, and PROSITE."""

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def contextual_network(
        self,
        query_value: str,
        *,
        query_type: str = "auto",
        target_cell: str = "CL0000907",
        baseline_cell: str = "CL0000236",
        target_context: str | list[str] = "overall",
        baseline_context: str | list[str] = "overall",
        context_genes: list[str] | None = None,
        interaction_source: str = "STRING",
        pathway_category_ids: list[int] | None = None,
        max_top_genes: int = 15,
        score_threshold: float | None = None,
        baseline: str = "primary",
    ) -> ContextualNetworkResult:
        """Construct a contextual PPI or ontology interaction graph contrasting baseline vs. target cell states."""
        src = interaction_source.upper()
        q_clean = query_value.strip()
        if query_type == "auto":
            resolved_type = "cell" if q_clean.upper().replace(":", "").startswith("CL") and q_clean.upper().replace(":", "")[2:].isdigit() else "gene"
        else:
            resolved_type = query_type
        body: dict[str, Any] = {
            "queryType": resolved_type,
            "queryValue": normalize_cell_id(q_clean) if resolved_type == "cell" else q_clean,
            "baselineCellType": normalize_cell_id(baseline_cell),
            "targetCellType": normalize_cell_id(target_cell),
            "baselineCellContextType": [baseline_context] if isinstance(baseline_context, str) else list(baseline_context),
            "targetCellContextType": [target_context] if isinstance(target_context, str) else list(target_context),
            "interactionSource": src,
            "maxTopGenes": max(1, min(100, int(max_top_genes))),
            "baselineSelector": baseline,
        }
        if context_genes:
            body["contextGenes"] = [g.strip().upper() for g in context_genes if g.strip()]
        if src == "ONTOLOGY":
            body["pathwayCategoryIDs"] = pathway_category_ids or [0, 1, 2, 10, 11]
        elif pathway_category_ids:
            body["pathwayCategoryIDs"] = list(pathway_category_ids)
        if score_threshold is not None:
            body["scoreThreshold"] = float(score_threshold)

        data = self._t.request_json("POST", "/api/v1/network/contextual", json_body=body)
        return ContextualNetworkResult(
            nodes=list(data.get("nodes") or []),
            edges=list(data.get("edges") or []),
            provenance=ReleaseProvenance.from_api_payload(data),
            raw=data,
        )

    def protein_interactions(
        self,
        protein_or_gene: str,
        *,
        tax_id: int = 9606,
        min_score: int = 400,
        limit: int = 50,
        offset: int = 0,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve STRING physical & functional PPI partners (accepts HGNC symbol, UniProt ID, or ENSP ID)."""
        ident = quote(protein_or_gene.strip(), safe="")
        data = self._t.request_json(
            "GET",
            f"/api/v1/interactions/protein/{ident}",
            params={
                "tax_id": int(tax_id),
                "min_score": max(0, min(999, int(min_score))),
                "limit": max(1, min(1000, int(limit))),
                "offset": max(0, int(offset)),
            },
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("interactions") or data.get("partners") or data.get("results") or []
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def protein_drugs(
        self,
        protein_or_gene: str,
        *,
        tax_id: int = 9606,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve ChEMBL / DrugBank bioactive drug interactions for a protein or HGNC gene symbol."""
        ident = quote(protein_or_gene.strip(), safe="")
        data = self._t.request_json(
            "GET",
            f"/api/v1/proteins/{ident}/drug-interactions",
            params={"tax_id": int(tax_id)},
        )
        if not as_dataframe:
            return data
        rows: list[dict[str, Any]] = []
        proteins = data if isinstance(data, list) else (data.get("proteins") or data.get("results") or [data])
        for p in proteins:
            if not isinstance(p, dict):
                continue
            base = {
                "gene_symbol": p.get("geneSymbol"),
                "gene_id": p.get("geneID"),
                "protein_accession": p.get("proteinAccession"),
            }
            for d in p.get("drugInteractions") or []:
                if isinstance(d, dict):
                    rows.append({**base, **d})
        return pd.DataFrame(rows)

    def drug_targets(
        self,
        molecule_chembl_id: str,
        *,
        tax_id: int = 9606,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve known protein targets for a ChEMBL molecule ID (e.g., `'CHEMBL941'` for Imatinib)."""
        cid = quote(molecule_chembl_id.strip().upper(), safe="")
        data = self._t.request_json(
            "GET",
            f"/api/v1/drugs/{cid}/targets",
            params={"tax_id": int(tax_id)},
        )
        if not as_dataframe:
            return data
        rows = data if isinstance(data, list) else (data.get("targets") or data.get("results") or [])
        flat: list[dict[str, Any]] = []
        for r in rows:
            if isinstance(r, dict):
                details = r.get("interactionDetails") if isinstance(r.get("interactionDetails"), dict) else {}
                flat.append({**{k: v for k, v in r.items() if k != "interactionDetails"}, **details})
        return pd.DataFrame(flat)

    def protein_pfam(
        self,
        protein_or_gene: str,
        *,
        tax_id: int = 9606,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve Pfam domain architecture for a protein accession or HGNC gene symbol."""
        ident = quote(protein_or_gene.strip(), safe="")
        data = self._t.request_json(
            "GET", f"/api/v1/proteins/{ident}/pfam", params={"tax_id": int(tax_id)}
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("pfamFamilies") or data.get("families") or data.get("domains") or data.get("results") or []
        if not rows and isinstance(data, dict) and isinstance(data.get("proteins"), list):
            for p in data["proteins"]:
                for dom in p.get("pfamFamilies") or p.get("domains") or []:
                    rows.append({"proteinAccession": p.get("proteinAccession"), **dom})
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def pfam_proteins(
        self,
        pfam_accession: str,
        *,
        tax_id: int = 9606,
        limit: int = 50,
        offset: int = 0,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """List human proteins containing a Pfam domain accession (e.g., `'PF00069'`)."""
        acc = quote(pfam_accession.strip().upper(), safe="")
        data = self._t.request_json(
            "GET",
            f"/api/v1/pfam/{acc}/proteins",
            params={"tax_id": int(tax_id), "limit": int(limit), "offset": int(offset)},
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("proteins") or data.get("results") or []
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def pfam_cooccurrence(
        self,
        families: list[str],
        *,
        match_type: str = "all",
        tax_id: int = 9606,
        limit: int = 50,
        offset: int = 0,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Find genes encoding proteins with co-occurring Pfam domains (`POST /api/v1/pfam/cooccurrence`)."""
        data = self._t.request_json(
            "POST",
            "/api/v1/pfam/cooccurrence",
            json_body={
                "families": [f.strip().upper() for f in families if f.strip()],
                "match_type": match_type,
                "tax_id": int(tax_id),
                "limit": int(limit),
                "offset": int(offset),
            },
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("genes") or data.get("results") or []
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def protein_motifs(
        self,
        protein_or_gene: str,
        *,
        tax_id: int = 9606,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Retrieve PROSITE structural/functional motifs for a protein accession or HGNC symbol."""
        ident = quote(protein_or_gene.strip(), safe="")
        data = self._t.request_json(
            "GET", f"/api/v1/proteins/{ident}/motifs", params={"tax_id": int(tax_id)}
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("motifs") or data.get("results") or []
        if not rows and isinstance(data, dict) and isinstance(data.get("proteins"), list):
            for p in data["proteins"]:
                for m in p.get("motifs") or []:
                    rows.append({"proteinAccession": p.get("proteinAccession"), **m})
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def motif_proteins(
        self,
        prosite_accession: str,
        *,
        tax_id: int = 9606,
        limit: int = 50,
        offset: int = 0,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """List proteins carrying a specific PROSITE motif accession (e.g., `'PS00107'`)."""
        acc = quote(prosite_accession.strip().upper(), safe="")
        data = self._t.request_json(
            "GET",
            f"/api/v1/motifs/{acc}/proteins",
            params={"tax_id": int(tax_id), "limit": int(limit), "offset": int(offset)},
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("proteins") or data.get("results") or []
        return pd.DataFrame(rows if isinstance(rows, list) else [])

    def motif_cooccurrence(
        self,
        motifs: list[str],
        *,
        match_type: str = "all",
        tax_id: int = 9606,
        limit: int = 50,
        offset: int = 0,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Find genes encoding proteins with co-occurring PROSITE motifs (`POST /api/v1/motifs/cooccurrence`)."""
        data = self._t.request_json(
            "POST",
            "/api/v1/motifs/cooccurrence",
            json_body={
                "motifs": [m.strip().upper() for m in motifs if m.strip()],
                "match_type": match_type,
                "tax_id": int(tax_id),
                "limit": int(limit),
                "offset": int(offset),
            },
        )
        if not as_dataframe:
            return data
        if isinstance(data, list):
            return pd.DataFrame(data)
        rows = data.get("genes") or data.get("results") or []
        return pd.DataFrame(rows if isinstance(rows, list) else [])
