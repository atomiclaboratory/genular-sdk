"""Canonical clickable Genular web citation builders and structured response envelopes."""

from __future__ import annotations

import re
from typing import Any
from urllib.parse import quote

DEFAULT_PUBLIC_BASE_URL = "https://genular.atomic-lab.org"

_CL_RE = re.compile(r"^CL:?(\d{7})$", re.IGNORECASE)
_UBERON_RE = re.compile(r"^UBERON:?(\d{7})$", re.IGNORECASE)
_MONDO_RE = re.compile(r"^MONDO:?(\d{7})$", re.IGNORECASE)
_PATO_RE = re.compile(r"^PATO:?(\d{7})$", re.IGNORECASE)
_DOID_RE = re.compile(r"^DOID:?(\d+)$", re.IGNORECASE)
_GO_RE = re.compile(r"^GO:?(\d{7})$", re.IGNORECASE)


def _clean_base(base_url: str | None = None) -> str:
    return (base_url or DEFAULT_PUBLIC_BASE_URL).strip().rstrip("/") or DEFAULT_PUBLIC_BASE_URL


def normalize_cell_slug(cell_id: str) -> str:
    """Normalize a Cell Ontology ID into canonical Genular URL slug (`CL0000625`)."""
    raw = str(cell_id or "").strip()
    m = _CL_RE.match(raw)
    if m:
        return f"CL{m.group(1)}"
    return raw.upper().replace(":", "")


def normalize_tissue_slug(tissue_id: str) -> str:
    """Normalize a UBERON ID into canonical Genular URL slug (`UBERON0000178`)."""
    raw = str(tissue_id or "").strip()
    m = _UBERON_RE.match(raw)
    if m:
        return f"UBERON{m.group(1)}"
    return raw.upper().replace(":", "")


def normalize_disease_slug(disease_id: str) -> str:
    """Normalize a MONDO / PATO / DOID ID into canonical colon-separated URL slug (`MONDO:0005101`)."""
    raw = str(disease_id or "").strip()
    m = _MONDO_RE.match(raw)
    if m:
        return f"MONDO:{m.group(1)}"
    m = _PATO_RE.match(raw)
    if m:
        return f"PATO:{m.group(1)}"
    m = _DOID_RE.match(raw)
    if m:
        return f"DOID:{m.group(1)}"
    return raw.upper()


def normalize_pathway_slug(pathway_id: str) -> str:
    """Normalize a GO or Reactome pathway ID into canonical Genular URL slug (`GO:0006954` / `R-HSA-168256`)."""
    raw = str(pathway_id or "").strip()
    m = _GO_RE.match(raw)
    if m:
        return f"GO:{m.group(1)}"
    return raw.upper() if raw.lower().startswith("r-hsa-") else raw


def gene_url(gene_id_or_symbol: int | str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Gene Page URL (prefers numeric NCBI Gene ID to avoid redirects)."""
    raw = str(gene_id_or_symbol or "").strip()
    if not raw:
        return f"{_clean_base(base_url)}/explore-genes"
    slug = raw if raw.isdigit() else raw.upper()
    return f"{_clean_base(base_url)}/details-gene/{quote(slug, safe='')}"


def cell_url(cell_id: str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Cell Profile URL (`https://genular.atomic-lab.org/details-cell/CL0000625`)."""
    slug = normalize_cell_slug(cell_id)
    if not slug:
        return f"{_clean_base(base_url)}/explore-cells"
    return f"{_clean_base(base_url)}/details-cell/{quote(slug, safe='')}"


def drug_url(chembl_id: str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Drug Page URL (`https://genular.atomic-lab.org/details-drug/CHEMBL941`)."""
    slug = str(chembl_id or "").strip().upper()
    if not slug:
        return f"{_clean_base(base_url)}/explore-drugs"
    return f"{_clean_base(base_url)}/details-drug/{quote(slug, safe='')}"


def disease_url(disease_id: str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Disease Page URL (`https://genular.atomic-lab.org/details-disease/MONDO:0005101`)."""
    slug = normalize_disease_slug(disease_id)
    if not slug:
        return f"{_clean_base(base_url)}/explore-diseases"
    return f"{_clean_base(base_url)}/details-disease/{quote(slug, safe=':')}"


def tissue_url(tissue_id: str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Tissue Page URL (`https://genular.atomic-lab.org/details-tissue/UBERON0000178`)."""
    slug = normalize_tissue_slug(tissue_id)
    if not slug:
        return f"{_clean_base(base_url)}/explore-tissues"
    return f"{_clean_base(base_url)}/details-tissue/{quote(slug, safe='')}"


def pathway_url(pathway_id: str, *, base_url: str | None = None) -> str:
    """Build canonical Genular Pathway Page URL (`https://genular.atomic-lab.org/details-pathway/R-HSA-168256`)."""
    slug = normalize_pathway_slug(pathway_id)
    if not slug:
        return f"{_clean_base(base_url)}/explore-pathways"
    return f"{_clean_base(base_url)}/details-pathway/{quote(slug, safe=':')}"


def cohort_analysis_url(*, base_url: str | None = None) -> str:
    """Build canonical Genular Cohort Analysis URL."""
    return f"{_clean_base(base_url)}/cohort-studio"


def register_url(source: str = "genular-mcp", *, base_url: str | None = None) -> str:
    """Build registration URL with attribution source parameter."""
    return f"{_clean_base(base_url)}/register?src={quote(source.strip() or 'genular-mcp', safe='')}"


def make_citation(label: str, url: str, entity_type: str = "page") -> dict[str, str]:
    """Construct a structured citation entry."""
    return {
        "label": str(label).strip(),
        "url": str(url).strip(),
        "entity_type": str(entity_type).strip(),
    }


def deduplicate_citations(citations: list[dict[str, str]], *, limit: int = 25) -> list[dict[str, str]]:
    """Preserve insertion order while deduplicating citations by URL."""
    seen: set[str] = set()
    out: list[dict[str, str]] = []
    for item in citations:
        url = str(item.get("url") or "").strip()
        if not url or url in seen:
            continue
        seen.add(url)
        out.append(
            {
                "label": str(item.get("label") or url).strip(),
                "url": url,
                "entity_type": str(item.get("entity_type") or "page").strip(),
            }
        )
        if len(out) >= limit:
            break
    return out


def extract_release_provenance(payload: Any) -> dict[str, Any]:
    """Extract compact release provenance metadata from a Genular SDK response or DataFrame."""
    if hasattr(payload, "attrs") and isinstance(getattr(payload, "attrs", None), dict):
        prov = payload.attrs.get("genular_provenance")
        if isinstance(prov, dict) and prov:
            return {k: v for k, v in prov.items() if v is not None and k != "endpoint"}

    if not isinstance(payload, dict):
        return {}

    rel = (
        payload.get("release")
        or payload.get("release_provenance")
        or payload.get("provenance")
        or payload.get("api_provenance")
        or {}
    )
    if not isinstance(rel, dict):
        rel = {}
    cache_bind = rel.get("cache_binding") if isinstance(rel.get("cache_binding"), dict) else {}

    out = {
        "release_id": (
            rel.get("release_id")
            or rel.get("csiReleaseId")
            or cache_bind.get("csiReleaseId")
            or payload.get("release_id")
        ),
        "version": rel.get("version") or rel.get("csiVersion") or cache_bind.get("csiVersion"),
        "derived_generation_id": (
            rel.get("derived_generation_id")
            or rel.get("csiDerivedGenerationId")
            or cache_bind.get("csiDerivedGenerationId")
        ),
        "ontology_snapshot_id": (
            rel.get("ontology_snapshot_id")
            or rel.get("csiOntologySnapshotId")
            or cache_bind.get("csiOntologySnapshotId")
        ),
    }
    return {k: v for k, v in out.items() if v is not None and str(v).strip() != ""}


def build_response_envelope(
    *,
    tool: str,
    summary: str,
    data: dict[str, Any],
    citations: list[dict[str, str]],
    release_provenance: dict[str, Any] | None = None,
    auth_note: str | None = None,
    status: str = "ok",
) -> dict[str, Any]:
    """Build the canonical compact MCP response envelope returned by every Genular tool."""
    dedup_cites = deduplicate_citations(citations)
    md_links = [f"[{c['label']}]({c['url']})" for c in dedup_cites[:12]]
    envelope: dict[str, Any] = {
        "status": status,
        "tool": tool,
        "summary": summary,
        "data": data,
        "citations": dedup_cites,
        "citations_markdown": " | ".join(md_links),
        "release_provenance": release_provenance or {},
    }
    if auth_note:
        envelope["auth_note"] = auth_note
    return envelope
