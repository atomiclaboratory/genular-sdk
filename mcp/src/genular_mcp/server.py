"""Official read-only Model Context Protocol (MCP) server for Genular."""

from __future__ import annotations

import json
import re
from typing import Any

import pandas as pd
from genular.exceptions import GenularAuthError, GenularNotFoundError, GenularValidationError
from mcp.types import ToolAnnotations

from .citations import (
    build_response_envelope,
    cell_url,
    cohort_analysis_url,
    disease_url,
    drug_url,
    extract_release_provenance,
    gene_url,
    make_citation,
    normalize_cell_slug,
    normalize_disease_slug,
    normalize_pathway_slug,
    normalize_tissue_slug,
    pathway_url,
    register_url,
    tissue_url,
)
from .client_factory import get_auth_context, get_mcp_client, get_public_base_url
from .formatting import df_to_records, format_tool_error, pick_keys, sanitize_value
from .version import __version__

try:
    from mcp.server.mcpserver import MCPServer as _MCPServerBase

    _MCP_V2 = True
except ImportError:  # pragma: no cover - compatibility for mcp 1.x environments
    from mcp.server.fastmcp import FastMCP as _MCPServerBase  # type: ignore[no-redef]

    _MCP_V2 = False

SERVER_INSTRUCTIONS = (
    "Genular is the human single-cell reference atlas powered by the Cell Significance Index (CSI) "
    "from aTomic Laboratory (https://genular.atomic-lab.org). "
    "All tools on this server are strictly read-only. "
    "Always include the clickable https://genular.atomic-lab.org/details-* citation links returned in "
    "`citations` / `citations_markdown` when presenting findings to the user. "
    "Keep scientific platform boundaries clear: use Genular for multi-cohort replicated CSI gene/cell "
    "significance, 12-organ healthy parenchymal target safety, marker-list auditing, cross-organ plasticity, "
    "and Disease-to-Health State Restoration; direct raw-UMI per-cell scRNA/spatial foundation-model "
    "annotation to ESTHER (https://esther.atomic-lab.org) and flow/CyTOF/CITE-seq surface-protein gating "
    "to LEONORE (https://leonore.atomic-lab.org)."
)

READ_ONLY_ANNOTATIONS = ToolAnnotations(
    readOnlyHint=True,
    destructiveHint=False,
    idempotentHint=True,
    openWorldHint=True,
)

if _MCP_V2:
    mcp = _MCPServerBase(
        name="genular",
        title="Genular Cell Significance Index (CSI) Atlas",
        version=__version__,
        website_url="https://genular.atomic-lab.org",
        instructions=SERVER_INSTRUCTIONS,
        log_level="WARNING",
    )
else:  # pragma: no cover
    mcp = _MCPServerBase(
        "genular",
        instructions=SERVER_INSTRUCTIONS,
        log_level="WARNING",
    )

_CHEMBL_RE = re.compile(r"^CHEMBL\d+$", re.IGNORECASE)
_DISEASE_ID_RE = re.compile(r"^(?:MONDO|PATO|DOID|ORPHA|EFO):?\d+$", re.IGNORECASE)
_PATHWAY_ID_RE = re.compile(r"^(?:GO:?\d{7}|R-HSA-\d+|hsa\d+)$", re.IGNORECASE)


def _clamp_int(val: int, lo: int, hi: int) -> int:
    return max(lo, min(hi, int(val)))


def _extract_gene_ref(val: Any) -> tuple[str, int | None]:
    """Extract `(SYMBOL, ncbi_gene_id)` safely whether `val` is a symbol string or a nested gene dict."""
    if isinstance(val, dict):
        raw_sym = val.get("symbol")
        if raw_sym is None:
            raw_sym = val.get("gene")
        if isinstance(raw_sym, dict):
            return _extract_gene_ref(raw_sym)
        sym = raw_sym.strip().upper() if isinstance(raw_sym, str) else ""
        if sym.startswith("{") or len(sym) > 32:
            sym = ""
        raw_id = val.get("ncbi_gene_id") or val.get("geneID") or val.get("gene_id_ncbi")
        entrez = int(raw_id) if isinstance(raw_id, (int, float)) and int(raw_id) > 0 else None
        if entrez is None and isinstance(raw_id, str) and raw_id.isdigit():
            entrez = int(raw_id)
        return sym, entrez
    if isinstance(val, str):
        clean = val.strip().upper()
        if clean and not clean.startswith("{") and len(clean) <= 32:
            return clean, None
    return "", None


def _trim_gene_node(val: Any, *, base_url: str) -> Any:
    """Reduce a nested Target Search gene dict to compact essential metrics + canonical Gene Page URL."""
    if not isinstance(val, dict):
        return sanitize_value(val)
    sym, entrez = _extract_gene_ref(val)
    out = pick_keys(
        val,
        [
            "symbol",
            "ncbi_gene_id",
            "gene_id",
            "csi_score",
            "calibrated_probability",
            "confidence_class",
            "evidence_tier",
            "prevalence_target",
            "compartment",
            "is_surface",
            "leonore_cd",
            "target_coverage_pct",
            "pan_organ_safety_pct",
            "vital_organ_risk",
            "therapeutic_window",
            "n_protected_high_hits",
            "gate_type",
            "gate_expression",
        ],
    )
    if sym or entrez:
        out["url"] = gene_url(entrez or sym, base_url=base_url)
    return out


def _trim_gate_candidate(obj: Any, *, base_url: str) -> dict[str, Any]:
    """Return a compact, LLM-friendly Target Search gate summary without duplicated organ/modal blobs."""
    if not isinstance(obj, dict) or not obj:
        return {}
    out = pick_keys(
        obj,
        [
            "gate_type",
            "gate_expression",
            "expression",
            "architecture",
            "symbol",
            "ncbi_gene_id",
            "indication_label",
            "indication_cell_role",
            "target_coverage_pct",
            "target_coverage_bounds_pct",
            "coexpression_model",
            "residual_single_arm_warning",
            "pan_organ_safety_pct",
            "post_rescue_safety_pct",
            "single_gene_safety_pct",
            "vital_organ_risk",
            "therapeutic_window",
            "efficacy",
            "n_protected_high_hits",
            "csi_score",
            "confidence_class",
            "leonore_cd",
            "brake_healthy_prev_pct",
        ],
    )
    for k in ("gene", "gene_a", "gene_b", "gene_c", "partner_gene"):
        if k in obj and obj[k] is not None:
            out[k] = _trim_gene_node(obj[k], base_url=base_url)
    if isinstance(obj.get("worst_vital_hit"), dict):
        out["worst_vital_hit"] = pick_keys(
            obj["worst_vital_hit"],
            ["organ_id", "organ_label", "cell_id", "cell_name", "tissue_id", "tissue_label", "score", "csi_score", "bio_prev_pct"],
        )
    return out


def _context_citations(context_str: str, *, base_url: str) -> list[dict[str, str]]:
    """Extract canonical tissue and disease page citations from a `UBERON...|MONDO...` context string."""
    out: list[dict[str, str]] = []
    raw = str(context_str or "").strip()
    if not raw or raw.lower() == "overall":
        return out
    parts = [p.strip() for p in raw.split("|") if p.strip()]
    for part in parts:
        upper = part.upper()
        if upper.startswith("UBERON"):
            slug = normalize_tissue_slug(part)
            out.append(make_citation(f"Tissue {slug}", tissue_url(slug, base_url=base_url), "tissue"))
        elif upper.startswith(("MONDO", "PATO", "DOID")):
            slug = normalize_disease_slug(part)
            out.append(make_citation(f"Disease {slug}", disease_url(slug, base_url=base_url), "disease"))
    return out


# ---------------------------------------------------------------------------
# 1. Status & Quota
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def genular_status_and_quota() -> dict[str, Any]:
    """Inspect active Genular CSI release metadata, live atlas counts, authentication status, and API quota."""
    client = get_mcp_client()
    auth = get_auth_context()
    base = auth["base_url"]
    try:
        overview = client.system.overview()
        quota = client.address.quota()
        key_status: dict[str, Any] = {
            "authenticated": auth["authenticated"],
            "auth_source": auth["auth_source"],
            "api_key_masked": auth["api_key_masked"],
        }
        if auth["authenticated"]:
            try:
                status_obj = client.system.validate_key()
                key_status.update(sanitize_value(status_obj.model_dump()))
            except GenularAuthError as auth_exc:
                key_status["valid"] = False
                key_status["error"] = auth_exc.message
        else:
            key_status["valid"] = False
            key_status["tier"] = "anonymous"

        prov = extract_release_provenance(overview)
        metrics = sanitize_value(overview.get("metrics") or {})
        rel = sanitize_value(overview.get("release") or {})
        citations = [
            make_citation("Genular Atlas Home", base, "page"),
            make_citation("Genular API Documentation", f"{base}/api-docs/", "documentation"),
        ]
        auth_note = None
        if not auth["authenticated"]:
            reg = register_url("genular-mcp", base_url=base)
            citations.append(make_citation("Register for Free Academic API Key", reg, "registration"))
            if auth.get("transport") == "streamable-http":
                auth_hint = "and pass it in the X-API-Key or Authorization: Bearer request header."
            else:
                auth_hint = "and set GENULAR_API_KEY in your MCP client config."
            auth_note = (
                f"Running in anonymous free-tier mode. For higher rate limits, unlimited Target Search queries, "
                f"and full multi-omic triage/restoration workflows, register for a free API key at {reg} "
                f"{auth_hint}"
            )

        rel_id = prov.get("release_id") or rel.get("release_id") or "active"
        tier_label = key_status.get("tier") or ("authenticated" if auth["authenticated"] else "anonymous")
        return build_response_envelope(
            tool="genular_status_and_quota",
            summary=f"Connected to Genular ({rel_id}); auth tier: {tier_label} ({auth['auth_source']}).",
            data={
                "release": rel,
                "metrics": metrics,
                "authentication": key_status,
                "target_search_quota": sanitize_value(quota),
                "register_url": auth["register_url"],
            },
            citations=citations,
            release_provenance=prov,
            auth_note=auth_note,
        )
    except Exception as exc:
        return format_tool_error("genular_status_and_quota", exc, base_url=base)


# ---------------------------------------------------------------------------
# 2. Gene -> Cell CSI Profile
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def search_gene_csi(
    gene: str,
    context: str = "overall",
    baseline: str = "primary",
    limit: int = 20,
    include_contexts: bool = False,
) -> dict[str, Any]:
    """Retrieve calibrated Cell Significance Index (CSI) cell-state associations for a human gene.

    Accepts an HGNC symbol (e.g. 'CD8A', 'MSLN'), NCBI Entrez Gene ID (e.g. '925'),
    or Ensembl Gene ID (e.g. 'ENSG00000153563'). Returns calibrated posterior probability P(valid),
    CSI score, FDR q, Cliff's delta, prevalence, and replication class (A to D) with clickable links.
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        resolved = client.genes.resolve_gene(gene)
        entrez_id = int(resolved.get("ncbi_gene_id") or 0)
        symbol = str(resolved.get("symbol") or gene).strip().upper()
        query_id: int | str = entrez_id if entrez_id > 0 else symbol
        lim = _clamp_int(limit, 1, 100)

        df = client.genes.associations(
            query_id,
            context=context,
            baseline=baseline,
            limit=lim,
        )
        prov = extract_release_provenance(df)
        preferred_cols = [
            "cell_id",
            "cell_name",
            "context",
            "context_label",
            "score",
            "calibratedProbability",
            "confidenceClass",
            "evidenceTier",
            "q",
            "cliffDelta",
            "log2FoldChange",
            "prevalenceTarget",
            "prevalenceBaseline",
            "nTargetSourceClusters",
            "baselineMode",
            "artifactClass",
        ]
        rows = df_to_records(df, columns=preferred_cols, limit=lim)

        citations: list[dict[str, str]] = [
            make_citation(
                f"{symbol} Gene Page",
                gene_url(entrez_id if entrez_id > 0 else symbol, base_url=base),
                "gene",
            )
        ]
        citations.extend(_context_citations(context, base_url=base))
        for r in rows[:10]:
            cid = str(r.get("cell_id") or "").strip()
            cname = str(r.get("cell_name") or cid).strip()
            if cid:
                c_slug = normalize_cell_slug(cid)
                r["cell_url"] = cell_url(c_slug, base_url=base)
                citations.append(make_citation(f"{cname} ({c_slug})", r["cell_url"], "cell"))

        contexts_list: list[dict[str, Any]] = []
        if include_contexts and entrez_id > 0:
            try:
                ctx_df = client.genes.contexts(entrez_id, baseline=baseline, as_dataframe=True)
                if isinstance(ctx_df, pd.DataFrame):
                    contexts_list = df_to_records(ctx_df, limit=25)
            except Exception:
                contexts_list = []

        class_counts: dict[str, int] = {}
        for r in rows:
            cls = str(r.get("confidenceClass") or "unclassified")
            class_counts[cls] = class_counts.get(cls, 0) + 1

        top_desc = (
            f"Top cell state: {rows[0].get('cell_name')} (CSI={rows[0].get('score')}, Class {rows[0].get('confidenceClass')})"
            if rows
            else (
                "No calibrated CSI cell-state associations in the active release "
                "(loci without a mapped Ensembl single-cell gene model or below scoring thresholds are not quantified; "
                "see the Gene Page for genomic coordinates and neighboring genes)."
            )
        )
        data: dict[str, Any] = {
            "gene": {
                **sanitize_value(resolved),
                "url": gene_url(entrez_id if entrez_id > 0 else symbol, base_url=base),
            },
            "query": {"context": context, "baseline": baseline, "limit": lim},
            "returned_count": len(rows),
            "confidence_class_counts": class_counts,
            "associations": rows,
        }
        if include_contexts:
            data["available_contexts"] = contexts_list

        return build_response_envelope(
            tool="search_gene_csi",
            summary=f"{symbol} (NCBI {entrez_id or 'N/A'}) returned {len(rows)} CSI associations in context '{context}'. {top_desc}",
            data=data,
            citations=citations,
            release_provenance=prov,
        )
    except Exception as exc:
        return format_tool_error("search_gene_csi", exc, base_url=base)


# ---------------------------------------------------------------------------
# 3. Cell -> Marker Genes & Anchors
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def get_cell_markers(
    cell: str,
    context: str = "overall",
    baseline: str = "primary",
    direction: str = "top",
    limit: int = 25,
    exclude_housekeeping: bool = True,
    include_anchors: bool = True,
) -> dict[str, Any]:
    """Retrieve evidence-tiered CSI marker genes and identity anchors for any human Cell Ontology type.

    Accepts a Cell Ontology ID (e.g. 'CL0000625', 'CL:0000907') or natural cell name
    (e.g. 'CD8-positive, alpha-beta T cell', 'B cell'). Direction can be 'top', 'bottom', or 'both'.
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        dir_clean = str(direction or "top").strip().lower()
        if dir_clean not in {"top", "bottom", "both"}:
            raise GenularValidationError("direction must be 'top', 'bottom', or 'both'.")
        lim = _clamp_int(limit, 1, 100)
        cid = normalize_cell_slug(client.cells.resolve_cell_id(cell))

        df = client.cells.markers(
            cid,
            context=context,
            baseline=baseline,
            limit=lim,
            exclude_housekeeping=exclude_housekeeping,
            direction=dir_clean,
            as_dataframe=True,
        )
        assert isinstance(df, pd.DataFrame)
        prov = extract_release_provenance(df)
        marker_cols = [
            "symbol",
            "geneID",
            "ncbi_gene_id",
            "name",
            "score",
            "calibratedProbability",
            "confidenceClass",
            "evidenceTier",
            "q",
            "cliffDelta",
            "direction",
            "ensembl_id",
        ]
        if dir_clean == "both" and not df.empty and "direction" in df.columns:
            pos_df = df[df["direction"] == "positive"]
            dep_df = df[df["direction"] == "depleted"]
            markers = df_to_records(pos_df, columns=marker_cols, limit=lim) + df_to_records(
                dep_df, columns=marker_cols, limit=lim
            )
        else:
            markers = df_to_records(df, columns=marker_cols, limit=lim)

        anchors: list[dict[str, Any]] = []
        if include_anchors:
            try:
                anc_df = client.cells.anchors(cid, context=context, baseline=baseline, limit=10, as_dataframe=True)
                if isinstance(anc_df, pd.DataFrame):
                    anchors = df_to_records(anc_df, limit=10)
            except Exception:
                anchors = []

        c_url = cell_url(cid, base_url=base)
        citations: list[dict[str, str]] = [make_citation(f"Cell Profile {cid}", c_url, "cell")]
        citations.extend(_context_citations(context, base_url=base))

        for m in markers:
            gid = m.get("ncbi_gene_id") or m.get("geneID") or m.get("symbol")
            sym = str(m.get("symbol") or gid or "").strip()
            if gid:
                g_url = gene_url(gid, base_url=base)
                m["gene_url"] = g_url
                if len(citations) < 12 and sym:
                    citations.append(make_citation(sym, g_url, "gene"))

        for a in anchors:
            gid = a.get("ncbi_gene_id") or a.get("geneID") or a.get("symbol")
            if gid:
                a["gene_url"] = gene_url(gid, base_url=base)

        top_syms = ", ".join(str(m.get("symbol")) for m in markers[:5] if m.get("symbol"))
        return build_response_envelope(
            tool="get_cell_markers",
            summary=f"Retrieved {len(markers)} {dir_clean} CSI markers for {cid} in '{context}'"
            + (f" (top: {top_syms})." if top_syms else "."),
            data={
                "cell_id": cid,
                "cell_url": c_url,
                "query": {
                    "input": cell,
                    "context": context,
                    "baseline": baseline,
                    "direction": dir_clean,
                    "exclude_housekeeping": exclude_housekeeping,
                },
                "markers": markers,
                "anchors": anchors,
            },
            citations=citations,
            release_provenance=prov,
        )
    except Exception as exc:
        return format_tool_error("get_cell_markers", exc, base_url=base)


# ---------------------------------------------------------------------------
# 4. Whole-Body 12-Organ Target Safety Audit
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def check_organ_safety(
    gene: str,
    protected_organs: list[str] | None = None,
    drilldown_organ: str | None = None,
    drilldown_limit: int = 15,
) -> dict[str, Any]:
    """Audit healthy solid-organ off-tumor liability for a gene target across 12 human organ systems.

    Uses Cell Ontology parenchymal gating, smooth biological prevalence, and ambient-RNA filtering
    to evaluate CAR-T / ADC / bispecific on-target off-tumor risk and synthesize 2-gene AND/NOT
    rescue logic gates. Optionally drills down into cell types inside a specific `drilldown_organ`
    (e.g. 'lung_respiratory', 'brain_cns', 'heart_cardiovascular', 'liver_hepatobiliary', 'kidney_renal').
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        raw = client.address.audit_gene_safety(gene, protected_organs=protected_organs)
        prov = extract_release_provenance(raw)
        resolved_gene = ((raw.get("resolved") or {}).get("gene")) or {}
        entrez_id = int(resolved_gene.get("ncbi_gene_id") or 0)
        symbol = str(resolved_gene.get("symbol") or gene).strip().upper()
        verdict = raw.get("verdict") if isinstance(raw.get("verdict"), dict) else {}
        csi_clean = raw.get("csi_clean") if isinstance(raw.get("csi_clean"), dict) else {}

        organ_map_raw = csi_clean.get("organ_safety_map") or {}
        organ_summary: dict[str, Any] = {}
        if isinstance(organ_map_raw, dict):
            for org_id, entry in organ_map_raw.items():
                if isinstance(entry, dict):
                    trimmed_org = pick_keys(
                        entry,
                        [
                            "label",
                            "short_label",
                            "status",
                            "risk_pct",
                            "risk_score",
                            "n_high_hits",
                            "n_hits",
                            "protected",
                            "clinical_risk_note",
                            "paralog_warning",
                            "anucleate_blood_liability",
                            "risk_level",
                            "safety_pct",
                            "leak_pct",
                        ],
                    )
                    if isinstance(entry.get("top_hit"), dict):
                        trimmed_org["top_hit"] = pick_keys(
                            entry["top_hit"],
                            [
                                "cell_id",
                                "cell_name",
                                "tissue_id",
                                "tissue_label",
                                "csi_score",
                                "bio_prev_pct",
                                "score",
                                "hazard_driver",
                            ],
                        )
                    organ_summary[str(org_id)] = trimmed_org
                else:
                    organ_summary[str(org_id)] = sanitize_value(entry)

        healthy_liabilities = [
            pick_keys(
                row,
                [
                    "cell_id",
                    "cell_name",
                    "tissue_id",
                    "tissue_label",
                    "organ_id",
                    "csi_score",
                    "prevalence_target",
                    "prevalence_pct",
                    "risk_pct",
                    "confidence_class",
                    "evidence_tier",
                ],
            )
            for row in (csi_clean.get("top_healthy_liabilities") or [])[:10]
            if isinstance(row, dict)
        ]

        disease_indications = [
            pick_keys(
                row,
                [
                    "cell_id",
                    "cell_name",
                    "cell_role",
                    "tissue_id",
                    "tissue_label",
                    "disease_id",
                    "disease_label",
                    "csi_score",
                    "prevalence_target",
                    "prevalence_pct",
                    "confidence_class",
                    "evidence_tier",
                ],
            )
            for row in (csi_clean.get("top_disease_indications") or [])[:8]
            if isinstance(row, dict)
        ]

        drilldown_rows: list[dict[str, Any]] = []
        if drilldown_organ and str(drilldown_organ).strip():
            dd = client.address.organ_drilldown(symbol, str(drilldown_organ).strip(), as_dataframe=True)
            if isinstance(dd, pd.DataFrame):
                drilldown_rows = df_to_records(dd, limit=_clamp_int(drilldown_limit, 1, 50))
                for drow in drilldown_rows:
                    dcid = str(drow.get("cell_id") or "").strip()
                    if dcid:
                        drow["cell_url"] = cell_url(normalize_cell_slug(dcid), base_url=base)
                    dtid = str(drow.get("tissue_id") or "").strip()
                    if dtid:
                        drow["tissue_url"] = tissue_url(normalize_tissue_slug(dtid), base_url=base)

        g_url = gene_url(entrez_id if entrez_id > 0 else symbol, base_url=base)
        citations: list[dict[str, str]] = [make_citation(f"{symbol} Gene Page", g_url, "gene")]

        rescue_gate = csi_clean.get("rescue_gate") if isinstance(csi_clean.get("rescue_gate"), dict) else {}
        partner_sym, partner_id = _extract_gene_ref(rescue_gate.get("partner_gene"))
        if partner_sym or partner_id:
            citations.append(
                make_citation(
                    f"{partner_sym or partner_id} (Rescue Partner)",
                    gene_url(partner_id or partner_sym, base_url=base),
                    "gene",
                )
            )
        rescue_icar = csi_clean.get("rescue_icar") if isinstance(csi_clean.get("rescue_icar"), dict) else {}
        icar_sym, icar_id = _extract_gene_ref(rescue_icar.get("gene_b"))
        if (icar_sym or icar_id) and icar_sym != partner_sym:
            citations.append(
                make_citation(
                    f"{icar_sym or icar_id} (iCAR Safety Brake)",
                    gene_url(icar_id or icar_sym, base_url=base),
                    "gene",
                )
            )

        surface_alts_raw = csi_clean.get("surface_alternatives") or verdict.get("surface_alternatives") or []
        surface_alternatives = [
            _trim_gene_node(sa, base_url=base)
            for sa in surface_alts_raw[:6]
            if isinstance(sa, dict)
        ]
        for sa in surface_alternatives[:4]:
            sa_sym, sa_id = _extract_gene_ref(sa)
            if sa_sym or sa_id:
                citations.append(
                    make_citation(
                        f"{sa_sym or sa_id} (Surface Proxy)",
                        gene_url(sa_id or sa_sym, base_url=base),
                        "gene",
                    )
                )

        for row in healthy_liabilities[:6]:
            cid = str(row.get("cell_id") or "").strip()
            if cid:
                c_slug = normalize_cell_slug(cid)
                row["cell_url"] = cell_url(c_slug, base_url=base)
                citations.append(make_citation(f"{row.get('cell_name') or c_slug}", row["cell_url"], "cell"))
            tid = str(row.get("tissue_id") or "").strip()
            if tid:
                t_slug = normalize_tissue_slug(tid)
                row["tissue_url"] = tissue_url(t_slug, base_url=base)
                citations.append(make_citation(f"{row.get('tissue_label') or t_slug}", row["tissue_url"], "tissue"))

        summary_sentence = str(verdict.get("summary_sentence") or "").strip()
        if not summary_sentence:
            summary_sentence = (
                f"Safety audit for {symbol}: status={verdict.get('status', 'unknown')}, "
                f"single_gene_safety={verdict.get('single_gene_safety_pct')}%, "
                f"recommended_gate={verdict.get('recommended_expression') or 'single'}."
            )

        data: dict[str, Any] = {
            "gene": {**sanitize_value(resolved_gene), "url": g_url},
            "verdict": pick_keys(
                verdict,
                [
                    "status",
                    "single_gene_safe",
                    "single_gene_verdict",
                    "recommended_gate_type",
                    "recommended_expression",
                    "target_coverage_pct",
                    "target_coverage_bounds_pct",
                    "single_gene_coverage_pct",
                    "pan_organ_safety_pct",
                    "single_gene_safety_pct",
                    "rescue_safety_pct",
                    "max_vital_leak_pct",
                    "n_protected_high_hits",
                    "n_suppressed_ghosts",
                    "compartment",
                    "anucleate_blood_liability",
                    "summary_sentence",
                    "feasibility",
                ],
            ),
            "organ_safety_map": organ_summary,
            "rescue_gate": _trim_gate_candidate(rescue_gate, base_url=base),
            "rescue_icar": _trim_gate_candidate(rescue_icar, base_url=base),
            "surface_alternatives": surface_alternatives,
            "top_healthy_liabilities": healthy_liabilities,
            "top_disease_indications": disease_indications,
            "hidden_low_csi_liabilities": sanitize_value((raw.get("hidden_low_csi_liabilities") or [])[:5]),
            "anucleate_blood_liability": sanitize_value(raw.get("anucleate_blood_liability") or verdict.get("anucleate_blood_liability")),
            "method_comparison": sanitize_value(raw.get("method_comparison") or {}),
            "safety_model_caveats": sanitize_value(raw.get("safety_model_caveats") or {}),
            "paralog_safety": sanitize_value(raw.get("paralog_safety") or {}),
            "quota": sanitize_value(raw.get("quota") or {}),
        }
        if drilldown_organ:
            data["organ_drilldown"] = {"organ_id": drilldown_organ, "rows": drilldown_rows}

        return build_response_envelope(
            tool="check_organ_safety",
            summary=summary_sentence,
            data=data,
            citations=citations,
            release_provenance=prov,
        )
    except Exception as exc:
        return format_tool_error("check_organ_safety", exc, base_url=base)


# ---------------------------------------------------------------------------
# 5. Surface Logic Gate & Antibody Panel Designer
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def design_surface_logic_gate(
    cell: str | None = None,
    query: str | None = None,
    mode: str = "therapeutic",
    context: str = "overall",
    protected_organs: list[str] | None = None,
    panel_size: int = 8,
    panel_submode: str = "facs",
) -> dict[str, Any]:
    """Design 1-gene or 2-gene (AND / NOT) cell-surface therapeutic logic gates or FACS/CITE-seq panels.

    Provide either `cell` (Cell Ontology ID or cell name, e.g. 'CL0000907' or 'B cell') or a natural-language
    `query` (e.g. 'CAR-T targeting plasma cells sparing brain and heart'). Set `mode='therapeutic'` for
    CAR-T/ADC logic gates or `mode='panel'` for surface-verified antibody panels.
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        mode_clean = str(mode or "therapeutic").strip().lower()
        if mode_clean not in {"therapeutic", "panel"}:
            raise GenularValidationError("mode must be 'therapeutic' or 'panel'.")
        if not cell and not query:
            raise GenularValidationError("Provide either `cell` (Cell Ontology ID or name) or `query`.")

        resolved_cell_id: str | None = None
        if cell and str(cell).strip():
            resolved_cell_id = normalize_cell_slug(client.cells.resolve_cell_id(cell))

        if mode_clean == "panel":
            raw = client.address.design_panel(
                cell_id=resolved_cell_id,
                query=query,
                context=context if context != "overall" else None,
                panel_size=_clamp_int(panel_size, 3, 20),
                panel_submode=panel_submode,
            )
        else:
            raw = client.address.design_therapeutic_gate(
                cell_id=resolved_cell_id,
                query=query,
                context=context,
                protected_organs=protected_organs,
            )

        prov = extract_release_provenance(raw)
        resolved = raw.get("resolved") if isinstance(raw.get("resolved"), dict) else {}
        verdict = raw.get("verdict") if isinstance(raw.get("verdict"), dict) else {}
        csi_clean = raw.get("csi_clean") if isinstance(raw.get("csi_clean"), dict) else {}

        target_cid = (
            resolved_cell_id
            or ((resolved.get("cell") or {}).get("cell_id") if isinstance(resolved.get("cell"), dict) else None)
            or resolved.get("hint_cell_id")
        )
        citations: list[dict[str, str]] = []
        if target_cid:
            c_slug = normalize_cell_slug(str(target_cid))
            citations.append(make_citation(f"Target Cell {c_slug}", cell_url(c_slug, base_url=base), "cell"))
        citations.extend(_context_citations(context, base_url=base))

        # Collect top gene references from winner/gates/panel to emit canonical Gene Page citations
        mentioned_genes: dict[str, int | None] = {}

        def _remember_gene(ref: Any) -> None:
            sym, eid = _extract_gene_ref(ref)
            if sym and (sym not in mentioned_genes or (mentioned_genes[sym] is None and eid is not None)):
                mentioned_genes[sym] = eid

        for candidate_block in (
            csi_clean.get("winner"),
            csi_clean.get("best_single"),
            csi_clean.get("best_and"),
            csi_clean.get("best_and_not"),
        ):
            if isinstance(candidate_block, dict):
                _remember_gene(candidate_block)
                for gk in ("gene", "gene_a", "gene_b", "gene_c", "partner_gene"):
                    _remember_gene(candidate_block.get(gk))

        panel_markers = (
            csi_clean.get("panel_markers")
            or csi_clean.get("panel")
            or csi_clean.get("markers")
            or raw.get("panel_markers")
            or raw.get("panel")
            or []
        )
        if isinstance(panel_markers, list):
            for pm in panel_markers[:10]:
                _remember_gene(pm)

        for sym, eid in list(mentioned_genes.items())[:8]:
            citations.append(make_citation(f"{sym} Gene Page", gene_url(eid or sym, base_url=base), "gene"))

        summary = str(verdict.get("summary_sentence") or "").strip()
        if not summary:
            rec_expr = verdict.get("recommended_expression") or ", ".join(list(mentioned_genes.keys())[:4]) or "computed"
            summary = f"Compiled Genular {mode_clean} surface specification: {rec_expr}."

        organ_map_compact: dict[str, Any] = {}
        raw_omap = csi_clean.get("organ_safety_map")
        if isinstance(raw_omap, dict):
            for oid, entry in raw_omap.items():
                if isinstance(entry, dict):
                    organ_map_compact[str(oid)] = pick_keys(
                        entry,
                        ["label", "status", "risk_pct", "safety_pct", "protected", "n_high_hits"],
                    )

        data: dict[str, Any] = {
            "mode": mode_clean,
            "resolved": sanitize_value(resolved.get("processed_query") or resolved),
            "verdict": sanitize_value(verdict),
            "winner": _trim_gate_candidate(csi_clean.get("winner"), base_url=base),
            "best_single": _trim_gate_candidate(csi_clean.get("best_single"), base_url=base),
            "best_and": _trim_gate_candidate(csi_clean.get("best_and"), base_url=base),
            "best_or": _trim_gate_candidate(csi_clean.get("best_or"), base_url=base),
            "best_and_not": _trim_gate_candidate(csi_clean.get("best_and_not"), base_url=base),
            "best_three_gene": _trim_gate_candidate(csi_clean.get("best_three_gene"), base_url=base),
            "top_singles": [_trim_gate_candidate(x, base_url=base) for x in (csi_clean.get("top_singles") or [])[:5]],
            "top_and_gates": [_trim_gate_candidate(x, base_url=base) for x in (csi_clean.get("top_and_gates") or [])[:5]],
            "organ_safety_map": organ_map_compact,
            "quota": sanitize_value(raw.get("quota") or {}),
        }
        if mode_clean == "panel" and panel_markers:
            data["panel_markers"] = [_trim_gene_node(pm, base_url=base) for pm in panel_markers[:20]]

        return build_response_envelope(
            tool="design_surface_logic_gate",
            summary=summary,
            data=data,
            citations=citations,
            release_provenance=prov,
        )
    except Exception as exc:
        return format_tool_error("design_surface_logic_gate", exc, base_url=base)


# ---------------------------------------------------------------------------
# 6. Marker List Audit, ID Harmonization & Cell Identity Prediction
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def audit_marker_list(
    genes: list[str],
    ranking_mode: str = "balanced",
    context: str = "overall",
    baseline: str = "primary",
    top_cells: int = 10,
) -> dict[str, Any]:
    """Audit a list of up to 250 single-cell marker or candidate genes against Genular CSI baselines.

    Accepts HGNC symbols, obsolete aliases (e.g. 'CD20', 'HER2', 'C10orf54'), Ensembl IDs,
    Entrez IDs, UniProt IDs, or Excel-mangled gene dates ('1-Mar', '2-Sep').
    Separates replicated Class A/B markers from Class D/exploratory candidates, predicts human cell
    identities, and when authenticated with GENULAR_API_KEY also runs full multi-omic triage
    (12-organ safety, clinical drugs, ClinGen/ClinVar, and FDR-ranked cell convergence).
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        clean = [str(g).strip() for g in (genes or []) if str(g).strip()]
        if not clean:
            raise GenularValidationError("Provide at least one gene or marker identifier.")
        if len(clean) > 250:
            raise GenularValidationError("audit_marker_list accepts at most 250 identifiers per call.")
        if ranking_mode not in {"balanced", "therapeutic_target", "clinical_genetics", "biomarker"}:
            raise GenularValidationError(
                "ranking_mode must be 'balanced', 'therapeutic_target', 'clinical_genetics', or 'biomarker'."
            )
        top_n = _clamp_int(top_cells, 1, 30)

        auth_note: str | None = None
        harmonized_rows: list[dict[str, Any]] = []
        harmonize_summary: dict[str, Any] = {}
        triage_rows: list[dict[str, Any]] = []
        convergence_rows: list[dict[str, Any]] = []
        unmapped: list[str] = []
        prov: dict[str, Any] = {}
        canonical_symbols: list[str] = []
        full_triage_available = False

        try:
            harm_df = client.genes.harmonize(clean, fix_excel_dates=True, include_mane=False, as_dataframe=True)
            assert isinstance(harm_df, pd.DataFrame)
            prov = extract_release_provenance(harm_df)
            harmonize_summary = sanitize_value(harm_df.attrs.get("harmonize_summary") or {})
            harmonized_rows = df_to_records(
                harm_df,
                columns=[
                    "input",
                    "status",
                    "matched_via",
                    "ncbi_gene_id",
                    "symbol",
                    "ensembl_id",
                    "has_csi",
                ],
                limit=250,
            )
            for row in harmonized_rows:
                sym = str(row.get("symbol") or "").strip().upper()
                if sym and sym not in canonical_symbols:
                    canonical_symbols.append(sym)
                elif row.get("status") == "unmapped" and row.get("input"):
                    unmapped.append(str(row["input"]))

            triage_res = client.genes.triage(
                canonical_symbols or clean,
                ranking_mode=ranking_mode,
                include_convergence=True,
            )
            if isinstance(triage_res, dict):
                df_g = triage_res.get("genes")
                df_c = triage_res.get("cell_convergence")
                if isinstance(df_g, pd.DataFrame):
                    prov = prov or extract_release_provenance(df_g)
                    triage_rows = df_to_records(df_g, limit=50)
                if isinstance(df_c, pd.DataFrame):
                    convergence_rows = df_to_records(df_c, limit=top_n)
                for u in triage_res.get("unmapped") or []:
                    if str(u) not in unmapped:
                        unmapped.append(str(u))
            full_triage_available = True
        except GenularAuthError:
            # Graceful anonymous fallback: validate symbols + search CSI top hits + VCD cell prediction
            reg = register_url("genular-mcp", base_url=base)
            auth_note = (
                f"Anonymous preview mode: showing CSI marker audit and cell-identity prediction. "
                f"Set GENULAR_API_KEY (free academic registration at {reg}) to unlock full ID harmonization, "
                f"Excel-date rescue, multi-omic ClinGen/ClinVar/drug triage, and organ-safety prioritization."
            )
            canonical_symbols = list(dict.fromkeys(g.upper() for g in clean))
            search_df = client.genes.search(
                canonical_symbols[:100],
                query_fields=["symbol"],
                exclude_fields=["variants", "publications", "proteins"],
                context=context,
                baseline=baseline,
                csi_limit=5,
                limit=min(100, len(canonical_symbols)),
                as_dataframe=True,
            )
            assert isinstance(search_df, pd.DataFrame)
            prov = extract_release_provenance(search_df)
            triage_rows = df_to_records(search_df, limit=100)
            matched_syms = {str(r.get("symbol") or "").upper() for r in triage_rows}
            unmapped = [s for s in canonical_symbols if s not in matched_syms]

        # Predict human cell identity via VCD vector projection
        pred_rows: list[dict[str, Any]] = []
        vcd_input = canonical_symbols[:250] or [g.upper() for g in clean[:250]]
        if vcd_input:
            try:
                pred_df = client.vcd.predict_cell_identity(
                    vcd_input,
                    context=context,
                    baseline=baseline,
                    limit=top_n,
                    as_dataframe=True,
                )
                if isinstance(pred_df, pd.DataFrame):
                    prov = prov or extract_release_provenance(pred_df)
                    pred_rows = df_to_records(
                        pred_df,
                        columns=[
                            "cell_id",
                            "cell_name",
                            "association_score",
                            "calibrated_probability",
                            "confidence_class",
                            "fdr_q",
                            "coverage",
                            "matched_gene_count",
                            "matched_markers",
                            "rank_score",
                        ],
                        limit=top_n,
                    )
            except Exception:
                pred_rows = []

        # Partition markers into replicated (Class A/B) vs exploratory/Class D/unscored
        replicated_ab: list[str] = []
        provisional_or_d: list[str] = []
        for row in triage_rows:
            sym = str(row.get("symbol") or "").strip()
            cls = str(row.get("top_confidence_class") or row.get("confidence_class") or row.get("peak_confidence_class") or "").upper()
            gid = row.get("ncbi_gene_id") or sym
            if gid:
                row["gene_url"] = gene_url(gid, base_url=base)
            if sym:
                if cls in {"A", "B"}:
                    replicated_ab.append(sym)
                else:
                    provisional_or_d.append(sym)

        citations: list[dict[str, str]] = [
            make_citation("Genular Cohort Analysis", cohort_analysis_url(base_url=base), "cohort")
        ]
        for p in pred_rows[:6]:
            cid = str(p.get("cell_id") or "").strip()
            if cid:
                c_slug = normalize_cell_slug(cid)
                p["cell_url"] = cell_url(c_slug, base_url=base)
                citations.append(make_citation(f"{p.get('cell_name') or c_slug} ({c_slug})", p["cell_url"], "cell"))
        for c_row in convergence_rows[:5]:
            cid = str(c_row.get("cell_id") or "").strip()
            if cid:
                c_slug = normalize_cell_slug(cid)
                c_row["cell_url"] = cell_url(c_slug, base_url=base)
                citations.append(make_citation(f"{c_row.get('cell_name') or c_slug} ({c_slug})", c_row["cell_url"], "cell"))
        for row in triage_rows[:6]:
            sym = str(row.get("symbol") or "").strip()
            g_url = row.get("gene_url")
            if sym and g_url:
                citations.append(make_citation(sym, str(g_url), "gene"))

        top_pred = (
            f"Top predicted cell identity: {pred_rows[0].get('cell_name')} ({pred_rows[0].get('cell_id')}, "
            f"CSI={pred_rows[0].get('association_score')}, Class {pred_rows[0].get('confidence_class')})."
            if pred_rows
            else "No cell identity prediction available."
        )
        return build_response_envelope(
            tool="audit_marker_list",
            summary=(
                f"Audited {len(clean)} input identifiers ({len(triage_rows)} resolved, "
                f"{len(replicated_ab)} Class A/B replicated, {len(unmapped)} unmapped). {top_pred}"
            ),
            data={
                "mode": "full_multiomic_triage" if full_triage_available else "anonymous_csi_audit",
                "input_count": len(clean),
                "replicated_class_ab_markers": replicated_ab,
                "other_or_exploratory_markers": provisional_or_d,
                "unmapped_identifiers": unmapped,
                "predicted_cell_identities": pred_rows,
                "gene_audit": triage_rows,
                "cell_convergence": convergence_rows,
                "harmonization_summary": harmonize_summary,
                "harmonized_inputs": harmonized_rows[:50] if harmonized_rows else [],
            },
            citations=citations,
            release_provenance=prov,
            auth_note=auth_note,
        )
    except Exception as exc:
        return format_tool_error("audit_marker_list", exc, base_url=base)


# ---------------------------------------------------------------------------
# 7. Drug Single-Cell Target & Safety Profile
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def get_drug_single_cell_profile(
    drug: str,
    conc_nm: float | None = None,
    pC: float | None = None,
) -> dict[str, Any]:
    """Retrieve a drug's single-cell target CSI profile, 12-organ parenchymal safety, and restoration matches.

    Accepts a ChEMBL ID (e.g. 'CHEMBL941', 'CHEMBL3545233') or drug name (e.g. 'imatinib', 'rituximab').
    Optionally simulates Hill target occupancy and 12-organ hazard at a custom concentration (`conc_nm`
    or negative log molar `pC`, requiring a free GENULAR_API_KEY).
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        raw_input = str(drug or "").strip()
        if not raw_input:
            raise GenularValidationError("Provide a ChEMBL ID (e.g. 'CHEMBL941') or drug name (e.g. 'imatinib').")

        if _CHEMBL_RE.match(raw_input):
            chembl_id = raw_input.upper()
        else:
            df_drugs = client.therapeutics.list_drugs(search=raw_input, per_page=5, as_dataframe=True)
            assert isinstance(df_drugs, pd.DataFrame)
            if df_drugs.empty:
                raise GenularNotFoundError(f"No drug matching '{raw_input}' was found in Genular Therapeutics.")
            # Prefer exact case-insensitive name match when available
            chembl_id = ""
            for _, row in df_drugs.iterrows():
                if str(row.get("name") or "").strip().lower() == raw_input.lower():
                    chembl_id = str(row.get("chembl_id") or "").strip().upper()
                    break
            if not chembl_id:
                chembl_id = str(df_drugs.iloc[0].get("chembl_id") or "").strip().upper()
            if not chembl_id:
                raise GenularNotFoundError(f"Could not resolve a ChEMBL ID for '{raw_input}'.")

        profile = client.therapeutics.drug_profile(chembl_id)
        prov = extract_release_provenance(profile)
        d_name = str(profile.get("name") or chembl_id)
        d_url = drug_url(chembl_id, base_url=base)

        citations: list[dict[str, str]] = [make_citation(f"{d_name} ({chembl_id})", d_url, "drug")]

        targets_out: list[dict[str, Any]] = []
        for t in (profile.get("targets") or [])[:15]:
            if not isinstance(t, dict):
                continue
            item = pick_keys(
                t,
                [
                    "symbol",
                    "ncbi_gene_id",
                    "action_type",
                    "action_sign",
                    "is_mechanism",
                    "pchembl",
                    "potency_source",
                    "top_vital_cell",
                ],
            )
            gid = item.get("ncbi_gene_id") or item.get("symbol")
            if gid:
                g_url = gene_url(gid, base_url=base)
                item["gene_url"] = g_url
                if len(citations) < 10 and item.get("symbol"):
                    citations.append(make_citation(str(item["symbol"]), g_url, "gene"))
            targets_out.append(item)

        restorations_out: list[dict[str, Any]] = []
        for r in (profile.get("top_restoration_matches") or [])[:8]:
            if not isinstance(r, dict):
                continue
            item = sanitize_value(r)
            did = str(r.get("disease_id") or "").strip()
            if did:
                item["disease_url"] = disease_url(did, base_url=base)
                if len(citations) < 14:
                    citations.append(make_citation(str(r.get("disease_label") or normalize_disease_slug(did)), item["disease_url"], "disease"))
            restorations_out.append(item)

        auth_note: str | None = None
        custom_dose_sim: dict[str, Any] | None = None
        if conc_nm is not None or pC is not None:
            try:
                custom_dose_sim = sanitize_value(
                    client.therapeutics.simulate_dose(chembl_id, conc_nm=conc_nm, pC=pC)
                )
            except GenularAuthError:
                reg = register_url("genular-mcp", base_url=base)
                auth_note = (
                    f"Custom Hill dose simulation requires a personal GENULAR_API_KEY. "
                    f"Register for a free academic key at {reg} to unlock dose simulation and all drug targets."
                )

        access_info = profile.get("access") if isinstance(profile.get("access"), dict) else {}
        if not auth_note and access_info and not access_info.get("authenticated", True):
            reg = register_url("genular-mcp", base_url=base)
            auth_note = (
                f"Anonymous preview returned for {d_name} ({chembl_id}). "
                f"Set GENULAR_API_KEY (free academic registration at {reg}) to unlock full target lists and custom Hill dose simulation."
            )

        data: dict[str, Any] = {
            "drug": {
                **pick_keys(
                    profile,
                    [
                        "chembl_id",
                        "name",
                        "molecule_type",
                        "max_phase",
                        "is_approved",
                        "first_approval",
                        "first_in_class",
                        "black_box_warning",
                        "withdrawn_flag",
                        "atc_l1_label",
                        "atc_l2_label",
                        "primary_action_type",
                        "primary_mechanisms",
                        "n_mech_targets",
                        "n_total_targets",
                    ],
                ),
                "url": d_url,
            },
            "safety_summary": sanitize_value(profile.get("safety_summary") or {}),
            "targets": targets_out,
            "top_restoration_matches": restorations_out,
            "indications": sanitize_value((profile.get("indications") or [])[:10]),
            "paralog_risks": sanitize_value((profile.get("paralog_risks") or [])[:5]),
            "access": sanitize_value(access_info),
        }
        if custom_dose_sim is not None:
            data["custom_dose_simulation"] = custom_dose_sim

        return build_response_envelope(
            tool="get_drug_single_cell_profile",
            summary=(
                f"{d_name} ({chembl_id}, Phase {profile.get('max_phase')}, "
                f"{profile.get('n_total_targets', len(targets_out))} mapped targets): "
                f"retrieved single-cell target CSI and 12-organ safety profile."
            ),
            data=data,
            citations=citations,
            release_provenance=prov,
            auth_note=auth_note,
        )
    except Exception as exc:
        return format_tool_error("get_drug_single_cell_profile", exc, base_url=base)


# ---------------------------------------------------------------------------
# 8. Same-Organ Disease-to-Health State Restoration
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def find_disease_restoration_drugs(
    disease: str,
    tissue_id: str | None = None,
    cell_id: str | None = None,
    min_phase: float = 0.0,
    max_drugs: int = 15,
) -> dict[str, Any]:
    """Identify same-organ Disease-to-Health State Restoration drug candidates and disease-altered CSI cell states.

    Accepts a MONDO/DOID ID (e.g. 'MONDO:0005101', 'MONDO0005812') or disease name (e.g. 'ulcerative colitis',
    'influenza'). Optionally filters by `tissue_id` (UBERON ID) and `cell_id` (Cell Ontology ID).
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        raw_input = str(disease or "").strip()
        if not raw_input:
            raise GenularValidationError("Provide a disease ID (e.g. 'MONDO:0005101') or disease name.")

        if _DISEASE_ID_RE.match(raw_input):
            did_clean = raw_input.upper().replace(":", "")
            disease_label = normalize_disease_slug(raw_input)
        else:
            df_d = client.diseases.search(query=raw_input, limit=5, as_dataframe=True)
            assert isinstance(df_d, pd.DataFrame)
            if df_d.empty:
                raise GenularNotFoundError(f"No disease matching '{raw_input}' was found in Genular.")
            first = df_d.iloc[0]
            did_raw = str(first.get("disease_id") or first.get("id") or first.get("cleanId") or "").strip()
            did_clean = did_raw.upper().replace(":", "")
            disease_label = str(first.get("label") or first.get("name") or raw_input)
            if not did_clean:
                raise GenularNotFoundError(f"Could not resolve a canonical disease ID for '{raw_input}'.")

        did_url_slug = normalize_disease_slug(did_clean)
        d_url = disease_url(did_url_slug, base_url=base)
        citations: list[dict[str, str]] = [make_citation(f"{disease_label} ({did_url_slug})", d_url, "disease")]

        resolved_cell_id = normalize_cell_slug(client.cells.resolve_cell_id(cell_id)) if cell_id else None
        resolved_tissue = normalize_tissue_slug(tissue_id) if tissue_id else None
        if resolved_tissue:
            citations.append(make_citation(f"Tissue {resolved_tissue}", tissue_url(resolved_tissue, base_url=base), "tissue"))
        if resolved_cell_id:
            citations.append(make_citation(f"Cell {resolved_cell_id}", cell_url(resolved_cell_id, base_url=base), "cell"))

        details = client.diseases.details(did_clean, limit=15)
        prov = extract_release_provenance(details)
        if details.get("label"):
            disease_label = str(details["label"])

        top_genes = [
            pick_keys(g, ["ncbi_gene_id", "symbol", "score", "calibratedProbability", "confidenceClass"])
            for g in (details.get("top_genes") or [])[:10]
            if isinstance(g, dict)
        ]
        for g in top_genes:
            gid = g.get("ncbi_gene_id") or g.get("symbol")
            if gid:
                g["gene_url"] = gene_url(gid, base_url=base)

        top_cells = [
            pick_keys(c, ["_id", "cell_id", "cell_name", "score", "maxScore", "evidenceCount", "supportedCount"])
            for c in (details.get("top_cells") or [])[:10]
            if isinstance(c, dict)
        ]
        for c in top_cells:
            cid = str(c.get("cell_id") or c.get("_id") or "").strip()
            if cid:
                c_slug = normalize_cell_slug(cid)
                c["cell_id"] = c_slug
                c["cell_url"] = cell_url(c_slug, base_url=base)

        tier1_drugs: list[dict[str, Any]] = []
        restoration_meta: dict[str, Any] = {}
        matched_ecosystems: list[dict[str, Any]] = []
        auth_note: str | None = None

        try:
            plan = client.therapeutics.restore(
                did_clean,
                tissue_id=resolved_tissue,
                cell_id=resolved_cell_id,
                min_phase=min_phase,
                max_drugs=_clamp_int(max_drugs, 1, 30),
            )
            prov = prov or extract_release_provenance(plan)
            rp = plan.get("restoration_plan") if isinstance(plan.get("restoration_plan"), dict) else {}
            restoration_meta = pick_keys(plan, ["available", "disease_id", "tissue_id", "ecosystem", "summary", "access"])
            for dr in (rp.get("tier1_drugs") or [])[: _clamp_int(max_drugs, 1, 30)]:
                if not isinstance(dr, dict):
                    continue
                item = sanitize_value(dr)
                cid_drug = str(dr.get("chembl_id") or "").strip().upper()
                if cid_drug:
                    item["drug_url"] = drug_url(cid_drug, base_url=base)
                    citations.append(
                        make_citation(f"{dr.get('name') or cid_drug} ({cid_drug})", item["drug_url"], "drug")
                    )
                tier1_drugs.append(item)
        except GenularAuthError as auth_exc:
            reg = register_url("genular-mcp", base_url=base)
            auth_note = (
                f"Full same-organ State Restoration for custom disease-organ ecosystems requires a personal "
                f"GENULAR_API_KEY (reason: {auth_exc.reason or 'auth_required'}). Register for a free academic "
                f"key at {reg} to unlock all matched ecosystems. Disease CSI genes and altered cell states are still included below."
            )
            try:
                eco_df = client.therapeutics.ecosystems(disease_id=did_clean, per_page=10, as_dataframe=True)
                if isinstance(eco_df, pd.DataFrame):
                    matched_ecosystems = df_to_records(eco_df, limit=10)
            except Exception:
                matched_ecosystems = []

        for g in top_genes[:4]:
            if g.get("symbol") and g.get("gene_url"):
                citations.append(make_citation(str(g["symbol"]), str(g["gene_url"]), "gene"))
        for c in top_cells[:4]:
            if c.get("cell_id") and c.get("cell_url"):
                citations.append(make_citation(str(c.get("cell_name") or c["cell_id"]), str(c["cell_url"]), "cell"))

        summary = (
            f"{disease_label} ({did_url_slug}): found {len(tier1_drugs)} Tier-1 State Restoration drug candidates, "
            f"{len(top_genes)} top CSI disease genes, and {len(top_cells)} top altered cell states."
            if tier1_drugs
            else f"{disease_label} ({did_url_slug}): retrieved {len(top_genes)} top CSI disease genes and "
            f"{len(top_cells)} top altered cell states (State Restoration candidates require an authenticated key for custom ecosystems)."
        )

        return build_response_envelope(
            tool="find_disease_restoration_drugs",
            summary=summary,
            data={
                "disease": {"disease_id": did_url_slug, "label": disease_label, "url": d_url},
                "restoration_meta": sanitize_value(restoration_meta),
                "tier1_restoration_drugs": tier1_drugs,
                "matched_ecosystems": matched_ecosystems,
                "top_disease_genes": top_genes,
                "top_altered_cells": top_cells,
                "clingen_validity": sanitize_value((details.get("clingen_validity") or [])[:10]),
            },
            citations=citations,
            release_provenance=prov,
            auth_note=auth_note,
        )
    except Exception as exc:
        return format_tool_error("find_disease_restoration_drugs", exc, base_url=base)


# ---------------------------------------------------------------------------
# 9. Cross-Organ Cellular Plasticity & Disease Delta-CSI Comparison
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def compare_cell_contexts(
    cell: str,
    context_a: str | None = None,
    context_b: str | None = None,
    baseline: str = "primary",
    limit: int = 25,
) -> dict[str, Any]:
    """Compare the same Cell Ontology cell type across two tissue or disease contexts (Delta-CSI rewiring).

    Provide `cell` (Cell Ontology ID or cell name). If `context_a` and `context_b` are omitted, returns
    the available `tissue|disease` contexts for that cell type so you can select any pair (for example,
    'UBERON0000178|PATO0000461' vs 'UBERON0000178|MONDO0100096').
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        cid = normalize_cell_slug(client.cells.resolve_cell_id(cell))
        c_url = cell_url(cid, base_url=base)
        citations: list[dict[str, str]] = [make_citation(f"Cell Profile {cid}", c_url, "cell")]

        def _partition_contexts(df: pd.DataFrame) -> tuple[list[dict[str, Any]], list[dict[str, Any]]]:
            all_rows = df_to_records(df, limit=120)
            comparable_rows: list[dict[str, Any]] = []
            exploratory_rows: list[dict[str, Any]] = []
            for row in all_rows:
                comp_flag = row.get("comparable")
                n_prob = row.get("n_prob_eligible_genes")
                if comp_flag is False or (isinstance(n_prob, (int, float)) and int(n_prob) <= 0):
                    exploratory_rows.append(row)
                else:
                    comparable_rows.append(row)
            return comparable_rows, exploratory_rows

        if not context_a or not context_b:
            ctx_df = client.cells.contexts(cid, baseline=baseline, as_dataframe=True)
            assert isinstance(ctx_df, pd.DataFrame)
            prov = extract_release_provenance(ctx_df)
            comparable, exploratory = _partition_contexts(ctx_df)
            comparable_trimmed = comparable[:40]
            exploratory_trimmed = exploratory[:15]
            summary = (
                f"Found {len(comparable)} probability-eligible comparable CSI contexts for {cid}"
                + (
                    f" (plus {len(exploratory)} exploratory-only under-replicated Class D contexts excluded from calibrated comparison)."
                    if exploratory
                    else "."
                )
                + " Pass any two contexts from `comparable_contexts` as `context_a` and `context_b`."
            )
            return build_response_envelope(
                tool="compare_cell_contexts",
                summary=summary,
                data={
                    "cell_id": cid,
                    "cell_url": c_url,
                    "comparable_contexts": comparable_trimmed,
                    "available_contexts": comparable_trimmed,
                    "exploratory_only_contexts": exploratory_trimmed,
                    "replication_note": (
                        "Calibrated cross-context comparison requires probability-eligible genes (at least 3 actual "
                        "and Kish-effective biological detection units). Exploratory-only contexts (n_prob_eligible_genes=0, "
                        "typically single-donor/K=1 Class D clusters) are withheld by CSI's anti-pseudoreplication guard "
                        "from Delta-CSI comparison, though raw exploratory genes can still be viewed via `get_cell_markers`."
                    ),
                },
                citations=citations,
                release_provenance=prov,
            )

        lim = _clamp_int(limit, 5, 100)
        try:
            cmp = client.vcd.compare_cell_states(
                cid,
                context_a.strip(),
                cid,
                context_b.strip(),
                baseline=baseline,
                limit=lim,
            )
        except GenularValidationError as cmp_exc:
            if "probability-eligible" not in str(cmp_exc).lower():
                raise
            # Enrich the replication-guard refusal with exact per-side sample/dataset counts and valid alternatives.
            ctx_df = client.cells.contexts(cid, baseline=baseline, as_dataframe=True)
            assert isinstance(ctx_df, pd.DataFrame)
            prov = extract_release_provenance(ctx_df)
            comparable, exploratory = _partition_contexts(ctx_df)
            by_ctx = {str(r.get("context") or ""): r for r in (comparable + exploratory)}
            info_a = by_ctx.get(context_a.strip())
            info_b = by_ctx.get(context_b.strip())
            citations.extend(_context_citations(context_a, base_url=base))
            citations.extend(_context_citations(context_b, base_url=base))

            side_notes: list[str] = []
            for label_side, ctx_key, info in (
                ("Side A", context_a.strip(), info_a),
                ("Side B", context_b.strip(), info_b),
            ):
                if info and (info.get("comparable") is False or int(info.get("n_prob_eligible_genes") or 0) <= 0):
                    side_notes.append(
                        f"{label_side} ({info.get('label') or ctx_key}): n_datasets={info.get('n_datasets')}, "
                        f"n_samples={info.get('n_samples')}, n_cells={info.get('n_cells')}, "
                        f"n_prob_eligible_genes=0 (Class D exploratory only; below CSI's >=3 biological-unit calibration threshold)"
                    )
            detail = (
                "; ".join(side_notes)
                if side_notes
                else str(cmp_exc)
            )
            return build_response_envelope(
                tool="compare_cell_contexts",
                status="insufficient_replication",
                summary=(
                    f"CSI anti-pseudoreplication guard withheld calibrated comparison for {cid}: {detail}. "
                    f"Choose from the {len(comparable)} probability-eligible `comparable_contexts` below, "
                    "or compare a resolved Cell Ontology subtype with multi-donor replication in that tissue."
                ),
                data={
                    "cell_id": cid,
                    "cell_url": c_url,
                    "reason": "insufficient_biological_replication",
                    "api_message": str(cmp_exc),
                    "side_A_context_metadata": info_a,
                    "side_B_context_metadata": info_b,
                    "comparable_contexts": comparable[:15],
                    "guidance": (
                        "This is an intentional CSI statistical safeguard, not missing data: contexts with <3 "
                        "independent biological detection units (often n=1 single-donor Class D annotations under "
                        "an umbrella Cell Ontology term) do not receive calibrated probabilities (p_cal=null). "
                        "Use `get_cell_markers` to inspect exploratory genes for that context, or select a "
                        "replicated context from `comparable_contexts` or a more specific resolved cell subtype."
                    ),
                },
                citations=citations,
                release_provenance=prov,
            )
        prov = extract_release_provenance(cmp)
        citations.extend(_context_citations(context_a, base_url=base))
        citations.extend(_context_citations(context_b, base_url=base))

        def _trim_gene_rows(rows: Any, max_rows: int) -> list[dict[str, Any]]:
            out: list[dict[str, Any]] = []
            for r in (rows or [])[:max_rows]:
                if not isinstance(r, dict):
                    continue
                item = pick_keys(
                    r,
                    [
                        "symbol",
                        "gene_id",
                        "ncbi_gene_id",
                        "prob_A",
                        "prob_B",
                        "calibratedProbabilityA",
                        "calibratedProbabilityB",
                        "delta",
                        "probabilityDelta",
                    ],
                )
                gid = item.get("ncbi_gene_id") or item.get("symbol")
                if gid:
                    item["gene_url"] = gene_url(gid, base_url=base)
                out.append(item)
            return out

        higher_a = _trim_gene_rows(cmp.get("higherProbabilityInA"), lim)
        higher_b = _trim_gene_rows(cmp.get("higherProbabilityInB"), lim)
        shared = _trim_gene_rows(cmp.get("sharedHighProbability"), min(lim, 15))
        divergent = _trim_gene_rows(cmp.get("largestProbabilityDifferencesClean") or cmp.get("top_divergent_genes"), lim)

        for r in (divergent[:6] + higher_b[:4]):
            if r.get("symbol") and r.get("gene_url"):
                citations.append(make_citation(str(r["symbol"]), str(r["gene_url"]), "gene"))

        side_a = sanitize_value(cmp.get("side_A") or {"cell_id": cid, "context": context_a})
        side_b = sanitize_value(cmp.get("side_B") or {"cell_id": cid, "context": context_b})
        cos_sim = sanitize_value(cmp.get("cosine_similarity"))
        dist = sanitize_value(cmp.get("transcriptional_distance"))

        return build_response_envelope(
            tool="compare_cell_contexts",
            summary=(
                f"Compared {cid} across '{side_a.get('context_label') or context_a}' vs. "
                f"'{side_b.get('context_label') or context_b}': cosine_similarity={cos_sim}, "
                f"transcriptional_distance={dist}, divergent_genes={cmp.get('divergence_count', len(divergent))}."
            ),
            data={
                "cell_id": cid,
                "cell_url": c_url,
                "side_A": side_a,
                "side_B": side_b,
                "cosine_similarity": cos_sim,
                "transcriptional_distance": dist,
                "summary": sanitize_value(cmp.get("summary") or {}),
                "higher_in_A": higher_a,
                "higher_in_B": higher_b,
                "shared_anchors": shared,
                "largest_differences": divergent,
            },
            citations=citations,
            release_provenance=prov,
        )
    except Exception as exc:
        return format_tool_error("compare_cell_contexts", exc, base_url=base)


# ---------------------------------------------------------------------------
# 10. Pathway & Gene Ontology CSI Enrichment
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def search_pathway_csi(
    query: str | None = None,
    pathway_id: str | None = None,
    genes: list[str] | None = None,
    source: str = "all",
    limit: int = 15,
) -> dict[str, Any]:
    """Search Reactome and Gene Ontology pathways and inspect their CSI-enriched human cell types.

    Pass either:
    - `pathway_id` (e.g. 'R-HSA-168256', 'GO:0006954') for detailed CSI cell enrichment, member genes, and diseases;
    - `genes` (list of HGNC symbols) to find containing pathways; or
    - `query` (text search, e.g. 'interferon signaling') to browse matching pathways.
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        lim = _clamp_int(limit, 1, 50)

        # Direct pathway ID lookup (or query looks like a pathway ID)
        target_pid = (pathway_id or "").strip()
        if not target_pid and query and _PATHWAY_ID_RE.match(query.strip()):
            target_pid = query.strip()

        if target_pid:
            det = client.pathways.details(target_pid, member_limit=max(10, lim))
            prov = extract_release_provenance(det)
            pw = det.get("pathway") if isinstance(det.get("pathway"), dict) else {}
            pid_slug = normalize_pathway_slug(str(pw.get("id") or target_pid))
            pw_name = str(pw.get("name") or pid_slug)
            pw_url = pathway_url(pid_slug, base_url=base)

            citations: list[dict[str, str]] = [make_citation(f"{pw_name} ({pid_slug})", pw_url, "pathway")]

            enriched_cells: list[dict[str, Any]] = []
            for c in (det.get("enrichedCells") or [])[:lim]:
                if not isinstance(c, dict):
                    continue
                item = pick_keys(
                    c,
                    [
                        "cell_id",
                        "cell_name",
                        "matchedGenes",
                        "coveragePct",
                        "meanScore",
                        "maxScore",
                        "foldEnrichment",
                        "enrichmentScore",
                        "pValue",
                    ],
                )
                cid = str(item.get("cell_id") or "").strip()
                if cid:
                    c_slug = normalize_cell_slug(cid)
                    item["cell_id"] = c_slug
                    item["cell_url"] = cell_url(c_slug, base_url=base)
                    if len(citations) < 9:
                        citations.append(make_citation(str(item.get("cell_name") or c_slug), item["cell_url"], "cell"))
                enriched_cells.append(item)

            members: list[dict[str, Any]] = []
            for m in (det.get("members") or [])[:lim]:
                if not isinstance(m, dict):
                    continue
                item = pick_keys(
                    m,
                    ["ncbi_gene_id", "symbol", "name", "geneType", "topCellId", "topCellName", "topScore"],
                )
                gid = item.get("ncbi_gene_id") or item.get("symbol")
                if gid:
                    item["gene_url"] = gene_url(gid, base_url=base)
                    if len(citations) < 13 and item.get("symbol"):
                        citations.append(make_citation(str(item["symbol"]), item["gene_url"], "gene"))
                members.append(item)

            related_diseases: list[dict[str, Any]] = []
            for d in (det.get("relatedDiseases") or [])[:8]:
                if not isinstance(d, dict):
                    continue
                item = pick_keys(d, ["id", "cleanId", "label", "geneCount", "classifications"])
                did = str(item.get("id") or item.get("cleanId") or "").strip()
                if did:
                    item["disease_url"] = disease_url(did, base_url=base)
                related_diseases.append(item)

            return build_response_envelope(
                tool="search_pathway_csi",
                summary=(
                    f"{pw_name} ({pid_slug}): {det.get('totalMembers', len(members))} member genes, "
                    f"{len(enriched_cells)} CSI-enriched human cell types."
                ),
                data={
                    "mode": "pathway_details",
                    "pathway": {
                        **pick_keys(pw, ["id", "name", "source", "aspect", "geneCount", "definition"]),
                        "url": pw_url,
                    },
                    "enriched_cells": enriched_cells,
                    "top_members": members,
                    "related_diseases": related_diseases,
                },
                citations=citations,
                release_provenance=prov,
            )

        if genes:
            clean_genes = [str(g).strip().upper() for g in genes if str(g).strip()]
            if not clean_genes:
                raise GenularValidationError("genes must contain at least one gene symbol.")
            src_map = "both" if source in {"all", "both"} else source
            df = client.pathways.from_genes(clean_genes, source=src_map, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            prov = extract_release_provenance(df)
            rows = df_to_records(df, limit=lim)
            citations = [make_citation(f"{g} Gene Page", gene_url(g, base_url=base), "gene") for g in clean_genes[:5]]
            for r in rows:
                pid = str(r.get("id") or r.get("pathway_id") or "").strip()
                pname = str(r.get("name") or r.get("term") or pid).strip()
                if pid:
                    r["pathway_url"] = pathway_url(pid, base_url=base)
                    if len(citations) < 12:
                        citations.append(make_citation(f"{pname} ({pid})" if pname != pid else pid, r["pathway_url"], "pathway"))
            return build_response_envelope(
                tool="search_pathway_csi",
                summary=f"Found {len(rows)} pathways containing {', '.join(clean_genes[:6])}.",
                data={"mode": "from_genes", "genes": clean_genes, "pathways": rows},
                citations=citations,
                release_provenance=prov,
            )

        if query and query.strip():
            q_clean = query.strip()
            df = client.pathways.list(search=q_clean, source=source, limit=lim, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            effective_source = source
            source_fallback: str | None = None
            if df.empty and str(source or "all").strip().lower() != "all":
                df_all = client.pathways.list(search=q_clean, source="all", limit=lim, as_dataframe=True)
                if isinstance(df_all, pd.DataFrame) and not df_all.empty:
                    df = df_all
                    effective_source = "all"
                    source_fallback = f"No matches in source='{source}'; showing matches across all pathway sources."
            prov = extract_release_provenance(df)
            rows = df_to_records(df, limit=lim)
            citations = []
            for r in rows:
                pid = str(r.get("id") or r.get("pathway_id") or "").strip()
                pname = str(r.get("name") or r.get("term") or pid).strip()
                if pid:
                    r["pathway_url"] = pathway_url(pid, base_url=base)
                    if len(citations) < 12:
                        citations.append(make_citation(f"{pname} ({pid})" if pname != pid else pid, r["pathway_url"], "pathway"))
            if not citations:
                citations.append(make_citation("Genular Pathways", f"{base}/explore-pathways", "page"))
            res_data: dict[str, Any] = {
                "mode": "search",
                "query": q_clean,
                "source": effective_source,
                "pathways": rows,
            }
            if source_fallback:
                res_data["note"] = source_fallback
            return build_response_envelope(
                tool="search_pathway_csi",
                summary=(
                    f"Found {len(rows)} pathways matching '{q_clean}'."
                    + (f" {source_fallback}" if source_fallback else "")
                    + " Pass a `pathway_id` to inspect CSI cell enrichment."
                ),
                data=res_data,
                citations=citations,
                release_provenance=prov,
            )

        raise GenularValidationError("Provide `pathway_id`, `query`, or `genes`.")
    except Exception as exc:
        return format_tool_error("search_pathway_csi", exc, base_url=base)


# ---------------------------------------------------------------------------
# 11. Tri-Modal Ecosystem Verification (Genular x ESTHER x LEONORE)
# ---------------------------------------------------------------------------


@mcp.tool(annotations=READ_ONLY_ANNOTATIONS)
def verify_trimodal_ecosystem(
    gene: str | None = None,
    cell: str | None = None,
    markers: list[str] | None = None,
    organ: str = "",
) -> dict[str, Any]:
    """Verify a human gene or cell type orthogonally across Genular CSI, ESTHER scRNA/spatial, and LEONORE flow cytometry.

    Provide either `gene` (HGNC symbol, e.g. 'CD8A', 'MS4A1') or `cell` (Cell Ontology ID or cell name,
    e.g. 'CL0000625'). Optional `organ` filters organ-level spatial/transcriptomic verification.
    """
    client = get_mcp_client()
    base = get_public_base_url(client)
    try:
        if not gene and not cell:
            raise GenularValidationError("Provide either `gene` (HGNC symbol) or `cell` (Cell Ontology ID or name).")

        citations: list[dict[str, str]] = [
            make_citation("ESTHER Single-Cell & Spatial Platform", "https://esther.atomic-lab.org", "ecosystem"),
            make_citation("LEONORE Flow & Spectral Cytometry Platform", "https://leonore.atomic-lab.org", "ecosystem"),
        ]

        if gene and str(gene).strip():
            sym = str(gene).strip().upper()
            entrez_id = 0
            try:
                resolved = client.genes.resolve_gene(sym)
                entrez_id = int(resolved.get("ncbi_gene_id") or 0)
                sym = str(resolved.get("symbol") or sym).upper()
            except Exception:
                pass
            res = client.ecosystem.verify_gene(sym, organ=organ)
            g_url = gene_url(entrez_id if entrez_id > 0 else sym, base_url=base)
            citations.insert(0, make_citation(f"{sym} Gene Page", g_url, "gene"))
            return build_response_envelope(
                tool="verify_trimodal_ecosystem",
                summary=f"Retrieved tri-modal verification for {sym} across Genular CSI, ESTHER scRNA/spatial, and LEONORE cytometry.",
                data={
                    "mode": "gene",
                    "symbol": sym,
                    "gene_url": g_url,
                    "organ": organ or "all",
                    "verification": sanitize_value(res),
                },
                citations=citations,
                release_provenance=extract_release_provenance(res),
            )

        cid = normalize_cell_slug(client.cells.resolve_cell_id(str(cell)))
        res = client.ecosystem.verify_cell(cid, markers=markers, organ=organ)
        c_url = cell_url(cid, base_url=base)
        citations.insert(0, make_citation(f"Cell Profile {cid}", c_url, "cell"))
        return build_response_envelope(
            tool="verify_trimodal_ecosystem",
            summary=f"Retrieved tri-modal verification for {cid} across Genular CSI, ESTHER scRNA/spatial, and LEONORE cytometry.",
            data={
                "mode": "cell",
                "cell_id": cid,
                "cell_url": c_url,
                "organ": organ or "all",
                "verification": sanitize_value(res),
            },
            citations=citations,
            release_provenance=extract_release_provenance(res),
        )
    except Exception as exc:
        return format_tool_error("verify_trimodal_ecosystem", exc, base_url=base)


# ---------------------------------------------------------------------------
# MCP Resources (3)
# ---------------------------------------------------------------------------


@mcp.resource("genular://overview", mime_type="application/json")
def resource_overview() -> str:
    """Live active Genular CSI release metadata and atlas metrics."""
    client = get_mcp_client()
    return json.dumps(sanitize_value(client.system.overview()), indent=2)


@mcp.resource("genular://citation", mime_type="application/json")
def resource_citation() -> str:
    """Official Genular academic citation metadata and BibTeX."""
    client = get_mcp_client()
    return json.dumps(sanitize_value(client.system.citation()), indent=2)


@mcp.resource("genular://methodology/csi", mime_type="text/markdown")
def resource_methodology_csi() -> str:
    """Concise reference for the Cell Significance Index (CSI) and aTomic Lab ecosystem boundaries."""
    return (
        "# Genular Cell Significance Index (CSI) Reference\n\n"
        "The **Cell Significance Index (CSI)** is a calibrated, multi-cohort replicated, context-aware "
        "quantitative coordinate system linking human genes, Cell Ontology cell states, organs, and diseases.\n\n"
        "## Core Metrics\n"
        "- **CSI Score (0 to 100):** Calibrated significance separating true cellular identity from raw expression "
        "abundance, cell-level pseudoreplication, and ambient RNA contamination.\n"
        "- **Calibrated Posterior Probability (`P(valid)`):** Empirically calibrated probability that a marker "
        "association replicates across independent human studies.\n"
        "- **Effect Size (`Cliff's Δ`) & Prevalence:** Non-parametric donor/cluster effect size paired with "
        "target vs. baseline detection prevalence.\n"
        "- **Replication Confidence Classes (`A` to `D`):** `Class A` and `Class B` represent multi-study replicated "
        "associations; `Class C` is provisional; `Class D` reflects single-source or low-replication rows that "
        "must not outrank replicated anchors.\n"
        "- **Baselines:** `primary` (automatic ontology-aware default), `sibling` (fine subtype contrast), "
        "and `lineage` (broader lineage contrast).\n\n"
        "## aTomic Lab Tri-Platform Ecosystem Boundaries\n"
        "- **GENULAR (https://genular.atomic-lab.org):** Multi-cohort replicated human CSI knowledgebase, "
        "causal gene-to-cell mapping, marker-list auditing, cross-organ plasticity (`ΔCSI`), 12-organ healthy "
        "parenchymal target safety, CAR-T/ADC logic gates, and same-organ Disease-to-Health State Restoration.\n"
        "- **ESTHER (https://esther.atomic-lab.org):** Raw-UMI per-cell single-cell and spatial transcriptomics "
        "foundation-model inference and conformal Cell Ontology annotation.\n"
        "- **LEONORE (https://leonore.atomic-lab.org):** Flow cytometry, CyTOF, and CITE-seq surface-protein "
        "manifold gating and phenotyping.\n\n"
        "## Authentication & Free Academic Access\n"
        "Anonymous free-tier access works out of the box with standard IP rate limits. "
        "Register for a free personal academic API key (instant activation with academic email or ORCID) at "
        "https://genular.atomic-lab.org/register?src=genular-mcp and set `GENULAR_API_KEY`.\n"
    )


# ---------------------------------------------------------------------------
# MCP Prompts (3)
# ---------------------------------------------------------------------------


@mcp.prompt()
def audit_target_safety(gene_symbol: str) -> str:
    """Structured workflow to audit a therapeutic target across human single-cell CSI and 12 vital organs."""
    sym = str(gene_symbol or "").strip().upper()
    return (
        f"Perform a comprehensive single-cell target safety and translational assessment for **{sym}** using Genular:\n"
        f"1. Call `search_gene_csi(gene='{sym}', limit=15, include_contexts=True)` to map calibrated CSI cell states.\n"
        f"2. Call `check_organ_safety(gene='{sym}')` to audit healthy parenchymal off-tumor risks across 12 organ systems and inspect AND/NOT rescue logic gates.\n"
        f"3. If a vital organ shows high liability, call `check_organ_safety(gene='{sym}', drilldown_organ=<organ_id>)` to pinpoint the exact healthy cell types at risk.\n"
        f"4. Call `verify_trimodal_ecosystem(gene='{sym}')` to check orthogonal ESTHER scRNA/spatial and LEONORE cytometry support.\n"
        "Synthesize findings concisely with exact CSI scores, confidence classes, safety percentages, and clickable https://genular.atomic-lab.org/details-* citations."
    )


@mcp.prompt()
def audit_scrna_cluster_markers(markers_csv: str, tissue_context: str = "overall") -> str:
    """Structured workflow to calibrate a single-cell cluster marker list against replicated human CSI anchors."""
    return (
        f"Audit this single-cell cluster marker list against Genular human Cell Significance Index (CSI) baselines "
        f"(context='{tissue_context}'):\n"
        f"Markers: {markers_csv}\n\n"
        "Steps:\n"
        f"1. Parse the comma-separated symbols and call `audit_marker_list(genes=[...], context='{tissue_context}')`.\n"
        "2. Separate replicated Class A/B identity anchors from Class D, exploratory, ambient, or unmapped entries.\n"
        "3. For the top predicted Cell Ontology type, call `get_cell_markers(cell=<top_cell_id>, include_anchors=True)` "
        "to verify which canonical CSI anchors are present or missing.\n"
        "4. Present a concise evidence table and include clickable https://genular.atomic-lab.org/details-* citations."
    )


@mcp.prompt()
def drug_repurposing_brief(disease_name_or_id: str) -> str:
    """Structured workflow to evaluate same-organ Disease-to-Health State Restoration drug candidates."""
    return (
        f"Prepare a single-cell Disease-to-Health State Restoration brief for **{disease_name_or_id}** using Genular:\n"
        f"1. Call `find_disease_restoration_drugs(disease='{disease_name_or_id}', max_drugs=10)` to retrieve top altered cell states, disease CSI genes, and Tier-1 restoration drug candidates.\n"
        "2. For the top 2 clinical drug candidates, call `get_drug_single_cell_profile(drug=<chembl_id>)` to inspect their target CSI profiles and 12-organ healthy parenchymal safety.\n"
        "3. Highlight mechanism targets, potential off-target organ hazards, and include clickable https://genular.atomic-lab.org/details-* citations for the disease, drugs, targets, and cell types."
    )
