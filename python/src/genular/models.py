"""Typed Pydantic models and provenance helpers for the Genular Python SDK."""

from __future__ import annotations

from typing import Any

import pandas as pd
from pydantic import BaseModel, ConfigDict, Field


class ReleaseProvenance(BaseModel):
    """Immutable release provenance binding for CSI calculations."""

    model_config = ConfigDict(extra="allow")

    release_id: str | None = Field(default=None)
    derived_generation_id: str | None = Field(default=None)
    ontology_snapshot_id: str | None = Field(default=None)
    version: str | None = Field(default=None)
    metric: str | None = Field(default=None)
    baseline_selector: str | None = Field(default=None)

    @classmethod
    def from_api_payload(cls, payload: dict[str, Any] | None) -> ReleaseProvenance:
        """Extract release provenance across any Genular API response envelope."""
        if not isinstance(payload, dict):
            return cls()
        rel = (
            payload.get("release")
            or payload.get("release_provenance")
            or payload.get("api_provenance")
            or payload.get("provenance")
            or {}
        )
        if not isinstance(rel, dict):
            rel = {}
        cache_bind = rel.get("cache_binding") if isinstance(rel.get("cache_binding"), dict) else {}
        return cls(
            release_id=(
                rel.get("csiReleaseId")
                or rel.get("release_id")
                or cache_bind.get("csiReleaseId")
                or payload.get("release_id")
            ),
            derived_generation_id=(
                rel.get("csiDerivedGenerationId")
                or rel.get("derived_generation_id")
                or cache_bind.get("csiDerivedGenerationId")
                or payload.get("derived_generation_id")
            ),
            ontology_snapshot_id=(
                rel.get("csiOntologySnapshotId")
                or rel.get("ontology_snapshot_id")
                or cache_bind.get("csiOntologySnapshotId")
                or payload.get("ontology_snapshot_id")
            ),
            version=(
                rel.get("csiVersion")
                or rel.get("version")
                or cache_bind.get("csiVersion")
                or payload.get("version")
            ),
            metric=payload.get("metric") or rel.get("value_field"),
            baseline_selector=(
                payload.get("baselineSelector")
                or payload.get("baseline_mode")
                or rel.get("baseline_selector")
            ),
        )


def attach_provenance(df: pd.DataFrame, payload: dict[str, Any] | None, *, endpoint: str = "") -> pd.DataFrame:
    """Attach structured CSI release provenance to `df.attrs['genular_provenance']`."""
    prov = ReleaseProvenance.from_api_payload(payload).model_dump(exclude_none=True)
    if endpoint:
        prov["endpoint"] = endpoint
    df.attrs["genular_provenance"] = prov
    return df


class ApiKeyStatus(BaseModel):
    """Authenticated API key status and tier rate/page limits."""

    model_config = ConfigDict(extra="allow")

    valid: bool
    name: str = ""
    username: str = ""
    organization: str = ""
    tier: str = "guest"
    active: bool = False
    rate_limit: int = 0
    rate_limit_period: int = 60
    page_limit: int = 100
    extra_credits: int = 0


class ContextualNetworkResult(BaseModel):
    """Contextual molecular interaction graph contrasting baseline vs. target cell states."""

    model_config = ConfigDict(extra="allow")

    nodes: list[dict[str, Any]] = Field(default_factory=list)
    edges: list[dict[str, Any]] = Field(default_factory=list)
    provenance: ReleaseProvenance = Field(default_factory=ReleaseProvenance)
    raw: dict[str, Any] = Field(default_factory=dict, repr=False)

    def nodes_df(self) -> pd.DataFrame:
        df = pd.DataFrame(self.nodes)
        df.attrs["genular_provenance"] = self.provenance.model_dump(exclude_none=True)
        return df

    def edges_df(self) -> pd.DataFrame:
        df = pd.DataFrame(self.edges)
        df.attrs["genular_provenance"] = self.provenance.model_dump(exclude_none=True)
        return df

    def to_networkx(self) -> Any:
        """Convert the contextual interaction graph into a `networkx.Graph`."""
        try:
            import networkx as nx
        except ImportError as exc:
            raise ImportError(
                "Install networkx (`pip install 'genular[graph]'` or `pip install networkx`) "
                "to export contextual networks as NetworkX graphs."
            ) from exc

        g = nx.Graph(**self.provenance.model_dump(exclude_none=True))
        for node in self.nodes:
            nid = str(node.get("id") or node.get("label") or "")
            if nid:
                g.add_node(nid, **{k: v for k, v in node.items() if k != "id"})
        for edge in self.edges:
            src = str(edge.get("source") or "")
            dst = str(edge.get("target") or "")
            if src and dst:
                g.add_edge(src, dst, **{k: v for k, v in edge.items() if k not in {"source", "target"}})
        return g


class CohortQuotaStatus(BaseModel):
    """Caller tier and rolling 24-hour Cohort Analysis job quota snapshot."""

    model_config = ConfigDict(extra="allow")

    authenticated: bool = False
    auth_source: str = "guest"
    tier: str = "guest"
    tier_label: str = "Unregistered Guest"
    can_submit_jobs: bool = False
    presets_unlimited: bool = True
    daily_jobs_limit: int = 0
    daily_jobs_used: int = 0
    daily_jobs_remaining: int = 0
    max_concurrent_jobs: int = 0
    active_jobs: int = 0
    max_upload_mb: int = 0
    max_clusters: int = 0
    max_donors: int = 0
    allowed_formats: list[str] = Field(default_factory=list)
    extra_credits: int = 0
    surge_credit_eligible: bool = False


class CohortJobHandle(BaseModel):
    """Encrypted asynchronous Cohort CSI job metadata handle."""

    model_config = ConfigDict(extra="allow")

    job_id: str = ""
    title: str = ""
    workflow: str = ""
    workflow_label: str = ""
    lane: str = "fast"
    status: str = "queued"
    progress_pct: int = 0
    stage_label: str = ""
    input_format: str = ""
    retention_ttl: str = "24h"
    created_at: str | None = None
    expires_at: str | None = None
    shredded_at: str | None = None
    poll_url: str = ""
    export_url: str = ""
    encryption: dict[str, Any] = Field(default_factory=dict)
    summary_metrics: dict[str, Any] | None = None


class AuditReport:
    """Structured Cohort Marker Audit result with optional shareable Genular report permalink.

    Attributes:
        url: Shareable report URL on `genular.atomic-lab.org/audit/<slug>` (empty when `share=False`).
        slug: Report identifier (`aud_<16 hex>`).
        title: Human-readable report title.
        password_protected: Whether the web report requires a password to unlock.
        retention: Configured retention window (`7d`, `30d`, `90d`, `365d`, or `never`).
        delta_csi_mode: Either `'de_estimated'` (DE marker table) or `'donor_replicated'` (donor pseudobulk).
        df: Tidy `pandas.DataFrame` of audited markers with Atlas CSI, estimated ΔCSI, quadrant, and artifact flags.
        clusters: Per-cluster inferred Cell Ontology identity, purity before/after filtering, and top `+ΔCSI` genes.
        donor_shifts: Optional donor-replicated `±ΔCSI` DataFrame when `donor_key` or `pseudobulk` was supplied.
        summary: Aggregate counts and mean cluster purity gain.
        provenance: Immutable CSI release provenance.
    """

    def __init__(
        self,
        *,
        url: str = "",
        slug: str = "",
        title: str = "",
        password_protected: bool = False,
        retention: str = "90d",
        created_at: str | None = None,
        expires_at: str | None = None,
        delta_csi_mode: str = "de_estimated",
        context: str = "overall",
        df: pd.DataFrame | None = None,
        clusters: pd.DataFrame | None = None,
        donor_shifts: pd.DataFrame | None = None,
        summary: dict[str, Any] | None = None,
        provenance: ReleaseProvenance | None = None,
        intelligence: dict[str, Any] | None = None,
        job_id: str = "",
        raw: dict[str, Any] | None = None,
        _cohort_endpoint: Any = None,
    ) -> None:
        self.url = url
        self.slug = slug
        self.title = title
        self.password_protected = bool(password_protected)
        self.retention = retention
        self.created_at = created_at
        self.expires_at = expires_at
        self.delta_csi_mode = delta_csi_mode
        self.context = context
        self.df = df if df is not None else pd.DataFrame()
        self.clusters = clusters if clusters is not None else pd.DataFrame()
        self.donor_shifts = donor_shifts
        self.summary = dict(summary or {})
        self.provenance = provenance or ReleaseProvenance()
        self.intelligence = dict(intelligence or (raw.get("intelligence") if isinstance(raw, dict) and isinstance(raw.get("intelligence"), dict) else {}))
        self.job_id = job_id
        self.raw = dict(raw or {})
        self._cohort_endpoint = _cohort_endpoint

    @property
    def executive_brief(self) -> list[dict[str, Any]]:
        """Deterministic data-bound executive summary bullets for lab meetings and manuscripts."""
        val = self.intelligence.get("executive_brief")
        return list(val) if isinstance(val, list) else []

    @property
    def atlas_disease_matches(self) -> dict[str, Any]:
        """Matched human disease and organ contexts for cohort-specific +ΔCSI programs."""
        val = self.intelligence.get("atlas_disease_matches")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def missing_canonical_anchors(self) -> dict[str, Any]:
        """Expected vs. observed Class A/B constitutive lineage anchors per cluster."""
        val = self.intelligence.get("missing_canonical_anchors")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def contamination_attribution(self) -> dict[str, Any]:
        """Ambient-bleed source attribution and suspected heterotypic doublet alerts."""
        val = self.intelligence.get("contamination_attribution")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def translational_actionability(self) -> dict[str, Any]:
        """Cell-surface localization, 12-organ healthy parenchymal safety, and ChEMBL drugs."""
        val = self.intelligence.get("translational_actionability")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def clinical_genetics(self) -> dict[str, Any]:
        """ClinGen gene-disease validity, clinical actionability, ClinVar pathogenic variants, and HPO."""
        val = self.intelligence.get("clinical_genetics")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def trimodal_validation(self) -> dict[str, Any]:
        """Tri-modal validation summary across Genular, Esther spatial/held-out, and Leonore cytometry."""
        val = self.intelligence.get("trimodal_validation")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def pathway_impact(self) -> dict[str, Any]:
        """Before-versus-after CSI artifact filtering Reactome and GO pathway enrichment."""
        val = self.intelligence.get("pathway_impact")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def ppi_hubs(self) -> dict[str, Any]:
        """High-confidence STRING protein interaction hub genes within each cluster."""
        val = self.intelligence.get("ppi_hubs")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def validation_panels(self) -> dict[str, Any]:
        """Synthesized live cell-surface FACS and spatial/ISH/qPCR wet-lab validation mini-panels."""
        val = self.intelligence.get("validation_panels")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def reproducibility_kit(self) -> dict[str, Any]:
        """Pre-filled Scanpy Python, Seurat R cleanup snippets, and manuscript Methods paragraph."""
        val = self.intelligence.get("reproducibility_kit")
        return dict(val) if isinstance(val, dict) else {}

    @property
    def markers(self) -> pd.DataFrame:
        """Alias for `.df` (full audited markers DataFrame)."""
        return self.df

    @property
    def replicated(self) -> pd.DataFrame:
        """Replicated canonical markers confirmed in the Genular CSI atlas."""
        if self.df.empty or "quadrant" not in self.df.columns:
            return self.df.iloc[0:0].copy()
        out = self.df[self.df["quadrant"] == "canonical_replicated"].copy()
        if "atlas_target_csi_score" in out.columns:
            out = out.sort_values("atlas_target_csi_score", ascending=False)
        return out.reset_index(drop=True)

    @property
    def cohort_specific(self) -> pd.DataFrame:
        """Cohort-specific / perturbation-induced (`+ΔCSI`) candidate markers."""
        if self.df.empty or "quadrant" not in self.df.columns:
            return self.df.iloc[0:0].copy()
        out = self.df[self.df["quadrant"] == "context_shifted_or_novel"].copy()
        sort_col = "delta_csi_est" if "delta_csi_est" in out.columns else "cohort_log2fc"
        if sort_col in out.columns:
            out = out.sort_values(sort_col, ascending=False)
        return out.reset_index(drop=True)

    @property
    def artifacts(self) -> pd.DataFrame:
        """Flagged ribosomal, mitochondrial, ambient RNA, and cross-compartment artifacts."""
        if self.df.empty or "quadrant" not in self.df.columns:
            return self.df.iloc[0:0].copy()
        return self.df[self.df["quadrant"] == "technical_or_ambient_artifact"].copy().reset_index(drop=True)

    @property
    def clean_df(self) -> pd.DataFrame:
        """Audited markers with all flagged technical and ambient artifacts removed."""
        if self.df.empty or "quadrant" not in self.df.columns:
            return self.df.copy()
        return self.df[self.df["quadrant"] != "technical_or_ambient_artifact"].copy().reset_index(drop=True)

    def open(self) -> bool:
        """Open the shareable report URL in the default web browser."""
        if not self.url:
            raise ValueError("No shareable URL is attached to this AuditReport (run with share=True).")
        import webbrowser

        return bool(webbrowser.open(self.url))

    def revoke(self) -> dict[str, Any]:
        """Immediately revoke and purge the shareable web report link on Genular."""
        if not self.slug:
            raise ValueError("No shareable report slug is attached to this AuditReport.")
        if self._cohort_endpoint is None:
            raise RuntimeError("This AuditReport is detached from a GenularClient; call delete_audit_report(slug).")
        return self._cohort_endpoint.delete_report(self.slug)

    def __repr__(self) -> str:
        n_cl = self.summary.get("n_clusters", len(self.clusters))
        n_mk = self.summary.get("n_markers_audited", len(self.df))
        n_rep = self.summary.get("n_canonical_replicated", len(self.replicated))
        n_nov = self.summary.get("n_context_shifted_or_novel", len(self.cohort_specific))
        n_art = self.summary.get("n_technical_or_ambient_artifact", len(self.artifacts))
        p_bef = self.summary.get("mean_purity_before")
        p_aft = self.summary.get("mean_purity_after")
        purity_str = f" | Purity {p_bef:.1f}% -> {p_aft:.1f}%" if p_bef is not None and p_aft is not None else ""
        lock_str = " [password-protected]" if self.password_protected else ""
        lines = [
            f"Genular AuditReport: {self.title or 'Cohort Marker Audit'}{lock_str}",
            f"  URL:      {self.url or '(local only, share=False)'}",
            f"  Summary:  {n_cl} clusters | {n_mk} markers | {n_rep} Replicated | {n_nov} Cohort-Specific (+ΔCSI) | {n_art} Artifacts{purity_str}",
            f"  Mode:     {self.delta_csi_mode} | Context: {self.context} | Retention: {self.retention}",
        ]
        if self.provenance.release_id:
            lines.append(f"  Release:  {self.provenance.release_id}")
        return "\n".join(lines)

    def _repr_html_(self) -> str:
        import html as _html

        n_cl = self.summary.get("n_clusters", len(self.clusters))
        n_mk = self.summary.get("n_markers_audited", len(self.df))
        n_rep = self.summary.get("n_canonical_replicated", len(self.replicated))
        n_nov = self.summary.get("n_context_shifted_or_novel", len(self.cohort_specific))
        n_art = self.summary.get("n_technical_or_ambient_artifact", len(self.artifacts))
        p_bef = self.summary.get("mean_purity_before")
        p_aft = self.summary.get("mean_purity_after")
        purity_html = (
            f" &middot; Purity <strong>{p_bef:.1f}% &rarr; {p_aft:.1f}%</strong>"
            if p_bef is not None and p_aft is not None
            else ""
        )
        link_html = (
            f'<a href="{_html.escape(self.url)}" target="_blank" rel="noopener" '
            f'style="color:#26654f;font-weight:700;">{_html.escape(self.url)}</a>'
            if self.url
            else "<span style='color:#666;'>Local only (share=False)</span>"
        )
        lock_badge = (
            ' <span style="background:#fdf4e3;color:#9b4300;padding:1px 6px;border-radius:4px;font-size:11px;font-weight:600;">Password-Protected</span>'
            if self.password_protected
            else ""
        )
        return (
            '<div style="border:1px solid #cfd5d0;border-left:4px solid #26654f;border-radius:8px;padding:10px 14px;background:#fafcfb;font-family:sans-serif;font-size:13px;">'
            f'<div style="font-weight:700;font-size:14px;margin-bottom:4px;">{_html.escape(self.title or "Genular Cohort Audit Report")}{lock_badge}</div>'
            f'<div style="margin-bottom:6px;">Report Link: {link_html}</div>'
            f'<div style="color:#333;"><strong>{n_cl}</strong> clusters &middot; <strong>{n_mk}</strong> markers &middot; '
            f'<span style="color:#006b4e;font-weight:700;">{n_rep} Replicated</span> &middot; '
            f'<span style="color:#005485;font-weight:700;">{n_nov} Cohort-Specific (+&Delta;CSI)</span> &middot; '
            f'<span style="color:#9b4300;font-weight:700;">{n_art} Artifacts</span>{purity_html}</div>'
            "</div>"
        )
