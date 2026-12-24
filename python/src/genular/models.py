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
