"""Genular Python SDK (v2.2.0): Human Cell Significance Index (CSI) Single-Cell Atlas, Target Search, State Restoration, Expression Explorer & Proteome Atlas."""

from __future__ import annotations

from typing import Any

import pandas as pd

from . import pl, tl
from .client import AsyncGenularClient, GenularClient, get_client
from .config import GenularConfig, configure, mask_api_key
from .exceptions import (
    GenularAuthError,
    GenularError,
    GenularNotFoundError,
    GenularQuotaExceededError,
    GenularRateLimitError,
    GenularServerError,
    GenularValidationError,
)
from .models import (
    ApiKeyStatus,
    AuditReport,
    CohortJobHandle,
    CohortQuotaStatus,
    ContextualNetworkResult,
    ReleaseProvenance,
)
from .version import __version__


def whoami() -> ApiKeyStatus:
    """Verify active API key and inspect tier rate and page limits."""
    return get_client().whoami()


def release_info() -> ReleaseProvenance:
    """Retrieve active CSI release provenance (`release_id`, `version`, `ontology_snapshot_id`)."""
    return get_client().release_info()


def get_gene_associations(
    gene_id: int | str,
    *,
    context: str | list[str] = "overall",
    baseline: str = "primary",
    limit: int = 250,
    q_max: float | None = None,
) -> pd.DataFrame:
    """Retrieve tidy CSI cell-type associations for a gene (by HGNC symbol, Entrez ID, or Ensembl ID)."""
    return get_client().genes.associations(
        gene_id, context=context, baseline=baseline, limit=limit, q_max=q_max
    )


def get_cell_associations(
    cell_id: str,
    *,
    context: str = "overall",
    baseline: str = "primary",
    limit: int = 100,
    q_max: float | None = None,
) -> pd.DataFrame:
    """Retrieve tidy CSI marker gene associations for a Cell Ontology cell type."""
    return get_client().cells.associations(
        cell_id, context=context, baseline=baseline, limit=limit, q_max=q_max
    )


def get_disease_associations(
    disease_id: str,
    *,
    baseline: str = "primary",
    limit: int = 50,
    target: str = "genes",
) -> pd.DataFrame:
    """Retrieve tidy CSI disease-associated genes, cell compartments, or ClinGen records."""
    return get_client().diseases.associations(
        disease_id, limit=limit, baseline=baseline, target=target
    )


def get_pathway_associations(
    pathway_id: str,
    *,
    target: str = "cells",
    member_limit: int = 250,
) -> pd.DataFrame:
    """Retrieve tidy CSI enriched cell types, member genes, or related diseases for a pathway."""
    return get_client().pathways.associations(
        pathway_id, target=target, member_limit=member_limit
    )


def compile_address(query: str | None = None, **kwargs: Any) -> dict[str, Any]:
    """Run a Target Search query for a therapeutic CAR-T logic gate, FACS panel, or disease profile."""
    return get_client().address.compile(query=query, **kwargs)


def audit_gene_safety(gene: str, **kwargs: Any) -> dict[str, Any]:
    """Run a whole-body vital-organ off-tumor toxicity audit and rescue-gate synthesis for `gene`."""
    return get_client().address.audit_gene_safety(gene, **kwargs)


def compute_state_restoration(
    disease_id: str,
    *,
    tissue_id: str | None = None,
    cell_id: str | None = None,
    min_phase: float = 0.0,
    max_drugs: int = 20,
    evidence_mode: str = "all",
) -> dict[str, Any]:
    """Compute a 3-tier same-organ Disease-to-Health State Restoration plan."""
    return get_client().therapeutics.restore(
        disease_id,
        tissue_id=tissue_id,
        cell_id=cell_id,
        min_phase=min_phase,
        max_drugs=max_drugs,
        evidence_mode=evidence_mode,
    )


def query_expression_dotplot(genes: list[str] | str, **kwargs: Any) -> pd.DataFrame | dict[str, Any]:
    """Query exact cell-weighted multi-gene single-cell expression across the atlas or a study."""
    return get_client().expression.dotplot(genes, **kwargs)


def audit(
    markers_or_adata: Any,
    *,
    title: str | None = None,
    password: str | None = None,
    expires_in: str = "90d",
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    groupby: str = "leiden",
    donor_key: str | None = None,
    pseudobulk: pd.DataFrame | None = None,
    rank_genes_key: str = "rank_genes_groups",
    min_log2fc: float = 0.25,
    max_padj: float = 0.05,
    top_n_per_cluster: int = 100,
    cluster_cell_map: dict[str, str] | None = None,
    notes: str | None = None,
    share: bool = True,
    shred_source_job: bool = True,
    open_browser: bool = False,
    client: GenularClient | None = None,
) -> AuditReport:
    """Audit Scanpy `rank_genes_groups`, Seurat `FindAllMarkers`, or `AnnData` against the Cell Significance Index (CSI) atlas and return a shareable report URL.

    Example:
        ```python
        import genular as gn

        markers = sc.get.rank_genes_groups_df(adata, group=None)
        report = gn.audit(markers, title="COVID-19 PBMC Cohort", password="optional")
        print(report.url)
        ```
    """
    cl = client or get_client()
    return cl.cohort.audit(
        markers_or_adata,
        title=title,
        password=password,
        expires_in=expires_in,
        context=context,
        baseline=baseline,
        gene_set=gene_set,
        groupby=groupby,
        donor_key=donor_key,
        pseudobulk=pseudobulk,
        rank_genes_key=rank_genes_key,
        min_log2fc=min_log2fc,
        max_padj=max_padj,
        top_n_per_cluster=top_n_per_cluster,
        cluster_cell_map=cluster_cell_map,
        notes=notes,
        share=share,
        shred_source_job=shred_source_job,
        open_browser=open_browser,
    )


def list_audit_reports(*, limit: int = 50, client: GenularClient | None = None) -> list[dict[str, Any]]:
    """List shareable Cohort Audit Reports owned by the active API key."""
    return (client or get_client()).cohort.list_reports(limit=limit)


def delete_audit_report(slug: str, *, client: GenularClient | None = None) -> dict[str, Any]:
    """Revoke and purge a shareable Cohort Audit Report owned by the active API key."""
    return (client or get_client()).cohort.delete_report(slug)


__all__ = [
    "__version__",
    "ApiKeyStatus",
    "AsyncGenularClient",
    "AuditReport",
    "CohortJobHandle",
    "CohortQuotaStatus",
    "ContextualNetworkResult",
    "GenularAuthError",
    "GenularClient",
    "GenularConfig",
    "GenularError",
    "GenularNotFoundError",
    "GenularQuotaExceededError",
    "GenularRateLimitError",
    "GenularServerError",
    "GenularValidationError",
    "ReleaseProvenance",
    "audit",
    "audit_gene_safety",
    "compile_address",
    "compute_state_restoration",
    "configure",
    "delete_audit_report",
    "get_cell_associations",
    "get_client",
    "get_disease_associations",
    "get_gene_associations",
    "get_pathway_associations",
    "list_audit_reports",
    "mask_api_key",
    "pl",
    "query_expression_dotplot",
    "release_info",
    "tl",
    "whoami",
]
