"""Cohort Analysis (`/api/v1/csi2/*`): encrypted user-data marker audit, ontology annotation & donor CSI scoring."""

from __future__ import annotations

import io
import time
from pathlib import Path
from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularError, GenularValidationError
from ..models import AuditReport, CohortJobHandle, CohortQuotaStatus, ReleaseProvenance, attach_provenance


class CohortEndpoint:
    """Programmatic client for the Genular Cohort Analysis (`/api/v1/csi2/*`).

    All custom dataset submissions require an authenticated `X-API-Key` and enforce
    tier-based daily compute job limits, payload caps, and per-job AES-256-GCM encryption.
    Unregistered callers can still inspect all curated reference presets via `presets()`
    and `get_preset()`.
    """

    def __init__(self, transport: SyncTransport) -> None:
        self._t = transport

    def presets(self) -> list[dict[str, Any]]:
        """List free curated reference presets across all three Cohort CSI workflows."""
        data = self._t.request_json("GET", "/api/v1/csi2/presets", use_cache=True)
        return list(data.get("presets") or []) if isinstance(data, dict) else []

    def get_preset(self, preset_id: str) -> dict[str, Any]:
        """Retrieve a pre-computed curated reference preset result without requiring an API key."""
        pid = str(preset_id or "").strip()
        if not pid:
            raise GenularValidationError("preset_id must be a non-empty string.")
        return self._t.request_json("GET", f"/api/v1/csi2/presets/{pid}", use_cache=True)

    def export_preset(
        self,
        preset_id: str,
        *,
        output_format: str = "csv",
        save_path: str | Path | None = None,
    ) -> str | dict[str, Any]:
        """Export a curated Cohort Analysis preset (`GET /api/v1/csi2/presets/{presetId}/export`, requires API key)."""
        pid = str(preset_id or "").strip()
        if not pid:
            raise GenularValidationError("preset_id must be a non-empty string.")
        fmt = str(output_format or "csv").strip().lower()
        resp = self._t.request_raw(
            "GET",
            f"/api/v1/csi2/presets/{pid}/export",
            params={"format": fmt},
        )
        text = resp.text
        if save_path is not None:
            p = Path(save_path).expanduser()
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_text(text, encoding="utf-8")
        if fmt == "json":
            return resp.json()
        return text

    def quota(self) -> CohortQuotaStatus:
        """Inspect active tier, daily Cohort CSI job quota, concurrency cap, and allowed formats."""
        data = self._t.request_json("GET", "/api/v1/csi2/quota", use_cache=False)
        return CohortQuotaStatus.model_validate(data if isinstance(data, dict) else {})

    def list_jobs(self, *, limit: int = 25) -> list[CohortJobHandle]:
        """List recent encrypted Cohort CSI jobs belonging to the active API key."""
        data = self._t.request_json(
            "GET",
            "/api/v1/csi2/jobs",
            params={"limit": max(1, min(100, int(limit)))},
            use_cache=False,
        )
        raw_jobs = data.get("jobs") or [] if isinstance(data, dict) else []
        return [CohortJobHandle.model_validate(j) for j in raw_jobs if isinstance(j, dict)]

    def submit_job(
        self,
        workflow: str,
        *,
        data: pd.DataFrame | list[dict[str, Any]] | dict[str, Any] | str | Path,
        title: str | None = None,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        retention_ttl: str = "24h",
        donor_col: str = "donor_id",
        cluster_col: str = "cluster",
        target_cell_id: str | None = None,
        cluster_cell_map: dict[str, str] | None = None,
        passphrase: str | None = None,
    ) -> CohortJobHandle:
        """Encrypt and enqueue an asynchronous Cohort CSI job (`POST /api/v1/csi2/jobs`)."""
        wf = str(workflow or "").strip().lower()
        if wf not in {"marker_audit", "cluster_annotator", "cohort_csi_scorer"}:
            raise GenularValidationError(
                "workflow must be one of 'marker_audit', 'cluster_annotator', or 'cohort_csi_scorer'."
            )

        headers = {"X-CSI-Passphrase": passphrase.strip()} if passphrase and passphrase.strip() else None

        # File path upload (CSV, TSV, JSON, Parquet, or sandboxed .h5ad on Medium/High tiers)
        if isinstance(data, (str, Path)):
            path = Path(data).expanduser()
            if not path.is_file():
                raise GenularValidationError(f"Dataset file not found: {path}")
            ext = path.suffix.lower().lstrip(".")
            mime_map = {
                "csv": "text/csv",
                "tsv": "text/tab-separated-values",
                "txt": "text/tab-separated-values",
                "json": "application/json",
                "parquet": "application/octet-stream",
                "pq": "application/octet-stream",
                "h5ad": "application/octet-stream",
            }
            form_data: dict[str, Any] = {
                "workflow": wf,
                "context": context,
                "baseline": baseline,
                "gene_set": gene_set,
                "retention_ttl": retention_ttl,
                "donor_col": donor_col,
                "cluster_col": cluster_col,
            }
            if title:
                form_data["title"] = title
            if target_cell_id:
                form_data["target_cell_id"] = target_cell_id
            if cluster_cell_map:
                import json

                form_data["cluster_cell_map"] = json.dumps(cluster_cell_map)

            files = {"dataset_file": (path.name, path.read_bytes(), mime_map.get(ext, "application/octet-stream"))}
            resp = self._t.request_json(
                "POST",
                "/api/v1/csi2/jobs",
                data=form_data,
                files=files,
                headers=headers,
                use_cache=False,
            )
        elif isinstance(data, pd.DataFrame):
            if data.empty:
                raise GenularValidationError("Input DataFrame cannot be empty.")
            buf = io.StringIO()
            data.to_csv(buf, index=False)
            body: dict[str, Any] = {
                "workflow": wf,
                "context": context,
                "baseline": baseline,
                "gene_set": gene_set,
                "retention_ttl": retention_ttl,
                "donor_col": donor_col,
                "cluster_col": cluster_col,
                "input_format": "csv",
                "csv_text": buf.getvalue(),
            }
            if title:
                body["title"] = title
            if target_cell_id:
                body["target_cell_id"] = target_cell_id
            if cluster_cell_map:
                body["cluster_cell_map"] = cluster_cell_map
            resp = self._t.request_json(
                "POST",
                "/api/v1/csi2/jobs",
                json_body=body,
                headers=headers,
                use_cache=False,
            )
        elif isinstance(data, list):
            body = {
                "workflow": wf,
                "context": context,
                "baseline": baseline,
                "gene_set": gene_set,
                "retention_ttl": retention_ttl,
                "donor_col": donor_col,
                "cluster_col": cluster_col,
                "rows": data,
            }
            if title:
                body["title"] = title
            if target_cell_id:
                body["target_cell_id"] = target_cell_id
            if cluster_cell_map:
                body["cluster_cell_map"] = cluster_cell_map
            resp = self._t.request_json(
                "POST",
                "/api/v1/csi2/jobs",
                json_body=body,
                headers=headers,
                use_cache=False,
            )
        elif isinstance(data, dict):
            body = {
                "workflow": wf,
                "context": context,
                "baseline": baseline,
                "gene_set": gene_set,
                "retention_ttl": retention_ttl,
                "donor_col": donor_col,
                "cluster_col": cluster_col,
                "cluster_markers": data,
            }
            if title:
                body["title"] = title
            if target_cell_id:
                body["target_cell_id"] = target_cell_id
            if cluster_cell_map:
                body["cluster_cell_map"] = cluster_cell_map
            resp = self._t.request_json(
                "POST",
                "/api/v1/csi2/jobs",
                json_body=body,
                headers=headers,
                use_cache=False,
            )
        else:
            raise GenularValidationError(
                "data must be a pandas DataFrame, list of row dicts, cluster_markers dict, or file Path."
            )

        job_obj = resp.get("job") if isinstance(resp, dict) else resp
        return CohortJobHandle.model_validate(job_obj if isinstance(job_obj, dict) else {})

    def get_job(
        self,
        job_id: str,
        *,
        include_result: bool = True,
        passphrase: str | None = None,
    ) -> dict[str, Any]:
        """Poll job status or fetch decrypted result payload (`GET /api/v1/csi2/jobs/{jobId}`)."""
        jid = str(job_id or "").strip()
        if not jid:
            raise GenularValidationError("job_id is required.")
        headers = {"X-CSI-Passphrase": passphrase.strip()} if passphrase and passphrase.strip() else None
        return self._t.request_json(
            "GET",
            f"/api/v1/csi2/jobs/{jid}",
            params={"includeResult": 1 if include_result else 0},
            headers=headers,
            use_cache=False,
        )

    def wait_for_job(
        self,
        job_id: str,
        *,
        poll_interval: float = 0.75,
        max_wait: float = 300.0,
        passphrase: str | None = None,
        shred_after_fetch: bool = False,
    ) -> dict[str, Any]:
        """Wait with adaptive backoff until an async Cohort CSI job finishes and return its decrypted payload."""
        deadline = time.monotonic() + max(5.0, float(max_wait))
        delay = max(0.3, float(poll_interval))

        while True:
            payload = self.get_job(job_id, include_result=True, passphrase=passphrase)
            status = str(payload.get("status") or "").lower()
            if status == "completed":
                if payload.get("result_locked"):
                    raise GenularError(
                        payload.get("lock_message")
                        or "Zero-knowledge passphrase required to decrypt completed job result.",
                        status_code=403,
                        endpoint=f"/api/v1/csi2/jobs/{job_id}",
                    )
                if shred_after_fetch:
                    self.shred_job(job_id)
                return payload
            if status == "failed":
                raise GenularError(
                    f"Cohort CSI job {job_id} failed: {payload.get('error_message') or 'Unknown worker error'}",
                    status_code=500,
                    endpoint=f"/api/v1/csi2/jobs/{job_id}",
                    payload=payload,
                )
            if status == "shredded":
                raise GenularError(
                    f"Cohort CSI job {job_id} has already been cryptographically shredded.",
                    status_code=410,
                    endpoint=f"/api/v1/csi2/jobs/{job_id}",
                )
            if time.monotonic() >= deadline:
                raise GenularError(
                    f"Timed out waiting for Cohort CSI job {job_id} after {max_wait:.0f}s (last status: {status}).",
                    endpoint=f"/api/v1/csi2/jobs/{job_id}",
                )
            time.sleep(delay)
            delay = min(3.0, delay * 1.25)

    def shred_job(self, job_id: str) -> dict[str, Any]:
        """1-Click Crypto-Shred: destroy per-job AES-256-GCM key and overwrite encrypted artifacts."""
        jid = str(job_id or "").strip()
        if not jid:
            raise GenularValidationError("job_id is required.")
        return self._t.request_json("DELETE", f"/api/v1/csi2/jobs/{jid}", use_cache=False)

    def export_job(
        self,
        job_id: str,
        *,
        output_format: str = "csv",
        passphrase: str | None = None,
    ) -> str | pd.DataFrame:
        """Download formula-safe CSV/TSV/JSON export for a completed Cohort CSI job."""
        jid = str(job_id or "").strip()
        fmt = output_format.lower().strip()
        headers = {"X-CSI-Passphrase": passphrase.strip()} if passphrase and passphrase.strip() else None
        raw_fmt = "csv" if fmt == "dataframe" else fmt
        resp = self._t.request_raw(
            "GET",
            f"/api/v1/csi2/jobs/{jid}/export",
            params={"format": raw_fmt},
            headers=headers,
        )
        if fmt == "dataframe":
            return pd.read_csv(io.StringIO(resp.text), comment="#")
        return resp.text

    # -------------------------------------------------------------------------
    # High-level synchronous workflow wrappers (submit -> poll -> DataFrame)
    # -------------------------------------------------------------------------
    def audit_markers(
        self,
        data: pd.DataFrame | list[dict[str, Any]] | dict[str, Any] | str | Path,
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        retention_ttl: str = "24h",
        passphrase: str | None = None,
        shred_after_fetch: bool = False,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Run Workflow 1 (Cluster Marker Audit & Artifact Screener) and return provenance-stamped results."""
        handle = self.submit_job(
            "marker_audit",
            data=data,
            context=context,
            baseline=baseline,
            gene_set=gene_set,
            retention_ttl=retention_ttl,
            passphrase=passphrase,
        )
        completed = self.wait_for_job(
            handle.job_id,
            passphrase=passphrase,
            shred_after_fetch=shred_after_fetch,
        )
        res = completed.get("result") or {}
        if not as_dataframe:
            return res
        df = pd.DataFrame(res.get("audited_markers") or [])
        df.attrs["genular_cluster_summaries"] = res.get("cluster_summaries") or []
        df.attrs["genular_job_id"] = handle.job_id
        return attach_provenance(df, res, endpoint="/api/v1/csi2/jobs")

    def annotate_clusters(
        self,
        data: pd.DataFrame | list[dict[str, Any]] | dict[str, Any] | str | Path,
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        retention_ttl: str = "24h",
        passphrase: str | None = None,
        shred_after_fetch: bool = False,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Run Workflow 2 (Context- & Ontology-Aware Cell-Type Annotator with CL DAG fallback)."""
        handle = self.submit_job(
            "cluster_annotator",
            data=data,
            context=context,
            baseline=baseline,
            gene_set=gene_set,
            retention_ttl=retention_ttl,
            passphrase=passphrase,
        )
        completed = self.wait_for_job(
            handle.job_id,
            passphrase=passphrase,
            shred_after_fetch=shred_after_fetch,
        )
        res = completed.get("result") or {}
        if not as_dataframe:
            return res
        df = pd.DataFrame(res.get("cluster_annotations") or [])
        df.attrs["genular_mapping_snippets"] = res.get("mapping_snippets") or {}
        df.attrs["genular_job_id"] = handle.job_id
        return attach_provenance(df, res, endpoint="/api/v1/csi2/jobs")

    def score_cohort_csi(
        self,
        data: pd.DataFrame | list[dict[str, Any]] | str | Path,
        *,
        context: str = "overall",
        baseline: str = "primary",
        gene_set: str = "all",
        donor_col: str = "donor_id",
        cluster_col: str = "cluster",
        cluster_cell_map: dict[str, str] | None = None,
        retention_ttl: str = "24h",
        passphrase: str | None = None,
        shred_after_fetch: bool = False,
        as_dataframe: bool = True,
    ) -> pd.DataFrame | dict[str, Any]:
        """Run Workflow 3 (Donor-Aware Cohort CSI Scorer + Atlas Consensus ΔCSI Comparator)."""
        handle = self.submit_job(
            "cohort_csi_scorer",
            data=data,
            context=context,
            baseline=baseline,
            gene_set=gene_set,
            donor_col=donor_col,
            cluster_col=cluster_col,
            cluster_cell_map=cluster_cell_map,
            retention_ttl=retention_ttl,
            passphrase=passphrase,
        )
        completed = self.wait_for_job(
            handle.job_id,
            passphrase=passphrase,
            shred_after_fetch=shred_after_fetch,
        )
        res = completed.get("result") or {}
        if not as_dataframe:
            return res
        df = pd.DataFrame(res.get("comparisons") or [])
        df.attrs["genular_cluster_summaries"] = res.get("cluster_summaries") or []
        df.attrs["genular_job_id"] = handle.job_id
        return attach_provenance(df, res, endpoint="/api/v1/csi2/jobs")

    # -------------------------------------------------------------------------
    # Shareable Cohort Audit Reports (/api/v1/csi2/reports -> /audit/<slug>)
    # -------------------------------------------------------------------------
    def create_report(
        self,
        job_id: str,
        *,
        title: str | None = None,
        password: str | None = None,
        expires_in: str = "90d",
        notes: str | None = None,
        delta_csi_job_id: str | None = None,
        source_tool: str = "sdk",
        input_stats: dict[str, Any] | None = None,
        shred_source_job: bool = True,
        passphrase: str | None = None,
    ) -> dict[str, Any]:
        """Publish an immutable shareable report URL (`/audit/<slug>`) from a completed job."""
        jid = str(job_id or "").strip()
        if not jid:
            raise GenularValidationError("job_id is required to publish a shareable report.")
        body: dict[str, Any] = {
            "job_id": jid,
            "expires_in": str(expires_in or "90d").strip().lower(),
            "source_tool": str(source_tool or "sdk").strip(),
            "shred_source_job": bool(shred_source_job),
        }
        if title:
            body["title"] = str(title).strip()
        if password and str(password).strip():
            body["password"] = str(password).strip()
        if notes:
            body["notes"] = str(notes).strip()
        if delta_csi_job_id:
            body["delta_csi_job_id"] = str(delta_csi_job_id).strip()
        if input_stats:
            body["input_stats"] = dict(input_stats)

        headers = {"X-CSI-Passphrase": passphrase.strip()} if passphrase and passphrase.strip() else None
        return self._t.request_json(
            "POST",
            "/api/v1/csi2/reports",
            json_body=body,
            headers=headers,
            use_cache=False,
        )

    def list_reports(self, *, limit: int = 50) -> list[dict[str, Any]]:
        """List active shareable audit reports created by the active API key / account."""
        data = self._t.request_json(
            "GET",
            "/api/v1/csi2/reports",
            params={"limit": max(1, min(100, int(limit)))},
            use_cache=False,
        )
        return list(data.get("reports") or []) if isinstance(data, dict) else []

    def get_report(self, slug: str, *, password: str | None = None) -> dict[str, Any]:
        """Retrieve a shareable audit report by slug (passing `X-Audit-Password` if protected)."""
        s = str(slug or "").strip()
        if not s:
            raise GenularValidationError("Report slug is required.")
        headers = {"X-Audit-Password": password.strip()} if password and password.strip() else None
        return self._t.request_json(
            "GET",
            f"/api/v1/csi2/reports/{s}",
            headers=headers,
            use_cache=False,
        )

    def delete_report(self, slug: str) -> dict[str, Any]:
        """Revoke and purge a shareable audit report owned by the active account."""
        s = str(slug or "").strip()
        if not s:
            raise GenularValidationError("Report slug is required.")
        return self._t.request_json("DELETE", f"/api/v1/csi2/reports/{s}", use_cache=False)

    def audit(
        self,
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
    ) -> AuditReport:
        """Audit Scanpy `rank_genes_groups`, Seurat `FindAllMarkers`, or `AnnData` against Genular CSI and return a shareable report URL."""
        from ..tl import extract_adata_donor_pseudobulk, prepare_markers_for_audit
        from ..version import __version__

        norm_df, source_tool, input_stats = prepare_markers_for_audit(
            markers_or_adata,
            groupby=groupby,
            rank_genes_key=rank_genes_key,
            min_log2fc=min_log2fc,
            max_padj=max_padj,
            top_n_per_cluster=top_n_per_cluster,
        )
        input_stats["sdk_version"] = __version__

        handle = self.submit_job(
            "marker_audit",
            data=norm_df,
            title=title,
            context=context,
            baseline=baseline,
            gene_set=gene_set,
            cluster_cell_map=cluster_cell_map,
            retention_ttl="1h" if (share and shred_source_job) else "24h",
        )
        completed = self.wait_for_job(handle.job_id, shred_after_fetch=False)
        res = completed.get("result") or {}

        donor_job_id: str | None = None
        donor_shifts_df: pd.DataFrame | None = None
        pb_df = pseudobulk
        if pb_df is None and donor_key and hasattr(markers_or_adata, "obs") and hasattr(markers_or_adata, "var_names"):
            pb_df = extract_adata_donor_pseudobulk(markers_or_adata, donor_key=donor_key, groupby=groupby)

        if pb_df is not None and isinstance(pb_df, pd.DataFrame) and not pb_df.empty:
            donor_handle = self.submit_job(
                "cohort_csi_scorer",
                data=pb_df,
                title=f"{title or 'Cohort'} (Donor ΔCSI)",
                context=context,
                baseline=baseline,
                gene_set=gene_set,
                cluster_cell_map=cluster_cell_map,
                retention_ttl="1h" if (share and shred_source_job) else "24h",
            )
            donor_done = self.wait_for_job(donor_handle.job_id, shred_after_fetch=False)
            donor_res = donor_done.get("result") or {}
            donor_job_id = donor_handle.job_id
            donor_shifts_df = pd.DataFrame(donor_res.get("comparisons") or [])

        report_meta: dict[str, Any] = {}
        if share:
            report_meta = self.create_report(
                handle.job_id,
                title=title,
                password=password,
                expires_in=expires_in,
                notes=notes,
                delta_csi_job_id=donor_job_id,
                source_tool=source_tool,
                input_stats=input_stats,
                shred_source_job=shred_source_job,
            )
        elif shred_source_job:
            try:
                self.shred_job(handle.job_id)
                if donor_job_id:
                    self.shred_job(donor_job_id)
            except Exception:
                pass

        df = pd.DataFrame(res.get("audited_markers") or [])
        clusters_df = pd.DataFrame(res.get("cluster_summaries") or [])
        attach_provenance(df, res, endpoint="/api/v1/csi2/reports")
        prov = ReleaseProvenance.from_api_payload(report_meta or res)

        report = AuditReport(
            url=str(report_meta.get("url") or report_meta.get("share_url") or ""),
            slug=str(report_meta.get("slug") or ""),
            title=str(report_meta.get("title") or title or "Cohort Marker Audit Report"),
            password_protected=bool(report_meta.get("is_password_protected", bool(password))),
            retention=str(report_meta.get("retention") or expires_in),
            created_at=report_meta.get("created_at"),
            expires_at=report_meta.get("expires_at"),
            delta_csi_mode=str(
                report_meta.get("delta_csi_mode")
                or ("donor_replicated" if donor_shifts_df is not None else "de_estimated")
            ),
            context=context,
            df=df,
            clusters=clusters_df,
            donor_shifts=donor_shifts_df,
            summary=dict(report_meta.get("summary") or res.get("summary") or {}),
            provenance=prov,
            intelligence=res.get("intelligence") if isinstance(res.get("intelligence"), dict) else None,
            job_id=handle.job_id,
            raw=res,
            _cohort_endpoint=self,
        )

        if open_browser and report.url:
            report.open()
        return report
