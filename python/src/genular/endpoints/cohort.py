"""Cohort Analysis (`/api/v1/csi2/*`): encrypted user-data marker audit, ontology annotation & donor CSI scoring."""

from __future__ import annotations

import io
import time
from pathlib import Path
from typing import Any

import pandas as pd

from .._http import SyncTransport
from ..exceptions import GenularError, GenularValidationError
from ..models import CohortJobHandle, CohortQuotaStatus, attach_provenance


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
