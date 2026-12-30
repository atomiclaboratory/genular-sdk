"""Resilient sync & async HTTP transports with adaptive rate-limit pacing and secret redaction."""

from __future__ import annotations

import asyncio
import hashlib
import platform
import random
import sys
import time
from typing import Any

import httpx

from ._cache import ReleaseBoundCache
from .config import GenularConfig
from .exceptions import (
    GenularAuthError,
    GenularError,
    GenularNotFoundError,
    GenularQuotaExceededError,
    GenularRateLimitError,
    GenularServerError,
    GenularValidationError,
)
from .version import __version__


def build_user_agent(interface: str = "sdk") -> str:
    """Build a standard, pure-ASCII, non-PII HTTP User-Agent identifying SDK runtime."""
    raw_iface = str(interface).strip().lower()
    iface = raw_iface if raw_iface in {"sdk", "cli", "mcp"} else "sdk"
    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}"
    os_name = (platform.system() or "Unknown").strip() or "Unknown"
    return f"genular-python/{__version__} (Python/{py_ver}; {os_name}; {iface}; +https://genular.atomic-lab.org)"


USER_AGENT = build_user_agent("sdk")

# Read-only POST endpoints safe to cache locally against active release_tag
CACHEABLE_POST_PREFIXES = (
    "/api/v1/gene/search",
    "/api/v1/gene/contexts",
    "/api/v1/genes/",
    "/api/v1/phenotypes/",
    "/api/v1/ecosystem/",
    "/api/v1/csi2/archival-lookup",
    "/api/v1/cells/search",
    "/api/v1/cells/suggest",
    "/api/v1/cells/contexts",
    "/api/v1/cells/getTopBottomGenes",
    "/api/v1/cells/getTopBottomGenesSymbol",
    "/api/v1/cells/anchorGenes",
    "/api/v1/cell/",
    "/api/v1/cell-address/compile",
    "/api/v1/cell-address/organ-drilldown",
    "/api/v1/cell-address/verify-single-cell",
    "/api/v1/cell-forge/validate-genes",
    "/api/v1/cell-forge/analyze",
    "/api/v1/cell-forge/compare",
    "/api/v1/cell-forge/compare-cells",
    "/api/v1/cell-forge/cell-plasticity",
    "/api/v1/cell-forge/query-by-annotation",
    "/api/v1/cell-forge/pathway-analysis",
    "/api/v1/cell-forge/pathway-profile-from-state",
    "/api/v1/cell-forge/compare-pathway-profiles",
    "/api/v1/cell-forge/enhance-pathway-comparison",
    "/api/v1/cell-forge/gsea-details",
    "/api/v1/cell-forge/trajectory",
    "/api/v1/cell-forge/trajectory-heatmap",
    "/api/v1/disease/",
    "/api/v1/pathways/",
    "/api/v1/tissue/",
    "/api/v1/tissues/",
    "/api/v1/expression/dotplot",
    "/api/v1/proteome/",
    "/api/v1/modulation/restore",
    "/api/v1/drug/",
    "/api/v1/network/contextual",
    "/api/v1/motifs/cooccurrence",
    "/api/v1/pfam/cooccurrence",
)


def _extract_error_message(resp: httpx.Response) -> tuple[str, dict[str, Any]]:
    payload: dict[str, Any] = {}
    try:
        parsed = resp.json()
        if isinstance(parsed, dict):
            payload = parsed
    except Exception:
        pass
    msg = (
        payload.get("message")
        or payload.get("error")
        or (resp.text.strip()[:300] if resp.text else f"HTTP {resp.status_code}")
    )
    return str(msg), payload


def _raise_for_status(resp: httpx.Response, path: str) -> None:
    if resp.status_code < 400:
        return
    msg, payload = _extract_error_message(resp)
    code = resp.status_code
    if code in (401, 403):
        reason = payload.get("reason")
        reason_tag = f" [reason={reason}]" if reason else ""
        raise GenularAuthError(
            f"[{code}]{reason_tag} {msg} (Set GENULAR_API_KEY, call genular.configure(api_key=...), "
            "or register at https://genular.atomic-lab.org/register?src=python-sdk)",
            status_code=code,
            endpoint=path,
            payload=payload,
        )
    if code == 404:
        raise GenularNotFoundError(msg, status_code=404, endpoint=path, payload=payload)
    if code == 400 or code == 422:
        raise GenularValidationError(msg, status_code=code, endpoint=path, payload=payload)
    if code == 429:
        retry_hdr = resp.headers.get("Retry-After")
        retry_after = float(retry_hdr) if retry_hdr and retry_hdr.replace(".", "", 1).isdigit() else None
        if payload.get("status") == "quota_exceeded" or payload.get("error") in (
            "Daily Compute Quota Exceeded",
            "Concurrent Job Cap Reached",
        ):
            raise GenularQuotaExceededError(
                msg, retry_after=retry_after, status_code=429, endpoint=path, payload=payload
            )
        raise GenularRateLimitError(
            msg, retry_after=retry_after, status_code=429, endpoint=path, payload=payload
        )
    if code >= 500:
        raise GenularServerError(msg, status_code=code, endpoint=path, payload=payload)
    raise GenularError(msg, status_code=code, endpoint=path, payload=payload)


class SyncTransport:
    """Synchronous HTTP transport with rate-limit telemetry, retries, and release-bound disk cache."""

    def __init__(
        self,
        config: GenularConfig,
        *,
        client_interface: str = "sdk",
        user_agent: str | None = None,
        extra_headers: dict[str, str] | None = None,
    ) -> None:
        self.config = config
        self.user_agent = (
            user_agent.strip() if isinstance(user_agent, str) and user_agent.strip() else build_user_agent(client_interface)
        )
        self._extra_headers: dict[str, str] = {
            str(k): str(v)
            for k, v in (extra_headers or {}).items()
            if str(k).strip() and str(v).strip()
        }
        self.cache = ReleaseBoundCache()
        self._release_tag: str | None = None
        self.last_rate_limit: dict[str, int] = {}
        self._client = httpx.Client(
            base_url=config.base_url,
            timeout=config.timeout,
            verify=config.verify_ssl,
            follow_redirects=True,
        )

    def close(self) -> None:
        self._client.close()

    def _headers(self, extra: dict[str, str] | None = None) -> dict[str, str]:
        hdrs = {
            "User-Agent": self.user_agent,
            "Accept": "application/json",
        }
        if self._extra_headers:
            hdrs.update(self._extra_headers)
        if self.config.api_key:
            hdrs["X-API-Key"] = self.config.api_key
        if extra:
            hdrs.update(extra)
        return hdrs

    def _record_rate_headers(self, resp: httpx.Response) -> None:
        lim = resp.headers.get("X-RateLimit-Limit")
        rem = resp.headers.get("X-RateLimit-Remaining")
        rst = resp.headers.get("X-RateLimit-Reset")
        if lim and lim.isdigit():
            self.last_rate_limit["limit"] = int(lim)
        if rem and rem.isdigit():
            self.last_rate_limit["remaining"] = int(rem)
        if rst and rst.isdigit():
            self.last_rate_limit["reset"] = int(rst)

    def _maybe_pace(self) -> None:
        if not self.config.auto_pace_rate_limit or not self.last_rate_limit:
            return
        rem = self.last_rate_limit.get("remaining")
        rst = self.last_rate_limit.get("reset")
        if rem is not None and rem <= 1 and rst is not None:
            wait = max(0.0, min(5.0, float(rst) - time.time() + 0.15))
            if wait > 0:
                time.sleep(wait)

    def _is_cacheable(self, method: str, path: str, *, use_cache: bool, files: Any) -> bool:
        if not self.config.enable_cache or not use_cache or files is not None:
            return False
        m = method.upper()
        if m == "GET":
            return (
                not path.endswith("/validate_key")
                and not path.endswith("/quota")
                and not path.startswith("/api/v1/csi2/jobs")
            )
        if m == "POST":
            return any(path.startswith(prefix) for prefix in CACHEABLE_POST_PREFIXES)
        return False

    def _auth_scope(self) -> str:
        key = (self.config.api_key or "").strip()
        if not key:
            return "anon"
        return "key:" + hashlib.sha256(key.encode("utf-8")).hexdigest()[:12]

    def _get_release_tag(self) -> str:
        if self._release_tag:
            return self._release_tag
        return "active"

    def _observe_release_tag(self, data: Any) -> None:
        if not isinstance(data, dict):
            return
        rel = data.get("release") or data.get("release_provenance") or data.get("api_provenance")
        if isinstance(rel, dict):
            rid = rel.get("csiReleaseId") or rel.get("release_id")
            gen = rel.get("csiDerivedGenerationId") or rel.get("derived_generation_id")
            if rid:
                self._release_tag = f"{rid}:{gen or ''}"

    def request_raw(
        self,
        method: str,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        json_body: Any = None,
        data: dict[str, Any] | None = None,
        files: Any = None,
        headers: dict[str, str] | None = None,
    ) -> httpx.Response:
        self._maybe_pace()
        hdrs = self._headers(headers)
        last_exc: Exception | None = None

        for attempt in range(self.config.max_retries + 1):
            try:
                resp = self._client.request(
                    method.upper(),
                    path,
                    params=params,
                    json=json_body,
                    data=data,
                    files=files,
                    headers=hdrs,
                )
                self._record_rate_headers(resp)

                if resp.status_code in (429, 502, 503, 504) and attempt < self.config.max_retries:
                    # Do not retry guest daily quota exhaustion
                    if resp.status_code == 429:
                        try:
                            j429 = resp.json()
                            if j429.get("status") == "quota_exceeded" or j429.get("error") in (
                                "Daily Compute Quota Exceeded",
                                "Concurrent Job Cap Reached",
                            ):
                                _raise_for_status(resp, path)
                        except GenularQuotaExceededError:
                            raise
                        except Exception:
                            pass
                    retry_hdr = resp.headers.get("Retry-After")
                    if retry_hdr and retry_hdr.replace(".", "", 1).isdigit():
                        sleep_s = min(15.0, float(retry_hdr) + random.uniform(0.05, 0.25))
                    else:
                        sleep_s = min(10.0, (0.6 * (2**attempt)) + random.uniform(0.05, 0.25))
                    time.sleep(sleep_s)
                    continue

                _raise_for_status(resp, path)
                return resp
            except (httpx.TimeoutException, httpx.TransportError) as exc:
                last_exc = exc
                if attempt < self.config.max_retries:
                    time.sleep(min(8.0, (0.5 * (2**attempt)) + random.uniform(0.05, 0.2)))
                    continue
                raise GenularServerError(
                    f"Network error contacting Genular API ({path}): {exc}",
                    endpoint=path,
                ) from exc

        raise GenularServerError(
            f"Exhausted retries contacting Genular API ({path}): {last_exc}",
            endpoint=path,
        )

    def request_json(
        self,
        method: str,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        json_body: Any = None,
        data: dict[str, Any] | None = None,
        files: Any = None,
        headers: dict[str, str] | None = None,
        use_cache: bool = True,
    ) -> Any:
        no_cache_flag = bool(params and str(params.get("noCache", "0")) == "1")
        cacheable = (not no_cache_flag) and self._is_cacheable(
            method, path, use_cache=use_cache, files=files
        )
        cache_key = ""
        auth_scope = self._auth_scope()
        if cacheable:
            cache_key = ReleaseBoundCache.make_key(
                base_url=self.config.base_url,
                method=method,
                path=path,
                params=params,
                json_body=json_body,
                release_tag=self._get_release_tag(),
                auth_scope=auth_scope,
            )
            cached = self.cache.get(cache_key)
            if cached is not None:
                return cached

        resp = self.request_raw(
            method,
            path,
            params=params,
            json_body=json_body,
            data=data,
            files=files,
            headers=headers,
        )
        parsed = resp.json()
        self._observe_release_tag(parsed)

        if cacheable:
            final_key = ReleaseBoundCache.make_key(
                base_url=self.config.base_url,
                method=method,
                path=path,
                params=params,
                json_body=json_body,
                release_tag=self._get_release_tag(),
                auth_scope=auth_scope,
            )
            self.cache.set(
                final_key,
                parsed,
                ttl_seconds=self.config.cache_ttl_seconds,
                release_tag=self._get_release_tag(),
            )
            if cache_key and cache_key != final_key:
                self.cache.set(
                    cache_key,
                    parsed,
                    ttl_seconds=self.config.cache_ttl_seconds,
                    release_tag=self._get_release_tag(),
                )
        return parsed


class AsyncTransport:
    """Asynchronous HTTP transport (`httpx.AsyncClient`) for parallel batch pipelines."""

    def __init__(
        self,
        config: GenularConfig,
        *,
        max_concurrency: int = 8,
        client_interface: str = "sdk",
    ) -> None:
        self.config = config
        self.user_agent = build_user_agent(client_interface)
        self._sem = asyncio.Semaphore(max(1, max_concurrency))
        self._client = httpx.AsyncClient(
            base_url=config.base_url,
            timeout=config.timeout,
            verify=config.verify_ssl,
            follow_redirects=True,
        )

    async def aclose(self) -> None:
        await self._client.aclose()

    def _headers(self, extra: dict[str, str] | None = None) -> dict[str, str]:
        hdrs = {"User-Agent": self.user_agent, "Accept": "application/json"}
        if self.config.api_key:
            hdrs["X-API-Key"] = self.config.api_key
        if extra:
            hdrs.update(extra)
        return hdrs

    async def request_json(
        self,
        method: str,
        path: str,
        *,
        params: dict[str, Any] | None = None,
        json_body: Any = None,
    ) -> Any:
        hdrs = self._headers()
        async with self._sem:
            for attempt in range(self.config.max_retries + 1):
                try:
                    resp = await self._client.request(
                        method.upper(), path, params=params, json=json_body, headers=hdrs
                    )
                    if resp.status_code in (429, 502, 503, 504) and attempt < self.config.max_retries:
                        retry_hdr = resp.headers.get("Retry-After")
                        sleep_s = (
                            min(15.0, float(retry_hdr) + 0.1)
                            if retry_hdr and retry_hdr.replace(".", "", 1).isdigit()
                            else min(10.0, 0.6 * (2**attempt) + random.uniform(0.05, 0.25))
                        )
                        await asyncio.sleep(sleep_s)
                        continue
                    _raise_for_status(resp, path)
                    return resp.json()
                except (httpx.TimeoutException, httpx.TransportError) as exc:
                    if attempt < self.config.max_retries:
                        await asyncio.sleep(min(8.0, 0.5 * (2**attempt)))
                        continue
                    raise GenularServerError(
                        f"Async network error contacting Genular API ({path}): {exc}",
                        endpoint=path,
                    ) from exc
        raise GenularServerError(f"Async retries exhausted ({path})", endpoint=path)
