"""Thread-safe GenularClient factory supporting local stdio and isolated per-request HTTP contexts."""

from __future__ import annotations

import contextvars
import os
import platform
import re
import sys
import threading
from collections.abc import Iterator
from contextlib import contextmanager
from dataclasses import dataclass, field
from typing import Any
from urllib.parse import urlparse

from genular import GenularClient
from genular.config import (
    DEFAULT_BASE_URL,
    GenularConfig,
    credentials_file_path,
    load_saved_credentials,
    mask_api_key,
)

from .citations import register_url
from .version import __version__

_LOCK = threading.Lock()
_CLIENT: GenularClient | None = None
_CLIENT_SIG: tuple[Any, ...] | None = None

_SAFE_IP_RE = re.compile(r"^[0-9a-fA-F:.]{3,64}$")


def build_http_mcp_user_agent() -> str:
    """Build the canonical User-Agent for Hosted Streamable HTTP MCP requests."""
    py_ver = f"{sys.version_info.major}.{sys.version_info.minor}"
    os_name = (platform.system() or "Linux").strip() or "Linux"
    return f"genular-mcp/{__version__} (Python/{py_ver}; {os_name}; streamable-http; +https://genular.atomic-lab.org)"


def _sanitize_client_ip(raw_ip: str | None) -> str | None:
    if not raw_ip:
        return None
    first = str(raw_ip).split(",")[0].strip()
    if first and _SAFE_IP_RE.match(first):
        return first
    return None


@dataclass
class HttpRequestContext:
    """Per-request isolated credentials and routing metadata for Streamable HTTP MCP."""

    api_key: str | None = field(default=None, repr=False)
    auth_source: str = "anonymous"
    client_ip: str | None = None
    api_base_url: str = DEFAULT_BASE_URL
    public_base_url: str = DEFAULT_BASE_URL
    timeout: float = 45.0
    max_retries: int = 1
    _client: GenularClient | None = field(default=None, init=False, repr=False)

    def get_or_create_client(self) -> GenularClient:
        if self._client is not None:
            return self._client

        extra_headers: dict[str, str] = {}
        api_host = (urlparse(self.api_base_url).netloc or "").strip().lower()
        pub_host = (urlparse(self.public_base_url).netloc or "").strip().lower()
        if pub_host and api_host and api_host != pub_host:
            extra_headers["Host"] = pub_host

        clean_ip = _sanitize_client_ip(self.client_ip)
        if clean_ip:
            extra_headers["CF-Connecting-IP"] = clean_ip
            extra_headers["X-Forwarded-For"] = clean_ip

        # Pass explicit empty string when anonymous so GenularConfig.resolve NEVER reads
        # server environment variables or local credential files.
        self._client = GenularClient(
            api_key=self.api_key if self.api_key else "",
            base_url=self.api_base_url,
            timeout=self.timeout,
            max_retries=self.max_retries,
            enable_cache=False,
            auto_pace_rate_limit=False,
            client_interface="mcp",
            user_agent=build_http_mcp_user_agent(),
            extra_headers=extra_headers or None,
        )
        return self._client

    def close(self) -> None:
        if self._client is not None:
            try:
                self._client.close()
            except Exception:
                pass
            self._client = None


_HTTP_REQUEST_CTX: contextvars.ContextVar[HttpRequestContext | None] = contextvars.ContextVar(
    "genular_mcp_http_request_ctx",
    default=None,
)


@contextmanager
def http_request_scope(
    *,
    api_key: str | None = None,
    auth_source: str = "anonymous",
    client_ip: str | None = None,
    api_base_url: str = DEFAULT_BASE_URL,
    public_base_url: str = DEFAULT_BASE_URL,
    timeout: float = 45.0,
    max_retries: int = 1,
) -> Iterator[HttpRequestContext]:
    """Bind an isolated per-request Genular HTTP context for the duration of one MCP HTTP call."""
    clean_key = api_key.strip() if isinstance(api_key, str) and api_key.strip() else None
    ctx = HttpRequestContext(
        api_key=clean_key,
        auth_source=auth_source if clean_key else "anonymous",
        client_ip=_sanitize_client_ip(client_ip),
        api_base_url=api_base_url.rstrip("/"),
        public_base_url=public_base_url.rstrip("/"),
        timeout=timeout,
        max_retries=max_retries,
    )
    token = _HTTP_REQUEST_CTX.set(ctx)
    try:
        yield ctx
    finally:
        ctx.close()
        _HTTP_REQUEST_CTX.reset(token)


def get_active_http_context() -> HttpRequestContext | None:
    """Return the active per-request HTTP context if inside a hosted HTTP call, else None."""
    return _HTTP_REQUEST_CTX.get()


def get_public_base_url(client: Any | None = None) -> str:
    """Return the canonical public website base URL for clickable `/details-*` citations."""
    http_ctx = _HTTP_REQUEST_CTX.get()
    if http_ctx is not None:
        return http_ctx.public_base_url
    if client is not None:
        cfg = getattr(client, "config", None)
        if cfg is not None and getattr(cfg, "base_url", None):
            return str(cfg.base_url).rstrip("/")
    return GenularConfig.resolve().base_url.rstrip("/")


def get_mcp_client() -> GenularClient:
    """Return an isolated per-request client in HTTP mode, or a cached singleton in stdio mode."""
    http_ctx = _HTTP_REQUEST_CTX.get()
    if http_ctx is not None:
        return http_ctx.get_or_create_client()

    global _CLIENT, _CLIENT_SIG
    cfg = GenularConfig.resolve()
    sig = (cfg.api_key, cfg.base_url, cfg.timeout, cfg.enable_cache)
    with _LOCK:
        if _CLIENT is None or _CLIENT_SIG != sig:
            if _CLIENT is not None:
                try:
                    _CLIENT.close()
                except Exception:
                    pass
            _CLIENT = GenularClient(client_interface="mcp")
            _CLIENT_SIG = sig
        return _CLIENT


def reset_mcp_client() -> None:
    """Close and clear the cached stdio MCP client singleton (primarily for tests)."""
    global _CLIENT, _CLIENT_SIG
    with _LOCK:
        if _CLIENT is not None:
            try:
                _CLIENT.close()
            except Exception:
                pass
        _CLIENT = None
        _CLIENT_SIG = None


def get_auth_context() -> dict[str, Any]:
    """Return safe, redacted authentication state and public citation base URL."""
    http_ctx = _HTTP_REQUEST_CTX.get()
    if http_ctx is not None:
        return {
            "authenticated": bool(http_ctx.api_key),
            "auth_source": http_ctx.auth_source,
            "api_key_masked": mask_api_key(http_ctx.api_key),
            "base_url": http_ctx.public_base_url,
            "cache_enabled": False,
            "transport": "streamable-http",
            "register_url": register_url("genular-mcp", base_url=http_ctx.public_base_url),
        }

    cfg = GenularConfig.resolve()
    env_key = os.environ.get("GENULAR_API_KEY", "").strip()
    saved = load_saved_credentials()
    saved_key = str(saved.get("api_key") or "").strip()

    if env_key:
        source = "env:GENULAR_API_KEY"
    elif saved_key:
        source = f"file:{credentials_file_path()}"
    elif cfg.api_key:
        source = "configured"
    else:
        source = "anonymous"

    return {
        "authenticated": bool(cfg.api_key),
        "auth_source": source,
        "api_key_masked": mask_api_key(cfg.api_key),
        "base_url": cfg.base_url,
        "cache_enabled": cfg.enable_cache,
        "transport": "stdio",
        "register_url": register_url("genular-mcp", base_url=cfg.base_url),
    }
