"""Thread-safe GenularClient singleton factory with MCP User-Agent attribution."""

from __future__ import annotations

import os
import threading
from typing import Any

from genular import GenularClient
from genular.config import GenularConfig, credentials_file_path, load_saved_credentials, mask_api_key

from .citations import register_url

_LOCK = threading.Lock()
_CLIENT: GenularClient | None = None
_CLIENT_SIG: tuple[Any, ...] | None = None


def get_mcp_client() -> GenularClient:
    """Return a cached thread-safe `GenularClient(client_interface='mcp')` matching active config."""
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
    """Close and clear the cached MCP client singleton (primarily for tests)."""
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
    """Return safe, redacted authentication state for diagnostics and quota messages."""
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
        "register_url": register_url("genular-mcp", base_url=cfg.base_url),
    }
