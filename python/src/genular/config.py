"""Configuration, API key resolution, and secure credential storage for Genular."""

from __future__ import annotations

import json
import os
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

DEFAULT_BASE_URL = "https://genular.atomic-lab.org"


def mask_api_key(api_key: str | None) -> str:
    """Return a redacted representation of an API key safe for logs and tracebacks."""
    if not api_key:
        return "<unset>"
    clean = api_key.strip()
    if len(clean) <= 10:
        return "***"
    return f"{clean[:6]}...{clean[-4:]}"


def get_config_dir() -> Path:
    """Return the user configuration directory (`~/.config/genular` or `$GENULAR_CONFIG_DIR`)."""
    override = os.environ.get("GENULAR_CONFIG_DIR", "").strip()
    if override:
        return Path(override).expanduser()
    xdg = os.environ.get("XDG_CONFIG_HOME", "").strip()
    base = Path(xdg).expanduser() if xdg else (Path.home() / ".config")
    return base / "genular"


def get_cache_dir() -> Path:
    """Return the user cache directory (`~/.cache/genular` or `$GENULAR_CACHE_DIR`)."""
    override = os.environ.get("GENULAR_CACHE_DIR", "").strip()
    if override:
        return Path(override).expanduser()
    xdg = os.environ.get("XDG_CACHE_HOME", "").strip()
    base = Path(xdg).expanduser() if xdg else (Path.home() / ".cache")
    return base / "genular"


def credentials_file_path() -> Path:
    """Return the path to the local credentials JSON file (`0600` permissions)."""
    return get_config_dir() / "credentials.json"


def load_saved_credentials() -> dict[str, Any]:
    """Load persisted credentials from `~/.config/genular/credentials.json` if present."""
    path = credentials_file_path()
    if not path.is_file():
        return {}
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except Exception:
        return {}


def save_credentials(*, api_key: str, base_url: str | None = None) -> Path:
    """Persist API credentials to `~/.config/genular/credentials.json` with `0600` permissions."""
    cfg_dir = get_config_dir()
    cfg_dir.mkdir(parents=True, exist_ok=True)
    try:
        os.chmod(cfg_dir, 0o700)
    except OSError:
        pass
    path = credentials_file_path()
    payload: dict[str, Any] = {"api_key": api_key.strip()}
    if base_url:
        payload["base_url"] = base_url.strip().rstrip("/")
    path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    try:
        os.chmod(path, 0o600)
    except OSError:
        pass
    return path


def clear_saved_credentials() -> bool:
    """Delete persisted credentials file if present."""
    path = credentials_file_path()
    if path.is_file():
        path.unlink()
        return True
    return False


@dataclass
class GenularConfig:
    """Runtime configuration for a Genular client session."""

    api_key: str | None = field(default=None, repr=False)
    base_url: str = DEFAULT_BASE_URL
    timeout: float = 60.0
    max_retries: int = 3
    enable_cache: bool = True
    cache_ttl_seconds: int = 3600
    auto_pace_rate_limit: bool = True
    verify_ssl: bool = True

    def __repr__(self) -> str:
        return (
            f"GenularConfig(base_url={self.base_url!r}, api_key={mask_api_key(self.api_key)!r}, "
            f"timeout={self.timeout}, max_retries={self.max_retries}, enable_cache={self.enable_cache})"
        )

    @classmethod
    def resolve(
        cls,
        *,
        api_key: str | None = None,
        base_url: str | None = None,
        timeout: float | None = None,
        max_retries: int | None = None,
        enable_cache: bool | None = None,
        cache_ttl_seconds: int | None = None,
        auto_pace_rate_limit: bool | None = None,
        verify_ssl: bool | None = None,
    ) -> GenularConfig:
        """Resolve configuration from explicit args -> global module state -> env vars -> saved file."""
        saved = load_saved_credentials()
        resolved_key = (
            api_key
            if api_key is not None
            else (
                _GLOBAL_DEFAULTS.api_key
                or os.environ.get("GENULAR_API_KEY", "").strip()
                or str(saved.get("api_key") or "").strip()
                or None
            )
        )
        if resolved_key is not None:
            resolved_key = resolved_key.strip() or None

        raw_url = (
            base_url
            or (_GLOBAL_DEFAULTS.base_url if _GLOBAL_BASE_URL_OVERRIDDEN else None)
            or os.environ.get("GENULAR_BASE_URL", "").strip()
            or str(saved.get("base_url") or "").strip()
            or DEFAULT_BASE_URL
        )
        resolved_url = raw_url.strip().rstrip("/")

        env_cache = os.environ.get("GENULAR_ENABLE_CACHE", "").strip().lower()
        resolved_cache = (
            enable_cache
            if enable_cache is not None
            else (
                False
                if env_cache in {"0", "false", "no", "off"}
                else _GLOBAL_DEFAULTS.enable_cache
            )
        )

        return cls(
            api_key=resolved_key,
            base_url=resolved_url,
            timeout=timeout if timeout is not None else _GLOBAL_DEFAULTS.timeout,
            max_retries=max_retries if max_retries is not None else _GLOBAL_DEFAULTS.max_retries,
            enable_cache=resolved_cache,
            cache_ttl_seconds=(
                cache_ttl_seconds if cache_ttl_seconds is not None else _GLOBAL_DEFAULTS.cache_ttl_seconds
            ),
            auto_pace_rate_limit=(
                auto_pace_rate_limit
                if auto_pace_rate_limit is not None
                else _GLOBAL_DEFAULTS.auto_pace_rate_limit
            ),
            verify_ssl=verify_ssl if verify_ssl is not None else _GLOBAL_DEFAULTS.verify_ssl,
        )


_GLOBAL_DEFAULTS = GenularConfig()
_GLOBAL_BASE_URL_OVERRIDDEN = False


def configure(
    *,
    api_key: str | None = None,
    base_url: str | None = None,
    timeout: float | None = None,
    max_retries: int | None = None,
    enable_cache: bool | None = None,
    cache_ttl_seconds: int | None = None,
    auto_pace_rate_limit: bool | None = None,
    verify_ssl: bool | None = None,
    persist: bool = False,
) -> GenularConfig:
    """Configure module-wide defaults for top-level `genular.*` and `genular.tl.*` calls."""
    global _GLOBAL_BASE_URL_OVERRIDDEN
    if api_key is not None:
        _GLOBAL_DEFAULTS.api_key = api_key.strip() or None
    if base_url is not None:
        _GLOBAL_DEFAULTS.base_url = base_url.strip().rstrip("/")
        _GLOBAL_BASE_URL_OVERRIDDEN = True
    if timeout is not None:
        _GLOBAL_DEFAULTS.timeout = float(timeout)
    if max_retries is not None:
        _GLOBAL_DEFAULTS.max_retries = int(max_retries)
    if enable_cache is not None:
        _GLOBAL_DEFAULTS.enable_cache = bool(enable_cache)
    if cache_ttl_seconds is not None:
        _GLOBAL_DEFAULTS.cache_ttl_seconds = int(cache_ttl_seconds)
    if auto_pace_rate_limit is not None:
        _GLOBAL_DEFAULTS.auto_pace_rate_limit = bool(auto_pace_rate_limit)
    if verify_ssl is not None:
        _GLOBAL_DEFAULTS.verify_ssl = bool(verify_ssl)

    if persist and _GLOBAL_DEFAULTS.api_key:
        save_credentials(
            api_key=_GLOBAL_DEFAULTS.api_key,
            base_url=_GLOBAL_DEFAULTS.base_url if _GLOBAL_BASE_URL_OVERRIDDEN else None,
        )

    return GenularConfig.resolve()
