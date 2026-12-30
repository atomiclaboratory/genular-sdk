"""Compact JSON serialization and non-throwing error formatting for Genular MCP tools."""

from __future__ import annotations

import math
from typing import Any

import pandas as pd
from genular.exceptions import (
    GenularAuthError,
    GenularError,
    GenularNotFoundError,
    GenularQuotaExceededError,
    GenularRateLimitError,
    GenularServerError,
    GenularValidationError,
)

from .citations import build_response_envelope, make_citation, register_url


def sanitize_value(value: Any, *, max_depth: int = 5, max_list: int = 50) -> Any:
    """Recursively coerce pandas/numpy scalars, NaN/Inf, and large blobs into JSON-safe primitives."""
    if value is None or isinstance(value, (bool, int, str)):
        return value
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return round(value, 6) if abs(value) >= 1e-4 or value == 0.0 else value
    # Handle numpy scalar types without requiring direct numpy import in every call
    if hasattr(value, "item") and callable(value.item):
        try:
            return sanitize_value(value.item(), max_depth=max_depth, max_list=max_list)
        except Exception:
            pass
    if isinstance(value, pd.DataFrame):
        return df_to_records(value, limit=max_list)
    if max_depth <= 0:
        return str(value)[:200]
    if isinstance(value, dict):
        return {
            str(k): sanitize_value(v, max_depth=max_depth - 1, max_list=max_list)
            for k, v in value.items()
        }
    if isinstance(value, (list, tuple, set)):
        items = list(value)[:max_list]
        return [sanitize_value(v, max_depth=max_depth - 1, max_list=max_list) for v in items]
    return str(value)


def df_to_records(
    df: pd.DataFrame | None,
    *,
    columns: list[str] | None = None,
    limit: int = 25,
) -> list[dict[str, Any]]:
    """Convert a pandas DataFrame into a compact list of JSON-safe dictionaries."""
    if df is None or not isinstance(df, pd.DataFrame) or df.empty:
        return []
    sub = df.head(max(1, int(limit)))
    if columns:
        keep = [c for c in columns if c in sub.columns]
        if keep:
            sub = sub[keep]
    records: list[dict[str, Any]] = []
    for row in sub.to_dict(orient="records"):
        cleaned = {str(k): sanitize_value(v) for k, v in row.items()}
        records.append({k: v for k, v in cleaned.items() if v is not None})
    return records


def pick_keys(obj: dict[str, Any] | None, keys: list[str]) -> dict[str, Any]:
    """Select a clean subset of sanitized keys from a dictionary."""
    if not isinstance(obj, dict):
        return {}
    out: dict[str, Any] = {}
    for key in keys:
        if key in obj:
            val = sanitize_value(obj[key])
            if val is not None:
                out[key] = val
    return out


def format_tool_error(
    tool: str,
    exc: Exception,
    *,
    base_url: str | None = None,
) -> dict[str, Any]:
    """Format SDK and API exceptions into structured, non-crashing MCP responses with clear next steps."""
    reg = register_url("genular-mcp", base_url=base_url)

    if isinstance(exc, GenularQuotaExceededError):
        return build_response_envelope(
            tool=tool,
            status="quota_exceeded",
            summary=(
                f"Genular daily guest quota was reached while running `{tool}`. "
                f"Set `GENULAR_API_KEY` (free for academic researchers) at {reg} for unlimited Target Search queries and higher rate limits."
            ),
            data={
                "error_type": "quota_exceeded",
                "status_code": exc.status_code or 429,
                "retry_after": exc.retry_after,
                "detail": exc.message,
                "register_url": reg,
            },
            citations=[make_citation("Register for Free Genular API Key", reg, "registration")],
            auth_note=f"Set GENULAR_API_KEY in your MCP client config or run `genular auth login`. Register at {reg}.",
        )

    if isinstance(exc, GenularRateLimitError):
        return build_response_envelope(
            tool=tool,
            status="rate_limited",
            summary=(
                f"Genular API rate limit reached while running `{tool}`. "
                f"Retry shortly or configure a free personal `GENULAR_API_KEY` at {reg} for higher request limits."
            ),
            data={
                "error_type": "rate_limited",
                "status_code": exc.status_code or 429,
                "retry_after": exc.retry_after,
                "detail": exc.message,
                "register_url": reg,
            },
            citations=[make_citation("Register for Free Genular API Key", reg, "registration")],
            auth_note=f"Register for a free personal API key at {reg} to unlock higher rate limits.",
        )

    if isinstance(exc, GenularAuthError):
        return build_response_envelope(
            tool=tool,
            status="auth_required",
            summary=(
                f"This Genular capability (`{tool}`) requires a personal `GENULAR_API_KEY`. "
                f"Create a free academic account or sign in with ORCID at {reg}, then set `GENULAR_API_KEY` in your MCP client environment."
            ),
            data={
                "error_type": "auth_required",
                "status_code": exc.status_code or 401,
                "reason": exc.reason,
                "locked_counts": sanitize_value(exc.locked_counts),
                "detail": exc.message,
                "register_url": reg,
            },
            citations=[make_citation("Register for Free Genular API Key", reg, "registration")],
            auth_note=f"Set GENULAR_API_KEY in your MCP configuration or run `genular auth login`. Register at {reg}.",
        )

    if isinstance(exc, GenularNotFoundError):
        return build_response_envelope(
            tool=tool,
            status="not_found",
            summary=f"Requested entity was not found in Genular during `{tool}`: {exc.message}",
            data={
                "error_type": "not_found",
                "status_code": exc.status_code or 404,
                "detail": exc.message,
            },
            citations=[make_citation("Genular Atlas Home", base_url or "https://genular.atomic-lab.org", "page")],
        )

    if isinstance(exc, GenularValidationError):
        return build_response_envelope(
            tool=tool,
            status="invalid_input",
            summary=f"Invalid input parameter for `{tool}`: {exc.message}",
            data={
                "error_type": "invalid_input",
                "status_code": exc.status_code or 400,
                "detail": exc.message,
            },
            citations=[make_citation("Genular API Documentation", f"{(base_url or 'https://genular.atomic-lab.org').rstrip('/')}/api-docs/", "documentation")],
        )

    if isinstance(exc, (GenularServerError, GenularError)):
        return build_response_envelope(
            tool=tool,
            status="upstream_error",
            summary=f"Genular API returned a temporary error during `{tool}`: {exc.message}",
            data={
                "error_type": "upstream_error",
                "status_code": exc.status_code,
                "detail": exc.message,
            },
            citations=[make_citation("Genular Atlas Home", base_url or "https://genular.atomic-lab.org", "page")],
        )

    return build_response_envelope(
        tool=tool,
        status="error",
        summary=f"Unexpected error during `{tool}`: {exc}",
        data={
            "error_type": type(exc).__name__,
            "detail": str(exc),
        },
        citations=[make_citation("Genular Atlas Home", base_url or "https://genular.atomic-lab.org", "page")],
    )
