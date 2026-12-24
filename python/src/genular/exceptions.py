"""Structured exception hierarchy for the Genular Python SDK."""

from __future__ import annotations

from typing import Any


class GenularError(Exception):
    """Base exception raised by all Genular SDK operations."""

    def __init__(
        self,
        message: str,
        *,
        status_code: int | None = None,
        endpoint: str | None = None,
        payload: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message)
        self.message = message
        self.status_code = status_code
        self.endpoint = endpoint
        self.payload = payload or {}


class GenularAuthError(GenularError):
    """Raised on HTTP 401/403 (missing, invalid, revoked, IP-restricted API key, or gated feature)."""

    def __init__(
        self,
        message: str,
        *,
        status_code: int | None = None,
        endpoint: str | None = None,
        payload: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message, status_code=status_code, endpoint=endpoint, payload=payload)
        self.reason: str | None = (payload or {}).get("reason")
        self.locked_counts: dict[str, Any] = dict(
            ((payload or {}).get("access") or {}).get("locked_counts")
            or (payload or {}).get("locked_counts")
            or {}
        )


class GenularRateLimitError(GenularError):
    """Raised when rate-limit retries are exhausted on HTTP 429."""

    def __init__(
        self,
        message: str,
        *,
        retry_after: float | None = None,
        status_code: int = 429,
        endpoint: str | None = None,
        payload: dict[str, Any] | None = None,
    ) -> None:
        super().__init__(message, status_code=status_code, endpoint=endpoint, payload=payload)
        self.retry_after = retry_after


class GenularQuotaExceededError(GenularRateLimitError):
    """Raised when an unauthenticated guest exceeds daily Target Search quota."""


class GenularNotFoundError(GenularError):
    """Raised when a requested gene, cell, disease, pathway, or session does not exist (HTTP 404)."""


class GenularValidationError(GenularError):
    """Raised on malformed request arguments or HTTP 400 validation errors."""


class GenularServerError(GenularError):
    """Raised on HTTP 5xx server or vector-engine errors after retry exhaustion."""
