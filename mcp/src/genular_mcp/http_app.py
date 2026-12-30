"""Production-hardened stateless Streamable HTTP ASGI app for the Genular MCP server."""

from __future__ import annotations

import os
from typing import Any

from genular.config import DEFAULT_BASE_URL
from starlette.responses import JSONResponse, RedirectResponse, Response
from starlette.types import ASGIApp, Message, Receive, Scope, Send

from .client_factory import http_request_scope
from .server import _MCP_V2, mcp
from .version import __version__

try:
    from mcp.server.transport_security import TransportSecuritySettings
except ImportError:  # pragma: no cover - fallback for mcp 1.x without transport_security
    TransportSecuritySettings = None  # type: ignore[assignment,misc]

DEFAULT_MAX_BODY_BYTES = 262_144  # 256 KB JSON-RPC payload ceiling
DEFAULT_ALLOWED_HOSTS = [
    "genular.atomic-lab.org",
    "127.0.0.1:*",
    "localhost:*",
    "mcp:*",
    "testserver",
]

CORS_HEADERS: list[tuple[bytes, bytes]] = [
    (b"access-control-allow-origin", b"*"),
    (b"access-control-allow-methods", b"GET, POST, DELETE, OPTIONS"),
    (
        b"access-control-allow-headers",
        b"Content-Type, Accept, Authorization, X-API-Key, Mcp-Protocol-Version, Mcp-Session-Id, Last-Event-ID",
    ),
    (b"access-control-expose-headers", b"Mcp-Session-Id, Mcp-Protocol-Version"),
    (b"access-control-max-age", b"600"),
]


def _parse_bool_env(name: str, default: bool = False) -> bool:
    raw = os.environ.get(name)
    if raw is None:
        return default
    return raw.strip().lower() in {"1", "true", "yes", "on"}


def _parse_allowed_hosts(raw: str | None) -> list[str]:
    if not raw or not raw.strip():
        return list(DEFAULT_ALLOWED_HOSTS)
    hosts = [h.strip() for h in raw.split(",") if h.strip()]
    return hosts or list(DEFAULT_ALLOWED_HOSTS)


def _header_map(scope: Scope) -> dict[str, str]:
    out: dict[str, str] = {}
    for raw_k, raw_v in scope.get("headers", ()):
        k = raw_k.decode("latin-1").lower()
        v = raw_v.decode("latin-1")
        if k not in out:
            out[k] = v
    return out


def _extract_caller_api_key(headers: dict[str, str]) -> tuple[str | None, str]:
    """Extract caller API key from `X-API-Key` or `Authorization: Bearer` headers only."""
    direct = headers.get("x-api-key", "").strip()
    if direct:
        return direct, "header:X-API-Key"

    auth = headers.get("authorization", "").strip()
    if auth and auth.lower().startswith("bearer "):
        token = auth[7:].strip()
        if token:
            return token, "header:Authorization"

    return None, "anonymous"


def _extract_caller_ip(headers: dict[str, str], scope: Scope, *, trust_proxy_headers: bool) -> str | None:
    if trust_proxy_headers:
        for hdr in ("x-real-ip", "cf-connecting-ip", "x-forwarded-for"):
            val = headers.get(hdr, "").strip()
            if val:
                return val.split(",")[0].strip()
    client = scope.get("client")
    if isinstance(client, (tuple, list)) and client:
        return str(client[0]).strip()
    return None


def _count_registered_tools() -> int:
    try:
        tm = getattr(mcp, "_tool_manager", None)
        if tm is not None and hasattr(tm, "list_tools"):
            return len(tm.list_tools())
    except Exception:
        pass
    return 11


class GenularHttpContextMiddleware:
    """ASGI middleware enforcing per-request auth isolation, CORS, body caps, and /health."""

    def __init__(
        self,
        app: ASGIApp,
        *,
        api_base_url: str,
        public_base_url: str,
        trust_proxy_headers: bool,
        max_request_body_size: int = DEFAULT_MAX_BODY_BYTES,
    ) -> None:
        self.app = app
        self.api_base_url = api_base_url.rstrip("/")
        self.public_base_url = public_base_url.rstrip("/")
        self.trust_proxy_headers = trust_proxy_headers
        self.max_request_body_size = max_request_body_size

    async def __call__(self, scope: Scope, receive: Receive, send: Send) -> None:
        # Always forward ASGI lifespan events directly to Starlette / StreamableHTTPSessionManager.
        if scope["type"] != "http":
            await self.app(scope, receive, send)
            return

        path = scope.get("path", "")
        method = str(scope.get("method", "GET")).upper()
        headers = _header_map(scope)

        # Internal Docker/load-balancer liveness probe (never requires MCP handshake).
        if path == "/health" and method in {"GET", "HEAD"}:
            resp = JSONResponse(
                {
                    "status": "ok",
                    "service": "genular-mcp",
                    "version": __version__,
                    "transport": "streamable-http",
                    "stateless": True,
                    "tools": _count_registered_tools(),
                }
            )
            await resp(scope, receive, send)
            return

        # Normalize trailing slash `/mcp/` -> `/mcp` without issuing a 307 redirect on POST.
        if path == "/mcp/":
            scope = dict(scope)
            scope["path"] = "/mcp"
            path = "/mcp"

        if path == "/mcp":
            # CORS preflight for browser-based MCP clients (e.g., MCP Inspector).
            if method == "OPTIONS":
                resp = Response(status_code=204)
                for k, v in CORS_HEADERS:
                    resp.headers[k.decode("latin-1")] = v.decode("latin-1")
                await resp(scope, receive, send)
                return

            # Redirect human browser clicks cleanly to the documentation section while keeping
            # spec-compliant 405 Method Not Allowed for MCP clients (this server runs strictly
            # in stateless JSON-only mode with no server-initiated SSE streams).
            if method == "GET":
                accept = headers.get("accept", "").lower()
                if "text/html" in accept and "text/event-stream" not in accept and "application/json" not in accept:
                    resp = RedirectResponse(url=f"{self.public_base_url}/faq#mcp-server", status_code=302)
                    await resp(scope, receive, send)
                    return
                resp = Response(status_code=405, headers={"Allow": "POST, OPTIONS"})
                for k, v in CORS_HEADERS:
                    resp.headers[k.decode("latin-1")] = v.decode("latin-1")
                await resp(scope, receive, send)
                return

            # Reject oversized JSON-RPC POST bodies early before buffering.
            raw_len = headers.get("content-length", "").strip()
            if raw_len.isdigit() and int(raw_len) > self.max_request_body_size:
                resp = JSONResponse(
                    {
                        "jsonrpc": "2.0",
                        "error": {
                            "code": -32600,
                            "message": f"Request payload exceeds {self.max_request_body_size} byte limit.",
                        },
                        "id": None,
                    },
                    status_code=413,
                )
                for k, v in CORS_HEADERS:
                    resp.headers[k.decode("latin-1")] = v.decode("latin-1")
                await resp(scope, receive, send)
                return

        api_key, auth_source = _extract_caller_api_key(headers)
        client_ip = _extract_caller_ip(headers, scope, trust_proxy_headers=self.trust_proxy_headers)

        async def send_with_cors(message: Message) -> None:
            if message["type"] == "http.response.start" and path == "/mcp":
                raw_hdrs = list(message.get("headers", []))
                existing = {k.lower() for k, _ in raw_hdrs}
                for ck, cv in CORS_HEADERS:
                    if ck not in existing:
                        raw_hdrs.append((ck, cv))
                message = {**message, "headers": raw_hdrs}
            await send(message)

        with http_request_scope(
            api_key=api_key,
            auth_source=auth_source,
            client_ip=client_ip,
            api_base_url=self.api_base_url,
            public_base_url=self.public_base_url,
        ):
            await self.app(scope, receive, send_with_cors)


def create_http_app(
    *,
    api_base_url: str | None = None,
    public_base_url: str | None = None,
    allowed_hosts: list[str] | None = None,
    trust_proxy_headers: bool | None = None,
    max_request_body_size: int = DEFAULT_MAX_BODY_BYTES,
) -> ASGIApp:
    """Create the hardened stateless Streamable HTTP ASGI application for Genular MCP."""
    resolved_public = (
        public_base_url or os.environ.get("GENULAR_PUBLIC_BASE_URL") or DEFAULT_BASE_URL
    ).strip().rstrip("/")
    resolved_api = (
        api_base_url or os.environ.get("GENULAR_MCP_INTERNAL_API_URL") or resolved_public
    ).strip().rstrip("/")
    resolved_hosts = (
        list(allowed_hosts)
        if allowed_hosts is not None
        else _parse_allowed_hosts(os.environ.get("GENULAR_MCP_ALLOWED_HOSTS"))
    )
    resolved_trust_proxy = (
        trust_proxy_headers
        if trust_proxy_headers is not None
        else _parse_bool_env("GENULAR_MCP_TRUST_PROXY_HEADERS", default=False)
    )

    security_settings: Any = None
    if TransportSecuritySettings is not None:
        if _MCP_V2:
            security_settings = TransportSecuritySettings(
                enable_dns_rebinding_protection=True,
                validate_host=True,
                allowed_hosts=resolved_hosts,
                # Public read-only server with zero cookie/session auth: allow browser MCP clients
                # (such as MCP Inspector and web connectors) via explicit CORS headers.
                validate_origin=False,
            )
        else:  # pragma: no cover - mcp 1.x TransportSecuritySettings schema
            security_settings = TransportSecuritySettings(
                enable_dns_rebinding_protection=True,
                allowed_hosts=resolved_hosts,
                allowed_origins=[],
            )

    if _MCP_V2:
        inner_app = mcp.streamable_http_app(
            streamable_http_path="/mcp",
            stateless_http=True,
            json_response=True,
            max_request_body_size=max_request_body_size,
            transport_security=security_settings,
        )
    else:  # pragma: no cover - mcp 1.x fallback
        mcp.settings.streamable_http_path = "/mcp"
        mcp.settings.stateless_http = True
        mcp.settings.json_response = True
        if hasattr(mcp.settings, "max_request_body_size"):
            mcp.settings.max_request_body_size = max_request_body_size
        if security_settings is not None:
            mcp.settings.transport_security = security_settings
        # Reset lazy session manager so each create_http_app() call owns a fresh lifespan.
        if hasattr(mcp, "_session_manager"):
            mcp._session_manager = None
        inner_app = mcp.streamable_http_app()

    return GenularHttpContextMiddleware(
        inner_app,
        api_base_url=resolved_api,
        public_base_url=resolved_public,
        trust_proxy_headers=resolved_trust_proxy,
        max_request_body_size=max_request_body_size,
    )


# Default ASGI entrypoint for `uvicorn genular_mcp.http_app:app`
app = create_http_app()
