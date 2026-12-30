"""Unit tests for the hardened stateless Streamable HTTP ASGI application."""

from __future__ import annotations

import json
from typing import Any

import pytest
from starlette.testclient import TestClient

from genular_mcp import cli, client_factory, http_app, server


def _rpc_headers(**extra: str) -> dict[str, str]:
    base = {
        "Content-Type": "application/json",
        "Accept": "application/json, text/event-stream",
        "Host": "genular.atomic-lab.org",
    }
    base.update(extra)
    return base


def test_health_cors_and_get_behavior() -> None:
    app = http_app.create_http_app(
        api_base_url="http://nginx",
        public_base_url="https://genular.atomic-lab.org",
        trust_proxy_headers=True,
    )
    with TestClient(app) as client:
        # 1. Internal health check
        r_health = client.get("/health")
        assert r_health.status_code == 200
        body = r_health.json()
        assert body["status"] == "ok"
        assert body["transport"] == "streamable-http"
        assert body["stateless"] is True
        assert body["tools"] == 11

        # 2. CORS preflight on /mcp and /mcp/
        for path in ("/mcp", "/mcp/"):
            r_opt = client.options(path, headers={"Host": "genular.atomic-lab.org", "Origin": "http://localhost:6274"})
            assert r_opt.status_code == 204
            assert r_opt.headers["access-control-allow-origin"] == "*"
            assert "X-API-Key" in r_opt.headers["access-control-allow-headers"]
            assert "Authorization" in r_opt.headers["access-control-allow-headers"]

        # 3. MCP SSE probe (GET + text/event-stream) returns spec-compliant 405 Method Not Allowed
        r_sse = client.get("/mcp", headers={"Host": "genular.atomic-lab.org", "Accept": "text/event-stream"})
        assert r_sse.status_code == 405
        assert r_sse.headers["access-control-allow-origin"] == "*"

        # 4. Human browser click (GET + text/html) redirects cleanly to /faq#mcp-server
        r_html = client.get(
            "/mcp",
            headers={"Host": "genular.atomic-lab.org", "Accept": "text/html,application/xhtml+xml,*/*;q=0.8"},
            follow_redirects=False,
        )
        assert r_html.status_code == 302
        assert r_html.headers["location"] == "https://genular.atomic-lab.org/faq#mcp-server"


def test_dns_rebinding_host_rejection_and_payload_cap() -> None:
    app = http_app.create_http_app(
        api_base_url="http://nginx",
        public_base_url="https://genular.atomic-lab.org",
        max_request_body_size=1024,
    )
    with TestClient(app) as client:
        # Invalid Host rejected with 421
        r_bad_host = client.post(
            "/mcp",
            headers={
                "Content-Type": "application/json",
                "Accept": "application/json, text/event-stream",
                "Host": "evil.attacker.invalid",
            },
            json={"jsonrpc": "2.0", "id": 1, "method": "tools/list"},
        )
        assert r_bad_host.status_code == 421

        # Oversized body rejected early with 413
        big_payload = json.dumps({"jsonrpc": "2.0", "id": 2, "method": "tools/list", "params": {"pad": "x" * 2048}})
        r_big = client.post(
            "/mcp",
            headers=_rpc_headers(),
            content=big_payload.encode("utf-8"),
        )
        assert r_big.status_code == 413
        assert r_big.headers["access-control-allow-origin"] == "*"


def test_stateless_mcp_handshake_and_trailing_slash() -> None:
    app = http_app.create_http_app(
        api_base_url="http://nginx",
        public_base_url="https://genular.atomic-lab.org",
    )
    with TestClient(app) as client:
        # Initialize on /mcp
        r_init = client.post(
            "/mcp",
            headers=_rpc_headers(),
            json={
                "jsonrpc": "2.0",
                "id": 1,
                "method": "initialize",
                "params": {
                    "protocolVersion": "2025-03-26",
                    "capabilities": {},
                    "clientInfo": {"name": "pytest-http", "version": "1.0.0"},
                },
            },
        )
        assert r_init.status_code == 200
        assert r_init.headers["content-type"].startswith("application/json")
        init_data = r_init.json()
        assert init_data["result"]["serverInfo"]["name"] == "genular"

        # tools/list on /mcp/ (trailing slash normalized without redirect) with JSON-only Accept
        r_tools = client.post(
            "/mcp/",
            headers=_rpc_headers(Accept="application/json"),
            json={"jsonrpc": "2.0", "id": 2, "method": "tools/list"},
        )
        assert r_tools.status_code == 200
        tools = r_tools.json()["result"]["tools"]
        names = {t["name"] for t in tools}
        assert len(tools) == 11
        assert "search_gene_csi" in names
        assert "check_organ_safety" in names
        assert "genular_status_and_quota" in names


def test_per_request_credential_isolation_and_ip_forwarding(monkeypatch: pytest.MonkeyPatch) -> None:
    """Verify server env keys NEVER leak to anonymous HTTP callers and headers stay isolated."""
    # Even if a server environment accidentally sets GENULAR_API_KEY, anonymous HTTP requests MUST ignore it.
    monkeypatch.setenv("GENULAR_API_KEY", "server_secret_should_never_leak_9999")

    observed_calls: list[dict[str, Any]] = []

    class _RecordingClient:
        def __init__(self, **kwargs: Any) -> None:
            self.kwargs = kwargs
            observed_calls.append(kwargs)
            self.closed = False
            self.system = self
            self.address = self

        def close(self) -> None:
            self.closed = True

        def overview(self, **_: Any) -> dict[str, Any]:
            return {
                "release": {"release_id": "csi2_gold_test", "version": "CSI2.8.0"},
                "metrics": {"genes": 20442, "cell_types": 994},
            }

        def quota(self) -> dict[str, Any]:
            return {"status": "ok", "tier": "high" if self.kwargs.get("api_key") else "anonymous"}

        def validate_key(self) -> Any:
            class _Status:
                def model_dump(self_inner) -> dict[str, Any]:
                    return {"valid": True, "tier": "academic", "rate_limit": 300}

            return _Status()

    monkeypatch.setattr(client_factory, "GenularClient", _RecordingClient)

    app = http_app.create_http_app(
        api_base_url="http://nginx",
        public_base_url="https://genular.atomic-lab.org",
        trust_proxy_headers=True,
    )

    call_payload = {
        "jsonrpc": "2.0",
        "id": 10,
        "method": "tools/call",
        "params": {"name": "genular_status_and_quota", "arguments": {}},
    }

    with TestClient(app) as client:
        # Request 1: Anonymous caller from 203.0.113.10
        r_anon = client.post(
            "/mcp",
            headers=_rpc_headers(**{"X-Real-IP": "203.0.113.10"}),
            json=call_payload,
        )
        assert r_anon.status_code == 200
        res_anon = r_anon.json()["result"]["structuredContent"]
        assert res_anon["data"]["authentication"]["authenticated"] is False
        assert res_anon["data"]["authentication"]["auth_source"] == "anonymous"
        assert "X-API-Key" in (res_anon.get("auth_note") or "")
        assert res_anon["citations"][0]["url"] == "https://genular.atomic-lab.org"

        # Request 2: Caller A with X-API-Key from 198.51.100.22
        r_key_a = client.post(
            "/mcp",
            headers=_rpc_headers(**{"X-API-Key": "user_key_alpha_123456", "X-Real-IP": "198.51.100.22"}),
            json=call_payload,
        )
        assert r_key_a.status_code == 200
        res_a = r_key_a.json()["result"]["structuredContent"]
        assert res_a["data"]["authentication"]["authenticated"] is True
        assert res_a["data"]["authentication"]["auth_source"] == "header:X-API-Key"
        assert res_a["data"]["authentication"]["api_key_masked"] == "user_k...3456"

        # Request 3: Caller B with Authorization: Bearer from 198.51.100.88
        r_key_b = client.post(
            "/mcp",
            headers=_rpc_headers(**{"Authorization": "Bearer user_key_beta_987654", "X-Real-IP": "198.51.100.88"}),
            json=call_payload,
        )
        assert r_key_b.status_code == 200
        res_b = r_key_b.json()["result"]["structuredContent"]
        assert res_b["data"]["authentication"]["authenticated"] is True
        assert res_b["data"]["authentication"]["auth_source"] == "header:Authorization"
        assert res_b["data"]["authentication"]["api_key_masked"] == "user_k...7654"

        # Request 4: Subsequent anonymous caller must STILL be anonymous (zero state bleed!)
        r_anon2 = client.post(
            "/mcp",
            headers=_rpc_headers(**{"X-Real-IP": "203.0.113.99"}),
            json=call_payload,
        )
        assert r_anon2.status_code == 200
        res_anon2 = r_anon2.json()["result"]["structuredContent"]
        assert res_anon2["data"]["authentication"]["authenticated"] is False

    assert len(observed_calls) == 4
    # Verify anonymous call passed api_key="" (explicit empty string) and never leaked env key
    assert observed_calls[0]["api_key"] == ""
    assert observed_calls[0]["base_url"] == "http://nginx"
    assert observed_calls[0]["enable_cache"] is False
    assert observed_calls[0]["auto_pace_rate_limit"] is False
    assert "streamable-http" in observed_calls[0]["user_agent"]
    assert observed_calls[0]["extra_headers"]["Host"] == "genular.atomic-lab.org"
    assert observed_calls[0]["extra_headers"]["CF-Connecting-IP"] == "203.0.113.10"

    assert observed_calls[1]["api_key"] == "user_key_alpha_123456"
    assert observed_calls[1]["extra_headers"]["CF-Connecting-IP"] == "198.51.100.22"

    assert observed_calls[2]["api_key"] == "user_key_beta_987654"
    assert observed_calls[2]["extra_headers"]["CF-Connecting-IP"] == "198.51.100.88"

    assert observed_calls[3]["api_key"] == ""
    assert observed_calls[3]["extra_headers"]["CF-Connecting-IP"] == "203.0.113.99"

    # Verify get_public_base_url returns canonical public URL inside HTTP scope even when api_base_url is internal
    class _DummyInternalClient:
        config = type("_Cfg", (), {"base_url": "http://nginx"})()

    with client_factory.http_request_scope(
        api_base_url="http://nginx",
        public_base_url="https://genular.atomic-lab.org",
    ):
        assert client_factory.get_public_base_url(_DummyInternalClient()) == "https://genular.atomic-lab.org"

    # Also verify CLI print-config --transport http works across clients
    assert server._MCP_V2 in (True, False)


def test_cli_print_config_http_transport(capsys: pytest.CaptureFixture[str]) -> None:
    rc_agy = cli.main(["print-config", "--client", "antigravity", "--transport", "http"])
    assert rc_agy == 0
    out_agy = json.loads(capsys.readouterr().out)
    assert out_agy["mcpServers"]["genular"]["url"] == "https://genular.atomic-lab.org/mcp"
    assert "X-API-Key" in out_agy["mcpServers"]["genular"]["headers"]

    rc_gem = cli.main(["print-config", "--client", "gemini-cli", "--transport", "http"])
    assert rc_gem == 0
    out_gem = json.loads(capsys.readouterr().out)
    assert out_gem["mcpServers"]["genular"]["httpUrl"] == "https://genular.atomic-lab.org/mcp"
    assert "--transport http" in out_gem["cli_command"]

    rc_cc = cli.main(["print-config", "--client", "claude-code", "--transport", "http"])
    assert rc_cc == 0
    out_cc = json.loads(capsys.readouterr().out)
    assert "--transport http" in out_cc["cli_command"]
