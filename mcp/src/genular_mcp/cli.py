"""Command-line entrypoint for the official Genular MCP server."""

from __future__ import annotations

import argparse
import json
import platform
import sys
from typing import Any

import genular

from .client_factory import get_auth_context, get_mcp_client
from .server import _MCP_V2, mcp
from .version import __version__


HOSTED_MCP_URL = "https://genular.atomic-lab.org/mcp"


def _build_client_config(
    client_name: str,
    *,
    use_uvx: bool = True,
    transport: str = "stdio",
) -> dict[str, Any]:
    """Generate a ready-to-paste MCP client configuration snippet."""
    if transport == "http":
        http_entry: dict[str, Any] = {
            "url": HOSTED_MCP_URL,
            "headers": {
                "X-API-Key": "${GENULAR_API_KEY}",
            },
        }
        if client_name == "claude-code":
            return {
                "endpoint_url": HOSTED_MCP_URL,
                "cli_command": (
                    f'claude mcp add --transport http genular {HOSTED_MCP_URL} '
                    '--header "X-API-Key: your_api_key_here"'
                ),
                "anonymous_cli_command": f"claude mcp add --transport http genular {HOSTED_MCP_URL}",
                "mcpServers": {"genular": http_entry},
            }
        if client_name == "gemini-cli":
            return {
                "config_path": "~/.gemini/settings.json",
                "endpoint_url": HOSTED_MCP_URL,
                "cli_command": (
                    f'gemini mcp add --transport http genular {HOSTED_MCP_URL} '
                    '--header "X-API-Key: your_api_key_here"'
                ),
                "mcpServers": {
                    "genular": {
                        "httpUrl": HOSTED_MCP_URL,
                        "headers": {"X-API-Key": "${GENULAR_API_KEY}"},
                    }
                },
            }
        if client_name == "antigravity":
            return {
                "config_path": "~/.gemini/config/mcp_config.json",
                "endpoint_url": HOSTED_MCP_URL,
                "mcpServers": {"genular": http_entry},
            }
        if client_name == "claude-desktop":
            return {
                "endpoint_url": HOSTED_MCP_URL,
                "note": (
                    "Claude.ai web custom connectors accept the hosted URL directly for anonymous access. "
                    "For authenticated local Claude Desktop usage, run `genular-mcp print-config --client claude-desktop --transport stdio`."
                ),
                "mcpServers": {"genular": http_entry},
            }
        return {"endpoint_url": HOSTED_MCP_URL, "mcpServers": {"genular": http_entry}}

    if use_uvx:
        entry: dict[str, Any] = {
            "command": "uvx",
            "args": ["genular-mcp"],
            "env": {
                "GENULAR_API_KEY": "${GENULAR_API_KEY}",
            },
        }
    else:
        entry = {
            "command": "genular-mcp",
            "args": [],
            "env": {
                "GENULAR_API_KEY": "${GENULAR_API_KEY}",
            },
        }

    if client_name == "claude-code":
        return {
            "cli_command": "claude mcp add genular -e GENULAR_API_KEY=your_api_key_here -- "
            + ("uvx genular-mcp" if use_uvx else "genular-mcp"),
            "mcpServers": {"genular": entry},
        }
    if client_name == "gemini-cli":
        return {
            "config_path": "~/.gemini/settings.json",
            "cli_command": "gemini mcp add genular -e GENULAR_API_KEY=your_api_key_here -- "
            + ("uvx genular-mcp" if use_uvx else "genular-mcp"),
            "mcpServers": {"genular": entry},
        }
    if client_name == "antigravity":
        return {
            "config_path": "~/.gemini/config/mcp_config.json",
            "mcpServers": {"genular": entry},
        }
    return {"mcpServers": {"genular": entry}}


def _run_doctor() -> int:
    """Verify Python runtime, SDK version, credentials, and live Genular API connectivity."""
    auth = get_auth_context()
    report: dict[str, Any] = {
        "genular_mcp_version": __version__,
        "genular_sdk_version": getattr(genular, "__version__", "unknown"),
        "python_version": platform.python_version(),
        "mcp_sdk_generation": "v2" if _MCP_V2 else "v1",
        "authentication": auth,
        "api_reachable": False,
        "release_id": None,
        "key_valid": None,
    }
    exit_code = 0
    try:
        client = get_mcp_client()
        ov = client.system.overview(use_cache=False)
        rel = ov.get("release") if isinstance(ov.get("release"), dict) else {}
        report["api_reachable"] = True
        report["release_id"] = rel.get("release_id") or ov.get("release_id")
        if auth["authenticated"]:
            try:
                st = client.system.validate_key()
                report["key_valid"] = bool(st.valid)
                report["tier"] = st.tier
                report["rate_limit"] = st.rate_limit
            except Exception as exc:
                report["key_valid"] = False
                report["key_error"] = str(exc)
                exit_code = 1
        else:
            report["note"] = (
                "No GENULAR_API_KEY set; anonymous free-tier access is active. "
                f"Register for a free academic key at {auth['register_url']} for higher limits."
            )
    except Exception as exc:
        report["error"] = str(exc)
        exit_code = 1

    print(json.dumps(report, indent=2))
    return exit_code


def _build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="genular-mcp",
        description=(
            "Official read-only Model Context Protocol (MCP) server for the Genular Human "
            "Single-Cell Reference Atlas powered by the Cell Significance Index (CSI)."
        ),
    )
    parser.add_argument("--version", action="version", version=f"genular-mcp {__version__}")
    parser.add_argument(
        "--transport",
        choices=["stdio", "streamable-http"],
        default="stdio",
        help="MCP transport protocol (default: stdio).",
    )
    parser.add_argument(
        "--host",
        default="127.0.0.1",
        help="Host interface when using --transport streamable-http (default: 127.0.0.1).",
    )
    parser.add_argument(
        "--port",
        type=int,
        default=8765,
        help="Port when using --transport streamable-http (default: 8765).",
    )

    subparsers = parser.add_subparsers(dest="command")
    subparsers.add_parser("doctor", help="Check installation, API credentials, and live Genular connectivity.")

    cfg_parser = subparsers.add_parser(
        "print-config",
        help="Print a ready-to-paste MCP client JSON configuration snippet.",
    )
    cfg_parser.add_argument(
        "--client",
        choices=["antigravity", "gemini-cli", "claude-desktop", "cursor", "claude-code"],
        default="antigravity",
        help="Target MCP host client (default: antigravity).",
    )
    cfg_parser.add_argument(
        "--transport",
        choices=["stdio", "http"],
        default="stdio",
        help="Emit local stdio config or Hosted Streamable HTTP config (default: stdio).",
    )
    cfg_parser.add_argument(
        "--direct",
        action="store_true",
        help="Use installed `genular-mcp` binary instead of `uvx genular-mcp` (stdio only).",
    )
    return parser


def main(argv: list[str] | None = None) -> int:
    """Run the genular-mcp CLI or MCP server transport."""
    parser = _build_parser()
    args = parser.parse_args(argv)

    if args.command == "doctor":
        return _run_doctor()

    if args.command == "print-config":
        snippet = _build_client_config(
            args.client,
            use_uvx=not args.direct,
            transport=args.transport,
        )
        print(json.dumps(snippet, indent=2))
        return 0

    if args.transport == "streamable-http":
        import uvicorn

        from .http_app import create_http_app

        uvicorn.run(create_http_app(), host=args.host, port=args.port, log_level="warning")
    else:
        # Never write non-JSON-RPC logs or banners to stdout in stdio mode.
        mcp.run(transport="stdio")
    return 0


if __name__ == "__main__":
    sys.exit(main())
