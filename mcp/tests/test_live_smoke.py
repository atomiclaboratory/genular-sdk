"""Live end-to-end MCP protocol (stdio JSON-RPC) and Genular REST API smoke tests."""

from __future__ import annotations

import asyncio
import json
import os
import sys
from typing import Any

import pytest
from mcp import ClientSession
from mcp.client.stdio import StdioServerParameters, stdio_client

pytestmark = pytest.mark.skipif(
    os.environ.get("GENULAR_LIVE_TESTS", "0").strip() != "1",
    reason="Set GENULAR_LIVE_TESTS=1 to run live Genular MCP stdio and API smoke tests.",
)


def _extract_tool_json(result: Any) -> dict[str, Any]:
    """Extract structured JSON payload from an MCP CallToolResult."""
    structured = getattr(result, "structured_content", None) or getattr(result, "structuredContent", None)
    if isinstance(structured, dict) and structured:
        return structured
    for block in getattr(result, "content", []) or []:
        text = getattr(block, "text", None)
        if isinstance(text, str) and text.strip().startswith("{"):
            return json.loads(text)
    raise AssertionError(f"Could not extract JSON payload from CallToolResult: {result!r}")


def test_live_stdio_mcp_handshake_and_tool_calls() -> None:
    """Spawn `python -m genular_mcp.cli` over real stdio JSON-RPC and execute live Genular queries."""

    async def _run() -> None:
        env = dict(os.environ)
        env["PYTHONUNBUFFERED"] = "1"
        params = StdioServerParameters(
            command=sys.executable,
            args=["-m", "genular_mcp.cli", "--transport", "stdio"],
            env=env,
        )
        async with stdio_client(params) as (read_stream, write_stream):
            async with ClientSession(read_stream, write_stream) as session:
                init = await session.initialize()
                server_info = getattr(init, "server_info", None) or getattr(init, "serverInfo", None)
                assert server_info is not None and server_info.name == "genular"

                tools_res = await session.list_tools()
                names = {t.name for t in tools_res.tools}
                assert len(names) == 11
                assert {
                    "search_gene_csi",
                    "check_organ_safety",
                    "audit_marker_list",
                    "get_drug_single_cell_profile",
                }.issubset(names)

                res_list = await session.list_resources()
                assert len(res_list.resources) == 3

                prompts_list = await session.list_prompts()
                assert len(prompts_list.prompts) == 3

                # 1. Live Gene CSI profile (CD8A -> canonical NCBI ID 925)
                r_gene = _extract_tool_json(
                    await session.call_tool("search_gene_csi", {"gene": "CD8A", "limit": 5})
                )
                assert r_gene["status"] == "ok"
                assert r_gene["data"]["gene"]["ncbi_gene_id"] == 925
                assert any(
                    c["url"] == "https://genular.atomic-lab.org/details-gene/925"
                    for c in r_gene["citations"]
                )

                # 2. Live 12-organ target safety audit (MS4A1)
                r_safe = _extract_tool_json(
                    await session.call_tool("check_organ_safety", {"gene": "MS4A1"})
                )
                assert r_safe["status"] == "ok"
                assert any("/details-gene/931" in c["url"] for c in r_safe["citations"])

                # 3. Live marker list audit (works both authenticated and anonymously)
                r_audit = _extract_tool_json(
                    await session.call_tool(
                        "audit_marker_list",
                        {"genes": ["CD8A", "CD3E", "MS4A1"], "top_cells": 5},
                    )
                )
                assert r_audit["status"] == "ok"
                assert len(r_audit["data"]["predicted_cell_identities"]) >= 1
                assert any("/details-cell/" in c["url"] for c in r_audit["citations"])

                # 4. Live drug single-cell profile (CHEMBL3545233)
                r_drug = _extract_tool_json(
                    await session.call_tool(
                        "get_drug_single_cell_profile",
                        {"drug": "CHEMBL3545233"},
                    )
                )
                assert r_drug["status"] == "ok"
                assert any(
                    c["url"] == "https://genular.atomic-lab.org/details-drug/CHEMBL3545233"
                    for c in r_drug["citations"]
                )

    asyncio.run(_run())
