# Genular MCP Server (`genular-mcp`)

Official read-only **Model Context Protocol (MCP)** server for the **[Genular Human Single-Cell Reference Atlas](https://genular.atomic-lab.org)** powered by the **Cell Significance Index (CSI)**.

Connect **Google Antigravity**, **Gemini CLI**, **Claude Desktop**, **Cursor**, **Claude Code**, **VS Code**, or any MCP-compatible AI coding agent directly to Genular's calibrated human single-cell knowledgebase. Every tool is strictly read-only (`readOnlyHint=true`) and returns compact structured JSON, live release provenance, and clickable canonical `https://genular.atomic-lab.org/details-*` citations.

- **Hosted Streamable HTTP Endpoint (Zero Install):** <https://genular.atomic-lab.org/mcp>
- **Machine-Readable Discovery Manifest:** <https://genular.atomic-lab.org/.well-known/mcp.json>
- **Web Platform:** <https://genular.atomic-lab.org>
- **Interactive API Docs:** <https://genular.atomic-lab.org/api-docs/#mcp>
- **Free Academic API Keys:** <https://genular.atomic-lab.org/register?src=genular-mcp> (instant Free Tier 1 activation for verified academic emails and ORCID)
- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)

---

## Option 1: Hosted Streamable HTTP (Zero Install, Recommended)

Connect directly to **`https://genular.atomic-lab.org/mcp`** without installing Python or packages. Anonymous free-tier access works immediately; pass your free personal API key via `X-API-Key` or `Authorization: Bearer` for higher rate limits and full multi-omic workflows.

### Google Antigravity (`~/.gemini/config/mcp_config.json`)

```json
{
  "mcpServers": {
    "genular": {
      "url": "https://genular.atomic-lab.org/mcp",
      "headers": {
        "X-API-Key": "your_api_key_here"
      }
    }
  }
}
```

Omit `"headers"` to test anonymously.

### Gemini CLI (`~/.gemini/settings.json`)

```bash
gemini mcp add --transport http genular https://genular.atomic-lab.org/mcp --header "X-API-Key: your_api_key_here"
```

### Claude Code & Cursor

```bash
# Claude Code (omit --header for anonymous access)
claude mcp add --transport http genular https://genular.atomic-lab.org/mcp --header "X-API-Key: your_api_key_here"
```

For **Cursor** (`.cursor/mcp.json`), use the same `"url"` and `"headers"` block shown for Antigravity above. For **Claude.ai** web custom connectors, paste `https://genular.atomic-lab.org/mcp` directly for anonymous access.

---

## Option 2: Local `stdio` Package (`genular-mcp`)

### Authentication & Rate Limits

`genular-mcp` follows the exact same authentication and quota model as the Genular Python and R SDKs:

1. **`GENULAR_API_KEY` environment variable** (recommended in your MCP client config)
2. **Saved local credentials** (`~/.config/genular/credentials.json` created via `genular auth login`)
3. **Anonymous free-tier fallback** (works immediately without an API key, subject to anonymous IP rate limits and preview caps)

To unlock higher rate limits, unlimited Target Search queries, full multi-omic marker-list triage, custom Hill dose simulations, and all Disease-to-Health State Restoration ecosystems, register for a free personal academic key at <https://genular.atomic-lab.org/register?src=genular-mcp>.

### Installation

```bash
# Directly from GitHub (master branch)
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=python"
pip install "git+https://github.com/atomiclaboratory/genular-sdk.git@master#subdirectory=mcp"

# Or after PyPI release
pip install genular-mcp

# Or run ephemerally with uvx (once published on PyPI)
uvx genular-mcp
```

Verify connectivity and credentials:

```bash
genular-mcp doctor
```

### Local Client Configuration

Print a ready-to-paste config snippet at any time with `genular-mcp print-config --client antigravity --transport http` (or `--transport stdio --direct` for local installs; supports `antigravity`, `gemini-cli`, `claude-desktop`, `cursor`, and `claude-code`).

### Google Antigravity (`~/.gemini/config/mcp_config.json`)

Add `genular` to your global Antigravity MCP config file `~/.gemini/config/mcp_config.json` (used across Antigravity CLI, App, and IDE):

```json
{
  "mcpServers": {
    "genular": {
      "command": "genular-mcp",
      "env": {
        "GENULAR_API_KEY": "your_api_key_here"
      }
    }
  }
}
```

- **Tip (conda/venv environments):** If the Antigravity App or IDE does not inherit your shell `PATH`, replace `"genular-mcp"` with the full executable path shown by `which genular-mcp` (macOS/Linux) or `where genular-mcp` (Windows).
- **Verify in Antigravity:** Run `/mcp` in Antigravity CLI, open **Plugins > Installed > MCP Servers** in Antigravity App, or click **... > MCP Servers** in the Antigravity IDE side panel.

### Gemini CLI (`~/.gemini/settings.json`)

Register with one command (or paste the same `"mcpServers"` block into `~/.gemini/settings.json` or `.gemini/settings.json`):

```bash
gemini mcp add genular -e GENULAR_API_KEY=your_api_key_here -- genular-mcp
```

Then run `/mcp` inside a Gemini CLI session to verify all 11 read-only Genular tools are connected. *(Note: consumer Gemini web chat does not run local `stdio` MCP servers directly; use Google Antigravity or Gemini CLI for local MCP tools.)*

### Claude Desktop (`claude_desktop_config.json`)

```json
{
  "mcpServers": {
    "genular": {
      "command": "genular-mcp",
      "env": {
        "GENULAR_API_KEY": "your_api_key_here"
      }
    }
  }
}
```

### Cursor (`.cursor/mcp.json`)

```json
{
  "mcpServers": {
    "genular": {
      "command": "genular-mcp",
      "args": [],
      "env": {
        "GENULAR_API_KEY": "your_api_key_here"
      }
    }
  }
}
```

### Claude Code

```bash
claude mcp add genular -e GENULAR_API_KEY=your_api_key_here -- uvx genular-mcp
```

### Streamable HTTP Transport (Local Network / Hosted Agents)

```bash
GENULAR_API_KEY=your_api_key_here genular-mcp --transport streamable-http --host 127.0.0.1 --port 8765
```

---

## Available Read-Only Tools (11)

| Tool | Core Scientific Capability | Canonical Genular Citations Returned |
| :--- | :--- | :--- |
| `genular_status_and_quota` | Active CSI release ID, live atlas metrics, API key tier, and Target Search quota | Home, API Docs, Registration |
| `search_gene_csi` | Calibrated CSI cell-state profile (`score`, `P(valid)`, `FDR q`, `Cliff's Δ`, `Class A` to `D`) for any gene | `/details-gene/{id}`, `/details-cell/{cl_id}` |
| `get_cell_markers` | Evidence-tiered top/depleted CSI markers and identity anchors for any Cell Ontology type | `/details-cell/{cl_id}`, `/details-gene/{id}` |
| `check_organ_safety` | 12-organ healthy parenchymal off-tumor target safety audit, vital-organ drilldown, and `AND`/`NOT` rescue logic gates | `/details-gene/{id}`, `/details-tissue/{uberon}`, `/details-cell/{cl_id}` |
| `design_surface_logic_gate` | 1-gene and 2-gene (`AND`, `NOT`) cell-surface therapeutic logic gates or surface-verified FACS/CITE-seq panels | `/details-cell/{cl_id}`, `/details-gene/{id}` |
| `audit_marker_list` | Synchronous audit of up to 250 markers (with alias/Ensembl/UniProt/Excel-date harmonization, Class A/B vs. Class D separation, and cell-identity prediction) | `/details-gene/{id}`, `/details-cell/{cl_id}`, `/cohort-studio` |
| `get_drug_single_cell_profile` | Clinical phase, target CSI cell mapping, 12-organ parenchymal safety, optional Hill dose simulation, and restoration matches | `/details-drug/{chembl_id}`, `/details-gene/{id}`, `/details-disease/{mondo}` |
| `find_disease_restoration_drugs` | Same-organ Disease-to-Health State Restoration drug candidates, top disease-altered cell states, and disease CSI genes | `/details-disease/{mondo}`, `/details-drug/{chembl_id}`, `/details-tissue/{uberon}`, `/details-cell/{cl_id}` |
| `compare_cell_contexts` | Cross-organ cellular plasticity and same-organ disease vs. healthy `ΔCSI` rewiring across two contexts | `/details-cell/{cl_id}`, `/details-tissue/{uberon}`, `/details-gene/{id}` |
| `search_pathway_csi` | Reactome and GO pathway search (by ID, text query, or gene list) with CSI-enriched human cell types | `/details-pathway/{id}`, `/details-cell/{cl_id}`, `/details-gene/{id}` |
| `verify_trimodal_ecosystem` | Orthogonal verification across Genular CSI, ESTHER held-out scRNA/spatial cohorts, and LEONORE flow cytometry cohorts | `genular.atomic-lab.org`, `esther.atomic-lab.org`, `leonore.atomic-lab.org` |

## MCP Resources & Prompts

- **Resources:** `genular://overview`, `genular://citation`, `genular://methodology/csi`
- **Prompts:** `audit_target_safety`, `audit_scrna_cluster_markers`, `drug_repurposing_brief`

---

## aTomic Lab Ecosystem Boundaries

- **GENULAR (<https://genular.atomic-lab.org>):** Multi-cohort replicated human **Cell Significance Index (CSI)** reference knowledgebase, causal gene-to-cell mapping, marker-list auditing, cross-organ plasticity, 12-organ healthy parenchymal target safety, and same-organ Disease-to-Health State Restoration.
- **ESTHER (<https://esther.atomic-lab.org>):** Raw-UMI per-cell single-cell and spatial transcriptomics foundation-model inference and conformal Cell Ontology annotation.
- **LEONORE (<https://leonore.atomic-lab.org>):** Flow cytometry, CyTOF, and CITE-seq surface-protein manifold analysis and gating.

---

## Authors & Licensing

- **Authors:** Ivan Tomic (`ivan@atomic-lab.org`), Adriana Tomic (`adriana@atomic-lab.org`), **aTomic Laboratory** (<https://atomic-lab.org>)
- **MCP Server Source Code:** MIT License ([`LICENSE`](LICENSE))
- **Genular Atlas Data & API Usage:** Free for academic and non-commercial research (CC BY-NC 4.0, For Research Use Only). Commercial and enterprise licensing is available at <https://genular.atomic-lab.org/enterprise-licensing>.
