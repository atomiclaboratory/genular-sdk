"""Command-line interface (`genular`) for remote bioinformatics querying via Typer & Rich."""

from __future__ import annotations

import json

import pandas as pd
import typer
from rich.console import Console
from rich.panel import Panel
from rich.table import Table

from .client import GenularClient
from .config import clear_saved_credentials, credentials_file_path, mask_api_key, save_credentials
from .exceptions import GenularError
from .version import __version__

app = typer.Typer(
    name="genular",
    help=f"Genular v{__version__} Bioinformatics CLI: Cell Significance Index (CSI) Single-Cell Atlas, Target Search, State Restoration, Expression Explorer & Proteome Atlas.",
    no_args_is_help=True,
    add_completion=False,
)
auth_app = typer.Typer(help="Configure and verify your Genular API key (`GENULAR_API_KEY`).")
app.add_typer(auth_app, name="auth")
cohort_app = typer.Typer(help="Cohort Analysis: encrypted marker audit, cluster annotation & donor CSI scoring.")
app.add_typer(cohort_app, name="cohort")

console = Console()


def _make_client(api_key: str | None = None, base_url: str | None = None) -> GenularClient:
    return GenularClient(api_key=api_key, base_url=base_url, client_interface="cli")


def _render_df(df: pd.DataFrame, *, title: str, max_rows: int = 25) -> None:
    if df.empty:
        console.print(f"[yellow]No rows returned for {title}.[/yellow]")
        return
    sub = df.head(max_rows)
    tbl = Table(title=title, show_lines=False, header_style="bold cyan")
    for col in sub.columns[:10]:
        col_name = str(col)
        no_wrap = col_name in {"cell_id", "symbol", "disease_id", "confidence_class", "confidenceClass"}
        tbl.add_column(col_name, no_wrap=no_wrap, overflow="fold")
    for _, row in sub.iterrows():
        vals = []
        for col in sub.columns[:10]:
            v = row[col]
            if isinstance(v, float):
                vals.append(f"{v:.4g}" if pd.notna(v) else "--")
            elif v is None or (isinstance(v, float) and pd.isna(v)):
                vals.append("--")
            else:
                vals.append(str(v))
        tbl.add_row(*vals)
    console.print(tbl)
    prov = df.attrs.get("genular_provenance")
    if prov:
        console.print(
            f"[dim]Provenance: release={prov.get('release_id', 'active')} | "
            f"version={prov.get('version', 'active')} | "
            f"snapshot={str(prov.get('ontology_snapshot_id', ''))[:16]}[/dim]"
        )


def _print_version(value: bool) -> None:
    if value:
        console.print(f"genular {__version__}")
        raise typer.Exit()


@app.callback()
def _version_callback(
    version: bool | None = typer.Option(
        None,
        "--version",
        "-V",
        callback=_print_version,
        is_eager=True,
        help="Print SDK version and exit.",
    ),
) -> None:
    return None


@auth_app.command("login")
def auth_login(
    api_key: str = typer.Option(
        ...,
        "--api-key",
        "-k",
        prompt=True,
        hide_input=True,
        help="Your Genular API key (register free at https://genular.atomic-lab.org/register?src=python-cli)",
    ),
    base_url: str | None = typer.Option(None, "--base-url", help="Optional custom Genular API base URL"),
) -> None:
    """Validate and save your Genular API key locally (`~/.config/genular/credentials.json`, `0600`)."""
    try:
        with _make_client(api_key=api_key, base_url=base_url) as client:
            status = client.whoami()
        if not status.valid:
            console.print("[bold red]Invalid or inactive API key.[/bold red]")
            raise typer.Exit(code=1)
        path = save_credentials(api_key=api_key, base_url=base_url)
        console.print(
            Panel(
                f"[green]Authenticated![/green]\n"
                f"User: [bold]{status.name}[/bold] ({status.organization})\n"
                f"Tier: [cyan]{status.tier}[/cyan] ({status.rate_limit} req/{status.rate_limit_period}s, page_limit={status.page_limit})\n"
                f"Saved to: {path}",
                title="Genular API Credential Verified",
            )
        )
    except GenularError as exc:
        console.print(f"[bold red]Authentication error:[/bold red] {exc}")
        raise typer.Exit(code=1) from exc


@auth_app.command("status")
def auth_status(
    base_url: str | None = typer.Option(None, "--base-url", help="Optional API base URL"),
) -> None:
    """Inspect active API key status, tier rate limits, and Target Search quota."""
    with _make_client(base_url=base_url) as client:
        key_mask = mask_api_key(client.config.api_key)
        status = client.whoami()
        quota = client.address.quota()
        console.print(
            Panel(
                f"Base URL: [bold]{client.config.base_url}[/bold]\n"
                f"API Key:  [cyan]{key_mask}[/cyan] (valid=[bold]{status.valid}[/bold])\n"
                f"Account:  {status.name or 'Guest'} | Org: {status.organization or '--'}\n"
                f"Tier:     {status.tier} | Rate: {status.rate_limit}/{status.rate_limit_period}s | Page limit: {status.page_limit}\n"
                f"Search:   unlimited={quota.get('unlimited', False)} (authenticated={quota.get('authenticated', False)})\n"
                f"Creds:    {credentials_file_path()}",
                title=f"Genular SDK v{__version__} Status",
            )
        )


@auth_app.command("logout")
def auth_logout() -> None:
    """Remove locally stored API credentials."""
    removed = clear_saved_credentials()
    msg = "Removed saved credentials." if removed else "No saved credentials file found."
    console.print(f"[green]{msg}[/green]")


@app.command("release")
def cmd_release(
    as_json: bool = typer.Option(False, "--json", help="Emit raw JSON"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Display active CSI release provenance and single-cell atlas census."""
    with _make_client(base_url=base_url) as client:
        ov = client.system.overview()
        census = client.system.census()
    if as_json:
        console.print_json(json.dumps({"overview": ov, "census": census}))
        return
    rel = ov.get("release") if isinstance(ov.get("release"), dict) else ov
    console.print(
        Panel(
            f"Release ID:          [bold cyan]{rel.get('release_id') or ov.get('release_id')}[/bold cyan]\n"
            f"Version:             [bold]{rel.get('version') or ov.get('version')}[/bold]\n"
            f"Derived Generation:  {rel.get('derived_generation_id') or ov.get('derived_generation_id')}\n"
            f"Ontology Snapshot:   {rel.get('ontology_snapshot_id') or ov.get('ontology_snapshot_id')}\n"
            f"Total Cells:         {census.get('total_cells_formatted') or census.get('total_cells') or ov.get('total_cells', '--')}\n"
            f"Datasets:            {census.get('total_datasets') or ov.get('total_datasets', '--')}\n"
            f"Scored Cell Types:   {census.get('scored_cells') or census.get('total_cell_types', '--')}\n"
            f"Scored Genes:        {census.get('scored_genes') or census.get('total_genes', '--')}",
            title="Genular Active CSI Atlas Release",
        )
    )


@app.command("gene")
def cmd_gene(
    gene: str = typer.Argument(..., help="HGNC symbol (e.g. CD8A, TP53), NCBI Gene ID, or Ensembl ID"),
    context: str = typer.Option("overall", "--context", "-c"),
    limit: int = typer.Option(15, "--limit", "-n"),
    multiomic: bool = typer.Option(False, "--multiomic", "-m", help="Fetch ClinGen/HPO/ClinVar/HPA multi-omic profile"),
    archival: bool = typer.Option(False, "--archival", "-a", help="Query 2.5 TiB CSI Parquet archive"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Query CSI cell associations, multi-omic clinical profile, or Parquet archive for a gene."""
    with _make_client(base_url=base_url) as client:
        if multiomic:
            dos = client.genes.multiomic(gene)
            console.print_json(json.dumps(dos))
            return
        if archival:
            df = client.genes.archival_lookup(gene, limit=limit, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            if as_json:
                console.print_json(df.to_json(orient="records"))
            else:
                _render_df(df, title=f"CSI Parquet Archival Rows :: {gene}", max_rows=limit)
            return
        df = client.genes.associations(gene, context=context, limit=limit)
        if as_json:
            console.print_json(df.to_json(orient="records"))
        else:
            cols = [
                c
                for c in (
                    "symbol",
                    "cell_id",
                    "cell_name",
                    "score",
                    "calibratedProbability",
                    "confidenceClass",
                    "bestContextTier",
                    "q",
                    "log2FoldChange",
                )
                if c in df.columns
            ]
            _render_df(df[cols] if cols else df, title=f"CSI Cell Associations :: {gene} ({context})", max_rows=limit)


@app.command("cell")
def cmd_cell(
    cell: str = typer.Argument(..., help="Cell Ontology ID (e.g. CL0000907) or cell name ('B cell')"),
    context: str = typer.Option("overall", "--context", "-c"),
    limit: int = typer.Option(20, "--limit", "-n"),
    fmt: str = typer.Option("table", "--format", "-f", help="Output format: table, csv, gmt, json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Retrieve calibrated CSI marker signatures for a Cell Ontology cell type."""
    with _make_client(base_url=base_url) as client:
        if fmt in {"csv", "gmt"}:
            out = client.cells.export_signature(cell, context=context, limit=limit, output_format=fmt)
            typer.echo(str(out).rstrip("\n"))
            return
        df = client.cells.markers(cell, context=context, limit=limit)
        assert isinstance(df, pd.DataFrame)
        if fmt == "json":
            console.print_json(df.to_json(orient="records"))
        else:
            cols = [
                c
                for c in (
                    "symbol",
                    "geneID",
                    "score",
                    "calibratedProbability",
                    "confidenceClass",
                    "evidenceTier",
                    "q",
                    "log2FoldChange",
                )
                if c in df.columns
            ]
            _render_df(df[cols] if cols else df, title=f"CSI Markers :: {cell} ({context})", max_rows=limit)


@app.command("address")
def cmd_address(
    query: str = typer.Argument(..., help="Natural-language therapeutic gate, FACS panel, or disease query"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Run a Target Search query for a therapeutic CAR-T logic gate, FACS panel, or disease profile."""
    with _make_client(base_url=base_url) as client:
        bp = client.address.compile(query)
    if as_json:
        console.print_json(json.dumps(bp))
        return
    resolved = bp.get("resolved") or {}
    verdict = bp.get("verdict") or {}
    headline = (
        verdict.get("summary_sentence")
        or verdict.get("headline")
        or verdict.get("single_gene_verdict")
        or verdict.get("summary")
        or json.dumps(verdict)[:280]
    )
    gate_expr = verdict.get("recommended_expression") or ""
    gate_line = f"\nRecommended Gate: [bold yellow]{gate_expr}[/bold yellow]" if gate_expr else ""
    console.print(
        Panel(
            f"Status:   [bold green]{bp.get('status')}[/bold green] | Mode: [cyan]{bp.get('mode')}[/cyan]\n"
            f"Resolved: {json.dumps({k: v for k, v in resolved.items() if k in {'cell_id', 'cell_name', 'gene', 'disease_id', 'context'}})}\n"
            f"Verdict:  {headline}{gate_line}",
            title="Genular Target Search Result",
        )
    )


@app.command("safety")
def cmd_safety(
    gene: str = typer.Argument(..., help="Target HGNC gene symbol to audit (e.g. ERBB2, MUC16, CD19)"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Run a whole-body vital-organ off-tumor toxicity audit and rescue-gate synthesis for a target gene."""
    with _make_client(base_url=base_url) as client:
        bp = client.address.audit_gene_safety(gene)
    if as_json:
        console.print_json(json.dumps(bp))
        return
    verdict = bp.get("verdict") or {}
    headline = (
        verdict.get("summary_sentence")
        or verdict.get("single_gene_verdict")
        or verdict.get("headline")
        or json.dumps(verdict)[:320]
    )
    gate_expr = verdict.get("recommended_expression") or "--"
    console.print(
        Panel(
            f"Gene:             [bold cyan]{gene.upper()}[/bold cyan]\n"
            f"Safety Status:    [bold]{verdict.get('status') or bp.get('status')}[/bold]\n"
            f"Recommended Gate: [bold yellow]{gate_expr}[/bold yellow]\n"
            f"Summary:          {headline}",
            title=f"Whole-Body Vital-Organ Safety Audit :: {gene.upper()}",
        )
    )


@app.command("disease")
def cmd_disease(
    disease_id: str = typer.Argument(..., help="Disease Ontology ID (e.g. MONDO0100096) or search keyword"),
    compare_to: str | None = typer.Option(None, "--compare", help="Comparator disease ID (e.g. PATO0000461)"),
    limit: int = typer.Option(15, "--limit", "-n"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Explore CSI disease biomarkers or compare two diseases (e.g. Disease vs Healthy `PATO0000461`)."""
    with _make_client(base_url=base_url) as client:
        if compare_to:
            df = client.diseases.compare(disease_id, compare_to, limit=limit, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            _render_df(df, title=f"Disease Comparison :: {disease_id} vs {compare_to}", max_rows=limit)
            return
        if not any(disease_id.upper().startswith(p) for p in ("MONDO", "DOID", "PATO", "NCIT", "HP", "EFO")):
            df = client.diseases.search(disease_id, limit=limit, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            _render_df(df, title=f"Disease Search :: '{disease_id}'", max_rows=limit)
            return
        df = client.diseases.associations(disease_id, limit=limit)
        _render_df(df, title=f"CSI Disease Markers :: {disease_id}", max_rows=limit)


@app.command("predict")
def cmd_predict(
    genes: str = typer.Argument(..., help="Comma-separated marker gene symbols (e.g. 'CD8A,CD8B,GZMB,PRF1')"),
    context: str = typer.Option("overall", "--context", "-c"),
    limit: int = typer.Option(10, "--limit", "-n"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Project a gene signature onto CSI calibrated Cell Ontology identities."""
    gene_list = [g.strip() for g in genes.replace(";", ",").split(",") if g.strip()]
    with _make_client(base_url=base_url) as client:
        df = client.vcd.predict_cell_identity(gene_list, context=context, limit=limit, as_dataframe=True)
        assert isinstance(df, pd.DataFrame)
        if as_json:
            console.print_json(df.to_json(orient="records"))
            return
        cols = [
            c
            for c in (
                "cell_id",
                "cell_name",
                "association_score",
                "calibrated_probability",
                "confidence_class",
                "coverage",
                "fdr_q",
            )
            if c in df.columns
        ]
        view = df[cols] if cols else df
        view.attrs.update(df.attrs)
        _render_df(view, title=f"CSI Cell Identity Projection ({len(gene_list)} genes)", max_rows=limit)


@cohort_app.command("presets")
def cohort_presets(base_url: str | None = typer.Option(None, "--base-url")) -> None:
    """List free curated reference presets available without authentication."""
    with _make_client(base_url=base_url) as client:
        rows = client.cohort.presets()
        _render_df(pd.DataFrame(rows)[["preset_id", "workflow", "title", "available"]], title="Cohort CSI Curated Reference Presets")


@cohort_app.command("quota")
def cohort_quota(base_url: str | None = typer.Option(None, "--base-url")) -> None:
    """Inspect active tier, daily Cohort CSI job budget, and allowed upload formats."""
    with _make_client(base_url=base_url) as client:
        q = client.cohort.quota()
        console.print(
            Panel(
                f"Tier: [cyan]{q.tier_label}[/cyan] ({q.tier})\n"
                f"Daily Jobs: [bold]{q.daily_jobs_remaining}/{q.daily_jobs_limit}[/bold] remaining "
                f"(active: {q.active_jobs}/{q.max_concurrent_jobs})\n"
                f"Max Upload: {q.max_upload_mb} MB | Formats: {', '.join(q.allowed_formats) or 'Presets Only'}\n"
                f"Burst Surge Credits: {q.extra_credits}",
                title="Genular Cohort CSI Quota",
            )
        )


@cohort_app.command("audit")
def cohort_audit(
    file_path: str = typer.Argument(..., help="Path to CSV/TSV/Parquet cluster markers table"),
    context: str = typer.Option("overall", "--context", "-c"),
    ttl: str = typer.Option("24h", "--ttl"),
    shred: bool = typer.Option(False, "--shred", help="Immediately crypto-shred job after fetching results"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Run Workflow 1 (Cluster Marker Audit & Artifact Screener) on a marker file."""
    with _make_client(base_url=base_url) as client:
        df = client.cohort.audit_markers(file_path, context=context, retention_ttl=ttl, shred_after_fetch=shred)
        assert isinstance(df, pd.DataFrame)
        cols = [c for c in ("cluster", "symbol", "cohort_log2fc", "atlas_target_csi_score", "quadrant_label", "artifact_flag") if c in df.columns]
        _render_df(df[cols] if cols else df, title="Cohort CSI Marker Audit")


@cohort_app.command("annotate")
def cohort_annotate(
    file_path: str = typer.Argument(..., help="Path to CSV/TSV/Parquet cluster markers or expression table"),
    context: str = typer.Option("overall", "--context", "-c"),
    ttl: str = typer.Option("24h", "--ttl"),
    shred: bool = typer.Option(False, "--shred"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Run Workflow 2 (Context- & Ontology-Aware Cell-Type Annotator) on a cluster table."""
    with _make_client(base_url=base_url) as client:
        df = client.cohort.annotate_clusters(file_path, context=context, retention_ttl=ttl, shred_after_fetch=shred)
        assert isinstance(df, pd.DataFrame)
        cols = [c for c in ("cluster", "assigned_cell_id", "assigned_cell_name", "clade_label", "confidence_tier", "calibrated_probability", "resolution_level") if c in df.columns]
        _render_df(df[cols] if cols else df, title="Cohort CSI Ontology Cluster Annotation")


@cohort_app.command("score")
def cohort_score(
    file_path: str = typer.Argument(..., help="Path to donor pseudobulk CSV/TSV/Parquet or .h5ad file"),
    context: str = typer.Option("overall", "--context", "-c"),
    ttl: str = typer.Option("24h", "--ttl"),
    shred: bool = typer.Option(False, "--shred"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Run Workflow 3 (Donor-Aware Cohort CSI Scorer & Atlas ΔCSI Comparator)."""
    with _make_client(base_url=base_url) as client:
        df = client.cohort.score_cohort_csi(file_path, context=context, retention_ttl=ttl, shred_after_fetch=shred)
        assert isinstance(df, pd.DataFrame)
        cols = [c for c in ("cluster", "symbol", "local_csi_score", "atlas_csi_score", "delta_csi", "cliff_delta_cohort", "shift_label") if c in df.columns]
        _render_df(df[cols] if cols else df, title="Cohort CSI Provisional Scores & ΔCSI Shift")


@cohort_app.command("shred")
def cohort_shred(
    job_id: str = typer.Argument(..., help="Job ID to cryptographically shred"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Immediately destroy per-job AES-256-GCM key and overwrite encrypted artifacts."""
    with _make_client(base_url=base_url) as client:
        res = client.cohort.shred_job(job_id)
        console.print(f"[green]Shredded:[/green] {res.get('job_id')} at {res.get('shredded_at')}")


@app.command("audit")
def cmd_audit(
    file_path: str = typer.Argument(..., help="Path to Scanpy rank_genes_groups or Seurat FindAllMarkers CSV/TSV/Parquet file"),
    title: str | None = typer.Option(None, "--title", "-t", help="Report title shown on the shareable web report"),
    password: str | None = typer.Option(None, "--password", "-p", help="Optional password protecting the shareable link"),
    expires: str = typer.Option("90d", "--expires", help="Link expiration: 7d, 30d, 90d (default), 365d, or never"),
    context: str = typer.Option("overall", "--context", "-c", help="Reference CSI context (default: overall)"),
    min_log2fc: float = typer.Option(0.25, "--min-log2fc", help="Minimum positive log2 fold change retained"),
    max_padj: float = typer.Option(0.05, "--max-padj", help="Maximum adjusted p-value retained"),
    top_n: int = typer.Option(100, "--top-n", help="Max top markers per cluster"),
    no_share: bool = typer.Option(False, "--no-share", help="Run marker audit locally without creating a web report URL"),
    open_browser: bool = typer.Option(False, "--open", help="Open the shareable report URL in your browser"),
    as_json: bool = typer.Option(False, "--json", help="Emit JSON summary"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Audit a Scanpy or Seurat marker table against Genular CSI and publish a shareable report URL."""
    with _make_client(base_url=base_url) as client:
        rep = client.cohort.audit(
            file_path,
            title=title,
            password=password,
            expires_in=expires,
            context=context,
            min_log2fc=min_log2fc,
            max_padj=max_padj,
            top_n_per_cluster=top_n,
            share=not no_share,
            open_browser=open_browser,
        )
        if as_json:
            console.print_json(
                json.dumps(
                    {
                        "url": rep.url,
                        "slug": rep.slug,
                        "title": rep.title,
                        "password_protected": rep.password_protected,
                        "retention": rep.retention,
                        "delta_csi_mode": rep.delta_csi_mode,
                        "summary": rep.summary,
                    },
                    default=str,
                )
            )
            return
        console.print(Panel.fit(str(rep), title="Genular Cohort Audit Report", border_style="green"))


@app.command("restore")
def cmd_restore(
    disease_id: str = typer.Argument(..., help="Disease Ontology ID (e.g. MONDO0005812 for influenza)"),
    tissue_id: str | None = typer.Option(None, "--tissue", "-t", help="Optional UBERON tissue ID (e.g. UBERON0000178)"),
    cell_id: str | None = typer.Option(None, "--cell", "-c", help="Optional Cell Ontology ID to scope restoration"),
    evidence_mode: str = typer.Option("all", "--evidence", "-e", help="Evidence filter: all, dual_validated, transcriptomic"),
    max_drugs: int = typer.Option(15, "--limit", "-n"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Compute a same-organ Disease-to-Health State Restoration plan and rank Tier 1 drugs."""
    with _make_client(base_url=base_url) as client:
        data = client.therapeutics.restore(
            disease_id,
            tissue_id=tissue_id,
            cell_id=cell_id,
            max_drugs=max_drugs,
            evidence_mode=evidence_mode,
        )
    if as_json:
        console.print_json(json.dumps(data))
        return
    plan = data.get("restoration_plan") or {}
    df = pd.DataFrame(plan.get("tier1_drugs") or [])
    eco = data.get("ecosystem") or {}
    cols = [
        c
        for c in ("name", "chembl_id", "max_phase", "restoration_score", "primary_action_type", "max_vital_hazard_pct", "is_approved_indication")
        if c in df.columns
    ]
    _render_df(
        df[cols] if cols else df,
        title=f"State Restoration :: {eco.get('disease_label', disease_id)} in {eco.get('tissue_label', tissue_id or 'auto')}",
        max_rows=max_drugs,
    )


@app.command("drug")
def cmd_drug(
    chembl_id: str = typer.Argument(..., help="ChEMBL ID (e.g. CHEMBL941 for Imatinib)"),
    simulate_pc: float | None = typer.Option(None, "--pc", help="Simulate dose-response at pC = -log10(M)"),
    partner: str | None = typer.Option(None, "--partner", help="Optional partner ChEMBL ID for 2-drug safety simulation"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Inspect a clinical drug profile or run dose-dependent 12-organ single-cell hazard simulation."""
    with _make_client(base_url=base_url) as client:
        if simulate_pc is not None or partner is not None:
            data = client.therapeutics.simulate_dose(chembl_id, pC=simulate_pc, partner_chembl_id=partner)
        else:
            data = client.therapeutics.drug_profile(chembl_id)
    if as_json or simulate_pc is not None or partner is not None:
        console.print_json(json.dumps(data))
        return
    df = pd.DataFrame(data.get("targets") or [])
    cols = [c for c in ("symbol", "action_type", "pchembl", "is_mechanism", "assay_count") if c in df.columns]
    _render_df(df[cols] if cols else df, title=f"Drug Targets :: {data.get('name', chembl_id)} ({chembl_id})")


@app.command("expression")
def cmd_expression(
    genes: str = typer.Argument(..., help="Comma-separated HGNC gene symbols (e.g. CD3D,CD8A,MS4A1,NKG7)"),
    tissue: str | None = typer.Option(None, "--tissue", "-t"),
    disease: str | None = typer.Option(None, "--disease", "-d"),
    max_cell_types: int = typer.Option(15, "--rows", "-n"),
    compare_healthy: bool = typer.Option(False, "--compare-healthy"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Query exact cell-weighted single-cell expression dotplot metrics across the human atlas."""
    with _make_client(base_url=base_url) as client:
        df = client.expression.dotplot(
            genes,
            tissue=tissue,
            disease=disease,
            max_cell_types=max_cell_types,
            compare_healthy=compare_healthy,
            as_dataframe=True,
        )
    assert isinstance(df, pd.DataFrame)
    if as_json:
        console.print_json(df.to_json(orient="records"))
        return
    cols = [c for c in ("cell_label", "lineage", "symbol", "pct", "expr_all", "csi", "log2fc", "conf") if c in df.columns]
    _render_df(df[cols] if cols else df, title=f"Expression Explorer :: {genes}", max_rows=30)


@app.command("tissue")
def cmd_tissue(
    tissue_id: str = typer.Argument(..., help="UBERON tissue ID (e.g. UBERON0002048 for lung)"),
    compare_to: str | None = typer.Option(None, "--compare", help="Optional second UBERON tissue ID to compare"),
    limit: int = typer.Option(25, "--limit", "-n"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Inspect a human tissue cellular ecosystem or compare two UBERON tissues."""
    with _make_client(base_url=base_url) as client:
        if compare_to:
            df = client.tissues.compare(tissue_id, compare_to, limit=limit, as_dataframe=True)
            assert isinstance(df, pd.DataFrame)
            if as_json:
                console.print_json(df.to_json(orient="records"))
            else:
                _render_df(df, title=f"Tissue Comparison :: {tissue_id} vs {compare_to}", max_rows=limit)
            return
        data = client.tissues.details(tissue_id, limit=limit)
    if as_json:
        console.print_json(json.dumps(data))
        return
    df = pd.DataFrame(data.get("topMarkers") or [])
    cols = [c for c in ("symbol", "score", "healthyScore", "tier", "confidenceClass", "bioPrev") if c in df.columns]
    tinfo = data.get("tissue") or {}
    _render_df(df[cols] if cols else df, title=f"Tissue Markers :: {tinfo.get('name', tissue_id)}", max_rows=limit)


@app.command("harmonize")
def cmd_harmonize(
    identifiers: str = typer.Argument(..., help="Comma-separated mixed gene/protein IDs (symbols, Ensembl, UniProt, CD, MGI, Excel dates)"),
    no_excel_fix: bool = typer.Option(False, "--no-excel-fix", help="Disable rescue of Excel date-corrupted gene symbols"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Batch-harmonize messy gene and protein identifiers to canonical human HGNC/Ensembl/UniProt/MANE records."""
    items = [x.strip() for x in identifiers.split(",") if x.strip()]
    with _make_client(base_url=base_url) as client:
        df = client.genes.harmonize(items, fix_excel_dates=not no_excel_fix, as_dataframe=True)
    assert isinstance(df, pd.DataFrame)
    if as_json:
        console.print_json(df.to_json(orient="records"))
        return
    cols = [c for c in ("input", "status", "matched_via", "symbol", "ncbi_gene_id", "ensembl_id", "uniprot_id", "cd_antigen", "mgi_id", "has_csi") if c in df.columns]
    _render_df(df[cols] if cols else df, title="Gene & Protein ID Harmonization", max_rows=40)


@app.command("triage")
def cmd_triage(
    identifiers: str = typer.Argument(..., help="Comma-separated GWAS/CRISPR/RNA-seq hit genes"),
    mode: str = typer.Option("balanced", "--mode", "-m", help="balanced | therapeutic_target | clinical_genetics | biomarker"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Prioritize a gene hit list across CSI cell specificity, target safety, clinical drugs, ClinGen, and ClinVar."""
    items = [x.strip() for x in identifiers.split(",") if x.strip()]
    with _make_client(base_url=base_url) as client:
        df = client.genes.triage(items, ranking_mode=mode, as_dataframe=True)
    assert isinstance(df, pd.DataFrame)
    if as_json:
        console.print_json(df.to_json(orient="records"))
        return
    cols = [c for c in ("priority_rank", "symbol", "priority_score", "top_cell_name", "peak_csi", "vital_organ_safety_pct", "top_drug_name", "clinvar_pathogenic", "clingen_top_disease") if c in df.columns]
    _render_df(df[cols] if cols else df, title=f"Multi-Omic Hit-List Triage ({mode})", max_rows=30)


@app.command("locus")
def cmd_locus(
    region: str = typer.Argument(..., help="GRCh38 region (e.g. chr17:39500000-40000000)"),
    flanking_kb: float = typer.Option(0.0, "--flanking-kb", "-f"),
    coding_only: bool = typer.Option(False, "--coding-only"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Map a GRCh38 genomic interval to overlapping human genes and converging CSI cell types."""
    with _make_client(base_url=base_url) as client:
        res = client.genes.locus(region, flanking_kb=flanking_kb, protein_coding_only=coding_only)
    assert isinstance(res, dict)
    if as_json:
        console.print_json(
            json.dumps(
                {
                    "locus": res.get("locus"),
                    "genes": res["genes"].to_dict(orient="records"),
                    "cell_convergence": res["cell_convergence"].to_dict(orient="records"),
                }
            )
        )
        return
    df_g = res["genes"]
    cols_g = [c for c in ("symbol", "gene_type", "grch38_start", "top_cell_name", "peak_csi", "clinvar_pathogenic", "top_drug_name") if c in df_g.columns]
    _render_df(df_g[cols_g] if cols_g else df_g, title=f"Locus Genes :: {region}", max_rows=25)
    df_c = res["cell_convergence"]
    cols_c = [c for c in ("cell_id", "cell_name", "lineage", "n_matched_genes", "fold_enrichment", "fdr_q") if c in df_c.columns]
    _render_df(df_c[cols_c] if cols_c else df_c, title=f"Converging CSI Cell States :: {region}", max_rows=15)


@app.command("phenotypes")
def cmd_phenotypes(
    terms: str = typer.Argument(..., help="Comma-separated HPO IDs (HP:0002721,HP:0001875) or clinical symptom names"),
    match_mode: str = typer.Option("union", "--mode", help="union | intersection"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Map HPO clinical phenotypes to disease genes and converging causal human cell types."""
    items = [x.strip() for x in terms.split(",") if x.strip()]
    with _make_client(base_url=base_url) as client:
        res = client.diseases.phenotype_to_cells(items, match_mode=match_mode)
    assert isinstance(res, dict)
    if as_json:
        console.print_json(
            json.dumps(
                {
                    "summary": res.get("summary"),
                    "genes": res["genes"].head(50).to_dict(orient="records"),
                    "cell_convergence": res["cell_convergence"].to_dict(orient="records"),
                }
            )
        )
        return
    df_c = res["cell_convergence"]
    cols_c = [c for c in ("cell_id", "cell_name", "lineage", "n_matched_genes", "fold_enrichment", "fdr_q", "weighted_csi_score") if c in df_c.columns]
    _render_df(df_c[cols_c] if cols_c else df_c, title=f"HPO -> Causal Human Cell Types ({match_mode})", max_rows=20)


@app.command("panel")
def cmd_panel(
    markers: str = typer.Argument(..., help="Comma-separated CITE-seq or flow cytometry antibody markers (e.g. CD3,CD16,CD20,CD66b,PD-1,HLA-DR)"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Translate CITE-seq/flow antibody panels to canonical genes, Leonore cohorts, and mouse/rat ortholog checks."""
    items = [x.strip() for x in markers.split(",") if x.strip()]
    with _make_client(base_url=base_url) as client:
        df = client.genes.translate_panel(items, as_dataframe=True)
    assert isinstance(df, pd.DataFrame)
    if as_json:
        console.print_json(df.to_json(orient="records"))
        return
    cols = [c for c in ("input_marker", "canonical_symbol", "multi_subunit_complex", "is_surfaceome", "leonore_cohorts_count", "mgi_id", "preclinical_readiness") if c in df.columns]
    _render_df(df[cols] if cols else df, title="CITE-seq / Flow Panel & Rodent Ortholog Audit", max_rows=30)


@app.command("trimodal")
def cmd_trimodal(
    symbols: str = typer.Argument(..., help="Comma-separated HGNC gene symbols (e.g. CD8A,MS4A1,ERBB2,NKG7)"),
    organ: str = typer.Option("", "--organ", "-o"),
    as_json: bool = typer.Option(False, "--json"),
    base_url: str | None = typer.Option(None, "--base-url"),
) -> None:
    """Cross-verify genes across Genular CSI, Esther held-out/Xenium cohorts, and Leonore flow cytometry."""
    items = [x.strip() for x in symbols.split(",") if x.strip()]
    with _make_client(base_url=base_url) as client:
        df = client.ecosystem.verify_genes(items, organ=organ, as_dataframe=True)
    assert isinstance(df, pd.DataFrame)
    if as_json:
        console.print_json(df.to_json(orient="records"))
        return
    cols = [c for c in ("symbol", "esther_lead_organ", "esther_lead_cell_type", "esther_lead_detect_prob_pct", "esther_xenium_cell_type", "leonore_channels", "leonore_cohort_count") if c in df.columns]
    _render_df(df[cols] if cols else df, title="Tri-Modal Cross-Platform Verification (Genular x Esther x Leonore)", max_rows=25)


def main() -> None:
    app()


if __name__ == "__main__":
    main()
