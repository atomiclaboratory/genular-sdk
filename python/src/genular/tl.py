"""Scanpy / AnnData native single-cell bioinformatics tools (`genular.tl`)."""

from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from .client import GenularClient, get_client
from .exceptions import GenularValidationError


def _extract_cluster_markers_from_adata(
    adata: Any,
    *,
    groupby: str,
    top_n: int = 25,
    rank_genes_key: str = "rank_genes_groups",
) -> dict[str, list[str]]:
    """Extract top positive differentially expressed gene symbols per cluster from `AnnData`."""
    if groupby not in adata.obs.columns:
        raise GenularValidationError(f"Cluster column '{groupby}' not found in `adata.obs`.")

    cluster_markers: dict[str, list[str]] = {}
    rgg = adata.uns.get(rank_genes_key)
    if isinstance(rgg, dict) and "names" in rgg:
        names = rgg["names"]
        dt = getattr(names, "dtype", None)
        groups = list(dt.names) if dt is not None and dt.names else list(names.keys())
        for grp in groups:
            genes = [str(g).strip() for g in list(names[grp])[:top_n] if str(g).strip()]
            cluster_markers[str(grp)] = genes
        if cluster_markers:
            return cluster_markers

    # Fallback: rank genes per group directly by mean difference vs rest on `adata.X`
    var_names = np.asarray(adata.var_names.astype(str))
    groups = adata.obs[groupby].astype(str).values
    unique_groups = pd.unique(groups)
    mat = adata.X

    for grp in unique_groups:
        mask = groups == grp
        if not np.any(mask):
            continue
        sub = mat[mask]
        mean_in = np.asarray(sub.mean(axis=0)).ravel()
        if np.any(~mask):
            mean_out = np.asarray(mat[~mask].mean(axis=0)).ravel()
        else:
            mean_out = np.zeros_like(mean_in)
        diff = mean_in - mean_out
        top_idx = np.argsort(diff)[::-1][:top_n]
        cluster_markers[str(grp)] = [str(g) for g in var_names[top_idx] if str(g).strip()]

    return cluster_markers


def annotate_adata(
    adata: Any,
    *,
    groupby: str = "leiden",
    top_n: int = 25,
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    rank_genes_key: str = "rank_genes_groups",
    key_added: str = "genular",
    copy: bool = False,
    client: GenularClient | None = None,
) -> Any:
    """Annotate single-cell `AnnData` clusters with CSI Cell Ontology identities and calibrated probabilities.

    Populates:
      - `adata.obs[f'{key_added}_cell_id']`
      - `adata.obs[f'{key_added}_cell_type']`
      - `adata.obs[f'{key_added}_score']`
      - `adata.obs[f'{key_added}_probability']`
      - `adata.obs[f'{key_added}_confidence_class']`
      - `adata.uns[key_added]` (full top-5 predictions per cluster + exact CSI release provenance)
    """
    if copy:
        adata = adata.copy()

    cl = client or get_client()
    cluster_markers = _extract_cluster_markers_from_adata(
        adata, groupby=groupby, top_n=top_n, rank_genes_key=rank_genes_key
    )
    if not cluster_markers:
        raise GenularValidationError(f"Could not extract any cluster markers for groupby='{groupby}'.")

    top_id_map: dict[str, str] = {}
    top_name_map: dict[str, str] = {}
    top_score_map: dict[str, float] = {}
    top_prob_map: dict[str, float] = {}
    top_class_map: dict[str, str] = {}
    all_rows: list[dict[str, Any]] = []
    provenance: dict[str, Any] = {}

    for cluster_label, genes in cluster_markers.items():
        if not genes:
            continue
        preds_df = cl.vcd.predict_cell_identity(
            genes,
            context=context,
            baseline=baseline,
            gene_set=gene_set,
            limit=5,
            as_dataframe=True,
        )
        assert isinstance(preds_df, pd.DataFrame)
        provenance = preds_df.attrs.get("genular_provenance", provenance)
        if preds_df.empty:
            continue

        best = preds_df.iloc[0]
        top_id_map[cluster_label] = str(best.get("cell_id") or "unassigned")
        top_name_map[cluster_label] = str(best.get("cell_name") or "Unassigned")
        top_score_map[cluster_label] = float(best.get("association_score") or 0.0)
        prob_val = best.get("calibrated_probability")
        top_prob_map[cluster_label] = float(prob_val) if pd.notna(prob_val) else float("nan")
        top_class_map[cluster_label] = str(best.get("confidence_class") or "D")

        for rank_i, (_, row) in enumerate(preds_df.iterrows(), start=1):
            all_rows.append({"cluster": cluster_label, "rank": rank_i, **row.to_dict()})

    grp_series = adata.obs[groupby].astype(str)
    adata.obs[f"{key_added}_cell_id"] = grp_series.map(top_id_map).fillna("unassigned")
    adata.obs[f"{key_added}_cell_type"] = grp_series.map(top_name_map).fillna("Unassigned")
    adata.obs[f"{key_added}_score"] = grp_series.map(top_score_map).astype(float)
    adata.obs[f"{key_added}_probability"] = grp_series.map(top_prob_map).astype(float)
    adata.obs[f"{key_added}_confidence_class"] = grp_series.map(top_class_map).fillna("NA")

    adata.uns[key_added] = {
        "groupby": groupby,
        "context": context,
        "baseline": baseline,
        "top_n_markers": top_n,
        "provenance": provenance,
        "cluster_markers": cluster_markers,
        "predictions": pd.DataFrame(all_rows),
    }
    return adata if copy else None


def score_signatures(
    adata: Any,
    cell_ids: list[str],
    *,
    context: str = "overall",
    baseline: str = "primary",
    top_n: int = 30,
    key_prefix: str = "csi_",
    copy: bool = False,
    client: GenularClient | None = None,
) -> Any:
    """Fetch CSI calibrated signatures for `cell_ids` and compute score-weighted cell activity in `adata.obs`."""
    if copy:
        adata = adata.copy()

    cl = client or get_client()
    var_upper = {str(v).upper(): idx for idx, v in enumerate(adata.var_names)}
    mat = adata.X
    signatures_used: dict[str, list[str]] = {}
    provenance: dict[str, Any] = {}

    for raw_cid in cell_ids:
        cid = cl.cells.resolve_cell_id(raw_cid)
        sig_df = cl.cells.export_signature(
            cid, context=context, baseline=baseline, limit=top_n, output_format="dataframe"
        )
        assert isinstance(sig_df, pd.DataFrame)
        provenance = sig_df.attrs.get("genular_provenance", provenance)
        if sig_df.empty or "symbol" not in sig_df.columns:
            adata.obs[f"{key_prefix}{cid}"] = np.nan
            continue

        matched_indices: list[int] = []
        weights: list[float] = []
        matched_syms: list[str] = []
        for _, row in sig_df.iterrows():
            sym = str(row.get("symbol") or "").upper()
            if sym in var_upper:
                matched_indices.append(var_upper[sym])
                w = float(row.get("score") or 50.0) / 100.0
                weights.append(max(0.01, w))
                matched_syms.append(sym)

        if not matched_indices:
            adata.obs[f"{key_prefix}{cid}"] = 0.0
            continue

        sub = mat[:, matched_indices]
        dense = sub.toarray() if hasattr(sub, "toarray") else np.asarray(sub)
        w_arr = np.asarray(weights, dtype=float)
        w_arr = w_arr / w_arr.sum()
        scores = dense @ w_arr
        adata.obs[f"{key_prefix}{cid}"] = np.asarray(scores, dtype=float).ravel()
        signatures_used[cid] = matched_syms

    adata.uns.setdefault("genular_signatures", {}).update(
        {"context": context, "baseline": baseline, "provenance": provenance, "matched_genes": signatures_used}
    )
    return adata if copy else None


def deconvolve_pseudobulk(
    adata: Any,
    *,
    sample_key: str | None = None,
    layer: str | None = None,
    center: bool = True,
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    max_results: int = 25,
    client: GenularClient | None = None,
) -> pd.DataFrame | dict[str, Any]:
    """Aggregate `AnnData` expression per sample (or whole dataset) and run CSI bulk deconvolution.

    When `sample_key` spans >= 2 groups and `center=True` (default), subtracts the per-gene
    cross-sample mean (clipped at 0) so shared housekeeping / pan-lineage transcripts do not
    dominate deconvolution on full-transcriptome datasets.
    """
    cl = client or get_client()
    mat = adata.layers[layer] if layer and layer in adata.layers else adata.X
    genes = pd.Index(adata.var_names.astype(str), name="gene")

    if sample_key is None:
        mean_vec = np.asarray(mat.mean(axis=0)).ravel()
        expr_df = pd.DataFrame({"pseudobulk": mean_vec}, index=genes)
    else:
        if sample_key not in adata.obs.columns:
            raise GenularValidationError(f"sample_key '{sample_key}' not found in `adata.obs`.")
        samples = adata.obs[sample_key].astype(str).values
        cols: dict[str, np.ndarray] = {}
        for s in pd.unique(samples):
            mask = samples == s
            if np.any(mask):
                cols[str(s)] = np.asarray(mat[mask].mean(axis=0)).ravel()
        expr_df = pd.DataFrame(cols, index=genes)

    # Deduplicate uppercase gene index by first occurrence
    expr_df.index = expr_df.index.str.upper()
    expr_df = expr_df[~expr_df.index.duplicated(keep="first")]
    if center and expr_df.shape[1] >= 2:
        expr_df = expr_df.sub(expr_df.mean(axis=1), axis=0).clip(lower=0.0)
    return cl.vcd.deconvolve_bulk(
        expr_df,
        context=context,
        baseline=baseline,
        gene_set=gene_set,
        max_results=max_results,
        as_dataframe=True,
    )


def to_gmt(
    cell_ids: list[str],
    *,
    context: str = "overall",
    baseline: str = "primary",
    top_n: int = 50,
    save_path: str | Path | None = None,
    client: GenularClient | None = None,
) -> dict[str, list[str]]:
    """Export CSI cell signatures as a GMT dictionary (and optional `.gmt` file) for `gseapy`."""
    cl = client or get_client()
    return cl.cells.to_gmt(
        cell_ids, context=context, baseline=baseline, top_n=top_n, save_path=save_path
    )


def extract_adata_markers_table(
    adata: Any,
    *,
    groupby: str = "leiden",
    top_n: int = 100,
    rank_genes_key: str = "rank_genes_groups",
) -> pd.DataFrame:
    """Locally extract a tidy `(cluster, gene, log2fc, pval_adj)` marker table from `AnnData` without uploading raw cells."""
    if groupby not in adata.obs.columns:
        raise GenularValidationError(f"Cluster column '{groupby}' not found in `adata.obs`.")

    rgg = adata.uns.get(rank_genes_key)
    rows: list[dict[str, Any]] = []
    if isinstance(rgg, dict) and "names" in rgg:
        names = rgg["names"]
        lfcs = rgg.get("logfoldchanges")
        pvals = rgg["pvals_adj"] if rgg.get("pvals_adj") is not None else rgg.get("pvals")
        scores = rgg.get("scores")
        dt = getattr(names, "dtype", None)
        groups = list(dt.names) if dt is not None and dt.names else list(names.keys())
        for grp in groups:
            g_list = list(names[grp])[:top_n]
            l_list = list(lfcs[grp])[:top_n] if lfcs is not None else [None] * len(g_list)
            s_list = list(scores[grp])[:top_n] if scores is not None else [None] * len(g_list)
            p_list = list(pvals[grp])[:top_n] if pvals is not None else [0.001] * len(g_list)
            for g, lfc, sc_val, pv in zip(g_list, l_list, s_list, p_list, strict=False):
                sym = str(g).strip()
                if not sym:
                    continue
                if lfc is not None and pd.notna(lfc) and np.isfinite(float(lfc)):
                    lfc_f = float(lfc)
                    if lfc_f <= 0.0:
                        continue
                elif sc_val is not None and pd.notna(sc_val) and np.isfinite(float(sc_val)):
                    if float(sc_val) <= 0.0:
                        continue
                    lfc_f = min(6.0, max(0.25, float(sc_val) / 4.0))
                else:
                    lfc_f = 1.5
                pv_f = float(pv) if pv is not None and pd.notna(pv) and np.isfinite(float(pv)) else 0.01
                rows.append({"cluster": str(grp), "gene": sym, "log2fc": round(lfc_f, 4), "pval_adj": pv_f})
        if rows:
            return pd.DataFrame(rows)

    # Local sparse/dense fallback differential summary on `adata.X`
    var_names = np.asarray(adata.var_names.astype(str))
    groups = adata.obs[groupby].astype(str).values
    mat = adata.X
    for grp in pd.unique(groups):
        mask = groups == grp
        if not np.any(mask):
            continue
        sub_in = mat[mask]
        mean_in = np.asarray(sub_in.mean(axis=0)).ravel().astype(float)
        mean_out = (
            np.asarray(mat[~mask].mean(axis=0)).ravel().astype(float)
            if np.any(~mask)
            else np.zeros_like(mean_in)
        )
        lfc_arr = np.log2((np.maximum(0.0, mean_in) + 0.05) / (np.maximum(0.0, mean_out) + 0.05))
        top_idx = np.argsort(lfc_arr)[::-1][:top_n]
        for idx in top_idx:
            if mean_in[idx] <= 0:
                continue
            rows.append({
                "cluster": str(grp),
                "gene": str(var_names[idx]).strip(),
                "log2fc": round(float(lfc_arr[idx]), 4),
                "pval_adj": 0.001,
            })
    return pd.DataFrame(rows)


def extract_adata_donor_pseudobulk(
    adata: Any,
    *,
    donor_key: str,
    groupby: str = "leiden",
    layer: str | None = None,
    min_cells_per_group: int = 5,
    max_genes: int = 3000,
) -> pd.DataFrame:
    """Locally aggregate `AnnData` into zero-preserving CP10K donor x cluster sufficient statistics (zero raw cell upload)."""
    if donor_key not in adata.obs.columns:
        raise GenularValidationError(f"donor_key '{donor_key}' not found in `adata.obs`.")
    if groupby not in adata.obs.columns:
        raise GenularValidationError(f"Cluster column '{groupby}' not found in `adata.obs`.")

    mat = adata.layers[layer] if layer and layer in adata.layers else adata.X
    var_names = np.asarray(adata.var_names.astype(str))
    donors = adata.obs[donor_key].astype(str).values
    clusters = adata.obs[groupby].astype(str).values

    # Normalize each cell to CP10K cleanly
    is_sparse = hasattr(mat, "tocsr")
    if is_sparse:
        csr = mat.tocsr().astype(np.float64)
        sample_vals = csr.data[: min(5000, csr.data.size)]
        is_log1p = bool(
            sample_vals.size > 0
            and np.max(sample_vals) < 16.0
            and not np.allclose(sample_vals, np.round(sample_vals), atol=1e-4)
        )
        if is_log1p:
            csr = csr.copy()
            csr.data = np.expm1(np.clip(csr.data, 0.0, 20.0))
        row_sums = np.asarray(csr.sum(axis=1)).ravel()
        row_sums = np.where(row_sums > 0.0, row_sums, 1.0)
        inv = 10000.0 / row_sums
        cp10k = csr.multiply(inv[:, None]).tocsr()
    else:
        arr = np.asarray(mat, dtype=np.float64)
        is_log1p = bool(
            arr.size > 0
            and np.max(arr) < 16.0
            and not np.allclose(arr, np.round(arr), atol=1e-4)
        )
        if is_log1p:
            arr = np.expm1(np.clip(arr, 0.0, 20.0))
        row_sums = arr.sum(axis=1, keepdims=True)
        row_sums = np.where(row_sums > 0.0, row_sums, 1.0)
        cp10k = (arr / row_sums) * 10000.0

    # Group cell indices by (donor, cluster)
    pair_indices: dict[tuple[str, str], list[int]] = {}
    for idx, (dn, cl) in enumerate(zip(donors, clusters, strict=True)):
        pair_indices.setdefault((dn, cl), []).append(idx)

    valid_pairs = [(k, np.asarray(idxs, dtype=np.int64)) for k, idxs in pair_indices.items() if len(idxs) >= min_cells_per_group]
    if not valid_pairs:
        valid_pairs = [(k, np.asarray(idxs, dtype=np.int64)) for k, idxs in pair_indices.items() if len(idxs) >= 1]

    group_means = np.zeros((len(valid_pairs), len(var_names)), dtype=np.float64)
    group_det = np.zeros((len(valid_pairs), len(var_names)), dtype=np.int64)
    for gi, (_, idxs) in enumerate(valid_pairs):
        sub = cp10k[idxs]
        group_means[gi] = np.asarray(sub.mean(axis=0)).ravel()
        group_det[gi] = np.asarray((sub > 0).sum(axis=0)).ravel().astype(np.int64)

    gene_max = group_means.max(axis=0)
    keep_idx = np.where(gene_max > 0.01)[0]
    if len(keep_idx) > max_genes:
        g_var = group_means[:, keep_idx].var(axis=0)
        keep_idx = keep_idx[np.argsort(g_var)[::-1][:max_genes]]

    rows: list[dict[str, Any]] = []
    for gi, ((dn, cl), idxs) in enumerate(valid_pairs):
        nc = int(len(idxs))
        for g_i in keep_idx:
            mv = float(group_means[gi, g_i])
            kd = int(group_det[gi, g_i])
            if mv <= 0.0 and kd == 0:
                continue
            rows.append({
                "donor_id": dn,
                "cluster": cl,
                "gene": str(var_names[g_i]).strip(),
                "mean_cp10k": round(mv, 5),
                "n_detected": kd,
                "n_cells": nc,
            })
    return pd.DataFrame(rows)


def audit_markers(
    adata_or_df: Any,
    *,
    groupby: str = "leiden",
    top_n: int = 100,
    rank_genes_key: str = "rank_genes_groups",
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    retention_ttl: str = "24h",
    passphrase: str | None = None,
    shred_after_fetch: bool = False,
    client: GenularClient | None = None,
) -> pd.DataFrame:
    """Audit `AnnData` or marker `DataFrame` against calibrated CSI profiles and artifact lexicons (Workflow 1)."""
    cl = client or get_client()
    is_adata = hasattr(adata_or_df, "obs") and hasattr(adata_or_df, "var_names")
    markers_df = (
        extract_adata_markers_table(adata_or_df, groupby=groupby, top_n=top_n, rank_genes_key=rank_genes_key)
        if is_adata
        else adata_or_df
    )
    res_df = cl.cohort.audit_markers(
        markers_df,
        context=context,
        baseline=baseline,
        gene_set=gene_set,
        retention_ttl=retention_ttl,
        passphrase=passphrase,
        shred_after_fetch=shred_after_fetch,
        as_dataframe=True,
    )
    assert isinstance(res_df, pd.DataFrame)
    if is_adata:
        adata_or_df.uns["genular_marker_audit"] = {
            "groupby": groupby,
            "context": context,
            "provenance": res_df.attrs.get("genular_provenance", {}),
            "cluster_summaries": res_df.attrs.get("genular_cluster_summaries", []),
            "audited_markers": res_df,
        }
    return res_df


def annotate_clusters_csi(
    adata: Any,
    *,
    groupby: str = "leiden",
    top_n: int = 80,
    rank_genes_key: str = "rank_genes_groups",
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    key_added: str = "genular_csi",
    retention_ttl: str = "24h",
    passphrase: str | None = None,
    shred_after_fetch: bool = False,
    copy: bool = False,
    client: GenularClient | None = None,
) -> Any:
    """Annotate `AnnData` clusters via Cohort CSI Workflow 2 (negative-clade exclusion + CL DAG ancestor fallback)."""
    if copy:
        adata = adata.copy()
    cl = client or get_client()
    markers_df = extract_adata_markers_table(adata, groupby=groupby, top_n=top_n, rank_genes_key=rank_genes_key)
    ann_df = cl.cohort.annotate_clusters(
        markers_df,
        context=context,
        baseline=baseline,
        gene_set=gene_set,
        retention_ttl=retention_ttl,
        passphrase=passphrase,
        shred_after_fetch=shred_after_fetch,
        as_dataframe=True,
    )
    assert isinstance(ann_df, pd.DataFrame)

    id_map = dict(zip(ann_df["cluster"].astype(str), ann_df["assigned_cell_id"].astype(str), strict=True)) if not ann_df.empty else {}
    name_map = dict(zip(ann_df["cluster"].astype(str), ann_df["assigned_cell_name"].astype(str), strict=True)) if not ann_df.empty else {}
    prob_map = dict(zip(ann_df["cluster"].astype(str), pd.to_numeric(ann_df["calibrated_probability"], errors="coerce"), strict=True)) if not ann_df.empty else {}
    res_map = dict(zip(ann_df["cluster"].astype(str), ann_df["resolution_level"].astype(str), strict=True)) if not ann_df.empty else {}
    clade_map = dict(zip(ann_df["cluster"].astype(str), ann_df["clade_label"].astype(str), strict=True)) if not ann_df.empty else {}

    grp_series = adata.obs[groupby].astype(str)
    adata.obs[f"{key_added}_cell_id"] = grp_series.map(id_map).fillna("unassigned")
    adata.obs[f"{key_added}_cell_type"] = grp_series.map(name_map).fillna("Unassigned")
    adata.obs[f"{key_added}_probability"] = grp_series.map(prob_map).astype(float)
    adata.obs[f"{key_added}_resolution_level"] = grp_series.map(res_map).fillna("unresolved")
    adata.obs[f"{key_added}_clade"] = grp_series.map(clade_map).fillna("Other")
    adata.uns[key_added] = {
        "groupby": groupby,
        "context": context,
        "baseline": baseline,
        "provenance": ann_df.attrs.get("genular_provenance", {}),
        "annotations": ann_df,
    }
    return adata if copy else None


def score_cohort_csi(
    adata: Any,
    *,
    donor_key: str,
    groupby: str = "leiden",
    layer: str | None = None,
    min_cells_per_group: int = 5,
    context: str = "overall",
    baseline: str = "primary",
    gene_set: str = "all",
    cluster_cell_map: dict[str, str] | None = None,
    retention_ttl: str = "24h",
    passphrase: str | None = None,
    shred_after_fetch: bool = False,
    client: GenularClient | None = None,
) -> pd.DataFrame:
    """Locally aggregate donor pseudobulks from `AnnData` and compute provisional CSI + Atlas ΔCSI shifts (Workflow 3)."""
    cl = client or get_client()
    pb_df = extract_adata_donor_pseudobulk(
        adata,
        donor_key=donor_key,
        groupby=groupby,
        layer=layer,
        min_cells_per_group=min_cells_per_group,
    )
    shift_df = cl.cohort.score_cohort_csi(
        pb_df,
        context=context,
        baseline=baseline,
        gene_set=gene_set,
        cluster_cell_map=cluster_cell_map,
        retention_ttl=retention_ttl,
        passphrase=passphrase,
        shred_after_fetch=shred_after_fetch,
        as_dataframe=True,
    )
    assert isinstance(shift_df, pd.DataFrame)
    adata.uns["genular_cohort_csi"] = {
        "donor_key": donor_key,
        "groupby": groupby,
        "context": context,
        "provenance": shift_df.attrs.get("genular_provenance", {}),
        "cluster_summaries": shift_df.attrs.get("genular_cluster_summaries", []),
        "comparisons": shift_df,
    }
    return shift_df


def harmonize_adata_var(
    adata: Any,
    *,
    var_col: str | None = None,
    fix_excel_dates: bool = True,
    aggregate_duplicates: str = "sum",
    drop_unmapped: bool = False,
    chunk_size: int = 500,
    copy: bool = True,
    client: GenularClient | None = None,
) -> Any:
    """Harmonize messy `AnnData` feature names (Ensembl, legacy HGNC, CD aliases, Excel-corrupted names) to canonical HGNC symbols.

    Resolves `adata.var_names` (or `adata.var[var_col]`) via `POST /api/v1/genes/harmonize`,
    attaches canonical metadata columns (`original_id`, `canonical_symbol`, `ncbi_gene_id`,
    `ensembl_id`, `hgnc_id`, `matched_via`, `has_csi`, `mgi_id`) to `adata.var`, merges duplicate
    aliases mapping to the same canonical gene across both sparse and dense matrices, and records
    harmonization provenance in `adata.uns["genular_harmonize"]`.

    Parameters
    ----------
    adata:
        Input `AnnData` object.
    var_col:
        Optional column in `adata.var` containing IDs to harmonize (defaults to `adata.var_names`).
    fix_excel_dates:
        Rescue Excel date-corrupted gene symbols such as `1-Mar` -> `MARCHF1` and `2-Sep` -> `SEPTIN2`.
    aggregate_duplicates:
        How to combine multiple features collapsing onto the same canonical HGNC symbol:
        `'sum'` (default, ideal for UMI counts), `'mean'`, or `'first'`.
    drop_unmapped:
        If `True`, removes features that did not map to a canonical human gene. If `False`,
        preserves unmapped features under their original names.
    copy:
        Returns a new `AnnData` object when `True` (default; always returns the harmonized `AnnData`).
    """
    if aggregate_duplicates not in {"sum", "mean", "first"}:
        raise GenularValidationError("aggregate_duplicates must be 'sum', 'mean', or 'first'.")
    if var_col is not None and var_col not in adata.var.columns:
        raise GenularValidationError(f"Column '{var_col}' not found in `adata.var`.")

    cl = client or get_client()
    raw_ids = (
        adata.var[var_col].astype(str).tolist()
        if var_col is not None
        else [str(v) for v in adata.var_names]
    )
    if not raw_ids:
        raise GenularValidationError("AnnData has zero features to harmonize.")

    harm_df = cl.genes.harmonize(
        raw_ids,
        fix_excel_dates=fix_excel_dates,
        include_mane=False,
        chunk_size=chunk_size,
        as_dataframe=True,
    )
    assert isinstance(harm_df, pd.DataFrame)

    # Align strictly by input position
    if len(harm_df) != len(raw_ids):
        by_inp = {str(r["input"]): r for _, r in harm_df.iterrows()}
        aligned_rows = [by_inp.get(rid, {"input": rid, "status": "unmapped"}) for rid in raw_ids]
        harm_df = pd.DataFrame(aligned_rows)

    var_df = adata.var.copy()
    var_df["original_id"] = raw_ids
    var_df["canonical_symbol"] = harm_df["symbol"].values if "symbol" in harm_df.columns else None
    var_df["ncbi_gene_id"] = harm_df["ncbi_gene_id"].values if "ncbi_gene_id" in harm_df.columns else None
    var_df["ensembl_id"] = harm_df["ensembl_id"].values if "ensembl_id" in harm_df.columns else None
    var_df["hgnc_id"] = harm_df["hgnc_id"].values if "hgnc_id" in harm_df.columns else None
    var_df["matched_via"] = harm_df["matched_via"].values if "matched_via" in harm_df.columns else None
    var_df["has_csi"] = harm_df["has_csi"].values if "has_csi" in harm_df.columns else False
    var_df["mgi_id"] = harm_df["mgi_id"].values if "mgi_id" in harm_df.columns else None
    var_df["harmonize_status"] = harm_df["status"].values if "status" in harm_df.columns else "unmapped"

    target_names: list[str | None] = []
    for orig, sym, st in zip(
        raw_ids,
        var_df["canonical_symbol"].tolist(),
        var_df["harmonize_status"].tolist(),
        strict=True,
    ):
        if st != "unmapped" and sym is not None and pd.notna(sym) and str(sym).strip():
            target_names.append(str(sym).strip())
        elif drop_unmapped:
            target_names.append(None)
        else:
            target_names.append(str(orig))

    keep_indices = [idx for idx, nm in enumerate(target_names) if nm is not None]
    kept_names = [target_names[idx] for idx in keep_indices]
    assert all(nm is not None for nm in kept_names)

    # Group kept column indices by target canonical symbol preserving first-seen order
    unique_names: list[str] = []
    name_to_group: dict[str, int] = {}
    col_groups: list[list[int]] = []
    for orig_idx, nm in zip(keep_indices, kept_names, strict=True):
        assert nm is not None
        g_idx = name_to_group.get(nm)
        if g_idx is None:
            name_to_group[nm] = len(unique_names)
            unique_names.append(nm)
            col_groups.append([orig_idx])
        else:
            col_groups[g_idx].append(orig_idx)

    # Vectorized sparse/dense feature aggregation via indicator matrix M (n_old_vars x n_new_vars)
    from scipy import sparse as _sp

    X_old = adata.X
    n_old_vars = adata.shape[1]
    n_new_vars = len(unique_names)
    has_dups = any(len(g) > 1 for g in col_groups)

    if not has_dups and len(keep_indices) == n_old_vars:
        X_new = X_old.copy() if copy else X_old
        new_var = var_df.copy()
        new_var.index = pd.Index(unique_names, dtype="object")
    else:
        rows_m: list[int] = []
        cols_m: list[int] = []
        vals_m: list[float] = []
        rep_indices: list[int] = []
        for new_j, grp in enumerate(col_groups):
            rep_indices.append(grp[0])
            if aggregate_duplicates == "first":
                rows_m.append(grp[0])
                cols_m.append(new_j)
                vals_m.append(1.0)
            else:
                w = 1.0 / float(len(grp)) if aggregate_duplicates == "mean" else 1.0
                for old_i in grp:
                    rows_m.append(old_i)
                    cols_m.append(new_j)
                    vals_m.append(w)

        M = _sp.csc_matrix((vals_m, (rows_m, cols_m)), shape=(n_old_vars, n_new_vars), dtype=np.float32)
        if _sp.issparse(X_old):
            X_new = (X_old @ M).tocsr()
        else:
            X_new = np.asarray(X_old) @ M.toarray()

        new_var = var_df.iloc[rep_indices].copy()
        new_var["merged_input_count"] = [len(g) for g in col_groups]
        new_var.index = pd.Index(unique_names, dtype="object")

    try:
        import anndata as _ad

        out_adata = _ad.AnnData(
            X=X_new,
            obs=adata.obs.copy(),
            var=new_var,
            uns=dict(adata.uns),
            obsm={k: v.copy() for k, v in adata.obsm.items()} if hasattr(adata, "obsm") else None,
        )
    except ImportError:
        out_adata = adata.copy() if copy else adata
        out_adata.X = X_new
        out_adata.var = new_var

    out_adata.uns["genular_harmonize"] = {
        "n_input_features": len(raw_ids),
        "n_output_features": len(unique_names),
        "n_duplicates_collapsed": int(sum(max(0, len(g) - 1) for g in col_groups)),
        "aggregate_duplicates": aggregate_duplicates,
        "drop_unmapped": drop_unmapped,
        "summary": harm_df.attrs.get("harmonize_summary", {}),
        "provenance": harm_df.attrs.get("genular_provenance", {}),
        "mapping_table": harm_df,
    }
    return out_adata


_AUDIT_COL_ALIASES: dict[str, tuple[str, ...]] = {
    "cluster": (
        "cluster", "clusters", "group", "groups", "cell_type", "cell_label",
        "celltype", "leiden", "louvain", "ident", "seurat_clusters",
    ),
    "gene": (
        "gene", "genes", "names", "symbol", "gene_symbol", "feature",
        "gene_name", "hgnc_symbol", "gene_id",
    ),
    "log2fc": (
        "avg_log2fc", "logfoldchanges", "log2fc", "avg_logfc", "log2_fold_change",
        "logfc", "lfc", "scores", "score",
    ),
    "pval_adj": (
        "p_val_adj", "pvals_adj", "pval_adj", "padj", "fdr", "q", "q_val",
        "qval", "adj_p_val", "p_val", "pvals",
    ),
    "pct_in": ("pct.1", "pct_in", "pct_1", "pct_nz_group", "prevalence_target"),
    "pct_out": ("pct.2", "pct_out", "pct_2", "pct_nz_reference", "prevalence_baseline"),
}


def prepare_markers_for_audit(
    markers_or_adata: Any,
    *,
    groupby: str = "leiden",
    rank_genes_key: str = "rank_genes_groups",
    min_log2fc: float = 0.25,
    max_padj: float = 0.05,
    top_n_per_cluster: int = 100,
) -> tuple[pd.DataFrame, str, dict[str, Any]]:
    """Normalize a Scanpy `rank_genes_groups` DataFrame, Seurat `FindAllMarkers` table, `AnnData`, or file into a clean positive marker table.

    Filters out downregulated or non-significant rows locally and caps to `top_n_per_cluster`
    so large whole-transcriptome DE tables stay compact without uploading raw cells.
    """
    source_tool = "dataframe"
    raw_df: pd.DataFrame

    if hasattr(markers_or_adata, "obs") and hasattr(markers_or_adata, "var_names"):
        source_tool = "anndata"
        raw_df = extract_adata_markers_table(
            markers_or_adata,
            groupby=groupby,
            top_n=max(int(top_n_per_cluster), 150),
            rank_genes_key=rank_genes_key,
        )
    elif isinstance(markers_or_adata, (str, Path)):
        p = Path(markers_or_adata).expanduser()
        if not p.is_file():
            raise GenularValidationError(f"Marker table file not found: {p}")
        ext = p.suffix.lower()
        if ext in {".tsv", ".txt"}:
            raw_df = pd.read_csv(p, sep="\t", comment="#")
        elif ext in {".parquet", ".pq"}:
            raw_df = pd.read_parquet(p)
        else:
            raw_df = pd.read_csv(p, comment="#")
        source_tool = "cli"
    elif isinstance(markers_or_adata, pd.DataFrame):
        raw_df = markers_or_adata.copy()
        cols_l = {str(c).strip().lower() for c in raw_df.columns}
        if {"group", "names"}.issubset(cols_l) or "logfoldchanges" in cols_l or "pvals_adj" in cols_l:
            source_tool = "scanpy"
        elif {"cluster", "gene", "avg_log2fc"}.issubset(cols_l) or "p_val_adj" in cols_l or "pct.1" in cols_l:
            source_tool = "seurat"
    elif isinstance(markers_or_adata, dict):
        rows = []
        for cl_name, genes in markers_or_adata.items():
            for idx, g in enumerate(list(genes)[: int(top_n_per_cluster)], start=1):
                sym = str(g).strip()
                if sym:
                    rows.append({
                        "cluster": str(cl_name),
                        "gene": sym,
                        "log2fc": round(max(0.5, 3.2 - 0.04 * idx), 4),
                        "pval_adj": 1e-4,
                    })
        raw_df = pd.DataFrame(rows)
        source_tool = "dict"
    elif isinstance(markers_or_adata, list):
        raw_df = pd.DataFrame(markers_or_adata)
    else:
        raise GenularValidationError(
            "Input must be a Scanpy rank_genes_groups DataFrame, Seurat FindAllMarkers DataFrame, "
            "AnnData object, dict of cluster marker lists, or path to CSV/TSV/Parquet."
        )

    if raw_df.empty:
        raise GenularValidationError("Input marker table is empty.")

    # Preserve gene symbols when stored as the DataFrame index (common in Seurat FindMarkers)
    lower_map = {str(c).strip().lower(): c for c in raw_df.columns}
    def _pick(key: str) -> str | None:
        for alias in _AUDIT_COL_ALIASES[key]:
            if alias in lower_map:
                return lower_map[alias]
        return None

    c_gene = _pick("gene")
    if c_gene is None and raw_df.index.dtype == object and not isinstance(raw_df.index, pd.RangeIndex):
        raw_df = raw_df.reset_index()
        raw_df = raw_df.rename(columns={raw_df.columns[0]: "gene"})
        lower_map = {str(c).strip().lower(): c for c in raw_df.columns}
        c_gene = _pick("gene")

    if c_gene is None:
        raise GenularValidationError(
            f"Could not locate a gene symbol column ('gene', 'names', 'symbol'). Found: {list(raw_df.columns)[:12]}"
        )

    c_cluster = _pick("cluster")
    c_lfc = _pick("log2fc")
    c_padj = _pick("pval_adj")
    c_pct1 = _pick("pct_in")
    c_pct2 = _pick("pct_out")

    n_raw_rows = int(len(raw_df))
    norm = pd.DataFrame()
    norm["cluster"] = raw_df[c_cluster].astype(str).str.strip() if c_cluster else "Cluster_0"
    norm["gene"] = raw_df[c_gene].astype(str).str.strip()
    norm = norm[(norm["gene"] != "") & (norm["gene"].str.lower() != "nan")].copy()

    if c_lfc:
        lfc_vals = pd.to_numeric(raw_df.loc[norm.index, c_lfc], errors="coerce")
        if str(c_lfc).strip().lower() in {"score", "scores"}:
            # Convert z-score fallback cleanly when logfoldchanges was omitted
            lfc_vals = (lfc_vals / 4.0).clip(lower=-10.0, upper=10.0)
        norm["log2fc"] = lfc_vals.fillna(1.0)
    else:
        norm["log2fc"] = 1.5

    if c_padj:
        norm["pval_adj"] = pd.to_numeric(raw_df.loc[norm.index, c_padj], errors="coerce").fillna(0.01)
    else:
        norm["pval_adj"] = 0.001

    if c_pct1:
        norm["pct_in"] = pd.to_numeric(raw_df.loc[norm.index, c_pct1], errors="coerce")
    if c_pct2:
        norm["pct_out"] = pd.to_numeric(raw_df.loc[norm.index, c_pct2], errors="coerce")

    # Keep positive enriched markers; fall back cleanly if user supplied an already-curated table
    pos_mask = norm["log2fc"] >= float(min_log2fc)
    if pos_mask.any():
        norm = norm[pos_mask].copy()
    if c_padj and max_padj is not None:
        sig_mask = norm["pval_adj"] <= float(max_padj)
        if sig_mask.any():
            norm = norm[sig_mask].copy()

    # Deduplicate (cluster, gene) keeping strongest log2fc, then cap top_n per cluster
    norm = norm.sort_values(["cluster", "log2fc", "pval_adj"], ascending=[True, False, True])
    norm = norm.drop_duplicates(subset=["cluster", "gene"], keep="first")
    cap = max(5, min(250, int(top_n_per_cluster)))
    norm = norm.groupby("cluster", sort=False, group_keys=False).head(cap).reset_index(drop=True)

    if norm.empty:
        raise GenularValidationError(
            "No positive markers remained after filtering. Lower `min_log2fc` or `max_padj` and retry."
        )

    input_stats = {
        "n_raw_rows": n_raw_rows,
        "n_filtered_rows": int(len(norm)),
        "min_log2fc": float(min_log2fc),
        "max_padj": float(max_padj),
        "top_n_per_cluster": cap,
        "sdk_language": "python",
    }
    return norm, source_tool, input_stats
