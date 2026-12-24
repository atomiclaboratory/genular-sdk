"""Colorblind-safe (`Okabe-Ito` & `viridis`) publication plotting utilities (`genular.pl`)."""

from __future__ import annotations

from typing import Any

import numpy as np
import pandas as pd

# Okabe-Ito colorblind-safe categorical palette mapped to CSI confidence classes
CONFIDENCE_PALETTE = {
    "A": "#0072B2",  # Confirmatory blue
    "B": "#009E73",  # Calibrated bluish-green
    "C": "#E69F00",  # Provisional orange
    "D": "#7F7F7F",  # Exploratory neutral grey
}


def _require_matplotlib() -> Any:
    try:
        import matplotlib.pyplot as plt

        return plt
    except ImportError as exc:
        raise ImportError(
            "Install matplotlib (`pip install 'genular[sc]'` or `pip install matplotlib`) to use `genular.pl`."
        ) from exc


def markers(
    df: pd.DataFrame,
    *,
    top_n: int = 20,
    label_col: str | None = None,
    score_col: str = "score",
    title: str | None = None,
    ax: Any = None,
) -> Any:
    """Render an evidence-tiered CSI lollipop plot colored by confidence class (`A`–`D`)."""
    plt = _require_matplotlib()
    if df.empty:
        raise ValueError("Cannot plot empty markers DataFrame.")

    sub = df.head(top_n).copy()
    lbl_col = label_col or ("symbol" if "symbol" in sub.columns else "cell_name")
    if lbl_col not in sub.columns:
        lbl_col = sub.columns[0]
    sc_col = score_col if score_col in sub.columns else "associationScore"
    cls_col = "confidenceClass" if "confidenceClass" in sub.columns else "confidence_class"

    sub = sub.iloc[::-1].reset_index(drop=True)
    y = np.arange(len(sub))
    scores = pd.to_numeric(sub[sc_col], errors="coerce").fillna(0.0).values
    classes = sub[cls_col].fillna("D").astype(str).str.upper().tolist() if cls_col in sub.columns else ["B"] * len(sub)
    colors = [CONFIDENCE_PALETTE.get(c, "#0072B2") for c in classes]

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, max(3.5, 0.32 * len(sub))))

    ax.hlines(y=y, xmin=0, xmax=scores, color=colors, alpha=0.65, linewidth=2.0)
    ax.scatter(scores, y, c=colors, s=55, zorder=3)
    ax.set_yticks(y)
    ax.set_yticklabels(sub[lbl_col].astype(str).tolist(), fontsize=9)
    ax.set_xlabel("Cell Significance Index (CSI) Score (0-100)")
    prov = df.attrs.get("genular_provenance", {})
    rel_tag = prov.get("version") or prov.get("release_id") or "CSI"
    ax.set_title(title or f"Genular {rel_tag} Cell Significance Index (CSI) Profile")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    return ax


def organ_safety(
    blueprint: dict[str, Any],
    *,
    title: str | None = None,
    ax: Any = None,
) -> Any:
    """Plot whole-body vital-organ off-tumor expression risk from a Target Search safety audit."""
    plt = _require_matplotlib()
    rows: list[dict[str, Any]] = []

    csi_clean = blueprint.get("csi_clean")
    if isinstance(csi_clean, dict):
        if isinstance(csi_clean.get("organ_safety_map"), dict):
            rows = [v for v in csi_clean["organ_safety_map"].values() if isinstance(v, dict)]
        elif isinstance(csi_clean.get("organs"), list):
            rows = csi_clean["organs"]
    elif isinstance(csi_clean, list):
        rows = csi_clean

    if not rows:
        if isinstance(blueprint.get("organ_safety_map"), dict):
            rows = [v for v in blueprint["organ_safety_map"].values() if isinstance(v, dict)]
        elif isinstance(blueprint.get("organ_safety"), list):
            rows = blueprint["organ_safety"]

    if not rows:
        raise ValueError("No organ safety entries found in blueprint payload.")

    df = pd.DataFrame(rows)
    lbl_col = next((c for c in ("organ_label", "label", "organ", "organ_id", "organ_key") if c in df.columns), df.columns[0])
    if "risk_pct" in df.columns:
        vals = pd.to_numeric(df["risk_pct"], errors="coerce").fillna(0.0).values
    else:
        val_col = next(
            (c for c in ("max_score", "score", "max_csi_score", "risk_score") if c in df.columns),
            None,
        )
        vals = pd.to_numeric(df[val_col], errors="coerce").fillna(0.0).values if val_col else np.zeros(len(df))
        if val_col == "risk_score" and len(vals) > 0 and float(np.nanmax(vals)) <= 1.0:
            vals = vals * 100.0

    if ax is None:
        _, ax = plt.subplots(figsize=(7.0, max(3.0, 0.45 * len(df))))

    y = np.arange(len(df))
    colors = ["#D55E00" if v >= 50 else ("#E69F00" if v >= 25 else "#009E73") for v in vals]
    ax.barh(y, vals, color=colors, alpha=0.88)
    ax.set_yticks(y)
    ax.set_yticklabels(df[lbl_col].astype(str).tolist(), fontsize=9)
    ax.set_xlabel("Peak Vital-Organ Off-Tumor CSI Score")
    gene_lbl = (blueprint.get("resolved") or {}).get("gene") or (blueprint.get("resolved") or {}).get("cell_name") or ""
    ax.set_title(title or f"Genular Vital-Organ Safety Audit {f'({gene_lbl})' if gene_lbl else ''}".strip())
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    return ax


def plasticity_heatmap(
    plasticity_report: dict[str, Any],
    *,
    cmap: str = "viridis",
    ax: Any = None,
) -> Any:
    """Render a cross-context transcriptional plasticity heatmap from `client.cells.plasticity()`."""
    plt = _require_matplotlib()
    hm = plasticity_report.get("heatmap") or {}
    x_labels = hm.get("x_labels") or hm.get("x") or []
    y_labels = hm.get("y") or []
    z = hm.get("z") or []
    if not z or not x_labels or not y_labels:
        raise ValueError("Plasticity report does not contain a populated `heatmap` matrix.")

    mat = np.asarray(z, dtype=float)
    if ax is None:
        _, ax = plt.subplots(figsize=(max(5.5, 1.4 * len(x_labels)), max(4.5, 0.28 * len(y_labels))))

    im = ax.imshow(mat, aspect="auto", cmap=cmap)
    ax.set_xticks(np.arange(len(x_labels)))
    ax.set_xticklabels([str(x) for x in x_labels], rotation=30, ha="right", fontsize=8.5)
    ax.set_yticks(np.arange(len(y_labels)))
    ax.set_yticklabels([str(y) for y in y_labels], fontsize=8.5)
    plt.colorbar(im, ax=ax, label="CSI Score")
    cid = plasticity_report.get("cell_id") or ""
    ax.set_title(f"Cross-Context Transcriptional Plasticity {f'({cid})' if cid else ''}".strip())
    return ax


def disease_comparison(
    df: pd.DataFrame,
    *,
    top_n: int = 20,
    ax: Any = None,
) -> Any:
    """Plot differential CSI marker shifts between two disease/healthy states (`client.diseases.compare()`)."""
    plt = _require_matplotlib()
    if df.empty:
        raise ValueError("Cannot plot empty disease comparison DataFrame.")

    sub = df.head(top_n).iloc[::-1].reset_index(drop=True)
    s1 = pd.to_numeric(sub.get("scoreDisease1", 0), errors="coerce").fillna(0.0).values
    s2 = pd.to_numeric(sub.get("scoreDisease2", 0), errors="coerce").fillna(0.0).values
    delta = s1 - s2
    y = np.arange(len(sub))

    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, max(3.5, 0.32 * len(sub))))

    colors = ["#D55E00" if d >= 0 else "#0072B2" for d in delta]
    ax.barh(y, delta, color=colors, alpha=0.88)
    ax.axvline(0, color="#333333", linewidth=1.0)
    ax.set_yticks(y)
    ax.set_yticklabels(sub["symbol"].astype(str).tolist(), fontsize=9)
    ax.set_xlabel("Signed CSI Score Shift (Disease 1 − Disease 2)")
    ax.set_title("Differential Disease Marker Rewiring (Genular CSI)")
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    return ax


def marker_audit_quadrant(
    audit_df: pd.DataFrame,
    *,
    cluster: str | None = None,
    title: str | None = None,
    ax: Any = None,
) -> Any:
    """Render an Okabe-Ito colorblind-safe 4-quadrant Marker Audit scatter plot (`genular.tl.audit_markers`)."""
    plt = _require_matplotlib()
    sub = audit_df[audit_df["cluster"].astype(str) == str(cluster)] if cluster else audit_df
    if sub.empty:
        raise ValueError("No audited marker rows available to plot.")

    palette = {
        "canonical_replicated": "#009E73",
        "context_shifted_or_novel": "#0072B2",
        "pan_lineage_umbrella": "#CC79A7",
        "technical_or_ambient_artifact": "#D55E00",
        "low_support": "#999999",
    }
    if ax is None:
        _, ax = plt.subplots(figsize=(7.5, 5.2))
    for quad, grp in sub.groupby("quadrant"):
        label = str(grp["quadrant_label"].iloc[0]) if "quadrant_label" in grp.columns else str(quad)
        ax.scatter(
            pd.to_numeric(grp["cohort_log2fc"], errors="coerce"),
            pd.to_numeric(grp["atlas_target_csi_score"], errors="coerce"),
            c=palette.get(str(quad), "#666666"),
            label=label,
            alpha=0.85,
            s=46,
            edgecolors="#ffffff",
            linewidths=0.6,
        )
    ax.axhline(55.0, color="#888888", linestyle=":", linewidth=1.0)
    ax.set_xlabel("Cohort Differential Enrichment (Log2FC)")
    ax.set_ylabel("CSI Atlas Score in Cluster Lineage (0 to 100)")
    ax.set_ylim(-4, 106)
    ax.set_title(title or f"Genular Cluster Marker Audit {f'({cluster})' if cluster else ''}".strip())
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(alpha=0.25)
    return ax


def cohort_csi_shift(
    shift_df: pd.DataFrame,
    *,
    cluster: str | None = None,
    title: str | None = None,
    ax: Any = None,
) -> Any:
    """Render a Cohort Provisional CSI vs. Atlas Consensus CSI diagonal ΔCSI shift plot."""
    plt = _require_matplotlib()
    sub = shift_df[shift_df["cluster"].astype(str) == str(cluster)] if cluster else shift_df
    sub = sub.dropna(subset=["atlas_csi_score", "local_csi_score"])
    if sub.empty:
        raise ValueError("No cohort-vs-atlas comparison rows available to plot.")

    palette = {
        "conserved_core_identity": "#009E73",
        "cohort_induced_gain": "#0072B2",
        "loss_of_canonical_identity": "#E69F00",
        "suspected_ambient_artifact": "#D55E00",
        "neutral_or_low_shift": "#999999",
    }
    if ax is None:
        _, ax = plt.subplots(figsize=(7.2, 5.8))
    ax.plot([0, 100], [0, 100], "--", color="#777777", linewidth=1.0)
    ax.plot([0, 80], [20, 100], ":", color="#bbbbbb", linewidth=0.9)
    ax.plot([20, 100], [0, 80], ":", color="#bbbbbb", linewidth=0.9)
    for cls, grp in sub.groupby("shift_class"):
        label = str(grp["shift_label"].iloc[0]) if "shift_label" in grp.columns else str(cls)
        ax.scatter(
            pd.to_numeric(grp["atlas_csi_score"], errors="coerce"),
            pd.to_numeric(grp["local_csi_score"], errors="coerce"),
            c=palette.get(str(cls), "#888888"),
            label=label,
            alpha=0.85,
            s=42,
            edgecolors="#ffffff",
            linewidths=0.5,
        )
    ax.set_xlabel("Global CSI Reference Consensus Score (0 to 100)")
    ax.set_ylabel("Local Donor-Aware Provisional CSI Score (0 to 100)")
    ax.set_xlim(-4, 106)
    ax.set_ylim(-4, 106)
    ax.set_title(title or f"Cohort vs. Atlas ΔCSI Shift {f'({cluster})' if cluster else ''}".strip())
    ax.legend(frameon=False, fontsize=8.5)
    ax.grid(alpha=0.25)
    return ax
