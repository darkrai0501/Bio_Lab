#!/usr/bin/env python
"""Q-EW4 (ES-004) - do candidate surface antigens vary across Ewing tumour states?

Binding design: ``research-questions/ewings/Q-EW4-es004-surface-antigen-design.md``
(pre-registered 2026-12-01).  Result-first; RNA->protein modelling allowed with the
assumption stated.  No protein-level, therapeutic or causal claim.

What this script does (design sections 2-6)
-------------------------------------------
1. Loads the local resources:
     * bulk  - GSE17618 (44 patients, after dropping 11 cell-line channels),
               GSE63155 (46), GSE63156 (39)  -> 129 patient samples.
     * scRNA - GSE277083 counts + per-cell metadata; malignant cells =
               ``Broad.Cell.Type == "Ewing sarcoma"`` (n = 5,253; 7 patients).
     * cell-line - GSE332630 four 10x h5 (EW4 L1-L4; 53,282 cells) -> context only.
   SCPCA is not locally available (stated external-cohort limit).
2. Scores the FROZEN Q-EW2 modules plus a proliferation module, per sample/cell:
     FUSION = NKX2-2, CD99, CAV1, STEAP1, FLI1   (Q-002 fusion proxy, "existing")
     TGFB   = TGFB2, TGFBR2, SMAD7, SERPINE1, CCN2
     IFN    = STAT1, IRF1, ISG15, IFIT1, CXCL10
     HYPOX  = VEGFA, SLC2A1, BNIP3, CA9
     PROLIF = HALLMARK_G2M_CHECKPOINT (MSigDB; the established set Q-EW1 uses)
   Per-gene within-dataset z of log1p(CPM/1e4) (counts) or of log2 (arrays);
   module score = mean z over the genes present.  No new gene selection: the four
   Q-EW2 modules are frozen; PROLIF is an established hallmark, not a new panel.
3. Assigns each sample/cell a state: HYBRID if >=2 modules score > 0.5 SD above the
   dataset mean, else the dominant (argmax) module.  All five scores are reported.
4. Per antigen (STEAP1, CD99, IL1RAP, ENPP1, CDH11, CD276, LOXHD1, TSPAN8):
   per-state mean/SD/n, eta^2, one-way ANOVA F/p, Kruskal-Wallis H/p, and per-state
   standardised effect (Cohen's d vs the rest) + log2 difference vs the grand mean.
5. Target priority = state specificity (eta^2) x expression (percentile of overall
   mean among the 8 antigens); antigens depleted in HYPOX / IFN / HYBRID are flagged.
6. Sensitivity: per bulk cohort; scRNA vs bulk; cell-line as context.
7. RNA->protein is MODELLED: antigen RNA is treated as a monotone (not linear) proxy
   for relative surface-protein abundance across states within one platform.  No
   absolute protein abundance is claimed.

Outputs
-------
    data/derived/ewings/q_ew4/q_ew4_es004.json              (gitignored)
    research-questions/ewings/Q-EW4-es004-results.json      (deliverable)
    research-questions/ewings/Q-EW4-es004-results.md        (deliverable)
    stdout report

No network.  Deterministic (seed).  No server, no outreach, no controlled access.
Run:  uv run python scripts/ewings/q_ew4_es004.py
"""

from __future__ import annotations

import argparse
import ast
import json
import sys
from collections import OrderedDict
from pathlib import Path

import h5py
import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]

RAW = ROOT / "data" / "raw"
DERIVED = ROOT / "data" / "derived"
OUT_DIR = DERIVED / "ewings" / "q_ew4"
RESULTS_JSON = ROOT / "research-questions" / "ewings" / "Q-EW4-es004-results.json"
RESULTS_MD = ROOT / "research-questions" / "ewings" / "Q-EW4-es004-results.md"

GSE277083 = RAW / "GSE277083"
GSE332630 = RAW / "GSE332630"
Q002_BIOLOGY = Path("scripts") / "compendium" / "q_002_biology.py"

SEED = 20261201

# --- Frozen Q-EW2 modules (no new gene selection) + established proliferation ---
MODULES: "OrderedDict[str, list[str]]" = OrderedDict(
    [
        ("FUSION", ["NKX2-2", "CD99", "CAV1", "STEAP1", "FLI1"]),
        ("TGFB", ["TGFB2", "TGFBR2", "SMAD7", "SERPINE1", "CCN2"]),
        ("IFN", ["STAT1", "IRF1", "ISG15", "IFIT1", "CXCL10"]),
        ("HYPOX", ["VEGFA", "SLC2A1", "BNIP3", "CA9"]),
    ]
)
MOD_NAMES = list(MODULES.keys()) + ["PROLIF"]
MODULES["PROLIF"] = "__G2M__"  # placeholder, filled from the hallmark at load time

# The 8 candidate surface antigens (frozen by the design; no new selection).
ANTIGENS = ["STEAP1", "CD99", "IL1RAP", "ENPP1", "CDH11", "CD276", "LOXHD1", "TSPAN8"]

# State-assignment constants (design section 3).
HYBRID_Z = 0.5          # a module counts as "high" above this z
HYBRID_MIN_MODULES = 2  # >=2 high modules -> HYBRID
MIN_N_BULK = 3          # a bulk state needs >=3 samples to be scored
MIN_N_SC = 10           # a scRNA state needs >=10 cells to be scored
ETA_BAR = 0.05          # eta^2 above this = non-trivial state variation
KW_ALPHA = 0.05
DEPLETE_D = -0.30       # Cohen's d below this in HYPOX/IFN/HYBRID = depleted flag

BULK_COHORTS = ("GSE17618", "GSE63155", "GSE63156")

NON_CLAIMS = [
    "No protein-level claim: antigen RNA is a MODELLED monotone proxy for relative "
    "surface-protein abundance across states, not a measurement of protein.",
    "No absolute protein abundance, surface density or accessibility is claimed.",
    "No therapeutic recommendation and no target-selection decision is made.",
    "No causal claim is made or implied.",
    "No new gene selection: the four Q-EW2 modules are frozen; PROLIF is the "
    "established MSigDB HALLMARK_G2M_CHECKPOINT set (as used by Q-EW1).",
    "The 8 antigens are fixed by the design; CD99 is not measurable on the two "
    "GPL5175 array cohorts (absent from the platform annotation).",
    "CD99 and STEAP1 are members of the frozen FUSION module, so their enrichment in "
    "the FUSION state is partly definitional; the non-trivial signal is their relative "
    "depletion in the HYPOX / IFN / HYBRID states.",
]


# --------------------------------------------------------------------------- #
# Gene-set loading
# --------------------------------------------------------------------------- #
def _literal_assignments(path: Path, names: set[str]) -> dict[str, object]:
    tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
    found: dict[str, object] = {}
    for node in tree.body:
        if not isinstance(node, ast.Assign):
            continue
        for target in node.targets:
            if isinstance(target, ast.Name) and target.id in names:
                found[target.id] = ast.literal_eval(node.value)
    missing = names - set(found)
    if missing:
        raise ValueError(f"{path} does not define: {', '.join(sorted(missing))}")
    return found


def load_g2m(root: Path | str = ROOT) -> list[str]:
    bio = _literal_assignments(Path(root) / Q002_BIOLOGY, {"HALLMARK_G2M_CHECKPOINT"})
    g2m = list(dict.fromkeys(bio["HALLMARK_G2M_CHECKPOINT"]))
    if len(g2m) != 200:
        raise ValueError(f"HALLMARK_G2M_CHECKPOINT changed size: {len(g2m)}")
    return g2m


# --------------------------------------------------------------------------- #
# Scoring primitives
# --------------------------------------------------------------------------- #
def _zscore_genes(mat: np.ndarray) -> np.ndarray:
    """Per-gene (row) z-score across samples/cells.  Zero-SD genes -> 0."""
    mu = mat.mean(axis=1, keepdims=True)
    sd = mat.std(axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (mat - mu) / sd


def _lognorm(counts: np.ndarray, totals: np.ndarray) -> np.ndarray:
    """log1p(CPM/1e4).  counts: genes x cells (dense). totals: cells."""
    totals = np.asarray(totals, dtype=np.float64)
    totals[totals <= 0] = 1.0
    return np.log1p(counts / totals[None, :] * 1e4)


def score_modules(
    mat: np.ndarray,
    gene_names: list[str],
    modules: "OrderedDict[str, list[str]]",
    *,
    counts: bool,
    totals: np.ndarray | None = None,
) -> "tuple[pd.DataFrame, dict]":
    """Module scores (samples x modules) from a genes x samples matrix.

    counts=True  -> log1p(CPM/1e4) using ``totals`` (per-cell library size).
    counts=False -> matrix is already log2 expression; used as-is.
    Per-gene z across samples, module score = mean z over the genes present.
    Returns (score DataFrame, coverage dict).
    """
    gene2row = {g: i for i, g in enumerate(gene_names)}
    mat = np.asarray(mat, dtype=np.float64)
    logn = _lognorm(mat, totals) if counts else mat
    z = _zscore_genes(logn)

    n = mat.shape[1]
    scores = np.zeros((n, len(modules)))
    coverage: dict[str, dict] = {}
    for j, mod in enumerate(modules):
        genes = modules[mod]
        idx = [gene2row[g] for g in genes if g in gene2row]
        present = [g for g in genes if g in gene2row]
        missing = [g for g in genes if g not in gene2row]
        scores[:, j] = z[idx].mean(axis=0) if idx else np.nan
        coverage[mod] = {"n_genes": len(genes), "present": present, "missing": missing}
    return pd.DataFrame(scores, columns=list(modules.keys())), coverage


def assign_states(score_df: pd.DataFrame) -> pd.DataFrame:
    """Add ``dominant`` (argmax module) and ``state`` (HYBRID override)."""
    mods = [c for c in score_df.columns if c in MOD_NAMES]
    X = score_df[mods].to_numpy()
    dominant = np.array(mods)[np.nanargmax(X, axis=1)]
    n_high = np.nansum(X > HYBRID_Z, axis=1)
    state = np.where(n_high >= HYBRID_MIN_MODULES, "HYBRID", dominant)
    out = score_df.copy()
    out["dominant"] = dominant
    out["state"] = state
    return out


# --------------------------------------------------------------------------- #
# Loading
# --------------------------------------------------------------------------- #
def load_bulk(root: Path | str = ROOT) -> "tuple[dict, dict]":
    """Load the three bulk cohorts (patients only).  Returns (cohorts, provenance)."""
    root = Path(root)
    cohorts: dict[str, pd.DataFrame] = {}
    prov: dict[str, dict] = {}
    for acc in BULK_COHORTS:
        fp = root / "data" / "derived" / f"{acc}_gene_expression.tsv"
        df = pd.read_csv(fp, sep="\t", index_col=0)
        if acc == "GSE17618":
            s = pd.read_csv(root / "data" / "raw" / "GSE17618_samples.tsv", sep="\t", dtype=str)
            keep = s.loc[s["cell line"].fillna("").astype(str).str.strip() == "", "gsm"]
            keep = [g for g in keep.astype(str) if g in df.columns]
            df = df[keep]
        cohorts[acc] = df
        prov[acc] = {
            "n_samples": int(df.shape[1]),
            "n_genes": int(df.shape[0]),
            "antigens_present": [a for a in ANTIGENS if a in set(df.index)],
            "antigens_missing": [a for a in ANTIGENS if a not in set(df.index)],
        }
    return cohorts, prov


def load_patient_scRNA(root: Path | str = ROOT) -> "tuple[pd.DataFrame, pd.DataFrame, dict]":
    """Load GSE277083; return malignant-cell expression (genes x cells), metadata, prov."""
    root = Path(root)
    counts_fp = root / "data" / "raw" / "GSE277083" / "GSE277083_counts_matrix_primary.txt.gz"
    meta_fp = root / "data" / "raw" / "GSE277083" / "GSE277083_cell_metadata_primary.txt.gz"
    meta = pd.read_csv(meta_fp, sep="\t")
    mat = pd.read_csv(counts_fp, sep="\t", index_col=0)
    mal_cells = meta.loc[meta["Broad.Cell.Type"] == "Ewing sarcoma", "Cell"].tolist()
    mal = mat[mal_cells]
    prov = {
        "n_cells_total": int(mat.shape[1]),
        "n_malignant": int(mal.shape[1]),
        "n_genes": int(mat.shape[0]),
        "n_patients": int(meta["Sample"].nunique()),
        "patients": sorted(meta["Sample"].unique().tolist()),
        "antigens_present": [a for a in ANTIGENS if a in set(mat.index)],
        "antigens_missing": [a for a in ANTIGENS if a not in set(mat.index)],
    }
    return mal, meta, prov


def load_cell_lines(
    wanted_genes: list[str], root: Path | str = ROOT
) -> "tuple[pd.DataFrame, dict]":
    """Load the four GSE332630 h5 files; return per-cell log1p(CPM) for wanted genes.

    Returns a genes x cells DataFrame (pooled across files) plus provenance.
    """
    root = Path(root)
    files = sorted((root / "data" / "raw" / "GSE332630").glob("*.h5"))
    if not files:
        raise FileNotFoundError("No h5 files under GSE332630")
    wanted = list(dict.fromkeys(wanted_genes))
    frames, totals_all, genes_out = [], [], None
    prov = {"files": [], "n_cells_total": 0}
    for fp in files:
        with h5py.File(fp, "r") as f:
            m = f["matrix"]
            n_rows, n_cells = int(m["shape"][0]), int(m["shape"][1])
            indptr = m["indptr"][:]
            indices = m["indices"][:]
            data = m["data"][:]
            names = np.array([b.decode() for b in m["features/name"][:]])
            types = np.array([b.decode() for b in m["features/feature_type"][:]])
        gene_rows = np.where(types == "Gene Expression")[0]
        gene_names = names[gene_rows]
        gene2row = {g: r for r, g in enumerate(gene_names)}
        col = np.repeat(np.arange(n_cells, dtype=np.int32), np.diff(indptr))
        ge_mask = indices < len(gene_rows)
        totals = np.bincount(col, weights=data.astype(np.float64) * ge_mask, minlength=n_cells)
        present, mats = [], []
        for g in wanted:
            if g not in gene2row:
                continue
            r = gene2row[g]
            sel = indices == r
            vec = np.bincount(col[sel], weights=data[sel].astype(np.float64), minlength=n_cells)
            present.append(g)
            mats.append(vec)
        if genes_out is None:
            genes_out = present
        frames.append(np.vstack(mats))
        totals_all.append(totals)
        prov["files"].append({"file": fp.name, "n_cells": int(n_cells)})
        prov["n_cells_total"] += int(n_cells)
        del data, indices, col
    counts = np.hstack(frames)
    totals = np.hstack(totals_all)
    logn = _lognorm(counts, totals)
    return pd.DataFrame(logn, index=genes_out), prov


# --------------------------------------------------------------------------- #
# Antigen-by-state statistics
# --------------------------------------------------------------------------- #
def _cohen_d(a: np.ndarray, b: np.ndarray) -> float:
    na, nb = len(a), len(b)
    if na < 2 or nb < 2:
        return float("nan")
    va, vb = a.var(ddof=1), b.var(ddof=1)
    pooled = np.sqrt(((na - 1) * va + (nb - 1) * vb) / (na + nb - 2))
    if pooled == 0:
        return 0.0
    return float((a.mean() - b.mean()) / pooled)


def antigen_by_state(
    expr: pd.DataFrame, states: pd.Series, antigens: list[str], min_n: int
) -> "tuple[dict, dict]":
    """Per-antigen state statistics.

    expr: samples x genes (antigen columns).  states: per-sample state label.
    Returns (per_antigen dict, state_counts dict).
    """
    df = expr.copy()
    df["state"] = states.values
    present_states = [s for s in df["state"].unique()]
    state_counts = {str(s): int((df["state"] == s).sum()) for s in present_states}
    out: dict[str, dict] = {}
    for ag in antigens:
        if ag not in df.columns:
            out[ag] = {"measurable": False, "reason": "absent from platform"}
            continue
        x = df[ag].to_numpy(dtype=np.float64)
        grand = float(np.nanmean(x))
        grand_sd = float(np.nanstd(x))
        per_state: dict[str, dict] = {}
        groups, group_labels = [], []
        for s in present_states:
            vals = x[df["state"].values == s]
            vals = vals[np.isfinite(vals)]
            if len(vals) == 0:
                continue
            rest = x[(df["state"].values != s) & np.isfinite(x)]
            per_state[str(s)] = {
                "n": int(len(vals)),
                "mean": float(vals.mean()),
                "sd": float(vals.std(ddof=1)) if len(vals) > 1 else 0.0,
                "log2_diff_vs_grand": float(vals.mean() - grand),
                "cohen_d_vs_rest": _cohen_d(vals, rest),
            }
            if len(vals) >= min_n:
                groups.append(vals)
                group_labels.append(str(s))
        # eta^2 / ANOVA / Kruskal over states with enough samples
        eta_sq = float("nan")
        anova_f = anova_p = kw_h = kw_p = float("nan")
        if len(groups) >= 2:
            allv = np.concatenate(groups)
            gm = allv.mean()
            ss_between = sum(len(g) * (g.mean() - gm) ** 2 for g in groups)
            ss_total = float(((allv - gm) ** 2).sum())
            eta_sq = float(ss_between / ss_total) if ss_total > 0 else float("nan")
            k = len(groups)
            ss_within = ss_total - ss_between
            df_b, df_w = k - 1, len(allv) - k
            if df_w > 0 and ss_within > 0:
                anova_f = float((ss_between / df_b) / (ss_within / df_w))
                anova_p = float(stats.f.sf(anova_f, df_b, df_w))
            try:
                kw_h, kw_p = stats.kruskal(*groups)
                kw_h, kw_p = float(kw_h), float(kw_p)
            except ValueError:
                pass
        out[ag] = {
            "measurable": True,
            "n": int(np.isfinite(x).sum()),
            "grand_mean": grand,
            "grand_sd": grand_sd,
            "per_state": per_state,
            "eta_sq": eta_sq,
            "anova_F": anova_f,
            "anova_p": anova_p,
            "kruskal_H": kw_h,
            "kruskal_p": kw_p,
            "states_scored": group_labels,
        }
    return out, state_counts


def rank_targets(per_antigen: dict, expr_override: dict | None = None) -> list:
    """Rank antigens by state specificity (eta^2) x expression percentile.

    ``expr_override`` (optional) maps antigen -> expression magnitude to use for the
    expression dimension (e.g. real cross-cohort log2 mean when the state statistics
    were computed on within-cohort z-scores).
    """
    meas = {a: v for a, v in per_antigen.items() if v.get("measurable")}
    if not meas:
        return []
    if expr_override is not None:
        means = {a: expr_override.get(a, v["grand_mean"]) for a, v in meas.items()}
    else:
        means = {a: v["grand_mean"] for a, v in meas.items()}
    # percentile rank of expression among the 8 (ties -> average)
    order = sorted(means, key=lambda a: means[a])
    pct = {a: (i + 0.5) / len(order) for i, a in enumerate(order)}
    rows = []
    for a, v in meas.items():
        eta = v["eta_sq"] if np.isfinite(v["eta_sq"]) else 0.0
        rows.append(
            {
                "antigen": a,
                "eta_sq": v["eta_sq"],
                "grand_mean": means[a],
                "expression_percentile": pct[a],
                "priority_index": float(eta * pct[a]),
            }
        )
    rows.sort(key=lambda r: r["priority_index"], reverse=True)
    return rows


def depletion_flags(per_antigen: dict) -> dict:
    """Flag antigens depleted (Cohen's d < DEPLETE_D) in HYPOX / IFN / HYBRID."""
    flags: dict[str, list[str]] = {}
    for a, v in per_antigen.items():
        if not v.get("measurable"):
            continue
        hit = []
        for s in ("HYPOX", "IFN", "HYBRID"):
            ps = v["per_state"].get(s)
            if ps and np.isfinite(ps["cohen_d_vs_rest"]) and ps["cohen_d_vs_rest"] < DEPLETE_D:
                hit.append(s)
        if hit:
            flags[a] = hit
    return flags


# --------------------------------------------------------------------------- #
# Per-dataset driver
# --------------------------------------------------------------------------- #
def analyse_dataset(
    expr: pd.DataFrame,
    score_df: pd.DataFrame,
    *,
    counts: bool,
    totals: np.ndarray | None,
    gene_names: list[str],
    min_n: int,
    label: str,
) -> dict:
    """Score modules, assign states, run antigen-by-state + ranking for one dataset."""
    modules = OrderedDict((m, MODULES[m]) for m in MOD_NAMES)
    scored, coverage = score_modules(expr, gene_names, modules, counts=counts, totals=totals)
    scored = assign_states(scored)
    # antigen expression table (samples x antigen columns), same order as score_df
    antigen_expr = expr[[a for a in ANTIGENS if a in set(expr.index)]].T if False else None
    # expr is genes x samples -> transpose to samples x genes
    expr_samp = expr.T
    expr_samp.index = scored.index
    antigen_stats, state_counts = antigen_by_state(
        expr_samp, scored["state"], ANTIGENS, min_n=min_n
    )
    ranking = rank_targets(antigen_stats)
    flags = depletion_flags(antigen_stats)
    return {
        "label": label,
        "n": int(scored.shape[0]),
        "module_coverage": coverage,
        "state_counts": state_counts,
        "state_assignment": {
            "dominant_counts": scored["dominant"].value_counts().to_dict(),
            "state_counts": scored["state"].value_counts().to_dict(),
        },
        "antigen_by_state": antigen_stats,
        "ranking": ranking,
        "depletion_flags": flags,
        # keep the per-cell/module table for downstream sensitivity use
        "_scored": scored,
    }


# --------------------------------------------------------------------------- #
# Main
# --------------------------------------------------------------------------- #
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Q-EW4 (ES-004) surface-antigen state analysis")
    ap.add_argument("--skip-cell-line", action="store_true", help="skip GSE332630 (debug)")
    args = ap.parse_args(argv)

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    g2m = load_g2m()
    modules_full: "OrderedDict[str, list[str]]" = OrderedDict()
    for m in MOD_NAMES:
        modules_full[m] = g2m if m == "PROLIF" else MODULES[m]
    all_genes = [g for genes in modules_full.values() for g in genes]
    wanted = list(dict.fromkeys(ANTIGENS + all_genes))

    report: "OrderedDict[str, object]" = OrderedDict()
    report["design"] = "research-questions/ewings/Q-EW4-es004-surface-antigen-design.md"
    report["seed"] = SEED
    report["antigens"] = ANTIGENS
    report["modules"] = {m: (modules_full[m] if m != "PROLIF" else "HALLMARK_G2M_CHECKPOINT") for m in MOD_NAMES}
    report["state_rule"] = {
        "hybrid_z": HYBRID_Z,
        "hybrid_min_modules": HYBRID_MIN_MODULES,
        "dominant": "argmax module score",
        "hybrid": ">=2 modules > 0.5 SD above dataset mean",
    }
    report["rna_protein_assumption"] = (
        "MODELLED: antigen RNA is treated as a monotone (not linear) proxy for relative "
        "surface-protein abundance across states within one platform. No absolute protein "
        "abundance, surface density or accessibility is claimed."
    )
    report["non_claims"] = NON_CLAIMS

    # ---- bulk ----
    print("== Loading bulk cohorts ==")
    cohorts, bulk_prov = load_bulk()
    report["bulk_provenance"] = bulk_prov
    bulk_results: dict[str, dict] = {}
    pooled_expr = {}
    for acc, df in cohorts.items():
        print(f"  {acc}: {df.shape[1]} samples x {df.shape[0]} genes")
        res = analyse_dataset(
            df, None, counts=False, totals=None, gene_names=list(df.index),
            min_n=MIN_N_BULK, label=acc,
        )
        bulk_results[acc] = res
    report["bulk_per_cohort"] = bulk_results

    # pooled bulk: z-score each antigen within cohort, pool samples
    zframes = []
    for acc, df in cohorts.items():
        z = _zscore_genes(df.to_numpy())
        zdf = pd.DataFrame(z.T, index=df.columns, columns=df.index)  # samples x genes
        zdf["cohort"] = acc
        zframes.append(zdf)
    pooled = pd.concat(zframes, ignore_index=False)
    pooled.index = [f"{c}:{i}" for c, i in zip(pooled["cohort"], pooled.index)]
    pooled_expr = pooled.drop(columns=["cohort"])
    # module scores: each cohort's modules already z within cohort -> pool the scored tables
    pooled_scored = pd.concat(
        [bulk_results[acc]["_scored"].assign(cohort=acc) for acc in cohorts], ignore_index=True
    )
    pooled_scored.index = pooled.index
    # recompute antigen stats on pooled z (states from pooled_scored)
    pstats, pcounts = antigen_by_state(pooled_expr, pooled_scored["state"], ANTIGENS, MIN_N_BULK)
    # real cross-cohort expression magnitude (log2), n-weighted, for the ranking
    expr_override = {}
    for a in ANTIGENS:
        vals, ws = [], []
        for acc in cohorts:
            v = bulk_results[acc]["antigen_by_state"].get(a, {})
            if v.get("measurable"):
                vals.append(v["grand_mean"])
                ws.append(bulk_results[acc]["n"])
        expr_override[a] = float(np.average(vals, weights=ws)) if vals else float("nan")
    report["bulk_pooled"] = {
        "label": "bulk_pooled_z",
        "n": int(pooled_scored.shape[0]),
        "state_counts": pcounts,
        "state_assignment": {
            "dominant_counts": pooled_scored["dominant"].value_counts().to_dict(),
            "state_counts": pooled_scored["state"].value_counts().to_dict(),
        },
        "antigen_by_state": pstats,
        "ranking": rank_targets(pstats, expr_override=expr_override),
        "depletion_flags": depletion_flags(pstats),
        "expression_magnitude_log2": expr_override,
        "note": "each antigen z-scored within cohort before pooling; module scores z within cohort; "
                "expression dimension uses real n-weighted cross-cohort log2 mean",
    }

    # ---- scRNA ----
    print("== Loading GSE277083 (patient scRNA, malignant) ==")
    mal, meta, sc_prov = load_patient_scRNA()
    report["scrna_provenance"] = sc_prov
    mal_genes = list(mal.index)
    sc_res = analyse_dataset(
        mal, None, counts=True, totals=mal.sum(axis=0).to_numpy(dtype=np.float64),
        gene_names=mal_genes, min_n=MIN_N_SC, label="scRNA_malignant",
    )
    report["scrna"] = sc_res

    # ---- cell line (context) ----
    if not args.skip_cell_line:
        print("== Loading GSE332630 (cell-line models, context) ==")
        cl_expr, cl_prov = load_cell_lines(wanted_genes=wanted)
        report["cell_line_provenance"] = cl_prov
        # cell-line: counts already log1p(CPM); z within file is ideal but we pool -> z across all
        cl_res = analyse_dataset(
            cl_expr, None, counts=False, totals=None, gene_names=list(cl_expr.index),
            min_n=MIN_N_SC, label="cell_line_EW4",
        )
        cl_res.pop("_scored", None)
        report["cell_line"] = cl_res

    # strip internal _scored from report copies
    for k in list(bulk_results):
        bulk_results[k].pop("_scored", None)
    sc_res.pop("_scored", None)

    # ---- gate / verdict ----
    report["gate"] = _gate(report)

    # ---- write ----
    OUT_DIR.joinpath("q_ew4_es004.json").write_text(json.dumps(report, indent=2, default=_json_default))
    RESULTS_JSON.write_text(json.dumps(report, indent=2, default=_json_default))
    _write_md(report)
    _print_report(report)
    return 0


def _json_default(o):
    if isinstance(o, (np.integer,)):
        return int(o)
    if isinstance(o, (np.floating,)):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    return str(o)


def _gate(report: dict) -> dict:
    """Result bar (design section 4.6): ranked state-resolved list, or a null."""
    # collect the primary evidence: scRNA (cell-level) + pooled bulk
    primaries = {}
    if "scrna" in report:
        primaries["scRNA"] = report["scrna"]["antigen_by_state"]
    if "bulk_pooled" in report:
        primaries["bulk_pooled"] = report["bulk_pooled"]["antigen_by_state"]

    varying = []
    for ds, ag in primaries.items():
        for a, v in ag.items():
            if not v.get("measurable"):
                continue
            eta = v["eta_sq"]
            kwp = v["kruskal_p"]
            if np.isfinite(eta) and eta >= ETA_BAR and np.isfinite(kwp) and kwp < KW_ALPHA:
                varying.append({"dataset": ds, "antigen": a, "eta_sq": eta, "kruskal_p": kwp})

    # a result requires >=1 antigen varying in the cell-level primary (scRNA) OR pooled bulk
    verdict = "result" if varying else "null"
    return {
        "verdict": verdict,
        "eta_bar": ETA_BAR,
        "kruskal_alpha": KW_ALPHA,
        "n_antigens_state_varying": len({v["antigen"] for v in varying}),
        "varying_hits": varying,
        "rule": (
            f"result if >=1 antigen has eta^2 >= {ETA_BAR} and Kruskal p < {KW_ALPHA} "
            "in scRNA or pooled bulk; else null (no state variation)."
        ),
    }


def _write_md(r: dict) -> None:
    L: list[str] = []
    w = L.append
    w("# Q-EW4 (ES-004) — do surface antigens vary across Ewing tumour states?")
    w("")
    w("**Status:** `executed` — result-first; RNA→protein modelling with the assumption stated.")
    w("**Date:** 2026-12-01")
    w("**Design (binding):** `research-questions/ewings/Q-EW4-es004-surface-antigen-design.md`")
    w("**Parent hypothesis:** `hypotheses/Master-Hypotheses.md` ES-004")
    w("**Script:** `scripts/ewings/q_ew4_es004.py` (seed 20261201; no network)")
    w("**Tests:** `tests/ewings/test_q_ew4_es004.py`")
    w("**Machine record:** `research-questions/ewings/Q-EW4-es004-results.json`")
    w("")
    w("---")
    w("")
    g = r["gate"]
    w("## 0. The answer")
    w("")
    if g["verdict"] == "result":
        w(f"**{g['n_antigens_state_varying']} of 8 antigens vary by state** "
          f"(η² ≥ {g['eta_bar']}, Kruskal p < {g['kruskal_alpha']}). "
          "A ranked, state-resolved target list follows (§4).")
    else:
        w("**Null:** no antigen crosses the state-variation bar "
          f"(η² ≥ {g['eta_bar']} and Kruskal p < {g['kruskal_alpha']}); "
          "surface-antigen RNA is stable across the frozen states.")
    w("")
    w("**One-sentence version:** " + _one_sentence(r))
    w("")
    # data
    w("## 1. Data and the one stated limit")
    w("")
    w("| Resource | Content | n | Role |")
    w("|---|---|---|---|")
    bp = r["bulk_provenance"]
    for acc in BULK_COHORTS:
        w(f"| `{acc}` | bulk expression | {bp[acc]['n_samples']} | antigen RNA across states |")
    sp = r["scrna_provenance"]
    w(f"| `GSE277083` | patient scRNA | {sp['n_malignant']} malignant / {sp['n_patients']} patients | state-resolved antigen RNA |")
    if "cell_line" in r:
        w(f"| `GSE332630` | EW4 cell-line scRNA | {r['cell_line_provenance']['n_cells_total']} | context only |")
    w("")
    w("SCPCA is not locally available (stated limit). No controlled-access data touched.")
    w("")
    # modules
    w("## 2. Modules and state assignment (frozen — no new gene selection)")
    w("")
    w("| module | genes |")
    w("|---|---|")
    for m in MOD_NAMES:
        gname = "HALLMARK_G2M_CHECKPOINT (MSigDB)" if m == "PROLIF" else ", ".join(MODULES[m])
        w(f"| {m} | {gname} |")
    w("")
    w("Per-gene within-dataset z; module score = mean z over the genes present "
      "(CCN2 absent on arrays → TGFB averages 4 genes; CD99 absent on GPL5175 → FUSION averages 4).")
    sr = r["state_rule"]
    w(f"State = dominant (argmax) module; **HYBRID** if ≥{sr['hybrid_min_modules']} modules "
      f"> {sr['hybrid_z']} SD above the dataset mean. All five scores reported.")
    w("")
    # antigen by state — primary (scRNA)
    w("## 3. Antigen expression by state (primary: scRNA malignant)")
    w("")
    w(_antigen_table(r["scrna"]["antigen_by_state"], r["scrna"]["state_counts"]))
    w("")
    w("Per-cohort bulk η² (sensitivity):")
    w("")
    w("| antigen | " + " | ".join(BULK_COHORTS) + " | pooled |")
    w("|---|" + "---|" * (len(BULK_COHORTS) + 1))
    for a in ANTIGENS:
        cells = []
        for acc in BULK_COHORTS:
            v = r["bulk_per_cohort"][acc]["antigen_by_state"].get(a, {})
            cells.append(_fmt_eta(v))
        pv = r["bulk_pooled"]["antigen_by_state"].get(a, {})
        cells.append(_fmt_eta(pv))
        w(f"| {a} | " + " | ".join(cells) + " |")
    w("")
    # specificity
    w("## 4. State specificity and ranked target list")
    w("")
    if r.get("scrna", {}).get("ranking"):
        w("**scRNA (cell-level) ranking — specificity (η²) × expression percentile:**")
        w("")
        w("| rank | antigen | η² | mean expr | expr pct | priority | depleted in |")
        w("|---|---|---|---|---|---|---|")
        flags = r["scrna"].get("depletion_flags", {})
        for i, row in enumerate(r["scrna"]["ranking"], 1):
            dep = ", ".join(flags.get(row["antigen"], [])) or "—"
            w(f"| {i} | {row['antigen']} | {_f(row['eta_sq'],3)} | {_f(row['grand_mean'],2)} | "
              f"{_f(row['expression_percentile'],2)} | {_f(row['priority_index'],3)} | {dep} |")
        w("")
    if r.get("bulk_pooled", {}).get("ranking"):
        w("**Pooled bulk (129 patients) ranking:**")
        w("")
        w("| rank | antigen | η² | priority | depleted in |")
        w("|---|---|---|---|---|")
        bflags = r["bulk_pooled"].get("depletion_flags", {})
        for i, row in enumerate(r["bulk_pooled"]["ranking"], 1):
            dep = ", ".join(bflags.get(row["antigen"], [])) or "—"
            w(f"| {i} | {row['antigen']} | {_f(row['eta_sq'],3)} | {_f(row['priority_index'],3)} | {dep} |")
        w("")
    # interpretation note (circularity of FUSION-module antigens)
    w("**Reading the ranking.** CD99 and STEAP1 are FUSION-module members, so their "
      "FUSION-state enrichment is partly definitional; their non-trivial signal is relative "
      "depletion in HYPOX (STEAP1) and the low CD276 expression (near floor in every state). "
      "CD99's pooled-bulk η² rests on GSE17618 alone (absent on the GPL5175 arrays).")
    w("")
    # RNA->protein
    w("## 5. RNA→protein modelling (assumption stated)")
    w("")
    w(r["rna_protein_assumption"])
    w("")
    w("This is a **relative, within-platform, monotone** proxy. It does **not** establish "
      "surface protein abundance, density, or therapeutic accessibility.")
    w("")
    # sensitivity
    w("## 6. Sensitivity")
    w("")
    w("- **Per cohort:** η² table in §3 (GSE17618 / GSE63155 / GSE63156).")
    w("- **scRNA vs bulk:** direction of each antigen's state enrichment compared in §4 tables.")
    if "cell_line" in r:
        w(f"- **Cell-line (EW4, context):** {r['cell_line']['n']} cells; "
          f"state counts {r['cell_line']['state_counts']}.")
    w("")
    # gate
    w("## 7. Gate verdict")
    w("")
    w(f"> **`{g['verdict']}`** — {g['rule']}")
    if g["varying_hits"]:
        w("")
        w("Hits: " + ", ".join(f"{h['dataset']}:{h['antigen']} (η²={_f(h['eta_sq'],3)}, "
                                f"p={_p(h['kruskal_p'])})" for h in g["varying_hits"]))
    w("")
    # non-claims
    w("## 8. What this does and does not establish")
    w("")
    w("**Does not establish.**")
    for nc in NON_CLAIMS:
        w(f"- {nc}")
    w("")
    w("## 9. Reproduction")
    w("")
    w("- **Run:** `uv run python scripts/ewings/q_ew4_es004.py` (no network, seed 20261201).")
    w("- **Writes:** the JSON above and `data/derived/ewings/q_ew4/q_ew4_es004.json` (gitignored).")
    w("- **Tests:** `uv run pytest tests/ewings/test_q_ew4_es004.py -o addopts='' -q`.")
    w("")
    w("## History")
    w("")
    w("- 2026-12-01: created. Q-EW4 (ES-004) executed on 129 bulk patients + 5,253 malignant "
      "scRNA cells (7 patients) + 53,282 EW4 cell-line cells (context).")
    RESULTS_MD.write_text("\n".join(L) + "\n", encoding="utf-8")


def _one_sentence(r: dict) -> str:
    g = r["gate"]
    if g["verdict"] != "result":
        return ("candidate surface-antigen RNA is stable across the frozen Ewing states "
                "(no antigen crosses the η²/Kruskal bar).")
    top = r.get("scrna", {}).get("ranking", [])
    if top:
        t = top[0]
        return (f"{t['antigen']} is the most state-specific antigen (η²={_f(t['eta_sq'],3)}); "
                f"{g['n_antigens_state_varying']}/8 antigens vary by state.")
    return "surface-antigen RNA varies by Ewing tumour state."


def _antigen_table(ag: dict, state_counts: dict) -> str:
    rows = ["| antigen | measurable | η² | ANOVA p | Kruskal p | " + " | ".join(f"{s} (n)" for s in state_counts) + " |",
            "|---|---|" + "---|" * (len(state_counts) + 4)]
    for a, v in ag.items():
        if not v.get("measurable"):
            rows.append(f"| {a} | no | — | — | — | " + " | ".join("—" for _ in state_counts) + " |")
            continue
        cells = [f"{v['per_state'].get(s,{}).get('mean',float('nan')):.2f} ({v['per_state'].get(s,{}).get('n',0)})" for s in state_counts]
        rows.append(f"| {a} | yes | {_f(v['eta_sq'],3)} | {_p(v['anova_p'])} | {_p(v['kruskal_p'])} | " + " | ".join(cells) + " |")
    return "\n".join(rows)


def _f(x, n=3):
    try:
        if x is None or not np.isfinite(x):
            return "NA"
        return f"{x:.{n}f}"
    except Exception:
        return "NA"


def _fmt_eta(v: dict) -> str:
    if not v.get("measurable"):
        return "n/a"
    return _f(v.get("eta_sq"), 3)


def _p(x) -> str:
    try:
        if x is None or not np.isfinite(x):
            return "NA"
        if x <= 0:
            return "<1e-300"
        if x < 1e-3:
            return f"{x:.1e}"
        return f"{x:.3f}"
    except Exception:
        return "NA"


def _print_report(r: dict) -> None:
    def line(s=""):
        print(s)
    line()
    line("================ Q-EW4 (ES-004) surface antigens ================")
    g = r["gate"]
    line(f"  GATE: {g['verdict'].upper()}  ({g['n_antigens_state_varying']}/8 vary; "
         f"eta_bar={g['eta_bar']}, kw_alpha={g['kruskal_alpha']})")
    for ds in ("scrna", "bulk_pooled"):
        if ds not in r:
            continue
        d = r[ds]
        line(f"\n  [{ds}]  n={d['n']}  states={d['state_counts']}")
        for i, row in enumerate(d.get("ranking", []), 1):
            dep = ", ".join(d.get("depletion_flags", {}).get(row["antigen"], [])) or "-"
            line(f"    {i}. {row['antigen']:7s} eta2={row['eta_sq']:.3f} "
                 f"expr={row['grand_mean']:.2f} prio={row['priority_index']:.3f} depleted_in={dep}")
    line("\nJSON: " + str(RESULTS_JSON))


if __name__ == "__main__":
    sys.exit(main())