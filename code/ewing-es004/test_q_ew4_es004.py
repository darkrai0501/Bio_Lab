"""Focused synthetic tests for Q-EW4 (ES-004) surface-antigen state analysis.

These tests pin the *logic* of the pipeline on small synthetic arrays: the frozen
module scorer (counts vs log2), per-gene z-scoring, state assignment (dominant +
HYBRID override), the antigen-by-state statistics (eta^2 / ANOVA / Kruskal / Cohen's
d), the specificity x expression ranking, the depletion flags, and the result/null
gate.  No test reads the real matrices, asserts a biological result, or touches the
network.  Every array is generated with a fixed seed.
"""

from __future__ import annotations

import importlib.util
import sys
from collections import OrderedDict
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "scripts" / "ewings" / "q_ew4_es004.py"


def _load_module():
    spec = importlib.util.spec_from_file_location("q_ew4_es004", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    sys.modules["q_ew4_es004"] = module
    spec.loader.exec_module(module)
    return module


q = _load_module()


# --------------------------------------------------------------------------- #
# Scorer primitives
# --------------------------------------------------------------------------- #
def test_zscore_genes_unit_mean_sd():
    rng = np.random.default_rng(1)
    x = rng.normal(size=(5, 2000)) * 3.0 + 7.0
    z = q._zscore_genes(x)
    assert np.allclose(z.mean(axis=1), 0.0, atol=1e-9)
    assert np.allclose(z.std(axis=1), 1.0, atol=1e-9)


def test_zscore_genes_constant_row_is_zero():
    x = np.ones((1, 50))
    z = q._zscore_genes(x)
    assert np.allclose(z, 0.0)


def test_lognorm_matches_formula():
    counts = np.array([[0.0, 2.0], [4.0, 8.0]])
    totals = np.array([2.0, 10.0])
    out = q._lognorm(counts, totals)
    assert np.allclose(out, np.log1p(counts / totals[None, :] * 1e4))


def test_lognorm_zero_total_guarded():
    out = q._lognorm(np.array([[1.0]]), np.array([0.0]))
    assert np.isfinite(out).all()


def test_score_modules_counts_vs_log2_differ():
    # counts path log-transforms; log2 path uses values as-is -> different z
    genes = ["A", "B"]
    counts = np.array([[0.0, 10.0, 0.0], [5.0, 5.0, 5.0]])
    totals = np.array([10.0, 20.0, 10.0])
    mods = OrderedDict([("M", ["A", "B"])])
    s_counts, _ = q.score_modules(counts, genes, mods, counts=True, totals=totals)
    s_log2, _ = q.score_modules(counts, genes, mods, counts=False, totals=None)
    assert not np.allclose(s_counts["M"].to_numpy(), s_log2["M"].to_numpy())


def test_score_modules_missing_gene_averages_present():
    genes = ["A", "B"]  # module wants A, B, Z; Z absent
    x = np.array([[1.0, 2.0, 3.0], [3.0, 2.0, 1.0]])
    mods = OrderedDict([("M", ["A", "B", "Z"])])
    s, cov = q.score_modules(x, genes, mods, counts=False, totals=None)
    z = q._zscore_genes(x)
    assert np.allclose(s["M"].to_numpy(), z.mean(axis=0))
    assert cov["M"]["missing"] == ["Z"]
    assert cov["M"]["present"] == ["A", "B"]


def test_score_modules_all_missing_gives_nan():
    genes = ["A"]
    x = np.array([[1.0, 2.0, 3.0]])
    mods = OrderedDict([("M", ["Z"])])
    s, _ = q.score_modules(x, genes, mods, counts=False, totals=None)
    assert np.isnan(s["M"].to_numpy()).all()


# --------------------------------------------------------------------------- #
# State assignment
# --------------------------------------------------------------------------- #
def test_assign_states_dominant_and_hybrid():
    df = pd.DataFrame(
        {
            "FUSION": [2.0, 0.1, 0.1],
            "TGFB": [0.0, 1.0, 0.1],
            "IFN": [0.0, 0.9, 0.1],
            "HYPOX": [0.0, 0.1, 0.1],
            "PROLIF": [0.0, 0.1, 0.1],
        }
    )
    out = q.assign_states(df)
    assert out.loc[0, "state"] == "FUSION"      # single high module
    assert out.loc[1, "state"] == "HYBRID"      # TGFB & IFN both > 0.5
    assert out.loc[2, "state"] == "FUSION"      # all low -> argmax (FUSION 0.1 tie->first)
    assert out.loc[1, "dominant"] == "TGFB"     # argmax unaffected by hybrid override


def test_assign_states_hybrid_threshold():
    # exactly at threshold (0.5) is NOT > 0.5 -> not hybrid
    df = pd.DataFrame({"A": [0.5], "B": [0.5], "C": [0.0], "D": [0.0], "E": [0.0]})
    # rename to real module names
    df.columns = ["FUSION", "TGFB", "IFN", "HYPOX", "PROLIF"]
    out = q.assign_states(df)
    assert out.loc[0, "state"] != "HYBRID"


# --------------------------------------------------------------------------- #
# Antigen-by-state statistics
# --------------------------------------------------------------------------- #
def _make_expr(n_per_state, means, seed=0):
    rng = np.random.default_rng(seed)
    states = []
    cols = {}
    for s, m in means.items():
        states += [s] * n_per_state
        cols.setdefault("__x__", [])
    # build a single antigen column "AG"
    vals = []
    for s, m in means.items():
        vals += list(rng.normal(m, 0.5, n_per_state))
    df = pd.DataFrame({"AG": vals})
    return df, pd.Series(states)


def test_antigen_by_state_eta_and_kruskal():
    df, states = _make_expr(40, {"FUSION": 5.0, "HYPOX": 1.0, "IFN": 1.0})
    stats, counts = q.antigen_by_state(df, states, ["AG"], min_n=3)
    v = stats["AG"]
    assert v["measurable"]
    assert v["eta_sq"] > 0.5           # strong separation
    assert v["kruskal_p"] < 1e-4
    assert counts["FUSION"] == 40
    # FUSION state strongly enriched vs rest
    assert v["per_state"]["FUSION"]["cohen_d_vs_rest"] > 1.0
    assert v["per_state"]["HYPOX"]["cohen_d_vs_rest"] < 0.0


def test_antigen_by_state_absent_antigen():
    df, states = _make_expr(10, {"FUSION": 1.0, "HYPOX": 1.0})
    stats, _ = q.antigen_by_state(df, states, ["CD99"], min_n=3)
    assert stats["CD99"]["measurable"] is False


def test_antigen_by_state_min_n_excludes_small_group():
    # one state has 2 samples (< min_n=3) -> excluded from eta/ANOVA
    rng = np.random.default_rng(3)
    vals = list(rng.normal(5, 0.5, 10)) + list(rng.normal(1, 0.5, 10)) + [9.0, 9.5]
    df = pd.DataFrame({"AG": vals})
    states = pd.Series(["FUSION"] * 10 + ["HYPOX"] * 10 + ["IFN"] * 2)
    stats, _ = q.antigen_by_state(df, states, ["AG"], min_n=3)
    assert "IFN" not in stats["AG"]["per_state"] or stats["AG"]["per_state"]["IFN"]["n"] == 2
    assert stats["AG"]["states_scored"] == ["FUSION", "HYPOX"]


def test_cohen_d_basic():
    a = np.array([2.0, 2.1, 1.9])
    b = np.array([0.0, 0.1, -0.1])
    d = q._cohen_d(a, b)
    assert d > 5.0


def test_cohen_d_small_group_nan():
    assert np.isnan(q._cohen_d(np.array([1.0]), np.array([0.0, 1.0])))


# --------------------------------------------------------------------------- #
# Ranking and depletion
# --------------------------------------------------------------------------- #
def test_rank_targets_specificity_times_expression():
    per = {
        "HIGH_EXP": {"measurable": True, "eta_sq": 0.2, "grand_mean": 10.0},
        "LOW_EXP": {"measurable": True, "eta_sq": 0.2, "grand_mean": 1.0},
        "HIGH_ETA_LOW_EXP": {"measurable": True, "eta_sq": 0.4, "grand_mean": 1.0},
        "ABSENT": {"measurable": False},
    }
    ranking = q.rank_targets(per)
    assert all(r["antigen"] != "ABSENT" for r in ranking)
    # priority_index == eta_sq * expression_percentile (the product)
    for r in ranking:
        assert r["priority_index"] == pytest.approx(r["eta_sq"] * r["expression_percentile"])
    # sorted descending by priority
    prios = [r["priority_index"] for r in ranking]
    assert prios == sorted(prios, reverse=True)
    # the higher-eta antigen outranks the merely-high-expression one here
    assert ranking[0]["antigen"] == "HIGH_ETA_LOW_EXP"


def test_rank_targets_expr_override():
    per = {
        "A": {"measurable": True, "eta_sq": 0.2, "grand_mean": 0.0},
        "B": {"measurable": True, "eta_sq": 0.2, "grand_mean": 0.0},
    }
    ranking = q.rank_targets(per, expr_override={"A": 1.0, "B": 100.0})
    assert ranking[0]["antigen"] == "B"
    assert ranking[0]["grand_mean"] == 100.0


def test_depletion_flags():
    per = {
        "DEP": {
            "measurable": True,
            "per_state": {
                "HYPOX": {"cohen_d_vs_rest": -0.8},
                "IFN": {"cohen_d_vs_rest": 0.1},
                "HYBRID": {"cohen_d_vs_rest": -0.5},
            },
        },
        "STABLE": {
            "measurable": True,
            "per_state": {"HYPOX": {"cohen_d_vs_rest": 0.0}},
        },
    }
    flags = q.depletion_flags(per)
    assert flags["DEP"] == ["HYPOX", "HYBRID"]
    assert "STABLE" not in flags


# --------------------------------------------------------------------------- #
# Gate
# --------------------------------------------------------------------------- #
def test_gate_result_when_antigen_varies():
    report = {
        "scrna": {"antigen_by_state": {
            "AG": {"measurable": True, "eta_sq": 0.1, "kruskal_p": 1e-5}}},
        "bulk_pooled": {"antigen_by_state": {}},
    }
    g = q._gate(report)
    assert g["verdict"] == "result"
    assert g["n_antigens_state_varying"] == 1


def test_gate_null_when_no_variation():
    report = {
        "scrna": {"antigen_by_state": {
            "AG": {"measurable": True, "eta_sq": 0.01, "kruskal_p": 0.5}}},
        "bulk_pooled": {"antigen_by_state": {}},
    }
    g = q._gate(report)
    assert g["verdict"] == "null"


def test_gate_ignores_absent_antigen():
    report = {
        "scrna": {"antigen_by_state": {"CD99": {"measurable": False}}},
        "bulk_pooled": {"antigen_by_state": {}},
    }
    g = q._gate(report)
    assert g["verdict"] == "null"
    assert g["n_antigens_state_varying"] == 0


# --------------------------------------------------------------------------- #
# Constants frozen by the design
# --------------------------------------------------------------------------- #
def test_antigens_frozen():
    assert q.ANTIGENS == ["STEAP1", "CD99", "IL1RAP", "ENPP1", "CDH11", "CD276", "LOXHD1", "TSPAN8"]


def test_qew2_modules_frozen():
    assert q.MODULES["FUSION"] == ["NKX2-2", "CD99", "CAV1", "STEAP1", "FLI1"]
    assert q.MODULES["TGFB"] == ["TGFB2", "TGFBR2", "SMAD7", "SERPINE1", "CCN2"]
    assert q.MODULES["IFN"] == ["STAT1", "IRF1", "ISG15", "IFIT1", "CXCL10"]
    assert q.MODULES["HYPOX"] == ["VEGFA", "SLC2A1", "BNIP3", "CA9"]


def test_g2m_hallmark_loads():
    g2m = q.load_g2m()
    assert len(g2m) == 200
    assert "MKI67" in g2m and "TOP2A" in g2m


def test_non_claims_present():
    joined = " ".join(q.NON_CLAIMS).lower()
    assert "protein" in joined
    assert "causal" in joined
    assert "therapeutic" in joined