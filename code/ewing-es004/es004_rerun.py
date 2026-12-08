#!/usr/bin/env python3
"""
ES-004 corrected single-run pipeline.

One command regenerates every number and table in the manuscript from ONE run:
  * real PROLIF (MSigDB G2M) module, five modules -> six states
  * normalised antigen matrix (log1p CP10k); raw-count analysis kept as a sensitivity check
  * patient-level mixed model, cluster bootstrap over patients, ICC
  * proper leave-one-out state re-assignment for CD99 / STEAP1
  * full state-vs-rest Cohen's d with patient-bootstrap CIs
  * detection fractions, Spearman vs continuous module scores
  * rank stability (patient bootstrap, three weightings, genome-wide expression percentile)
  * bulk cohorts: eta2, omega2, permutation p, null expectation, cohort-adjusted partial eta2
  * legacy check: reproduces run 1 (four modules, raw counts) so you can see it matches

Usage (real data, AnnData file of malignant cells with raw counts in .X or a layer):
  python es004_rerun.py --h5ad GSE277083_malignant.h5ad --patient-col patient \
      --g2m-file hallmark_g2m.txt --outdir es004_out \
      --bulk GSE17618=GSE17618.csv --bulk GSE63155=GSE63155.csv --bulk GSE63156=GSE63156.csv

Bulk CSVs: genes (rows, HGNC symbols) x samples (columns), log2 expression.
Custom loader instead of --h5ad:  --loader mymod.py:load  where load() returns
  (counts: scipy.sparse cells x genes OR DataFrame, genes: list, meta: DataFrame with a 'patient' column)
Custom state rule: --assign-hook mymod.py:assign_states  (takes module-score DataFrame, returns Series of labels)
Smoke test without data:  python es004_rerun.py --demo --outdir demo_out
"""
import argparse, os, sys, json, subprocess, importlib.util, tempfile, datetime, warnings
import numpy as np, pandas as pd
from scipy import stats, sparse
warnings.filterwarnings("ignore")

SEED = 20261201
MODULES4 = {"FUSION": ["NKX2-2", "CD99", "CAV1", "STEAP1", "FLI1"],
            "TGFB": ["TGFB2", "TGFBR2", "SMAD7", "SERPINE1", "CCN2"],
            "IFN": ["STAT1", "IRF1", "ISG15", "IFIT1", "CXCL10"],
            "HYPOX": ["VEGFA", "SLC2A1", "BNIP3", "CA9"]}
ANTIGENS = ["STEAP1", "CD99", "IL1RAP", "ENPP1", "CDH11", "CD276", "LOXHD1", "TSPAN8"]
PUBLISHED_N = {"FUSION": 1737, "HYPOX": 1099, "HYBRID": 375, "TGFB": 989, "IFN": 1053}
PUBLISHED_ETA = {"STEAP1": .126, "CD99": .122, "LOXHD1": .072, "IL1RAP": .067,
                 "CDH11": .066, "ENPP1": .046, "TSPAN8": .034, "CD276": .006}
REP = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s); REP.append(s)


def table(df, title):
    say(f"\n### {title}"); say(df.to_string()); return df


# ---------------------------------------------------------------- helpers
def zs(df):
    return ((df - df.mean()) / df.std(ddof=0)).fillna(0.0)


def mod_scores(E, modules, drop=None):
    Z = zs(E); out = {}
    for m, gs in modules.items():
        use = [g for g in gs if g in Z.columns and g != drop]
        out[m] = Z[use].mean(axis=1) if use else pd.Series(np.nan, index=E.index)
    return pd.DataFrame(out)


def assign_states(S, thr=0.5):
    Z = zs(S.dropna(axis=1, how="all"))
    lab = Z.idxmax(axis=1)
    lab[(Z > thr).sum(axis=1) >= 2] = "HYBRID"
    return lab


def eta2(y, codes, k):
    y = np.asarray(y, float); n = np.bincount(codes, minlength=k)
    s = np.bincount(codes, weights=y, minlength=k); ok = n > 0; m = y.mean()
    ssb = (n[ok] * (s[ok] / n[ok] - m) ** 2).sum(); sst = ((y - m) ** 2).sum()
    return ssb / sst if sst > 0 else np.nan


def cohen_d(y, mask):
    a, b = y[mask], y[~mask]
    if len(a) < 2 or len(b) < 2: return np.nan
    sp = np.sqrt(((len(a) - 1) * a.var(ddof=1) + (len(b) - 1) * b.var(ddof=1)) / (len(a) + len(b) - 2))
    return (a.mean() - b.mean()) / sp if sp > 0 else np.nan


def ci(v):
    v = np.asarray(v, float); v = v[~np.isnan(v)]
    return (np.percentile(v, 2.5), np.percentile(v, 97.5)) if len(v) else (np.nan, np.nan)


def fp(p):
    return "NA" if p is None or np.isnan(p) else f"{p:.1e}"


def load_hook(spec):
    path, fn = spec.split(":")
    s = importlib.util.spec_from_file_location("hook", path); m = importlib.util.module_from_spec(s)
    s.loader.exec_module(m); return getattr(m, fn)


# ---------------------------------------------------------------- data
def make_demo(tmp):
    rng = np.random.default_rng(1)
    g2m = ["MKI67", "TOP2A", "CCNB1", "CDK1", "AURKB", "CDC20"]
    open(os.path.join(tmp, "g2m.txt"), "w").write("\n".join(g2m))
    mods = dict(MODULES4); mods["PROLIF"] = g2m
    genes = sorted(set(sum(mods.values(), []) + ANTIGENS)) + [f"G{i}" for i in range(400)]
    n = 3000; pat = rng.integers(0, 7, n)
    lat = rng.normal(size=(n, 5)) + rng.normal(size=(7, 5))[pat] * 0.5
    names = list(mods); load = {}
    for g in genes:
        v = np.zeros(5)
        for j, m in enumerate(names):
            if g in mods[m]: v[j] = 0.9
        if g in ANTIGENS and g not in sum(mods.values(), []): v = rng.normal(0, 0.4, 5)
        load[g] = v
    lib = rng.lognormal(0, 0.3, n)
    L = np.array([load[g] for g in genes])
    rate = lib[:, None] * np.exp(-6 + lat @ L.T + rng.normal(0, .3, (n, len(genes))))
    X = sparse.csr_matrix(rng.poisson(rate * 20))
    meta = pd.DataFrame({"patient": [f"P{i}" for i in pat]}, index=[f"c{i}" for i in range(n)])
    bulk = {}
    for c in range(3):
        m = 40; la = rng.normal(size=(m, 5))
        Eb = pd.DataFrame(8 + la @ L.T * 0.4 + rng.normal(0, 1, (m, len(genes))), columns=genes,
                          index=[f"s{c}_{i}" for i in range(m)])
        if c > 0: Eb = Eb.drop(columns=["CD99"])
        p = os.path.join(tmp, f"bulk{c}.csv"); Eb.T.to_csv(p); bulk[f"COH{c}"] = p
    return X, genes, meta, os.path.join(tmp, "g2m.txt"), bulk


def load_cells(a):
    if a.loader:
        X, genes, meta = load_hook(a.loader)()
        if isinstance(X, pd.DataFrame): X = sparse.csr_matrix(X.values)
        return sparse.csr_matrix(X), list(genes), meta
    import anndata
    ad = anndata.read_h5ad(a.h5ad)
    if a.celltype_col: ad = ad[ad.obs[a.celltype_col] == a.celltype_value]
    X = ad.layers[a.layer] if a.layer else ad.X
    return sparse.csr_matrix(X), list(ad.var_names), ad.obs.rename(columns={a.patient_col: "patient"})


def lognorm(X):
    ls = np.asarray(X.sum(axis=1)).ravel(); ls[ls == 0] = 1
    Y = sparse.diags(1e4 / ls) @ X
    Y.data = np.log1p(Y.data); return Y.tocsr()


def cols(Y, genes, names):
    idx = {g: i for i, g in enumerate(genes)}
    keep = [g for g in names if g in idx]
    return pd.DataFrame(Y[:, [idx[g] for g in keep]].toarray(), columns=keep)


# ---------------------------------------------------------------- scRNA analyses
def antigen_by_state(E, states, ants, label):
    ord_ = [s for s in ["FUSION", "HYPOX", "HYBRID", "TGFB", "IFN", "PROLIF"] if s in set(states)]
    codes = pd.Categorical(states, categories=ord_).codes; k = len(ord_); rows = []
    for g in ants:
        y = E[g].values
        groups = [y[(codes == j) & np.isfinite(y)] for j in range(k)]
        groups = [v for v in groups if len(v) > 1]
        if len(groups) < 2:
            rows.append({"Antigen": g, "eta2": np.nan, "ANOVA_p": np.nan, "KW_p": np.nan, "mean_all": y.mean()})
            continue
        r = {"Antigen": g, "eta2": eta2(y, codes, k),
             "ANOVA_p": stats.f_oneway(*groups).pvalue, "KW_p": stats.kruskal(*groups).pvalue,
             "mean_all": y.mean()}
        for j, s in enumerate(ord_): r[s] = y[codes == j].mean()
        rows.append(r)
    df = pd.DataFrame(rows).set_index("Antigen")
    say(f"\n[{label}] state sizes:", dict(pd.Series(states).value_counts()))
    return df, ord_, codes


def run_cells(a, X, genes, meta, g2m, outdir):
    pat = meta["patient"].astype(str).values; patients = sorted(set(pat))
    modules = dict(MODULES4); modules["PROLIF"] = g2m
    need = sorted(set(sum(modules.values(), []) + ANTIGENS))
    rng = np.random.default_rng(SEED)
    hook = load_hook(a.assign_hook) if a.assign_hook else assign_states
    Y = lognorm(X); Ee = cols(Y, genes, need); Er = cols(X, genes, need)
    miss = [g for g in need if g not in Ee.columns]
    say("Genes missing from matrix:", miss or "none")
    # ---- legacy check (run 1: 4 modules, raw-count antigen table)
    S4 = mod_scores(Ee, MODULES4); st4 = hook(S4)
    d4, ord4, _ = antigen_by_state(Er, st4.values, ANTIGENS, "legacy raw/4-module")
    chk = pd.DataFrame({"eta2_now": d4["eta2"], "eta2_published": pd.Series(PUBLISHED_ETA)})
    chk["abs_diff"] = (chk.eta2_now - chk.eta2_published).abs()
    table(chk.round(3), "LEGACY CHECK (should be ~0 if state assignment matches run 1)")
    say("published state n:", PUBLISHED_N)
    # ---- corrected run
    S = mod_scores(Ee, modules); st = hook(S).values
    dN, ordN, codes = antigen_by_state(Ee, st, ANTIGENS, "CORRECTED norm/5-module")
    dR, _, _ = antigen_by_state(Er, st, ANTIGENS, "raw counts, corrected states (sensitivity)")
    tabN = dN.copy()
    for c in ["eta2", "mean_all"] + ordN: tabN[c] = tabN[c].round(3 if c == "eta2" else 2)
    table(tabN.assign(ANOVA_p=dN.ANOVA_p.map(fp), KW_p=dN.KW_p.map(fp)), "TABLE antigen_by_state (log1p CP10k)")
    table(dR[["eta2"]].round(3).join(dN[["eta2"]], rsuffix="_norm").round(3), "eta2 raw vs normalised (same states)")
    vals = dN[ordN]
    hl = pd.DataFrame({
        "highest": vals.apply(lambda r: r.idxmax() if r.notna().any() else np.nan, axis=1),
        "highest_mean": vals.max(axis=1).round(2),
        "lowest": vals.apply(lambda r: r.idxmin() if r.notna().any() else np.nan, axis=1),
        "lowest_mean": vals.min(axis=1).round(2),
    })
    table(hl, "TABLE highest/lowest state")
    # ---- detection fractions
    cd = pd.DataFrame({s: (Er.loc[codes == j, ANTIGENS] > 0).mean() for j, s in enumerate(ordN)})
    cd["overall"] = (Er[ANTIGENS] > 0).mean(); table(cd.round(2), "TABLE detection fraction (UMI>0)")
    # ---- genome-wide percentile
    mean_g = np.asarray(Y.sum(axis=0)).ravel() / Y.shape[0]
    det_g = np.asarray((X > 0).sum(axis=0)).ravel() / X.shape[0]
    gi = {g: i for i, g in enumerate(genes)}; expr = mean_g[det_g >= 0.05]
    pct_gw = pd.Series({g: (expr < mean_g[gi[g]]).mean() for g in ANTIGENS})
    m8 = dN["mean_all"]; pct8 = (m8.rank() - .5) / len(m8)
    rk = pd.DataFrame({"eta2": dN.eta2, "mean_log": m8, "pct_among8": pct8, "pct_genome": pct_gw})
    rk["priority_8"] = rk.eta2 * rk.pct_among8; rk["priority_genome"] = rk.eta2 * rk.pct_genome
    table(rk.sort_values("priority_genome", ascending=False).round(3), "TABLE ranked list (both percentile definitions)")
    # ---- state-vs-rest d with patient-bootstrap CI
    B = a.boot; pidx = {p: np.where(pat == p)[0] for p in patients}
    def draw():
        sel = rng.choice(patients, size=len(patients)); return np.concatenate([pidx[p] for p in sel])
    boots = [draw() for _ in range(B)]
    rows = []
    for g in ANTIGENS:
        y = Ee[g].values
        for j, s in enumerate(ordN):
            m = codes == j; d = cohen_d(y, m)
            bd = [cohen_d(y[i], m[i]) for i in boots]; lo, hi = ci(bd)
            rows.append((g, s, round(d, 2), round(lo, 2), round(hi, 2)))
    dd = pd.DataFrame(rows, columns=["Antigen", "state", "d", "lo", "hi"])
    dd["d_CI"] = dd.apply(lambda r: f"{r.d:+.2f} [{r.lo:+.2f},{r.hi:+.2f}]", axis=1)
    table(dd.pivot(index="Antigen", columns="state", values="d_CI")[ordN], "TABLE state-vs-rest Cohen's d (patient-bootstrap 95% CI)")
    # ---- patient-level: bootstrap eta2, mixed model, ICC
    be = np.array([[eta2(Ee[g].values[i], codes[i], len(ordN)) for g in ANTIGENS] for i in boots])
    import statsmodels.formula.api as smf
    prow = []
    for jg, g in enumerate(ANTIGENS):
        lo, hi = ci(be[:, jg]); r = {"Antigen": g, "eta2": round(dN.eta2[g], 3), "eta2_boot_CI": f"[{lo:.3f},{hi:.3f}]"}
        try:
            df = pd.DataFrame({"y": Ee[g].values, "state": st, "patient": pat})
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                m1 = smf.mixedlm("y ~ C(state)", df, groups=df["patient"]).fit(reml=False)
                m0 = smf.mixedlm("y ~ 1", df, groups=df["patient"]).fit(reml=False)
            lr = 2 * (m1.llf - m0.llf); r["mixed_LRT_p"] = fp(stats.chi2.sf(lr, len(ordN) - 1))
            v = float(m0.cov_re.iloc[0, 0]); r["ICC"] = round(v / (v + m0.scale), 2)
        except Exception as e:
            r["mixed_LRT_p"] = "fail"; r["ICC"] = np.nan
        prow.append(r)
    table(pd.DataFrame(prow).set_index("Antigen"), "TABLE patient-level (bootstrap eta2, mixed-model LRT, ICC)")
    # ---- composition by patient
    comp = pd.crosstab(pat, st, normalize="index").round(2); table(comp, "State composition by patient")
    # ---- Spearman vs continuous module scores (own module scored without the antigen)
    sp = {}
    for g in ANTIGENS:
        own = [m for m, gs in modules.items() if g in gs]
        Sg = mod_scores(Ee, modules, drop=g) if own else S
        sp[g] = {m: stats.spearmanr(Ee[g], Sg[m]).correlation for m in modules}
    table(pd.DataFrame(sp).T.round(2), "TABLE Spearman vs continuous module scores (own gene removed from own module)")
    # ---- leave-one-out state re-assignment
    lrow = []
    for g in ANTIGENS:
        if not any(g in gs for gs in modules.values()): continue
        Sl = mod_scores(Ee, modules, drop=g); stl = hook(Sl).values
        d_l, ord_l, c_l = antigen_by_state(Ee, stl, [g], f"LOO {g}")
        y = Ee[g].values; f_full = codes == ordN.index("FUSION"); f_loo = c_l == ord_l.index("FUSION")
        lrow.append({"Antigen": g, "eta2_full": round(dN.eta2[g], 3), "eta2_LOO_states": round(d_l.eta2[g], 3),
                     "d_FUSION_full": round(cohen_d(y, f_full), 2), "d_FUSION_LOO": round(cohen_d(y, f_loo), 2),
                     "n_cells_changing_state": int((stl != st).sum())})
    table(pd.DataFrame(lrow).set_index("Antigen"), "TABLE leave-one-out (states re-assigned without the antigen)")
    # ---- rank stability
    pc = pct_gw.values; res = {"priority": [], "eta2_only": [], "rank_product": []}
    for i, row in enumerate(be):
        res["priority"].append(pd.Series(row * pc).rank(ascending=False).values)
        res["eta2_only"].append(pd.Series(row).rank(ascending=False).values)
        res["rank_product"].append(pd.Series(pd.Series(row).rank(ascending=False).values *
                                             pd.Series(pc).rank(ascending=False).values).rank().values)
    srows = []
    for k, v in res.items():
        v = np.array(v)
        for jg, g in enumerate(ANTIGENS):
            srows.append({"scheme": k, "Antigen": g, "P_rank1": (v[:, jg] == 1).mean(),
                          "P_top3": (v[:, jg] <= 3).mean(), "mean_rank": v[:, jg].mean()})
    sr = pd.DataFrame(srows)
    table(sr.pivot(index="Antigen", columns="scheme", values="P_top3").round(2), "TABLE rank stability: P(top 3), patient bootstrap")
    table(sr.pivot(index="Antigen", columns="scheme", values="P_rank1").round(2), "TABLE rank stability: P(rank 1)")
    return dN, ordN


# ---------------------------------------------------------------- bulk
def perm_p(y, codes, k, obs, rng, nperm=10000):
    c = codes.copy(); cnt = 0
    for _ in range(nperm):
        rng.shuffle(c); cnt += eta2(y, c, k) >= obs
    return (cnt + 1) / (nperm + 1)


def bulk_stats(y, st, rng):
    ord_ = sorted(set(st)); codes = pd.Categorical(st, categories=ord_).codes; k = len(ord_); n = len(y)
    e = eta2(y, codes, k); F = (e / (k - 1)) / ((1 - e) / (n - k)); pF = stats.f.sf(F, k - 1, n - k)
    sst = ((y - y.mean()) ** 2).sum(); ssb = e * sst; msw = (sst - ssb) / (n - k)
    om = (ssb - (k - 1) * msw) / (sst + msw)
    return {"n": n, "eta2": round(e, 3), "null_eta2": round((k - 1) / (n - 1), 3), "omega2": round(om, 3),
            "F_p": fp(pF), "perm_p": fp(perm_p(y, codes, k, e, rng))}


def run_bulk(specs, g2m, outdir):
    import statsmodels.formula.api as smf, statsmodels.api as sm
    rng = np.random.default_rng(SEED); modules = dict(MODULES4); modules["PROLIF"] = g2m
    coh = {}
    for sp in specs:
        name, path = sp.split("=", 1); E = pd.read_csv(path, index_col=0).T
        coh[name] = (E, assign_states(mod_scores(E, modules)))
    say("\nBulk state counts per cohort:")
    table(pd.DataFrame({n: s.value_counts() for n, (E, s) in coh.items()}).fillna(0).astype(int), "TABLE bulk state counts")
    rows = []; pooled = {g: [] for g in ANTIGENS}
    for n, (E, s) in coh.items():
        Z = zs(E)
        for g in ANTIGENS:
            if g not in E.columns: rows.append({"cohort": n, "Antigen": g, "n": 0}); continue
            rows.append({"cohort": n, "Antigen": g, **bulk_stats(Z[g].values, s.values, rng)})
            pooled[g].append(pd.DataFrame({"y": Z[g].values, "state": s.values, "cohort": n}))
    for g in ANTIGENS:
        if not pooled[g]: continue
        P = pd.concat(pooled[g]); r = {"cohort": "POOLED", "Antigen": g, **bulk_stats(P.y.values, P.state.values, rng)}
        if P.cohort.nunique() > 1:
            fit = smf.ols("y ~ C(cohort) + C(state)", P).fit(); an = sm.stats.anova_lm(fit, typ=2)
            r["partial_eta2_cohort_adj"] = round(an.loc["C(state)", "sum_sq"] / (an.loc["C(state)", "sum_sq"] + an.loc["Residual", "sum_sq"]), 3)
            r["cohort_adj_p"] = fp(an.loc["C(state)", "PR(>F)"])
        rows.append(r)
    bt = pd.DataFrame(rows).set_index(["Antigen", "cohort"]).sort_index()
    table(bt, "TABLE bulk: eta2 vs null expectation (k-1)/(n-1), omega2, F and permutation p, cohort-adjusted partial eta2")
    bt.to_csv(os.path.join(outdir, "bulk_stats.csv")); return bt


# ---------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad"); ap.add_argument("--loader"); ap.add_argument("--assign-hook")
    ap.add_argument("--patient-col", default="patient"); ap.add_argument("--layer")
    ap.add_argument("--celltype-col"); ap.add_argument("--celltype-value", default="Ewing sarcoma")
    ap.add_argument("--g2m-file"); ap.add_argument("--bulk", action="append", default=[])
    ap.add_argument("--outdir", default="es004_out"); ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--demo", action="store_true")
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    say("ES-004 corrected run", datetime.datetime.now().isoformat(timespec="seconds"), "seed", SEED)
    try:
        say("git commit:", subprocess.check_output(["git", "rev-parse", "HEAD"], stderr=subprocess.DEVNULL).decode().strip())
    except Exception: say("git commit: (not a git repo)")
    say("python", sys.version.split()[0], "numpy", np.__version__, "pandas", pd.__version__)
    if a.demo:
        tmp = tempfile.mkdtemp(); X, genes, meta, g2mf, bulk = make_demo(tmp)
        a.bulk = [f"{k}={v}" for k, v in bulk.items()]
    else:
        X, genes, meta = load_cells(a); g2mf = a.g2m_file
    g2m = [l.strip() for l in open(g2mf) if l.strip()]
    say("cells:", X.shape[0], "patients:", meta["patient"].nunique(), "G2M genes:", len(g2m))
    dN, ordN = run_cells(a, X, genes, meta, g2m, a.outdir)
    if a.bulk: run_bulk(a.bulk, g2m, a.outdir)
    open(os.path.join(a.outdir, "ES004_bundle.txt"), "w").write("\n".join(REP))
    print(f"\nDONE. Paste or upload {a.outdir}/ES004_bundle.txt")


if __name__ == "__main__":
    main()