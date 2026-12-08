"""
Approach 10 - every miRNA on the joint panel (P1 + P2) tested as a normalization candidate on TRUE Cq,
then validated, then compared with the snRNA references
=============================================================================================
Question: are RNU1A1 / RNU5G / U6 snRNA (Approach 9) really the best normalizers for this dataset, or does
the joint panel contain miRNAs that are more stable across cell type (cDC1/cDC2) and stimulation?

Design (same joint-panel logic as Approach 9)
  * P1 and P2 of one sample are the same RNA, split over two plates. Each sample has ONE joint profile.
  * Candidates are judged on TRUE raw Cq (never on delta Cq), so no reference choice leaks into the ranking.
  * UniSP3 stays a QC-only control (calibration of P2 is only a sensitivity test here).
  * Welch UNPAIRED t-test, n = 2 per group -> every DE result is exploratory.
  * log2FC = -(mean dCq_B - mean dCq_A); positive = higher in group B.
  * Replicates are BIOLOGICAL (different animals, run on different dates); replicate and run date are confounded.

Steps
  1 Load both plates (true Cq)             7 Between-condition behaviour of the top candidates
  2 Candidate eligibility funnel           8 Normalization schemes: snRNA / validated (Pool B) /
  3 Pools A and B + global mean               validated (Pool A) / global mean
  4 geNorm M, V and NormFinder             9 DE under each scheme + comparison with Approach 9
  5 Validation 1: split by replicate      10 PCA under each scheme
  6 Validation 2: split by cell type, UniSP3 sensitivity     11 Plots   12 Excel (live formulas)

Output (nothing from earlier approaches is touched):
  data/normalized_A10, data/results_A10, PlotsApproach10
Only numpy / pandas / matplotlib / openpyxl are used (no scipy, seaborn, sklearn).
"""
import os, re, math, warnings
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from openpyxl import Workbook
from openpyxl.styles import PatternFill, Font, Alignment, Border, Side

warnings.filterwarnings("ignore")

# -----------------------------------------------------------------------------
# CONFIG
# -----------------------------------------------------------------------------
PROJECT_ROOT = "/mnt/yang_lab/bdr95/ctf_melanoma/cdc1_practice_project"   # <-- FILL IN (if different)
CLEANED_DIR  = os.path.join(PROJECT_ROOT, "data", "cleaned_fixed")
NORM_DIR     = os.path.join(PROJECT_ROOT, "data", "normalized_A10")
RESULTS_DIR  = os.path.join(PROJECT_ROOT, "data", "results_A10")
PLOTS_DIR    = os.path.join(PROJECT_ROOT, "PlotsApproach10")
A9_DE_FILE   = os.path.join(PROJECT_ROOT, "data", "results_A9", "A9_DE_all_comparisons.csv")  # for the A9 comparison

CQ_MAX = {"P1": 35.0, "P2": 36.0}
REFS   = ["RNU1A1", "RNU5G", "U6 snRNA"]          # Approach 9 references (P1 only)
UNISP3 = "UniSP3"
UNISP3_QC_TOL = 1.0
CONTROL_REGEX = re.compile(r'^(unisp\d+|blankspot.*|cel-mir-39.*)$', re.IGNORECASE)

# candidate filters
CAND_MAX_MEAN_CQ = 32.0     # <-- FILL IN: candidates with mean Cq above this are dropped (late, noisy assays)
# geNorm / NormFinder
V_THRESHOLD = 0.15          # geNorm pairwise-variation cutoff
MIN_REFS, MAX_REFS = 2, 4
N_REFS_OVERRIDE = None      # <-- FILL IN (e.g. 3) after checking the V plot; None = auto from V
M_FLAG = 0.5                # geNorm M above this = unstable (homogeneous samples)
CHANGE_FLAG = 1.0           # flag a candidate that shifts >= this many cycles between two groups
# validation
N_TOP_COMPARE = 10          # top-N used for overlap checks
N_TOP_SHOW = 5              # candidates drawn in the by-condition plot
VALID_TOP_FRAC = 0.25       # <-- FILL IN: a validated reference must rank in the top 25% of Pool B in EVERY split
TOP_N_PLOT = 30
USE_UNISP3_CALIBRATION = False    # False = QC only (default); True = shift P2 by UniSP3 difference in the MAIN run

LOG2FC_THRESH = 1.0
P_THRESH      = 0.05
HEATMAP_TOP_N = 30

CELLS = ["CD103", "CD172"]
CONDS = ["Unstim", "Stim"]
REPS  = [1, 2]
UNITS = [f"{c}_{d}_R{r}" for c in CELLS for d in CONDS for r in REPS]
GROUPS = [(c, d) for c in CELLS for d in CONDS]
COMPARISONS = [
    (("CD103", "Unstim"), ("CD172", "Unstim"), "CD103_Unstim_vs_CD172_Unstim"),
    (("CD103", "Stim"),   ("CD172", "Stim"),   "CD103_Stim_vs_CD172_Stim"),
    (("CD103", "Unstim"), ("CD103", "Stim"),   "CD103_Unstim_vs_CD103_Stim"),
    (("CD172", "Unstim"), ("CD172", "Stim"),   "CD172_Unstim_vs_CD172_Stim"),
]
COMP_SHORT = {"CD103_Unstim_vs_CD172_Unstim": "cDC1 vs cDC2 Unstim",
              "CD103_Stim_vs_CD172_Stim":     "cDC1 vs cDC2 Stim",
              "CD103_Unstim_vs_CD103_Stim":   "cDC1 Unstim vs Stim",
              "CD172_Unstim_vs_CD172_Stim":   "cDC2 Unstim vs Stim"}
SCHEMES = ["S1_snRNA", "S2_Validated_PoolB", "S3_Validated_PoolA", "S4_GlobalMean"]
SCHEME_LABEL = {"S1_snRNA": "S1 snRNA refs (A9)", "S2_Validated_PoolB": "S2 validated refs, Pool B",
                "S3_Validated_PoolA": "S3 validated refs, Pool A", "S4_GlobalMean": "S4 global mean"}
SCHEME_COL = {"S1_snRNA": "#E65100", "S2_Validated_PoolB": "#1565C0",
              "S3_Validated_PoolA": "#2E7D32", "S4_GlobalMean": "#6A1B9A"}
GROUP_COL = {("CD103", "Unstim"): "#2ecc71", ("CD103", "Stim"): "#1e8449",
             ("CD172", "Unstim"): "#e74c3c", ("CD172", "Stim"): "#922b21"}
PANEL_COL = {"P1": "#1565C0", "P2": "#E67E22"}

for d in [NORM_DIR, RESULTS_DIR, PLOTS_DIR]:
    os.makedirs(d, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "figure.facecolor": "white",
                     "axes.facecolor": "white", "savefig.facecolor": "white"})

# -----------------------------------------------------------------------------
# HELPERS (numpy / math only)
# -----------------------------------------------------------------------------
def _betacf(a, b, x, maxit=300, eps=3e-14):
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c, d = 1.0, 1.0 - qab * x / qap
    d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
    h = d
    for m in range(1, maxit + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c; c = c if abs(c) > 1e-300 else 1e-300
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d; d = 1.0 / (d if abs(d) > 1e-300 else 1e-300)
        c = 1.0 + aa / c; c = c if abs(c) > 1e-300 else 1e-300
        de = d * c
        h *= de
        if abs(de - 1.0) < eps:
            break
    return h

def _betai(a, b, x):
    if x <= 0.0: return 0.0
    if x >= 1.0: return 1.0
    bt = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                  + a * math.log(x) + b * math.log(1.0 - x))
    if x < (a + 1.0) / (a + b + 2.0):
        return bt * _betacf(a, b, x) / a
    return 1.0 - bt * _betacf(b, a, 1.0 - x) / b

def welch_p(a, b):
    """Two-sided Welch unpaired t-test p-value."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    na, nb = len(a), len(b)
    va, vb = a.var(ddof=1), b.var(ddof=1)
    se2 = va / na + vb / nb
    if se2 <= 0:
        return np.nan
    t = (a.mean() - b.mean()) / math.sqrt(se2)
    df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    return _betai(df / 2.0, 0.5, df / (df + t * t))

def bh_adjust(p):
    p = np.asarray(p, float)
    out = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    pv = p[ok]
    n = len(pv)
    if n == 0:
        return out
    order = np.argsort(pv)
    ranked = pv[order] * n / (np.arange(n) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    res = np.empty(n); res[order] = np.minimum(ranked, 1.0)
    out[ok] = res
    return out

def pca_svd(X, scale=True):
    Xc = X - X.mean(axis=0)
    if scale:
        sd = Xc.std(axis=0, ddof=1); sd[sd == 0] = 1.0
        Xc = Xc / sd
    U, S, Vt = np.linalg.svd(Xc, full_matrices=False)
    return U * S, S ** 2 / np.sum(S ** 2)

def unit_parts(u):
    c, d, r = u.split("_")
    return c, d, r

def unit_label(u):
    c, d, r = unit_parts(u)
    return f"{'cDC1' if c == 'CD103' else 'cDC2'} {d} {r}"

def group_units(cell, cond):
    return [f"{cell}_{cond}_R{r}" for r in REPS]

def savefig(fig, name):
    fig.savefig(os.path.join(PLOTS_DIR, name), dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved: {name}")


def group_of(u):
    c, d, _ = unit_parts(u)
    return f"{c}_{d}"

def is_control(i):
    return bool(CONTROL_REGEX.match(i)) or i == UNISP3 or i in REFS

# ---- geNorm / NormFinder (vectorised so ~450 candidates stay fast) -----------
def pair_sd_matrix(X):
    """S[i, j] = SD (ddof=1) over samples of Cq_i - Cq_j."""
    C = np.cov(X)
    d = np.diag(C)
    return np.sqrt(np.maximum(d[:, None] + d[None, :] - 2 * C, 0.0))

def genorm_rank(df):
    """Stepwise geNorm: drop the highest-M gene until 2 remain. Returns [(gene, M_at_removal)] most stable first."""
    genes = list(df.index)
    S = pair_sd_matrix(df.values)
    active = list(range(len(genes)))
    out = []
    while len(active) > 2:
        sub = S[np.ix_(active, active)]
        M = sub.sum(axis=1) / (len(active) - 1)
        k = int(np.argmax(M))
        out.append((genes[active[k]], float(M[k])))
        active.pop(k)
    sub = S[np.ix_(active, active)]
    M = sub.sum(axis=1) / (len(active) - 1)
    for k in np.argsort(-M):
        out.append((genes[active[int(k)]], float(M[int(k)])))
    return list(reversed(out))

def genorm_V(df, ranking, nmax=10):
    genes = [g for g, _ in ranking]
    V = {}
    for n in range(2, min(len(genes) - 1, nmax) + 1):
        a = df.loc[genes[:n]].mean(axis=0)
        b = df.loc[genes[:n + 1]].mean(axis=0)
        V[f"V{n}/{n+1}"] = float((a - b).std(ddof=1))
    return V

def normfinder_simple(df):
    """Simplified NormFinder: sqrt(between-group variance of group means + mean within-group variance)."""
    groups = [group_of(s) for s in df.columns]
    ug = sorted(set(groups))
    idx = {g: [i for i, x in enumerate(groups) if x == g] for g in ug}
    X = df.values
    gm = np.column_stack([X[:, idx[g]].mean(axis=1) for g in ug])
    gv = np.column_stack([X[:, idx[g]].var(axis=1, ddof=1) for g in ug])
    score = np.sqrt(np.var(gm, axis=1, ddof=1) + gv.mean(axis=1))
    return pd.Series(score, index=df.index).sort_values()

def rank_pool(pool, current=()):
    ranking = genorm_rank(pool)
    Vv = genorm_V(pool, ranking)
    nfs = normfinder_simple(pool)
    gn_M = {g: m for g, m in ranking}
    gn_rank = {g: i + 1 for i, (g, _) in enumerate(ranking)}
    nf_rank = {g: i + 1 for i, g in enumerate(nfs.index)}
    comb = pd.DataFrame({"miRNA_ID": list(pool.index),
                         "geNorm_M": [gn_M[g] for g in pool.index],
                         "geNorm_Rank": [gn_rank[g] for g in pool.index],
                         "NormFinder_Score": [nfs[g] for g in pool.index],
                         "NormFinder_Rank": [nf_rank[g] for g in pool.index],
                         "Mean_Cq": pool.mean(axis=1).values,
                         "SD_Cq": pool.std(axis=1, ddof=1).values})
    comb["Avg_Rank"] = (comb["geNorm_Rank"] + comb["NormFinder_Rank"]) / 2.0
    comb = comb.sort_values(["Avg_Rank", "geNorm_Rank"]).reset_index(drop=True)
    comb.insert(0, "Final_Rank", comb.index + 1)
    comb["Current_snRNA_ref"] = comb["miRNA_ID"].isin(current)
    return comb, Vv, nfs

def choose_n_refs(Vv):
    if N_REFS_OVERRIDE is not None:
        return int(N_REFS_OVERRIDE)
    for n in range(MIN_REFS, MAX_REFS + 1):
        k = f"V{n}/{n+1}"
        if k in Vv and Vv[k] < V_THRESHOLD:
            return n
    return MAX_REFS

def spearman(a, b):
    ra, rb = pd.Series(a).rank().values, pd.Series(b).rank().values
    return float(np.corrcoef(ra, rb)[0, 1])

def run_de(dmat, fpanel, exclude=()):
    """Welch UNPAIRED test per comparison; log2FC = -(mean dCq B - mean dCq A)."""
    out = {}
    feats = [m for m in dmat.index if m not in set(exclude)]
    for (cA, dA), (cB, dB), name in COMPARISONS:
        A = dmat.loc[feats, [f"{cA}_{dA}_R{r}" for r in REPS]].values
        B = dmat.loc[feats, [f"{cB}_{dB}_R{r}" for r in REPS]].values
        rows = []
        for k, m in enumerate(feats):
            vA, vB = A[k][~np.isnan(A[k])], B[k][~np.isnan(B[k])]
            if len(vA) < 2 or len(vB) < 2:
                continue
            ddcq = vB.mean() - vA.mean()
            rows.append({"miRNA_ID": m, "panel": fpanel.get(m, "P1"),
                         "mean_delta_Cq_A": vA.mean(), "mean_delta_Cq_B": vB.mean(),
                         "log2FC": -ddcq, "p_value": welch_p(vA, vB)})
        de = pd.DataFrame(rows)
        de["p_BH"] = bh_adjust(de["p_value"].values)
        de["significant"] = (de["p_value"] < P_THRESH) & (de["log2FC"].abs() >= LOG2FC_THRESH)
        out[name] = de.sort_values("p_value").reset_index(drop=True)
    return out

def behaviour(ids, cq):
    """Between-condition behaviour of single miRNAs on true Cq."""
    wide, comp = [], []
    sg = {g: [f"{g[0]}_{g[1]}_R{r}" for r in REPS] for g in GROUPS}
    for m in ids:
        v = cq.loc[m]
        gmn = np.array([v[sg[g]].mean() for g in GROUPS])
        rng = [v[sg[g]].max() - v[sg[g]].min() for g in GROUPS]
        within = math.sqrt(np.mean([v[sg[g]].var(ddof=1) for g in GROUPS]))
        between = float(np.std(gmn, ddof=1))
        row = {"miRNA_ID": m, "Mean_Cq": v.mean(), "SD_Cq": v.std(ddof=1), "Max_replicate_range": max(rng),
               "Between_cond_SD": between, "Within_cond_SD": within,
               "Between_to_within": between / within if within > 0 else np.nan}
        for g, val in zip(GROUPS, gmn):
            row["mean_" + "_".join(g)] = val
        ch = []
        for ga, gb, name in COMPARISONS:
            a, b = v[sg[ga]].values, v[sg[gb]].values
            chg = -(b.mean() - a.mean()); ch.append(chg)
            comp.append({"miRNA_ID": m, "comparison": name, "log2_change_B_vs_A": chg, "p_welch": welch_p(a, b),
                         "flag_shift_ge_1_cycle": abs(chg) >= CHANGE_FLAG})
        row["Max_abs_change"] = float(np.max(np.abs(ch)))
        row["N_comparisons_shift_ge_1"] = int(np.sum(np.abs(ch) >= CHANGE_FLAG))
        wide.append(row)
    return pd.DataFrame(wide), pd.DataFrame(comp)

# -----------------------------------------------------------------------------
# STEP 1 - LOAD BOTH PLATES (true Cq)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 1 - Load P1 and P2 cleaned data (true Cq)\n" + "=" * 65)
raw = {}
for u in UNITS:
    c, d, r = unit_parts(u)
    for panel in ["P1", "P2"]:
        sid = f"{c}_{d}_{panel}_{r}"
        path = os.path.join(CLEANED_DIR, f"{sid}_cleaned.csv")
        if not os.path.exists(path):
            raise FileNotFoundError(f"Missing file: {path}")
        df = pd.read_csv(path)
        df.columns = [x.strip() for x in df.columns]
        idc = "miRNA ID" if "miRNA ID" in df.columns else "miRNA_ID"
        df = df[[idc, "Cq"]].rename(columns={idc: "miRNA_ID"})
        df["miRNA_ID"] = df["miRNA_ID"].astype(str).str.strip()
        df["Cq"] = pd.to_numeric(df["Cq"], errors="coerce")
        df = df.drop_duplicates("miRNA_ID", keep="first").set_index("miRNA_ID")
        raw[(u, panel)] = df["Cq"]
        print(f"  {sid:28s} {int((df['Cq'] <= CQ_MAX[panel]).sum()):4d} assays with Cq <= {CQ_MAX[panel]}")

def build_cq(calibrate=False):
    """Joint TRUE-Cq matrix: every non-control target on P1 and P2 plus the 3 snRNA refs (P1). Cutoffs applied."""
    cols, panel_of, shifts = {}, {}, {}
    for u in UNITS:
        p1 = raw[(u, "P1")].where(raw[(u, "P1")] <= CQ_MAX["P1"])
        p2 = raw[(u, "P2")].where(raw[(u, "P2")] <= CQ_MAX["P2"])
        shifts[u] = float(raw[(u, "P2")][UNISP3] - raw[(u, "P1")][UNISP3])
        if calibrate:
            p2 = p2 - shifts[u]
        p1t = p1[[i for i in p1.index if (not is_control(i)) or i in REFS]]
        p2t = p2[[i for i in p2.index if not is_control(i)]]
        for i in p1t.index: panel_of[i] = "P1"
        for i in p2t.index: panel_of[i] = "P2"
        joint = pd.concat([p1t, p2t])
        assert not joint.index.duplicated().any(), "target ID present on both plates"
        cols[u] = joint
    return pd.DataFrame(cols)[UNITS], pd.Series(panel_of), pd.Series(shifts)

Q_raw, panel_of, unisp3_shift = build_cq(calibrate=False)
Q_cal, _, _ = build_cq(calibrate=True)
Q_main = Q_cal if USE_UNISP3_CALIBRATION else Q_raw
print(f"\n  Joint features on true Cq: {len(Q_main)} (incl. 3 snRNA refs); "
      f"P1 {int((panel_of.reindex(Q_main.index) == 'P1').sum())}, P2 {int((panel_of.reindex(Q_main.index) == 'P2').sum())}")
print(f"  UniSP3 P2 - P1 per sample: mean {unisp3_shift.mean():+.2f}, "
      f"flagged (> {UNISP3_QC_TOL}): {int((unisp3_shift.abs() > UNISP3_QC_TOL).sum())} of {len(unisp3_shift)}")
print(f"  Main ranking uses UniSP3 calibration: {'ON' if USE_UNISP3_CALIBRATION else 'OFF (QC only)'}")
Q_main.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_trueCq_matrix.csv"))

# -----------------------------------------------------------------------------
# STEP 2 - CANDIDATE ELIGIBILITY FUNNEL
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 2 - Candidate eligibility funnel\n" + "=" * 65)

def eligibility(Q):
    det8 = Q.notna().all(axis=1)
    meanq = Q.mean(axis=1)
    low = meanq > CAND_MAX_MEAN_CQ
    keep_ref = pd.Series(Q.index.isin(REFS), index=Q.index) & det8
    elig = det8 & ((~low) | keep_ref)
    return det8, meanq, low, elig

det8, meanq, lowab, elig = eligibility(Q_main)
funnel = []
for pn in ["P1", "P2"]:
    ids = [i for i in Q_main.index if panel_of[i] == pn and i not in REFS]
    funnel.append({"panel": pn, "assays_on_plate_(non-control)": len(ids),
                   "detected_in_all_8": int(det8[ids].sum()),
                   "dropped_mean_Cq_gt_cutoff": int((det8[ids] & lowab[ids]).sum()),
                   "eligible_candidates": int(elig[ids].sum())})
funnel = pd.DataFrame(funnel)
print(funnel.to_string(index=False))
print(f"  Plus the current refs detected in all 8: {[r for r in REFS if det8.get(r, False)]}")
funnel.to_csv(os.path.join(RESULTS_DIR, "A10_candidate_funnel.csv"), index=False)

# -----------------------------------------------------------------------------
# STEP 3 - POOLS A AND B, GLOBAL MEAN
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 3 - Candidate pools and global mean\n" + "=" * 65)
elig_ids = list(Q_main.index[elig])                       # includes current refs when eligible
cur_ok = [r for r in REFS if r in elig_ids]
glob_mean = Q_main.loc[elig_ids].mean(axis=0)             # per-sample mean true Cq of the complete candidate set
dcq_glob = Q_main.loc[elig_ids].sub(glob_mean, axis=1)
de_pool = run_de(dcq_glob, panel_of, exclude=cur_ok)
de_any = {m: False for m in elig_ids}
for name, de in de_pool.items():
    for m in de.loc[de["log2FC"].abs() >= LOG2FC_THRESH, "miRNA_ID"]:
        de_any[m] = True
de_any = pd.Series(de_any)
poolB_ids = elig_ids
poolA_ids = [m for m in elig_ids if (not de_any[m]) or m in cur_ok]
print(f"  Eligible (Pool B, all eligible + current refs): {len(poolB_ids)}")
print(f"  DE in >= 1 comparison under global-mean normalization (|log2FC| >= {LOG2FC_THRESH}): "
      f"{int(de_any.drop(cur_ok).sum())}")
print(f"  Pool A (non-DE + current refs): {len(poolA_ids)}")
print("  Pool B is the MAIN run (no DE pre-filter, so no circularity); Pool A is the sensitivity run.")

# -----------------------------------------------------------------------------
# STEP 4 - geNorm / NormFinder on true Cq
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 4 - geNorm M, V and NormFinder\n" + "=" * 65)
combB, VB, nfB = rank_pool(Q_main.loc[poolB_ids], REFS)
combA, VA, nfA = rank_pool(Q_main.loc[poolA_ids], REFS)
for comb in (combA, combB):
    comb["panel"] = panel_of.reindex(comb["miRNA_ID"]).values
nB, nA = choose_n_refs(VB), choose_n_refs(VA)
REFS_B = combB.head(nB)["miRNA_ID"].tolist()
REFS_A = combA.head(nA)["miRNA_ID"].tolist()
for lab, comb, Vv in (("Pool B", combB, VB), ("Pool A", combA, VA)):
    print(f"\n  {lab} ({len(comb)} candidates) - geNorm V:")
    for k, v in Vv.items():
        print(f"    {k}: {v:.4f}{'  (< ' + str(V_THRESHOLD) + ')' if v < V_THRESHOLD else ''}")
    print(f"  {lab} - top 10 combined:")
    print(comb.head(10)[["Final_Rank", "miRNA_ID", "panel", "geNorm_M", "NormFinder_Score", "Avg_Rank",
                         "Mean_Cq", "SD_Cq"]].round(3).to_string(index=False))
    print(f"  {lab} - the 3 snRNA refs (of {len(comb)}):")
    print(comb[comb["Current_snRNA_ref"]][["Final_Rank", "miRNA_ID", "geNorm_M", "geNorm_Rank", "NormFinder_Score",
                                           "NormFinder_Rank", "SD_Cq"]].round(3).to_string(index=False))
print(f"\n  Top-ranked by geNorm/NormFinder, Pool B (n = {nB}, BEFORE the split tests): {REFS_B}")
print(f"  Top-ranked by geNorm/NormFinder, Pool A (n = {nA}, BEFORE the split tests): {REFS_A}")
print(f"  Share of the Pool B top {N_TOP_COMPARE} from P1 / P2: "
      f"{int((combB.head(N_TOP_COMPARE)['panel'] == 'P1').sum())} / {int((combB.head(N_TOP_COMPARE)['panel'] == 'P2').sum())}")
combB.round(5).to_csv(os.path.join(RESULTS_DIR, "A10_Ranking_PoolB.csv"), index=False)
combA.round(5).to_csv(os.path.join(RESULTS_DIR, "A10_Ranking_PoolA.csv"), index=False)
pd.DataFrame([{"pool": "B", **VB}, {"pool": "A", **VA}]).round(5).to_csv(os.path.join(RESULTS_DIR, "A10_geNorm_V.csv"), index=False)

# -----------------------------------------------------------------------------
# STEP 5 - VALIDATION 1: split by replicate (biological replicate / run date)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 5 - Validation 1: rank on R1 only and R2 only\n" + "=" * 65)
print("  Replicates are different animals run on different dates, so a candidate that is stable in R1")
print("  AND R2 is stable across biology + run date. Only geNorm M is used (NormFinder needs >= 2 per group).")
QB = Q_main.loc[poolB_ids]
NB = len(poolB_ids)

def m_only(Q, cols):
    rk = genorm_rank(Q[cols])
    return pd.Series({g: m for g, m in rk}), pd.Series({g: i + 1 for i, (g, _) in enumerate(rk)})

splits = {"R1": [u for u in UNITS if u.endswith("_R1")], "R2": [u for u in UNITS if u.endswith("_R2")],
          "cDC1": [u for u in UNITS if u.startswith("CD103")], "cDC2": [u for u in UNITS if u.startswith("CD172")]}
M_split, R_split = {}, {}
for k, cols in splits.items():
    M_split[k], R_split[k] = m_only(QB, cols)
M_all = pd.Series(dict(zip(combB["miRNA_ID"], combB["geNorm_M"])))
R_all = pd.Series(dict(zip(combB["miRNA_ID"], combB["Avg_Rank"].rank(method="first"))))

def split_report(a, b):
    ids = list(QB.index)
    rho = spearman(M_split[a].reindex(ids).values, M_split[b].reindex(ids).values)
    ta = set(R_split[a][R_split[a] <= N_TOP_COMPARE].index); tb = set(R_split[b][R_split[b] <= N_TOP_COMPARE].index)
    selA = R_split[a].sort_values().index[:nB]; selB = R_split[b].sort_values().index[:nB]
    return {"split_A": a, "split_B": b, "spearman_M": rho, f"top{N_TOP_COMPARE}_overlap": len(ta & tb),
            f"{a}_top{nB}_rank_in_{b}": ", ".join(f"{g}:{int(R_split[b][g])}" for g in selA),
            f"{b}_top{nB}_rank_in_{a}": ", ".join(f"{g}:{int(R_split[a][g])}" for g in selB)}

val_rows = [split_report("R1", "R2")]
r = val_rows[0]
print(f"  R1 vs R2: Spearman of geNorm M over {NB} candidates = {r['spearman_M']:.3f}; "
      f"top-{N_TOP_COMPARE} overlap = {r[f'top{N_TOP_COMPARE}_overlap']}")
print(f"    top-{nB} picked on R1, their rank in R2 (of {NB}): {r[f'R1_top{nB}_rank_in_R2']}")
print(f"    top-{nB} picked on R2, their rank in R1 (of {NB}): {r[f'R2_top{nB}_rank_in_R1']}")
print("  snRNA refs, rank of M (of %d): " % NB + "; ".join(
    f"{g}: all {int(R_all[g])}, R1 {int(R_split['R1'][g])}, R2 {int(R_split['R2'][g])}" for g in cur_ok))

# -----------------------------------------------------------------------------
# STEP 6 - VALIDATION 2: split by cell type, and UniSP3-calibration sensitivity
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 6 - Validation 2: cDC1 only vs cDC2 only, and UniSP3 sensitivity\n" + "=" * 65)
val_rows.append(split_report("cDC1", "cDC2"))
r = val_rows[-1]
print(f"  cDC1 vs cDC2: Spearman of geNorm M = {r['spearman_M']:.3f}; top-{N_TOP_COMPARE} overlap = {r[f'top{N_TOP_COMPARE}_overlap']}")
print(f"    top-{nB} picked in cDC1, their rank in cDC2: {r[f'cDC1_top{nB}_rank_in_cDC2']}")
print(f"    top-{nB} picked in cDC2, their rank in cDC1: {r[f'cDC2_top{nB}_rank_in_cDC1']}")

Q_alt = Q_raw if USE_UNISP3_CALIBRATION else Q_cal
rk_alt = genorm_rank(Q_alt.loc[poolB_ids])
M_split["UniSP3_alt"] = pd.Series({g: m for g, m in rk_alt})
R_split["UniSP3_alt"] = pd.Series({g: i + 1 for i, (g, _) in enumerate(rk_alt)})
rho_u = spearman(M_all.reindex(QB.index).values, M_split["UniSP3_alt"].reindex(QB.index).values)
top_main = set(combB.head(N_TOP_COMPARE)["miRNA_ID"]); top_alt = set(R_split["UniSP3_alt"][R_split["UniSP3_alt"] <= N_TOP_COMPARE].index)
print(f"  UniSP3 {'raw' if USE_UNISP3_CALIBRATION else 'calibrated'} vs main: Spearman of geNorm M = {rho_u:.3f}; "
      f"top-{N_TOP_COMPARE} overlap = {len(top_main & top_alt)}")
val_rows.append({"split_A": "main", "split_B": "UniSP3_alt", "spearman_M": rho_u,
                 f"top{N_TOP_COMPARE}_overlap": len(top_main & top_alt)})
pd.DataFrame(val_rows).round(4).to_csv(os.path.join(RESULTS_DIR, "A10_Validation_Splits_Summary.csv"), index=False)

# per-candidate split table
split_tab = pd.DataFrame({"miRNA_ID": poolB_ids, "panel": panel_of.reindex(poolB_ids).values,
                          "M_all": M_all.reindex(poolB_ids).values,
                          "Rank_all": pd.Series(M_all).rank(method="first").reindex(poolB_ids).values})
for k in ["R1", "R2", "cDC1", "cDC2", "UniSP3_alt"]:
    split_tab[f"M_{k}"] = M_split[k].reindex(poolB_ids).values
    split_tab[f"Rank_{k}"] = R_split[k].reindex(poolB_ids).values
split_tab["Worst_split_rank"] = split_tab[[f"Rank_{k}" for k in ["R1", "R2", "cDC1", "cDC2"]]].max(axis=1)
split_tab["Top_fraction_all_splits"] = split_tab["Worst_split_rank"] <= VALID_TOP_FRAC * NB

# -----------------------------------------------------------------------------
# STEP 7 - BETWEEN-CONDITION BEHAVIOUR + VALIDATION VERDICT
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 7 - Between-condition behaviour and validation verdict\n" + "=" * 65)
beh_wide, beh_comp = behaviour(poolB_ids, Q_main)
verdict = combB.merge(beh_wide[["miRNA_ID", "Between_cond_SD", "Within_cond_SD", "Between_to_within",
                                "Max_abs_change", "N_comparisons_shift_ge_1", "Max_replicate_range"]], on="miRNA_ID") \
               .merge(split_tab[["miRNA_ID", "Rank_R1", "Rank_R2", "Rank_cDC1", "Rank_cDC2", "Worst_split_rank",
                                 "Top_fraction_all_splits"]], on="miRNA_ID")
verdict["M_ok"] = verdict["geNorm_M"] < M_FLAG
verdict["No_cycle_shift"] = verdict["N_comparisons_shift_ge_1"] == 0
verdict["Validated"] = verdict["M_ok"] & verdict["No_cycle_shift"] & verdict["Top_fraction_all_splits"]
verdict = verdict.sort_values("Final_Rank").reset_index(drop=True)
verdict.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_Validation_Verdict_PoolB.csv"), index=False)
beh_comp.round(5).to_csv(os.path.join(RESULTS_DIR, "A10_Behaviour_Comparisons_PoolB.csv"), index=False)
n_val = int(verdict["Validated"].sum())
print(f"  Pool B candidates passing ALL tests (M < {M_FLAG}, no >= {CHANGE_FLAG}-cycle shift, top {int(VALID_TOP_FRAC*100)}% in "
      f"R1, R2, cDC1 and cDC2): {n_val} of {len(verdict)}")
print(f"  Rough chance expectation if the four splits were independent: {len(verdict) * VALID_TOP_FRAC ** 4:.1f} candidates "
      f"(the splits share samples, so this is only a guide)")
show = verdict[verdict["Validated"]].head(12)
print(show[["Final_Rank", "miRNA_ID", "panel", "geNorm_M", "NormFinder_Score", "Worst_split_rank", "Max_abs_change"]]
      .round(3).to_string(index=False))
print("\n  The three snRNA refs on the same tests:")
print(verdict[verdict["Current_snRNA_ref"]][["Final_Rank", "miRNA_ID", "geNorm_M", "Worst_split_rank", "Max_abs_change",
                                             "M_ok", "No_cycle_shift", "Top_fraction_all_splits", "Validated"]]
      .round(3).to_string(index=False))

def pick_validated(comb, n):
    ok = set(verdict.loc[verdict["Validated"], "miRNA_ID"])
    sel = [m for m in comb["miRNA_ID"] if m in ok and m not in REFS][:n]
    if len(sel) < n:
        print(f"  [WARN] only {len(sel)} validated candidates available for n = {n}")
    return sel

VAL_B = pick_validated(combB, nB)
VAL_A = pick_validated(combA, nA)
print(f"\n  S2 references (best validated, Pool B, n = {nB}): {VAL_B}")
print(f"  S3 references (best validated, Pool A, n = {nA}): {VAL_A}")
if not VAL_B:
    raise SystemExit("No validated candidate - relax VALID_TOP_FRAC or CAND_MAX_MEAN_CQ and rerun.")

# -----------------------------------------------------------------------------
# STEP 8 - NORMALIZATION SCHEMES (all on true Cq of the same joint matrix)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 8 - Four normalization schemes\n" + "=" * 65)
ref_sets = {"S1_snRNA": cur_ok, "S2_Validated_PoolB": VAL_B, "S3_Validated_PoolA": VAL_A, "S4_GlobalMean": []}
offsets = {"S1_snRNA": Q_main.loc[cur_ok].mean(axis=0),
           "S2_Validated_PoolB": Q_main.loc[VAL_B].mean(axis=0),
           "S3_Validated_PoolA": Q_main.loc[VAL_A].mean(axis=0),
           "S4_GlobalMean": glob_mean}
for s_ in SCHEMES:
    print(f"  {SCHEME_LABEL[s_]:28s} offset = mean Cq of "
          f"{ref_sets[s_] if ref_sets[s_] else f'{len(elig_ids)} eligible candidates (detected in all 8)'}")
dcq = {s_: Q_main.sub(offsets[s_], axis=1) for s_ in SCHEMES}
for s_ in SCHEMES:
    dcq[s_].round(4).to_csv(os.path.join(RESULTS_DIR, f"A10_delta_Cq_matrix_{s_}.csv"))
for u in UNITS:       # normalized per-sample files for the main validated scheme (S2)
    out = pd.DataFrame({"miRNA_ID": Q_main.index, "panel": panel_of.reindex(Q_main.index).values,
                        "Cq": Q_main[u].values, "delta_Cq_S2": dcq["S2_Validated_PoolB"][u].values}).dropna(subset=["Cq"])
    out.to_csv(os.path.join(NORM_DIR, f"{u}_normalized_A10_S2.csv"), index=False)

off_df = pd.DataFrame(offsets)
off_c = off_df - off_df.mean()
print("\n  Per-sample offset (the number subtracted from every Cq), centred on its own mean:")
print(off_c.round(2).to_string())
print("\n  Correlation between the schemes' offsets over the 8 samples:")
print(off_df.corr().round(3).to_string())
print("\n  SD of the offset across samples (smaller = steadier yardstick):")
print(off_df.std(ddof=1).round(3).to_string())
off_df.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_scheme_offsets.csv"))

# -----------------------------------------------------------------------------
# STEP 9 - DIFFERENTIAL EXPRESSION UNDER EACH SCHEME + COMPARISON WITH APPROACH 9
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 9 - Differential expression per scheme\n" + "=" * 65)
de_s, summ = {}, []
for s_ in SCHEMES:
    excl = ref_sets[s_] if s_ != "S4_GlobalMean" else []
    de_s[s_] = run_de(dcq[s_], panel_of, exclude=excl)
    for name, de in de_s[s_].items():
        sg = de[de["significant"]]
        summ.append({"scheme": s_, "comparison": name, "n_tested": len(de), "n_sig": len(sg),
                     "n_up": int((sg["log2FC"] > 0).sum()), "n_down": int((sg["log2FC"] < 0).sum()),
                     "n_P1_sig": int((sg["panel"] == "P1").sum()), "n_P2_sig": int((sg["panel"] == "P2").sum()),
                     "n_BH_lt_0.05": int((de["p_BH"] < 0.05).sum()), "min_p_BH": float(de["p_BH"].min()),
                     "frac_log2FC_neg": float((de["log2FC"] < 0).mean())})
        de.round(5).to_csv(os.path.join(RESULTS_DIR, f"{name}_DE_A10_{s_}.csv"), index=False)
summ = pd.DataFrame(summ)
summ.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_DE_scheme_summary.csv"), index=False)
for s_ in SCHEMES:
    print(f"\n  {SCHEME_LABEL[s_]}")
    for name in de_s[s_]:
        r = summ[(summ.scheme == s_) & (summ.comparison == name)].iloc[0]
        print(f"    {COMP_SHORT[name]:22s}: {int(r.n_tested):4d} tested, {int(r.n_sig):3d} sig "
              f"({int(r.n_up)} up / {int(r.n_down)} down)  BH<0.05: {int(r['n_BH_lt_0.05'])}  frac log2FC<0: {r.frac_log2FC_neg:.2f}")

# check S1 against the Approach 9 output
if os.path.exists(A9_DE_FILE):
    a9 = pd.read_csv(A9_DE_FILE)
    mx = 0.0
    for name in de_s["S1_snRNA"]:
        m_ = de_s["S1_snRNA"][name].merge(a9[a9.comparison == name][["miRNA_ID", "log2FC"]], on="miRNA_ID", suffixes=("", "_A9"))
        mx = max(mx, float((m_["log2FC"] - m_["log2FC_A9"]).abs().max()))
    print(f"\n  Check: S1 reproduces Approach 9 (max |log2FC difference| over all comparisons = {mx:.5f})")
else:
    print("\n  [note] A9 results file not found - S1 vs Approach 9 reproduction check skipped")

# agreement with S1
agree = []
for s_ in SCHEMES[1:]:
    for name in de_s[s_]:
        a, b = de_s["S1_snRNA"][name], de_s[s_][name]
        common = sorted(set(a.miRNA_ID) & set(b.miRNA_ID))
        aa, bb = a.set_index("miRNA_ID").loc[common], b.set_index("miRNA_ID").loc[common]
        sa, sb = set(aa.index[aa.significant]), set(bb.index[bb.significant])
        agree.append({"scheme": s_, "comparison": name, "n_common_features": len(common),
                      "median_log2FC_shift_vs_S1": float((bb.log2FC - aa.log2FC).median()),
                      "SD_of_log2FC_shift": float((bb.log2FC - aa.log2FC).std()),
                      "p_value_spearman_vs_S1": spearman(aa.p_value.values, bb.p_value.values),
                      "hits_S1": len(sa), "hits_scheme": len(sb), "hits_shared": len(sa & sb),
                      "jaccard": len(sa & sb) / len(sa | sb) if (sa | sb) else np.nan})
agree = pd.DataFrame(agree)
agree.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_agreement_with_S1.csv"), index=False)
print("\n  Agreement with the snRNA scheme (S1) on features tested in both:")
print("  (A global offset moves every log2FC of a comparison by the SAME amount, so the shift is a constant: SD ~ 0.)")
print(agree[["scheme", "comparison", "median_log2FC_shift_vs_S1", "SD_of_log2FC_shift", "p_value_spearman_vs_S1", "hits_S1", "hits_scheme",
             "hits_shared", "jaccard"]].round(3).to_string(index=False))

# hits significant under all four schemes
robust = []
for name in COMP_SHORT:
    sets = [set(de_s[s_][name].query("significant").miRNA_ID) for s_ in SCHEMES]
    for m in sorted(set.intersection(*sets)):
        row = {"comparison": name, "miRNA_ID": m, "panel": panel_of.get(m, "")}
        for s_ in SCHEMES:
            row[f"log2FC_{s_}"] = float(de_s[s_][name].set_index("miRNA_ID").loc[m, "log2FC"])
            row[f"p_{s_}"] = float(de_s[s_][name].set_index("miRNA_ID").loc[m, "p_value"])
        robust.append(row)
robust = pd.DataFrame(robust)
robust.round(5).to_csv(os.path.join(RESULTS_DIR, "A10_hits_in_all_schemes.csv"), index=False)
print(f"\n  Hits significant under ALL four schemes: {len(robust)} rows ({robust['miRNA_ID'].nunique() if len(robust) else 0} unique miRNAs)")
if len(robust):
    print(robust.groupby("comparison").size().to_string())

# -----------------------------------------------------------------------------
# STEP 10 - PCA UNDER EACH SCHEME
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 10 - PCA under each scheme\n" + "=" * 65)
all_refs = set(sum(ref_sets.values(), [])) | set(REFS)
pca_feats = [m for m in Q_main.index if Q_main.loc[m].notna().all() and m not in all_refs]
print(f"  Features without missing values and not used as a reference in any scheme: {len(pca_feats)}")
pca_res = {}
raw_sc, raw_ve = pca_svd(Q_main.loc[pca_feats].T.values, scale=True)
print(f"  Raw true Cq: PC1 {raw_ve[0]*100:.1f}%, PC2 {raw_ve[1]*100:.1f}%; "
      f"|corr(PC1, global-mean offset)| = {abs(np.corrcoef(raw_sc[:, 0], glob_mean.values)[0, 1]):.3f}")
for s_ in SCHEMES:
    sc, ve = pca_svd(dcq[s_].loc[pca_feats].T.values, scale=True)
    pca_res[s_] = (sc, ve)
    print(f"  {SCHEME_LABEL[s_]:28s}: PC1 {ve[0]*100:5.1f}%, PC2 {ve[1]*100:5.1f}%, PC3 {ve[2]*100:5.1f}%; "
          f"|corr(PC1, offset)| = {abs(np.corrcoef(sc[:, 0], offsets[s_].values)[0, 1]):.3f}")
pd.DataFrame({s_: pca_res[s_][1][:5] for s_ in SCHEMES}).round(4).to_csv(os.path.join(RESULTS_DIR, "A10_PCA_variance.csv"))

# -----------------------------------------------------------------------------
# STEP 11 - PLOTS (white background, 150 dpi)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 11 - Plots\n" + "=" * 65)
SN_COL, VAL_COL, GREY = "#C62828", "#2E7D32", "#B0BEC5"
sel_B = set(VAL_B)

# 1. candidate funnel
fig, ax = plt.subplots(figsize=(7, 4.5))
x = np.arange(len(funnel)); w = 0.26
ax.bar(x - w, funnel["assays_on_plate_(non-control)"], w, color="#90A4AE", label="assays on plate")
ax.bar(x, funnel["detected_in_all_8"], w, color="#42A5F5", label="detected in all 8 samples")
ax.bar(x + w, funnel["eligible_candidates"], w, color="#1565C0", label=f"eligible (mean Cq <= {CAND_MAX_MEAN_CQ:g})")
for i, r in funnel.iterrows():
    for off, col in zip([-w, 0, w], ["assays_on_plate_(non-control)", "detected_in_all_8", "eligible_candidates"]):
        ax.text(i + off, r[col] + 4, int(r[col]), ha="center", fontsize=8)
ax.set_xticks(x); ax.set_xticklabels(funnel["panel"]); ax.set_ylabel("number of miRNAs")
ax.set_title("Candidate eligibility funnel"); ax.legend(frameon=False, fontsize=8)
savefig(fig, "A10_01_candidate_funnel.png")

# 2. geNorm M, top 30 of Pool B plus the snRNA refs
top = combB.head(TOP_N_PLOT)
sn = combB[combB["Current_snRNA_ref"]]
show = pd.concat([top, sn]).drop_duplicates("miRNA_ID")
fig, ax = plt.subplots(figsize=(8, 0.28 * len(show) + 1.5))
cols = [SN_COL if r.Current_snRNA_ref else (VAL_COL if r.miRNA_ID in sel_B else PANEL_COL[r.panel]) for r in show.itertuples()]
ax.barh(range(len(show)), show["geNorm_M"], color=cols)
ax.set_yticks(range(len(show)))
ax.set_yticklabels([f"{r.Final_Rank}. {r.miRNA_ID}" for r in show.itertuples()], fontsize=7)
ax.invert_yaxis(); ax.axvline(M_FLAG, color="k", ls="--", lw=0.8)
ax.set_xlabel("geNorm M (lower = more stable)")
ax.set_title(f"Pool B ({len(combB)} candidates): top {TOP_N_PLOT} by combined rank + snRNA refs\n"
             "blue = P1, orange = P2, green = S2 references, red = snRNA refs", fontsize=9)
savefig(fig, "A10_02_geNorm_M_PoolB.png")

# 3. V plot
fig, ax = plt.subplots(figsize=(6.5, 4))
ax.plot(range(len(VB)), list(VB.values()), "o-", color=SCHEME_COL["S2_Validated_PoolB"], label="Pool B")
ax.plot(range(len(VA)), list(VA.values()), "s--", color=SCHEME_COL["S3_Validated_PoolA"], label="Pool A")
ax.axhline(V_THRESHOLD, color="k", ls=":", lw=0.8)
ax.set_xticks(range(len(VB))); ax.set_xticklabels(list(VB.keys()), rotation=45, fontsize=8)
ax.set_ylabel("pairwise variation V"); ax.set_title("geNorm V: how many references?"); ax.legend(frameon=False)
savefig(fig, "A10_03_geNorm_V.png")

# 4. M vs mean Cq
fig, ax = plt.subplots(figsize=(7.5, 5))
for pn in ["P1", "P2"]:
    s = combB[combB["panel"] == pn]
    ax.scatter(s["Mean_Cq"], s["geNorm_M"], s=14, color=PANEL_COL[pn], alpha=0.65, label=f"{pn} candidates")
s = combB[combB["Current_snRNA_ref"]]
ax.scatter(s["Mean_Cq"], s["geNorm_M"], s=70, marker="*", color=SN_COL, label="snRNA refs (A9)", zorder=5)
for r in s.itertuples(): ax.annotate(r.miRNA_ID, (r.Mean_Cq, r.geNorm_M), fontsize=7, xytext=(4, 4), textcoords="offset points")
s = combB[combB["miRNA_ID"].isin(sel_B)]
ax.scatter(s["Mean_Cq"], s["geNorm_M"], s=70, marker="D", color=VAL_COL, label="S2 references", zorder=5)
for r in s.itertuples(): ax.annotate(r.miRNA_ID, (r.Mean_Cq, r.geNorm_M), fontsize=7, xytext=(4, 4), textcoords="offset points")
ax.axhline(M_FLAG, color="k", ls="--", lw=0.8)
ax.set_xlabel("mean true Cq"); ax.set_ylabel("geNorm M"); ax.set_title("Stability vs abundance (Pool B)"); ax.legend(frameon=False, fontsize=8)
savefig(fig, "A10_04_M_vs_meanCq.png")

# 5-6. split-half M scatters
def split_scatter(a, b, fname, ttl):
    fig, ax = plt.subplots(figsize=(6, 5.5))
    ok = split_tab["miRNA_ID"].isin(verdict.loc[verdict["Validated"], "miRNA_ID"])
    ax.scatter(split_tab[f"M_{a}"], split_tab[f"M_{b}"], s=12, color=GREY)
    ax.scatter(split_tab.loc[ok, f"M_{a}"], split_tab.loc[ok, f"M_{b}"], s=30, color=VAL_COL, label="validated")
    s = split_tab[split_tab["miRNA_ID"].isin(cur_ok)]
    ax.scatter(s[f"M_{a}"], s[f"M_{b}"], s=70, marker="*", color=SN_COL, label="snRNA refs", zorder=5)
    s = split_tab[split_tab["miRNA_ID"].isin(combB.head(nB)["miRNA_ID"])]
    ax.scatter(s[f"M_{a}"], s[f"M_{b}"], s=50, marker="D", color="#1565C0", label=f"Pool B top {nB} (all samples)", zorder=5)
    lim = [0, max(split_tab[f"M_{a}"].max(), split_tab[f"M_{b}"].max()) * 1.03]
    ax.plot(lim, lim, "k:", lw=0.8)
    ax.set_xlabel(f"geNorm M, {a} only"); ax.set_ylabel(f"geNorm M, {b} only")
    ax.set_title(ttl); ax.legend(frameon=False, fontsize=8)
    savefig(fig, fname)
split_scatter("R1", "R2", "A10_05_split_R1_vs_R2.png", "Validation 1: M in replicate 1 vs replicate 2")
split_scatter("cDC1", "cDC2", "A10_06_split_cDC1_vs_cDC2.png", "Validation 2: M in cDC1 vs cDC2")

# 7. by-condition behaviour
vshow = list(dict.fromkeys(VAL_B + verdict.loc[verdict["Validated"], "miRNA_ID"].tolist()))[:N_TOP_SHOW] + cur_ok
bw, _ = behaviour(vshow, Q_main)
fig, ax = plt.subplots(figsize=(8, 5))
xl = [f"{'cDC1' if c == 'CD103' else 'cDC2'}\n{d}" for c, d in GROUPS]
for r in bw.itertuples():
    ys = [getattr(r, "mean_" + "_".join(g)) for g in GROUPS]
    is_sn = r.miRNA_ID in cur_ok
    ax.plot(range(4), ys, "o--" if is_sn else "o-", color=SN_COL if is_sn else None, lw=1.4, label=r.miRNA_ID)
ax.set_xticks(range(4)); ax.set_xticklabels(xl); ax.set_ylabel("mean true Cq (2 replicates)")
ax.set_title("Raw Cq of validated candidates (solid) and snRNA refs (dashed) across the four groups")
ax.legend(frameon=False, fontsize=7, ncol=2)
savefig(fig, "A10_07_behaviour_by_condition.png")

# 8. scheme offsets
fig, ax = plt.subplots(figsize=(8, 4.5))
for s_ in SCHEMES:
    ax.plot(range(len(UNITS)), off_c[s_].values, "o-", color=SCHEME_COL[s_], label=SCHEME_LABEL[s_], alpha=0.85)
ax.axhline(0, color="k", lw=0.6)
ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([unit_label(u) for u in UNITS], rotation=45, ha="right", fontsize=8)
ax.set_ylabel("offset, centred (cycles)"); ax.set_title("What each scheme subtracts from every Cq in a sample"); ax.legend(frameon=False, fontsize=8)
savefig(fig, "A10_08_scheme_offsets.png")

# 9. hits per scheme
fig, ax = plt.subplots(figsize=(9, 4.5))
cn = list(COMP_SHORT); w = 0.2
for k, s_ in enumerate(SCHEMES):
    v = [int(summ[(summ.scheme == s_) & (summ.comparison == c)]["n_sig"].iloc[0]) for c in cn]
    ax.bar(np.arange(len(cn)) + (k - 1.5) * w, v, w, color=SCHEME_COL[s_], label=SCHEME_LABEL[s_])
    for xi, vi in zip(np.arange(len(cn)) + (k - 1.5) * w, v): ax.text(xi, vi + 0.3, vi, ha="center", fontsize=7)
ax.set_xticks(range(len(cn))); ax.set_xticklabels([COMP_SHORT[c] for c in cn], fontsize=8)
ax.set_ylabel(f"hits (|log2FC| >= {LOG2FC_THRESH:g}, p < {P_THRESH:g})"); ax.set_title("Exploratory hits per normalization scheme (n = 2)")
ax.legend(frameon=False, fontsize=8)
savefig(fig, "A10_09_hits_per_scheme.png")

# 10. PCA, 4 schemes
fig, axes = plt.subplots(2, 2, figsize=(11, 9))
for ax, s_ in zip(axes.ravel(), SCHEMES):
    sc, ve = pca_res[s_]
    for k, u in enumerate(UNITS):
        c, d, r_ = unit_parts(u)
        ax.scatter(sc[k, 0], sc[k, 1], s=90, color=GROUP_COL[(c, d)], marker="o" if str(r_).endswith("1") else "s", edgecolor="k", lw=0.5)
        ax.annotate(str(r_), (sc[k, 0], sc[k, 1]), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)")
    ax.set_title(SCHEME_LABEL[s_], fontsize=10, color=SCHEME_COL[s_]); ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
hand = [plt.Line2D([], [], marker="o", ls="", color=GROUP_COL[g], label=f"{'cDC1' if g[0] == 'CD103' else 'cDC2'} {g[1]}") for g in GROUPS]
fig.legend(handles=hand, loc="lower center", ncol=4, frameon=False)
fig.suptitle(f"PCA of the joint panel under each scheme ({len(pca_feats)} features)")
savefig(fig, "A10_10_PCA_by_scheme.png")

# 11. volcano, S2
fig, axes = plt.subplots(2, 2, figsize=(11, 9))
for ax, (name, de) in zip(axes.ravel(), de_s["S2_Validated_PoolB"].items()):
    nl = -np.log10(de["p_value"].clip(lower=1e-12)); sg = de["significant"]
    ax.scatter(de["log2FC"][~sg], nl[~sg], s=9, color=GREY)
    ax.scatter(de["log2FC"][sg], nl[sg], s=22, color=SCHEME_COL["S2_Validated_PoolB"])
    for r, y in zip(de[sg].itertuples(), nl[sg]): ax.annotate(r.miRNA_ID.replace("hsa-", ""), (r.log2FC, y), fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.axvline(LOG2FC_THRESH, color="k", ls=":", lw=0.7); ax.axvline(-LOG2FC_THRESH, color="k", ls=":", lw=0.7)
    ax.axhline(-np.log10(P_THRESH), color="k", ls=":", lw=0.7)
    ax.set_xlabel("log2FC (positive = higher in group B)"); ax.set_ylabel("-log10 p (Welch, unpaired)")
    ax.set_title(f"{COMP_SHORT[name]}  ({int(sg.sum())} hits)", fontsize=10)
fig.suptitle(f"S2 volcano ({SCHEME_LABEL['S2_Validated_PoolB']}: {', '.join(VAL_B)}); exploratory, n = 2; no BH < 0.05")
savefig(fig, "A10_11_volcano_S2.png")

# 12. S2 vs S1 log2FC
fig, axes = plt.subplots(2, 2, figsize=(10, 9))
for ax, name in zip(axes.ravel(), COMP_SHORT):
    a = de_s["S1_snRNA"][name].set_index("miRNA_ID"); b = de_s["S2_Validated_PoolB"][name].set_index("miRNA_ID")
    cm = a.index.intersection(b.index)
    ax.scatter(a.loc[cm, "log2FC"], b.loc[cm, "log2FC"], s=10, color="#546E7A")
    lim = [min(a.loc[cm, "log2FC"].min(), b.loc[cm, "log2FC"].min()) - 0.3, max(a.loc[cm, "log2FC"].max(), b.loc[cm, "log2FC"].max()) + 0.3]
    ax.plot(lim, lim, "k:", lw=0.8); ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
    sh = float((b.loc[cm, "log2FC"] - a.loc[cm, "log2FC"]).median())
    ax.set_title(f"{COMP_SHORT[name]}: median shift {sh:+.2f}", fontsize=10)
    ax.set_xlabel("log2FC, S1 snRNA refs"); ax.set_ylabel("log2FC, S2 validated refs")
fig.suptitle("Changing the normalizer shifts every log2FC of a comparison by the same constant")
savefig(fig, "A10_12_log2FC_S2_vs_S1.png")

# -----------------------------------------------------------------------------
# STEP 12 - EXCEL WITH LIVE FORMULAS
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 12 - Excel workbook\n" + "=" * 65)
HFILL = PatternFill("solid", fgColor="1F3864"); HFONT = Font(bold=True, color="FFFFFF")
YEL = PatternFill("solid", fgColor="FFF2CC"); thin = Side(style="thin", color="BFBFBF")
def header(ws, row, ncol):
    for c in range(1, ncol + 1):
        cell = ws.cell(row=row, column=c); cell.fill = HFILL; cell.font = HFONT
        cell.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
def widths(ws, w):
    for i, x in enumerate(w, 1): ws.column_dimensions[ws.cell(row=1, column=i).column_letter].width = x
def put_df(ws, df, r0=1):
    for j, c in enumerate(df.columns, 1): ws.cell(row=r0, column=j, value=c)
    header(ws, r0, len(df.columns))
    for i, row in enumerate(df.itertuples(index=False), r0 + 1):
        for j, v in enumerate(row, 1):
            if isinstance(v, (np.floating, float)): v = None if np.isnan(v) else float(v)
            elif isinstance(v, (np.integer,)): v = int(v)
            elif isinstance(v, (np.bool_,)): v = bool(v)
            ws.cell(row=i, column=j, value=v)

wb = Workbook()
ov = wb.active; ov.title = "Overview"
ov["A1"] = "Approach 10 - every miRNA on the joint panel tested as a normalization candidate (true Cq)"; ov["A1"].font = Font(bold=True, size=13)
ov["A3"] = "Inputs (yellow cells drive the formulas in the other sheets)"; ov["A3"].font = Font(bold=True)
inputs = [("log2FC threshold (abs)", LOG2FC_THRESH), ("p-value threshold", P_THRESH), ("geNorm M flag", M_FLAG),
          ("Top fraction required in every split", VALID_TOP_FRAC), ("Candidates in Pool B", None)]
for k, (lab, val) in enumerate(inputs, 4):
    ov.cell(row=k, column=1, value=lab)
    c = ov.cell(row=k, column=2, value=val if val is not None else "=COUNTA(Ranking_PoolB!B2:B%d)" % (len(combB) + 1))
    if val is not None: c.fill = YEL
rowt = 11
ov.cell(row=rowt, column=1, value="Run summary (sandbox values are labelled in the report, not here)").font = Font(bold=True)
facts = [("S1 references (snRNA)", ", ".join(cur_ok)), ("S2 references (validated, Pool B)", ", ".join(VAL_B)),
         ("S3 references (validated, Pool A)", ", ".join(VAL_A)), ("Number of references used (n)", f"B {nB}, A {nA}"),
         ("UniSP3 P2-P1 mean (cycles)", round(float(unisp3_shift.mean()), 3)),
         ("Uses UniSP3 calibration in main run", str(USE_UNISP3_CALIBRATION))]
for k, (a_, b_) in enumerate(facts, rowt + 1):
    ov.cell(row=k, column=1, value=a_); ov.cell(row=k, column=2, value=b_)
ov.cell(row=rowt + 8, column=1, value="Sheets").font = Font(bold=True)
for k, t in enumerate(["Ranking_PoolB: geNorm / NormFinder ranks; Avg_Rank is a live formula",
                       "Verdict_PoolB: validation tests; M_ok / No_shift / Top_fraction / Validated are live formulas",
                       "Scheme_Offsets: what each scheme subtracts per sample",
                       "DE_long: every DE row for all four schemes; Significant is a live formula",
                       "Scheme_Summary: COUNTIFS over DE_long (changes when you change the yellow thresholds)",
                       "Funnel / Splits_Summary: eligibility counts and split-half statistics"], rowt + 9):
    ov.cell(row=k, column=1, value=t)
widths(ov, [46, 60])

ws = wb.create_sheet("Ranking_PoolB")
cols_ = ["Final_Rank", "miRNA_ID", "panel", "geNorm_M", "geNorm_Rank", "NormFinder_Score", "NormFinder_Rank", "Mean_Cq", "SD_Cq", "Avg_Rank", "Current_snRNA_ref"]
put_df(ws, combB[cols_].assign(Avg_Rank=np.nan))
for i in range(2, len(combB) + 2):
    ws.cell(row=i, column=10, value=f"=AVERAGE(E{i},G{i})")
    for c in (4, 6, 8, 9): ws.cell(row=i, column=c).number_format = "0.000"
    ws.cell(row=i, column=10).number_format = "0.0"
    if ws.cell(row=i, column=11).value: 
        for c in range(1, 12): ws.cell(row=i, column=c).fill = PatternFill("solid", fgColor="FDE0DC")
ws.freeze_panes = "C2"; widths(ws, [10, 20, 8, 10, 11, 14, 14, 10, 10, 10, 14])

ws = wb.create_sheet("Verdict_PoolB")
vc = ["Final_Rank", "miRNA_ID", "panel", "geNorm_M", "N_comparisons_shift_ge_1", "Worst_split_rank", "Rank_R1", "Rank_R2", "Rank_cDC1", "Rank_cDC2",
      "Max_abs_change", "Between_to_within", "Current_snRNA_ref"]
put_df(ws, verdict[vc])
nxt = len(vc) + 1
for j, h in enumerate(["M_ok", "No_cycle_shift", "Top_fraction_all_splits", "Validated"], nxt):
    ws.cell(row=1, column=j, value=h)
header(ws, 1, nxt + 3)
for i in range(2, len(verdict) + 2):
    ws.cell(row=i, column=nxt, value=f"=D{i}<Overview!$B$6")
    ws.cell(row=i, column=nxt + 1, value=f"=E{i}=0")
    ws.cell(row=i, column=nxt + 2, value=f"=F{i}<=Overview!$B$7*Overview!$B$8")
    ws.cell(row=i, column=nxt + 3, value=f"=AND({ws.cell(row=i, column=nxt).coordinate},{ws.cell(row=i, column=nxt+1).coordinate},{ws.cell(row=i, column=nxt+2).coordinate})")
    for c in (4, 11, 12): ws.cell(row=i, column=c).number_format = "0.000"
ws.freeze_panes = "C2"; widths(ws, [10, 20, 8, 10, 14, 12, 9, 9, 10, 10, 12, 12, 14, 8, 12, 14, 10])

ws = wb.create_sheet("Scheme_Offsets")
put_df(ws, off_df.reset_index().rename(columns={"index": "sample"}))
r0 = len(off_df) + 3
ws.cell(row=r0, column=1, value="SD across samples (live)")
for j in range(2, 2 + len(SCHEMES)):
    L = ws.cell(row=1, column=j).column_letter
    ws.cell(row=r0, column=j, value=f"=STDEV({L}2:{L}{len(off_df)+1})").number_format = "0.000"
widths(ws, [20, 14, 20, 20, 16])

de_all = pd.concat([de.assign(scheme=s_, comparison=n) for s_ in SCHEMES for n, de in de_s[s_].items()], ignore_index=True)
de_all = de_all[["scheme", "comparison", "miRNA_ID", "panel", "log2FC", "p_value", "p_BH"]]
ws = wb.create_sheet("DE_long")
put_df(ws, de_all)
ws.cell(row=1, column=8, value="Significant"); header(ws, 1, 8)
for i in range(2, len(de_all) + 2):
    ws.cell(row=i, column=8, value=f"=IF(AND(F{i}<Overview!$B$5,ABS(E{i})>=Overview!$B$4),1,0)")
    ws.cell(row=i, column=5).number_format = "0.000"; ws.cell(row=i, column=6).number_format = "0.0000"; ws.cell(row=i, column=7).number_format = "0.0000"
ws.freeze_panes = "A2"; ws.auto_filter.ref = f"A1:H{len(de_all)+1}"; widths(ws, [22, 32, 22, 7, 10, 10, 10, 11])

ws = wb.create_sheet("Scheme_Summary")
for j, h in enumerate(["scheme", "comparison", "hits (live)", "tested (live)"], 1): ws.cell(row=1, column=j, value=h)
header(ws, 1, 4)
n_ = len(de_all) + 1; r = 2
for s_ in SCHEMES:
    for name in COMP_SHORT:
        ws.cell(row=r, column=1, value=s_); ws.cell(row=r, column=2, value=name)
        ws.cell(row=r, column=3, value=f"=COUNTIFS(DE_long!$A$2:$A${n_},A{r},DE_long!$B$2:$B${n_},B{r},DE_long!$H$2:$H${n_},1)")
        ws.cell(row=r, column=4, value=f"=COUNTIFS(DE_long!$A$2:$A${n_},A{r},DE_long!$B$2:$B${n_},B{r})")
        r += 1
widths(ws, [22, 32, 12, 12])

ws = wb.create_sheet("Funnel"); put_df(ws, funnel); widths(ws, [8, 30, 18, 26, 20])
ws = wb.create_sheet("Splits_Summary"); put_df(ws, pd.DataFrame(val_rows).round(4)); widths(ws, [10, 12, 12, 16, 50, 50])
wb.save(os.path.join(RESULTS_DIR, "Approach10_Validation.xlsx"))
print(f"  Saved: {os.path.join(RESULTS_DIR, 'Approach10_Validation.xlsx')}")

print("\n" + "=" * 65 + "\nAPPROACH 10 COMPLETE\n" + "=" * 65)
print(f"  Results: {RESULTS_DIR}\n  Plots:   {PLOTS_DIR}\n  Normalized (S2): {NORM_DIR}")
print("  Report back: Step 2 funnel, Step 4 top 10 + the 3 snRNA ranks, Step 5-7 split results and the validated list,")
print("               Step 8 offset correlations, Step 9 hits per scheme, Step 10 PC1 and its offset correlation.")


# =============================================================================
# =============================================================================
# APPROACH 10B - mouse-blocked sensitivity analysis, S2 and S4 run SEPARATELY
# (appended to Approach 10; nothing above this line is changed)
# =============================================================================
# R1 = Mouse 1 and R2 = Mouse 2 (true biological replicates, n = 2 mice), and each mouse was also its own qPCR run block
# (4-7 days apart). The unpaired Welch result from Step 9 stays the reported test. Here the mouse effect is removed
# before testing, to see which hits survive it. log2FC is NOT changed by blocking (every group has one value from each
# mouse), only the p-values move. S2 and S4 are never merged: each has its own test, then the two are compared.
#
#   13  Per-mouse log2FC (R1 and R2 separately) and sign concordance
#   14  Blocked test: dCq ~ group + mouse on the 8 samples (5 parameters, 3 residual df), contrast B - A
#   15  Consensus tiers across S2 and S4 (+ the four hits that held under all four schemes in Step 9)
#   16  Plots
#   17  Excel with live formulas
# Output files carry the prefix A10B_ in data/results_A10 and PlotsApproach10.

BLOCK_SCHEMES = ["S2_Validated_PoolB", "S4_GlobalMean"]    # primary schemes, analysed separately
TAG = {"S2_Validated_PoolB": "S2", "S4_GlobalMean": "S4"}
CONC_MIN_REP = 0.5          # <-- FILL IN: a hit counts as concordant between mice only if the log2FC has the same sign
                            #     in R1 and R2 AND each mouse shows at least this many cycles
TIER_COL = {"Tier 1": "#1B5E20", "Tier 2": "#F9A825", "Tier 3": "#90A4AE"}

def t_pvalue(t, df):
    """Two-sided p-value of a t statistic with df degrees of freedom (regularised incomplete beta)."""
    if t is None or np.isnan(t):
        return np.nan
    return _betai(df / 2.0, 0.5, df / (df + t * t))

# -----------------------------------------------------------------------------
# STEP 13 / 14 - per-mouse log2FC and blocked test
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 13/14 - Approach 10B: per-mouse log2FC and mouse-blocked test\n" + "=" * 65)
G_IDX = {g: i for i, g in enumerate(GROUPS)}
X_DES = np.zeros((len(UNITS), len(GROUPS) + 1))
for k, u in enumerate(UNITS):
    c_, d_, r_ = unit_parts(u)
    X_DES[k, G_IDX[(c_, d_)]] = 1.0
    X_DES[k, len(GROUPS)] = 1.0 if r_ == "R2" else 0.0
XtXi = np.linalg.inv(X_DES.T @ X_DES)
DF_BLOCK = len(UNITS) - X_DES.shape[1]          # 8 samples - 5 parameters = 3
print(f"  Model per miRNA: dCq = group (4 levels) + mouse (R2 vs R1); {len(UNITS)} samples, "
      f"{X_DES.shape[1]} parameters, {DF_BLOCK} residual df (Welch with n = 2 has at most 2).")

def blocked_de(dmat, exclude=()):
    """Blocked test for every comparison. Only miRNAs with a value in all 8 samples are tested."""
    feats = [m for m in dmat.index if m not in set(exclude) and dmat.loc[m, UNITS].notna().all()]
    Y = dmat.loc[feats, UNITS].values.T                     # 8 x F
    Bhat = XtXi @ X_DES.T @ Y
    resid = Y - X_DES @ Bhat
    s2 = (resid ** 2).sum(axis=0) / DF_BLOCK
    out = {}
    for (cA, dA), (cB, dB), name in COMPARISONS:
        con = np.zeros(X_DES.shape[1]); con[G_IDX[(cB, dB)]] = 1.0; con[G_IDX[(cA, dA)]] = -1.0
        est = con @ Bhat
        se = np.sqrt(s2 * float(con @ XtXi @ con))
        t = np.where(se > 0, est / np.where(se > 0, se, 1.0), np.nan)
        res = pd.DataFrame({"miRNA_ID": feats,
                            "log2FC_block": -est,
                            "t_block": t,
                            "p_block": [t_pvalue(x, DF_BLOCK) for x in t],
                            "resid_SD": np.sqrt(s2)})
        for r_ in REPS:
            res[f"log2FC_R{r_}"] = -(dmat.loc[feats, f"{cB}_{dB}_R{r_}"].values - dmat.loc[feats, f"{cA}_{dA}_R{r_}"].values)
        res["p_BH_block"] = bh_adjust(res["p_block"].values)
        out[name] = res
    return out

def sgn(x):
    return np.sign(x)

blk, merged, summ_b = {}, {}, []
for s_ in BLOCK_SCHEMES:
    excl = ref_sets[s_] if s_ != "S4_GlobalMean" else []
    blk[s_] = blocked_de(dcq[s_], exclude=excl)
    merged[s_] = {}
    for name in COMP_SHORT:
        w = de_s[s_][name][["miRNA_ID", "panel", "log2FC", "p_value", "p_BH", "significant"]]
        m_ = w.merge(blk[s_][name], on="miRNA_ID", how="left")
        diff = (m_["log2FC"] - m_["log2FC_block"]).abs().max()
        assert diff < 1e-8, f"blocked log2FC differs from Welch log2FC ({diff})"      # balanced design -> identical
        m_["welch_hit"] = m_["significant"].astype(bool)
        m_["block_hit"] = (m_["p_block"] < P_THRESH) & (m_["log2FC"].abs() >= LOG2FC_THRESH)
        m_["concordant"] = (sgn(m_["log2FC_R1"]) == sgn(m_["log2FC_R2"])) & \
                           (np.minimum(m_["log2FC_R1"].abs(), m_["log2FC_R2"].abs()) >= CONC_MIN_REP)
        merged[s_][name] = m_
        wh, bh = m_["welch_hit"], m_["block_hit"]
        summ_b.append({"scheme": s_, "comparison": name,
                       "n_tested_welch": len(m_), "n_tested_blocked": int(m_["p_block"].notna().sum()),
                       "hits_welch": int(wh.sum()), "hits_blocked": int(bh.sum()),
                       "hits_both": int((wh & bh).sum()), "hits_welch_only": int((wh & ~bh).sum()),
                       "hits_blocked_only": int((bh & ~wh).sum()),
                       "welch_hits_concordant_in_both_mice": int((wh & m_["concordant"]).sum()),
                       "pct_concordant_all_features": float(100 * m_["concordant"].mean()),
                       "BH_block_lt_0.05": int((m_["p_BH_block"] < 0.05).sum()),
                       "min_p_BH_block": float(m_["p_BH_block"].min())})
    pd.concat([merged[s_][n].assign(comparison=n) for n in COMP_SHORT], ignore_index=True) \
        .round(5).to_csv(os.path.join(RESULTS_DIR, f"A10B_DE_blocked_{TAG[s_]}.csv"), index=False)
summ_b = pd.DataFrame(summ_b)
summ_b.round(4).to_csv(os.path.join(RESULTS_DIR, "A10B_blocked_summary.csv"), index=False)

print("  Check: blocked log2FC equals the Welch log2FC for every tested miRNA (balanced design), so only p-values change.")
for s_ in BLOCK_SCHEMES:
    print(f"\n  {SCHEME_LABEL[s_]} (analysed on its own)")
    for name in COMP_SHORT:
        r = summ_b[(summ_b.scheme == s_) & (summ_b.comparison == name)].iloc[0]
        print(f"    {COMP_SHORT[name]:22s}: tested {int(r.n_tested_blocked):3d}/{int(r.n_tested_welch):3d} | "
              f"Welch hits {int(r.hits_welch):2d} | blocked hits {int(r.hits_blocked):2d} | both {int(r.hits_both):2d} | "
              f"Welch only {int(r.hits_welch_only):2d} | blocked only {int(r.hits_blocked_only):2d} | "
              f"Welch hits concordant in both mice {int(r.welch_hits_concordant_in_both_mice):2d} | "
              f"BH<0.05 (blocked) {int(r['BH_block_lt_0.05'])}")
    pc = summ_b[summ_b.scheme == s_]["pct_concordant_all_features"].mean()
    print(f"    Share of all features concordant between mice (same sign, each >= {CONC_MIN_REP} cycles): {pc:.0f}% "
          f"(compare with the share among hits above)")

# -----------------------------------------------------------------------------
# STEP 15 - consensus tiers across S2 and S4
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 15 - Consensus tiers across S2 and S4\n" + "=" * 65)
print("  Tier 1: Welch hit under S2 AND S4, same direction, blocked p < threshold under both, concordant in both mice")
print("  Tier 2: Welch hit under S2 AND S4, but fails at least one of the Tier 1 checks")
print("  Tier 3: Welch hit under only one of S2 / S4 (normalization-dependent)")
cons_all, cons_hits = [], []
for name in COMP_SHORT:
    a = merged["S2_Validated_PoolB"][name].add_suffix("_S2").rename(columns={"miRNA_ID_S2": "miRNA_ID"})
    b = merged["S4_GlobalMean"][name].add_suffix("_S4").rename(columns={"miRNA_ID_S4": "miRNA_ID"})
    c = a.merge(b, on="miRNA_ID", how="outer")
    c["panel"] = c["panel_S2"].combine_first(c["panel_S4"])
    for col in ["welch_hit", "block_hit", "concordant"]:
        for t_ in ("S2", "S4"):
            c[f"{col}_{t_}"] = c[f"{col}_{t_}"].fillna(False).astype(bool)
    c["same_direction"] = sgn(c["log2FC_S2"]) == sgn(c["log2FC_S4"])
    t1 = (c.welch_hit_S2 & c.welch_hit_S4 & c.same_direction & c.block_hit_S2 & c.block_hit_S4 &
          c.concordant_S2 & c.concordant_S4)
    t2 = c.welch_hit_S2 & c.welch_hit_S4 & ~t1
    t3 = (c.welch_hit_S2 ^ c.welch_hit_S4)
    c["tier"] = np.where(t1, "Tier 1", np.where(t2, "Tier 2", np.where(t3, "Tier 3", "")))
    c["comparison"] = name
    keep = ["comparison", "miRNA_ID", "panel", "tier"] + \
           [f"{k}_{t_}" for t_ in ("S2", "S4") for k in ("log2FC", "p_value", "p_block", "log2FC_R1", "log2FC_R2",
                                                         "welch_hit", "block_hit", "concordant")] + ["same_direction"]
    cons_all.append(c[keep])
    cons_hits.append(c[c["tier"] != ""][keep])
cons_all = pd.concat(cons_all, ignore_index=True)
cons = pd.concat(cons_hits, ignore_index=True)
robust_set = set(zip(robust["comparison"], robust["miRNA_ID"])) if len(robust) else set()
cons["also_hit_under_S1_and_S3"] = [(a_, b_) in robust_set for a_, b_ in zip(cons["comparison"], cons["miRNA_ID"])]
cons = cons.sort_values(["comparison", "tier", "p_value_S2"]).reset_index(drop=True)
cons.round(5).to_csv(os.path.join(RESULTS_DIR, "A10B_consensus_hits.csv"), index=False)
cons_all.round(5).to_csv(os.path.join(RESULTS_DIR, "A10B_all_features_S2_S4.csv"), index=False)

tier_tab = cons.groupby(["comparison", "tier"]).size().unstack(fill_value=0).reindex(list(COMP_SHORT)).fillna(0).astype(int)
for t_ in ("Tier 1", "Tier 2", "Tier 3"):
    if t_ not in tier_tab.columns: tier_tab[t_] = 0
tier_tab = tier_tab[["Tier 1", "Tier 2", "Tier 3"]]
tier_tab.to_csv(os.path.join(RESULTS_DIR, "A10B_tier_counts.csv"))
print("\n  Hits per comparison and tier:")
print(tier_tab.rename(index=COMP_SHORT).to_string())
for name in COMP_SHORT:
    sub = cons[cons.comparison == name]
    for t_ in ("Tier 1", "Tier 2"):
        names = sub.loc[sub.tier == t_, "miRNA_ID"].tolist()
        if names:
            print(f"  {COMP_SHORT[name]:22s} {t_}: {', '.join(names)}")
print("\n  The hits that held under all four schemes in Step 9, and where they land now:")
if len(robust):
    rows = []
    for r in robust.itertuples():
        hit = cons[(cons.comparison == r.comparison) & (cons.miRNA_ID == r.miRNA_ID)]
        al = cons_all[(cons_all.comparison == r.comparison) & (cons_all.miRNA_ID == r.miRNA_ID)].iloc[0]
        rows.append({"comparison": COMP_SHORT[r.comparison], "miRNA_ID": r.miRNA_ID, "panel": r.panel,
                     "tier": hit["tier"].iloc[0] if len(hit) else "none",
                     "log2FC_S2": al.log2FC_S2, "log2FC_S4": al.log2FC_S4,
                     "p_welch_S2": al.p_value_S2, "p_block_S2": al.p_block_S2,
                     "p_welch_S4": al.p_value_S4, "p_block_S4": al.p_block_S4,
                     "R1_S2": al.log2FC_R1_S2, "R2_S2": al.log2FC_R2_S2,
                     "R1_S4": al.log2FC_R1_S4, "R2_S4": al.log2FC_R2_S4})
    rb = pd.DataFrame(rows)
    rb.round(4).to_csv(os.path.join(RESULTS_DIR, "A10B_robust_four_check.csv"), index=False)
    print(rb.round(3).to_string(index=False))
else:
    print("  (none)")
print("\n  Caveats: n = 2 mice per group; mouse and qPCR run date are confounded; within a mouse the group order was the same on")
print("  every run, so blocking cannot separate group from run day. Selecting S2 references from the same data can shrink true")
print("  differences slightly. Welch (Step 9) remains the reported test; 10B is a sensitivity analysis only.")

# -----------------------------------------------------------------------------
# STEP 16 - PLOTS
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 16 - Approach 10B plots\n" + "=" * 65)
for s_ in BLOCK_SCHEMES:
    t_ = TAG[s_]
    # per-mouse log2FC
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.5))
    for ax, name in zip(axes.ravel(), COMP_SHORT):
        m_ = merged[s_][name]
        ax.scatter(m_["log2FC_R1"], m_["log2FC_R2"], s=10, color="#B0BEC5", label="all miRNAs")
        h = m_[m_["welch_hit"]]
        ax.scatter(h["log2FC_R1"], h["log2FC_R2"], s=34, color=SCHEME_COL[s_], label="Welch hit", zorder=4)
        t1 = cons[(cons.comparison == name) & (cons.tier == "Tier 1")]["miRNA_ID"]
        for r in h.itertuples():
            if r.miRNA_ID in set(t1):
                ax.scatter(r.log2FC_R1, r.log2FC_R2, s=120, facecolor="none", edgecolor=TIER_COL["Tier 1"], lw=1.8, zorder=5)
            ax.annotate(r.miRNA_ID.replace("hsa-", "").replace("mmu-", ""), (r.log2FC_R1, r.log2FC_R2),
                        fontsize=6, xytext=(3, 3), textcoords="offset points")
        lim = np.nanmax(np.abs(m_[["log2FC_R1", "log2FC_R2"]].values)) * 1.05
        ax.plot([-lim, lim], [-lim, lim], "k:", lw=0.8); ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
        ax.set_xlim(-lim, lim); ax.set_ylim(-lim, lim)
        ax.set_xlabel("log2FC in Mouse 1 (R1)"); ax.set_ylabel("log2FC in Mouse 2 (R2)")
        ax.set_title(f"{COMP_SHORT[name]}: {int(h['concordant'].sum())}/{len(h)} Welch hits concordant", fontsize=10)
        if name == list(COMP_SHORT)[0]: ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(f"{t_} ({SCHEME_LABEL[s_]}): the same comparison in each mouse separately\n"
                 f"green ring = Tier 1; points on the diagonal agree between mice", fontsize=11)
    savefig(fig, f"A10B_{'13' if t_ == 'S2' else '14'}_per_mouse_log2FC_{t_}.png")

    # Welch vs blocked p
    fig, axes = plt.subplots(2, 2, figsize=(11, 9.5))
    for ax, name in zip(axes.ravel(), COMP_SHORT):
        m_ = merged[s_][name].dropna(subset=["p_block"])
        big = m_["log2FC"].abs() >= LOG2FC_THRESH
        ax.scatter(-np.log10(m_.loc[~big, "p_value"]), -np.log10(m_.loc[~big, "p_block"]), s=9, color="#B0BEC5", label=f"|log2FC| < {LOG2FC_THRESH:g}")
        ax.scatter(-np.log10(m_.loc[big, "p_value"]), -np.log10(m_.loc[big, "p_block"]), s=26, color=SCHEME_COL[s_], label=f"|log2FC| >= {LOG2FC_THRESH:g}")
        mx = max(-np.log10(m_["p_value"].min()), -np.log10(m_["p_block"].min())) * 1.05
        ax.plot([0, mx], [0, mx], "k:", lw=0.8)
        ax.axhline(-np.log10(P_THRESH), color="k", ls="--", lw=0.6); ax.axvline(-np.log10(P_THRESH), color="k", ls="--", lw=0.6)
        ax.set_xlabel("-log10 p, Welch unpaired"); ax.set_ylabel("-log10 p, mouse-blocked")
        ax.set_title(COMP_SHORT[name], fontsize=10)
        if name == list(COMP_SHORT)[0]: ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.suptitle(f"{t_}: does removing the mouse effect strengthen or weaken each p-value? (above the diagonal = stronger)", fontsize=11)
    savefig(fig, f"A10B_{'15' if t_ == 'S2' else '16'}_welch_vs_blocked_{t_}.png")

# tier counts
fig, ax = plt.subplots(figsize=(8.5, 4.5))
bottom = np.zeros(len(tier_tab))
for t_ in ("Tier 1", "Tier 2", "Tier 3"):
    v = tier_tab[t_].values
    ax.bar(range(len(tier_tab)), v, bottom=bottom, color=TIER_COL[t_], label=t_)
    for i, (vi, bi) in enumerate(zip(v, bottom)):
        if vi: ax.text(i, bi + vi / 2, int(vi), ha="center", va="center", fontsize=8, color="white" if t_ == "Tier 1" else "black")
    bottom += v
ax.set_xticks(range(len(tier_tab))); ax.set_xticklabels([COMP_SHORT[c] for c in tier_tab.index], fontsize=8)
ax.set_ylabel("number of miRNAs"); ax.legend(frameon=False)
ax.set_title("Approach 10B consensus tiers (S2 and S4 analysed separately, then compared)")
savefig(fig, "A10B_17_consensus_tiers.png")

# -----------------------------------------------------------------------------
# STEP 17 - EXCEL (live formulas)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 17 - Approach 10B Excel workbook\n" + "=" * 65)
wb2 = Workbook()
inp = wb2.active; inp.title = "Inputs"
inp["A1"] = "Approach 10B - yellow cells drive every formula in the other sheets"; inp["A1"].font = Font(bold=True, size=12)
for k, (lab, val) in enumerate([("log2FC threshold (abs)", LOG2FC_THRESH), ("p-value threshold", P_THRESH),
                                ("Minimum |log2FC| in EACH mouse for concordance", CONC_MIN_REP)], 2):
    inp.cell(row=k, column=1, value=lab); inp.cell(row=k, column=2, value=val).fill = YEL
inp["A6"] = "Tier 1: Welch hit under S2 and S4, same direction, blocked p < threshold under both, concordant in both mice"
inp["A7"] = "Tier 2: Welch hit under S2 and S4 but fails a Tier 1 check"
inp["A8"] = "Tier 3: Welch hit under only one of S2 / S4"
inp["A9"] = "Blocked p = t test of the group contrast in dCq ~ group + mouse (8 samples, 3 residual df). log2FC is identical to the Welch log2FC."
widths(inp, [58, 12])

ws = wb2.create_sheet("Features")
cols_x = ["comparison", "miRNA_ID", "panel"] + [f"{k}_{t_}" for t_ in ("S2", "S4") for k in ("log2FC", "p_value", "p_block", "log2FC_R1", "log2FC_R2")]
ex = cons_all[cols_x].copy()
ex["_o"] = ex["comparison"].map({n: i for i, n in enumerate(COMP_SHORT)})
ex = ex.sort_values(["_o", "p_value_S2"]).drop(columns="_o").reset_index(drop=True)
put_df(ws, ex.round(6))
f0 = len(cols_x) + 1
fcols = ["S2_welch_hit", "S2_blocked_hit", "S2_concordant", "S4_welch_hit", "S4_blocked_hit", "S4_concordant", "same_direction", "Tier"]
for j, h in enumerate(fcols, f0): ws.cell(row=1, column=j, value=h)
header(ws, 1, f0 + len(fcols) - 1)
# column letters: D log2FC_S2, E p_S2, F pblock_S2, G R1_S2, H R2_S2, I log2FC_S4, J p_S4, K pblock_S4, L R1_S4, M R2_S4
for i in range(2, len(ex) + 2):
    ws.cell(row=i, column=f0,     value=f"=AND(E{i}<Inputs!$B$3,ABS(D{i})>=Inputs!$B$2)")
    ws.cell(row=i, column=f0 + 1, value=f"=AND(F{i}<Inputs!$B$3,ABS(D{i})>=Inputs!$B$2)")
    ws.cell(row=i, column=f0 + 2, value=f"=AND(SIGN(G{i})=SIGN(H{i}),MIN(ABS(G{i}),ABS(H{i}))>=Inputs!$B$4)")
    ws.cell(row=i, column=f0 + 3, value=f"=AND(J{i}<Inputs!$B$3,ABS(I{i})>=Inputs!$B$2)")
    ws.cell(row=i, column=f0 + 4, value=f"=AND(K{i}<Inputs!$B$3,ABS(I{i})>=Inputs!$B$2)")
    ws.cell(row=i, column=f0 + 5, value=f"=AND(SIGN(L{i})=SIGN(M{i}),MIN(ABS(L{i}),ABS(M{i}))>=Inputs!$B$4)")
    ws.cell(row=i, column=f0 + 6, value=f"=SIGN(D{i})=SIGN(I{i})")
    L = [ws.cell(row=i, column=f0 + k).coordinate for k in range(7)]
    ws.cell(row=i, column=f0 + 7,
            value=f'=IF(AND({L[0]},{L[3]},{L[6]},{L[1]},{L[4]},{L[2]},{L[5]}),"Tier 1",IF(AND({L[0]},{L[3]}),"Tier 2",IF(OR({L[0]},{L[3]}),"Tier 3","")))')
    for c in (4, 9): ws.cell(row=i, column=c).number_format = "0.000"
    for c in (5, 6, 10, 11): ws.cell(row=i, column=c).number_format = "0.0000"
ws.freeze_panes = "D2"; ws.auto_filter.ref = f"A1:{ws.cell(row=1, column=f0 + len(fcols) - 1).column_letter}{len(ex)+1}"
widths(ws, [30, 22, 7] + [10] * 10 + [12] * 7 + [9])

sm = wb2.create_sheet("Tier_Summary")
for j, h in enumerate(["comparison", "Tier 1 (live)", "Tier 2 (live)", "Tier 3 (live)"], 1): sm.cell(row=1, column=j, value=h)
header(sm, 1, 4)
tcol = ws.cell(row=1, column=f0 + 7).column_letter
nrow = len(ex) + 1
for r, name in enumerate(COMP_SHORT, 2):
    sm.cell(row=r, column=1, value=name)
    for j, t_ in enumerate(("Tier 1", "Tier 2", "Tier 3"), 2):
        sm.cell(row=r, column=j, value=f'=COUNTIFS(Features!$A$2:$A${nrow},$A{r},Features!${tcol}$2:${tcol}${nrow},"{t_}")')
widths(sm, [32, 14, 14, 14])

ws2 = wb2.create_sheet("Blocked_Summary"); put_df(ws2, summ_b.round(4)); widths(ws2, [22, 32] + [16] * 11)
if len(robust):
    ws3 = wb2.create_sheet("Robust_Four_Check"); put_df(ws3, rb.round(4)); widths(ws3, [24, 22, 7, 9] + [11] * 10)
wb2.save(os.path.join(RESULTS_DIR, "Approach10B_Sensitivity.xlsx"))
print(f"  Saved: {os.path.join(RESULTS_DIR, 'Approach10B_Sensitivity.xlsx')}")

print("\n" + "=" * 65 + "\nAPPROACH 10B COMPLETE\n" + "=" * 65)
print(f"  Results: {RESULTS_DIR} (files starting A10B_ and Approach10B_Sensitivity.xlsx)\n  Plots:   {PLOTS_DIR} (A10B_13 to A10B_17)")
print("  Report back: the per-scheme blocked lines (Step 13/14), the tier table and Tier 1/Tier 2 names (Step 15),")
print("               and the table for the four hits that held under all four schemes.")

from collections import defaultdict


# =============================================================================
# APPROACH 10C - literature-driven additions (appended; nothing above this line was changed)
# Adds: miRBase cluster check (Step 18), benchmark-only schemes S4o/S4g/S5/S6/SN (Step 19),
#       per-miRNA SD / CV benchmark (Step 20), known-biology check (Step 21),
#       plots in the style of Roberts 2014, D'haene et al., Faraldi 2019 (Step 22), Excel workbook (Step 23).
# S2 and S4 stay the two primary normalizations. Everything new here is a BENCHMARK ONLY.
# Not reproduced: spike-in plots (UniSp6 / UniSP3 raw Cq are not in the matrix; addition no. 4 is postponed).
# =============================================================================
import urllib.request

MIRBASE_DIR = os.path.join(PROJECT_ROOT, "data", "mirbase")   # <-- FILL IN (folder for mmu.gff3 / hsa.gff3; downloaded if missing)
MIRBASE_URL = "https://mirbase.org/download/{}.gff3"
CLUSTER_BP = 10000          # <-- FILL IN: hairpins closer than this on one chromosome count as one cluster (miRBase default 10 kb)
N_MEAN_ENDO = 8             # <-- FILL IN: number of miRNAs in the S6 mean (8 = the number Faraldi 2019 compared); None = minimum of the SD-stopping curve inside N_MEAN_ENDO_RANGE
N_MEAN_ENDO_RANGE = (5, 15) # <-- FILL IN: range searched for that minimum when N_MEAN_ENDO is None
N_SINGLE_TOP = 8            # Faraldi 2019 compared the 8 most stable miRNAs one by one
N_NEG = 3                   # ... and the 3 least stable ones (negative control)
CQ_GLOBAL_MAX = 32.0        # <-- FILL IN: Cq cut-off for 'expressed' in the original / modified global mean
MIN_SAMPLES_S4G = 4         # <-- FILL IN: a target needs this many expressed samples to enter the modified global mean
STOP_CURVE_N = 40           # maximum n in the SD-stopping curve

C10 = "A10C_"               # prefix of every new output file
SCH_NEW = ["S4o_OriginalGM", "S4g_ModifiedGM", "S5_ClusterAware", "S6_MeanEndo", "SN_NegControl"]
SCH_ALL = SCHEMES + SCH_NEW
SCHEME_LABEL.update({"S4o_OriginalGM": "S4o original global mean (all expressed)",
                     "S4g_ModifiedGM": "S4g modified global mean (equal weight)",
                     "S5_ClusterAware": "S5 validated refs, one per cluster",
                     "S6_MeanEndo": "S6 mean of most stable (cluster-filtered)",
                     "SN_NegControl": "SN negative control (3 least stable)"})
SCHEME_COL.update({"S4o_OriginalGM": "#AD1457", "S4g_ModifiedGM": "#00838F", "S5_ClusterAware": "#5D4037",
                   "S6_MeanEndo": "#F9A825", "SN_NegControl": "#B71C1C"})
SHORT = {"S1_snRNA": "S1", "S2_Validated_PoolB": "S2", "S3_Validated_PoolA": "S3", "S4_GlobalMean": "S4",
         "S4o_OriginalGM": "S4o", "S4g_ModifiedGM": "S4g", "S5_ClusterAware": "S5", "S6_MeanEndo": "S6",
         "SN_NegControl": "SN", "Raw": "Raw"}

# -----------------------------------------------------------------------------
# STEP 18 - miRBase CLUSTER ANNOTATION + WHERE THE LITERATURE miRNAs SIT IN OUR POOL B
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 18 - miRBase clusters and literature reference miRNAs\n" + "=" * 65)

def _gff_path(sp):
    path = os.path.join(MIRBASE_DIR, f"{sp}.gff3")
    if not os.path.exists(path) or os.path.getsize(path) < 10000:
        os.makedirs(MIRBASE_DIR, exist_ok=True)
        try:
            req = urllib.request.Request(MIRBASE_URL.format(sp), headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=60) as r, open(path, "wb") as fh:
                fh.write(r.read())
        except Exception as e:
            raise SystemExit(f"Could not download {MIRBASE_URL.format(sp)} ({e}).\n"
                             f"Download mmu.gff3 and hsa.gff3 from miRBase (https://mirbase.org/download/) into {MIRBASE_DIR} and rerun.")
    return path

def _read_gff(sp):
    prim, mat = {}, []
    with open(_gff_path(sp)) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            at = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            if p[2] == "miRNA_primary_transcript":
                prim[at["ID"]] = (at["Name"], f"{sp}:{p[0]}", int(p[3]), int(p[4]))
            elif p[2] == "miRNA":
                mat.append((at["Name"], at.get("Derives_from")))
    return prim, mat

hairpin, mature_loci = {}, defaultdict(list)
for _sp in ("mmu", "hsa"):
    _prim, _mat = _read_gff(_sp)
    hairpin.update(_prim)
    for _nm, _mi in _mat:
        if _mi in _prim:
            mature_loci[_nm].append(_mi)

# single-linkage clustering of hairpins (same chromosome, gap < CLUSTER_BP)
cluster_of_mi, _cid = {}, 0
_by_chr = defaultdict(list)
for _mi, (_nm, _ch, _s, _e) in hairpin.items():
    _by_chr[_ch].append((_s, _e, _mi))
for _ch, _lst in _by_chr.items():
    _lst.sort()
    _end = None
    for _s, _e, _mi in _lst:
        if _end is None or _s - _end >= CLUSTER_BP:
            _cid += 1
        cluster_of_mi[_mi] = _cid
        _end = _e if _end is None else max(_end, _e)

def map_to_loci(i):
    """Panel ID -> (miRBase mature name used, list of hairpin MI ids). Mouse homologue first, then the ID itself."""
    base = re.sub(r"^(hsa|mmu|rno)-", "", i)
    no_a = re.sub(r"(\d)a(?=(-[35]p)?$)", r"\1", base)
    no_arm = re.sub(r"-[35]p$", "", base)
    for cand in (f"mmu-{base}", f"mmu-{no_a}", f"mmu-{no_arm}", i):
        if cand in mature_loci:
            return cand, mature_loci[cand]
    return None, []

def clusters_of(i):
    nm, loci = map_to_loci(i)
    return {cluster_of_mi[m] for m in loci} if loci else {f"single:{i}"}

def one_per_cluster(ids, n=None, skip=()):
    used, out = set(), []
    for m in ids:
        if m in skip:
            continue
        cs = clusters_of(m)
        if cs & used:
            continue
        out.append(m); used |= cs
        if n is not None and len(out) >= n:
            break
    return out

_members = defaultdict(list)
for m in elig_ids:
    for c in clusters_of(m):
        _members[c].append(m)
rows = []
for m in elig_ids:
    nm, loci = map_to_loci(m)
    cs = sorted(clusters_of(m), key=str)
    rows.append({"miRNA_ID": m, "miRBase_name_used": nm or "not mapped", "n_hairpin_loci": len(loci),
                 "hairpins": ";".join(sorted({hairpin[x][0] for x in loci})), "chrom": ";".join(sorted({hairpin[x][1] for x in loci})),
                 "cluster_id": ";".join(str(c) for c in cs),
                 "n_PoolB_miRNAs_in_cluster": max(len(_members[c]) for c in cs),
                 "cluster_mates_in_PoolB": ";".join(sorted({x for c in cs for x in _members[c]} - {m}))})
clus_df = pd.DataFrame(rows).merge(combB[["miRNA_ID", "Final_Rank"]], on="miRNA_ID").sort_values("Final_Rank")
clus_df.to_csv(os.path.join(RESULTS_DIR, C10 + "cluster_membership_PoolB.csv"), index=False)
print(f"  Pool B miRNAs mapped to a miRBase hairpin: {int((clus_df.miRBase_name_used != 'not mapped').sum())} / {len(clus_df)}")
print(f"  Pool B miRNAs sharing a cluster (< {CLUSTER_BP} bp) with another Pool B miRNA: {int((clus_df.n_PoolB_miRNAs_in_cluster > 1).sum())}")
print("\n  Top 10 of Pool B with their cluster mates:")
print(clus_df.head(10)[["Final_Rank", "miRNA_ID", "hairpins", "chrom", "cluster_mates_in_PoolB"]].to_string(index=False))
print("\n  Validated S2 references and cluster status:")
for m in VAL_B:
    print(f"    {m:18s} hairpin(s) {clus_df.set_index('miRNA_ID').loc[m, 'hairpins']}  cluster mates in Pool B: "
          f"{clus_df.set_index('miRNA_ID').loc[m, 'cluster_mates_in_PoolB'] or 'none'}")
if len(VAL_B) > 1 and len(one_per_cluster(VAL_B)) < len(VAL_B):
    print("    -> the S2 references share a cluster: they behave as one locus (S5 below replaces the second one).")

# literature reference miRNAs: (label, candidate panel IDs, source, what the paper reported, role)
LIT = [
    ("miR-21-5p", ["hsa-miR-21-5p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-126-3p", ["hsa-miR-126-3p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-125a-5p", ["hsa-miR-125a-5p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-590-5p", ["hsa-miR-590-5p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-26b-5p", ["hsa-miR-26b-5p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-320d (panel has 320a-3p)", ["hsa-miR-320d", "hsa-miR-320a-3p"], "Faraldi 2019", "8 most stable; 320d is not on the panel, 320a-3p is the nearest family member", "stable"),
    ("miR-23a-3p", ["hsa-miR-23a-3p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-146a-5p", ["hsa-miR-146a-5p"], "Faraldi 2019", "8 most stable (NormFinder)", "stable"),
    ("miR-486-5p", ["hsa-miR-486-5p"], "Faraldi 2019", "3 least stable (NormFinder)", "unstable"),
    ("miR-144-3p", ["hsa-miR-144-3p"], "Faraldi 2019", "3 least stable (NormFinder)", "unstable"),
    ("miR-142-3p", ["hsa-miR-142-3p"], "Faraldi 2019", "3 least stable (NormFinder)", "unstable"),
    ("miR-425-5p", ["hsa-miR-425-5p"], "Faraldi 2019", "reference used in their earlier study", "reference"),
    ("miR-484", ["hsa-miR-484"], "Faraldi 2019", "reference used in their earlier study", "reference"),
    ("miR-101a-5p", ["mmu-miR-101a-5p"], "Roberts 2014", "most stable single miRNA in mouse serum", "stable"),
    ("miR-674-5p", ["mmu-miR-674-5p"], "Roberts 2014", "miR-674* (passenger strand) among the most stable", "stable"),
    ("miR-674-3p", ["mmu-miR-674-3p"], "Roberts 2014", "miR-674* (strand not specified in the paper)", "stable"),
    ("miR-223-3p", ["hsa-miR-223-3p", "rno-miR-223-3p"], "Roberts 2014", "5th most stable", "stable"),
    ("miR-16-5p", ["hsa-miR-16-5p"], "Roberts 2014", "ranked 65th (less stable)", "unstable"),
    ("miR-31-5p", ["mmu-miR-31-5p"], "Roberts 2014", "not detected in all their samples", "unstable"),
    ("miR-103a-3p", ["hsa-miR-103a-3p"], "Peltier & Latham (cited in D'haene)", "reported stable", "stable"),
    ("miR-191-5p", ["hsa-miR-191-5p"], "Peltier & Latham (cited in D'haene)", "reported stable", "stable"),
]
_cb = combB.set_index("miRNA_ID"); _vd = verdict.set_index("miRNA_ID")
_ncl = clus_df.set_index("miRNA_ID")
nf_rank_B = {g: k + 1 for k, g in enumerate(nfB.index)}
rows = []
for lab, ids, src, claim, role in LIT:
    pid = next((x for x in ids if x in Q_main.index), None)
    r = {"label": lab, "source": src, "reported": claim, "role": role, "panel_ID": pid or "not on panel"}
    if pid is not None:
        r["n_detected_of_8"] = int(Q_main.loc[pid].notna().sum()); r["mean_Cq_detected"] = round(float(Q_main.loc[pid].mean()), 2)
    if pid is None:
        r["status"] = "not on the YAMR-312Y panel"
    elif pid not in elig_ids:
        r["status"] = "on panel, not a Pool B candidate (Cq above the cut-off in at least one sample)"
    else:
        r.update({"status": "in Pool B", "PoolB_rank": int(_cb.loc[pid, "Final_Rank"]), "PoolB_n": len(combB),
                  "rank_percentile": round(100 * _cb.loc[pid, "Final_Rank"] / len(combB), 1),
                  "SD_Cq": round(_cb.loc[pid, "SD_Cq"], 3), "geNorm_M": round(_cb.loc[pid, "geNorm_M"], 3),
                  "NormFinder_rank": nf_rank_B[pid], "Validated": bool(_vd.loc[pid, "Validated"]),
                  "cluster_mates_in_PoolB": _ncl.loc[pid, "cluster_mates_in_PoolB"]})
    rows.append(r)
lit_df = pd.DataFrame(rows)
lit_df.to_csv(os.path.join(RESULTS_DIR, C10 + "literature_refs_in_PoolB.csv"), index=False)
print("\n  Literature reference miRNAs: where they fall in our Pool B (rank 1 = most stable of %d):" % len(combB))
print(lit_df.assign(status=lit_df.status.str.slice(0, 22))[["label", "source", "role", "status", "n_detected_of_8", "mean_Cq_detected", "PoolB_rank", "SD_Cq", "geNorm_M", "Validated"]].to_string(index=False))
_inb = lit_df[lit_df.status == "in Pool B"]
for role in ("stable", "unstable", "reference"):
    s_ = _inb[_inb.role == role]
    if len(s_):
        print(f"  Median Pool B rank of the literature miRNAs reported as '{role}': {s_.PoolB_rank.median():.0f} "
              f"({len(s_)} on the panel and in Pool B; top quarter = rank <= {int(VALID_TOP_FRAC * len(combB))})")

# -----------------------------------------------------------------------------
# STEP 19 - BENCHMARK-ONLY NORMALIZATION SCHEMES (S4o, S4g, S5, S6, SN) + DE COUNTS
#   S4o  original global mean (D'haene): mean Cq of every miRNA expressed in that sample
#   S4g  modified global mean (D'haene): every miRNA centred on its own mean first, so each target has equal weight
#   S5   validated references, one per miRBase cluster (replaces the co-clustered miR-30d)
#   S6   mean of the n most stable miRNAs by NormFinder (cluster-filtered), n from an SD-stopping curve (Faraldi 2019)
#   SN   negative control: the least stable miRNAs (Faraldi 2019)
# These are benchmarks. S2 and S4 stay the two primary normalizations and are never combined with them.
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 19 - Benchmark-only normalization schemes\n" + "=" * 65)
SCHEME_LABEL["Raw"] = "Raw Cq (no normalization)"; SCHEME_COL["Raw"] = "#757575"; SHORT["Raw"] = "Raw"
DE_METHODS = ["Raw"] + SCH_ALL

# --- S4o / S4g -----------------------------------------------------------------
expr = Q_main.loc[[i for i in Q_main.index if i not in REFS]]
expr = expr.where(expr <= CQ_GLOBAL_MAX)
n_exp = expr.notna().sum(axis=1)
off_o = expr.mean(axis=0)
use_g = n_exp[n_exp >= MIN_SAMPLES_S4G].index
cent = expr.loc[use_g].sub(expr.loc[use_g].mean(axis=1), axis=0)
off_g = cent.mean(axis=0) + off_o.mean()          # constant added only to keep the Cq scale
print(f"  Expressed (Cq <= {CQ_GLOBAL_MAX}) miRNAs per sample: {int(expr.notna().sum().min())} to {int(expr.notna().sum().max())}")
print(f"  S4g uses {len(use_g)} miRNAs expressed in >= {MIN_SAMPLES_S4G} of 8 samples (S4o uses every expressed miRNA in each sample)")
_chk = Q_main.loc[elig_ids]
_off_chk = _chk.sub(_chk.mean(axis=1), axis=0).mean(axis=0)
print(f"  Check: modified global mean on the {len(elig_ids)} Pool B targets equals S4 up to a constant "
      f"(max difference after centring = {float(((_off_chk - _off_chk.mean()) - (glob_mean - glob_mean.mean())).abs().max()):.2e})")
_com = expr.dropna()
off_c = _com.mean(axis=0)
print(f"  Common-targets variant (Cq <= {CQ_GLOBAL_MAX} in all 8; {len(_com)} targets): corr with S4g {np.corrcoef(off_c, off_g)[0,1]:.4f}, with S4 {np.corrcoef(off_c, glob_mean)[0,1]:.4f}")

# --- S5: validated, one per cluster --------------------------------------------
val_order = [m for m in verdict["miRNA_ID"] if bool(verdict.set_index("miRNA_ID").loc[m, "Validated"]) and m not in REFS]
REF_S5 = one_per_cluster(val_order, nB)
print(f"  S5 references (validated, one per cluster, n = {nB}): {REF_S5}   [S2 used {VAL_B}]")

# --- S6: mean of the most stable (NormFinder), cluster-filtered, n from SD-stopping curve ---------
nf_list = [m for m in nfB.index if m not in REFS]
L6 = one_per_cluster(nf_list, STOP_CURVE_N)
tgt = [m for m in elig_ids if m not in L6 and m not in REFS]
stop = []
for n_ in range(1, len(L6) + 1):
    d_ = Q_main.loc[tgt].sub(Q_main.loc[L6[:n_]].mean(axis=0), axis=1)
    stop.append({"n_miRNAs_in_mean": n_, "mean_SD_dCq_over_8_samples": float(d_.std(axis=1, ddof=1).mean()),
                 "added_miRNA": L6[n_ - 1]})
stop = pd.DataFrame(stop)
stop.round(5).to_csv(os.path.join(RESULTS_DIR, C10 + "SD_stopping_curve.csv"), index=False)
_lo, _hi = N_MEAN_ENDO_RANGE
_rng = stop[(stop.n_miRNAs_in_mean >= _lo) & (stop.n_miRNAs_in_mean <= _hi)]
K6 = int(N_MEAN_ENDO) if N_MEAN_ENDO else int(_rng.loc[_rng.mean_SD_dCq_over_8_samples.idxmin(), "n_miRNAs_in_mean"])
K6_free = int(stop.loc[stop.mean_SD_dCq_over_8_samples.idxmin(), "n_miRNAs_in_mean"])
REF_S6 = L6[:K6]
print(f"  S6 SD-stopping curve (our analogue of Acc.SD, NOT the GenEx calculation): mean SD = {stop.mean_SD_dCq_over_8_samples.iloc[0]:.3f} at n = 1, "
      f"{stop.mean_SD_dCq_over_8_samples.iloc[K6-1]:.3f} at n = {K6}, {stop.mean_SD_dCq_over_8_samples.iloc[-1]:.3f} at n = {len(stop)}; lowest point at n = {K6_free}")
print(f"  S6 uses n = {K6}" + (" (fixed by N_MEAN_ENDO)" if N_MEAN_ENDO else f" (minimum inside n = {_lo}-{_hi})")
      + ". A curve that keeps falling to the largest n has no interior minimum, so n is a choice, not a result.")
print(f"  S6 references (n = {K6}): {REF_S6}")

# --- SN: negative control --------------------------------------------------------
REF_SN = [m for m in combB.sort_values("Final_Rank", ascending=False)["miRNA_ID"] if m not in REFS][:N_NEG]
print(f"  SN references (least stable by the Pool B ranking, n = {N_NEG}): {REF_SN}")

ref_all = dict(ref_sets); ref_all.update({"S4o_OriginalGM": [], "S4g_ModifiedGM": [], "S5_ClusterAware": REF_S5,
                                           "S6_MeanEndo": REF_S6, "SN_NegControl": REF_SN, "Raw": []})
offsets_all = dict(offsets)
offsets_all.update({"S4o_OriginalGM": off_o, "S4g_ModifiedGM": off_g,
                    "S5_ClusterAware": Q_main.loc[REF_S5].mean(axis=0),
                    "S6_MeanEndo": Q_main.loc[REF_S6].mean(axis=0),
                    "SN_NegControl": Q_main.loc[REF_SN].mean(axis=0),
                    "Raw": pd.Series(0.0, index=Q_main.columns)})
offsets_all = {k: offsets_all[k] for k in DE_METHODS}
off_all_df = pd.DataFrame(offsets_all)
off_all_df.round(4).to_csv(os.path.join(RESULTS_DIR, C10 + "all_scheme_offsets.csv"))
print("\n  SD of the offset across the 8 samples (smaller = steadier yardstick):")
print(off_all_df.std(ddof=1).round(3).to_string())
print("  Correlation of each new offset with S2 and S4:")
for s_ in SCH_NEW:
    print(f"    {SHORT[s_]:4s} vs S2 {np.corrcoef(off_all_df[s_], off_all_df['S2_Validated_PoolB'])[0,1]:.3f}   vs S4 {np.corrcoef(off_all_df[s_], off_all_df['S4_GlobalMean'])[0,1]:.3f}")

dcq_all = {s_: Q_main.sub(offsets_all[s_], axis=1) for s_ in DE_METHODS}
de_all = {s_: de_s[s_] for s_ in SCHEMES}
for s_ in ["Raw"] + SCH_NEW:
    de_all[s_] = run_de(dcq_all[s_], panel_of, exclude=ref_all[s_])
    if s_ != "Raw":
        for name, de in de_all[s_].items():
            de.round(5).to_csv(os.path.join(RESULTS_DIR, f"{name}_DE_A10C_{s_}.csv"), index=False)

cnt = []
for s_ in DE_METHODS:
    for name, de in de_all[s_].items():
        sig_p = de["p_value"] < P_THRESH
        big = de["log2FC"].abs() >= LOG2FC_THRESH
        cnt.append({"scheme": s_, "comparison": name, "n_tested": len(de),
                    "up_p<0.05": int((sig_p & (de.log2FC > 0)).sum()), "down_p<0.05": int((sig_p & (de.log2FC < 0)).sum()),
                    "up_p<0.05_FC>=2": int((sig_p & big & (de.log2FC > 0)).sum()), "down_p<0.05_FC>=2": int((sig_p & big & (de.log2FC < 0)).sum()),
                    "n_hits": int(de.significant.sum()), "n_BH<0.05": int((de.p_BH < 0.05).sum()),
                    "frac_log2FC_neg": float((de.log2FC < 0).mean())})
cnt = pd.DataFrame(cnt)
cnt.round(4).to_csv(os.path.join(RESULTS_DIR, C10 + "DE_counts.csv"), index=False)
print("\n  Hits (|log2FC| >= 1 and p < 0.05; up/down) per method, in the layout of D'haene Tables 3/4 and Faraldi Table 1:")
_t = cnt.assign(txt=lambda d: d["n_hits"].astype(str) + " (" + d["up_p<0.05_FC>=2"].astype(str) + "/" + d["down_p<0.05_FC>=2"].astype(str) + ")")
_t["cmp"] = _t["comparison"].map(COMP_SHORT)
print(_t.pivot(index="scheme", columns="cmp", values="txt").reindex(DE_METHODS).to_string())
print("  Fraction of log2FC < 0 (a global shift shows up as a value far from 0.5):")
print(cnt.pivot(index="scheme", columns="comparison", values="frac_log2FC_neg").reindex(DE_METHODS).round(2).to_string())

# -----------------------------------------------------------------------------
# STEP 20 - PER-miRNA SD AND CV ACROSS SAMPLES UNDER EVERY NORMALIZATION (Faraldi 2019 Fig 2; D'haene Fig 1)
#   Evaluated only on miRNAs that are NOT used as a normalizer anywhere, so no method is graded on its own references.
#   The 8 samples contain real biology (2 cell types x 2 conditions), so a lower SD / CV is a lower spread, not proof of a better method.
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 20 - SD and CV per miRNA under every normalization\n" + "=" * 65)
SINGLES_TOP = nf_list[:N_SINGLE_TOP]                      # Faraldi: the most stable miRNAs by NormFinder, used one at a time
SINGLES_BOT = list(REF_SN)                                # ... and the least stable ones
LIT_POOL = [r.panel_ID for r in lit_df.itertuples() if r.status == "in Pool B" and r.panel_ID not in REFS]
used = set(REFS) | set(cur_ok) | set(VAL_B) | set(VAL_A) | set(REF_S5) | set(REF_S6) | set(REF_SN) | set(SINGLES_TOP) | set(SINGLES_BOT) | set(LIT_POOL)
EVAL = [m for m in elig_ids if m not in used]
print(f"  Evaluation set: {len(EVAL)} Pool B miRNAs that are not a normalizer in any scheme (of {len(elig_ids)})")

QE = Q_main.loc[EVAL]
rowsum = Q_main.loc[elig_ids].sum(axis=0)
meth = {}                                                  # method -> dCq matrix on EVAL
for s_ in DE_METHODS:
    meth[s_] = QE.sub(offsets_all[s_], axis=1)
meth["S4_LOO"] = pd.DataFrame({m: Q_main.loc[m] - (rowsum - Q_main.loc[m]) / (len(elig_ids) - 1) for m in EVAL}).T[UNITS]
for g_ in SINGLES_TOP + SINGLES_BOT + [x for x in LIT_POOL if x not in SINGLES_TOP + SINGLES_BOT]:
    meth["single:" + g_] = QE.sub(Q_main.loc[g_], axis=1)

_grp = [[f"{c}_{d}_R{r}" for r in REPS] for (c, d) in GROUPS]
def sd_cv(dm):
    lin = 2.0 ** (-dm)
    out = pd.DataFrame(index=dm.index)
    out["SD_dCq"] = dm.std(axis=1, ddof=1)
    out["CV_pct"] = 100 * lin.std(axis=1, ddof=1) / lin.mean(axis=1)
    out["within_SD_dCq"] = np.sqrt(np.mean([dm[g].var(axis=1, ddof=1).values for g in _grp], axis=0))
    out["within_CV_pct"] = 100 * np.sqrt(np.mean([(lin[g].std(axis=1, ddof=1) / lin[g].mean(axis=1)).values ** 2 for g in _grp], axis=0))
    return out
sdcv = {k: sd_cv(v) for k, v in meth.items()}

bench = pd.DataFrame({k: {"mean_SD": v.SD_dCq.mean(), "median_SD": v.SD_dCq.median(),
                          "mean_CV_pct": v.CV_pct.mean(), "median_CV_pct": v.CV_pct.median(),
                          "median_within_SD": v.within_SD_dCq.median(), "median_within_CV_pct": v.within_CV_pct.median()}
                      for k, v in sdcv.items()}).T
bench.insert(0, "n_miRNAs_evaluated", len(EVAL))
bench.index.name = "method"
bench.round(4).to_csv(os.path.join(RESULTS_DIR, C10 + "SD_CV_benchmark.csv"))
wide = pd.concat({k: v for k, v in sdcv.items()}, axis=1)
wide.columns = [f"{a}__{b}" for a, b in wide.columns]
wide.round(4).to_csv(os.path.join(RESULTS_DIR, C10 + "SD_CV_per_miRNA.csv"))

_nm = lambda k: SHORT.get(k, k)
print("  Median across the evaluation miRNAs (SD of dCq over 8 samples; CV of 2^-dCq; 'within' = pooled over the 4 cell-type/condition pairs):")
show = bench.drop(index=[k for k in bench.index if k.startswith("single:")]).copy()
show.index = [_nm(k) for k in show.index]
print(show[["median_SD", "median_CV_pct", "median_within_SD", "median_within_CV_pct"]].round(3).to_string())
sg = bench[[k.startswith("single:") for k in bench.index]]
print("\n  Single-miRNA normalizers (top %d by NormFinder, then the %d least stable, then literature miRNAs found in Pool B):" % (N_SINGLE_TOP, N_NEG))
print(sg[["median_SD", "median_CV_pct", "median_within_SD", "median_within_CV_pct"]].round(3).rename(index=lambda s: s.replace("single:", "")).to_string())
print("  S4 includes each evaluated miRNA in its own mean (circular); S4_LOO leaves it out and is the fair version of S4.")

# -----------------------------------------------------------------------------
# STEP 21 - KNOWN-BIOLOGY CHECK
#   mmu-miR-155-5p is expected to rise when DCs are stimulated (prior knowledge, NOT taken from the three normalization papers;
#   citation to be added). hsa-miR-150-5p is reported as observed. miR-17-92 members follow D'haene Fig 2.
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 21 - Known-biology check\n" + "=" * 65)
KB = [("mmu-miR-155-5p", "expected up with stimulation (prior knowledge)")]
KB_150 = "hsa-miR-150-5p"
robust_ids = sorted(robust["miRNA_ID"].unique()) if len(robust) else []
m1792 = sorted([m for m in Q_main.index if re.search(r"miR-(17|18a|19a|19b|20a|92a)-[35]p$", m)])
kb_rows = []
def _grab(m, cat):
    for s_ in DE_METHODS:
        for name, de in de_all[s_].items():
            r = de[de.miRNA_ID == m]
            kb_rows.append({"category": cat, "miRNA_ID": m, "scheme": s_, "comparison": name,
                            "log2FC": float(r.log2FC.iloc[0]) if len(r) else np.nan,
                            "p_value": float(r.p_value.iloc[0]) if len(r) else np.nan,
                            "tested": bool(len(r))})
for m, _ in KB: _grab(m, "stimulation marker")
_grab(KB_150, "subset marker")
for m in robust_ids:
    if m not in (KB[0][0], KB_150): _grab(m, "four-scheme robust hit")
for m in m1792: _grab(m, "miR-17-92 member")
kb = pd.DataFrame(kb_rows)
kb.round(5).to_csv(os.path.join(RESULTS_DIR, C10 + "known_biology.csv"), index=False)

def _show(m, comps, title):
    print(f"\n  {title}")
    t = kb[(kb.miRNA_ID == m) & (kb.comparison.isin(comps))].copy()
    t["txt"] = [f"{a:+.2f} (p={b:.3f})" if ok else "excluded (is a reference)" for a, b, ok in zip(t.log2FC, t.p_value, t.tested)]
    t["cmp"] = t.comparison.map(COMP_SHORT)
    print(t.pivot(index="scheme", columns="cmp", values="txt").reindex(DE_METHODS).to_string())
STIM = ["CD103_Unstim_vs_CD103_Stim", "CD172_Unstim_vs_CD172_Stim"]
SUBS = ["CD103_Unstim_vs_CD172_Unstim", "CD103_Stim_vs_CD172_Stim"]
_show("mmu-miR-155-5p", STIM, "mmu-miR-155-5p, stimulation comparisons (log2FC > 0 = higher after stimulation)")
_ok = kb[(kb.miRNA_ID == "mmu-miR-155-5p") & kb.comparison.isin(STIM) & kb.tested & (kb.log2FC > 0)]
for s_ in DE_METHODS:
    n_ = int((_ok.scheme == s_).sum())
    print(f"    {SHORT.get(s_, s_):4s}: up in {n_} of 2 stimulation comparisons") if s_ in ("Raw", "S1_snRNA", "S2_Validated_PoolB", "S4_GlobalMean", "S5_ClusterAware", "S6_MeanEndo") else None
_show(KB_150, SUBS, "hsa-miR-150-5p, subset comparisons (log2FC > 0 = higher in cDC2, CD172)")
print("\n  miR-17-92 members on the panel:", ", ".join(m1792))
t = kb[(kb.category == "miR-17-92 member") & kb.scheme.isin(["S1_snRNA", "S2_Validated_PoolB", "S4o_OriginalGM", "S4g_ModifiedGM", "S4_GlobalMean"])]
print("  Mean log2FC across the %d members, per scheme and comparison (a shared offset shows as the same shift in every member):" % len(m1792))
print(t.groupby(["scheme", "comparison"]).log2FC.mean().unstack().rename(columns=COMP_SHORT).reindex(["S1_snRNA", "S2_Validated_PoolB", "S4o_OriginalGM", "S4g_ModifiedGM", "S4_GlobalMean"]).round(2).to_string())

# -----------------------------------------------------------------------------
# STEP 22 - PLOTS IN THE STYLE OF THE THREE PAPERS (white backgrounds, PNG, PLOTS_DIR)
#   Part 1: Roberts 2014 Figures 1, 2, 3A/B and 5.
#   Not reproducible with this data: Roberts Fig 3C/D (total-RNA input), Roberts Fig 6 (time course), Faraldi Fig 3 (spike-in Cq),
#   Faraldi Fig 5 (muscle / bone), D'haene Fig 4-5 (other data sets).
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 22 - Plots in the style of Roberts 2014, D'haene et al. and Faraldi 2019\n" + "=" * 65)
from matplotlib.patches import Circle
GLAB = {("CD103", "Unstim"): "cDC1 Unstim", ("CD103", "Stim"): "cDC1 Stim", ("CD172", "Unstim"): "cDC2 Unstim", ("CD172", "Stim"): "cDC2 Stim"}
GLAB2 = {k: v.replace(" ", "\n") for k, v in GLAB.items()}
ROLE_COL = {"stable": "#2E7D32", "unstable": "#EF6C00", "reference": "#00838F"}
lit_in = lit_df[lit_df.status == "in Pool B"].copy()
lit_role = dict(zip(lit_in.panel_ID, lit_in.role)); lit_lab = dict(zip(lit_in.panel_ID, lit_in.label))
_sn = lambda m: re.sub(r"^(hsa|mmu|rno)-", "", m)
def _clean(ax):
    ax.spines[["top", "right"]].set_visible(False)

# ---- 01 NormFinder stability, with the global mean as a pseudo-gene (Roberts Fig 1A) ----
pseudo = {"[mean of all %d = S4]" % len(elig_ids): offsets_all["S4_GlobalMean"], "[mean of S2 refs]": offsets_all["S2_Validated_PoolB"],
          "[mean of 3 snRNAs = S1]": offsets_all["S1_snRNA"], "[mean of S5 refs]": offsets_all["S5_ClusterAware"],
          "[mean of S6 refs]": offsets_all["S6_MeanEndo"]}
pool = Q_main.loc[elig_ids]
nf_aug = normfinder_simple(pd.concat([pool, pd.DataFrame(pseudo).T[UNITS]]))
print("  NormFinder value of the pseudo-genes (rank among %d Pool B miRNAs + 5 pseudo-genes):" % len(elig_ids))
for k in pseudo:
    print(f"    {k:28s} {nf_aug[k]:.3f}  rank {list(nf_aug.index).index(k) + 1}")
fig, ax = plt.subplots(figsize=(15, 5.5))
cols, labs = [], []
for k, (g, v) in enumerate(nf_aug.items()):
    if g in pseudo: c = "#6A1B9A"
    elif g in REFS: c = "#C62828"
    elif g in VAL_B: c = "#1565C0"
    elif g in lit_role: c = ROLE_COL[lit_role[g]]
    else: c = "#BDBDBD"
    cols.append(c)
ax.bar(range(len(nf_aug)), nf_aug.values, color=cols, width=0.85)
for k, g in enumerate(nf_aug.index):
    if g in pseudo or g in REFS or g in VAL_B or g in lit_role:
        ax.text(k, nf_aug.values[k] + 0.03, (g if g in pseudo else lit_lab.get(g, _sn(g))), rotation=90, ha="center", va="bottom", fontsize=7)
ax.set_xlim(-1, len(nf_aug)); ax.set_ylim(0, nf_aug.max() * 1.18)
ax.set_xlabel("miRNAs ranked from most to least stable (NormFinder-type value)"); ax.set_ylabel("Stability value (lower = more stable)")
ax.set_title("Pool B stability ranking with the global mean as a pseudo-gene (Roberts 2014, Fig 1A)", fontsize=11)
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color="#6A1B9A", label="pseudo-gene (mean)"), Patch(color="#1565C0", label="S2 references"), Patch(color="#C62828", label="snRNAs"),
                   Patch(color=ROLE_COL["stable"], label="literature: reported stable"), Patch(color=ROLE_COL["unstable"], label="literature: reported unstable"),
                   Patch(color=ROLE_COL["reference"], label="literature: used as reference"), Patch(color="#BDBDBD", label="other Pool B miRNA")],
          fontsize=8, loc="upper left", frameon=False, ncol=2)
_clean(ax); savefig(fig, C10 + "01_NormFinder_stability_with_GM.png")

# ---- 02 raw Cq of candidate normalizers by sample (Roberts Fig 1B) ----
cand = [m for m in VAL_B + ["hsa-miR-103a-3p", "hsa-miR-191-5p", "hsa-miR-425-5p", "hsa-miR-484", "hsa-miR-23a-3p"] if m in Q_main.index]
cand = list(dict.fromkeys(cand + [m for m in REFS if m in Q_main.index]))
fig, ax = plt.subplots(figsize=(9.5, 5))
cmap_ = plt.get_cmap("tab10")
for k, m in enumerate(cand):
    ax.plot(range(8), Q_main.loc[m].values, marker="o", ms=4, lw=1.3, ls="--" if m in REFS else "-", color=cmap_(k % 10), label=_sn(m))
ax.plot(range(8), glob_mean.values, color="black", lw=2.2, marker="s", ms=4, label="mean of all %d (S4 offset)" % len(elig_ids))
ax.set_xticks(range(8)); ax.set_xticklabels([f"{GLAB[(u.split('_')[0], u.split('_')[1])]}\nR{u[-1]}" for u in UNITS], fontsize=8)
ax.set_ylabel("Raw Cq"); ax.set_title("Raw Cq of candidate normalizers across the 8 samples (Roberts 2014, Fig 1B)", fontsize=11)
ax.legend(fontsize=7.5, ncol=2, frameon=False, loc="upper center", bbox_to_anchor=(0.5, -0.17)); _clean(ax)
savefig(fig, C10 + "02_raw_Cq_candidates_by_sample.png")

# ---- 03 log2FC scatter: S1 and S2 against S4 (Roberts Fig 1C) ----
fig, axs = plt.subplots(1, 4, figsize=(17, 4.4))
for ax, (_, _, name) in zip(axs, COMPARISONS):
    d4 = de_all["S4_GlobalMean"][name].set_index("miRNA_ID")
    lim = 0
    for s_, c in (("S1_snRNA", SCHEME_COL["S1_snRNA"]), ("S2_Validated_PoolB", SCHEME_COL["S2_Validated_PoolB"])):
        dx = de_all[s_][name].set_index("miRNA_ID"); cm = d4.index.intersection(dx.index)
        x_, y_ = d4.loc[cm, "log2FC"], dx.loc[cm, "log2FC"]
        ax.scatter(x_, y_, s=7, alpha=0.55, color=c, label=f"{SHORT[s_]}  r = {np.corrcoef(x_, y_)[0,1]:.2f}, median shift {np.median(y_ - x_):+.2f}")
        lim = max(lim, np.abs(x_).max(), np.abs(y_).max())
    ax.plot([-lim, lim], [-lim, lim], color="black", lw=0.8); ax.axhline(0, color="#9E9E9E", lw=0.5); ax.axvline(0, color="#9E9E9E", lw=0.5)
    ax.set_xlabel("log2FC under S4 (global mean)"); ax.set_ylabel("log2FC under S1 / S2"); ax.set_title(COMP_SHORT[name], fontsize=10)
    ax.legend(fontsize=7, frameon=False, loc="upper left"); _clean(ax)
fig.suptitle("log2FC of every miRNA: snRNA (S1) and validated (S2) normalization against the global mean (Roberts 2014, Fig 1C)", fontsize=11, y=1.03)
savefig(fig, C10 + "03_log2FC_scatter_S1_S2_vs_S4.png")

# ---- 04 number of differentially expressed miRNAs per method (Roberts Fig 2A-C) ----
fig, axs = plt.subplots(3, 4, figsize=(17, 10), sharex=True)
xs = np.arange(len(DE_METHODS))
for j, (_, _, name) in enumerate(COMPARISONS):
    c_ = cnt[cnt.comparison == name].set_index("scheme").reindex(DE_METHODS)
    for i_, (upc, dnc, ttl) in enumerate((("up_p<0.05", "down_p<0.05", "p < 0.05"), ("up_p<0.05_FC>=2", "down_p<0.05_FC>=2", "p < 0.05 and |log2FC| >= 1 (hits)"))):
        ax = axs[i_, j]
        ax.bar(xs, c_[upc], color="#C62828", width=0.7, label="up in second group"); ax.bar(xs, -c_[dnc], color="#1565C0", width=0.7, label="down")
        ax.axhline(0, color="black", lw=0.6); ax.set_title(f"{COMP_SHORT[name]}\n{ttl}", fontsize=9); _clean(ax)
        if j == 0: ax.set_ylabel("number of miRNAs")
    ax = axs[2, j]
    ax.bar(xs, c_["n_BH<0.05"], color=[SCHEME_COL[s_] for s_ in DE_METHODS], width=0.7); ax.set_title("BH-adjusted p < 0.05 (reported only)", fontsize=9); _clean(ax)
    ax.set_xticks(xs); ax.set_xticklabels([SHORT[s_] for s_ in DE_METHODS], rotation=60, fontsize=8)
    if j == 0: ax.set_ylabel("number of miRNAs")
axs[0, 0].legend(fontsize=7, frameon=False)
fig.suptitle("Differentially expressed miRNAs under each normalization (Roberts 2014, Fig 2A-C; D'haene Tables 3/4; Faraldi Table 1)", fontsize=11, y=1.0)
fig.tight_layout(); savefig(fig, C10 + "04_counts_up_down_sig.png")

# ---- 05 Venn diagrams of the hits (Roberts Fig 2D) ----
def _hits(s_, name):
    d = de_all[s_][name]; return set(d.miRNA_ID[d.significant])
def venn2(ax, A, B, la, lb, ca, cb):
    ax.add_patch(Circle((-0.45, 0), 0.8, color=ca, alpha=0.35)); ax.add_patch(Circle((0.45, 0), 0.8, color=cb, alpha=0.35))
    ax.text(-0.85, 0, len(A - B), ha="center", va="center", fontsize=13); ax.text(0.85, 0, len(B - A), ha="center", va="center", fontsize=13)
    ax.text(0, 0, len(A & B), ha="center", va="center", fontsize=13, fontweight="bold")
    ax.text(-0.45, -1.0, la, ha="center", fontsize=9); ax.text(0.45, -1.0, lb, ha="center", fontsize=9)
    ax.set_xlim(-1.6, 1.6); ax.set_ylim(-1.3, 1.1); ax.set_aspect("equal"); ax.axis("off")
def venn3(ax, sets, labs, cols):
    cen = [(-0.5, 0.3), (0.5, 0.3), (0.0, -0.55)]
    for (x, y), c in zip(cen, cols): ax.add_patch(Circle((x, y), 0.9, color=c, alpha=0.3))
    A, B, C = sets
    pos = {"A": (-0.95, 0.6, A - B - C), "B": (0.95, 0.6, B - A - C), "C": (0, -1.05, C - A - B), "AB": (0, 0.7, (A & B) - C),
           "AC": (-0.5, -0.3, (A & C) - B), "BC": (0.5, -0.3, (B & C) - A), "ABC": (0, 0.1, A & B & C)}
    for x, y, s in pos.values(): ax.text(x, y, len(s), ha="center", va="center", fontsize=12)
    ax.text(-0.9, 1.3, labs[0], ha="center", fontsize=9); ax.text(0.9, 1.3, labs[1], ha="center", fontsize=9); ax.text(0, -1.6, labs[2], ha="center", fontsize=9)
    ax.set_xlim(-1.8, 1.8); ax.set_ylim(-1.8, 1.6); ax.set_aspect("equal"); ax.axis("off")
fig, axs = plt.subplots(2, 4, figsize=(15, 7.5))
for j, (_, _, name) in enumerate(COMPARISONS):
    venn2(axs[0, j], _hits("S2_Validated_PoolB", name), _hits("S4_GlobalMean", name), "S2", "S4", SCHEME_COL["S2_Validated_PoolB"], SCHEME_COL["S4_GlobalMean"])
    axs[0, j].set_title(COMP_SHORT[name], fontsize=10)
    venn3(axs[1, j], [_hits(s_, name) for s_ in ("S1_snRNA", "S2_Validated_PoolB", "S4_GlobalMean")], ["S1", "S2", "S4"],
          [SCHEME_COL["S1_snRNA"], SCHEME_COL["S2_Validated_PoolB"], SCHEME_COL["S4_GlobalMean"]])
fig.suptitle("Overlap of hits (|log2FC| >= 1, p < 0.05). Top: the two primary normalizations. Bottom: S1, S2, S4 (Roberts 2014, Fig 2D)", fontsize=11)
savefig(fig, C10 + "05_venn_S2_vs_S4.png")

# ---- 06 miR-155 and miR-150 under different normalizations (Roberts Fig 2E/F) ----
M6 = ["Raw", "S1_snRNA", "S2_Validated_PoolB", "S4_GlobalMean", "S5_ClusterAware", "S6_MeanEndo"]
def group_profile(m, s_):
    v = -(Q_main.loc[m] - offsets_all[s_])                  # log2 relative abundance
    v = v - v[[f"CD103_Unstim_R{r}" for r in REPS]].mean()  # relative to cDC1 Unstim
    return v
def plot_profiles(mirs, fname, title):
    fig, axs = plt.subplots(len(mirs), len(M6), figsize=(2.6 * len(M6), 2.9 * len(mirs)), sharey="row", squeeze=False)
    for i, m in enumerate(mirs):
        for j, s_ in enumerate(M6):
            ax = axs[i, j]; v = group_profile(m, s_)
            for k, g in enumerate(GROUPS):
                y = v[[f"{g[0]}_{g[1]}_R{r}" for r in REPS]].values
                ax.scatter([k] * len(y), y, s=22, color=GROUP_COL[g], zorder=3)
                ax.errorbar(k, y.mean(), yerr=y.std(ddof=1) / np.sqrt(len(y)), color="black", capsize=3, lw=1, zorder=2)
                ax.plot([k - 0.25, k + 0.25], [y.mean()] * 2, color="black", lw=1.2)
            ax.axhline(0, color="#9E9E9E", lw=0.5); ax.set_xticks(range(4)); ax.set_xticklabels([GLAB2[g] for g in GROUPS], fontsize=6.5)
            ax.set_title(f"{_sn(m)}\n{SHORT[s_]}", fontsize=8.5); _clean(ax)
            if j == 0: ax.set_ylabel("log2 relative to cDC1 Unstim")
    fig.suptitle(title, fontsize=11); fig.tight_layout(); savefig(fig, fname)
plot_profiles(["mmu-miR-155-5p", "hsa-miR-150-5p"], C10 + "06_miR155_miR150_under_normalizations.png",
              "miR-155-5p and miR-150-5p under different normalizations (points = mice, bar = mean +/- SEM; Roberts 2014, Fig 2E/F)")

# ---- 07 detected miRNAs and mean raw Cq per sample (Roberts Fig 3A/B; no spike-ins needed) ----
det = expr.notna().sum(axis=0)
fig, axs = plt.subplots(1, 2, figsize=(12, 4.6))
axs[0].bar(range(8), det.values, color=[GROUP_COL[tuple(u.split("_")[:2])] for u in UNITS], width=0.75)
for k, v in enumerate(det.values): axs[0].text(k, v + 2, int(v), ha="center", fontsize=8)
axs[0].set_xticks(range(8)); axs[0].set_xticklabels([u.replace("_", "\n") for u in UNITS], fontsize=7); axs[0].set_ylabel(f"miRNAs with Cq <= {CQ_GLOBAL_MAX:g}")
axs[0].set_title("Detected miRNAs per sample", fontsize=10); _clean(axs[0])
mc = _com.mean(axis=0)
for k, g in enumerate(GROUPS):
    y = mc[[f"{g[0]}_{g[1]}_R{r}" for r in REPS]].values
    axs[1].scatter([k] * len(y), y, s=40, color=GROUP_COL[g], zorder=3); axs[1].plot([k - 0.25, k + 0.25], [y.mean()] * 2, color="black", lw=1.4)
axs[1].set_xticks(range(4)); axs[1].set_xticklabels([GLAB[g] for g in GROUPS], fontsize=8); axs[1].set_ylabel(f"mean raw Cq of the {len(_com)} common targets")
axs[1].set_title("Mean raw Cq by group (common targets only)", fontsize=10); _clean(axs[1])
fig.suptitle("Detection and global Cq level per sample (Roberts 2014, Fig 3A/B)", fontsize=11); fig.tight_layout()
savefig(fig, C10 + "07_detected_and_meanCq_per_sample.png")
print(f"  Detected miRNAs per sample {int(det.min())}-{int(det.max())}; mean Cq of the {len(_com)} common targets by group: "
      + ", ".join(f"{GLAB[g]} {mc[[f'{g[0]}_{g[1]}_R{r}' for r in REPS]].mean():.2f}" for g in GROUPS))

# ---- 08 raw Cq by condition for the candidate normalizers (Roberts Fig 5) ----
c8 = list(dict.fromkeys(VAL_B + REFS + ["hsa-miR-103a-3p", "hsa-miR-191-5p", "hsa-miR-425-5p", "hsa-miR-484", "hsa-miR-23a-3p", "hsa-miR-16-5p", "hsa-miR-223-3p", "mmu-miR-155-5p"]))
c8 = [m for m in c8 if m in Q_main.index]
nr_, nc_ = int(np.ceil(len(c8) / 4)), 4
fig, axs = plt.subplots(nr_, nc_, figsize=(13, 2.9 * nr_), squeeze=False)
for ax, m in zip(axs.ravel(), c8):
    for k, g in enumerate(GROUPS):
        y = Q_main.loc[m, [f"{g[0]}_{g[1]}_R{r}" for r in REPS]].values
        ax.scatter([k] * len(y), y, s=22, color=GROUP_COL[g], zorder=3); ax.plot([k - 0.25, k + 0.25], [np.nanmean(y)] * 2, color="black", lw=1.2)
    ax.set_xticks(range(4)); ax.set_xticklabels([GLAB2[g] for g in GROUPS], fontsize=6.5); ax.set_title(_sn(m), fontsize=9); _clean(ax)
for ax in axs.ravel()[len(c8):]: ax.axis("off")
for i in range(nr_): axs[i, 0].set_ylabel("raw Cq")
fig.suptitle("Raw Cq of candidate normalizers by group (Roberts 2014, Fig 5)", fontsize=11); fig.tight_layout()
savefig(fig, C10 + "08_raw_Cq_by_condition.png")

# -----------------------------------------------------------------------------
# STEP 22 (cont.) - Part 2: D'haene Figures 1-3 and Faraldi Figures 1, 2 and 4, plus the literature ranks
# -----------------------------------------------------------------------------
# ---- 09 cumulative SD distribution (D'haene Fig 1) ----
M9 = [("Raw", "#9E9E9E"), ("S1_snRNA", SCHEME_COL["S1_snRNA"]), ("S2_Validated_PoolB", SCHEME_COL["S2_Validated_PoolB"]),
      ("S4_GlobalMean", SCHEME_COL["S4_GlobalMean"]), ("S4_LOO", "#2E7D32"), ("S4o_OriginalGM", SCHEME_COL["S4o_OriginalGM"]),
      ("S4g_ModifiedGM", SCHEME_COL["S4g_ModifiedGM"]), ("S5_ClusterAware", SCHEME_COL["S5_ClusterAware"]),
      ("S6_MeanEndo", SCHEME_COL["S6_MeanEndo"]), ("SN_NegControl", "#000000")]
SHORT["S4_LOO"] = "S4 (leave-one-out)"; SHORT["Raw"] = "Raw"
fig, axs = plt.subplots(1, 2, figsize=(13, 5))
for ax, col, ttl in zip(axs, ["SD_dCq", "within_SD_dCq"], ["SD across all 8 samples", "SD within conditions (pooled over 4 groups)"]):
    for k, c in M9:
        v = np.sort(sdcv[k][col].values); ax.plot(v, np.arange(1, len(v) + 1) / len(v), color=c, lw=1.8, label=SHORT.get(k, k))
    ax.set_xlim(0, 2.5); ax.set_xlabel("SD of dCq"); ax.set_ylabel("cumulative fraction of miRNAs"); ax.set_title(ttl, fontsize=10); _clean(ax)
axs[1].legend(fontsize=8, frameon=False, loc="lower right")
fig.suptitle(f"Cumulative distribution of the SD of {len(EVAL)} evaluation miRNAs (not used in any normalizer); curve further left = smaller variation (D'haene et al., Fig 1)", fontsize=10.5)
fig.tight_layout(); savefig(fig, C10 + "09_SD_cumulative_distribution.png")

# ---- 10 miR-17-92 cluster fold changes (D'haene Fig 2) ----
M10 = ["S1_snRNA", "S4o_OriginalGM", "S4g_ModifiedGM", "S4_GlobalMean", "S2_Validated_PoolB"]
def _fc(s_, name, m):
    d = de_all[s_][name]; r = d[d.miRNA_ID == m]
    return 2.0 ** float(r.log2FC.iloc[0]) if len(r) else np.nan
fig, axs = plt.subplots(2, 2, figsize=(14, 8), sharey=True)
w_ = 0.16
for ax, (_, _, name) in zip(axs.ravel(), COMPARISONS):
    for j, s_ in enumerate(M10):
        ax.bar(np.arange(len(m1792)) + (j - 2) * w_, [_fc(s_, name, m) for m in m1792], width=w_, color=SCHEME_COL[s_], label=SHORT[s_])
    ax.axhline(1, color="black", lw=0.8)
    ax.set_xticks(range(len(m1792))); ax.set_xticklabels([re.sub(r"^hsa-","",m) for m in m1792], rotation=60, ha="right", fontsize=7.5)
    ax.set_title(COMP_SHORT[name], fontsize=10); ax.set_ylabel("fold change (2^log2FC)"); _clean(ax)
axs[0, 0].legend(fontsize=8, frameon=False, ncol=3)
fig.suptitle("Fold change of the miR-17-92 members on the panel under different normalizations (D'haene et al., Fig 2). Members are co-transcribed, so they are expected to move together", fontsize=10.5)
fig.tight_layout(); savefig(fig, C10 + "10_miR17_92_fold_change.png")

# ---- 11 waterfall, S1 vs S4 (D'haene Fig 3) ----
fig, axs = plt.subplots(1, 4, figsize=(17, 4.6), sharey=True)
for ax, (_, _, name) in zip(axs, COMPARISONS):
    for s_, c, lw_ in [("S1_snRNA", SCHEME_COL["S1_snRNA"], 1.0), ("S4_GlobalMean", SCHEME_COL["S4_GlobalMean"], 1.0), ("S2_Validated_PoolB", SCHEME_COL["S2_Validated_PoolB"], 0.6)]:
        d = de_all[s_][name]; v = np.sort(d.log2FC.values)
        if s_ == "S2_Validated_PoolB": ax.plot(range(len(v)), v, color=c, lw=1.6, label=SHORT[s_])
        else: ax.bar(range(len(v)), v, color=c, width=1.0, alpha=0.75, label=SHORT[s_])
    ax.axhline(0, color="black", lw=0.6); ax.axhline(1, color="#9E9E9E", lw=0.5, ls="--"); ax.axhline(-1, color="#9E9E9E", lw=0.5, ls="--")
    ax.set_title(COMP_SHORT[name], fontsize=10); ax.set_xlabel("miRNAs sorted by log2FC"); _clean(ax)
axs[0].set_ylabel("log2FC"); axs[0].legend(fontsize=8, frameon=False)
fig.suptitle("Waterfall plots of log2FC with each normalization sorted separately (D'haene et al., Fig 3). Dashed lines: |log2FC| = 1", fontsize=10.5)
fig.tight_layout(); savefig(fig, C10 + "11_waterfall_S1_vs_S4.png")
print("  Fraction of miRNAs with log2FC < 0 (S1 | S2 | S4), by comparison: " + "; ".join(
    f"{COMP_SHORT[n]} {(de_all['S1_snRNA'][n].log2FC<0).mean():.2f} | {(de_all['S2_Validated_PoolB'][n].log2FC<0).mean():.2f} | {(de_all['S4_GlobalMean'][n].log2FC<0).mean():.2f}" for _, _, n in COMPARISONS))

# ---- 12 NormFinder bars and SD-stopping curve (Faraldi Fig 1a/b) ----
top40 = list(nfB.index[:40])
skipped = [m for m in nf_list[:STOP_CURVE_N] if m not in L6]
fig, axs = plt.subplots(1, 2, figsize=(15, 5.2), gridspec_kw={"width_ratios": [1.5, 1]})
cols = ["black" if m in REF_S6 else ("#9E9E9E" if m in skipped else "white") for m in top40]
axs[0].bar(range(40), nfB.loc[top40].values, color=cols, edgecolor="black", lw=0.8)
axs[0].set_xticks(range(40)); axs[0].set_xticklabels([_sn(m) for m in top40], rotation=90, fontsize=7)
axs[0].set_ylabel("NormFinder-type stability value"); axs[0].set_title("40 most stable miRNAs in Pool B", fontsize=10); _clean(axs[0])
axs[0].legend(handles=[Patch(facecolor="black", edgecolor="black", label=f"S6 mean (n = {K6})"), Patch(facecolor="#9E9E9E", edgecolor="black", label="skipped (same cluster as a higher-ranked miRNA)"),
                       Patch(facecolor="white", edgecolor="black", label="not in S6")], fontsize=8, frameon=False, loc="upper left")
axs[1].plot(stop.n_miRNAs_in_mean, stop.mean_SD_dCq_over_8_samples, "o-", color="black", ms=3.5)
axs[1].axvline(K6, color="#C62828", ls="--", lw=1); axs[1].text(K6 + 0.5, stop.mean_SD_dCq_over_8_samples.max() * 0.99, f"n = {K6} (fixed)", color="#C62828", fontsize=8.5, va="top")
axs[1].set_xlabel("number of miRNAs in the mean"); axs[1].set_ylabel("mean SD of dCq over the other miRNAs"); _clean(axs[1])
axs[1].set_title("SD-stopping curve (our analogue of Acc.SD; not the GenEx calculation)", fontsize=10)
fig.suptitle("Selection of the endogenous mean (Faraldi et al. 2019, Fig 1a/b). The curve falls steadily with no interior minimum, so n is a choice", fontsize=10.5)
fig.tight_layout(); savefig(fig, C10 + "12_NormFinder_stability_and_SD_stopping.png")

# ---- 13 median CV by method (Faraldi Fig 2a) ----
M13 = ["Raw", "S1_snRNA", "S2_Validated_PoolB", "S4_GlobalMean", "S4_LOO", "S4o_OriginalGM", "S4g_ModifiedGM", "S5_ClusterAware", "S6_MeanEndo", "SN_NegControl"]
sing = [("single:" + m, lit_lab.get(m, _sn(m))) for m in ["hsa-miR-23a-3p", "hsa-miR-103a-3p", "hsa-miR-425-5p", "hsa-miR-16-5p", "hsa-miR-21-5p", "hsa-miR-142-3p"] if "single:" + m in sdcv]
fig, axs = plt.subplots(1, 2, figsize=(15, 5), sharey=True)
for ax, col, ttl in zip(axs, ["CV_pct", "within_CV_pct"], ["CV across all 8 samples", "CV within conditions (pooled)"]):
    keys = M13 + [k for k, _ in sing]; labs = [SHORT.get(k, k) for k in M13] + [l + "\n(single)" for _, l in sing]
    med = [sdcv[k][col].median() for k in keys]; q1 = [sdcv[k][col].quantile(0.25) for k in keys]; q3 = [sdcv[k][col].quantile(0.75) for k in keys]
    cc = [dict(M9).get(k, "#BDBDBD") for k in keys]
    ax.bar(range(len(keys)), med, yerr=[np.array(med) - np.array(q1), np.array(q3) - np.array(med)], color=cc, capsize=3, ecolor="black", width=0.7)
    for k, v in enumerate(med): ax.text(k, q3[k] + 3, f"{v:.0f}", ha="center", fontsize=7.5)
    ax.set_xticks(range(len(keys))); ax.set_xticklabels(labs, rotation=60, ha="right", fontsize=8); ax.set_title(ttl, fontsize=10); _clean(ax)
axs[0].set_ylabel(f"CV% of 2^-dCq (median and IQR over {len(EVAL)} miRNAs)")
fig.suptitle("Variability of the evaluation miRNAs by normalization (Faraldi et al. 2019, Fig 2a). The 8 samples include real biology, so lower is not proof of a better method", fontsize=10.5)
fig.tight_layout(); savefig(fig, C10 + "13_CV_bars_by_method.png")

# ---- 14 CV histograms (Faraldi Fig 2b) ----
M14 = ["Raw", "S1_snRNA", "S2_Validated_PoolB", "S4_LOO", "S5_ClusterAware", "S6_MeanEndo"]
bins = np.linspace(0, 160, 33)
fig, axs = plt.subplots(2, 3, figsize=(14, 7), sharex=True, sharey=True)
for ax, k in zip(axs.ravel(), M14):
    v = sdcv[k].CV_pct.values
    ax.hist(np.clip(v, 0, 160), bins=bins, color=dict(M9)[k], alpha=0.8, edgecolor="white")
    ax.axvline(np.median(v), color="black", lw=1.2); ax.text(np.median(v) + 2, ax.get_ylim()[1] * 0.92, f"median {np.median(v):.0f}%", fontsize=8.5)
    ax.set_title(SHORT[k], fontsize=10); _clean(ax)
for ax in axs[1]: ax.set_xlabel("CV% (values above 160 are in the last bin)")
for ax in axs[:, 0]: ax.set_ylabel("number of miRNAs")
fig.suptitle("Distribution of the CV of the evaluation miRNAs, common bins (Faraldi et al. 2019, Fig 2b)", fontsize=11)
fig.tight_layout(); savefig(fig, C10 + "14_CV_histograms.png")

# ---- 15 profiles of the four robust hits (Faraldi Fig 4) ----
plot_profiles(robust_ids, C10 + "15_profiles_robust_hits.png", "Group profiles of the four hits found under all four original schemes (points = mice, bar = mean +/- SEM; Faraldi et al. 2019, Fig 4)")

# ---- 16 literature miRNAs in Pool B (Faraldi / Roberts / D'haene reference lists) ----
lr = lit_df.copy(); lr["PoolB_rank"] = pd.to_numeric(lr.PoolB_rank, errors="coerce")
lr = lr.sort_values(["PoolB_rank", "label"], na_position="last").reset_index(drop=True)
fig, ax = plt.subplots(figsize=(11, 0.34 * len(lr) + 1.6))
for k, r in lr.iterrows():
    lab = f"{r.label}  ({r.source.split()[0]})"
    if np.isnan(r.PoolB_rank):
        ax.text(2, k, "not a Pool B candidate" if "on panel" in r.status else "not on the panel", va="center", fontsize=8, color="#616161")
    else:
        ax.barh(k, r.PoolB_rank, color=ROLE_COL[r.role], height=0.7); ax.text(r.PoolB_rank + 2, k, f"{int(r.PoolB_rank)}", va="center", fontsize=8)
ax.set_yticks(range(len(lr))); ax.set_yticklabels([f"{r.label}  ({r.source.split()[0]})" for _, r in lr.iterrows()], fontsize=8); ax.set_ylim(len(lr) - 0.3, -1.4)
q_ = int(np.ceil(len(elig_ids) / 4)); ax.axvline(q_, color="black", ls="--", lw=0.9); ax.text(q_ + 1, -0.9, f"top quarter (rank <= {q_})", fontsize=8)
ax.set_xlim(0, len(elig_ids)); ax.set_xlabel(f"Pool B rank out of {len(elig_ids)} (1 = most stable)")
ax.legend(handles=[Patch(color=c, label=k) for k, c in ROLE_COL.items()], title="role in the paper", fontsize=8, frameon=False, loc="lower right")
ax.set_title("Where the miRNAs named in the three papers sit in our stability ranking", fontsize=11); _clean(ax)
fig.tight_layout(); savefig(fig, C10 + "16_literature_ranks_in_PoolB.png")

# -----------------------------------------------------------------------------
# STEP 23 - Excel workbook with live formulas for the SD / CV benchmark (Approach10C_Benchmark.xlsx)
#   RawCq (values) -> Offsets (AVERAGE formulas) -> dCq_<method> sheets (formulas) -> Benchmark (MEDIAN formulas + Python value + Match?)
#   S4o and S4g offsets are written as values because they come from the Python-side modified geometric-mean code.
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 23 - Excel workbook (Approach10C_Benchmark.xlsx)\n" + "=" * 65)
from openpyxl.utils import get_column_letter as _L
HDR = PatternFill("solid", fgColor="D9E2F3"); BOLD = Font(bold=True)
XL_METHODS = ["Raw", "S1_snRNA", "S2_Validated_PoolB", "S4_GlobalMean", "S4_LOO", "S4o_OriginalGM", "S4g_ModifiedGM", "S5_ClusterAware", "S6_MeanEndo", "SN_NegControl"]
XL_NAME = {m: ("dCq_" + SHORT.get(m, m).replace(" (leave-one-out)", "_LOO")) for m in XL_METHODS}
wbx = Workbook()
ws = wbx.active; ws.title = "README"
for i, t in enumerate([
    "Approach 10C benchmark workbook (SD and CV of dCq for the evaluation miRNAs under each normalization)",
    "RawCq: raw Cq of the Pool B miRNAs (values from the matrix).",
    "Offsets: the per-sample normalizer for each scheme. Reference-based schemes and S4 are AVERAGE formulas on RawCq; S4o and S4g are values from the Python code (modified geometric mean).",
    "dCq_<method>: dCq = Cq - offset for the evaluation miRNAs (Pool B miRNAs not used as a normalizer in any scheme), then 2^-dCq, SD, CV%, within-condition SD and CV%, all as formulas.",
    "S4_LOO uses a leave-one-out mean (the miRNA itself is excluded from its own normalizer).",
    "Benchmark: MEDIAN formulas, the value computed in Python, and a check that the two agree (Match? = TRUE).",
    "CV% = SD / mean of the linear values 2^-dCq x 100. Within-condition values pool the four groups (two mice each).",
    "The 8 samples contain real biology, so a lower SD or CV is not proof of a better method.",
    "Formulas calculate when the file is opened in Excel; the file was written by script and cached values are empty until then."]):
    ws.cell(row=i + 1, column=1, value=t)
ws["A1"].font = Font(bold=True, size=12); ws.column_dimensions["A"].width = 150

# Literature table
wl = wbx.create_sheet("Literature_refs")
cols_l = ["label", "source", "reported", "role", "panel_ID", "n_detected_of_8", "mean_Cq_detected", "status", "PoolB_rank", "PoolB_n", "SD_Cq", "geNorm_M", "NormFinder_rank", "Validated", "cluster_mates_in_PoolB"]
for j, c in enumerate(cols_l, 1):
    cell = wl.cell(row=1, column=j, value=c); cell.font = BOLD; cell.fill = HDR
for i, r in enumerate(lit_df[cols_l].itertuples(index=False), 2):
    for j, v in enumerate(r, 1):
        wl.cell(row=i, column=j, value=None if (isinstance(v, float) and np.isnan(v)) else (bool(v) if isinstance(v, (np.bool_,)) else v))
for j in range(1, len(cols_l) + 1): wl.column_dimensions[_L(j)].width = 18
wl.freeze_panes = "A2"

# RawCq
wr = wbx.create_sheet("RawCq")
wr.cell(row=1, column=1, value="miRNA_ID").font = BOLD
for j, u in enumerate(UNITS, 2):
    c_ = wr.cell(row=1, column=j, value=u); c_.font = BOLD; c_.fill = HDR
RAWROW = {}
for i, m in enumerate(elig_ids, 2):
    wr.cell(row=i, column=1, value=m); RAWROW[m] = i
    for j, u in enumerate(UNITS, 2):
        v = Q_main.loc[m, u]
        if not np.isnan(v): wr.cell(row=i, column=j, value=float(v))
wr.column_dimensions["A"].width = 22; wr.freeze_panes = "B2"
R1, R2 = 2, len(elig_ids) + 1
assert not Q_main.loc[elig_ids, UNITS].isna().any().any(), "NaN in Pool B: the blank-cell handling would need an IF()"

# Offsets
wo = wbx.create_sheet("Offsets")
wo.cell(row=1, column=1, value="method").font = BOLD; wo.cell(row=1, column=10, value="how it is built").font = BOLD
for j, u in enumerate(UNITS, 2):
    c_ = wo.cell(row=1, column=j, value=u); c_.font = BOLD; c_.fill = HDR
OFFROW = {}
for i, mth in enumerate([m for m in XL_METHODS if m != "S4_LOO"], 2):
    OFFROW[mth] = i; wo.cell(row=i, column=1, value=SHORT.get(mth, mth))
    for j, u in enumerate(UNITS, 2):
        L_ = _L(j)
        if mth == "Raw": wo.cell(row=i, column=j, value=0); how = "no normalization (offset 0)"
        elif mth == "S4_GlobalMean": wo.cell(row=i, column=j, value=f"=AVERAGE(RawCq!{L_}{R1}:{L_}{R2})"); how = f"mean of all {len(elig_ids)} Pool B miRNAs"
        elif mth in ("S4o_OriginalGM", "S4g_ModifiedGM"): wo.cell(row=i, column=j, value=float(offsets_all[mth][u])); how = "value from Python (modified geometric mean)"
        else:
            refs_ = ref_all[mth]; wo.cell(row=i, column=j, value="=AVERAGE(" + ",".join(f"RawCq!{L_}{RAWROW[m]}" for m in refs_) + ")")
            how = "mean of: " + ", ".join(refs_)
    wo.cell(row=i, column=10, value=how)
wo.column_dimensions["A"].width = 12; wo.column_dimensions["J"].width = 90; wo.freeze_panes = "B2"

# dCq sheets
for mth in XL_METHODS:
    wd = wbx.create_sheet(XL_NAME[mth]); dm_ = meth[mth]
    heads = ["miRNA_ID"] + list(UNITS) + ["lin_" + u for u in UNITS] + ["SD_dCq", "CV_pct", "within_SD_dCq", "within_CV_pct"]
    for j, h in enumerate(heads, 1):
        c_ = wd.cell(row=1, column=j, value=h); c_.font = BOLD; c_.fill = HDR
    for i, m in enumerate(EVAL, 2):
        rr = RAWROW[m]; wd.cell(row=i, column=1, value=m)
        for j, u in enumerate(UNITS, 2):
            L_ = _L(j)
            if mth == "S4_LOO": f = f"=RawCq!{L_}{rr}-(SUM(RawCq!{L_}${R1}:{L_}${R2})-RawCq!{L_}{rr})/{len(elig_ids) - 1}"
            else: f = f"=RawCq!{L_}{rr}-Offsets!{L_}${OFFROW[mth]}"
            wd.cell(row=i, column=j, value=f)
            wd.cell(row=i, column=j + 8, value=f"=2^(-{L_}{i})")
        wd.cell(row=i, column=18, value=f"=STDEV(B{i}:I{i})")
        wd.cell(row=i, column=19, value=f"=STDEV(J{i}:Q{i})/AVERAGE(J{i}:Q{i})*100")
        wd.cell(row=i, column=20, value=f"=SQRT(AVERAGE(VAR(B{i}:C{i}),VAR(D{i}:E{i}),VAR(F{i}:G{i}),VAR(H{i}:I{i})))")
        wd.cell(row=i, column=21, value=f"=100*SQRT(AVERAGE((STDEV(J{i}:K{i})/AVERAGE(J{i}:K{i}))^2,(STDEV(L{i}:M{i})/AVERAGE(L{i}:M{i}))^2,(STDEV(N{i}:O{i})/AVERAGE(N{i}:O{i}))^2,(STDEV(P{i}:Q{i})/AVERAGE(P{i}:Q{i}))^2))")
    wd.column_dimensions["A"].width = 22; wd.freeze_panes = "B2"
LASTE = len(EVAL) + 1

# Benchmark
wbk = wbx.create_sheet("Benchmark")
mets = [("median SD of dCq", "R", "median_SD"), ("median CV %", "S", "median_CV_pct"), ("median within-condition SD", "T", "median_within_SD"), ("median within-condition CV %", "U", "median_within_CV_pct")]
wbk.cell(row=1, column=1, value="method").font = BOLD
for k, (nm, _, _) in enumerate(mets):
    for t, lab in enumerate([nm + " (Excel)", "Python value", "Match?"]):
        c_ = wbk.cell(row=1, column=2 + 3 * k + t, value=lab); c_.font = BOLD; c_.fill = HDR
for i, mth in enumerate(XL_METHODS, 2):
    wbk.cell(row=i, column=1, value=SHORT.get(mth, mth))
    for k, (_, col, key) in enumerate(mets):
        c0 = 2 + 3 * k
        wbk.cell(row=i, column=c0, value=f"=MEDIAN({XL_NAME[mth]}!{col}2:{col}{LASTE})")
        wbk.cell(row=i, column=c0 + 1, value=float(bench.loc[mth, key]))
        wbk.cell(row=i, column=c0 + 2, value=f"=ABS({_L(c0)}{i}-{_L(c0 + 1)}{i})<0.000001")
wbk.cell(row=len(XL_METHODS) + 3, column=1, value=f"Evaluation set: {len(EVAL)} Pool B miRNAs that are not used as a normalizer in any scheme.")
wbk.column_dimensions["A"].width = 14
for j in range(2, 14): wbk.column_dimensions[_L(j)].width = 20
wbk.freeze_panes = "B2"
wbx.move_sheet("Benchmark", offset=-(len(wbx.sheetnames) - 2))
wbx.calculation.fullCalcOnLoad = True
XLSX = os.path.join(RESULTS_DIR, "Approach10C_Benchmark.xlsx"); wbx.save(XLSX)
print(f"  Saved: {XLSX}  (sheets: {', '.join(wbx.sheetnames)})")

# --- read-back check: evaluate the written formulas in Python and compare with the pipeline values ---
import openpyxl as _ox
_w = _ox.load_workbook(XLSX); _raw = _w["RawCq"]
_idrow = {_raw.cell(row=i, column=1).value: i for i in range(2, R2 + 1)}
def _rv(col, row): return _raw.cell(row=row, column=col).value
_ok = True
for mth in OFFROW:
    for j, u in enumerate(UNITS, 2):
        f = _w["Offsets"].cell(row=OFFROW[mth], column=j).value
        if isinstance(f, str) and f.startswith("=AVERAGE("):
            cells = re.findall(r"RawCq!([A-Z]+)(\d+)", f)
            val = np.mean([_rv(j, int(r)) for _, r in cells]) if ":" not in f else np.mean([_rv(j, r) for r in range(R1, R2 + 1)])
            ids_ = [_raw.cell(row=int(r), column=1).value for _, r in cells]
            if ":" not in f and sorted(ids_) != sorted(ref_all[mth]): _ok = False
        else: val = f
        if abs(val - float(offsets_all[mth][u])) > 1e-9: _ok = False; print("   offset mismatch", mth, u, val, offsets_all[mth][u])
print("  Read-back: offset formulas reproduce the Python offsets and use the intended reference rows:", _ok)
_bad = 0
for mth in XL_METHODS:
    wd = _w[XL_NAME[mth]]; chk = meth[mth]
    for i in range(2, LASTE + 1):
        m = wd.cell(row=i, column=1).value; rr = _idrow[m]
        for j, u in enumerate(UNITS, 2):
            f = wd.cell(row=i, column=j).value
            if mth == "S4_LOO":
                mm = re.match(r"=RawCq!([A-Z]+)(\d+)-\(SUM\(RawCq!([A-Z]+)\$(\d+):([A-Z]+)\$(\d+)\)-RawCq!([A-Z]+)(\d+)\)/(\d+)$", f)
                assert mm and int(mm.group(2)) == rr and int(mm.group(8)) == rr, f
                v = _rv(j, rr) - (sum(_rv(j, k) for k in range(R1, R2 + 1)) - _rv(j, rr)) / int(mm.group(9))
            else:
                mm = re.match(r"=RawCq!([A-Z]+)(\d+)-Offsets!([A-Z]+)\$(\d+)$", f)
                assert mm and int(mm.group(2)) == rr and int(mm.group(4)) == OFFROW[mth], f
                o_ = _w["Offsets"].cell(row=OFFROW[mth], column=j).value
                if isinstance(o_, str):
                    cells = re.findall(r"RawCq!([A-Z]+)(\d+)", o_)
                    o_ = np.mean([_rv(j, int(r)) for _, r in cells]) if ":" not in o_ else np.mean([_rv(j, k) for k in range(R1, R2 + 1)])
                v = _rv(j, rr) - o_
            if abs(v - float(chk.loc[m, u])) > 1e-9: _bad += 1
print(f"  Read-back: dCq formulas in {len(XL_METHODS)} sheets x {len(EVAL)} miRNAs x 8 samples: {_bad} mismatches against the Python matrices")
_f = _w[XL_NAME["S2_Validated_PoolB"]]
print("  Example formulas (dCq_S2 row 2):", _f["B2"].value, "|", _f["J2"].value, "|", _f["R2"].value, "|", _f["S2"].value)
print("  Benchmark sheet, example:", _w["Benchmark"]["B3"].value, "|", _w["Benchmark"]["D3"].value)

print("\n" + "=" * 65 + "\nAPPROACH 10C COMPLETE\n" + "=" * 65)
print(f"  Results: {RESULTS_DIR} (files starting A10C_ and Approach10C_Benchmark.xlsx)\n  Plots:   {PLOTS_DIR} (A10C_01 to A10C_16)")
print("  Report back: the Step 18 literature table and cluster lines, the Step 19 DE-count table and offset SDs,")
print("               the Step 20 SD / CV benchmark table, the Step 21 miR-155 / miR-150 / miR-17-92 lines,")
print("               and the three 'Read-back' lines of Step 23.")

# =============================================================================
# =============================================================================
# APPROACH 10D - MA PLOTS AND HEATMAPS (appended; nothing above this line is changed)
# =============================================================================
# Approach 10 produced a volcano (S2 only) but no MA plot and no heatmap. This section adds both for every
# normalization scheme, from the objects already in memory: de_s (DE tables), dcq (delta Cq matrices), Q_main (true Cq).
#   STEP 24  MA plots        one 2 x 2 figure per scheme (four comparisons)       A10D_01_MA_<scheme>.png
#   STEP 25  Heatmaps        top-N miRNAs by lowest p, row z-score of -dCq        A10D_02_heatmap_<scheme>.png
#   STEP 26  Raw-Cq heatmaps same miRNAs and order, row z-score of -Cq            A10D_03_heatmap_rawCq_<scheme>.png
# Output tables: A10D_MA_plot_data.csv, A10D_heatmap_top<N>_<scheme>.csv (in RESULTS_DIR)
# Uses only numpy / pandas / matplotlib. Names start with d10_ so no earlier variable is overwritten.
# =============================================================================
from matplotlib.patches import Patch as d10_Patch

D10_SCHEMES = list(SCHEMES)             # <-- FILL IN: schemes to plot, e.g. ["S2_Validated_PoolB", "S4_GlobalMean"]
D10_LABEL_N = 8                          # <-- FILL IN: max hits labelled per MA panel (lowest p first)
D10_TOP_N = HEATMAP_TOP_N                # <-- FILL IN: miRNAs per heatmap (30 by default)
D10_MIN_VALUES = 6                       # heatmap rows need >= 6 of 8 values (the rest are shown grey)
D10_UP, D10_DN, D10_NS = "#C62828", "#1565C0", "#B0BEC5"
D10_HIT_COL = {1: D10_UP, -1: D10_DN, 0: "#F5F5F5"}

d10_comp_names = [n_ for _, _, n_ in COMPARISONS]

def d10_group_bar(ax):
    ax.imshow(np.array([[matplotlib.colors.to_rgb(GROUP_COL[(u.split("_")[0], u.split("_")[1])]) for u in UNITS]]), aspect="auto")
    ax.set_xticks([]); ax.set_yticks([])

def d10_group_legend(fig, y=0.005):
    h = [d10_Patch(color=GROUP_COL[g], label=f"{'cDC1' if g[0] == 'CD103' else 'cDC2'} {g[1]}") for g in GROUPS]
    fig.legend(handles=h, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.45, y), title="sample group (bar above heatmap)", title_fontsize=8)

def d10_repel(fig, ax, anns, obstacles, pad=3, iters=2000):
    """Move labels (display pixels) until none overlaps another label or a hit marker. Returns (overlaps, outside)."""
    if not anns:
        return 0, 0
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    wh = np.array([[matplotlib.text.Text.get_window_extent(a, rend).width,
                    matplotlib.text.Text.get_window_extent(a, rend).height] for a in anns]) / 2 + pad
    pos = np.array([ax.transData.transform(a.get_position()) for a in anns], dtype=float)
    box = ax.get_window_extent(); lo = np.array([box.x0, box.y0]); hi = np.array([box.x1, box.y1])
    n = len(anns)
    for it in range(iters):
        moved = False
        for i in range(n):
            for j in range(i + 1, n):
                d = pos[i] - pos[j]
                ox, oy = wh[i, 0] + wh[j, 0] - abs(d[0]), wh[i, 1] + wh[j, 1] - abs(d[1])
                if ox > 0 and oy > 0:
                    moved = True
                    if oy <= ox:
                        sg = np.sign(d[1]) if d[1] != 0 else (1 if i < j else -1)
                        pos[i, 1] += sg * (oy / 2 + 0.5); pos[j, 1] -= sg * (oy / 2 + 0.5)
                    else:
                        sg = np.sign(d[0]) if d[0] != 0 else (1 if i < j else -1)
                        pos[i, 0] += sg * (ox / 2 + 0.5); pos[j, 0] -= sg * (ox / 2 + 0.5)
            for (x, y, hw, hh) in obstacles:
                d = pos[i] - np.array([x, y])
                ox, oy = wh[i, 0] + hw - abs(d[0]), wh[i, 1] + hh - abs(d[1])
                if ox > 0 and oy > 0:
                    moved = True
                    if oy <= ox:
                        pos[i, 1] += (np.sign(d[1]) if d[1] != 0 else 1) * (oy + 0.5)
                    else:
                        pos[i, 0] += (np.sign(d[0]) if d[0] != 0 else 1) * (ox + 0.5)
            pos[i] = np.minimum(np.maximum(pos[i], lo + wh[i]), hi - wh[i])
        if not moved:
            break
    inv = ax.transData.inverted()
    for a, q in zip(anns, pos):
        a.set_position(tuple(inv.transform(q)))
    fig.canvas.draw(); rend = fig.canvas.get_renderer()
    bbs = [matplotlib.text.Text.get_window_extent(a, rend) for a in anns]
    over = sum(bbs[i].overlaps(bbs[j]) for i in range(n) for j in range(i + 1, n))
    over += sum(1 for b in bbs for (x, y, hw, hh) in obstacles if b.x0 < x + hw and b.x1 > x - hw and b.y0 < y + hh and b.y1 > y - hh)
    outside = sum(1 for b in bbs if b.x0 < box.x0 or b.x1 > box.x1 or b.y0 < box.y0 or b.y1 > box.y1)
    return over, outside

# -----------------------------------------------------------------------------
# STEP 24 - MA PLOTS (x = A = mean delta Cq of the two groups, lower = more expressed; y = M = log2FC)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 24 - MA plots (all comparisons, every scheme)\n" + "=" * 65)
d10_ma_rows = []
for d10_s in D10_SCHEMES:
    d10_fig, d10_axes = plt.subplots(2, 2, figsize=(13, 10))
    for d10_ax, d10_name in zip(d10_axes.ravel(), d10_comp_names):
        d10_de = de_s[d10_s][d10_name].dropna(subset=["log2FC", "p_value"]).copy()
        d10_de["A"] = (d10_de["mean_delta_Cq_A"] + d10_de["mean_delta_Cq_B"]) / 2
        d10_up = d10_de["significant"] & (d10_de["log2FC"] > 0)
        d10_dn = d10_de["significant"] & (d10_de["log2FC"] < 0)
        d10_ns = ~d10_de["significant"]
        d10_ax.scatter(d10_de.loc[d10_ns, "A"], d10_de.loc[d10_ns, "log2FC"], c=D10_NS, s=22, alpha=0.7, linewidths=0.3, edgecolors="white", zorder=2)
        d10_ax.scatter(d10_de.loc[d10_up, "A"], d10_de.loc[d10_up, "log2FC"], c=D10_UP, s=48, linewidths=0.5, edgecolors="black", zorder=4)
        d10_ax.scatter(d10_de.loc[d10_dn, "A"], d10_de.loc[d10_dn, "log2FC"], c=D10_DN, s=48, linewidths=0.5, edgecolors="black", zorder=4)
        d10_ax.axhline(0, color="black", lw=1.0, zorder=1)
        for d10_v in (LOG2FC_THRESH, -LOG2FC_THRESH):
            d10_ax.axhline(d10_v, color="black", lw=0.8, ls="--", alpha=0.5, zorder=1)
        # generous padding so labels and markers never touch the frame
        d10_xr = d10_de["A"].max() - d10_de["A"].min(); d10_yr = max(d10_de["log2FC"].max(), LOG2FC_THRESH + 0.5) - min(d10_de["log2FC"].min(), -LOG2FC_THRESH - 0.5)
        d10_ax.set_xlim(d10_de["A"].min() - 0.08 * d10_xr, d10_de["A"].max() + 0.08 * d10_xr)
        d10_ax.set_ylim(min(d10_de["log2FC"].min(), -LOG2FC_THRESH - 0.5) - 0.10 * d10_yr, max(d10_de["log2FC"].max(), LOG2FC_THRESH + 0.5) + 0.10 * d10_yr)
        d10_ax.set_xlabel("A = mean delta Cq of the two groups (lower = more expressed)", fontsize=9)
        d10_ax.set_ylabel("M = log2 fold change (B vs A)", fontsize=9)
        d10_ax.set_title(f"{COMP_SHORT[d10_name]}  ({d10_name})\nUp n={int(d10_up.sum())}, down n={int(d10_dn.sum())}, not significant n={int(d10_ns.sum())}", fontsize=10)
        # labels for the hits (lowest p first), pushed apart so none overlap
        d10_hits = d10_de[d10_de["significant"]].nsmallest(D10_LABEL_N, "p_value")
        d10_fig.canvas.draw()
        d10_obs = [(*d10_ax.transData.transform((x_, y_)), 6, 6) for x_, y_ in zip(d10_de.loc[d10_de["significant"], "A"], d10_de.loc[d10_de["significant"], "log2FC"])]
        # label as many of the lowest-p hits as fit without any overlap (fewer labels in crowded panels; all hits are in the CSV)
        for d10_k in range(len(d10_hits), -1, -1):
            d10_anns = []
            for _, d10_r in d10_hits.head(d10_k).iterrows():
                d10_anns.append(d10_ax.annotate(d10_r["miRNA_ID"], xy=(d10_r["A"], d10_r["log2FC"]),
                                                xytext=(d10_r["A"], d10_r["log2FC"] + (0.25 if d10_r["log2FC"] > 0 else -0.25)), textcoords="data",
                                                fontsize=7.5, ha="center", va="center", zorder=6,
                                                arrowprops=dict(arrowstyle="-", color="grey", lw=0.5, shrinkA=0, shrinkB=2),
                                                bbox=dict(boxstyle="round,pad=0.12", fc="white", ec="none", alpha=0.85)))
            d10_over, d10_out = d10_repel(d10_fig, d10_ax, d10_anns, d10_obs)
            if d10_over == 0 and d10_out == 0:
                break
            for a_ in d10_anns:
                a_.remove()
        if d10_k < len(d10_hits):
            print(f"  [note] {d10_s} / {d10_name}: labelled {d10_k} of {int(d10_de['significant'].sum())} hits (the rest would overlap); all hits are in A10D_MA_plot_data.csv")
        for _, d10_r in d10_de.iterrows():
            d10_ma_rows.append({"scheme": d10_s, "comparison": d10_name, "miRNA_ID": d10_r["miRNA_ID"], "panel": d10_r["panel"],
                                "A_mean_delta_Cq": d10_r["A"], "M_log2FC": d10_r["log2FC"], "p_value": d10_r["p_value"], "significant": bool(d10_r["significant"])})
    d10_fig.suptitle(f"MA plots - {SCHEME_LABEL[d10_s]} (Welch unpaired, n = 2 per group)", fontsize=12, y=1.0)
    d10_fig.legend(handles=[d10_Patch(color=D10_UP, label=f"up in group B (p<{P_THRESH:g} and |log2FC|>={LOG2FC_THRESH:g})"),
                            d10_Patch(color=D10_DN, label="down in group B (same rule)"), d10_Patch(color=D10_NS, label="not significant")],
                   loc="lower center", ncol=3, frameon=False, fontsize=9)
    d10_fig.tight_layout(rect=(0, 0.035, 1, 0.98))
    savefig(d10_fig, f"A10D_01_MA_{d10_s}.png")
d10_ma = pd.DataFrame(d10_ma_rows)
d10_ma.round(5).to_csv(os.path.join(RESULTS_DIR, "A10D_MA_plot_data.csv"), index=False)
print(f"  Saved table: A10D_MA_plot_data.csv ({len(d10_ma)} rows)")

# -----------------------------------------------------------------------------
# STEP 25 / 26 - HEATMAPS (-dCq and raw Cq), top-N miRNAs by the lowest p over the four comparisons
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + "\nSTEP 25 / 26 - Heatmaps (-dCq and raw Cq, same miRNAs, same order)\n" + "=" * 65)

def d10_zrows(M):
    arr = M.values.astype(float)
    mu, sd = np.nanmean(arr, axis=1, keepdims=True), np.nanstd(arr, axis=1, keepdims=True)
    sd[sd == 0] = 1.0
    return (arr - mu) / sd

def d10_heatmap(M, hit_mat, title, cbar_label, fname, with_hits):
    """M = miRNAs x 8 samples (higher = more expressed). Row z-score, groups ordered as UNITS, grey = missing."""
    n = len(M)
    arr = d10_zrows(M)
    cm = plt.get_cmap("RdBu_r").copy(); cm.set_bad("#D9D9D9")
    fig_h = 0.30 * n + 3.6
    fig = plt.figure(figsize=(10.5 if with_hits else 8.5, fig_h))
    wr = [8, 2.6, 0.45] if with_hits else [8, 0.45]
    gs = fig.add_gridspec(2, len(wr), height_ratios=[0.35, n], width_ratios=wr, hspace=0.03, wspace=0.10,
                          left=0.22, right=0.93, top=1 - 0.9 / fig_h, bottom=2.0 / fig_h)
    axb, ax = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0])
    d10_group_bar(axb)
    im = ax.imshow(np.ma.masked_invalid(arr), cmap=cm, vmin=-2, vmax=2, aspect="auto")
    ax.set_xticks(range(len(UNITS))); ax.set_xticklabels([unit_label(u) for u in UNITS], rotation=60, ha="right", fontsize=8)
    ax.set_yticks(range(n)); ax.set_yticklabels([f"{m}  ({panel_of.get(m, '?')})" for m in M.index], fontsize=7.5)
    axb.set_title(title, fontsize=10, loc="left")
    if with_hits:
        axh = fig.add_subplot(gs[1, 1])
        hit_cm = matplotlib.colors.ListedColormap([D10_HIT_COL[-1], D10_HIT_COL[0], D10_HIT_COL[1]])
        axh.imshow(hit_mat, cmap=hit_cm, vmin=-1, vmax=1, aspect="auto")
        axh.set_xticks(range(len(d10_comp_names))); axh.set_xticklabels([COMP_SHORT[c] for c in d10_comp_names], rotation=60, ha="right", fontsize=7.5)
        axh.set_yticks([])
        axh.set_xticks(np.arange(-0.5, len(d10_comp_names), 1), minor=True); axh.set_yticks(np.arange(-0.5, n, 1), minor=True)
        axh.grid(which="minor", color="white", lw=1.2); axh.tick_params(which="minor", length=0)
        fig.add_subplot(gs[0, 1]).axis("off")
        axh_t = fig.axes[-1]; axh_t.text(0.0, 0.0, "hit (p<%g, |log2FC|>=%g)" % (P_THRESH, LOG2FC_THRESH), fontsize=7.5, transform=axh_t.transAxes, va="bottom")
    axc = fig.add_subplot(gs[1, -1])
    fig.colorbar(im, cax=axc).set_label(cbar_label, fontsize=8)
    leg = [d10_Patch(color=GROUP_COL[g], label=f"{'cDC1' if g[0] == 'CD103' else 'cDC2'} {g[1]}") for g in GROUPS]
    if with_hits:
        leg += [d10_Patch(color=D10_UP, label="hit, higher in group B"), d10_Patch(color=D10_DN, label="hit, lower in group B"),
                d10_Patch(color="#D9D9D9", label="missing value")]
    else:
        leg += [d10_Patch(color="#D9D9D9", label="missing value")]
    fig.legend(handles=leg, loc="lower center", ncol=4, frameon=False, fontsize=8, bbox_to_anchor=(0.5, 0.0))
    savefig(fig, fname)

d10_heat_summary = []
for d10_s in D10_SCHEMES:
    d10_minp = pd.concat([de_s[d10_s][n_].set_index("miRNA_ID")["p_value"].rename(n_) for n_ in d10_comp_names], axis=1).min(axis=1)
    d10_neg = (-dcq[d10_s]).reindex(d10_minp.dropna().sort_values().index)          # higher = more expressed
    d10_neg = d10_neg[d10_neg.notna().sum(axis=1) >= D10_MIN_VALUES].head(D10_TOP_N)
    d10_hit = np.zeros((len(d10_neg), len(d10_comp_names)), dtype=int)
    for j_, n_ in enumerate(d10_comp_names):
        d_ = de_s[d10_s][n_].set_index("miRNA_ID")
        for i_, m_ in enumerate(d10_neg.index):
            if m_ in d_.index and bool(d_.loc[m_, "significant"]):
                d10_hit[i_, j_] = 1 if d_.loc[m_, "log2FC"] > 0 else -1
    d10_heatmap(d10_neg, d10_hit, f"{SCHEME_LABEL[d10_s]}: top {len(d10_neg)} miRNAs by lowest p (any comparison), -delta Cq",
                "row z-score of -delta Cq (red = higher expression)", f"A10D_02_heatmap_{d10_s}.png", True)
    # raw Cq, same miRNAs and order, no normalization
    d10_raw = -Q_main.loc[d10_neg.index, UNITS]
    d10_heatmap(d10_raw, d10_hit, f"Raw Cq (no normalization), same {len(d10_raw)} miRNAs as {SCHEME_LABEL[d10_s]}",
                "row z-score of -Cq (red = lower Cq = higher expression)", f"A10D_03_heatmap_rawCq_{d10_s}.png", False)
    d10_out = d10_neg.copy(); d10_out.columns = [f"negdCq_{u}" for u in d10_neg.columns]
    d10_z = pd.DataFrame(d10_zrows(d10_neg), index=d10_neg.index, columns=[f"z_{u}" for u in d10_neg.columns])
    d10_out = pd.concat([pd.Series(panel_of.reindex(d10_neg.index), name="panel"), d10_out, d10_z,
                         pd.DataFrame(d10_hit, index=d10_neg.index, columns=[f"hit_{n_}" for n_ in d10_comp_names])], axis=1)
    d10_out.round(4).to_csv(os.path.join(RESULTS_DIR, f"A10D_heatmap_top{D10_TOP_N}_{d10_s}.csv"))
    d10_heat_summary.append((d10_s, len(d10_neg), int((d10_hit != 0).any(axis=1).sum())))

for s_, n_, h_ in d10_heat_summary:
    print(f"  {SCHEME_LABEL[s_]:28s}: {n_} miRNAs in the heatmap, {h_} of them a hit in at least one comparison")
print("\n" + "=" * 65 + "\nAPPROACH 10D COMPLETE\n" + "=" * 65)
print(f"  Plots:   {PLOTS_DIR} (A10D_01_MA_*, A10D_02_heatmap_*, A10D_03_heatmap_rawCq_*)")
print(f"  Results: {RESULTS_DIR} (A10D_MA_plot_data.csv, A10D_heatmap_top{D10_TOP_N}_*.csv)")



# =============================================================================
# FIGURE A10_13 - VALIDATED SURVIVORS ONLY (appended; nothing above this line is changed)
# =============================================================================
# Only the Pool B candidates with Validated == True in A10_Validation_Verdict_PoolB.csv are drawn.
# No unvalidated candidates and no snRNA controls (RNU1A1, RNU5G, U6 snRNA) appear in the figure.
#   Panel A  geNorm M of each survivor (bars ordered by Final_Rank) with the M = M_FLAG cutoff, the S2 references in
#            dark green and the other survivors in medium green; each bar labelled with Final_Rank (out of all ranked
#            candidates), geNorm M, NormFinder score and the rank in the four splits (R1, R2, cDC1, cDC2) plus the worst.
#   Panel B  raw true Cq of the same miRNAs across the 8 samples; legend gives mean Cq and cycle range (max - min).
# Output: PlotsApproach10/A10_13_validated_survivors_only.png (300 dpi) and results_A10/A10_13_validated_survivors_table.csv
# =============================================================================
from matplotlib.patches import Patch as d13_Patch
from matplotlib.lines import Line2D as d13_Line2D

print("\n" + "=" * 65 + "\nFIGURE A10_13 - validated survivors only\n" + "=" * 65)
D13_SEL_COL, D13_OTHER_COL = "#1B5E20", "#66BB6A"          # dark green = S2 references, medium green = other survivors
D13_LINE_COLS = ["#1B5E20", "#2E7D32", "#66BB6A", "#9CCC65", "#00897B", "#26C6DA", "#1565C0", "#5C6BC0", "#8E24AA", "#6D4C41"]  # <-- FILL IN (one colour per survivor, lines in Panel B)
D13_MARKERS = ["o", "s", "^", "D", "v", "P", "X", "<", ">", "h"]

d13_ver = pd.read_csv(os.path.join(RESULTS_DIR, "A10_Validation_Verdict_PoolB.csv"))
d13_n_ranked = len(d13_ver)                                                  # candidates ranked in Pool B (191)
d13_v = d13_ver[d13_ver["Validated"].astype(str).str.lower() == "true"].copy()
d13_v = d13_v[~d13_v["Current_snRNA_ref"].astype(str).str.lower().eq("true")]  # snRNA controls never plotted
d13_v = d13_v.sort_values("Final_Rank").reset_index(drop=True)
d13_sel = set(VAL_B)                                                          # the S2 references picked in Step 7
print(f"  Validated survivors: {len(d13_v)} of {d13_n_ranked} ranked candidates; S2 references highlighted: {sorted(d13_sel)}")
if len(d13_v) != 10:
    print(f"  [note] expected 10 validated survivors, found {len(d13_v)}")
if not d13_sel.issubset(set(d13_v['miRNA_ID'])):
    print("  [WARN] some S2 references are not among the validated survivors")

d13_ids = d13_v["miRNA_ID"].tolist()
d13_cq = Q_main.loc[d13_ids, UNITS]
d13_mean, d13_rng = d13_cq.mean(axis=1), d13_cq.max(axis=1) - d13_cq.min(axis=1)

d13_fig = plt.figure(figsize=(21, 9))
d13_gs = d13_fig.add_gridspec(1, 2, width_ratios=[1.25, 1], wspace=0.14, left=0.15, right=0.985, top=0.90, bottom=0.30)
d13_axA, d13_axB = d13_fig.add_subplot(d13_gs[0]), d13_fig.add_subplot(d13_gs[1])

# ---- Panel A: geNorm M bars ----
d13_y = np.arange(len(d13_v))[::-1]                      # Final_Rank 1 (best) at the top
d13_cols = [D13_SEL_COL if m in d13_sel else D13_OTHER_COL for m in d13_ids]
d13_axA.barh(d13_y, d13_v["geNorm_M"], color=d13_cols, edgecolor="black", linewidth=0.6, height=0.68, zorder=3)
d13_axA.axvline(M_FLAG, color="#C62828", lw=1.4, ls="--", zorder=4)
d13_xmax = 1.25
d13_axA.set_xlim(0, d13_xmax); d13_axA.set_ylim(-0.7, len(d13_v) + 0.55)
d13_axA.set_yticks(d13_y); d13_axA.set_yticklabels(d13_ids, fontsize=10)
d13_axA.set_xticks(np.arange(0, M_FLAG + 0.001, 0.1))
d13_axA.set_xlabel("geNorm M (lower = more stable)", fontsize=11)
d13_axA.grid(axis="x", color="#E0E0E0", lw=0.6, zorder=0); d13_axA.set_axisbelow(True)
d13_axA.text(M_FLAG - 0.015, len(d13_v) + 0.05, f"M = {M_FLAG:g} cutoff", color="#C62828", fontsize=9, va="center", ha="right")
d13_axA.text(M_FLAG + 0.015, len(d13_v) + 0.05,
             f"Final rank (of {d13_n_ranked})  |  geNorm M  |  NormFinder  |  split ranks R1 / R2 / cDC1 / cDC2  (worst)",
             fontsize=8.5, va="center", ha="left", fontweight="bold")
for y_, (_, r_) in zip(d13_y, d13_v.iterrows()):
    d13_axA.text(M_FLAG + 0.015, y_,
                 f"#{int(r_['Final_Rank'])}/{d13_n_ranked}   M {r_['geNorm_M']:.3f}   NF {r_['NormFinder_Score']:.3f}   "
                 f"{int(r_['Rank_R1'])} / {int(r_['Rank_R2'])} / {int(r_['Rank_cDC1'])} / {int(r_['Rank_cDC2'])}  ({int(r_['Worst_split_rank'])})",
                 fontsize=9, va="center", ha="left")
    d13_axA.text(r_["geNorm_M"] + 0.008, y_, f"{r_['geNorm_M']:.3f}", fontsize=8, va="center", ha="left", color="black", zorder=5)
d13_axA.set_title("A  Stability and split-test summary", fontsize=12, loc="left", fontweight="bold")
d13_axA.legend(handles=[d13_Patch(facecolor=D13_SEL_COL, edgecolor="black", label=f"S2 references ({len(d13_sel & set(d13_ids))})"),
                        d13_Patch(facecolor=D13_OTHER_COL, edgecolor="black", label=f"other validated survivors ({len(d13_ids) - len(d13_sel & set(d13_ids))})"),
                        d13_Line2D([0], [0], color="#C62828", lw=1.4, ls="--", label=f"geNorm M = {M_FLAG:g} cutoff")],
               loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=3, frameon=False, fontsize=9)
d13_axA.text(0.0, -0.21, "NF = NormFinder stability score (lower = more stable). Split ranks = rank among all Pool B candidates when the ranking is "
             "recomputed on replicate 1 only, replicate 2 only,\ncDC1 samples only and cDC2 samples only; the value in brackets is the worst of the four.",
             transform=d13_axA.transAxes, fontsize=8, va="top", ha="left")

# ---- Panel B: raw true Cq across the 8 samples ----
d13_x = np.arange(len(UNITS))
for k_, m_ in enumerate(d13_ids):
    sel_ = m_ in d13_sel
    d13_axB.plot(d13_x, d13_cq.loc[m_].values, color=D13_LINE_COLS[k_ % len(D13_LINE_COLS)], marker=D13_MARKERS[k_ % len(D13_MARKERS)],
                 lw=2.6 if sel_ else 1.4, ms=7 if sel_ else 5, mec="black", mew=0.4, alpha=1.0 if sel_ else 0.9, zorder=4 if sel_ else 3,
                 label=f"{m_}{' (S2 ref)' if sel_ else ''}: mean Cq {d13_mean[m_]:.2f}, range {d13_rng[m_]:.2f}")
for g_, (c_, dd_) in enumerate(GROUPS):                           # light group bands with the group name
    d13_axB.axvspan(2 * g_ - 0.5, 2 * g_ + 1.5, color="#F5F5F5" if g_ % 2 == 0 else "white", zorder=0)
    d13_axB.text(2 * g_ + 0.5, 1.0, f"{'cDC1' if c_ == 'CD103' else 'cDC2'} {dd_}", transform=d13_axB.get_xaxis_transform(),
                 ha="center", va="bottom", fontsize=9, color=GROUP_COL[(c_, dd_)], fontweight="bold")
d13_axB.set_xlim(-0.5, len(UNITS) - 0.5)
d13_lo, d13_hi = float(d13_cq.min().min()), float(d13_cq.max().max()); d13_pad = 0.12 * (d13_hi - d13_lo)
d13_axB.set_ylim(d13_hi + d13_pad, d13_lo - d13_pad)             # inverted: lower Cq (higher expression) is up
d13_axB.set_xticks(d13_x); d13_axB.set_xticklabels([unit_label(u) for u in UNITS], rotation=45, ha="right", fontsize=9)
d13_axB.set_ylabel("raw true Cq (lower = higher expression; axis inverted)", fontsize=11)
d13_axB.grid(axis="y", color="#E0E0E0", lw=0.6); d13_axB.set_axisbelow(True)
d13_axB.set_title("B  Raw true Cq across the 8 samples", fontsize=12, loc="left", fontweight="bold", pad=22)
d13_axB.legend(loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=2, frameon=False, fontsize=8.2, handlelength=2.6, columnspacing=1.6)

d13_fig.suptitle(f"Validated reference candidates only ({len(d13_ids)} of {d13_n_ranked} ranked in Pool B; no unvalidated candidates, no snRNA controls)", fontsize=13, y=0.985)
d13_path = os.path.join(PLOTS_DIR, "A10_13_validated_survivors_only.png")
d13_fig.savefig(d13_path, dpi=300, bbox_inches="tight"); plt.close(d13_fig)
print("  Saved: A10_13_validated_survivors_only.png (300 dpi)")

d13_tab = d13_v[["Final_Rank", "miRNA_ID", "geNorm_M", "NormFinder_Score", "Rank_R1", "Rank_R2", "Rank_cDC1", "Rank_cDC2", "Worst_split_rank"]].copy()
d13_tab["S2_reference"] = d13_tab["miRNA_ID"].isin(d13_sel)
d13_tab["mean_Cq"] = d13_mean.reindex(d13_tab["miRNA_ID"]).values
d13_tab["Cq_range_8_samples"] = d13_rng.reindex(d13_tab["miRNA_ID"]).values
d13_tab.round(4).to_csv(os.path.join(RESULTS_DIR, "A10_13_validated_survivors_table.csv"), index=False)
print(d13_tab.round(3).to_string(index=False))



# =============================================================================
# =============================================================================
# APPROACH 10E - SAMPLE-LEVEL HIT PLOT AND ROW-CLUSTERED HEATMAP, S2 (appended; nothing above this line is changed)
# =============================================================================
# Uses only objects already in memory: de_s (DE tables), dcq (delta Cq matrices), Q_main (true Cq).
#   STEP 28  Hits by sample     every miRNA significant (p < P_THRESH, |log2FC| >= LOG2FC_THRESH) in any of the 4
#                               comparisons under S2_Validated_PoolB; raw true Cq (left) and delta Cq (right), 8 samples
#                                                                                   A10_14_hits_rawCq_and_deltaCq_by_sample.png
#   STEP 29  Clustered heatmap  S2 -delta Cq, row z-score over the 8 samples, rows clustered (average linkage, 1 - Pearson r),
#                               dendrogram on the left, samples kept in group order  A10_15_heatmap_row_clustered_S2.png
# Output tables: A10_14_hits_by_sample_S2.csv, A10_15_clustered_rows_S2.csv (in RESULTS_DIR)
# The clustering is written in numpy (no scipy needed). Names start with d14_ so no earlier variable is overwritten.
# =============================================================================
from matplotlib.patches import Patch as d14_Patch
from matplotlib.lines import Line2D as d14_Line2D

D14_SCHEME = "S2_Validated_PoolB"                    # <-- FILL IN: scheme to plot
D14_HM_N = HEATMAP_TOP_N                              # <-- FILL IN: heatmap rows (hits first, then the next lowest p up to this number); set 0 to cluster the hits only
D14_MIN_VALUES = 6                                    # heatmap rows need >= 6 of 8 values
D14_REP_MARK = {1: "o", 2: "s"}                       # replicate 1 = circle, replicate 2 = square
d14_comps = [n_ for _, _, n_ in COMPARISONS]
d14_unit_grp = [(u_.split("_")[0], u_.split("_")[1]) for u_ in UNITS]
d14_unit_rep = [int(u_.split("_R")[1]) for u_ in UNITS]
d14_glab = lambda g_: f"{'cDC1' if g_[0] == 'CD103' else 'cDC2'} {g_[1]}"

# -----------------------------------------------------------------------------
# STEP 28 - HITS BY SAMPLE: raw true Cq (left) and normalized delta Cq (right)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + f"\nSTEP 28 - Hits by sample, raw Cq and delta Cq ({D14_SCHEME})\n" + "=" * 65)

d14_de = {n_: de_s[D14_SCHEME][n_].set_index("miRNA_ID") for n_ in d14_comps}
d14_sig = {n_: d_[(d_["p_value"] < P_THRESH) & (d_["log2FC"].abs() >= LOG2FC_THRESH)] for n_, d_ in d14_de.items()}
d14_hits_set = set().union(*[set(s_.index) for s_ in d14_sig.values()])
d14_minp = pd.concat([d_["p_value"].rename(n_) for n_, d_ in d14_de.items()], axis=1).min(axis=1)
d14_hits = sorted(d14_hits_set, key=lambda m_: (d14_minp.get(m_, np.inf), m_))      # lowest p first
print(f"  {len(d14_hits)} unique miRNAs significant in at least one of the {len(d14_comps)} comparisons:")
for n_ in d14_comps:
    print(f"    {COMP_SHORT[n_]:<24s} {len(d14_sig[n_])} hits")

d14_tag = {"CD103_Unstim_vs_CD172_Unstim": "U", "CD103_Stim_vs_CD172_Stim": "S",
           "CD103_Unstim_vs_CD103_Stim": "1", "CD172_Unstim_vs_CD172_Stim": "2"}     # one letter per comparison for the row label
def d14_sig_text(m_):
    parts = []
    for n_ in d14_comps:
        if m_ in d14_sig[n_].index:
            parts.append(f"{COMP_SHORT[n_]} ({d14_sig[n_].loc[m_, 'log2FC']:+.1f})")
    return "; ".join(parts)

d14_rows = []
for m_ in d14_hits:
    for u_ in UNITS:
        d14_rows.append({"miRNA_ID": m_, "panel": panel_of.get(m_, "?"), "sample": u_, "raw_true_Cq": Q_main.loc[m_, u_],
                         f"delta_Cq_{D14_SCHEME}": dcq[D14_SCHEME].loc[m_, u_], "significant_in": d14_sig_text(m_)})
pd.DataFrame(d14_rows).round(4).to_csv(os.path.join(RESULTS_DIR, "A10_14_hits_by_sample_S2.csv"), index=False)
print("  Saved table: A10_14_hits_by_sample_S2.csv")

if len(d14_hits) == 0:
    print("  No hits under this scheme; STEP 28 figure skipped.")
else:
    d14_n = len(d14_hits)
    d14_fig = plt.figure(figsize=(12.5, 1.25 * d14_n + 3.0))
    d14_gs = d14_fig.add_gridspec(d14_n, 2, left=0.20, right=0.97, top=1 - 1.15 / (1.25 * d14_n + 3.0),
                                  bottom=1.75 / (1.25 * d14_n + 3.0), hspace=0.55, wspace=0.16)
    d14_x = np.arange(len(UNITS))
    for i_, m_ in enumerate(d14_hits):
        for j_, (mat_, ttl_) in enumerate([(Q_main, "raw true Cq"), (dcq[D14_SCHEME], "delta Cq (S2)")]):
            ax_ = d14_fig.add_subplot(d14_gs[i_, j_])
            v_ = mat_.loc[m_, UNITS].values.astype(float)
            for k_, g_ in enumerate(GROUPS):                                         # shaded group blocks
                if k_ % 2 == 0:
                    ax_.axvspan(2 * k_ - 0.5, 2 * k_ + 1.5, color="#F2F2F2", zorder=0)
                idx_ = [t_ for t_, gg_ in enumerate(d14_unit_grp) if gg_ == g_]
                gm_ = np.nanmean(v_[idx_]) if np.isfinite(v_[idx_]).any() else np.nan
                if np.isfinite(gm_):
                    ax_.hlines(gm_, 2 * k_ - 0.4, 2 * k_ + 1.4, color=GROUP_COL[g_], lw=1.6, alpha=0.55, zorder=2)
            for t_, u_ in enumerate(UNITS):
                if np.isfinite(v_[t_]):
                    ax_.scatter(t_, v_[t_], s=52, marker=D14_REP_MARK[d14_unit_rep[t_]], color=GROUP_COL[d14_unit_grp[t_]],
                                edgecolor="black", linewidth=0.7, zorder=4)
            fin_ = v_[np.isfinite(v_)]
            pad_ = max(0.35, 0.18 * (fin_.max() - fin_.min())) if len(fin_) else 1.0
            ax_.set_ylim(fin_.max() + pad_, fin_.min() - pad_)                        # inverted: lower value (higher expression) at the top
            ax_.set_xlim(-0.6, len(UNITS) - 0.4)
            ax_.tick_params(axis="y", labelsize=8)
            ax_.grid(axis="y", color="#E0E0E0", lw=0.5, zorder=1); ax_.set_axisbelow(True)
            ax_.set_xticks(d14_x)
            if i_ == d14_n - 1:
                ax_.set_xticklabels([unit_label(u_) for u_ in UNITS], rotation=60, ha="right", fontsize=8)
            else:
                ax_.set_xticklabels([])
            if i_ == 0:
                ax_.set_title(("A  Raw true Cq (axis inverted: lower Cq = higher expression, up)" if j_ == 0 else "B  Normalized delta Cq, S2 (axis inverted: lower = higher expression, up)"), fontsize=9.5, fontweight="bold", loc="left", pad=22)
                for k_, g_ in enumerate(GROUPS):
                    ax_.text(2 * k_ + 0.5, 1.03, d14_glab(g_), color=GROUP_COL[g_], fontsize=8.5, fontweight="bold",
                             ha="center", va="bottom", transform=ax_.get_xaxis_transform())
            if j_ == 0:
                ax_.set_ylabel("Cq", fontsize=8.5)
                d14_fig.text(0.012, ax_.get_position().y0 + ax_.get_position().height / 2,
                             f"{m_}\n({panel_of.get(m_, '?')})", fontsize=9.5, fontweight="bold", va="center", ha="left")
            else:
                ax_.set_ylabel("delta Cq", fontsize=8.5)
    d14_fig.suptitle(f"Significant miRNAs under {SCHEME_LABEL[D14_SCHEME]}: each of the 8 samples "
                     f"(p < {P_THRESH:g} and |log2FC| >= {LOG2FC_THRESH:g} in any comparison; {len(d14_hits)} miRNAs, lowest p at top)\nBoth y-axes are inverted: lower Cq / lower delta Cq = higher expression, plotted toward the top.",
                     fontsize=10.5, y=1 - 0.12 / (1.25 * d14_n + 3.0), x=0.20, ha="left")
    d14_leg = [d14_Patch(color=GROUP_COL[g_], label=d14_glab(g_)) for g_ in GROUPS]
    d14_leg += [d14_Line2D([], [], marker=D14_REP_MARK[1], ls="", mfc="white", mec="black", ms=7, label="replicate 1 (R1)"),
                d14_Line2D([], [], marker=D14_REP_MARK[2], ls="", mfc="white", mec="black", ms=7, label="replicate 2 (R2)"),
                d14_Line2D([], [], color="grey", lw=1.6, alpha=0.6, label="group mean")]
    d14_fig.legend(handles=d14_leg, loc="lower center", ncol=7, frameon=False, fontsize=9, bbox_to_anchor=(0.58, 0.012))
    savefig(d14_fig, "A10_14_hits_rawCq_and_deltaCq_by_sample.png")

# -----------------------------------------------------------------------------
# STEP 29 - ROW-CLUSTERED HEATMAP (S2, -delta Cq, row z-score)
# -----------------------------------------------------------------------------
print("\n" + "=" * 65 + f"\nSTEP 29 - Row-clustered heatmap ({D14_SCHEME}, -delta Cq)\n" + "=" * 65)

def d14_corr_dist(Z):
    """1 - Pearson r between rows, using only the samples present in both rows (handles the rare missing value)."""
    n = Z.shape[0]; D = np.zeros((n, n))
    for a in range(n):
        for b in range(a + 1, n):
            ok = np.isfinite(Z[a]) & np.isfinite(Z[b])
            if ok.sum() < 3:
                D[a, b] = D[b, a] = 1.0; continue
            x, y = Z[a, ok] - Z[a, ok].mean(), Z[b, ok] - Z[b, ok].mean()
            den = np.sqrt((x * x).sum() * (y * y).sum())
            D[a, b] = D[b, a] = 1.0 - (x * y).sum() / den if den > 0 else 1.0
    return np.clip(D, 0, 2)

def d14_average_linkage(D):
    """Agglomerative clustering, average linkage (UPGMA). Returns merges (left id, right id, height, size); new cluster ids start at n."""
    n = D.shape[0]
    d = {(i, j): D[i, j] for i in range(n) for j in range(i + 1, n)}
    size = {i: 1 for i in range(n)}; active = list(range(n)); merges = []; nxt = n
    key = lambda a, b: (a, b) if a < b else (b, a)
    while len(active) > 1:
        (a, b) = min(((a, b) for ai, a in enumerate(active) for b in active[ai + 1:]), key=lambda p: (d[key(*p)], p))
        h = d[key(a, b)]
        for c in active:
            if c not in (a, b):
                d[key(c, nxt)] = (size[a] * d[key(a, c)] + size[b] * d[key(b, c)]) / (size[a] + size[b])
        size[nxt] = size[a] + size[b]; merges.append((a, b, h, size[nxt]))
        active = [c for c in active if c not in (a, b)] + [nxt]; nxt += 1
    return merges

def d14_leaf_order(merges, n):
    kids = {n + k: (a, b) for k, (a, b, _, _) in enumerate(merges)}
    def walk(c):
        return [c] if c < n else walk(kids[c][0]) + walk(kids[c][1])
    return walk(n + len(merges) - 1)

def d14_draw_dendrogram(ax, merges, order, n):
    """Horizontal dendrogram: leaves on the y axis (top to bottom = order), merge height on x (root at the left)."""
    ypos = {leaf: i for i, leaf in enumerate(order)}; hgt = {leaf: 0.0 for leaf in range(n)}
    for k, (a, b, h, _) in enumerate(merges):
        c = n + k
        ya, yb = ypos[a], ypos[b]
        ax.plot([hgt[a], h, h, hgt[b]], [ya, ya, yb, yb], color="#37474F", lw=1.1, solid_capstyle="round")
        ypos[c] = (ya + yb) / 2.0; hgt[c] = h
    ax.set_ylim(n - 0.5, -0.5); ax.set_xlim(max(m[2] for m in merges) * 1.05, 0)       # root on the left, leaves on the right
    ax.axis("off")

# rows: every hit first, then the next lowest-p miRNAs, up to D14_HM_N rows
d14_rank = d14_minp.dropna().sort_values()
d14_cand = list(d14_hits) + [m_ for m_ in d14_rank.index if m_ not in d14_hits_set]
d14_pick = []
for m_ in d14_cand:
    if m_ in dcq[D14_SCHEME].index and dcq[D14_SCHEME].loc[m_, UNITS].notna().sum() >= D14_MIN_VALUES:
        d14_pick.append(m_)
    if len(d14_pick) >= max(D14_HM_N, len(d14_hits)):
        break
d14_M = (-dcq[D14_SCHEME].loc[d14_pick, UNITS]).astype(float)                          # higher = more expressed
d14_sd = d14_M.std(axis=1, ddof=0)
d14_M = d14_M[d14_sd > 0]                                                              # a constant row has no pattern to cluster
d14_Z = ((d14_M.values - np.nanmean(d14_M.values, axis=1, keepdims=True)) / np.nanstd(d14_M.values, axis=1, keepdims=True))
d14_nr = len(d14_M)
d14_merges = d14_average_linkage(d14_corr_dist(d14_Z))
d14_order = d14_leaf_order(d14_merges, d14_nr)
d14_names = [d14_M.index[i_] for i_ in d14_order]
d14_Zo = d14_Z[d14_order]
print(f"  {d14_nr} miRNAs clustered ({len(d14_hits_set & set(d14_names))} hits plus {d14_nr - len(d14_hits_set & set(d14_names))} next-lowest p); samples kept in group order.")

d14_hitmat = np.zeros((d14_nr, len(d14_comps)), dtype=int)
for j_, n_ in enumerate(d14_comps):
    for i_, m_ in enumerate(d14_names):
        if m_ in d14_sig[n_].index:
            d14_hitmat[i_, j_] = 1 if d14_sig[n_].loc[m_, "log2FC"] > 0 else -1

d14_H = 0.30 * d14_nr + 3.6
d14_fig = plt.figure(figsize=(12.5, d14_H))
d14_gs = d14_fig.add_gridspec(2, 5, height_ratios=[0.35, d14_nr], width_ratios=[2.6, 7.0, 3.3, 2.4, 0.45], hspace=0.03, wspace=0.05,
                              left=0.04, right=0.94, top=1 - 0.95 / d14_H, bottom=2.1 / d14_H)
d14_axd = d14_fig.add_subplot(d14_gs[1, 0]); d14_axb = d14_fig.add_subplot(d14_gs[0, 1]); d14_axh = d14_fig.add_subplot(d14_gs[1, 1])
d14_draw_dendrogram(d14_axd, d14_merges, d14_order, d14_nr)
d14_axb.imshow(np.array([[matplotlib.colors.to_rgb(GROUP_COL[g_]) for g_ in d14_unit_grp]]), aspect="auto"); d14_axb.set_xticks([]); d14_axb.set_yticks([])
d14_cm = plt.get_cmap("RdBu_r").copy(); d14_cm.set_bad("#D9D9D9")
d14_im = d14_axh.imshow(np.ma.masked_invalid(d14_Zo), cmap=d14_cm, vmin=-2, vmax=2, aspect="auto")
d14_axh.set_xticks(range(len(UNITS))); d14_axh.set_xticklabels([unit_label(u_) for u_ in UNITS], rotation=60, ha="right", fontsize=8.5)
d14_axh.set_yticks(range(d14_nr)); d14_axh.yaxis.tick_right()
d14_axh.set_yticklabels([f"{m_}  ({panel_of.get(m_, '?')})" for m_ in d14_names], fontsize=8)
for t_, m_ in zip(d14_axh.get_yticklabels(), d14_names):
    if m_ in d14_hits_set:
        t_.set_fontweight("bold")
for x_ in (1.5, 3.5, 5.5):                                                              # white separators between the four groups
    d14_axh.axvline(x_, color="white", lw=2.2)
d14_axb.set_title(f"{SCHEME_LABEL[D14_SCHEME]}: -delta Cq, row z-score, rows clustered (average linkage, 1 - Pearson r)", fontsize=10, loc="left")
d14_axs = d14_fig.add_subplot(d14_gs[1, 3])
d14_hcm = matplotlib.colors.ListedColormap([D10_HIT_COL[-1], D10_HIT_COL[0], D10_HIT_COL[1]])
d14_axs.imshow(d14_hitmat, cmap=d14_hcm, vmin=-1, vmax=1, aspect="auto")
d14_axs.set_xticks(range(len(d14_comps))); d14_axs.set_xticklabels([COMP_SHORT[c_] for c_ in d14_comps], rotation=60, ha="right", fontsize=8)
d14_axs.set_yticks([])
d14_axs.set_xticks(np.arange(-0.5, len(d14_comps), 1), minor=True); d14_axs.set_yticks(np.arange(-0.5, d14_nr, 1), minor=True)
d14_axs.grid(which="minor", color="white", lw=1.2); d14_axs.tick_params(which="minor", length=0)
d14_axst = d14_fig.add_subplot(d14_gs[0, 3]); d14_axst.axis("off")
d14_axst.text(0.0, 0.0, f"hit (p<{P_THRESH:g}, |log2FC|>={LOG2FC_THRESH:g})", fontsize=8, transform=d14_axst.transAxes, va="bottom")
d14_fig.colorbar(d14_im, cax=d14_fig.add_subplot(d14_gs[1, 4])).set_label("row z-score of -delta Cq (red = higher expression)", fontsize=8)
d14_fig.legend(handles=[d14_Patch(color=GROUP_COL[g_], label=d14_glab(g_)) for g_ in GROUPS] +
               [d14_Patch(color=D10_UP, label="hit, higher in group B"), d14_Patch(color=D10_DN, label="hit, lower in group B"),
                d14_Patch(color="#D9D9D9", label="missing value")],
               loc="lower center", ncol=4, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 0.03))
d14_fig.text(0.04, 0.008, "Bold names = significant in at least one comparison. Left tree: miRNAs with similar patterns across the 8 samples join at low height.",
             fontsize=8.5, style="italic", ha="left", va="bottom")
savefig(d14_fig, "A10_15_heatmap_row_clustered_S2.png")

pd.DataFrame(d14_Zo, index=d14_names, columns=[f"z_{u_}" for u_ in UNITS]).assign(
    panel=[panel_of.get(m_, "?") for m_ in d14_names], hit_any=[m_ in d14_hits_set for m_ in d14_names]
).round(4).to_csv(os.path.join(RESULTS_DIR, "A10_15_clustered_rows_S2.csv"), index_label="miRNA_ID")
print("  Saved table: A10_15_clustered_rows_S2.csv (rows in dendrogram order, top to bottom)")




# =============================================================================
# =============================================================================
# APPROACH 10F - STEP 30: VECTOR PDF EXPORTS (appended; nothing above this line is changed or re-run)
# =============================================================================
#   A10_15_heatmap_row_clustered_S2.pdf          the Step 29 heatmap (same figure object, same data and order)
#   A10_16_PCA_comparison.pdf                    the Step 11 PCA of the four schemes (same code, from pca_res)
#   A10_17_3hits_rawCq_and_deltaCq_by_sample.pdf 3 x 2 version of the Step 28 plot for three miRNAs
# All three use fig.savefig(..., format="pdf", bbox_inches="tight") into PLOTS_DIR. Text is kept as editable text (fonttype 42).
# Names start with d15_ so no earlier variable is overwritten.
# =============================================================================
print("\n" + "=" * 65 + "\nSTEP 30 - PDF exports\n" + "=" * 65)

D15_HITS = ["mmu-miR-155-5p", "mmu-miR-182-5p", "hsa-miR-138-5p"]     # <-- FILL IN: the three miRNAs for A10_17 (top to bottom)

def d15_save_pdf(fig, name):
    path = os.path.join(PLOTS_DIR, name)
    with plt.rc_context({"pdf.fonttype": 42}):
        fig.savefig(path, format="pdf", bbox_inches="tight")
    print(f"  Saved: {name} ({os.path.getsize(path) / 1024:.0f} KB)")

# -- 1. Step 29 heatmap. The cells were drawn as images; swap them for vector cells so the PDF has no embedded bitmap.
def d15_vectorize(ax):
    for im_ in list(ax.images):
        arr_ = im_.get_array(); ext_ = im_.get_extent()
        xlim_, ylim_ = ax.get_xlim(), ax.get_ylim()
        if np.ndim(arr_) == 3:                                             # RGB strip (group bar)
            for j_ in range(arr_.shape[1]):
                ax.add_patch(matplotlib.patches.Rectangle((j_ - 0.5, -0.5), 1, 1, facecolor=arr_[0, j_, :3], edgecolor="none", lw=0))
        else:
            nr_, nc_ = arr_.shape
            ax.pcolormesh(np.arange(nc_ + 1) - 0.5, np.arange(nr_ + 1) - 0.5, arr_, cmap=im_.get_cmap(), norm=im_.norm, shading="flat", linewidth=0, antialiased=False, rasterized=False)
        im_.remove()
        ax.set_xlim(xlim_); ax.set_ylim(ylim_)
for d15_ax in (d14_axb, d14_axh, d14_axs):
    d15_vectorize(d15_ax)
d15_save_pdf(d14_fig, "A10_15_heatmap_row_clustered_S2.pdf")

# -- 2. Step 11 PCA, four schemes (same drawing code as A10_10_PCA_by_scheme.png, using the stored pca_res)
d15_fig, d15_axes = plt.subplots(2, 2, figsize=(11, 9))
for ax, s_ in zip(d15_axes.ravel(), SCHEMES):
    sc, ve = pca_res[s_]
    for k, u in enumerate(UNITS):
        c, d, r_ = unit_parts(u)
        ax.scatter(sc[k, 0], sc[k, 1], s=90, color=GROUP_COL[(c, d)], marker="o" if str(r_).endswith("1") else "s", edgecolor="k", lw=0.5)
        ax.annotate(str(r_), (sc[k, 0], sc[k, 1]), fontsize=7, xytext=(4, 4), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({ve[0]*100:.1f}%)"); ax.set_ylabel(f"PC2 ({ve[1]*100:.1f}%)")
    ax.set_title(SCHEME_LABEL[s_], fontsize=10, color=SCHEME_COL[s_]); ax.axhline(0, color="k", lw=0.4); ax.axvline(0, color="k", lw=0.4)
d15_hand = [plt.Line2D([], [], marker="o", ls="", color=GROUP_COL[g], label=f"{'cDC1' if g[0] == 'CD103' else 'cDC2'} {g[1]}") for g in GROUPS]
d15_fig.legend(handles=d15_hand, loc="lower center", ncol=4, frameon=False)
d15_fig.suptitle(f"PCA of the joint panel under each scheme ({len(pca_feats)} features)")
d15_save_pdf(d15_fig, "A10_16_PCA_comparison.pdf")
plt.close(d15_fig)

# -- 3. Three-miRNA version of the Step 28 plot: raw true Cq (left), delta Cq under S2 (right), inverted y axes
d15_missing = [m_ for m_ in D15_HITS if m_ not in Q_main.index]
if d15_missing:
    raise KeyError(f"Not in the Cq matrix: {d15_missing}")
d15_n = len(D15_HITS)
d15_H = 2.35 * d15_n + 2.6
d15_fig = plt.figure(figsize=(11.5, d15_H))
d15_gs = d15_fig.add_gridspec(d15_n, 2, left=0.19, right=0.97, top=1 - 1.25 / d15_H, bottom=1.75 / d15_H, hspace=0.30, wspace=0.17)
d15_x = np.arange(len(UNITS))
for i_, m_ in enumerate(D15_HITS):
    for j_, mat_ in enumerate([Q_main, dcq[D14_SCHEME]]):
        ax_ = d15_fig.add_subplot(d15_gs[i_, j_])
        v_ = mat_.loc[m_, UNITS].values.astype(float)
        for k_, g_ in enumerate(GROUPS):
            if k_ % 2 == 0:
                ax_.axvspan(2 * k_ - 0.5, 2 * k_ + 1.5, color="#F2F2F2", zorder=0)
            idx_ = [t_ for t_, gg_ in enumerate(d14_unit_grp) if gg_ == g_]
            if np.isfinite(v_[idx_]).any():
                ax_.hlines(np.nanmean(v_[idx_]), 2 * k_ - 0.4, 2 * k_ + 1.4, color=GROUP_COL[g_], lw=1.6, alpha=0.55, zorder=2)
        for t_ in range(len(UNITS)):
            if np.isfinite(v_[t_]):
                ax_.scatter(t_, v_[t_], s=60, marker=D14_REP_MARK[d14_unit_rep[t_]], color=GROUP_COL[d14_unit_grp[t_]], edgecolor="black", linewidth=0.7, zorder=4)
        fin_ = v_[np.isfinite(v_)]
        pad_ = max(0.35, 0.18 * (fin_.max() - fin_.min()))
        ax_.set_ylim(fin_.max() + pad_, fin_.min() - pad_)                          # inverted: lower value (higher expression) at the top
        ax_.set_xlim(-0.6, len(UNITS) - 0.4); ax_.tick_params(axis="y", labelsize=8.5)
        ax_.grid(axis="y", color="#E0E0E0", lw=0.5, zorder=1); ax_.set_axisbelow(True)
        ax_.set_xticks(d15_x)
        ax_.set_xticklabels([unit_label(u_) for u_ in UNITS] if i_ == d15_n - 1 else [], rotation=60, ha="right", fontsize=8.5)
        ax_.set_ylabel("Cq" if j_ == 0 else "delta Cq", fontsize=9)
        if i_ == 0:
            ax_.set_title("A  Raw true Cq (inverted axis)" if j_ == 0
                          else "B  Normalized delta Cq, S2 (inverted axis)", fontsize=9.5, fontweight="bold", loc="left", pad=22)
            for k_, g_ in enumerate(GROUPS):
                ax_.text(2 * k_ + 0.5, 1.03, d14_glab(g_), color=GROUP_COL[g_], fontsize=8.5, fontweight="bold", ha="center", va="bottom", transform=ax_.get_xaxis_transform())
        if j_ == 0:
            d15_fig.text(0.012, ax_.get_position().y0 + ax_.get_position().height / 2, f"{m_}\n({panel_of.get(m_, '?')})", fontsize=10, fontweight="bold", va="center", ha="left")
d15_fig.suptitle(f"{', '.join(D15_HITS)}: each of the 8 samples under {SCHEME_LABEL[D14_SCHEME]}\n"
                 "Both y-axes are inverted: lower Cq / lower delta Cq = higher expression, plotted toward the top.",
                 fontsize=10.5, y=1 - 0.12 / d15_H, x=0.19, ha="left")
d15_fig.legend(handles=[d14_Patch(color=GROUP_COL[g_], label=d14_glab(g_)) for g_ in GROUPS] +
               [d14_Line2D([], [], marker=D14_REP_MARK[1], ls="", mfc="white", mec="black", ms=7, label="replicate 1 (R1)"),
                d14_Line2D([], [], marker=D14_REP_MARK[2], ls="", mfc="white", mec="black", ms=7, label="replicate 2 (R2)"),
                d14_Line2D([], [], color="grey", lw=1.6, alpha=0.6, label="group mean")],
               loc="lower center", ncol=4, frameon=False, fontsize=9, bbox_to_anchor=(0.58, 0.008))
d15_save_pdf(d15_fig, "A10_17_3hits_rawCq_and_deltaCq_by_sample.pdf")
plt.close(d15_fig)