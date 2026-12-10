"""PLS-SEM analysis of the survey database (works on real or practice data).
Usage: python analyse.py <database.xlsx> <out.json>
Reads the 'Data' sheet, keeps complete rows, estimates the measurement and structural
model (PLS, path weighting scheme, Mode A) and bootstraps 5,000 subsamples."""
import sys, json
import numpy as np
import pandas as pd
from scipy import stats

path, out = sys.argv[1], sys.argv[2]
df = pd.read_excel(path, sheet_name="Data")
BLOCKS = {"EC": 3, "EK": 4, "ATT": 4, "SN": 3, "PBC": 4, "PI": 3}
ITEMS = {c: [f"{c}{i}" for i in range(1, k + 1)] for c, k in BLOCKS.items()}
ALL = [i for c in BLOCKS for i in ITEMS[c]]
df = df.dropna(subset=ALL).reset_index(drop=True)
N = len(df)
LV = list(BLOCKS)
PRED = {"ATT": ["EC", "EK"], "SN": ["EC", "EK"], "PBC": ["EC", "EK"], "PI": ["ATT", "SN", "PBC"]}
PATHS = [("ATT", "PI", "H1"), ("SN", "PI", "H2"), ("PBC", "PI", "H3"), ("EC", "ATT", "H4"), ("EC", "SN", "H5"),
         ("EC", "PBC", "H6"), ("EK", "ATT", "H7"), ("EK", "SN", "H8"), ("EK", "PBC", "H9")]
IND = [(e, m) for e in ("EC", "EK") for m in ("ATT", "SN", "PBC")]

def z(a):
    return (a - a.mean(0)) / a.std(0, ddof=0)

def ols(y, X):
    b, *_ = np.linalg.lstsq(X, y, rcond=None)
    return b

def pls(X):
    """X: dict lv -> standardized item matrix. Returns scores, loadings, paths, r2."""
    w = {c: np.ones(X[c].shape[1]) for c in LV}
    for _ in range(300):
        Y = {c: z(X[c] @ w[c]) for c in LV}
        Z = {}
        for c in LV:
            inner = np.zeros(N_cur(X))
            if c in PRED:
                P = np.column_stack([Y[p] for p in PRED[c]])
                inner += P @ ols(Y[c], P)
            for s, ps in PRED.items():
                if c in ps:
                    inner += np.corrcoef(Y[c], Y[s])[0, 1] * Y[s]
            Z[c] = z(inner)
        new = {c: X[c].T @ Z[c] / len(Z[c]) for c in LV}
        diff = max(np.abs(z(X[c] @ new[c]) - Y[c]).max() for c in LV)
        w = new
        if diff < 1e-7:
            break
    Y = {c: z(X[c] @ w[c]) for c in LV}
    load = {c: [float(np.corrcoef(X[c][:, j], Y[c])[0, 1]) for j in range(X[c].shape[1])] for c in LV}
    beta, r2 = {}, {}
    for c, ps in PRED.items():
        P = np.column_stack([Y[p] for p in ps])
        b = ols(Y[c], P)
        for p, v in zip(ps, b):
            beta[(p, c)] = float(v)
        r2[c] = float(1 - ((Y[c] - P @ b) ** 2).sum() / (Y[c] ** 2).sum())
    return Y, load, beta, r2

def N_cur(X):
    return next(iter(X.values())).shape[0]

raw = {c: df[ITEMS[c]].to_numpy(float) for c in LV}
X = {c: z(raw[c]) for c in LV}
Y, load, beta, r2 = pls(X)

res = {"n": N, "construct": {}, "items": {}, "vif": {}, "paths": [], "r2": {}, "f2": [], "indirect": []}
# ---- measurement model ----
for c in LV:
    l = np.array(load[c]); k = len(l)
    R = raw[c]
    alpha = k / (k - 1) * (1 - R.var(0, ddof=1).sum() / R.sum(1).var(ddof=1))
    cr = l.sum() ** 2 / (l.sum() ** 2 + (1 - l ** 2).sum())
    ave = (l ** 2).mean()
    res["construct"][c] = dict(alpha=float(alpha), cr=float(cr), ave=float(ave))
    for it, v in zip(ITEMS[c], l):
        res["items"][it] = float(v)
    for j, it in enumerate(ITEMS[c]):
        others = np.delete(X[c], j, axis=1)
        y = X[c][:, j]
        b = ols(y, others)
        rr = 1 - ((y - others @ b) ** 2).sum() / (y ** 2).sum()
        res["vif"][it] = float(1 / (1 - rr))
# HTMT
C = np.corrcoef(np.column_stack([raw[c] for c in LV]).T)
idx, s = {}, 0
for c in LV:
    idx[c] = list(range(s, s + BLOCKS[c])); s += BLOCKS[c]
def mean_off(a, b):
    sub = C[np.ix_(idx[a], idx[b])]
    if a == b:
        m = sub[np.triu_indices(len(idx[a]), 1)]
        return m.mean()
    return sub.mean()
res["htmt"] = {f"{a}|{b}": float(mean_off(a, b) / np.sqrt(mean_off(a, a) * mean_off(b, b)))
               for i, a in enumerate(LV) for b in LV[:i]}
res["fl"] = {f"{a}|{b}": (float(np.sqrt(res["construct"][a]["ave"])) if a == b else float(np.corrcoef(Y[a], Y[b])[0, 1]))
             for i, a in enumerate(LV) for b in LV[: i + 1]}
# ---- f2 ----
for c, ps in PRED.items():
    for p in ps:
        rest = [q for q in ps if q != p]
        P = np.column_stack([Y[q] for q in rest])
        b = ols(Y[c], P)
        r2ex = 1 - ((Y[c] - P @ b) ** 2).sum() / (Y[c] ** 2).sum()
        res.setdefault("_f2", {})[(p, c)] = float((r2[c] - r2ex) / (1 - r2[c]))
# ---- bootstrap ----
rng = np.random.default_rng(7)
B = 5000
bp = {k: [] for k in beta}; bi = {k: [] for k in IND}; br2 = {k: [] for k in r2}; bf = {k: [] for k in res["_f2"]}
for _ in range(B):
    ix = rng.integers(0, N, N)
    Xb = {c: z(raw[c][ix]) for c in LV}
    Yb, _, bb, rb = pls(Xb)
    for k in beta: bp[k].append(bb[k])
    for e, m in IND: bi[(e, m)].append(bb[(e, m)] * bb[(m, "PI")])
    for k in r2: br2[k].append(rb[k])
def tp(o, arr):
    sd = float(np.std(arr, ddof=1)); t = abs(o) / sd
    return sd, float(t), float(2 * (1 - stats.t.cdf(t, N - 1)))
for p, c, h in PATHS:
    o = beta[(p, c)]; sd, t, pv = tp(o, bp[(p, c)])
    lo, hi = np.percentile(bp[(p, c)], [2.5, 97.5])
    res["paths"].append(dict(path=f"{p} -> {c}", hyp=h, o=o, sd=sd, t=t, p=pv, lo=float(lo), hi=float(hi),
                             f2=res["_f2"][(p, c)]))
for c in r2:
    k = len(PRED[c]); adj = 1 - (1 - r2[c]) * (N - 1) / (N - k - 1)
    sd, t, pv = tp(r2[c], br2[c])
    res["r2"][c] = dict(r2=r2[c], adj=float(adj), p=pv)
for e, m in IND:
    o = beta[(e, m)] * beta[(m, "PI")]; sd, t, pv = tp(o, bi[(e, m)])
    lo, hi = np.percentile(bi[(e, m)], [2.5, 97.5])
    res["indirect"].append(dict(path=f"{e} -> {m} -> PI", o=float(o), sd=sd, t=t, p=pv, lo=float(lo), hi=float(hi)))
del res["_f2"]
# ---- demographics & descriptives ----
CODES = {
    "Gender": {1: "Male", 2: "Female", 3: "Other / prefer not to say"},
    "Age": {1: "18–24", 2: "25–34", 3: "35–44", 4: "45–54", 5: "55 and above"},
    "Education": {1: "Up to 12th", 2: "Graduate", 3: "Postgraduate", 4: "Doctorate / professional"},
    "Income": {1: "Below ₹25,000", 2: "₹25,000–50,000", 3: "₹50,001–1,00,000", 4: "₹1,00,001–2,00,000", 5: "Above ₹2,00,000"},
    "Bought_WF": {1: "Yes", 2: "No"},
}
res["demo"] = {v: [(lab, int((df[v] == k).sum()), float((df[v] == k).mean() * 100)) for k, lab in m.items()] for v, m in CODES.items()}
res["means"] = {c: float(df[ITEMS[c]].mean(1).mean()) for c in LV}
json.dump(res, open(out, "w"), indent=1)
print(json.dumps({k: res[k] for k in ("n", "construct", "r2")}, indent=1))
for p in res["paths"]: print(p["hyp"], p["path"], round(p["o"], 3), round(p["t"], 2), round(p["p"], 4))
for p in res["indirect"]: print(p["path"], round(p["o"], 3), round(p["t"], 2), round(p["p"], 4))
print("max HTMT", max(res["htmt"].values()), "max VIF", max(res["vif"].values()), "min load", min(res["items"].values()))
