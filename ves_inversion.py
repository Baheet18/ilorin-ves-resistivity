"""
Project 2 — open 1D inversion of 85 Schlumberger VES soundings from Ilorin
(Raji & Abdulkadir 2020, Data in Brief 31:105975; data: Mendeley Data
doi:10.17632/mph6p2f2xn.1, CC BY-NC 3.0) with pyGIMLi.

Steps
 1. load raw apparent resistivity (AB/2 = 1..100 m), merge repeated AB/2
    readings at segment overlaps (geometric mean), record the overlap jumps
 2. smooth (Occam-style) inversion on 24 fixed thin layers  -> pyGIMLi
 3. layered (blocky) inversion for 2..5 layers, multi-start least squares
    in log space using the pyGIMLi VES forward operator; pick the layer count
    by a parsimony rule on chi^2
 4. equivalence ensembles for showcase stations
 5. summary tables + figures
Run:  .venv/bin/python ves_inversion.py        (about 10-20 min on 6 cores)
"""
import os, json, warnings, logging
import numpy as np, pandas as pd
from multiprocessing import Pool
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
import pygimli as pg
from pygimli.physics.ves import VESModelling, VESRhoModelling
pg.core.setDeepDebug(0); logging.getLogger("pyGIMLi").setLevel(logging.ERROR)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "data", "vesdata.xlsx")
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

REL_ERR = 0.05      # 5 % relative error assumed: no error estimates were published; the
                    # repeated readings at segment overlaps differ by a median 3 % (75th pct 7 %)
ABS_ERR = 0.5       # Ohm-m: values are published as integers (rounding)
MN_FRAC = 0.1       # MN/2 not published -> assume MN/2 = AB/2 / 10 (near-ideal Schlumberger)
N_LAYERS = [2, 3, 4, 5]
N_STARTS = 8
RNG = np.random.default_rng(42)
SMOOTH_THK = np.diff(np.r_[0, np.geomspace(0.5, 45, 23)])   # 23 thin layers + half-space


def load():
    x = pd.read_excel(DATA, header=0)
    ab2_raw = x["Half AB"].values.astype(float)
    stations = [c for c in x.columns if c.startswith("VES")]
    out, jumps = {}, []
    for s in stations:
        r = x[s].values.astype(float)
        df = pd.DataFrame({"ab2": ab2_raw, "r": r})
        for a, g in df.groupby("ab2"):
            if len(g) > 1:
                jumps.append(dict(station=s, ab2=a, pct=100 * (g.r.max() / g.r.min() - 1)))
        g = df.groupby("ab2").r.apply(lambda v: float(np.exp(np.log(v).mean()))).reset_index()
        out[s] = (g.ab2.values, g.r.values)
    return out, pd.DataFrame(jumps)


def err_vec(r):
    return np.sqrt(REL_ERR**2 + (ABS_ERR / r) ** 2)


def smooth_inv(ab2, r):
    fop = VESRhoModelling(thk=SMOOTH_THK, ab2=ab2, mn2=ab2 * MN_FRAC)
    inv = pg.Inversion(fop=fop, verbose=False)
    inv.modelTrans = pg.trans.TransLogLU(1, 30000)
    inv.dataTrans = pg.trans.TransLog()
    start = pg.Vector(len(SMOOTH_THK) + 1, float(np.median(r)))
    m = inv.run(r, err_vec(r), startModel=start, lam=20, maxIter=30, verbose=False)
    return np.array(m), np.array(inv.response), float(inv.chi2())


PRIOR_SIGMA = 1.5   # weak damping (log units, ~x4.5) toward the blocked smooth model


class Layered:
    def __init__(self, ab2, r, n, p_ref=None):
        self.n = n
        self.fop = VESModelling(ab2=ab2, mn2=ab2 * MN_FRAC, nLayers=n)
        self.lr = np.log(r); self.e = err_vec(r)
        self.p_ref = p_ref

    def fwd(self, p):  # p = log([thk..., rho...])
        return np.array(self.fop.response(pg.Vector(np.exp(p))))

    def res(self, p):
        resp = self.fwd(p)
        if np.any(~np.isfinite(resp)) or np.any(resp <= 0):
            return np.full_like(self.lr, 1e3)
        return (np.log(resp) - self.lr) / self.e

    def res_reg(self, p):
        """data residuals + weak damping toward a reference model (Marquardt-style)"""
        if self.p_ref is None:
            return self.res(p)
        return np.r_[self.res(p), (p - self.p_ref) / PRIOR_SIGMA / np.sqrt(len(p))]


def bounds(n):
    lo = np.r_[np.full(n - 1, np.log(0.3)), np.full(n, np.log(3.0))]
    hi = np.r_[np.full(n - 1, np.log(60.0)), np.full(n, np.log(10000.0))]
    return lo, hi


def start_from_smooth(msm, n):
    """block the smooth model into n layers by equal log-depth splits"""
    z = np.r_[0, np.cumsum(SMOOTH_THK)]
    zb = np.geomspace(1.0, 30.0, n - 1) if n > 1 else []
    thk = np.diff(np.r_[0, zb])
    rho = []
    edges = np.r_[0, zb, 1e9]
    for i in range(n):
        sel = (z >= edges[i]) & (z < edges[i + 1])
        rho.append(np.exp(np.mean(np.log(msm[sel]))) if sel.any() else msm[-1])
    return np.log(np.r_[thk, rho])


def fit_layers(ab2, r, n, msm, n_starts=N_STARTS, rng=None, keep_all=False):
    rng = rng or np.random.default_rng(0)
    lo, hi = bounds(n)
    p_ref = np.clip(start_from_smooth(msm, n), lo + 1e-6, hi - 1e-6)
    L = Layered(ab2, r, n, p_ref)
    starts = [p_ref]
    for _ in range(n_starts - 1):
        thk = np.diff(np.r_[0, np.sort(np.exp(rng.uniform(np.log(0.5), np.log(40), n - 1)))])
        rho = np.exp(rng.uniform(np.log(5), np.log(3000), n))
        starts.append(np.log(np.r_[thk, rho]))
    sols = []
    for s0 in starts:
        s0 = np.clip(s0, lo + 1e-6, hi - 1e-6)
        try:
            sol = least_squares(L.res_reg, s0, bounds=(lo, hi), method="trf", x_scale=1.0,
                                diff_step=1e-3, max_nfev=400)
            chi2 = float(np.mean(L.res(sol.x) ** 2))   # data-only chi^2
            sols.append((chi2, sol.x))
        except Exception:
            pass
    sols.sort(key=lambda t: t[0])   # (ranked by data chi^2)
    best = sols[0]
    resp = L.fwd(best[1])
    out = dict(n=n, chi2=best[0], p=np.exp(best[1]), resp=resp,
               rrms=float(100 * np.sqrt(np.mean(((resp - r) / r) ** 2))))
    if keep_all:
        out["all"] = sols
    return out


def choose(fits):
    """parsimony: the fewest layers whose chi^2 is within 25 % of the best chi^2 over 2..5 layers"""
    cmin = min(f["chi2"] for f in fits)
    for f in fits:
        if f["chi2"] <= max(1.0, 1.25 * cmin):
            return f
    return fits[-1]


def curve_type(rho):
    t = ""
    for a, b, c in zip(rho[:-2], rho[1:-1], rho[2:]):
        t += "H" if (a > b < c) else "K" if (a < b > c) else "A" if (a < b < c) else "Q"
    return t or "2L"


def process(item):
    s, (ab2, r) = item
    msm, rsm, chi_sm = smooth_inv(ab2, r)
    fits = [fit_layers(ab2, r, n, msm) for n in N_LAYERS]
    best = choose(fits)
    n = best["n"]; thk = best["p"][: n - 1]; rho = best["p"][n - 1:]
    depth = np.cumsum(thk)
    # interpretation helpers (purely geoelectric, no lithology claimed)
    above = rho[:-1]
    i_low = int(np.argmin(above[1:]) + 1) if n > 2 else 0   # least resistive layer below the top layer
    return dict(
        station=s, ab2=ab2.tolist(), rhoa=r.tolist(),
        smooth_model=msm.tolist(), smooth_resp=rsm.tolist(), smooth_chi2=chi_sm,
        fits=[dict(n=f["n"], chi2=f["chi2"], rrms=f["rrms"], p=f["p"].tolist(), resp=f["resp"].tolist()) for f in fits],
        n=n, thk=thk.tolist(), rho=rho.tolist(), chi2=best["chi2"], rrms=best["rrms"],
        curve_type=curve_type(rho),
        depth_to_halfspace=float(depth[-1]),
        rho_halfspace=float(rho[-1]),
        low_layer_rho=float(rho[i_low]), low_layer_thk=float(thk[i_low]) if i_low < n - 1 else np.nan,
        top_rho=float(rho[0]), top_thk=float(thk[0]),
    )


def equivalence(ab2, r, n, msm, n_starts=150, seed=1, chi_tol=1.25):
    """many starts + noisy re-fits; keep models within chi_tol x best chi^2 (on original data)"""
    rng = np.random.default_rng(seed)
    L = Layered(ab2, r, n); lo, hi = bounds(n)
    base = fit_layers(ab2, r, n, msm, n_starts=12, rng=rng)
    pbest = np.log(base["p"]); chi_best = base["chi2"]
    acc = []
    for k in range(n_starts):
        rn = r * np.exp(rng.normal(0, REL_ERR, len(r)))      # data realisation
        Ln = Layered(ab2, rn, n)
        s0 = np.clip(pbest + rng.normal(0, 0.6, len(pbest)), lo + 1e-6, hi - 1e-6)
        sol = least_squares(Ln.res, s0, bounds=(lo, hi), method="trf", diff_step=1e-3, max_nfev=300)
        chi = float(np.mean(L.res(sol.x) ** 2))
        if chi <= chi_tol * max(chi_best, 1.0):
            acc.append(np.exp(sol.x))
    return base, np.array(acc)


if __name__ == "__main__":
    data, jumps = load()
    jumps.to_csv(os.path.join(OUT, "segment_overlap_jumps.csv"), index=False)
    with Pool(6) as pool:
        res = pool.map(process, list(data.items()))
    json.dump(res, open(os.path.join(OUT, "inversion_results.json"), "w"))
    rows = []
    for d in res:
        row = dict(station=d["station"], n_layers=d["n"], curve_type=d["curve_type"],
                   chi2=round(d["chi2"], 2), rrms_pct=round(d["rrms"], 2),
                   smooth_chi2=round(d["smooth_chi2"], 2),
                   depth_to_halfspace_m=round(d["depth_to_halfspace"], 2),
                   rho_halfspace=round(d["rho_halfspace"], 1))
        for i, v in enumerate(d["rho"]): row[f"rho{i+1}"] = round(v, 1)
        for i, v in enumerate(d["thk"]): row[f"h{i+1}"] = round(v, 2)
        rows.append(row)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, "layer_models.csv"), index=False)
    print(pd.DataFrame(rows).describe().T.to_string())
