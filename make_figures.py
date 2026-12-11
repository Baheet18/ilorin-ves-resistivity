"""Figures + summary for project 2 (run after ves_inversion.py)."""
import os, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import ves_inversion as V

HERE = os.path.dirname(os.path.abspath(__file__))
OUT, FIG = os.path.join(HERE, "results"), os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
res = json.load(open(os.path.join(OUT, "inversion_results.json")))
R = {d["station"]: d for d in res}
CREDIT = "Data: Raji & Abdulkadir (2020), Data in Brief 31:105975; Mendeley Data doi:10.17632/mph6p2f2xn.1 (CC BY-NC 3.0). Inversion: pyGIMLi."
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False})
C_DATA, C_LAY, C_SM = "#222222", "#c0392b", "#2e86c1"


def step(thk, rho, zmax):
    z = np.r_[0, np.cumsum(thk), zmax]
    return np.repeat(rho, 2), np.repeat(z, 2)[1:-1]


def depth_of_investigation(ab2max):
    return ab2max / 3.0   # rough rule of thumb for Schlumberger


# ---------- summary table ----------
df = pd.read_csv(os.path.join(OUT, "layer_models.csv"))
rows = []
for d in res:
    n, rho, thk = d["n"], np.array(d["rho"]), np.array(d["thk"])
    z = np.cumsum(thk)
    # geoelectric labels: layer 1 = top layer; 'conductive layer' = least resistive layer
    # between the top layer and the half-space; substratum = half-space
    if n >= 3:
        k = int(np.argmin(rho[1:-1]) + 1)
        cond_rho, cond_thk, cond_top = rho[k], thk[k], (z[k - 1] if k > 0 else 0)
    else:
        cond_rho = cond_thk = cond_top = np.nan
    rows.append(dict(station=d["station"], n=n, type=d["curve_type"], chi2=d["chi2"], rrms=d["rrms"],
                     top_rho=rho[0], top_thk=thk[0], cond_rho=cond_rho, cond_thk=cond_thk,
                     overburden_above_cond=cond_top,
                     depth_hs=z[-1], rho_hs=rho[-1], hs_rising=rho[-1] > rho[-2],
                     hs_ratio=rho[-1] / rho[-2], last_rhoa=d["rhoa"][-1],
                     rhoa_rising_end=d["rhoa"][-1] > d["rhoa"][-3]))
S = pd.DataFrame(rows)
S.to_csv(os.path.join(OUT, "interpreted_summary.csv"), index=False)

def q(x): x = np.asarray(x, float); x = x[np.isfinite(x)]; return dict(n=len(x), min=x.min(), p10=np.percentile(x,10), median=np.median(x), p90=np.percentile(x,90), max=x.max())
stats = {
    "n_stations": len(S),
    "layers_count": S.n.value_counts().sort_index().to_dict(),
    "rrms_pct": q(S.rrms), "chi2": q(S.chi2),
    "curve_types_top10": S.type.value_counts().head(10).to_dict(),
    "H_family_share": float(S.type.str.contains("H").mean()),
    "ends_in_H": float(S.type.str.endswith("H").mean()),
    "top_rho": q(S.top_rho), "top_thk": q(S.top_thk),
    "conductive_layer_rho": q(S.cond_rho), "conductive_layer_thk": q(S.cond_thk),
    "depth_to_halfspace": q(S.depth_hs), "rho_halfspace": q(S.rho_hs),
    "halfspace_more_resistive_share": float(S.hs_rising.mean()),
    "rhoa_still_rising_at_100m_share": float(S.rhoa_rising_end.mean()),
    "halfspace_deeper_than_DOI_33m_share": float((S.depth_hs > 33).mean()),
}
json.dump(stats, open(os.path.join(OUT, "summary_stats.json"), "w"), indent=1, default=float)

# ---------- fig 1: six representative soundings ----------
def pick():
    s = S.sort_values("rrms")
    chosen = []
    for t in ["H", "QH", "HA", "KH", "QQH", "HKH", "A", "2L", "HK", "QHA"]:
        c = s[(s.type == t)]
        if len(c): chosen.append(c.iloc[len(c)//2].station)
        if len(chosen) == 6: break
    for st in s.station:
        if len(chosen) == 6: break
        if st not in chosen: chosen.append(st)
    return chosen
show = pick()
fig, axs = plt.subplots(2, 6, figsize=(17, 7.2), gridspec_kw=dict(height_ratios=[1.25, 1]))
for j, st in enumerate(show):
    d = R[st]; ab2 = np.array(d["ab2"]); r = np.array(d["rhoa"])
    ax = axs[0, j]
    ax.loglog(ab2, r, "o", color=C_DATA, ms=4, label="field data")
    ax.loglog(ab2, d["smooth_resp"], "-", color=C_SM, lw=1.2, label="smooth fit")
    best = [f for f in d["fits"] if f["n"] == d["n"]][0]
    ax.loglog(ab2, best["resp"], "-", color=C_LAY, lw=2, label="layered fit")
    ax.set_title(f"{st}  ({d['curve_type']}-type, {d['n']} layers)\nrRMS {d['rrms']:.1f}%", fontsize=10)
    ax.set_xlabel("AB/2 (m)"); ax.grid(alpha=.3, which="both")
    if j == 0: ax.set_ylabel("apparent resistivity (Ωm)"); ax.legend(fontsize=8, frameon=False)
    ax = axs[1, j]
    zmax = 45
    x, y = step(np.array(d["thk"]), np.array(d["rho"]), zmax)
    xs, ys = step(V.SMOOTH_THK, np.array(d["smooth_model"]), zmax)
    ax.semilogx(xs, ys, color=C_SM, lw=1.2); ax.semilogx(x, y, color=C_LAY, lw=2)
    ax.axhline(depth_of_investigation(100), color="grey", ls=":", lw=1)
    ax.set_ylim(zmax, 0); ax.set_xlim(5, 20000); ax.grid(alpha=.3, which="both")
    ax.set_xlabel("resistivity (Ωm)")
    if j == 0: ax.set_ylabel("depth (m)"); ax.text(6, depth_of_investigation(100) - 1, "≈ depth of investigation", fontsize=7, color="grey")
fig.suptitle("Ilorin VES: field soundings and their 1D inversions (six of 85 stations)", fontsize=13, x=0.01, ha="left")
fig.text(0.01, 0.005, CREDIT, fontsize=7.5, color="grey")
fig.tight_layout(rect=(0, 0.02, 1, 0.96)); fig.savefig(os.path.join(FIG, "fig01_sounding_fits.png"), dpi=170); plt.close(fig)

# ---------- fig 2: all 85 smooth models stacked, sorted by depth to substratum ----------
order = S.sort_values("depth_hs").station.tolist()
zc = np.r_[0, np.cumsum(V.SMOOTH_THK), 60]
M = np.array([R[s]["smooth_model"] for s in order]).T
fig, ax = plt.subplots(figsize=(13, 5.2))
pc = ax.pcolormesh(np.arange(len(order) + 1), zc, np.log10(M), cmap="Spectral_r", vmin=1, vmax=3.5, shading="flat")
ax.plot(np.arange(len(order)) + .5, S.set_index("station").loc[order].depth_hs, "k.", ms=4, label="top of resistive half-space (layered model)")
doi = depth_of_investigation(100)
ax.axhspan(doi, 50, color="white", alpha=.55, lw=0)
ax.axhline(doi, color="k", ls=":", lw=1); ax.text(1, doi + 2.5, "below ≈ depth of investigation (AB/2 max / 3): poorly constrained, faded", fontsize=8)
ax.set_ylim(50, 0); ax.set_xlim(0, len(order)); ax.set_xticks([])
ax.set_xlabel("85 sounding stations, sorted by depth to the resistive half-space (not a map or a profile)")
ax.set_ylabel("depth (m)"); ax.legend(loc="lower right", fontsize=8, framealpha=.9)
cb = fig.colorbar(pc, ax=ax, pad=0.01); cb.set_label("log10 resistivity (Ωm)")
ax.set_title("All 85 Ilorin soundings inverted (smooth models): resistive topsoil, a conductive weathered zone, then a more resistive substratum", loc="left", fontsize=11)
fig.text(0.01, 0.005, CREDIT, fontsize=7.5, color="grey")
fig.tight_layout(rect=(0, 0.02, 1, 1)); fig.savefig(os.path.join(FIG, "fig02_all_models_stacked.png"), dpi=170); plt.close(fig)

# ---------- fig 3: comparison with published ranges ----------
pub = {
 "conductive (weathered) layer thickness (m)": [
   ("Raji & Abdulkadir 2020\n(adjacent area, 110 VES)", 1.4, 49.2),
   ("Oyebanji et al. 2025\n(Unilorin, 5 VES)", 6.4, 34.2)],
 "conductive (weathered) layer resistivity (Ωm)": [
   ("Raji & Abdulkadir 2020", 10.1, 421),
   ("Oyebanji et al. 2025", 50.4, 120.5),
   ("Olawuyi 2022\n(Kwara Poly, 14 VES)", 46, 1650)],
 "depth to resistive half-space (m)": [
   ("Olawuyi 2022\n(depth to fresh bedrock)", 5.6, 17.2),
   ("Olawuyi & Oluwole 2025\n(Ga-Gata, 25 VES)", 0.8, 46.1)],
}
ours = {"conductive (weathered) layer thickness (m)": S.cond_thk,
        "conductive (weathered) layer resistivity (Ωm)": S.cond_rho,
        "depth to resistive half-space (m)": S.depth_hs}
fig, axs = plt.subplots(1, 3, figsize=(16, 5.2))
for ax, (k, vals) in zip(axs, ours.items()):
    v = np.asarray(vals, float); v = v[np.isfinite(v)]
    logx = "resistivity" in k
    yy = [0]
    ax.plot([np.percentile(v, 10), np.percentile(v, 90)], [0, 0], color=C_LAY, lw=7, solid_capstyle="butt", alpha=.8)
    ax.plot([v.min(), v.max()], [0, 0], color=C_LAY, lw=1.5)
    ax.plot(np.median(v), 0, "o", color="white", mec=C_LAY, ms=8, mew=2)
    ax.scatter(v, np.random.default_rng(0).normal(0, 0.07, len(v)), s=8, color=C_LAY, alpha=.35)
    labels = [f"this inversion\n(85 VES, n={len(v)})"]
    for i, (lab, lo, hi) in enumerate(pub[k], start=1):
        ax.plot([lo, hi], [i, i], color="#555", lw=5, solid_capstyle="butt", alpha=.7)
        labels.append(lab)
    ax.set_yticks(range(len(labels))); ax.set_yticklabels(labels, fontsize=8.5); ax.invert_yaxis()
    if logx: ax.set_xscale("log")
    ax.set_title(k, fontsize=10.5); ax.grid(alpha=.3, axis="x")
fig.suptitle("How the inverted layers compare with published Ilorin resistivity studies\n(red: this work, thick bar = 10–90th percentile, dot = median; grey: published min–max ranges)", fontsize=11.5, x=0.01, ha="left")
fig.text(0.01, 0.005, CREDIT + " Published ranges from the papers listed in METHODS.md.", fontsize=7.5, color="grey")
fig.tight_layout(rect=(0, 0.02, 1, 0.9)); fig.savefig(os.path.join(FIG, "fig03_compare_published.png"), dpi=170); plt.close(fig)

# ---------- fig 4: curve types ----------
ct = S.type.value_counts()
fig, ax = plt.subplots(figsize=(8, 4))
ax.bar(ct.index, ct.values, color=C_LAY, alpha=.85)
ax.set_ylabel("number of soundings"); ax.set_title("Curve types of the 85 inverted soundings", loc="left")
for i, v in enumerate(ct.values): ax.text(i, v + .3, str(v), ha="center", fontsize=8)
fig.text(0.01, 0.005, "H = conductive layer between two resistive ones; Q = steadily falling; A = steadily rising; K = resistive layer between conductive ones.", fontsize=7.5, color="grey")
fig.tight_layout(rect=(0, 0.04, 1, 1)); fig.savefig(os.path.join(FIG, "fig04_curve_types.png"), dpi=170); plt.close(fig)

# ---------- fig 5: equivalence for one showcase H-type station ----------
cand = S[(S.type == "H") & (S.n == 3)].sort_values("rrms")
st = cand.iloc[len(cand)//2].station if len(cand) else S.sort_values("rrms").station.iloc[0]
d = R[st]; ab2, r = np.array(d["ab2"]), np.array(d["rhoa"])
base, acc = V.equivalence(ab2, r, d["n"], np.array(d["smooth_model"]), n_starts=200)
np.save(os.path.join(OUT, f"equivalence_{st}.npy"), acc)
n = d["n"]
fig, axs = plt.subplots(1, 3, figsize=(15, 4.8))
ax = axs[0]
L = V.Layered(ab2, r, n)
for p in acc[:120]:
    ax.loglog(ab2, L.fwd(np.log(p)), color=C_LAY, alpha=.06)
ax.loglog(ab2, r, "o", color=C_DATA, ms=4); ax.set_xlabel("AB/2 (m)"); ax.set_ylabel("apparent resistivity (Ωm)")
ax.set_title(f"{st}: {len(acc)} models that fit the data equally well", fontsize=10)
ax = axs[1]
for p in acc[:120]:
    x, y = step(p[:n-1], p[n-1:], 45); ax.semilogx(x, y, color=C_LAY, alpha=.08)
x, y = step(base["p"][:n-1], base["p"][n-1:], 45); ax.semilogx(x, y, color="k", lw=1.5, label="best fit")
ax.set_ylim(45, 0); ax.set_xlabel("resistivity (Ωm)"); ax.set_ylabel("depth (m)"); ax.legend(frameon=False, fontsize=8)
ax.set_title("the spread of acceptable layer models", fontsize=10)
ax = axs[2]
h2, r2 = acc[:, 1], acc[:, n]
ax.scatter(r2, h2, s=10, color=C_LAY, alpha=.5)
ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlabel("layer-2 resistivity (Ωm)")
from matplotlib.ticker import ScalarFormatter, NullFormatter
for a in (ax.xaxis, ax.yaxis):
    a.set_major_formatter(ScalarFormatter()); a.set_minor_formatter(NullFormatter())
ax.set_xticks([10, 12, 14, 16, 18]); ax.set_yticks([3.5, 4, 4.5, 5, 5.5, 6]); ax.set_ylabel("layer-2 thickness (m)")
Sc = h2 / r2
ax.set_title(f"equivalence: h/ρ (conductance) stays ≈ {np.median(Sc):.2f} S\n(spread {100*np.std(np.log(Sc)):.0f}% vs thickness {100*np.std(np.log(h2)):.0f}%)", fontsize=10)
fig.text(0.01, 0.005, CREDIT, fontsize=7.5, color="grey")
fig.tight_layout(rect=(0, 0.03, 1, 1)); fig.savefig(os.path.join(FIG, "fig05_equivalence.png"), dpi=170); plt.close(fig)
eq = dict(station=st, n_accepted=int(len(acc)),
          thk_layer2_p10_p90=[float(np.percentile(h2, 10)), float(np.percentile(h2, 90))],
          rho_layer2_p10_p90=[float(np.percentile(r2, 10)), float(np.percentile(r2, 90))],
          conductance_S_p10_p90=[float(np.percentile(Sc, 10)), float(np.percentile(Sc, 90))],
          depth_hs_p10_p90=[float(np.percentile(acc[:, :n-1].sum(1), 10)), float(np.percentile(acc[:, :n-1].sum(1), 90))],
          rho_hs_p10_p90=[float(np.percentile(acc[:, -1], 10)), float(np.percentile(acc[:, -1], 90))],
          best=dict(thk=base["p"][:n-1].tolist(), rho=base["p"][n-1:].tolist(), chi2=base["chi2"]))
json.dump(eq, open(os.path.join(OUT, "equivalence_summary.json"), "w"), indent=1)

# ---------- fig 6: misfit ----------
fig, ax = plt.subplots(figsize=(7, 3.6))
ax.hist(S.rrms, bins=np.arange(0, max(S.rrms.max(), 20) + 1, 1), color=C_LAY, alpha=.85)
ax.axvline(10, color="k", ls="--", lw=1); ax.text(10.2, ax.get_ylim()[1]*.85, "10% acceptance used by\nthe original authors", fontsize=8)
ax.set_xlabel("relative RMS misfit (%)"); ax.set_ylabel("stations"); ax.set_title("Data fit of the chosen layered models", loc="left")
fig.tight_layout(); fig.savefig(os.path.join(FIG, "fig06_misfit.png"), dpi=170); plt.close(fig)
print(json.dumps(stats, indent=1, default=float)); print(json.dumps(eq, indent=1)); print("showcase:", show)
