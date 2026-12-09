"""Figures from real data + best-fit models. Usage: 08_figures.py (after 03_fit / 06_phasefit / 07_bootstrap have written results/)."""
import sys, os, json, numpy as np, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F, models as MD
from datasets import get_ds
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); xs.Plot.device = "/null"; xs.Plot.xAxis = "keV"
plt.rcParams.update({"font.size": 10, "axes.linewidth": 0.8})
COL = ["#1f4e9c", "#c0392b", "#2e8b57", "#8e44ad"]
def arrays(ds, res, name, rebin=(5, 80), zero_lines=False):
    ds.load(); expr, init, lines, _ = MD.M[name]; F.build(expr, init, lines, ds.n); F.set_state(res[name]["state"])
    xs.Plot.setRebin(rebin[0], rebin[1]); xs.Plot("ldata"); out = []
    for g in range(1, ds.n + 1):
        d = dict(x=np.array(xs.Plot.x(g)), xe=np.array(xs.Plot.xErr(g)), y=np.array(xs.Plot.y(g)), ye=np.array(xs.Plot.yErr(g)), m=np.array(xs.Plot.model(g))); out.append(d)
    if zero_lines:
        m = xs.AllModels(1)
        for cn in m.componentNames:
            if cn.startswith("gaussian"): getattr(m, cn).norm.values = [0.0]
        xs.Plot("ldata")
        for g in range(1, ds.n + 1): out[g - 1]["m0"] = np.array(xs.Plot.model(g))
    return out
def spec_fig(which, fj, mods, title, outname, rebin=(5, 80)):
    res = json.load(open(fj))["fits"]; ds = get_ds(which); mods = [m for m in mods if m in res]
    fig, ax = plt.subplots(1 + len(mods), 1, figsize=(7.2, 4.2 + 1.7 * len(mods)), sharex=True, gridspec_kw=dict(height_ratios=[3] + [1] * len(mods), hspace=0.05))
    for j, mn in enumerate(mods):
        A = arrays(ds, res, mn, rebin)
        for g, d in enumerate(A):
            if j == 0: ax[0].errorbar(d["x"], d["y"], xerr=d["xe"], yerr=d["ye"], fmt=".", ms=3, lw=0.7, color=COL[g], label=ds.specs[g]["label"])
            if j == 0: ax[0].step(d["x"], d["m"], where="mid", color=COL[g], lw=1.0, alpha=0.8)
            ax[j + 1].errorbar(d["x"], (d["y"] - d["m"]) / d["ye"], xerr=d["xe"], yerr=1, fmt=".", ms=3, lw=0.6, color=COL[g])
        ax[j + 1].axhline(0, color="k", lw=0.6); ax[j + 1].set_ylabel("(data−model)/σ"); ax[j + 1].set_ylim(-4.5, 4.5)
        ax[j + 1].text(0.01, 0.82, f"{mn}: {res[mn]['expr'].replace('constant*','')}   C={res[mn]['cstat']:.1f}, dof={res[mn]['dof']}", transform=ax[j + 1].transAxes, fontsize=7.5)
    ax[0].set_xscale("log"); ax[0].set_yscale("log"); ax[0].set_ylabel("net counts s$^{-1}$ keV$^{-1}$"); ax[0].legend(fontsize=8, frameon=False); ax[0].set_title(title + f" — curves: model {mods[0]}", fontsize=10)
    ax[-1].set_xlabel("Energy (keV)"); ax[-1].set_xticks([0.5, 1, 2, 3, 5, 7, 10]); ax[-1].set_xticklabels(["0.5", "1", "2", "3", "5", "7", "10"]); ax[0].set_xlim(0.5, 10)
    lo = min(d["y"][d["y"] > 0].min() for d in A); ax[0].set_ylim(lo * 0.5, None)
    fig.savefig(f"{W}/figures/{outname}", dpi=200, bbox_inches="tight"); plt.close(fig)
def fek_fig():
    fig, axs = plt.subplots(1, 2, figsize=(10, 4), sharey=False)
    for ax, (which, fj, lab) in zip(axs, (("xmm2018", f"{W}/results/fits_xmm2018_merged.json", "XMM-Newton 2018 EPIC-pn"), ("xrism", f"{W}/results/fits_xrism.json", "XRISM Xtend 2024 (466 ks)"))):
        if not os.path.exists(fj): continue
        res = json.load(open(fj))["fits"]; ds = get_ds(which); A = arrays(ds, res, "P3", (4, 6), zero_lines=True)[0]; s = (A["x"] > 5.0) & (A["x"] < 8.2)
        ax.errorbar(A["x"][s], A["y"][s], xerr=A["xe"][s], yerr=A["ye"][s], fmt="k.", ms=4, lw=0.8, label="data (background subtracted)")
        A2 = arrays(ds, res, "P3", (4, 6))[0]; ax.step(A2["x"][s], A2["m"][s], where="mid", color=COL[1], lw=1.2, label="P3: partially covered power law + 3 lines")
        ax.step(A["x"][s], A["m0"][s], where="mid", color=COL[0], lw=1.0, ls="--", label="same, lines removed")
        if "N1" in res:
            B = arrays(ds, res, "N1", (4, 6))[0]; ax.step(B["x"][s], B["m"][s], where="mid", color=COL[2], lw=1.2, label="N1: cut-off PL + N$_H$~2×10$^{24}$ partial coverer + 6.4 keV only")
        for e in F.LINES: ax.axvline(e, color="gray", lw=0.5, ls=":")
        ax.set_xlabel("Energy (keV)"); ax.set_ylabel("net counts s$^{-1}$ keV$^{-1}$"); ax.set_title(lab, fontsize=10); ax.legend(fontsize=7, frameon=False); ax.set_ylim(0, None)
    fig.savefig(f"{W}/figures/fig2_FeK_zoom.png", dpi=200, bbox_inches="tight"); plt.close(fig)
if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("all", "xmm"): spec_fig("xmm2018", f"{W}/results/fits_xmm2018_merged.json", ["P3", "N1", "I2", "I1"], "HZN-005, XMM-Newton 0830450101 (2018)", "fig1_xmm2018_spectrum.png")
    if what in ("all", "xrism") and os.path.exists(f"{W}/results/fits_xrism.json"): spec_fig("xrism", f"{W}/results/fits_xrism.json", ["P3", "N1", "I2", "I1"], "HZN-005, XRISM Xtend 300013010/020/030 (2024)", "fig3_xrism_xtend_spectrum.png", (5, 60))
    if what in ("all", "fek"): fek_fig()
