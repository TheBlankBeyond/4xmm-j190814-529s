"""Phase-resolved and bootstrap figures from results/*.json and the phase PHA files (no XSPEC needed)."""
import json, os, numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from astropy.io import fits
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); R = f"{W}/results"
st = json.load(open(f"{R}/phase_xmm2018_stats.json"))
fig, ax = plt.subplots(2, 2, figsize=(10.5, 7.5))
h = np.array(st["fold_0p5_10"]["profile16"]); x = (np.arange(16) + 0.5) / 16; ph0 = st["fold_0p5_10"]["phase_max"]
ax[0, 0].errorbar(np.r_[x, x + 1], np.r_[h, h], yerr=np.sqrt(np.r_[h, h]), fmt="k", drawstyle="steps-mid", lw=1); ax[0, 0].set_xlabel(f"Phase (P = 529.17 s; arbitrary zero)"); ax[0, 0].set_ylabel("EPIC counts per bin, 0.5–10 keV (source region)")
for k in (0, 1): ax[0, 0].axvspan((ph0 + 0.375) % 1 + k, (ph0 + 0.625) % 1 + k, color="orange", alpha=0.25, label="'dip' quarter (post hoc)" if k == 0 else None); ax[0, 0].axvline(ph0 + k, color="b", ls=":", lw=0.8)
ax[0, 0].legend(fontsize=8, frameon=False); ax[0, 0].set_title("XMM 2018 folded light curve", fontsize=10)
b = ["0.5-2", "2-4", "4-6", "6-10"]; ec = [1.25, 3, 5, 8]; ew = [0.75, 1, 1, 2]
ax[0, 1].errorbar(ec, [st["bands"][k]["cos_component_net"] for k in b], xerr=ew, yerr=[st["bands"][k]["amp_err"] for k in b], fmt="ko", capsize=2)
ax[0, 1].axhline(0, color="gray", lw=0.6); ax[0, 1].set_xlabel("Energy (keV)"); ax[0, 1].set_ylabel("Net first-harmonic amplitude"); ax[0, 1].set_title("Pulse amplitude vs energy", fontsize=10)
hb = st["hardness_vs_phase_rel_to_max"]; ax[1, 0].errorbar([q["phase"] for q in hb], [q["hr"] for q in hb], yerr=[q["hr_err"] for q in hb], fmt="ks-", capsize=2); ax[1, 0].set_xlabel("Phase relative to pulse maximum"); ax[1, 0].set_ylabel("Hardness (4–10 keV)/(0.5–4 keV), net"); ax[1, 0].set_title("Hardness vs phase (dip at 0.5)", fontsize=10)
# dip / off-dip count-rate ratio vs energy from the PHA files (pn+MOS1+MOS2 summed, background subtracted)
edges = np.array([0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.2, 7.1, 10.0]); num = np.zeros(len(edges) - 1); den = np.zeros(len(edges) - 1); bgc = np.zeros(len(edges) - 1)
for c in ("PN", "M1", "M2"):
    e = (np.arange(fits.getdata(f"{W}/data/xmm/phase/{c}_dip.pha", 1)["COUNTS"].size) + 0.5) * 0.005
    for arr, nm in ((num, "dip"), (den, "offdip"), (bgc, "bg")): arr += np.histogram(e, edges, weights=fits.getdata(f"{W}/data/xmm/phase/{c}_{nm}.pha", 1)["COUNTS"])[0]
bgs = bgc * 400.0 / 7500.0; n1 = num - 0.25 * bgs; n2 = den - 0.75 * bgs; ratio = (n1 / 0.25) / (n2 / 0.75); err = ratio * np.sqrt(num / n1**2 + den / n2**2)
ax[1, 1].errorbar(0.5 * (edges[1:] + edges[:-1]), ratio, xerr=0.5 * np.diff(edges), yerr=err, fmt="ko", capsize=2); ax[1, 1].axhline(1, color="gray", lw=0.6)
ax[1, 1].set_xlabel("Energy (keV)"); ax[1, 1].set_ylabel("Net rate ratio dip / off-dip"); ax[1, 1].set_title("Spectral ratio in the dip (post hoc selection)", fontsize=10); ax[1, 1].set_ylim(0, 1.4)
json.dump(dict(edges=edges.tolist(), ratio=ratio.tolist(), err=err.tolist()), open(f"{R}/phase_dip_ratio.json", "w"))
fig.tight_layout(); fig.savefig(f"{W}/figures/fig4_phase_resolved_xmm2018.png", dpi=200); plt.close(fig)
# bootstrap
bs = {k: json.load(open(f"{R}/boot_null_{k}.json")) for k in ("N1", "I2") if os.path.exists(f"{R}/boot_null_{k}.json")}
if bs:
    fig, ax = plt.subplots(1, 3, figsize=(13, 3.8)); summ = {}
    for j, (a, b_, lab) in enumerate((("N1", "I2", "T = C(N1: cut-off PL, 6.4 only) − C(I2: apec IP)"), ("N4", "I2", "T' = C(N4: cut-off PL + 3 lines) − C(I2)"), ("N1", "N4", "ΔC for adding 6.70+6.97 keV lines to N1"))):
        for k, col in (("N1", "#1f4e9c"), ("I2", "#c0392b")):
            if k not in bs: continue
            s = np.array([r[a] - r[b_] for r in bs[k]["sims"] if np.isfinite(r[a]) and np.isfinite(r[b_])]); obs = bs[k]["obs"][a] - bs[k]["obs"][b_]
            ax[j].hist(s, bins=15, alpha=0.55, color=col, label=f"simulated under {k} (n={len(s)})"); summ[f"{a}-{b_}|null={k}"] = dict(obs=obs, n=len(s), median=float(np.median(s)), p2_5=float(np.percentile(s, 2.5)), p97_5=float(np.percentile(s, 97.5)), frac_ge_obs=float((s >= obs).mean()), frac_le_obs=float((s <= obs).mean()))
        ax[j].axvline(obs, color="k", lw=1.5, label=f"observed = {obs:.1f}"); ax[j].set_xlabel(lab, fontsize=8.5); ax[j].legend(fontsize=7, frameon=False)
    ax[0].set_ylabel("simulations"); fig.suptitle("Parametric bootstrap, XMM 2018 pn+MOS (real exposures, responses, backgrounds)", fontsize=10); fig.tight_layout(); fig.savefig(f"{W}/figures/fig5_bootstrap_model_discrimination.png", dpi=200); plt.close(fig)
    json.dump(summ, open(f"{R}/bootstrap_summary.json", "w"), indent=1); print(json.dumps(summ, indent=0))
