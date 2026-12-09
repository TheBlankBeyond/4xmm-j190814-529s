"""Fe K line fluxes per instrument, ratio I(6.97)/I(6.70) and the ionisation temperature it implies for collisional equilibrium (APEC 3.1.3)."""
import sys, os, json, numpy as np, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); rng = np.random.default_rng(5)
# APEC: line photon fluxes of the Fe XXV complex (6.60-6.75 keV) and Fe XXVI Ly-alpha (6.90-7.02 keV) = (abund=1) - (abund=0) spectra
xs.AllData.clear(); xs.AllModels.clear(); xs.AllModels.setEnergies("5.0 9.0 4000 lin"); m = xs.Model("apec"); kts = np.array([2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20, 25, 30, 40, 50, 64.0]); tab = []
e = np.array(m.energies(0)); em = 0.5 * (e[1:] + e[:-1]); b67 = (em > 6.60) & (em < 6.75); b69 = (em > 6.90) & (em < 7.02); cont = (em > 6.0) & (em < 6.3)
for kt in kts:
    m.setPars(float(kt), 1.0, 0.0, 1.0); v1 = np.array(m.values(0)); m.setPars(float(kt), 0.0, 0.0, 1.0); v0 = np.array(m.values(0))
    l67 = (v1 - v0)[b67].sum(); l69 = (v1 - v0)[b69].sum(); c67 = np.interp(6.68, em, v1 * 0 + v0 / np.diff(e)); c69 = np.interp(6.97, em, v0 / np.diff(e))
    tab.append(dict(kT=float(kt), ratio_697_670=float(l69 / l67), ew67_eV_solar=float(1000 * l67 / c67), ew697_eV_solar=float(1000 * l69 / c69)))
xs.AllModels.setEnergies("reset"); R = np.array([t["ratio_697_670"] for t in tab]); out = {"apec_table_wilm_abund": tab, "instruments": {}}
def kt_of(r): return float(np.interp(r, R, kts)) if R[0] <= r <= R[-1] else (float("nan") if r < R[0] else float("inf"))
draws = {}
for lab, fj, mk in (("XMM2018", "fits_xmm2018_merged.json", "P3"), ("XRISM_Xtend", "fits_xrism.json", "P3"), ("XMM2003_04", "fits_xmm0304.json", "P0g")):
    p = f"{W}/results/{fj}"
    if not os.path.exists(p): continue
    r = json.load(open(p))["fits"][mk]; g = r["gauss_names"]; d = {"continuum_model": mk}; dd = []; r.setdefault("eqwidth_eV", {gn: float("nan") for gn in g})
    for gn, en in zip(g, F.LINES):
        q = r["params"][f"{gn}.norm"]; lo, hi = q["err90"]; sig = (hi - lo) / 3.29; d[f"{en:.2f}"] = dict(flux_ph_cm2_s=q["value"], err90=[lo, hi], eqwidth_eV=r["eqwidth_eV"][gn], eqwidth_90=[r["eqwidth_eV"][gn] * lo / q["value"], r["eqwidth_eV"][gn] * hi / q["value"]])
        x = rng.normal(q["value"], sig, 40000); dd.append(x)
    dd = np.array(dd); draws[lab] = (np.array([r["params"][f"{gn}.norm"]["value"] for gn in g]), np.array([(r["params"][f"{gn}.norm"]["err90"][1] - r["params"][f"{gn}.norm"]["err90"][0]) / 3.29 for gn in g]))
    ok = (dd[1] > 0) & (dd[2] > 0); rr = dd[2][ok] / dd[1][ok]; q = np.percentile(rr, [5, 50, 95]); d["ratio_697_670"] = dict(best=float(draws[lab][0][2] / draws[lab][0][1]), p5_50_95=q.tolist(), kT_ion_keV=dict(best=kt_of(draws[lab][0][2] / draws[lab][0][1]), lo90=kt_of(q[0]), hi90=kt_of(q[2])))
    d["ew_sum_670_697_eV"] = d["6.70"]["eqwidth_eV"] + d["6.97"]["eqwidth_eV"]; out["instruments"][lab] = d
    print(lab, mk, {k: (v["flux_ph_cm2_s"], v["err90"], round(v["eqwidth_eV"], 1)) for k, v in d.items() if k[0] == "6"}, d["ratio_697_670"])
if len(draws) >= 2:   # consistency and inverse-variance combination
    (v1, s1), (v2, s2) = draws["XMM2018"], draws["XRISM_Xtend"]; z = (v1 - v2) / np.hypot(s1, s2)
    V = np.array([draws[k][0] for k in draws]); S = np.array([draws[k][1] for k in draws]); wts = 1 / S**2; vc = (V * wts).sum(0) / wts.sum(0); sc = 1 / np.sqrt(wts.sum(0)); chi2 = ((V - vc)**2 * wts).sum(0)
    x = rng.normal(vc[:, None], sc[:, None], (3, 40000)); ok = (x[1] > 0) & (x[2] > 0); q = np.percentile(x[2][ok] / x[1][ok], [5, 50, 95])
    out["combined_all_epochs"] = dict(epochs=list(draws), chi2_consistency_per_line_dof=[chi2.tolist(), len(draws) - 1], z_scores_xmm2018_vs_xrism_640_670_697=z.tolist(), snr=(vc / sc).tolist(), combined_flux=vc.tolist(), combined_sigma=sc.tolist(), ratio_697_670=dict(best=float(vc[2] / vc[1]), p5_50_95=q.tolist(), kT_ion_keV=dict(best=kt_of(vc[2] / vc[1]), lo90=kt_of(q[0]), hi90=kt_of(q[2]))))
json.dump(out, open(f"{W}/results/fe_lines.json", "w"), indent=1); print(out.get("combined_all_epochs")); ([(t["kT"], round(t["ratio_697_670"], 3), round(t["ew67_eV_solar"]), round(t["ew697_eV_solar"])) for t in tab])
