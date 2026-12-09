"""Fit every protocol model to a data set. Usage: 03_fit.py <dataset: xmm2018|xmm0304|xmmall|xrism|all> <out.json>"""
import sys, json, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, xspec as xs, fitlib as F, models as MD
from datasets import get_ds
which, out = sys.argv[1], os.path.abspath(sys.argv[2]); only = sys.argv[3].split(",") if len(sys.argv) > 3 else list(MD.M)
ds = get_ds(which); ds.load(); res = {"dataset": which, "spectra": [], "fits": {}}
if os.path.exists(out) and len(sys.argv) > 3: res["fits"] = json.load(open(out))["fits"]   # merge when only a subset is refitted
for i, s in enumerate(ds.specs):
    sp = xs.AllData(i + 1); res["spectra"].append(dict(label=s["label"], pha=s["pha"], rmf=s["rmf"], arf=s.get("arf"), bkg=s.get("bkg"), exposure=sp.exposure, net_rate=sp.rate[0], net_rate_err=sp.rate[1], n_bins=len(sp.noticed)))
    print(s["label"], "exp %.0f net rate %.5f +- %.5f bins %d" % (sp.exposure, sp.rate[0], sp.rate[1], len(sp.noticed)), flush=True)
for name in only:
    expr, init, lines, errs = MD.M[name]; best = None
    starts = [init]
    if "pcfabs.nH" in init:   # extra starting points for the partial coverer
        for nh, cf in ((8.0, 0.8), (150.0, 0.5)):
            j = dict(init); j["pcfabs.nH"] = [nh, 1, 0.5, 0.5, 500, 500]; j["pcfabs.CvrFract"] = [cf, 0.01, 0, 0, 1, 1]; starts.append(j)
    for j in starts:
        r = F.fit(ds, name, expr, j, lines, verbose=False)
        if best is None or r["cstat"] < best["cstat"] - 1e-3: best = r
    r = F.fit(ds, name, expr, init, lines, errors=errs, eqw=MD.EQW.get(name, ()), start=best["state"])
    r["lines"] = list(lines)
    # fluxes on spectrum 1 (observed), and absorption-corrected (both absorbers removed)
    try:
        F.build(expr, init, lines, ds.n); F.set_state(r["state"]); fl = {}
        for band in ("0.5 10.0", "2.0 10.0", "0.2 12.0"):
            xs.AllModels.calcFlux(band); fl["obs_" + band.replace(" ", "-")] = float(xs.AllData(1).flux[0])
        m = xs.AllModels(1); m.TBabs.nH.values = [0.0, 0.05, 0, 0, 50, 50]
        for band in ("0.5 10.0", "2.0 10.0"):
            xs.AllModels.calcFlux(band); fl["unabs_ism_" + band.replace(" ", "-")] = float(xs.AllData(1).flux[0])
        for cn, pn in (("pcfabs", "CvrFract"), ("pwab", "nHmax")):
            if cn in m.componentNames: getattr(getattr(m, cn), pn).values = [0.0 if cn == "pcfabs" else 1.1e-3]
        for band in ("0.5 10.0", "2.0 10.0", "0.1 100.0"):
            if band == "0.1 100.0": xs.AllModels.setEnergies("0.1 100. 2000 log")
            xs.AllModels.calcFlux(band); fl["intrinsic_" + band.replace(" ", "-")] = float(xs.AllData(1).flux[0])
        xs.AllModels.setEnergies("reset"); r["flux_cgs_spectrum1"] = fl
    except Exception as ex: r["flux_error"] = str(ex); xs.AllModels.setEnergies("reset")
    res["fits"][name] = r; json.dump(res, open(out, "w"), indent=1)
print("done")
