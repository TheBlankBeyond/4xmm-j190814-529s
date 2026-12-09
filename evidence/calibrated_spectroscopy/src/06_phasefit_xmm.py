"""Joint fits of phase-resolved XMM 2018 spectra. Usage: 06_phasefit_xmm.py <hi> <lo> <out.json>   (e.g. max min | offdip dip)
Model: constant(camera)*constant(phase)*tbabs*pcfabs*(powerlaw+3 gaussians). Variants A/B/C/D as in SPECTRAL_PROTOCOL.md."""
import sys, os, json, numpy as np, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); hi, lo, out = sys.argv[1], sys.argv[2], os.path.abspath(sys.argv[3])
CAM = [("PN", "epn_e3_ff20_sdY2.rmf", "P0830450101PNS003SRCARF0014.fits"), ("M1", "m1_e13_im_pall_o.rmf", "P0830450101M1U003SRCARF0014.fits"), ("M2", "m2_e13_im_pall_o.rmf", "P0830450101M2S002SRCARF0014.fits")]
os.chdir(f"{W}/data/xmm"); specs = [(c, ph, r, a) for ph in (hi, lo) for c, r, a in CAM]
xs.AllData.clear(); xs.AllData(" ".join(f"{i+1}:{i+1} phase/{c}_{ph}_g1.pha" for i, (c, ph, r, a) in enumerate(specs)))
for i, (c, ph, r, a) in enumerate(specs):
    s = xs.AllData(i + 1); s.response = r; s.response.arf = a; s.background = f"phase/{c}_bg.pha"
xs.AllData.ignore("**-0.5 10.0-**"); xs.AllData.ignore("bad")
def run(variant):
    xs.AllModels.clear(); m = xs.Model("constant*constant*tbabs*pcfabs*(powerlaw+gaussian+gaussian+gaussian)"); ms = [xs.AllModels(g) for g in range(1, 7)]
    names = m.componentNames; cc, cp = names[0], names[1]; gs = [n for n in names if n.startswith("gaussian")]
    m.TBabs.nH.values = [1.5, 0.05, 0.01, 0.01, 50, 50]; m.pcfabs.nH.values = [8, 0.5, 0.5, 0.5, 500, 500]; m.pcfabs.CvrFract.values = [0.6, 0.01, 0, 0, 1, 1]; m.powerlaw.PhoIndex.values = [0.8, 0.01, -3, -3, 5, 5]; m.powerlaw.norm.values = [5e-5]
    for g, e in zip(gs, F.LINES):
        c = getattr(m, g); c.LineE.values = [e]; c.LineE.frozen = True; c.Sigma.values = [0.01]; c.Sigma.frozen = True; c.norm.values = [2e-6, 1e-7, 0, 0, 1e-3, 1e-3]
    getattr(m, cc).factor.values = [1.0]; getattr(m, cc).factor.frozen = True; getattr(m, cp).factor.values = [1.0]; getattr(m, cp).factor.frozen = True
    npar = m.nParameters
    for g in (2, 3):   # camera constants, hi phase
        p = getattr(ms[g - 1], cc).factor; p.untie(); p.frozen = False; p.values = [1.2, 0.01, 0.3, 0.3, 3, 3]
    for g in (5, 6):   # lo phase: camera constants tied to hi-phase ones
        getattr(ms[g - 1], cc).factor.link = f"{(g - 4) * npar + 1}"
    lo1 = ms[3]
    def free_lo(comp, par, val):
        p = getattr(getattr(lo1, comp), par); p.untie(); p.frozen = False; p.values = val; idx = 3 * npar + p.index
        for g in (5, 6): getattr(getattr(ms[g - 1], comp), par).link = f"{idx}"
    if variant in ("A", "C", "D"): free_lo(cp, "factor", [0.85, 0.01, 0.05, 0.05, 5, 5])
    else:
        for g in (4, 5, 6): getattr(ms[g - 1], cp).factor.link = "2"
    if variant in ("B", "D"): free_lo("pcfabs", "CvrFract", [0.7, 0.01, 0, 0, 1, 1]); free_lo("pcfabs", "nH", [8, 0.5, 0.5, 0.5, 500, 500])
    if variant in ("C", "D"): free_lo("powerlaw", "PhoIndex", [0.8, 0.01, -3, -3, 5, 5])
    best = None
    for nh in (8.0, 80.0):
        m.pcfabs.nH.values = [nh]
        c, dof = F.dofit(2)
        if best is None or c < best[0]: best = (c, dof, F.get_state(6))
    F.set_state(best[2]); c, dof = F.dofit(2)
    r = dict(variant=variant, cstat=c, dof=dof, hi={}, lo={}); k = 0
    for g, key in ((1, "hi"), (4, "lo")):
        mm = ms[g - 1]
        for cn in mm.componentNames:
            for pn in getattr(mm, cn).parameterNames:
                p = getattr(getattr(mm, cn), pn)
                if not p.frozen and not p.link:
                    k += 1; e = None
                    if key == "lo" and pn != "norm":
                        try: xs.Fit.error(f"maximum 50 2.706 {(g - 1) * npar + p.index}"); e = [float(p.error[0]), float(p.error[1])]
                        except Exception: pass
                    r[key][f"{cn}.{pn}"] = dict(value=float(p.values[0]), sigma=float(p.sigma), err90=e)
    k += 2; r["nfree"] = k; r["aic"] = c + 2 * k
    print(variant, f"C={c:.2f} dof={dof} k={k} AIC={r['aic']:.2f}", {a: {b: (round(v['value'], 4), v['err90']) for b, v in r[a].items()} for a in ("hi", "lo")}, flush=True); return r
res = {"hi": hi, "lo": lo, "counts": {f"{c}_{ph}": float(xs.AllData(i + 1).rate[0] * xs.AllData(i + 1).exposure) for i, (c, ph, r, a) in enumerate(specs)}, "fits": {}}
for v in "ABCD": res["fits"][v] = run(v)
json.dump(res, open(out, "w"), indent=1)
