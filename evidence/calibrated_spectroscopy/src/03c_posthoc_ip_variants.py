"""POST HOC: richer IP-type models on XMM 2018 (two partial coverers; reflection), to test whether the poor fit of I2 is due to its simplicity."""
import sys, os, json, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F, models as MD
from datasets import get_ds
which = sys.argv[1]; out = os.path.abspath(sys.argv[2]); ds = get_ds(which); ds.load(); res = {"fits": {}}
def run(name, expr, setter, errs=()):
    best = None
    for variant in (0, 1):
        m = F.build(expr, MD.d(MD.PC, MD.APEC), (6.40,), ds.n); setter(m, variant); F.dofit(3); c = float(xs.Fit.statistic)
        if best is None or c < best[0]: best = (c, F.get_state(ds.n))
    m = F.build(expr, MD.d(MD.PC, MD.APEC), (6.40,), ds.n); F.set_state(best[1]); F.dofit(1); r = F.summary(ds.n, name, expr, errs); r["state"] = F.get_state(ds.n); res["fits"][name] = r
    print(f"[{name}] C={r['cstat']:.2f} dof={r['dof']} k={r['nfree']} AIC={r['aic']:.2f} | " + " ".join(f"{k}={v['value']:.4g}" + (f"({v['err90'][0]:.3g},{v['err90'][1]:.3g})" if v.get('err90') else "") for k, v in r["params"].items() if not v["frozen"]), flush=True); json.dump(res, open(out, "w"), indent=1)
def s2(m, v):
    names = [n for n in m.componentNames if n.startswith("pcfabs")]
    getattr(m, names[0]).nH.values = [[5.0, 8.0][v]]; getattr(m, names[0]).CvrFract.values = [0.8]; getattr(m, names[1]).nH.values = [[60.0, 150.0][v]]; getattr(m, names[1]).CvrFract.values = [0.6]; m.apec.kT.values = [[20.0, 40.0][v]]
run("I2d", "tbabs*pcfabs*pcfabs*(apec+gaussian)", s2, [("apec", "kT")])
def s3(m, v):
    m.reflect.rel_refl.values = [1.0, 0.05, 0, 0, 3, 3]; m.reflect.Redshift.frozen = True; m.reflect.abund.frozen = True; m.reflect.Fe_abund.frozen = True; m.reflect.cosIncl.values = [0.45]; m.reflect.cosIncl.frozen = True; m.pcfabs.nH.values = [[26.0, 8.0][v]]; m.apec.kT.values = [[20.0, 40.0][v]]
run("I2r", "tbabs*pcfabs*(reflect*apec+gaussian)", s3, [("apec", "kT"), ("reflect", "rel_refl")])
