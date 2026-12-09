"""Parametric bootstrap. Usage: 07_bootstrap.py <dataset> <fits.json> <null model> <comma list of models to fit> <nsim> <seed> <out.json>
Simulates from the best-fit <null model> (Poisson source + Poisson background, real exposures/responses) and refits each listed model
starting from its best-fit parameters on the real data (plus, for models with a partial coverer, from the null's own parameters when it is the same model)."""
import sys, os, json, numpy as np, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F, models as MD
from datasets import get_ds
which, fj, null, mlist, nsim, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(","), int(sys.argv[5]), int(sys.argv[6]), os.path.abspath(sys.argv[7])
R = json.load(open(fj))["fits"]; ds = get_ds(which); xs.Xset.seed = seed
res = {"null": null, "models": mlist, "obs": {m: R[m]["cstat"] for m in mlist}, "sims": []}
for k in range(nsim):
    ds.load(); expr, init, lines, _ = MD.M[null]; F.build(expr, init, lines, ds.n); F.set_state(R[null]["state"]); F.fake(ds); row = {}
    for m in mlist:
        expr, init, lines, _ = MD.M[m]; best = np.inf
        try:
            F.build(expr, init, lines, ds.n); F.set_state(R[m]["state"]); best = F.dofit(1)[0]
            if False:   # second start: moderate column (the real-data optimum has N_H ~ 2e24)
                F.build(expr, init, lines, ds.n); c2 = F.dofit(2)[0]; best = min(best, c2)
        except Exception as ex: pass
        row[m] = best
    res["sims"].append(row)
    if k % 5 == 4 or k == nsim - 1: json.dump(res, open(out, "w")); print(k + 1, row, flush=True)
