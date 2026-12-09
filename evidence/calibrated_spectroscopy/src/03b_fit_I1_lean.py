"""Lean mkcflow (I1) fit for XMM 2018: single start at the I2 absorber, 90% error on highT only (mkcflow is slow on three full-resolution EPIC responses)."""
import sys, os, json, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F, models as MD
from datasets import get_ds
out = os.path.abspath(sys.argv[1]); ds = get_ds("xmm2018"); ds.load(); expr, init, lines, _ = MD.M["I1"]; init = dict(init)
init.update({"TBabs.nH": [2.6, 0.05, 0.01, 0.01, 50, 50], "pcfabs.nH": [26.0, 1, 0.5, 0.5, 500, 500], "pcfabs.CvrFract": [0.76, 0.01, 0, 0, 1, 1], "mkcflow.highT": [40, 0.5, 1, 1, 79.9, 79.9], "mkcflow.Abundanc": [1.0, 0.01, 0.01, 0.01, 5, 5], "mkcflow.norm": [3e-10]})
r = F.fit(ds, "I1", expr, init, lines, errors=[("mkcflow", "highT")], eqw=["g1"]); r["lines"] = list(lines); json.dump({"fits": {"I1": r}}, open(out, "w"), indent=1)
