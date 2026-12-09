"""P3 with free line energies (within +-0.12 keV of 6.40/6.70/6.97; sigma = 10 eV fixed). Usage: 12_free_line_energies.py <dataset> <fits.json> <out.json>"""
import sys, os, json, xspec as xs
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__))); import fitlib as F, models as MD
from datasets import get_ds
which, fj, out = sys.argv[1], os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]); R = json.load(open(fj))["fits"]; ds = get_ds(which); ds.load()
expr, init, lines, _ = MD.M["P3"]; r = F.fit(ds, "P3_freeE", expr, init, lines, errors=[("g1", "LineE"), ("g2", "LineE"), ("g3", "LineE")], free_line_E=True, start=R["P3"]["state"])
r["deltaC_vs_fixed"] = R["P3"]["cstat"] - r["cstat"]; json.dump(r, open(out, "w"), indent=1)
