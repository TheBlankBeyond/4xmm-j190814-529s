"""PyXspec helpers for the WS3 spectral analysis of HZN-005 (HEASoft 6.37.1 / XSPEC 12.15)."""
import os, json, numpy as np, xspec as xs
xs.Xset.chatter = 0; xs.Xset.logChatter = 0; xs.Fit.statMethod = "cstat"; xs.Fit.query = "no"; xs.Fit.nIterations = 300
xs.Xset.abund = "wilm"; xs.Xset.xsect = "vern"; xs.Xset.seed = 20261130
LINES = (6.40, 6.70, 6.97)
# The conda HEASoft 6.37.1 build ships no XSPEC modelData; AtomDB 3.1.3 files are taken from the HEASARC conda package xspec-data-6.36.
_APEC = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "data/xspecdata/heasoft/spectral/modelData/apec_v3.1.3")
if os.path.exists(_APEC + "_coco.fits"): xs.Xset.addModelString("APECROOT", _APEC)

class DS:
    """A set of spectra: list of dicts(pha, rmf, arf, bkg, label). Band in keV."""
    def __init__(self, specs, band=(0.5, 10.0), cwd=None):
        self.specs = specs; self.band = band; self.cwd = cwd
    def load(self):
        if self.cwd: os.chdir(self.cwd)
        xs.AllData.clear()
        xs.AllData(" ".join(f"{i+1}:{i+1} {s['pha']}" for i, s in enumerate(self.specs)))
        for i, s in enumerate(self.specs):
            sp = xs.AllData(i + 1); sp.response = s["rmf"]
            if s.get("arf"): sp.response.arf = s["arf"]
            if s.get("bkg"): sp.background = s["bkg"]
        self.ignore()
    def ignore(self):
        xs.AllData.ignore(f"**-{self.band[0]} {self.band[1]}-**"); xs.AllData.ignore("bad")
    @property
    def n(self): return len(self.specs)

def build(expr, init=None, lines=(), nds=1, free_line_E=False, sigma=0.01):
    """expr WITHOUT the leading constant. init: {'comp.par': value-or-list} by base component name; lines: energies for gaussians in order."""
    xs.AllModels.clear(); m = xs.Model("constant*" + expr); gi = 0
    for cn in m.componentNames:
        base = cn.split("_")[0]; c = getattr(m, cn)
        if base == "gaussian":
            e = lines[gi]; gi += 1
            c.LineE.values = [e, 0.005, e - 0.12, e - 0.12, e + 0.12, e + 0.12]; c.LineE.frozen = not free_line_E
            c.Sigma.values = [sigma]; c.Sigma.frozen = True; c.norm.values = [2e-6, 1e-7, 0, 0, 1e-3, 1e-3]
        for pn in c.parameterNames:
            k = f"{base}.{pn}"
            if init and k in init:
                v = init[k]; p = getattr(c, pn)
                if isinstance(v, str):
                    if v == "freeze": p.frozen = True
                else:
                    v = list(v) if isinstance(v, (list, tuple)) else [v]
                    if len(v) > 1 and v[1] < 0: p.values = [v[0]]; p.frozen = True
                    else: p.values = v
    m.constant.factor.values = [1.0]; m.constant.factor.frozen = True
    for g in range(2, nds + 1):
        mg = xs.AllModels(g); mg.constant.factor.untie(); mg.constant.factor.frozen = False; mg.constant.factor.values = [1.0, 0.01, 0.05, 0.05, 20, 20]
    return m

def get_state(nds):
    st = []
    for g in range(1, nds + 1):
        m = xs.AllModels(g); st.append([(m(i).values[0], m(i).frozen, m(i).link) for i in range(1, m.nParameters + 1)])
    return st
def set_state(st):
    for g, pl in enumerate(st, 1):
        m = xs.AllModels(g)
        for i, (v, fr, link) in enumerate(pl, 1):
            if not link: m(i).values = [v]
def dofit(n=2):
    for _ in range(n):
        try: xs.Fit.perform()
        except Exception as ex: pass
    return float(xs.Fit.statistic), int(xs.Fit.dof)
def summary(nds, name, expr, errors=(), eqw=()):
    """Collect parameters; errors: list of (comp, par) on group 1 to run 90% errors for."""
    m = xs.AllModels(1); c, dof = float(xs.Fit.statistic), int(xs.Fit.dof); pars = {}; nfree = 0
    gn = [c_ for c_ in m.componentNames if c_.startswith("gaussian")]; al = {f"g{i+1}": n_ for i, n_ in enumerate(gn)}
    errors = [(al.get(a, a), b) for a, b in errors]; eqw = [al.get(a, a) for a in eqw]
    for cn in m.componentNames:
        comp = getattr(m, cn)
        for pn in comp.parameterNames:
            p = getattr(comp, pn); pars[f"{cn}.{pn}"] = dict(value=float(p.values[0]), frozen=bool(p.frozen), sigma=float(p.sigma))
            nfree += (not p.frozen and not p.link)
    for g in range(2, nds + 1):
        p = xs.AllModels(g).constant.factor; pars[f"const_group{g}"] = dict(value=float(p.values[0]), frozen=bool(p.frozen), sigma=float(p.sigma)); nfree += (not p.frozen)
    for cn, pn in errors:
        try:
            p = getattr(getattr(m, cn), pn)
            if p.frozen: continue
            xs.Fit.error(f"maximum 50 2.706 {p.index}"); pars[f"{cn}.{pn}"]["err90"] = [float(p.error[0]), float(p.error[1])]; pars[f"{cn}.{pn}"]["err_flags"] = p.error[2]
        except Exception as ex: pars[f"{cn}.{pn}"]["err90"] = None
    c2, dof2 = float(xs.Fit.statistic), int(xs.Fit.dof)
    out = dict(name=name, gauss_names=gn, expr="constant*" + expr, cstat=c2, dof=dof2, nfree=int(nfree), aic=c2 + 2 * nfree, params=pars)
    try:
        xs.Fit.statTest = "pchi"; out["pearson_chi2"] = float(xs.Fit.testStatistic)
    except Exception: pass
    for cn in eqw:
        try:
            xs.AllModels.eqwidth(m.componentNames.index(cn) + 1); out.setdefault("eqwidth_eV", {})[cn] = float(xs.AllData(1).eqwidth[0]) * 1000
        except Exception as ex: out.setdefault("eqwidth_eV", {})[cn] = None
    return out
def fit(ds, name, expr, init=None, lines=(), errors=(), eqw=(), free_line_E=False, start=None, verbose=True):
    build(expr, init, lines, ds.n, free_line_E)
    if start is not None: set_state(start)
    dofit(); out = summary(ds.n, name, expr, errors, eqw); out["state"] = get_state(ds.n)
    if verbose:
        print(f"[{name}] C={out['cstat']:.2f} dof={out['dof']} k={out['nfree']} AIC={out['aic']:.2f} | " + " ".join(f"{k}={v['value']:.4g}" + (f"({v['err90'][0]:.3g},{v['err90'][1]:.3g})" if v.get('err90') else "") for k, v in out["params"].items() if not v["frozen"]), flush=True)
    return out
def fake(ds):
    """Replace loaded data by a Poisson realisation of the currently loaded model (and of the backgrounds)."""
    fs = [xs.FakeitSettings(response=s["rmf"], arf=s.get("arf", ""), background=s.get("bkg", ""), exposure=xs.AllData(i + 1).exposure, fileName=f"fake_{os.getpid()}_{i}.fak") for i, s in enumerate(ds.specs)]
    xs.AllData.fakeit(ds.n, fs, applyStats=True, filePrefix="", noWrite=True); ds.ignore()
def refit(ds, res, lines=None, init=None, free_line_E=False):
    """Refit a previously fitted model (dict from fit()) on the currently loaded data, starting at its best-fit state."""
    expr = res["expr"][len("constant*"):]; build(expr, init if init is not None else res.get("init"), lines if lines is not None else res.get("lines", ()), ds.n, free_line_E)
    set_state(res["state"]); return dofit(2)[0]
