"""Model definitions frozen in SPECTRAL_PROTOCOL.md. Each: name -> (expr, init, line energies, error params)."""
PC = {"TBabs.nH": [2.0, 0.05, 0.01, 0.01, 50, 50], "pcfabs.nH": [40.0, 1, 0.5, 0.5, 500, 500], "pcfabs.CvrFract": [0.6, 0.01, 0, 0, 1, 1]}
NOPC = {"TBabs.nH": [2.0, 0.05, 0.01, 0.01, 50, 50]}
POW = {"powerlaw.PhoIndex": [0.9, 0.01, -3, -3, 5, 5], "powerlaw.norm": [1e-4]}
CPL = {"cutoffpl.PhoIndex": [0.5, 0.01, -3, -3, 5, 5], "cutoffpl.HighECut": [20, 0.5, 1, 1, 500, 500], "cutoffpl.norm": [1e-4]}
NTH = {"nthComp.Gamma": [1.5, 0.01, 1.001, 1.001, 5, 5], "nthComp.kT_e": [20, 0.5, 2, 2, 100, 100], "nthComp.kT_bb": [0.5, 0.01, 0.1, 0.1, 3, 3], "nthComp.inp_type": [0, -1], "nthComp.Redshift": [0, -1], "nthComp.norm": [1e-4]}
MKC = {"mkcflow.lowT": [0.0808, -1], "mkcflow.highT": [30, 0.5, 1, 1, 79.9, 79.9], "mkcflow.Abundanc": [0.5, 0.01, 0.01, 0.01, 5, 5], "mkcflow.Redshift": [5e-7, -1], "mkcflow.switch": [2, -1], "mkcflow.norm": [2e-10]}
APEC = {"apec.kT": [20, 0.5, 1, 1, 64, 64], "apec.Abundanc": [0.5, 0.01, 0.01, 0.01, 5, 5], "apec.Redshift": [0, -1], "apec.norm": [1e-3]}
PWAB = {"TBabs.nH": [2.0, 0.05, 0.01, 0.01, 50, 50], "pwab.nHmin": [1e-3, -1], "pwab.nHmax": [50, 1, 0.1, 0.1, 1000, 1000], "pwab.beta": [-0.5, 0.01, -1, -1, 1, 1]}
REFL = {"reflect.rel_refl": [1.0, 0.05, 0, 0, 2, 2], "reflect.Redshift": [0, -1], "reflect.abund": [1, -1], "reflect.Fe_abund": [1, -1], "reflect.cosIncl": [0.45, -1]}
G1, G3 = "gaussian", "gaussian+gaussian+gaussian"
def d(*a):
    o = {}
    for x in a: o.update(x)
    return o
M = {
 "P0":  ("tbabs*powerlaw", d(NOPC, POW), (), [("TBabs", "nH"), ("powerlaw", "PhoIndex")]),
 "P0g": (f"tbabs*(powerlaw+{G3})", d(NOPC, POW), (6.40, 6.70, 6.97), [("TBabs", "nH"), ("powerlaw", "PhoIndex"), ("g1", "norm"), ("g2", "norm"), ("g3", "norm")]),
 "P1":  ("tbabs*pcfabs*powerlaw", d(PC, POW), (), []),
 "P3":  (f"tbabs*pcfabs*(powerlaw+{G3})", d(PC, POW), (6.40, 6.70, 6.97), [("pcfabs", "CvrFract"), ("powerlaw", "PhoIndex"), ("g1", "norm"), ("g2", "norm"), ("g3", "norm")]),
 "N1b": (f"tbabs*(cutoffpl+{G1})", d(NOPC, CPL), (6.40,), []),
 "N1":  (f"tbabs*pcfabs*(cutoffpl+{G1})", d(PC, CPL), (6.40,), [("cutoffpl", "HighECut"), ("g1", "norm")]),
 "N1p": (f"tbabs*pcfabs*(powerlaw+{G1})", d(PC, POW), (6.40,), []),
 "N3":  (f"tbabs*pcfabs*(nthComp+{G1})", d(PC, NTH), (6.40,), []),
 "N4":  (f"tbabs*pcfabs*(cutoffpl+{G3})", d(PC, CPL), (6.40, 6.70, 6.97), [("cutoffpl", "HighECut"), ("g2", "norm"), ("g3", "norm")]),
 "I1b": (f"tbabs*(mkcflow+{G1})", d(NOPC, MKC), (6.40,), []),
 "I1":  (f"tbabs*pcfabs*(mkcflow+{G1})", d(PC, MKC), (6.40,), [("pcfabs", "nH"), ("pcfabs", "CvrFract"), ("mkcflow", "highT"), ("mkcflow", "Abundanc"), ("g1", "norm")]),
 "I1x": (f"tbabs*pcfabs*(mkcflow+{G3})", d(PC, MKC), (6.40, 6.70, 6.97), [("g2", "norm"), ("g3", "norm")]),
 "I2":  (f"tbabs*pcfabs*(apec+{G1})", d(PC, APEC), (6.40,), [("apec", "kT")]),
 "I3":  (f"tbabs*pwab*(mkcflow+{G1})", d(PWAB, MKC), (6.40,), [("mkcflow", "highT")]),
 "I4":  (f"tbabs*pcfabs*(reflect*mkcflow+{G1})", d(PC, REFL, MKC), (6.40,), [("reflect", "rel_refl"), ("mkcflow", "highT")]),
}
EQW = {"P3": ["g1", "g2", "g3"], "N4": ["g1", "g2", "g3"], "I1": ["g1"], "N1": ["g1"], "I2": ["g1"]}
