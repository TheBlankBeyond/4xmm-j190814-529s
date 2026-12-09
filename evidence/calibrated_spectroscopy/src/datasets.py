import os, glob, fitlib as F
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
def xmm(obs, src, cams):
    out = []
    for cam in cams:
        p = glob.glob(f"{W}/data/xmm/P{obs}{cam}*SRSPEC{src}_g1.pha")
        if not p: continue
        p = os.path.basename(p[0]); stem = p.split("SRSPEC")[0]
        from astropy.io import fits
        rmf = fits.getheader(f"{W}/data/xmm/{p}", 1)["RESPFILE"]
        out.append(dict(label=f"XMM {obs} {stem[11:13]}", pha=p, rmf=rmf, arf=f"{stem}SRCARF{src}.fits", bkg=f"{stem}BGSPEC{src}.fits"))
    return out
def get_ds(which):
    x18 = xmm("0830450101", "0014", ("PN", "M1", "M2"))
    x03 = xmm("0085200301", "000F", ("PN", "M1", "M2")) + xmm("0085200401", "000D", ("PN", "M1", "M2")) + xmm("0085200501", "000C", ("PN", "M1", "M2"))
    if which == "xmm2018": return F.DS(x18, cwd=f"{W}/data/xmm")
    if which == "pn2018": return F.DS(x18[:1], cwd=f"{W}/data/xmm")
    if which == "xmm0304": return F.DS(x03, cwd=f"{W}/data/xmm")
    if which == "xmmall": return F.DS(x18 + x03, cwd=f"{W}/data/xmm")
    if which == "xrism":
        if os.path.exists(f"{W}/data/xrism/work/xtd_sum.arf"): return F.DS([dict(label="XRISM Xtend 300013010+020+030", pha="../xrism/work/src_sum_g1.pha", rmf="../xrism/work/xtd_sum.rmf", arf="../xrism/work/xtd_sum.arf", bkg="../xrism/work/bkg_sum.pha")], cwd=f"{W}/data/xmm")
        xr = [dict(label=f"XRISM Xtend {o}", pha=f"../xrism/work/src_{o}_g1.pha", rmf=f"../xrism/work/xtd_{o}.rmf", arf=f"../xrism/work/xtd_{o}.arf", bkg=f"../xrism/work/bkg_{o}.pha") for o in ("300013010", "300013020", "300013030") if os.path.exists(f"{W}/data/xrism/work/xtd_{o}.arf")]
        return F.DS(xr, cwd=f"{W}/data/xmm")
    raise SystemExit("unknown dataset")
