"""Phase-resolved XMM 2018 spectra of HZN-005 at P=529.17 s from the campaign-5 photon list (barycentric times).
Writes max/min half-cycle PHA files per camera (+ background from the 50-100" annulus of the same list) and energy-resolved pulse statistics."""
import numpy as np, json, os, sys
from astropy.io import fits
from scipy.optimize import curve_fit
W = os.path.dirname(os.path.dirname(os.path.abspath(__file__))); P = 529.17
d = np.load(sys.argv[1]); out = {"period_s": P}
t, pi, cam, bg = d["t_bary"], d["pi"], d["cam"], d["bg"]; T0 = float(np.floor(t.min())); ph = ((t - T0) / P) % 1.0
AREA = (20.0**2) / (100.0**2 - 50.0**2)
def sinfit(phs, nb=16):
    h, e = np.histogram(phs, np.linspace(0, 1, nb + 1)); x = 0.5 * (e[1:] + e[:-1])
    f = lambda x, a, b, p0: a * (1 + b * np.cos(2 * np.pi * (x - p0)))
    po, pc = curve_fit(f, x, h, p0=[h.mean(), 0.3, x[h.argmax()]], sigma=np.sqrt(np.maximum(h, 1)), absolute_sigma=True)
    if po[1] < 0: po[1] = -po[1]; po[2] += 0.5
    return po[0] * nb, po[1], po[2] % 1.0, np.sqrt(pc[1, 1]), np.sqrt(pc[2, 2]), h
band = (pi >= 500) & (pi < 10000); src = ~bg
ntot, amp, phi0, eamp, ephi, h = sinfit(ph[src & band]); out["fold_0p5_10"] = dict(n=int(ntot), amp_raw=amp, amp_err=eamp, phase_max=phi0, phase_max_err=ephi, T0_bary=T0, profile16=h.tolist())
dphi = (ph - phi0 + 0.5) % 1.0 - 0.5; ismax = np.abs(dphi) < 0.25
# energy-resolved amplitude (background-corrected: bg assumed unpulsed) and hardness
out["bands"] = {}
for lo, hi in ((500, 2000), (2000, 4000), (4000, 6000), (6000, 10000), (6200, 7100), (500, 4000), (4000, 10000)):
    b = (pi >= lo) & (pi < hi); ns = int((src & b).sum()); nbk = (bg & b).sum() * AREA; phs = ph[src & b]
    # unbinned first-harmonic amplitude at fixed phase convention
    c = np.mean(np.cos(2 * np.pi * (phs - phi0))); s = np.mean(np.sin(2 * np.pi * (phs - phi0))); a = 2 * np.hypot(c, s); ea = np.sqrt(2.0 / ns); corr = ns / (ns - nbk)
    nmax = int((src & b & ismax).sum()); nmin = int((src & b & ~ismax).sum())
    out["bands"][f"{lo/1000:g}-{hi/1000:g}"] = dict(n_src=ns, bg_scaled=float(nbk), amp_net=float(a * corr), amp_err=float(ea * corr), cos_component_net=float(2 * c * corr), phase_of_max=float((phi0 + np.arctan2(s, c) / (2 * np.pi)) % 1), n_max=nmax, n_min=nmin, net_max=nmax - nbk / 2, net_min=nmin - nbk / 2)
hb = []; 
for k in range(8):
    m = src & (np.floor(((ph - phi0) % 1.0) * 8) == k); nb1 = (bg & (pi >= 500) & (pi < 4000)).sum() * AREA / 8; nb2 = (bg & (pi >= 4000) & (pi < 10000)).sum() * AREA / 8
    s1 = (m & (pi >= 500) & (pi < 4000)).sum() - nb1; s2 = (m & (pi >= 4000) & (pi < 10000)).sum() - nb2
    hb.append(dict(phase=(k + 0.5) / 8, soft_net=float(s1), hard_net=float(s2), hr=float(s2 / s1), hr_err=float(s2 / s1 * np.sqrt((s2 + nb2) / s2**2 + (s1 + nb1) / s1**2))))
out["hardness_vs_phase_rel_to_max"] = hb
# PHA files
os.chdir(f"{W}/data/xmm"); os.makedirs("phase", exist_ok=True)
for c, stem, nch in (("PN", "P0830450101PNS003", 4096), ("M1", "P0830450101M1U003", 2400), ("M2", "P0830450101M2S002", 2400)):
    tmpl = fits.open(f"{stem}SRSPEC0014.fits"); expo = tmpl[1].header["EXPOSURE"]
    def write(sel, name, exposure, backscal):
        cts = np.bincount((pi[sel] // 5).astype(int), minlength=nch)[:nch].astype(np.int32)
        cols = fits.ColDefs([fits.Column("CHANNEL", "J", array=np.arange(nch)), fits.Column("COUNTS", "J", array=cts)])
        hdu = fits.BinTableHDU.from_columns(cols, name="SPECTRUM"); hh = hdu.header
        for k in ("TELESCOP", "INSTRUME", "FILTER", "CHANTYPE", "DETCHANS", "HDUCLASS", "HDUCLAS1", "HDUVERS", "POISSERR", "AREASCAL", "CORRSCAL", "SPECDELT", "SPECPIX"):
            if k in tmpl[1].header: hh[k] = tmpl[1].header[k]
        hh["HDUCLAS2"] = "TOTAL"; hh["HDUCLAS3"] = "COUNT"; hh["EXPOSURE"] = exposure; hh["BACKSCAL"] = backscal; hh["BACKFILE"] = "none"; hh["RESPFILE"] = "none"; hh["ANCRFILE"] = "none"; hh["CORRFILE"] = "none"; hh["TLMIN1"] = 0; hh["TLMAX1"] = nch - 1; hh["QUALITY"] = 0; hh["GROUPING"] = 0
        fits.HDUList([fits.PrimaryHDU(), hdu]).writeto(name, overwrite=True); return int(cts.sum())
    m = cam == c
    isdip = np.abs(((ph - phi0) % 1.0) - 0.5) < 0.125   # POST HOC: quarter cycle around the dip (hardness maximum)
    out[f"n_{c}_posthoc"] = dict(dip=write(m & src & isdip, f"phase/{c}_dip.pha", 0.25 * expo, 400.0), offdip=write(m & src & ~isdip, f"phase/{c}_offdip.pha", 0.75 * expo, 400.0))
    out[f"n_{c}"] = dict(max=write(m & src & ismax, f"phase/{c}_max.pha", 0.5 * expo, 400.0), min=write(m & src & ~ismax, f"phase/{c}_min.pha", 0.5 * expo, 400.0), all=write(m & src, f"phase/{c}_all.pha", expo, 400.0), bg=write(m & bg, f"phase/{c}_bg.pha", expo, 7500.0))
json.dump(out, open(f"{W}/results/phase_xmm2018_stats.json", "w"), indent=1); print(json.dumps(out, indent=0)[:3500])
