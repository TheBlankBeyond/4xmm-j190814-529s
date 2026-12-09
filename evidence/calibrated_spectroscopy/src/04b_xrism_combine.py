"""Sum the three Xtend source and background spectra (identical pointing/roll/region) and make an exposure-weighted ARF rebinned onto the
coarse-energy-grid RMF (xtdrmf dein=8,24 eV) used to speed up fitting."""
import numpy as np, sys
from astropy.io import fits
obs = ("300013010", "300013020", "300013030")
for t in ("src", "bkg"):
    hs = [fits.open(f"{t}_{o}.pha") for o in obs]; out = hs[0]; d = out[1].data; ex = [h[1].header["EXPOSURE"] for h in hs]
    d["COUNTS"][:] = sum(h[1].data["COUNTS"] for h in hs); out[1].header["EXPOSURE"] = sum(h[1].header["EXPOSURE"] for h in hs)
    bs = [h[1].header["BACKSCAL"] for h in hs]; out[1].header["BACKSCAL"] = float(np.average(bs, weights=ex)); print(t, bs, ex, d["COUNTS"].sum())
    for k in ("RESPFILE", "ANCRFILE", "BACKFILE"): out[1].header[k] = "none"
    fits.HDUList([out[0], out[1]]).writeto(f"{t}_sum.pha", overwrite=True)
r = fits.open("xtd_sum.rmf"); elo, ehi = r["MATRIX"].data["ENERG_LO"], r["MATRIX"].data["ENERG_HI"]
arfs = [fits.open(f"xtd_{o}.arf") for o in obs]; w = np.array(ex) / sum(ex); a0 = arfs[0][1].data; e0 = 0.5 * (a0["ENERG_LO"] + a0["ENERG_HI"])
sp = sum(wi * a[1].data["SPECRESP"] for wi, a in zip(w, arfs)); print("ARF ratio 020/010, 030/010 at 2 and 6 keV:", [[float(np.interp(x, e0, a[1].data["SPECRESP"]) / np.interp(x, e0, a0["SPECRESP"])) for x in (2, 6)] for a in arfs[1:]])
cs = np.concatenate([[0], np.cumsum(sp * (a0["ENERG_HI"] - a0["ENERG_LO"]))]); edges = np.concatenate([a0["ENERG_LO"], a0["ENERG_HI"][-1:]])
new = (np.interp(ehi, edges, cs) - np.interp(elo, edges, cs)) / (ehi - elo)
hdu = fits.BinTableHDU.from_columns([fits.Column("ENERG_LO", "E", unit="keV", array=elo), fits.Column("ENERG_HI", "E", unit="keV", array=ehi), fits.Column("SPECRESP", "E", unit="cm**2", array=new)], name="SPECRESP")
for k in ("TELESCOP", "INSTRUME", "HDUCLASS", "HDUCLAS1", "HDUCLAS2", "HDUVERS"):
    if k in arfs[0][1].header: hdu.header[k] = arfs[0][1].header[k]
fits.HDUList([fits.PrimaryHDU(), hdu]).writeto("xtd_sum.arf", overwrite=True)
