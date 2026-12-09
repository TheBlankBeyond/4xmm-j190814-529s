"""Independent spatial/GTI selection from public mission pipeline FITS events.

Uses the native TT clock and an independent Astropy/builtin ephemeris correction
with the archive spacecraft orbit. This is not an official mission reprocessing.
"""
import argparse
import gzip
import json
from datetime import datetime, timedelta, timezone
from pathlib import Path

from astropy.coordinates import get_body_barycentric, solar_system_ephemeris
from astropy.io import fits
from astropy.time import Time
from astropy import units as u
from astropy.wcs import WCS
import numpy as np
from scipy.interpolate import CubicHermiteSpline

RA, DEC = 287.0589562, 7.0076513
r, d = np.radians((RA, DEC))
DIRECTION = np.array([np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)])
C_KMS = 299792.458


def union(intervals):
    out = []
    for lo, hi in sorted(intervals, key=lambda row: (row[0],row[1])):
        if hi <= lo:
            continue
        if out and lo <= out[-1][1]:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return np.array(out, dtype=float).reshape(-1, 2)


def contains(t, g):
    j = np.searchsorted(g[:, 0], t, side='right') - 1
    return (j >= 0) & (t <= g[np.maximum(j, 0), 1])


def intersect(a, b):
    i = j = 0
    out = []
    while i < len(a) and j < len(b):
        lo, hi = max(a[i, 0], b[j, 0]), min(a[i, 1], b[j, 1])
        if hi > lo:
            out.append([lo, hi])
        if a[i, 1] < b[j, 1]:
            i += 1
        else:
            j += 1
    return np.array(out, dtype=float).reshape(-1, 2)


def mjdref(h):
    return float(h.get("MJDREF", h.get("MJDREFI", 0) + h.get("MJDREFF", 0)))


def orbit_spline(raw, mission, obs, ref):
    if mission == "xmm":
        path = next(raw.glob(f"*_{obs}_*ROS.ASC.gz"))
        days, rows = [], []
        with gzip.open(path, 'rt') as f:
            for line in f:
                tag = line[:3].strip()
                if tag == '260':
                    days.append(float(line.split()[3]))
                if tag in {'300', '301', '302', '303', '304', '305'}:
                    rows.append([float(line[3+11*i:14+11*i]) for i in range(6)])
        origin = datetime(2000, 1, 1, tzinfo=timezone.utc)
        epoch = Time([origin + timedelta(days=x) for x in days], scale='utc').tt
        tr = (epoch - Time(ref, format='mjd', scale='tt')).sec
        vals = np.array(rows)
    else:
        path = raw / f"{'xa' if mission == 'xrism' else 'ae'}{obs}.orb.gz"
        with fits.open(path) as h:
            orb = h[-1]
            off = (mjdref(orb.header) - ref)*86400
            tr = np.array(orb.data['TIME'], dtype=float) + off
            vals = np.column_stack([orb.data[x] for x in ('X','Y','Z','VX','VY','VZ')])
    assert len(tr) == len(vals) and len(tr)>10
    keep = np.r_[True, np.diff(tr) > 0]
    tr, vals = tr[keep], vals[keep]
    return CubicHermiteSpline(tr, vals[:, :3], vals[:, 3:], extrapolate=False), path.name


def correction(t, ref, orbit):
    flat = np.asarray(t).ravel()
    grid = np.linspace(flat.min()-1, flat.max()+1, 1400)
    tt = Time(ref, grid/86400, format='mjd', scale='tt')
    with solar_system_ephemeris.set('builtin'):
        earth = get_body_barycentric('earth', tt).xyz.to_value(u.km).T
        sun = get_body_barycentric('sun', tt).xyz.to_value(u.km).T
    helio = earth - sun
    cos_elongation = (helio @ DIRECTION)/np.linalg.norm(helio, axis=1)
    shapiro = -9.8509819e-6*np.log(np.maximum(1+cos_elongation, 1e-8))
    relativity = ((tt.tdb.jd1-tt.tt.jd1)+(tt.tdb.jd2-tt.tt.jd2))*86400
    geo = np.interp(flat, grid, earth@DIRECTION/C_KMS + shapiro + relativity)
    sat = orbit(flat)@DIRECTION/C_KMS
    assert np.isfinite(sat).all(), (flat.min(), flat.max(), tuple(orbit.x[[0,-1]]))
    return (geo+sat).reshape(np.shape(t))


def wcs_xy(hdu):
    w = WCS(naxis=2)
    cols = [hdu.columns.names.index(k)+1 for k in ('X','Y')]
    for attr, prefix in [('crpix','TCRPX'),('crval','TCRVL'),('ctype','TCTYP'),('cdelt','TCDLT')]:
        setattr(w.wcs, attr, [hdu.header[f'{prefix}{c}'] for c in cols])
    center = w.all_world2pix([[RA, DEC]], 1)[0]
    return center, np.abs(w.wcs.cdelt)*3600


def reduce(path, raw, output):
    label = path.name
    mission = {'P':'xmm','x':'xrism','a':'suzaku'}[label[0]]
    with fits.open(path, memmap=True) as f:
        ev = f['EVENTS']
        h = ev.header
        dat = ev.data
        obs = str(h.get('OBS_ID', h.get('OBSID'))).strip()
        if mission == 'xmm':
            obs = label[1:11]
        ref = mjdref(h)
        tz = float(h.get('TIMEZERO',0))
        assert h['TIMESYS'].strip() == 'TT'
        center, scale = wcs_xy(ev)
        xcol, ycol = dat['X'], dat['Y']
        near = ((xcol-center[0])*scale[0])**2 + ((ycol-center[1])*scale[1])**2 < (240 if mission != 'suzaku' else 420)**2
        xy = np.column_stack([(xcol[near]-center[0])*scale[0],(ycol[near]-center[1])*scale[1]])
        # Mission event files are in sky rather than detector coordinates.
        t = np.asarray(dat['TIME'][near], float) + tz
        e_per_pi = dict(xmm=1.,xrism=6.,suzaku=3.65)[mission]
        e = np.asarray(dat['PI'][near], float)*e_per_pi/1000
        good = np.isfinite(t)&(e>=.3)&(e<12)
        good_primary = good.copy()
        pn = 'PNS' in label
        ccd = None
        flare_windows = []
        if mission == 'xmm':
            flag,pattern = dat['FLAG'],dat['PATTERN']
            # Strict clean-event cut chosen independently for all cameras.
            good &= (flag[near]==0)&(pattern[near] <= (4 if pn else 12))
            good_primary = good.copy()
            all_t = dat['TIME'] + tz
            high = (pattern==0)&(dat['PI']>=10000)&(dat['PI']<12000)
            edges = np.arange(np.floor(all_t.min()/100)*100, np.ceil(all_t.max()/100)*100+100, 100)
            count = np.histogram(all_t[high], edges)[0]
            threshold = max(40 if pn else 35, np.quantile(count,.5)+5*1.4826*np.median(abs(count-np.median(count))))
            usable = count <= threshold
            flare_windows = union(np.column_stack([edges[:-1][usable],edges[1:][usable]]))
            ccd_near = dat['CCDNR'][near]
            ccd = int(np.bincount(ccd_near[good&(np.linalg.norm(xy,axis=1)<22)]).argmax())
            gti_hdu = f[f'STDGTI{ccd:02d}']
            good &= ccd_near == ccd
            good_primary = good.copy()
            det = np.column_stack([dat[k][near] for k in ('DETX','DETY')])
        else:
            gti_hdu = f['GTI']
            det = np.column_stack([dat[k][near] for k in ('DETX','DETY')])
            if mission == 'xrism':
                ccd_near = dat['CCD_ID'][near]
                ccd = int(np.bincount(ccd_near[good&(np.linalg.norm(xy,axis=1)<30)]).argmax())
                good &= ccd_near == ccd
                good_primary = good.copy()
        gti = gti_hdu.data
        gz = float(gti_hdu.header.get('TIMEZERO',tz))
        g = union(np.column_stack([gti['START']+gz,gti['STOP']+gz]))
        good &= contains(t,g)
        good_primary &= good
        if mission == 'xmm':
            gs = intersect(g,flare_windows)
            good_primary &= contains(t,gs)
        else:
            gs = g
        assert good_primary.sum()>0
        t=t[good]
        ephem, orbname = orbit_spline(raw, mission, obs, ref)
        dt = correction(t,ref,ephem)
        g_tdb = g+correction(g,ref,ephem)
        gs_tdb = gs+correction(gs,ref,ephem)
        primary = good_primary[good]
        np.savez_compressed(output/(label+'.npz'),time_tt=t,time_tdb=t+dt,energy=e[good],xy=xy[good],
                            det=det[good],good_primary=primary,gti_tt=g,gti_tdb=g_tdb,gti_screen_tdb=gs_tdb,
                            mjdref=ref,mission=mission,obs=obs)
        return dict(mission=mission,obsid=obs,raw_name=label,ccd=ccd,center=center.tolist(),sky_scale_arcsec=scale.tolist(),
                    mjdref_tt=ref,timezero=tz,timesys=h['TIMESYS'],timeref=h.get('TIMEREF'),n_full=len(dat),n_inner=int(good.sum()),
                    n_primary=int(primary.sum()),counts_r20=int(np.sum(primary&(np.linalg.norm(xy[good],axis=1)<20))),
                    gti_intervals=len(g),raw_gti_s=float(np.diff(g,axis=1).sum()),screened_gti_s=float(np.diff(gs,axis=1).sum()),
                    clock_frame=h.get('TIMEDEL',h.get('FRMTIME')),orbit=orbname,correction_minmax_s=[float(dt.min()),float(dt.max())],
                    radec_system=h.get('RADESYS',h.get('RADECSYS')),calibration=h.get('CALDBVER'),processing=h.get('PROCVER'))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('unpacked',type=Path);p.add_argument('raw',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    a.output.mkdir(parents=True,exist_ok=True)
    reports=[]
    for path in sorted(a.unpacked.glob('*.fits')):
        try:
            d=reduce(path,a.raw,a.output)
        except Exception as e:
            (a.output/(path.name+'.failed.txt')).write_text(repr(e)+'\n')
            raise
        reports.append(d)
        print(json.dumps(d),flush=True)
        (a.output/'archive_reduction.json').write_text(json.dumps(reports,indent=2)+'\n')


if __name__ == '__main__':
    main()
