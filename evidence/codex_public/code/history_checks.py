"""Independently score retained historical photon tables, preserving their selection."""
import argparse
import gzip
import json
from pathlib import Path
import numpy as np
from timing_checks import P0, zscan, pack_peak, phasor


def check(t,b):
    lo=min(t)
    t=t-lo;b=b-lo
    span=np.ptp(t)
    f=np.linspace(1/532,1/526,int(np.ceil((1/526-1/532)*span*16))+1)
    f0=np.array([1/P0])
    return {'source':len(t),'ring':len(b),'span_s':span,'primary':pack_peak(f,zscan(t,f).sum(axis=0)),
            'z2_each_at_529p17':zscan(t,f0,3)[:,0].tolist(),
            'ring_z2_each_at_529p17':zscan(b,f0,3)[:,0].tolist()}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('old',type=Path);p.add_argument('out',type=Path)
    a=p.parse_args()
    r={'source_kind':'retained historical extracts; no raw-file re-selection in this check','epochs':{}}
    for obs in ('0085200301','0085200401','0085200501'):
        ans={}
        for screen in ('screened','unscreened'):
            with np.load(a.old/f'xmm/photons_{obs}_{screen}.npz',allow_pickle=False) as z:
                src=(~z['bg'])&(z['pi']>=500)&(z['pi']<10000)
                bg=z['bg']&(z['pi']>=500)&(z['pi']<10000)
                ans[screen]=check(z['t_bary'][src],z['t_bary'][bg])
        r['epochs'][obs]=ans
    for obs in ('505008010','508001010'):
        with gzip.open(next((a.old/'suzaku').glob(f'photons_{obs}_*.csv.gz')),'rt') as f:
            next(f)
            names=f.readline().strip().split(',')
            c=dict(zip(names,np.loadtxt(f,delimiter=',').T))
        e=c['pi']*.00365; use=np.isin(c['xis'],[0,3])&(e>=.5)&(e<10)
        src=use&(c['r']<90);bg=use&(c['r']>=150)&(c['r']<270)
        r['epochs'][obs]=check(c['time_tdb'][src],c['time_tdb'][bg])
    # Size of the clock ambiguity is period error times baseline / period squared.
    r['approx_phase_cycle_error_21_years_at_sigma_0p012_s']=21*365.25*86400*.012/P0**2
    a.out.write_text(json.dumps(r,indent=2)+'\n')


if __name__=='__main__':
    main()
