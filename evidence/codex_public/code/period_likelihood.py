"""Conditional event phase likelihood with exact GTI normalization.

Accounts for individual per-group exposures, with one Fourier shape per
mission epoch. Intervals are likelihood-profile intervals under this model.
They do not include prescription, background or trial systematics.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize, minimize_scalar, brentq
from timing_checks import read_groups, RADII


def design(t, f, nh):
    z=np.exp(2j*np.pi*f*t[:,None]*np.arange(1,nh+1)[None,:])
    return np.column_stack((z.real,z.imag))


def integral(g, f, nh):
    a,b=g.T
    offset=(a+b)/2
    dt=b-a
    fks=f*np.arange(1,nh+1)
    z=np.sum(dt[:,None]*np.sinc(dt[:,None]*fks[None,:])*
             np.exp(2j*np.pi*offset[:,None]*fks[None,:]),axis=0)/dt.sum()
    return np.r_[z.real,z.imag]


def log_likelihood(period, all_data, nh):
    f=1/period
    d=[(design(t,f,nh), integral(g,f,nh)) for t,g in all_data]
    full=np.concatenate([v[0] for v in d],axis=0)
    M=np.stack([v[1] for v in d])
    N=np.array([len(v[0]) for v in d])
    # A conservative amplitude bound keeps the intensity positive at all phases.
    def loss(c):
        a=np.maximum(1+full@c,1e-8)
        b=np.maximum(1+M@c,1e-8)
        return float(N@np.log(b)-np.log(a).sum()), M.T@(N/b)-full.T@(1/a)
    def envelope(c):
        return .96-np.sqrt(c[:nh]**2+c[nh:]**2+1e-16).sum()
    opts=minimize(loss,np.zeros(nh*2),jac=True,method='SLSQP',
                  constraints=[{'type':'ineq','fun':envelope}],bounds=[(-.85,.85)]*(2*nh),
                  options={'maxiter':90,'ftol':1e-9})
    return -opts.fun,opts.x,opts.success


def locate(g, center, nh):
    lo,hi=center-.22,center+.22
    grid=np.linspace(lo,hi,25)
    vals=np.array([log_likelihood(p,g,nh)[0] for p in grid])
    k=vals.argmax()
    # Select the local maximum indicated by the grid, preserving ambiguity.
    m=minimize_scalar(lambda p:-log_likelihood(p,g,nh)[0],
                      bounds=(grid[max(0,k-1)],grid[min(len(grid)-1,k+1)]),
                      method='bounded',options={'xatol':1e-7})
    best=m.x; maxlog,terms,converged=log_likelihood(best,g,nh)
    def endpoint(sign):
        step=.005
        while step<=1.2:
            end=best+sign*step
            if log_likelihood(end,g,nh)[0]<=maxlog-.5:
                return float(brentq(lambda p:log_likelihood(p,g,nh)[0]-maxlog+.5,*sorted((best,end))))
            step*=1.45
        return None
    return {'period_s':float(best),'interval_profile_delta2logL_1_s':[endpoint(-1),endpoint(1)],
            'fit_logL_relative_flat':float(maxlog),'coef':terms.tolist(),'converged':bool(converged),
            'model_bounds_saturated':bool(np.hypot(terms[:nh],terms[nh:]).sum()>.9599),
            'grid_period_s':grid.tolist(),'grid_logL_relative_flat':vals.tolist()}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('reduced',type=Path);ap.add_argument('timing',type=Path);ap.add_argument('out',type=Path)
    a=ap.parse_args()
    timing=json.loads(a.timing.read_text())
    out={}
    for mission in ('xmm','suzaku','xrism'):
        pieces=read_groups(list(a.reduced.glob('*.npz')),mission)
        ref=min(d['time_tdb'].min() for d in pieces.values())
        rs=RADII[mission][1]
        data=[]
        for d in pieces.values():
            m=d['good_primary']&(d['energy']>=.5)&(d['energy']<10)&(d['radius']<rs)
            data.append((d['time_tdb'][m]-ref,d['gti_screen_tdb']-ref))
        center=timing[mission]['period_common_fourier']['period']
        out[mission]={str(n):locate(data,center,n) for n in (2,3)}
        out[mission]['logL_at_common_529p17_order2']=float(log_likelihood(529.17,data,2)[0])
        out[mission]['aperture_and_band_order2']={}
        for radius,lo,hi in [(RADII[mission][0],.5,10),(RADII[mission][2],.5,10),(rs,2,10),(rs,4.5,10)]:
            alt=[]
            for d in pieces.values():
                m=d['good_primary']&(d['energy']>=lo)&(d['energy']<hi)&(d['radius']<radius)
                alt.append((d['time_tdb'][m]-ref,d['gti_screen_tdb']-ref))
            out[mission]['aperture_and_band_order2'][f'{radius}:{lo}-{hi}']=locate(alt,center,2)
        a.out.write_text(json.dumps(out,indent=2)+'\n')
        print(mission,[(k,v['period_s'],v['interval_profile_delta2logL_1_s']) for k,v in out[mission].items() if k in ('2','3')],flush=True)


if __name__=='__main__':
    main()
