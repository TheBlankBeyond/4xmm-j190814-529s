"""Independent EPIC count-space line test from archived paired PHA spectra.

Uses calibrated PI channels, source/background BACKSCAL and exposure ratios.
The Gaussian kernels are approximate redistribution widths, not OGIP RMFs.
Consequently this is a line-excess check rather than a flux/EW measurement.
"""
import argparse
import json
from pathlib import Path
from astropy.io import fits
import numpy as np
from scipy.optimize import minimize
from scipy.special import ndtr, xlogy

CENTERS=np.array([6.40,6.70,6.97])


def read_pair(s):
    b=Path(str(s).replace('SRSPEC','BGSPEC'))
    with fits.open(s) as h,fits.open(b) as k:
        a,z=h['SPECTRUM'],k['SPECTRUM']
        assert np.array_equal(a.data['CHANNEL'],z.data['CHANNEL'])
        assert a.header['SPECDELT']==z.header['SPECDELT']==5
        c=(a.header['SPECVAL']+(a.data['CHANNEL']-a.header['SPECPIX'])*a.header['SPECDELT'])/1000
        alpha=(a.header['BACKSCAL']*a.header['EXPOSURE'])/(z.header['BACKSCAL']*z.header['EXPOSURE'])
        edges=np.arange(5.4,7.651,.05)
        valid=(a.data['QUALITY']==0)
        if 'QUALITY' in z.columns.names: valid &= z.data['QUALITY']==0
        hist=lambda v:np.histogram(c[valid],edges,weights=v[valid])[0].astype(float)
        return (hist(a.data['COUNTS']),hist(z.data['COUNTS']),float(alpha),edges,a.header['INSTRUME'],a.header['RESPFILE'])


def beta_hat(s,y,z,a):
    # Joint on/off Poisson profile in the mean background counts of off region.
    if a <= 0: raise ValueError("Positive aperture-exposure scale is required")
    h=(1+a)*s-a*(y+z)
    return (-h+np.sqrt(h*h+4*a*(1+a)*s*z))/(2*a*(1+a))


def evaluate(y,z,a,edges,sigma,enabled,start=None):
    mid=(edges[1:]+edges[:-1])/2-6.5
    design=np.column_stack([np.ones(len(mid)),mid,mid**2])
    kernels=ndtr((edges[1:,None]-CENTERS)/sigma)-ndtr((edges[:-1,None]-CENTERS)/sigma)
    mat=kernels[:,enabled]
    if start is None: start=np.array([np.log(max(np.median(y-a*z),.5)),0,0])
    init=np.r_[start[:3],np.full(len(enabled),3.)]
    def obj(p):
        c=np.exp(design@p[:3]); s=c+mat@p[3:]
        b=beta_hat(s,y,z,a)
        mu=s+a*b
        return np.sum(mu+b-xlogy(y,mu)-xlogy(z,b))
    fit=minimize(obj,init,method='L-BFGS-B',bounds=[(-5,9),(-4,4),(-1.1,1.1)]+[(0,600)]*len(enabled))
    continuum=np.exp(design@fit.x[:3])
    prediction=continuum+mat@fit.x[3:]
    return fit.fun,fit.x,continuum,prediction,fit.success


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('raw',type=Path);p.add_argument('output',type=Path);p.add_argument('--draws',type=int,default=350)
    args=p.parse_args()
    rng=np.random.default_rng(771643)
    spectra=[read_pair(x) for x in sorted(args.raw.glob('*SRSPEC0014.FTZ'))]
    assert len(spectra)==3
    result={'camera':{},'sensitivity':{},'fit_band_keV':[5.4,7.65],
            'note':'Cameras share sky/systematic backgrounds; conditional Poisson simulations do not calibrate response errors.'}
    for width in (.052,.068,.085):
        dstat=0
        for y,b,a,e,cam,rmf in spectra:
            u=evaluate(y,b,a,e,width,[])
            v=evaluate(y,b,a,e,width,[0,1,2],u[1])
            dstat+=2*(u[0]-v[0])
            if width!=.068:continue
            per_line=[]
            for j in range(3):
                r=evaluate(y,b,a,e,width,[k for k in range(3) if k!=j],v[1])
                per_line.append(2*(r[0]-v[0]))
            result['camera'][cam]={'source':y.tolist(),'comparison':b.tolist(),'alpha':a,'energy_edges_kev':e.tolist(),
                'best_continuum_counts':u[2].tolist(),'with_iron_counts':v[3].tolist(),'line_counts':v[1][3:].tolist(),
                'delta_stat_all':float(2*(u[0]-v[0])),'delta_stat_drop_each':per_line,'rmf_not_used':rmf,
                'fit_success':[bool(u[-1]),bool(v[-1])]}
        result['sensitivity'][str(width)]=float(dstat)
    null=[]
    bootstrap=[]
    for y,b,a,e,cam,rmf in spectra:
        u=evaluate(y,b,a,e,.068,[])
        bb=beta_hat(u[2],y,b,a)
        bootstrap.append((u[2]+a*bb,bb,a,e))
    for i in range(args.draws):
        stat=0
        for sm,bm,a,e in bootstrap:
            y,z=rng.poisson(sm),rng.poisson(bm)
            u=evaluate(y,z,a,e,.068,[])
            v=evaluate(y,z,a,e,.068,[0,1,2],u[1])
            stat+=2*(u[0]-v[0])
        null.append(stat)
    obs=result['sensitivity']['0.068']
    n_ge=int(np.sum(np.array(null)>=obs))
    result['poisson_bootstrap']={'n_draws':len(null),'observed':obs,'n_ge':n_ge,
                                'rank_p':(1+n_ge)/(1+len(null)),'null':null}
    args.output.write_text(json.dumps(result,indent=2)+'\n')


if __name__=='__main__':
    main()
