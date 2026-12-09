"""Additional targeted tests preserving measured timing structure and timing provenance."""
import argparse
import gzip
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize_scalar
from timing_checks import read_groups, P0, RADII, phasor, zscan


def clock_compare(old, new, mission):
    # Match mission TT and sky/energy to retained previous official products.
    result={}
    for key,d in new.items():
        if mission=='xrism':
            p=next(old.glob(f'xrism/photons_{key}_*.csv.gz'))
        else:
            p=next(old.glob('suzaku/photons_508001010_*.csv.gz'))
        with gzip.open(p,'rt') as f:
            next(f)
            names=f.readline().strip().split(',')
            data=np.loadtxt(f,delimiter=',')
        z=dict(zip(names,data.T))
        if mission=='suzaku':
            keep=z['xis']==int(key)
            z={k:v[keep] for k,v in z.items()}
        ix=np.argsort(d['time_tt'])
        tt=d['time_tt'][ix]
        near=np.searchsorted(tt,z['time_tt']-.00006)
        delta=[]
        for i,l in enumerate(near):
            r=np.searchsorted(tt,z['time_tt'][i]+.00006,side='right')
            j=ix[l:r]
            if len(j)==0:continue
            pi=z['pi'][i]
            e=pi*(6 if mission=='xrism' else 3.65)/1000
            j=j[abs(d['energy'][j]-e)<1e-7]
            if not len(j):continue
            if mission=='xrism':
                j=j[(d['det'][j,0]==z['detx'][i])&(d['det'][j,1]==z['dety'][i])]
            if not len(j):continue
            delta.append((d['time_tdb'][j[0]]-d['time_tt'][j[0]])-(z['time_tdb'][i]-z['time_tt'][i]))
        a=np.array(delta)
        result[key]={'matched_entries':len(a),'retained_previous_entries':len(data) if mission=='xrism' else len(z['pi']),
                     'delta_new_minus_previous_correction_s_p01_p50_p99':np.quantile(a,[.01,.5,.99]).tolist() if len(a) else [],
                     'standard_deviation_s':float(a.std()) if len(a) else None}
    return result


def decide(data, mission, n, rng):
    r=RADII[mission]
    dfs=np.linspace(1/529.99,1/528.49,41)
    source_score=np.zeros(len(dfs)); contrast=np.zeros(len(dfs))
    simulation=np.zeros((n,len(dfs)))
    energy=np.zeros((1500,2,2),complex)
    raw_energy=np.zeros((2,2),complex)
    raw_counts=np.zeros((2,2))
    weights={}
    ref=min(d['time_tdb'].min() for d in data.values())
    for name,d in data.items():
        sel=d['good_primary']&(d['energy']>=.5)&(d['energy']<10)
        r1=(d['radius']<r[1])
        r2=(d['radius']>=r[3])&(d['radius']<r[4])
        m=sel&(r1|r2)
        t=d['time_tdb'][m]-ref
        label=r1[m]
        bins=np.floor(t/(8*P0)).astype(int)
        ph=np.exp(2j*np.pi*t[:,None]*dfs[None,:])
        p=np.hstack([ph,ph**2])
        sim_vec=np.zeros((n,p.shape[1]),complex)
        res=np.zeros(p.shape[1],complex)
        var=0.
        for b in np.unique(bins):
            v=p[bins==b]
            l=label[bins==b]
            cnt=l.sum();f=cnt/len(l)
            if cnt in [0,len(l)]:continue
            v=v-v.mean(axis=0)
            res+=v[l].sum(axis=0)
            var+=cnt*(1-f)
            # Label counts fixed per observed time block. Cadences and common
            # flux fluctuations in the pooled process are unchanged.
            for j in range(0,n,64):
                end=min(j+64,n)
                picks=np.argpartition(rng.random((end-j,len(l))),cnt-1,axis=1)[:,:cnt]
                sim_vec[j:end]+=v[picks].sum(axis=1)
        fs=len(dfs)
        combine=lambda z: 2*(abs(z[...,:fs])**2+abs(z[...,fs:])**2)/var
        contrast+=combine(res)
        simulation+=combine(sim_vec)
        source_score+=zscan(t[label],dfs).sum(axis=0)
        alpha=r[1]**2/(r[4]**2-r[3]**2)
        tt=d['time_tdb']-ref
        idx=np.floor(tt/(8*P0)).astype(int)
        unique=np.unique(idx[sel&(r1|r2)])
        blockvec=np.zeros((len(unique),2,2),complex)
        blockcount=np.zeros((len(unique),2))
        for j,i in enumerate(unique):
            for k,(lo,hi) in enumerate(((2,4.5),(4.5,10))):
                z=sel&(idx==i)&(d['energy']>=lo)&(d['energy']<hi)
                blockcount[j,k]=(z&r1).sum()-alpha*(z&r2).sum()
                for h in (1,2):
                    blockvec[j,k,h-1]=phasor(tt[z&r1],[1/P0],h)[0]-alpha*phasor(tt[z&r2],[1/P0],h)[0]
        ii=rng.integers(0,len(unique),size=(1500,len(unique)))
        raw_energy+=blockvec.sum(axis=0)
        raw_counts[:,0]+=blockcount.sum(axis=0)
        # Store detector/exposure block aggregates. For the common-epoch
        # relative phases times use the same mission timestamp zero.
        weights[name]=(blockvec[ii].sum(axis=1),blockcount[ii].sum(axis=1))
    n_ge=int((simulation.max(axis=1)>=contrast.max()).sum())
    energy=sum(v[0] for v in weights.values())
    net=sum(v[1] for v in weights.values())
    amplitude=2*abs(energy)/np.maximum(net[:,:,None],1)
    obs_amp=2*abs(raw_energy)/np.maximum(raw_counts[:,0,None],1)
    return {'label_permutation':{'draws':n,'exceedances':n_ge,'rank_p':(n_ge+1)/(n+1),'peak':float(contrast.max()),
                                 'peak_period_s':float(1/dfs[np.argmax(contrast)]),'max_null':float(simulation.max()),
                                 'block_s':8*P0},
            'energy_amplitudes':{'bands_keV':[[2,4.5],[4.5,10]],'harmonics':[1,2],'amp_per_band':obs_amp.tolist(),
                                 'net_count_geometric':raw_counts[:,0].tolist(),
                                 'bootstrap_amp_p16_p84':np.quantile(amplitude,[.16,.84],axis=0).tolist(),
                                 'bootstrap_soft_minus_hard_p16_p50_p84':np.quantile(amplitude[:,0]-amplitude[:,1],[.16,.5,.84],axis=0).tolist()}}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reduced',type=Path);p.add_argument('old',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--draws',type=int,default=1200)
    a=p.parse_args()
    rng=np.random.default_rng(102905)
    result={}
    files=list(a.reduced.glob('*.npz'))
    for mission in ('xmm','suzaku','xrism'):
        data=read_groups(files,mission)
        result[mission]=decide(data,mission,a.draws,rng)
        if mission in ('xrism','suzaku'):result[mission]['clock_comparison']=clock_compare(a.old,data,mission)
        a.output.write_text(json.dumps(result,indent=2)+'\n')
        print(mission,result[mission]['label_permutation'],flush=True)


if __name__=='__main__':
    main()
