"""Independent Fourier, epoch-folding, and window-matched timing checks.

Targets the already selected frequency. Outputs do not give a blind-survey FAP.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from reduce_archive import union

P0 = 529.17
RADII = {"xmm": (14, 22, 32, 55, 105), "xrism": (40, 60, 90, 100, 150),
         "suzaku": (60, 90, 120, 150, 270)}


def read_groups(files, mission):
    groups={}
    for path in sorted(files):
        with np.load(path,allow_pickle=False) as z:
            if str(z["mission"])!=mission: continue
            label=(path.name[11:13] if mission=='xmm' else
                   path.name.split('xi')[1][0] if mission=='suzaku' else str(z['obs']))
            groups.setdefault(label,[]).append({k:z[k] for k in z.files})
    out={}
    for label, rows in groups.items():
        keys=('time_tt','time_tdb','energy','xy','det','good_primary')
        data={k:np.concatenate([z[k] for z in rows]) for k in keys}
        for k in ('gti_tdb','gti_tt','gti_screen_tdb'):
            data[k]=union(np.concatenate([z[k] for z in rows]))
        data['radius']=np.linalg.norm(data['xy'],axis=1)
        out[label]=data
    return out


def phasor(t,f,k=1):
    return np.exp((2j*np.pi*k)*(t[:,None]*np.asarray(f)[None,:])).sum(axis=0)


def zscan(t, fs, harmonics=2):
    totals=[]
    for k in range(1,harmonics+1):
        vals=np.concatenate([phasor(t, fr,k) for fr in np.array_split(fs,max(1,int(np.ceil(len(fs)/48))))])
        totals.append(2*abs(vals)**2/len(t))
    return np.stack(totals)


def phase_exposure(g,f,n=12,shift=0):
    a,b=(g*f-shift).T
    # Analytic fractional-bin overlap for every GTI.
    def primitive(x,j):
        return np.floor(x)/n + np.clip(x%1-j/n,0,1/n)
    return np.array([(primitive(b,j)-primitive(a,j)).sum()/f for j in range(n)])


def folded(t,g,f,n=12,shift=0):
    c=np.bincount(np.floor(((t*f-shift)%1)*n).astype(int),minlength=n)
    e=phase_exposure(g,f,n,shift)
    expect=c.sum()*e/e.sum()
    good=(expect>0)&(c>0)
    score=2*np.sum(c[good]*np.log(c[good]/expect[good]))
    return c,e,float(score)


def blocks(t,g,duration):
    """Exposure intervals, conditioning on local observed count in each block."""
    lo=np.floor(t.min()/duration)*duration
    bins=np.floor((t-lo)/duration).astype(int)
    out=[]
    for k,count in zip(*np.unique(bins,return_counts=True)):
        a,b=lo+k*duration,lo+(k+1)*duration
        x=np.maximum(g[:,0],a)
        y=np.minimum(g[:,1],b)
        ok=y>x
        assert ok.any()
        lengths=y[ok]-x[ok]
        out.append((int(count),x[ok],np.r_[0.,np.cumsum(lengths)]))
    return out


def simulate(null,n,fs,rng):
    stats=[]
    # Use batches of ten to avoid storing arrays proportional to all realizations.
    for chunk in range(0,n,10):
        batch=min(10,n-chunk)
        ts=[]
        for count,start,cum in null:
            uniform=rng.random((batch,count))*cum[-1]
            ix=np.searchsorted(cum,uniform,side='right')-1
            ts.append(start[ix]+uniform-cum[ix])
        t=np.concatenate(ts,axis=1)
        q=2*np.pi*t[:,:,None]*fs[None,None,:]
        stats.append(2*(abs(np.exp(1j*q).sum(axis=1))**2+
                        abs(np.exp(2j*q).sum(axis=1))**2)/t.shape[1])
    return np.concatenate(stats)


def pack_peak(f,s):
    k=np.argmax(s)
    return dict(period=float(1/f[k]),stat=float(s[k]))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reduced',type=Path);p.add_argument('output',type=Path)
    p.add_argument('--draws',type=int,default=1500)
    a=p.parse_args()
    by_mission={}
    npzfiles=list(a.reduced.glob('*.npz'))
    rng=np.random.default_rng(501721)
    for mission in ('xmm','suzaku','xrism'):
        groups=read_groups(npzfiles,mission)
        ref=min(d['time_tdb'].min() for d in groups.values())
        for data in groups.values():
            for k in ('time_tdb','gti_tdb','gti_screen_tdb'):
                data[k]-=ref
        alltime=np.concatenate([d['time_tdb'] for d in groups.values()])
        span=np.ptp(alltime)
        f0=1/P0
        # A fixed candidate window with coherent frequency step 1/(8 span).
        fs=np.linspace(1/529.99,1/528.49,int(np.ceil((1/528.49-1/529.99)*span*8))+1)
        fn=np.linspace(fs.min(),fs.max(),41)
        sgrid=np.zeros((2,len(fs)))
        sbg=np.zeros_like(sgrid)
        source=[]
        tt=[]
        zoom={}
        ag={}
        radius=RADII[mission][1]
        for name,d in groups.items():
            good=d['good_primary']&(d['energy']>=.5)&(d['energy']<=10.)
            sel=good&(d['radius']<radius); ring=good&(d['radius']>=RADII[mission][3])&(d['radius']<RADII[mission][4])
            source.append(d['time_tdb'][sel])
            tt.append(d['time_tt'][sel])
            g=d['gti_screen_tdb']
            sig=zscan(source[-1],fs)
            ring_stat=zscan(d['time_tdb'][ring],fs)
            sgrid+=sig;sbg+=ring_stat
            fold_grid=np.array([sum(folded(source[-1],g,f,12,z)[2] for z in (0,1/24))/2 for f in fs])
            c,b,ph=folded(source[-1],g,f0,16)
            cb,eb,_=folded(d['time_tdb'][ring],g,f0,16)
            comp={}
            for en in [(.5,2),(2,4.5),(4.5,10)]:
                e=(d['energy']>=en[0])&(d['energy']<en[1])
                ts=d['time_tdb'][sel&e];bg=d['time_tdb'][ring&e]
                n=len(ts); nb=len(bg)*radius**2/(RADII[mission][4]**2-RADII[mission][3]**2)
                v=np.array([phasor(ts,[f0],k)[0] for k in (1,2,3)])
                comp[str(en)]={'counts':n,'net_geometric_bg':n-nb,'phasor_real':v.real.tolist(),'phasor_imag':v.imag.tolist(),
                              'amplitude_unsubtracted':(2*abs(v)/n).tolist() if n else []}
            alt={}
            for rad in RADII[mission][:3]:
                for lo,hi in ((.5,10),(2,4.5),(4.5,10)):
                    m=d['good_primary']&(d['radius']<rad)&(d['energy']>=lo)&(d['energy']<hi)
                    if m.sum()<5:continue
                    alt[f'{rad}:{lo}-{hi}']={'count':int(m.sum()),**pack_peak(fs,zscan(d['time_tdb'][m],fs).sum(axis=0))}
            no_screen=(d['radius']<radius)&(d['energy']>=.5)&(d['energy']<10.)
            zoom[name]={'N':int(sel.sum()),'N_background':int(ring.sum()),'periods_z2':pack_peak(fs,sig.sum(axis=0)),
                        'periods_folding':pack_peak(fs,fold_grid),'z_background_at_p0':float(zscan(d['time_tdb'][ring],np.array([f0])).sum()),
                        'fold_counts':c.tolist(),'fold_exposure_s':b.tolist(),'fold_background_counts':cb.tolist(),'fold_background_exposure':eb.tolist(),
                        'harmonic_energy':comp,'apertures':alt,'unscreened':pack_peak(fs,zscan(d['time_tdb'][no_screen],fs).sum(axis=0))}
            ag[name]=(sig,fold_grid)
        joined=np.concatenate(source)
        tt_join=np.concatenate(tt)
        tt_join-=tt_join.min()
        coher=zscan(joined,fs,3)
        joint_fold=np.sum([v[1] for v in ag.values()],axis=0)
        # Compare orbital and short period aliases at subharmonic and higher harmonics.
        harmonics={}
        for k in (1,2,3,.5,1/3):
            f=np.linspace(f0*k-1.5/span,f0*k+1.5/span,81)
            harmonics[str(k)]=pack_peak(f,zscan(joined,f,1)[0])
        local={}
        for dur in (4*P0,16*P0):
            ident=sum((zscan(t,fn).sum(axis=0) for t in source),start=np.zeros(len(fn)))
            null=np.zeros((a.draws,len(fn)))
            for data,t in zip(groups.values(),source):
                null+=simulate(blocks(t,data['gti_screen_tdb'],dur),a.draws,fn,rng)
            ns=null.max(axis=1); h=int((ns>=ident.max()).sum())
            local[str(round(dur))]={'observed':pack_peak(fn,ident),'n':a.draws,'ge':h,
                                     'rank_p':(h+1)/(a.draws+1),'max_null':float(ns.max()),
                                     'null_q95':float(np.quantile(ns,.95))}
        # Fixed contiguous control frequencies; overlaps and common noise
        # mean these ranks are diagnostics rather than independent trials.
        freqs = np.arange(1/1620,1/145,1/(span*1.35))
        blind=sum((zscan(t,freqs).sum(axis=0) for t in source),start=np.zeros(len(freqs)))
        top=np.argsort(blind)[-16:][::-1]
        per=1/freqs
        orbital={'xmm':np.nan,'suzaku':5760.,'xrism':5749.2}[mission]
        orbit_mask=np.zeros(len(per),dtype=bool)
        if np.isfinite(orbital):
            for h in range(1,80):
                orbit_mask|=np.abs(freqs-h/orbital)<2/span
                orbit_mask|=np.abs(2*freqs-h/orbital)<2/span
        best=pack_peak(fs,coher[:2].sum(axis=0))
        h=fs[np.argmax(coher[:2].sum(axis=0))]
        dperiod=fs[np.argmax(coher[:2].sum(axis=0))]
        left=np.flatnonzero((coher[:2].sum(axis=0)<best['stat']-1)&(fs<dperiod))
        right=np.flatnonzero((coher[:2].sum(axis=0)<best['stat']-1)&(fs>dperiod))
        by_mission[mission]={'source_radius_arcsec':radius,'ref_native_mission_sec':ref,'span_s':span,
            'groups':zoom,'period_common_fourier':best,'period_fold_deviance':pack_peak(fs,joint_fold),
            'period_group_sum_fourier':pack_peak(fs,sgrid.sum(axis=0)),
            'harmonic_checks':harmonics,'coherent_z2_contributions_at_best':coher[:,np.argmax(coher[:2].sum(axis=0))].tolist(),
            'uncorrected_TT_best':pack_peak(np.linspace(1/530.2,1/528.2,151),zscan(tt_join,np.linspace(1/530.2,1/528.2,151)).sum(axis=0)),
            'coarse_profile_delta_z1_interval_s':[float(1/fs[right[0]]),float(1/fs[left[-1]])] if len(left) and len(right) else None,
            'phase_of_k2_at_ref_cycles':float(np.angle(phasor(joined,[h],2)[0])/(2*np.pi)%1),
            'local_GTI_count_conditioned':local,
            'wide_diagnostic':{'period_range_s':[145,1620],'frequency_count':len(freqs),'excluded_orbit_bin_count':int(orbit_mask.sum()),
             'top_peaks':[[float(per[i]),float(blind[i]),bool(orbit_mask[i])] for i in top]},
             'scan':{'period_s':(1/fs).tolist(),'coherent_z2':coher[:2].sum(axis=0).tolist(),'group_sum_z2':sgrid.sum(axis=0).tolist(),
                     'background_sum_z2':sbg.sum(axis=0).tolist(),'fold_deviance':joint_fold.tolist()}}
        a.output.write_text(json.dumps(by_mission,indent=2)+'\n')
        print(mission,best,[(k,v['ge']) for k,v in local.items()],flush=True)


if __name__=='__main__':
    main()
