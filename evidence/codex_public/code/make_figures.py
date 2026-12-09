"""Render the observational timing, localization and count-spectrum figures."""
import argparse
import json
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

NAMES={'xmm':'XMM-Newton EPIC (2018)','suzaku':'Suzaku XIS0/3 (2013)','xrism':'XRISM Xtend (2024)'}


def load(d, title):
    return json.loads((d/(title+'.json')).read_text())


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('evidence',type=Path);p.add_argument('figures',type=Path)
    a=p.parse_args()
    plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,
                         'axes.labelsize':10,'axes.titlesize':11,'legend.fontsize':8})
    z=load(a.evidence,'timing')
    maps=load(a.evidence,'pulse_maps')
    spec=load(a.evidence,'iron_line_check')
    fig, ax=plt.subplots(3,2,figsize=(9.6,8.3),layout='constrained')
    for i, (m,name) in enumerate(NAMES.items()):
        q=z[m]['scan']
        a1,a2=ax[i]
        a1.plot(q['period_s'],q['group_sum_z2'],c='#143f6b',lw=1.6,label='Source')
        a1.plot(q['period_s'],q['background_sum_z2'],c='#9d582e',lw=1.05,ls='--',label='Background ring')
        a1.axvline(529.17,c='.35',lw=.7,ls=':')
        a1.set(ylabel=r'Summed $Z^2_2$',title=name)
        if i==0:a1.legend(frameon=False,loc='upper left')
        groups=z[m]['groups'].values()
        n=np.sum([np.array(y['fold_counts']) for y in groups],axis=0)
        w=np.sum([np.array(y['fold_exposure_s'])*sum(y['fold_counts'])/sum(y['fold_exposure_s']) for y in groups],axis=0)
        b=np.sum([np.array(y['fold_background_counts']) for y in groups],axis=0)
        wb=np.sum([np.array(y['fold_background_exposure'])*sum(y['fold_background_counts'])/sum(y['fold_background_exposure']) for y in groups],axis=0)
        t=(np.arange(len(w))+.5)/len(w)
        a2.errorbar(t,n/w,np.sqrt(n)/w,fmt='o-',ms=3.3,color='#143f6b',lw=1,label='Source')
        a2.step(t,b/wb,where='mid',color='#9d582e',ls='--',lw=.9,label='Background ring')
        a2.axhline(1,color='.6',lw=.7)
        a2.set(xlim=(0,1),ylabel='Counts / window expectation',title='Fold at 529.17 s')
    ax[-1,0].set_xlabel('Period (s)')
    ax[-1,1].set_xlabel('Phase (separate zero per mission)')
    fig.savefig(a.figures/'timing_profiles.pdf')
    fig.savefig(a.figures/'timing_profiles.png',dpi=210)
    fig,ax=plt.subplots(2,2,figsize=(9,7.6),layout='constrained')
    for m,a1 in zip(NAMES,ax.flat):
        data=maps[m]
        x=np.array(data['x_y_axes'])
        d=data['bands']['0.5–10']
        v=np.array(d['score'])
        im=a1.pcolormesh(x,x,v,shading='nearest',cmap='magma')
        a1.scatter(0,0,marker='+',s=95,c='white',linewidths=1.4)
        a1.scatter(*d['peak_xy_arcsec'],s=68,marker='o',facecolors='none',edgecolors='#4ce7e5',linewidths=1)
        fig.colorbar(im,ax=a1,label=r'Summed $Z^2_2$')
        a1.set(title=NAMES[m],xlabel='Projected sky X (arcsec)',ylabel='Projected sky Y (arcsec)',aspect='equal')
    a1=ax[1,1]
    s=list(spec['camera'].values())
    bin_edges=np.array(s[0]['energy_edges_kev'])
    x=(bin_edges[:-1]+bin_edges[1:])/2
    y=np.sum([np.array(c['source'])-c['alpha']*np.array(c['comparison']) for c in s],axis=0)
    err=np.sqrt(np.sum([np.array(c['source'])+c['alpha']**2*np.array(c['comparison']) for c in s],axis=0))
    a1.errorbar(x,y,err,fmt='.',color='#143f6b',ms=3,alpha=.8,label='EPIC net')
    a1.plot(x,np.sum([c['with_iron_counts'] for c in s],axis=0),c='#a3362f',lw=1.4,label='Local model + excesses')
    a1.plot(x,np.sum([c['best_continuum_counts'] for c in s],axis=0),c='.3',lw=1,ls='--',label='Local continuum')
    for v in (6.40,6.70,6.97):a1.axvline(v,c='.55',lw=.6,ls=':')
    a1.set(title='EPIC iron-band counts (2018)',xlabel='Calibrated PI energy (keV)',ylabel='Net counts per 50 eV')
    a1.legend(frameon=False)
    fig.savefig(a.figures/'localization_and_iron.pdf')
    fig.savefig(a.figures/'localization_and_iron.png',dpi=210)


if __name__=='__main__':
    main()
