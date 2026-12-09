"""Compute projected aperture maps of candidate Fourier power from actual events."""
import argparse
import json
from pathlib import Path
import numpy as np
from timing_checks import read_groups, P0


def measure(groups, radius, grid, axes, bands):
    result={}
    for name, (lo,hi) in bands.items():
        maps=np.zeros(grid.shape[0])
        counts=np.zeros(grid.shape[0])
        for d in groups.values():
            sel=d['good_primary']&(d['energy']>=lo)&(d['energy']<hi)
            xy=d['xy'][sel]; t=d['time_tdb'][sel]
            ph=np.exp(2j*np.pi*((t-t.min())/P0))
            for j,point in enumerate(grid):
                mask=np.sum((xy-point)**2,axis=1)<radius**2
                n=mask.sum()
                if n>=5:
                    maps[j]+=2*(abs(ph[mask].sum())**2+abs((ph[mask]**2).sum())**2)/n
                    counts[j]+=n
        j=int(maps.argmax())
        idx0=int(np.argmin(np.linalg.norm(grid,axis=1)))
        result[name]={"peak_xy_arcsec":grid[j].tolist(),"peak_score":float(maps[j]),"score_at_target":float(maps[idx0]),
                      "best_away_2r_score":float(maps[np.linalg.norm(grid,axis=1)>=2*radius].max()) if np.any(np.linalg.norm(grid,axis=1)>=2*radius) else None,
                      "score":maps.reshape(len(axes),-1).tolist(),"counts":counts.reshape(len(axes),-1).tolist()}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('reduced',type=Path);p.add_argument('output',type=Path)
    a=p.parse_args()
    report={}
    spec={'xmm':(18,95,4),'suzaku':(85,240,20),'xrism':(60,150,10)}
    for mission,(radius,maximum,step) in spec.items():
        groups=read_groups(list(a.reduced.glob('*.npz')),mission)
        v=np.arange(-(maximum//step)*step,(maximum//step)*step+1,step,dtype=float)
        grid=np.column_stack([x.ravel() for x in np.meshgrid(v,v)])
        report[mission]={"candidate_period_s":P0,"radius":radius,"x_y_axes":v.tolist(),
                         "bands":measure(groups,radius,grid,v,{'0.5–10':(.5,10),'2–4.5':(2,4.5),'4.5–10':(4.5,10)})}
        print(mission,[(k,x['peak_xy_arcsec'],round(x['peak_score'],1)) for k,x in report[mission]['bands'].items()],flush=True)
        a.output.write_text(json.dumps(report,indent=2)+'\n')


if __name__=='__main__':
    main()
