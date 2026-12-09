import sys, glob, numpy as np, math
from astropy.io import fits
D=sys.argv[1]; RA0,DE0=287.0589562,7.0076513
sep=lambda ra,de:3600*math.hypot((ra-RA0)*math.cos(math.radians(DE0)),de-DE0)
for f in sorted(glob.glob(D+'/*/*SRCTSR*'))+sorted(glob.glob(D+'/*/*SRSPEC*')):
    h=fits.open(f); p=h[0].header; e=h[1].header
    ra=e.get('SRC_RA',e.get('RA_OBJ',p.get('RA_OBJ'))); de=e.get('SRC_DEC',e.get('DEC_OBJ',p.get('DEC_OBJ')))
    out=[f.split('/')[-2],f.split('/')[-1][11:],'SRCNUM',e.get('SRCNUM',p.get('SRCNUM')),'date',p.get('DATE'),str(p.get('SASVERS'))[-8:],'ra',ra,'dec',de]
    if ra is not None: out+=['sep_arcsec',round(sep(ra,de),2)]
    if 'SRCTSR' in f:
        d=h[1].data; r=np.nan_to_num(d['RATE']); t=d['TIME']; dt=e['TIMEDEL']; n=len(r)
        x=r-r.mean(); P=np.abs(np.fft.rfft(x))**2; P=2*P/ (np.sum(x**2)/n*n) *n/ n  # Leahy-like, variance-normalised: mean 2
        fr=np.fft.rfftfreq(n,dt); k=np.argmax(P[1:])+1; j=np.argmin(np.abs(fr-1/529.17))
        out+=['n',n,'mean_rate',round(float(r.mean()),4),'max_power',round(float(P[k]),1),'at_period_s',round(1/fr[k],1),'power_near_529',round(float(P[j-1:j+2].max()),1)]
    print(*out)
m=fits.open(glob.glob(D+'/ftp/*OBSMLI*')[0])[1].data
for row in m:
    s=sep(row['RA'],row['DEC'])
    if s<30: print('OBSMLI src',row['SRC_NUM'],'ra',row['RA'],'dec',row['DEC'],'corr',row['RA_CORR'] if 'RA_CORR' in m.names else None,row['DEC_CORR'] if 'DEC_CORR' in m.names else None,'sep_raw',round(s,2),'rate',row['EP_8_RATE'] if 'EP_8_RATE' in m.names else None)
