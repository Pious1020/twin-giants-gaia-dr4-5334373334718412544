import re,sys,numpy as np,pandas as pd
from gavo import q
def lc(ra,de,r=2.0):
    d=q(f"SELECT band_name,field,obs_id,gdr3_id,med_mag,amp,nobs,mjds,mags,mag_errs FROM bgds2.lc_all WHERE DISTANCE(POINT(ra,dec),POINT({ra},{de}))<{r/3600}"); o=[]
    f=lambda s:np.array([float(x) if x not in('nan','NaN','None') else np.nan for x in re.findall(r'nan|NaN|None|-?\d+\.?\d*(?:[eE][+-]?\d+)?',str(s))])
    for x in d.itertuples():
        t,m,e=f(x.mjds),f(x.mags),f(x.mag_errs); n=min(len(t),len(m)); o.append(pd.DataFrame(dict(band=x.band_name,field=x.field,mjd=t[:n],mag=m[:n],err=e[:n] if len(e)>=n else np.nan,med=x.med_mag)))
    return d,(pd.concat(o,ignore_index=True) if o else pd.DataFrame())
if __name__=='__main__':
    d,L=lc(172.82176,-61.89457); print(d[['band_name','field','gdr3_id','med_mag','amp','nobs']].to_string()); L.to_csv('CEN_gds.csv',index=False); r=L[L.band.str.contains('r')]; print(len(L),L.mjd.min(),L.mjd.max())
    for b,g in L.groupby('band'):
        g=g.sort_values('mjd'); g['d']=g.mag-g.mag.median(); g['n']=g.mjd.round(0); h=g.groupby('n').d.agg(['median','size']); print('==',b,len(g)); print(' '.join(f'{int(i)}:{v["median"]:+.2f}' for i,v in h.iterrows()))
