"""All ASAS-SN data (Sky Patrol V3) of the twin giants: nightly means per camera, search for eclipses 2016-2026."""
import pandas as pd,numpy as np
S=pd.read_csv('asassn_g/subref.csv',comment='#'); S['mjd']=S.bjd-2400000.5; print(S.groupby(['band','camera']).agg(n=('mjd','size'),a=('mjd','min'),b=('mjd','max'),f=('flux_mjy','median')).round(2).to_string())
S=S[(S.good_image==1)&np.isfinite(S.flux_mjy)]; o=[]
for (b,c),g in S.groupby(['band','camera']):
    k=~g.mjd.between(57430,57575); med=g.flux_mjy[k].median(); g=g.assign(r=g.flux_mjy/med,e=g.flux_err_mjy/med); o.append(g[['mjd','band','camera','r','e']])
A=pd.concat(o); A['night']=np.floor(A.mjd+.3)
def comb(g): w=1/(g.e**2+.02**2); m=np.median(g.r); return pd.Series(dict(mjd=g.mjd.mean(),r=(g.r*w).sum()/w.sum(),e=max(1/np.sqrt(w.sum()),1.25*g.r.std()/np.sqrt(len(g)) if len(g)>2 else 0),med=m,n=len(g)))
N=A.groupby(['band','night']).apply(comb).reset_index(); N.to_csv('CEN_asassn_v3_nights.csv',index=False); print(len(N),'nights',N.groupby('band').agg(a=('mjd','min'),b=('mjd','max'),n=('mjd','size'),sd=('r','std')).round(3).to_string())
g=N[N.band=='g'].sort_values('mjd'); print('g gaps over 25 d:',[(int(a),int(b)) for a,b in zip(g.mjd[:-1],g.mjd[1:]) if b-a>25])
r=g.set_index('mjd').r; roll=[(t,np.average(g.r[(g.mjd-t).abs()<3],weights=g.e[(g.mjd-t).abs()<3]**-2),((g.mjd-t).abs()<3).sum(),1/np.sqrt((g.e[(g.mjd-t).abs()<3]**-2).sum())) for t in np.arange(g.mjd.min(),g.mjd.max(),2) if ((g.mjd-t).abs()<3).sum()>=2]
R=pd.DataFrame(roll,columns=['t','r','n','e']); R['z']=(R.r-1)/np.hypot(R.e,.015); print(R.sort_values('r').head(25).round(3).to_string())
