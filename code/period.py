import numpy as np,pandas as pd
from model import G,B
W=pd.read_csv('CEN_wise.csv').sort_values('mjd'); W['v']=np.r_[0,np.cumsum(np.diff(W.mjd)>5)]; V=W.groupby('v').agg(t=('mjd','median'),w1=('w1mpro','median'),n=('mjd','size'),w2=('w2mpro','median')); print('WISE visits',[(round(a,1),round(b-8.424,3)) for a,b in zip(V.t,V.w1)])
T1,T2=56358.48,57502.7
tess=np.r_[np.arange(58570,58624,.5),np.arange(59308,59360,.5),np.arange(60040,60068,.5),np.arange(61045,61056,.5),np.arange(61062,61071,.5),np.arange(61074,61098,.5)]
S=pd.read_csv('CEN_skymapper.csv'); s0=S[(S.date<57400)|(S.date>57600)].date.values
A=pd.read_csv('CEN_asassn.csv'); A['d']=A.mag-15.023; aq=A.mjd[(A.d<.12)&((A.mjd<57425)|(A.mjd>57600))].values
flat=np.concatenate([aq,s0,G.t[(G.d<.02)],B.t[np.abs(B.d)<.1],V.t[(V.w1-8.424).abs()<.05],tess]); flat=np.unique(np.round(flat,2)); print('flat times',len(flat))
# where the model predicts a drop above the detection level: fast +-3.6 d (0.11 mag+), slow +-52 d
ok=[]
for P in np.arange(200,16000,.5):
    a=np.abs((flat-T1+P/2)%P-P/2); s=np.abs((flat-T2+P/2)%P-P/2)
    if (a<3.6).any() or (s<52).any(): continue
    ok.append(P)
ok=np.array(ok); r=np.split(ok,np.where(np.diff(ok)>1)[0]+1); print('allowed periods (d):',[(float(x[0]),float(x[-1])) for x in r if len(x)][:60])
from scipy.optimize import brentq
def sep(e,w,P):
    """time from the fast to the slow conjunction as a fraction of P, and the speed ratio"""
    def M(nu): E=2*np.arctan2(np.sqrt(1-e)*np.sin(nu/2),np.sqrt(1+e)*np.cos(nu/2)); return E-e*np.sin(E)
    n1=np.pi/2-w; n2=-np.pi/2-w; return ((M(n2)-M(n1))/(2*np.pi))%1,(1+e*np.sin(w))/(1-e*np.sin(w))
es=.855
print('P, e, omega for each allowed range:')
for x in r:
    P=x.mean(); f=((T2-T1)/P)%1; best=None
    for e in np.linspace(es+1e-4,.995,3000):
        for w in(np.arcsin(es/e),np.pi-np.arcsin(es/e)):
            q=sep(e,w,P)[0]; 
            if best is None or abs(q-f)<best[0]: best=(abs(q-f),e,np.degrees(w))
    print(f'{x[0]:.0f}-{x[-1]:.0f} d  ({P/365.25:.2f} yr)  phase of slow eclipse {f:.3f}  e {best[1]:.3f} omega {best[2]:.0f}  miss {best[0]:.3f} | next fast after 61400: {T1+np.ceil((61400-T1)/P)*P:.0f}, next slow {T2+np.ceil((61400-T2)/P)*P:.0f}')
