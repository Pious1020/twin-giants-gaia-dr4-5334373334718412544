"""Two equal, limb-darkened stars on one Kepler orbit: fit both eclipses, then scan the period against all flat epochs."""
import numpy as np,pandas as pd
from scipy.optimize import minimize,brentq
# flux lost when a dark-free disc of equal size covers another at centre distance x (units of R), uniform or limb-darkened (u=0.5), both stars equal light
n=400; yy,xx=np.mgrid[-1:1:n*1j,-1:1:n*1j]; rr=np.hypot(xx,yy); I=np.where(rr<1,1-.5*(1-np.sqrt(np.clip(1-rr**2,0,1))),0); I/=I.sum(); X=np.linspace(0,2,201)
def tab(k): return np.array([I[(np.hypot(xx-a,yy)<k)].sum() for a in X*(1+k)/2])
z=np.load('../data/ep/5334373334718412544.npz'); t,g=z['t'],z['g']; k=np.isfinite(t*g); t,g=t[k],g[k]; m=np.median(g); G=pd.DataFrame(dict(t=t,d=g-m,e=.004)); L=pd.read_csv('CEN_gds.csv'); L=L[~L.band.str.contains('z')]; B=pd.DataFrame(dict(t=L.mjd,d=L.mag-L.med,e=np.hypot(L.err,.012)))
def dm(x,k,T,share): f=np.interp(x*2/(1+k),X,T,right=0); return -2.5*np.log10(np.clip(1-share*f,1e-3,None))
def chi(p,k,T,full=False):
    t1,w1,b,t2,w2,sh=p; x1=np.hypot((B.t-t1)/w1,b); x2=np.hypot((G.t-t2)/w2,b); a=(B.d-dm(x1,k,T,sh))/B.e; c=(G.d-dm(x2,k,T,sh))/G.e; q=(B.t>56330)&(B.t<56390); r=(G.t>57380)&(G.t<57620)
    return (a[q],c[r]) if full else (a[q]**2).sum()+(c[r]**2).sum()
if __name__=='__main__':
    for k in(1.0,1.1,1.25):
        T=tab(k); best=None
        for w in(2,2.8,3.5):
            for b in(0,.1,.3):
                r=minimize(chi,[56358.6,w,b,57502,w*13,.5],args=(k,T),method='Nelder-Mead',options=dict(maxiter=6000,maxfev=6000,xatol=1e-4,fatol=1e-3)); best=r if best is None or r.fun<best.fun else best
        a,c=chi(best.x,k,T,True); print('radius ratio',k,'chi2',round(best.fun,1),'for',len(a)+len(c)-6,'dof | fast: mid %.2f, R crossing %.2f d, impact %.2f; slow: mid %.1f, R crossing %.1f d; light share %.3f'%tuple(best.x),'| slow/fast',round(best.x[4]/best.x[1],2),'full lengths %.1f d and %.0f d'%(2*(1+k)*best.x[1],2*(1+k)*best.x[4])); print('   Gaia pulls',np.round(c.values,1))
