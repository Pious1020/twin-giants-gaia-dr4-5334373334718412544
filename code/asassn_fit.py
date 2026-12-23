import numpy as np,pandas as pd,model as M
from scipy.optimize import least_squares
A=pd.read_csv('CEN_asassn.csv'); T=M.tab(1.0)
f0=lambda t,m,w,b,sh:M.dm(np.hypot((t-m)/w,b),1.0,T,sh)
# fixed shape from the Gaia+SkyMapper+Bochum fit: predicted, only the level and the neighbours' light free
m0,w0,b0,sh0=57502.7,35.5,.15,.51
import re
for l in open('final.log'): print(l.strip()[:230])
def mod(p,m,w): d=f0(A.mjd.values,m,w,b0,sh0); return p[0]-2.5*np.log10((1-p[1])+p[1]*10**(-.4*d))
R=lambda p,m,w:(A.mag-mod(p,m,w))/A.err
r=least_squares(R,[15.02,.65],args=(m0,w0)); flat=((A.mag-np.average(A.mag,weights=A.err**-2))/A.err); print('no eclipse chi2 %.1f/%d'%((flat**2).sum(),len(A)-1)); print('fixed eclipse shape: chi2 %.1f/%d, level %.3f, target share of light %.3f'%(2*r.cost,len(A)-2,*r.x))
r2=least_squares(lambda p:R(p[:2],p[2],p[3]),[*r.x,m0,w0],x_scale=[.01,.05,3,3]); e=np.sqrt(np.diag(np.linalg.inv(r2.jac.T@r2.jac))); print('free: chi2 %.1f'%(2*r2.cost),'mid %.1f+-%.1f, R crossing %.1f+-%.1f d (Gaia etc: %.1f, %.1f), share %.2f+-%.2f'%(r2.x[2],e[2],r2.x[3],e[3],m0,w0,r2.x[1],e[1]))
z=A.assign(model=mod(r.x,m0,w0),pull=R(r.x,m0,w0)); print(z[z.mjd<57595].round(3).to_string()); q=z[z.mjd>57600]; print('after eclipse: n',len(q),'scatter',q.mag.std().round(3),'worst',q.mag.max(),'span',q.mjd.min(),q.mjd.max())
