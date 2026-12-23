"""Eclipse search and period windows with the full ASAS-SN record (V 2016-18, g 2018-2026)."""
import numpy as np,pandas as pd,model as M,re
N=pd.read_csv('CEN_asassn_v3_nights.csv').sort_values('mjd'); T=M.tab(1.0); T1,T2=56358.48,57503.0; WF,WS,B0,SH=2.80,35.5,.12,.533
shape=lambda t,m,w:1-10**(-.4*M.dm(np.hypot((t-m)/w,B0),1.0,T,SH))     # fraction of the star's light lost
def amp(t0,w,half,band=None):
    k=np.abs(N.mjd-t0)<half
    if band: k&=N.band==band
    g=N[k]; s=shape(g.mjd.values,t0,w)
    if len(g)<2 or (s**2/(g.e**2+.03**2)).sum()<4: return np.nan,np.inf,len(g)
    e=np.hypot(g.e,.03).values; y=1-g.r.values; W=1/e**2; return (W*s*y).sum()/(W*s*s).sum(),1/np.sqrt((W*s*s).sum()),len(g)
a,e,n=amp(T2,WS,80,'V'); print('2016 slow eclipse in V: depth relative to the model %.2f+-%.2f (%d nights)'%(a,e,n)); share=a
gr=np.arange(57400,61480,.5); F=np.array([amp(t,WF,9)[:2] for t in gr]); D=np.array([amp(t,WS,75)[:2] for t in gr]); k=np.isfinite(F[:,1]); z=F[k,0]/F[k,1]; print('fast template: S/N spread %.2f'%z.std(),'covered fraction %.2f'%k.mean()); sc=max(1.,z[(gr[k]<57420)|(gr[k]>57590)].std())
o=np.argsort(-np.where(k,F[:,0]/F[:,1],-9)); used=[]; print('best fast dips:')
for i in o:
    if any(abs(gr[i]-u)<15 for u in used): continue
    used.append(gr[i]); print('  MJD %.1f depth/expected %.2f +- %.2f  S/N %.1f'%(gr[i],F[i,0]/share,F[i,1]/share*sc,F[i,0]/F[i,1]/sc)); 
    if len(used)>9: break
ks=np.isfinite(D[:,1]); o=np.argsort(-np.where(ks,D[:,0]/D[:,1],-9)); used=[]; print('best slow dips:')
for i in o:
    if any(abs(gr[i]-u)<100 for u in used): continue
    used.append(gr[i]); print('  MJD %.1f depth/expected %.2f +- %.2f S/N %.1f'%(gr[i],D[i,0]/share,D[i,1]/share,D[i,0]/D[i,1]))
    if len(used)>5: break
np.savez('v3_limits.npz',gr=gr,F=F,D=D,share=share,sc=sc)
# a date is ruled out for an eclipse when the depth is below the expected one by over 4 sigma (expected taken 25% low to be safe)
exF=k&((.75*share-F[:,0])/(F[:,1]*sc)>4); exS=ks&((.75*share-D[:,0])/(D[:,1]*sc)>4)
print('share of dates 2018.5-2026.97 where a fast eclipse is ruled out: %.2f'%exF[gr>58310].mean(),' slow: %.2f'%exS[gr>58310].mean())
g=gr[(gr>58310)&~exF]; r=np.split(g,np.where(np.diff(g)>.6)[0]+1); print('dates where a fast eclipse could hide (start,end):',[(float(x[0]),float(x[-1])) for x in r if x[-1]-x[0]>=1])
src=open('period.py').read().split('ok=[]')[0].replace('print(','(lambda *a:None)('); exec(src)
flat0=flat; ok=[]; old=[]
for P in np.arange(1600,16000,.5):
    a_=np.abs((flat0-T1+P/2)%P-P/2); s_=np.abs((flat0-T2+P/2)%P-P/2)
    if (a_<3.6).any() or (s_<52).any(): continue
    old.append(P); bad=False
    for T0,ex in((T1,exF),(T2,exS)):
        c=T0+P*np.arange(1,4); c=c[(c>gr[0])&(c<gr[-1])]; bad|=any(ex[int(round((x-gr[0])/.5))] for x in c)
    if not bad: ok.append(P)
f=lambda ok:[(float(x[0]),float(x[-1])) for x in np.split(np.array(ok),np.where(np.diff(ok)>1)[0]+1)]
print('windows before:',f(old)); print('windows now:',f(ok)); print('above the spectra limit of 2825 d:',[w for w in f(ok) if w[1]>=2825])
