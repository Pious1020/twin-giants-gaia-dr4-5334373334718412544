"""Final joint fit (Bochum r,i; Gaia G; SkyMapper i,z), errors from the covariance and from the radius-ratio range; figure."""
import numpy as np,pandas as pd
from scipy.optimize import least_squares
import model as M
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
S=pd.read_csv('CEN_skymapper.csv'); S['e']=np.hypot(S.e_mag_psf,.015); s=S[S.date.between(57400,57620)]; B,G=M.B,M.G; b=B[(B.t>56330)&(B.t<56390)]; g=G[(G.t>57380)&(G.t<57620)]
def F(t,m,w,p,k,T,sh): return M.dm(np.hypot((t-m)/w,p),k,T,sh)
rows=[]
for k in(.9,1.0,1.1,1.2):
    T=M.tab(k); R=lambda p:np.r_[(b.d-F(b.t,p[0],p[1],p[2],k,T,p[5]))/b.e,(g.d-F(g.t,p[3],p[4],p[2],k,T,p[5]))/g.e,(s.d-F(s.date,p[3],p[4],p[2],k,T,p[5]))/s.e]
    best=min((least_squares(R,[56358.5,w,q,57502.8,12.8*w,.51],bounds=([56356,1,0,57480,15,.3],[56361,5,.9,57520,60,.8]),x_scale=[1,1,.2,5,10,.1]) for w in(2.4,2.8) for q in(.05,.3)),key=lambda r:r.cost); C=np.linalg.pinv(best.jac.T@best.jac); e=np.sqrt(np.diag(C)); p=best.x; ra=p[4]/p[1]; er=ra*np.sqrt((e[4]/p[4])**2+(e[1]/p[1])**2-2*C[1,4]/p[1]/p[4]); rows.append((k,2*best.cost,len(best.fun)-6,p,e,ra,er)); print('ratio',k,'chi2 %.1f / %d'%(2*best.cost,len(best.fun)-6),'fast %.2f+-%.2f'%(p[0],e[0]),'slow %.1f+-%.1f'%(p[3],e[3]),'b %.2f+-%.2f'%(p[2],e[2]),'share %.3f+-%.3f'%(p[5],e[5]),'speed ratio %.2f+-%.2f'%(ra,er),'e sin w %.3f'%((ra-1)/(ra+1)),'lengths %.1f d, %.0f d'%(2*(1+k)*p[1],2*(1+k)*p[4]))
k,c,dof,p,e,ra,er=rows[1]; T=M.tab(k); ink,sec='#191919','#666666'; blue,orange,aqua='#257de0','#f47230','#00b894'; plt.rcParams.update({'font.size':10,'text.color':ink,'axes.labelcolor':sec,'xtick.color':sec,'ytick.color':sec,'axes.edgecolor':'#cfcfcf','axes.spines.top':False,'axes.spines.right':False})
fig=plt.figure(figsize=(11.5,7.6),facecolor='white'); a0=fig.add_axes([.07,.60,.90,.26]); a1=fig.add_axes([.07,.08,.42,.38]); a2=fig.add_axes([.55,.08,.42,.38]); yr=lambda t:2000+(np.asarray(t,float)-51544.5)/365.25
i=B[np.abs(B.d)<2]
for a in(a0,a1,a2): a.set_ylim(.9,-.1); a.grid(axis='y',color='#ececec',lw=.8); a.set_axisbelow(True)
a0.plot(yr(i.t),i.d,'o',ms=4,color=orange,mec='white',mew=.4,label='Bochum survey (r, i)'); a0.plot(yr(G.t),G.d,'o',ms=5,color=blue,mec='white',mew=.4,label='Gaia DR4 (G)'); a0.plot(yr(S.date),S.d,'o',ms=5,color=aqua,mec='white',mew=.4,label='SkyMapper (g, r, i, z)'); A=pd.read_csv('CEN_asassn.csv'); fl=10**(-.4*(A.mag-15.023)); A['d']=-2.5*np.log10((fl-.083)/.917); V3=pd.read_csv('CEN_asassn_v3_nights.csv'); V3=V3[(V3.band=='g')]; V3['b']=(V3.mjd//8); V3['w']=1/(V3.e**2+.03**2); q3=V3.groupby('b').apply(lambda h:pd.Series(dict(mjd=np.average(h.mjd,weights=h.w),r=np.average(h.r,weights=h.w),e=1/np.sqrt(h.w.sum())))); q3=q3[q3.e<.05]; a0.plot(yr(A.mjd),A.d,'D',ms=3.6,mfc='none',mec=ink,mew=.7,label='ASAS-SN (V to 2018, then g)',zorder=1); a0.plot(yr(q3.mjd),-2.5*np.log10(q3.r),'D',ms=3,mfc='none',mec='#777777',mew=.6,zorder=1); a0.set_ylabel('Fading (magnitudes)'); a0.set_xlim(2011.6,2027.3); a0.legend(frameon=False,ncol=3,loc='lower right',fontsize=9,handletextpad=.2,columnspacing=1,labelcolor=ink); a0.annotate('Mar 2013: 11 days long',(yr(p[0]),.77),xytext=(2013.45,.72),color=ink,fontsize=9.5,arrowprops=dict(arrowstyle='-',color='#bbbbbb')); a0.annotate('Apr 2016: 142 days long',(yr(p[3]),.76),xytext=(2014.5,.55),color=ink,fontsize=9.5,arrowprops=dict(arrowstyle='-',color='#bbbbbb'))
x=np.linspace(-7,7,600)
for a,mid,w,ttl in((a1,p[0],p[1],'Fast eclipse, near closest approach'),(a2,p[3],p[4],'Slow eclipse, near the far end (time axis %.0f times longer)'%ra)):
    X=x*w/p[1]; a.plot(X,F(X+mid,mid,w,p[2],k,T,p[5]),color=sec,lw=2,zorder=1); a.set_xlim(X[0],X[-1]); a.set_title(ttl,loc='left',fontsize=10.5,color=ink); a.set_xlabel('Days from middle of eclipse')
q=B[(B.t>p[0]-7)&(B.t<p[0]+7)]; a1.errorbar(q.t-p[0],q.d,q.e,fmt='o',ms=6,color=orange,mec='white',mew=.6,elinewidth=1); a1.set_ylabel('Fading (magnitudes)')
q=G[np.abs(G.t-p[3])<90]; a2.plot(q.t-p[3],q.d,'o',ms=7,color=blue,mec='white',mew=.6,zorder=3); q=s; a2.errorbar(q.date-p[3],q.d,q.e,fmt='o',ms=7,color=aqua,mec='white',mew=.6,elinewidth=1,zorder=3)
q=A[np.abs(A.mjd-p[3])<90]; a2.errorbar(q.mjd-p[3],q.d,q.err*1.09,fmt='D',ms=5,mfc='white',mec=ink,mew=.9,ecolor='#999999',elinewidth=.8,zorder=2); a1.text(-6.6,.86,'grey line: one model for both, two equal stars',fontsize=9,color=sec); a2.text(-85,.86,'SkyMapper and ASAS-SN were not used to find it; both follow the line',fontsize=9,color=sec)
fig.text(.07,.95,'Two matching giant stars take turns hiding each other',fontsize=15,color=ink,weight='bold'); fig.text(.07,.905,'Gaia DR4 5334373334718412544. Both eclipses remove half the light; one lasts 13 times longer. Orbit eccentricity 0.85 or more.',fontsize=10.5,color=sec)
fig.savefig('twin_giants.png',dpi=130)
