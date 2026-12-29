"""Step 5: objects of the quasar list near the plane, in classes of the quasar probability from the BP/RP spectrum alone, which knows neither parallax nor motion.
'rest' below means longitudes under 120 or from 240 degrees: the table does not hold 120 to 150 and 210 to 240 (queries.txt, query 5)"""
from common import *
import json
Z=np.load('gaia/quasars_spectrum_probability.npz'); q=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); N={}
def out(a,b): N[a]=b; print(a,b,flush=True)
f1=lambda *x:[round(float(v),1) for v in x]
ab=abs(q.b); reg=(q.l>=150)&(q.l<210); z={'region |b|<10':reg&(ab<10),'region |b| 10-20':reg&(ab>=10),'rest |b|<10':~reg&(ab<10)}; ok=np.isfinite(q.ps)
for nm,k in z.items():
    for lab,c in(('<0.01',q.ps<.01),('0.01-0.5',(q.ps>=.01)&(q.ps<.5)),('>0.5',q.ps>=.5),('>0.99',q.ps>.99)):
        m=k&ok&c; a=wmean(q.x[m],q.s[m]); out(f'{nm} spectrum probability {lab}',f1(a[0],a[1])+[a[2]])
    m=k&ok&(q.ps>=.5)&(q.pq>=.5); a=wmean(q.x[m],q.s[m]); out(f'{nm} both probabilities >0.5',f1(a[0],a[1])+[a[2]])
out('no spectrum class',int((~ok).sum())); json.dump(N,open('out/step5.json','w'),indent=1)
# mixture of quasars and stars with these classes, parallaxes only
from scipy.optimize import minimize
from scipy.stats import norm
S=np.load('gaia/slow_stars.npz'); tx,te=S['x']*1e3,S['e']*1e3; grid=np.array([0,40,80,120,160,200,260,330,420,540,700,900,1200,1700.]); W=np.full(len(grid),1/len(grid)); Lm=norm.pdf(tx[:,None],grid[None,:],1.08*te[:,None])
for _ in range(400): r=Lm*W; r/=r.sum(1,keepdims=True); W=r.mean(0)
ed=[-1,.01,.5,.99,2]
def fit(m,mu0=None,starts=((5,-3),(12,-2),(0,-1.5)),scale=1.):
    y,e,k=q.x[m],q.s[m],np.digitize(q.ps[m],ed)-1; ps=(norm.pdf(y[:,None],scale*grid[None,:],1.06*e[:,None])*W).sum(1)
    def nll(t): f=1/(1+np.exp(-t[1:5])); mu=t[0] if mu0 is None else mu0; return -np.log((1-f[k])*norm.pdf(y,mu,np.exp(t[5])*e)+f[k]*ps).sum()+.5*((np.clip(-t[1:5],8,None)-8)**2).sum()
    b=min((minimize(nll,np.r_[u,np.full(4,v),.06],method='Nelder-Mead',options=dict(maxiter=8000,maxfev=8000,xatol=1e-3,fatol=1e-2)) for u,v in starts),key=lambda o:o.fun); return b,1/(1+np.exp(-b.x[1:5]))
for nm,k in z.items():
    m=k&ok; b,f=fit(m); c=b.x[0]; d=np.arange(-9,9.1,3); v=[2*(fit(m,mu0=c+u,starts=((0,-2),))[0].fun-b.fun) for u in d]; p=np.polyfit(d,v,2); n=[int((m&(q.ps>=a)&(q.ps<h)).sum()) for a,h in zip(ed[:-1],ed[1:])]; out('mixture, spectrum classes, '+nm,dict(shift=f1(c-p[1]/2/p[0],1/np.sqrt(p[0])),star_share_pct=f1(*(100*f)),n=n,stars=round(float((f*n).sum()))))
for sc in(.5,.75,1.,1.5):                                                 # the same with the hidden stars nearer or farther than the slow stars of the field
    m=z['region |b|<10']&ok; b,f=fit(m,scale=sc); n=[int((m&(q.ps>=a)&(q.ps<h)).sum()) for a,h in zip(ed[:-1],ed[1:])]; out(f'spectrum classes, region |b|<10, stars at {sc} times the parallax',dict(shift=round(float(b.x[0]),1),stars=round(float((f*n).sum())),nll=round(float(b.fun),1)))
# largest share of stars among the objects above 0.5 that the parallaxes allow (one free shift; twice the log-likelihood falls by 2.71: 95 per cent, one-sided)
m=z['region |b|<10']&ok&(q.ps>=.5); y,e=q.x[m],q.s[m]; ps=(norm.pdf(y[:,None],grid[None,:],1.06*e[:,None])*W).sum(1); mu=np.arange(-10,30.1,.5); fs=np.arange(0,.101,.0025)
L=np.array([max(max(np.log((1-f)*norm.pdf(y,u,h*e)+f*ps).sum() for u in mu) for h in (1.02,1.06,1.1)) for f in fs]); k=fs[2*(L.max()-L)<2.71]; out('stars above 0.5, spectrum alone, region |b|<10: best share and 95 per cent limit, pct',[round(100*float(fs[L.argmax()]),2),round(100*float(k.max()),2)])
json.dump(N,open('out/step5.json','w'),indent=1)
