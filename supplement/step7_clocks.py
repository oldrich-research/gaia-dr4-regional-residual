"""Step 7: pulsating stars of the Kepler field. The light travel time across the orbit (from the pulsations) and the size of the orbit in Gaia's images give the parallax, without a velocity and without brightness"""
from common import *
import json,os,sys
if not os.path.exists('input/clocks.npz'):
    print('Step 7 skipped: input/clocks.npz is not there. The clock table of Murphy et al. 2018 is not shipped. Not recomputed: the numbers of CLOCKS.md (none of them is in the paper). To fetch the table: python3 fetch_clocks.py'); sys.exit(0)
N={}
def out(k,v): N[k]=v; print(k,v,flush=True)
f1=lambda *x:[round(float(v),1) for v in x]
Z=np.load('input/clocks.npz'); c=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); AU=499.004784                       # light seconds per au
s=np.sin(np.radians(c.inc)); pc=c.p-c.bias; orb=AU*c.a0*s/c.a1; f=lambda au: (au/s)**3/(c.Pg/365.25)**2; fm=np.sqrt(f(c.a1/AU)*f(c.a0*s/pc)); rel=np.sqrt((c.ea0/c.a0)**2+(np.radians(c.einc)/np.tan(np.radians(c.inc)))**2+(c.ea1/c.a1)**2)
out('stars with one orbit in both',len(c.a1)); se=lambda k: 1e3*np.sqrt((pc*rel)**2+c.ep**2+(.03*pc)**2)[k]
for nm,k in (('mass function below 0.08',(fm<.08)),('mass function below 0.03',(fm<.03))):
    for cut in (5,8):
        m=k&(c.a0/c.ea0>cut)&(rel<.25)&(pc>0)
        l=rob(1e3*c.p[m]*np.log(c.p[m]/orb[m]),se(m)); d=rob(1e3*pc[m]*np.log(pc[m]/orb[m]),se(m)); r=rob(np.log(orb[m]/pc[m]),np.hypot(rel[m],.03)); out(f'{nm}, orbit size above {cut} errors',dict(n=int(m.sum()),listed=f1(*l[:2]),corrected=f1(*d[:2]),ratio=[round(float(np.exp(r[0])),3),round(float(r[1]),3)],median_ratio=round(float(np.median(orb[m]/pc[m])),3),bias=round(1e3*float(np.median(c.bias[m])),1),parallax=round(float(np.median(pc[m])),2),G=round(float(np.median(c.G[m])),1)))
# scale and offset both free: ln(clock parallax / listed parallax) = ln(scale) + ln(1 + offset/listed). Errors: 400 resamplings of the stars
from scipy.optimize import least_squares
rng=np.random.default_rng(7)
def boot(fun,n,k=400): B=[fun(rng.integers(0,n,n)) for _ in range(k)]; return np.std(B,axis=0)
for nm,k in (('mass function below 0.08',(fm<.08)),('mass function below 0.03',(fm<.03))):
    m=np.where(k&(c.a0/c.ea0>8)&(rel<.25)&(pc>0))[0]; p,pp,o,b=c.p[m],pc[m],orb[m],c.bias[m]; e=np.hypot(np.hypot(rel[m],c.ep[m]/p),.03); med=lambda x:(lambda i:float(np.median(x[i])))
    for lab,x in (('listed',o/p),('corrected star by star',o/pp),('constant 52 microarcsec added',o/(p+.052))): out(f'{nm}: median ratio, {lab}',[round(float(np.median(x)),3),round(float(boot(med(x),len(m))),3)])
    fit=lambda free:(lambda i: least_squares(lambda q:(np.log(o[i]/p[i])-(q[1] if free else 0)-np.log(np.maximum(1+q[0]/p[i],.05)))/e[i],[.05,0.],loss='soft_l1',f_scale=1.5).x)
    a=fit(True)(np.arange(len(m))); s_=boot(fit(True),len(m)); out(f'{nm}: scale and offset free',dict(scale=[round(float(np.exp(a[1])),3),round(float(s_[1]),3)],offset=f1(1e3*a[0],1e3*s_[0]))); a=fit(False)(np.arange(len(m))); s_=boot(fit(False),len(m)); out(f'{nm}: offset with scale 1',f1(1e3*a[0],1e3*s_[0]))
    for lo,hi in ((0,400),(400,1300),(1300,1e5)): j=(c.Pg[m]>=lo)&(c.Pg[m]<hi); x=(o/pp)[j]; out(f'{nm}: median ratio corrected, period {lo:.0f}-{hi:.0f} d',[round(float(np.median(x)),3),round(float(boot(med(x),len(x))),3),int(j.sum())])
# the binaries of the main sample in the same direction, absolute
t=load_giants(); listed=1e3*t.parallax*np.log(np.maximum(t.parallax,1e-3)/(t.w*t.Kphot/t.semi_amplitude_primary)); z=(t.l>=67)&(t.l<85)&(t.b>5)&(t.b<23)
for nm,k in (('dark',t.good&(t.f<.03)&z),('wide',t.good&(t.f<.08)&z)): a,b=rob(listed[k],t.s[k]),rob(t.d[k],t.s[k]); out(f'giants with two orbits in the Kepler field, {nm} class',dict(n=int(k.sum()),listed=f1(*a[:2]),corrected=f1(*b[:2]),ratio_listed=[round(float(np.median((t.w*t.Kphot/t.semi_amplitude_primary/t.parallax)[k])),3),round(float(boot(lambda i:np.median((t.w*t.Kphot/t.semi_amplitude_primary/t.parallax)[k][i]),int(k.sum()))),3)],ratio_corrected=[round(float(np.median((t.Kphot/t.semi_amplitude_primary)[k])),3),round(float(boot(lambda i:np.median((t.Kphot/t.semi_amplitude_primary)[k][i]),int(k.sum()))),3)]))
json.dump(N,open('out/step7.json','w'),indent=1)
