"""Step 9, new in version 2: the results that were seen on the way and that version 1 did not tell, or told without their rule (table "Decisions" in README.md).
Each part keeps the cuts and the fit of its time. Unit: microarcseconds."""
from contrast import *
import json
from scipy.optimize import least_squares
N={}
def out(k,v): v={a:float(b) if a in('region','far','diff') else b for a,b in v.items()} if isinstance(v,dict) else v; N[k]=v; print(k,v,flush=True)
f1=lambda *x:[round(float(v),1) for v in x]
def table(f): Z=np.load(f); return T({k:Z['X'][:,i].astype(float) for i,k in enumerate(Z['names'])}),Z
def soft(fun,p0):                                                          # robust least squares of the first search; error widened by the scatter if that is above 1
    o=least_squares(fun,p0,loss='soft_l1'); return o.x,np.sqrt(np.diag(np.linalg.inv(o.jac.T@o.jac)))*max(1,mad(o.fun))
# --- 1 the first test of the strip (seal 4): velocities of the second analysis, stars without a combined solution
t,Z=table('gaia/first_test.npz'); P=t.period/365.25; e=t.eccentricity; inc=np.radians(t.inclination); w=t.parallax-t.tentative_parallax_bias; K=t.semi_amplitude_primary; ra,rk=t.semi_major_axis_error/t.semi_major_axis,t.semi_amplitude_primary_error/K
Kp=29.7847*t.semi_major_axis/w*np.sin(inc)/(P*np.sqrt(1-e*e)); y=np.log(Kp/K); s=np.sqrt(ra**2+(t.parallax_error/t.parallax)**2+(np.radians(t.inclination_error)/np.tan(inc))**2+rk**2+(t.period_error/t.period)**2)
f=np.sqrt(1.0361e-7*K**3*t.period*(1-e*e)**1.5/np.sin(inc)**3*(t.semi_major_axis/w)**3/P**2)
k=(ra<=.1)&(rk<=.1)&(t.parallax/t.parallax_error>=20)&(abs(t.inclination-90)<=60)&(np.nan_to_num(t.eccentricity_error)<.1)&(t.phot_g_mean_mag+5*np.log10(w/100)<2)&(t.bp_rp>.95)&(f<.03)&(s<.12); st=(t.l>=120)&(t.l<240); bad=Z['on_esa_list']
full=lambda *x:[round(float(v),4) for v in x]
def level(m): a,b=soft(lambda q:(y[m]-np.log1p(q[0]/w[m]))/np.hypot(s[m],.03),[0.]); return -1e3*a[0],1e3*b[0]
def strip(m): a,b=level(m&st),level(m&~st); return f1(a[0]-b[0],np.hypot(a[1],b[1]))
out('first test of the strip: stars, in the strip, strip minus rest',[int(k.sum()),int((k&st).sum()),*strip(k)]); out("the same without the stars on ESA's list: left out, strip minus rest",[int((k&bad).sum()),*strip(k&~bad)])
# --- 2 the class of the prediction against the later classes; errors from single stars, as first computed
t=load_giants(); F=features(t); inc=t.inclination; s0=np.sqrt(t.ra**2+(t.parallax_error/t.parallax)**2+(np.radians(t.inclination_error)/np.tan(np.radians(inc)))**2+t.rk**2+(t.period_error/t.period)**2); fg=np.sqrt(t.fK*(t.semi_major_axis/t.w)**3/(t.period/365.25)**2)
second=(t.ra<=.1)&(t.rk<=.1)&(t.parallax/t.parallax_error>=20)&(abs(inc-90)<=60)&(np.nan_to_num(t.eccentricity_error)<.1)&(s0<.12)&(fg>=.03)&(fg<.08); strict,wide=t.good&(t.f<.03),t.good&(t.f<.08)
out('second class: stars, of these in the later wide class, in the strict class, in the strict class and the box',[int(second.sum()),int((second&wide).sum()),int((second&strict).sum()),int((second&strict&t.region).sum())])
for nm,c in(('strict',strict),('wide',wide)): q=twins(t,c,t.region,t.far,F); out(f'{nm} class, box minus twins, error from single stars and their twins',f1(q['diff'],q['err']))
# --- 3 the first clump test (seal 6): one free scale on each side of the strip border, no twins
r,_=table('gaia/red_clump.npz'); x=1/r.dist; y=r.p-r.bias-x; s=np.hypot(r.e,.05*x); ok=np.isfinite(np.c_[r.dist,r.AK,r.FeH,r.logg,r.Teff,r.p,r.e,r.bias,r.G,r.col,r.l,r.b]).all(1)&(r.dist>1)&(r.dist<8)&(r.AK<1)&~(r.ruwe>1.4); st=(r.l>=120)&(r.l<240)
def clump(m): a,b=soft(lambda q:(y[m]-q[0]-q[1]*x[m])/s[m],[0.,0.]); return 1e3*a[0],1e3*b[0]
def cs(m): a,b=clump(m&st),clump(m&~st); return f1(a[0]-b[0],np.hypot(a[1],b[1]))
out('first clump test, strip minus rest: stars, all',[int(ok.sum()),*cs(ok)]); out('the same, A_K below 0.15',cs(ok&(r.AK<.15))); out('the same, A_K below 0.08',cs(ok&(r.AK<.08))); out('the same, more than 10 degrees from the plane',cs(ok&(abs(r.b)>10))); out('stars without a ruwe among them; without these',[int((ok&np.isnan(r.ruwe)).sum()),int((ok&(r.ruwe<1.4)).sum()),*cs(ok&(r.ruwe<1.4))]); a,b=soft(lambda q:(y[ok]-q[0]-q[1]*st[ok]-q[2]*x[ok])/s[ok],[0.,0.,0.]); out('the same, one common scale',f1(1e3*a[1],1e3*b[1]))
# --- 4 a function fitted to one half of the binaries, tried on the other half
from step1_function import hump
H=half(t.id); pl=abs(t.b)<15
def fit(k): return least_squares(lambda p:(t.d[k]-p[0]-hump(p,t.l[k],t.b[k]))/t.s[k],[3,13,185,40,15,0],loss='soft_l1',bounds=([-20,-60,120,8,4,-15],[30,60,250,120,60,15])).x
p=fit(wide&H); far=pl&t.far; v=[]
for yy in(t.d,t.d-hump(p,t.l,t.b)): a,b=rob(yy[wide&~H&t.region],t.s[wide&~H&t.region]),rob(yy[wide&~H&far],t.s[wide&~H&far]); v.append(full(a[0]-b[0],np.hypot(a[1],b[1])))
out('function from one half: other half, box minus plane outside the strip, before and after',v)
# --- 5 wide pairs as first compared (seal 8), and what each cut on the difference does
q,_=table('gaia/pairs.npz'); w1,w2=1e3*(q.p1-q.b1),1e3*(q.p2-q.b2); y=w1-w2; s=1e3*np.hypot(q.e1,q.e2); g=np.isfinite(y+s)&(q.g1+5*np.log10(np.maximum(w1/1e3,1e-3)/100)<2.5); c1=g&(abs(y)<5*s+50); c2=c1&(abs(y)<.25*np.maximum(w1,200)+3*s); box=(abs(q.b)<15)&(q.l>=150)&(q.l<210); O=(q.l<120)|(q.l>=240)
out('pairs: all, giant bright enough, after the written cut, after the second cut',[len(y),int(g.sum()),int(c1.sum()),int(c2.sum())]); out('pairs used: in the box, outside the strip, in neither',[int((c2&box).sum()),int((c2&O).sum()),int((c2&~box&~O).sum())])
def one(m): a,b=soft(lambda z:(y[m]-z[0])/np.hypot(s[m],10),[0.]); return f1(a[0],b[0])
out('pairs, first comparison: box, everything else',[one(c2&box),one(c2&~box)])
q['s']=1.4*np.hypot(s,10); ty=tile(q)
def two(A,B,nb=300):
    h=lambda k: rob(y[k],q.s[k],it=12)[0]; a,b=np.where(A)[0],np.where(B)[0]; rng=np.random.default_rng(1); G={v:a[ty[a]==v] for v in np.unique(ty[a])}; L={v:b[ty[b]==v] for v in np.unique(ty[b])}; S=[h(np.concatenate([G[v] for v in rng.choice(list(G),len(G))]))-h(np.concatenate([L[v] for v in rng.choice(list(L),len(L))])) for _ in range(nb)]; return f1(h(a)-h(b),np.std(S))
out('pairs, final fit: box minus outside the strip',two(c2&box,c2&O)); tk=lambda k: rob(y[k],q.s[k],it=12)[0]; out('pairs, final fit, without error (errors: resampling_errors.py): only the written cut, neither cut, box minus everything else',f1(tk(c1&box)-tk(c1&O),tk(g&box)-tk(g&O),tk(c2&box)-tk(c2&~box)))
# --- 6 the first quasar prediction (seal 7): sums of the archive in cells of 15 x 5 degrees, objects within four parallax errors of the corrected zero
Q,_=table('gaia/first_quasars.npz'); lo,bo=Q.lb*15,Q.bb*5; ab=np.minimum(abs(bo),abs(bo+5))
def mean(m): W=Q.sw[m].sum(); return f1(1e3*Q.sx[m].sum()/W,1e3*np.sqrt(Q.c2[m].sum()/Q.n[m].sum()/W))+[int(Q.n[m].sum())]
A=(lo>=135)&(lo<225); out('quasars, l 135-225, |b|<20 (foretold 3 to 16)',mean(A&(ab<20))); out('quasars, l 135-225, |b|>45 (foretold below 4)',mean(A&(ab>=45))); out('quasars, l 270-90, |b| 10-20 (foretold below 4)',mean(((lo<90)|(lo>=270))&(ab>=10)&(ab<20))); C=(lo>=150)&(lo<210); out('quasars, l 150-210, |b|<10',mean(C&(ab<10))); out('quasars, l below 120 or from 240, |b|<10',mean(((lo<120)|(lo>=240))&(ab<10)))
json.dump(N,open('out/step9.json','w'),indent=1,default=float)
