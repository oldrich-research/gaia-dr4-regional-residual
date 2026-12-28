"""Step 2: the binaries: advance prediction, listed against corrected parallaxes on the same twins, dependence on parallax, second velocities without ESA's exclusion list, pairs, spatial error model, wide sky checks"""
from contrast import *
import json
from scipy.optimize import least_squares
from scipy.special import eval_legendre,j0
N={}
def out(k,v): N[k]=v; print(k,v,flush=True)
f1=lambda *x:[round(float(v),1) for v in x]
t=load_giants(); F=features(t); dark=t.good&(t.f<.03); wide=t.good&(t.f<.08); reg,far=t.region,t.far; strip=(t.l>=120)&(t.l<240)
t['orb']=t.w*t.Kphot/t.semi_amplitude_primary                              # parallax forced by the two orbits, mas
listed=1e3*t.parallax*np.log(np.maximum(t.parallax,1e-3)/t.orb)
# --- 1 the advance prediction with its own cuts (written down before the class was looked at against longitude)
inc=t.inclination; ti=np.tan(np.radians(inc)); s0=np.sqrt(t.ra**2+(t.parallax_error/t.parallax)**2+(np.radians(t.inclination_error)/ti)**2+t.rk**2+(t.period_error/t.period)**2)
fg=np.sqrt(t.fK*(t.semi_major_axis/t.w)**3/(t.period/365.25)**2); k0=(t.ra<=.1)&(t.rk<=.1)&(t.parallax/t.parallax_error>=20)&(abs(inc-90)<=60)&(np.nan_to_num(t.eccentricity_error)<.1)&(s0<.12)
def soft(k):
    y=np.log(t.orb[k]/t.w[k]); e=np.hypot(s0[k],.03); q=least_squares(lambda r:(y-np.log1p(r[0]/t.w[k]))/e,[0.],loss='soft_l1'); return -1e3*q.x[0],1e3/np.linalg.norm(q.jac)
first=k0&(fg<.03); second=k0&(fg>=.03)&(fg<.08); out('stars: first class, disjoint second class',[int(first.sum()),int(second.sum())])
a,b=soft(second&strip),soft(second&~strip); out('advance prediction, second class, 120-240 minus rest, all latitudes',f1(a[0]-b[0],np.hypot(a[1],b[1])))
a,b=soft(second&strip&~reg),soft(second&~strip); out('the same without the box',f1(a[0]-b[0],np.hypot(a[1],b[1])))
# --- 2 listed, bias, corrected on the same twins
tab={}
for nm,c in(('dark',dark),('wide',wide),('wide, G 8-13',wide&(t.phot_g_mean_mag>=8)&(t.phot_g_mean_mag<13)),('dark, f from velocity alone',t.good&(t.fK<.03)),('second class within the box',second)):
    a,i,j=contrast(t,F,c&reg,c&far,4,3.4,t.d); b,_,_=contrast(t,F,c&reg,c&far,4,3.4,listed); z=1e3*(np.average(t.bias[i],weights=t.s[i]**-2)-np.average(t.bias[j].ravel(),weights=t.s[j].ravel()**-2)); out(f'{nm}: corrected',a); out(f'{nm}: listed',b); out(f'{nm}: published bias, box minus twins',round(float(z),1))
    if nm in('dark','wide'): tab[nm]=(i,j)
a=rob(listed[dark],t.s[dark]); b=rob(t.d[dark],t.s[dark]); out('stars: dark class, wide class',[int(dark.sum()),int(wide.sum())]); out('all sky dark class: listed, corrected',[f1(a[0],a[1]),f1(b[0],b[1])])
P=abs(t.period-365.25)/365.25<.15; Q=abs(t.period-182.625)/182.625<.15
a,_,_=contrast(t,F,wide&reg&~P&~Q,wide&far&~P&~Q,4,3.4,t.d); out('wide without periods near one year and half a year',a)
# --- 3 dependence on parallax: slope in the box minus slope in the twins; a pure scale error c gives c*p, zero at p=0
for nm in('dark','wide'):
    i,j=tab[nm]; jj=j.ravel(); fit=lambda k: rob(t.d[k],t.s[k],np.c_[np.ones(len(k)),t.w[k]-.8]); a,b=fit(i),fit(jj); rng=np.random.default_rng(2); B=[]
    for _ in range(200): q=rng.integers(0,len(i),len(i)); B.append(fit(i[q])[0]-fit(j[q].ravel())[0])
    out(f'{nm}: contrast at 0.8 mas and slope per mas',[f1(*(a[0]-b[0])),f1(*np.std(B,axis=0))])
    for lo,hi in((0,.6),(.6,1),(1,9)): c=(dark if nm=='dark' else wide)&(t.w>=lo)&(t.w<hi); a_,_,_=contrast(t,F,c&reg,c&far,4,3.4,t.d); out(f'{nm}: parallax {lo}-{hi}',a_)
# --- 4 second velocity analysis without the stars on ESA's exclusion list
Z=np.load('gaia/second_velocity.npz'); I={int(v):n for n,v in enumerate(t.id)}; h=np.array([I[int(v)] for v in Z['source_id']]); bad=np.isin(t.id,np.load('gaia/exclusion_list.npy')); K2=np.full(len(t.l),np.nan); e2=K2.copy(); K2[h],e2[h]=Z['K'].T
with np.errstate(all='ignore'):
    rk2=e2/K2; rel2=np.sqrt(t.rel**2-t.rk**2+rk2**2); d2=1e3*t.w*np.log(K2/t.Kphot); f2=t.f*(K2/t.semi_amplitude_primary)**1.5; g2=(t.MG<2)&(t.bp_rp>.95)&(rel2<.12)&(t.ra<1/8)&(rk2<1/8)&(t.parallax/t.parallax_error>15)&(abs(inc-90)<62)&(t.eccentricity_error<.1)&(t.rv_n_good_obs_primary>0)&(t.astrometric_n_good_obs_al>0)&(f2<.08)
u=T(t); u['s']=1e3*np.sqrt((t.w*rel2)**2+t.parallax_error**2+(.03*t.w)**2); u['rk']=np.where(rk2>0,rk2,.05); F2=features(u); u['s']=np.nan_to_num(u.s,nan=1e6)
for nm,k in(('all',g2),('without the exclusion list',g2&~bad)): a,i,_=contrast(u,F2,k&reg,k&far,4,3.4,np.nan_to_num(d2)); out('second velocities, wide, '+nm,a)
out('second velocities in the box, of these on the list',[int((g2&reg).sum()),int((g2&reg&bad).sum())])
# --- 5 pairs
Z=np.load('gaia/pairs.npz'); w=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); p1,p2=1e3*(w.p1-w.b1),1e3*(w.p2-w.b2); y=p1-p2; s=1e3*np.hypot(w.e1,w.e2); MG=w.g1+5*np.log10(np.maximum(p1/1e3,1e-3)/100); ok=np.isfinite(y+s)&(MG<2.5)&(abs(y)<np.minimum(5*s+50,.25*np.maximum(p1,200)+3*s)); w['s']=np.hypot(s,10)*1.4
R=(abs(w.b)<15)&(w.l>=150)&(w.l<210); O=(w.l<120)|(w.l>=240); ty=tile(w); out('pairs: separation from, to (arcsec)',[round(float(v),2) for v in(w.sep[ok].min()/1e3,w.sep[ok].max()/1e3)])
def two(y,s,A,B,key,nb=300):
    g=lambda k: rob(y[k],s[k],it=12)[0]; a,b=np.where(A)[0],np.where(B)[0]; rng=np.random.default_rng(1); G={v:a[key[a]==v] for v in np.unique(key[a])}; H={v:b[key[b]==v] for v in np.unique(key[b])}; ka,kb=list(G),list(H)
    S=[g(np.concatenate([G[v] for v in rng.choice(ka,len(ka))]))-g(np.concatenate([H[v] for v in rng.choice(kb,len(kb))])) for _ in range(nb)]; return [round(float(g(a)-g(b)),1),round(float(np.std(S)),1),len(a)]
for nm,k in(('all',ok),('companion G 13-16',ok&(w.g2>=13)&(w.g2<16)),('companion G 16-17',ok&(w.g2>=16)&(w.g2<17))): out('pairs, giant minus companion, box minus far, '+nm,two(y,w.s,k&R,k&O,ty))
# --- 6 what the published error model allows for the dark-class contrast (its Eqs. 26, E.4 to E.8, E.14), weights of the twins included
i,j=tab['dark']; c,n=np.unique(j,return_counts=True); W1=t.s[i]**-2.; W2=n*t.s[c]**-2.; ids=np.r_[i,c]; h=np.r_[W1/W1.sum(),-W2/W2.sum()]; lb=np.radians(t.l[ids]),np.radians(t.b[ids]); V=np.c_[np.cos(lb[1])*np.cos(lb[0]),np.cos(lb[1])*np.sin(lb[0]),np.sin(lb[1])]; G=t.phot_g_mean_mag[ids]; be=abs(t.ecl_lat[ids])<45
sa=h*np.sqrt(np.where(be,1.4,.1)*np.sqrt(121+10**(1.4*(G-17.96)))); sb=h*np.sqrt(np.where(be,2.5,1.)*np.sqrt(9+10**(1.4*(G-17.9)))); v=0.
for q in range(0,len(ids),200): z=slice(q,q+200); C=np.clip(V[z]@V.T,-1,1); th=np.degrees(np.arccos(C)); v+=sa[z]@(.12*eval_legendre(4,C)+.18*eval_legendre(5,C)+.7*eval_legendre(9,C)*np.exp(-th/20))@sa+sb[z]@(j0(6.37*th)*np.exp(-th/10))@sb
out('published error model for the dark contrast, rms',round(float(np.sqrt(v)),1))
Z=np.load('gaia/single_star_parallax.npz'); kk=np.array([I[int(v)] for v in Z['source_id']]); dd=1e3*(Z['parallax']-t.parallax[kk]); ss=np.hypot(1e3*np.maximum(Z['parallax_error'],t.parallax_error[kk]),5); m=reg[kk]; a=rob(dd[m],ss[m]); out('single-star minus orbit-model parallax, box',[round(float(a[0]),1),round(float(a[1]),1),int(m.sum())]); out('the same star by star: median size, number above 10',[round(float(np.median(abs(dd[m]))),1),int((abs(dd[m])>10).sum())])
sh=(abs(t.b)<15)&(t.l>=155)&(t.l<215); a_,_,_=contrast(t,F,dark&sh,dark&far,4,3.4,t.d); out('dark class, the box moved by 5 degrees to larger longitude',a_); sh=(abs(t.b)<15)&(t.l>=145)&(t.l<205); a_,_,_=contrast(t,F,dark&sh,dark&far,4,3.4,t.d); out('dark class, the box moved by 5 degrees to smaller longitude',a_)
d=dark&reg; med=lambda x: float(np.median(x[d])); out('dark class in the box: median parallax (mas), K (km/s), a (mas), brighter than 8, fainter than 13',[round(med(t.w),2),round(med(t.semi_amplitude_primary),2),round(med(t.semi_major_axis),3),int((d&(t.phot_g_mean_mag<8)).sum()),int((d&(t.phot_g_mean_mag>=13)).sum())])
json.dump(N,open('out/step2.json','w'),indent=1,default=float)
