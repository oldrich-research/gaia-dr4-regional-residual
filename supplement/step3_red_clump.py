"""Step 3: the red clump stars and the binaries of the same bright sky, region against the rest, before and after subtracting the function of the orbital residual.
gaia/red_clump.npz comes from a join that took DR3 star numbers for DR4 numbers; the right join and its effect (0.8 +- 2.9 for 0.6 +- 2.9) are in queries.txt"""
from common import *
import json
from scipy.spatial import cKDTree
from contrast import *
from step1_function import hump as H_
N={}
def out(k,v): v={a:float(b) if a in('region','far','diff') else b for a,b in v.items()} if isinstance(v,dict) else v; N[k]=v; print(k,v,flush=True)
f1=lambda *x:[round(float(v),1) for v in x]
Z=np.load('gaia/red_clump.npz'); r=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); t=load_giants(); H=json.load(open('out/step1.json')); hump=lambda l,b: H_(H,l,b)
_,first=np.unique(np.c_[r.dist,r.l.round(5),r.b.round(5)],axis=0,return_index=True); one=np.zeros(len(r.l),bool); one[first]=True
r['x']=1e3/r.dist; r['w']=r.p-r.bias; r['y']=1e3*r.w-r.x; r['s']=np.sqrt((1e3*r.e)**2+(.05*r.x)**2)
q=one&np.isfinite(np.c_[r.dist,r.AK,r.FeH,r.p,r.bias,r.Teff,r.G,r.col]).all(1)&(r.dist>1)&(r.dist<8)&(r.AK>-.05)&(r.AK<1)&~(r.ruwe>1.4)&(r.FeH>-1.5)&(r.G>=8)&(r.G<13)&(r.col>.95)
reg=lambda u:(u.l>=150)&(u.l<210)&(abs(u.b)<15); far=lambda u:(u.l<120)|(u.l>=240)
FR=np.c_[np.log(r.dist)/.2,r.G/.5,r.col/.2,abs(r.b)/6,r.FeH/.15,r.AK/.08,r.Teff/120]
for lab,m in(('all',q),('A_K<0.15',q&(r.AK<.15)),('p>0.6 mas',q&(r.x>600)),('p<0.6 mas',q&(r.x<=600)),('8<=G<11.5',q&(r.G<11.5)),('G 11.5-13',q&(r.G>=11.5))):
    a,i,j=contrast(r,FR,m&reg(r),m&far(r),4,2.5,r.y); out('clump twins, corrected, '+lab,a)
    if lab in('all','A_K<0.15'):
        raw=1e3*r.p-r.x; b,_,_=contrast(r,FR,m&reg(r),m&far(r),4,2.5,raw); out('clump twins, listed, '+lab,b); b,_,_=contrast(r,FR,m&reg(r),m&far(r),4,2.5,r.y-hump(r.l,r.b)); out('clump twins, after the function, '+lab,b)
    if lab=='all': ti,tj=i,j; print('medians of the targets: distance, G, colour, [Fe/H], A_K',f1(1),[round(float(np.median(r[k][i])),2) for k in('dist','G','col','FeH','AK','Teff')],'twins',[round(float(np.median(r[k][j.ravel()])),2) for k in('dist','G','col','FeH','AK','Teff')])
# what a wrong distance scale would do
x=np.median(r.x[ti]); out('median 1/d of the clump targets, uas',f1(x)); 
# route 2: one regression over the whole sky: region box + scale + metals, dust, temperature, colour as fractional errors of the clump distance
sel=q&(reg(r)|far(r)); u=lambda v:v[sel]; X=u(r.x); cols=[np.ones(sel.sum()),u(reg(r)).astype(float),X,X*u(r.FeH),X*u(r.FeH)**2,X*u(r.AK),X*(u(r.Teff)-4850)/200,X*(u(r.logg)-2.5)]
g=rob(u(r.y),u(r.s),np.array(cols).T); out('clump regression: box',f1(g[0][1],g[1][1])); g=rob(u(r.y)-hump(u(r.l),u(r.b)),u(r.s),np.array(cols).T); out('clump regression after the function: box',f1(g[0][1],g[1][1]))
g=rob(u(r.y),u(r.s),np.array(cols[:3]).T); out('clump regression, scale only: box',f1(g[0][1],g[1][1]))
# route 3: binaries weighted to the clump targets in sky, magnitude, colour and distance
W=t.good&(t.f<.08)&(t.phot_g_mean_mag>=8)&(t.phot_g_mean_mag<13); G=lambda u,d,g,c:np.c_[np.log(d)/.2,g/.5,c/.2,u.b/5,u.l/12]
gt=G(t,1/np.maximum(t.w,1e-3),t.phot_g_mean_mag,t.bp_rp); gr=G(r,r.dist,r.G,r.col); w1=np.where(W&reg(t))[0]; D,J=cKDTree(gt[w1]).query(gr[ti],k=3); ok=D[:,-1]<2.2; out('clump targets with three binaries near in sky, brightness, colour, distance',[int(ok.sum()),len(ti)])
tw,n=np.unique(w1[J[ok]],return_counts=True); out('binaries used',len(tw)); m=np.zeros(len(t.l),bool); m[tw]=True; rm=np.zeros(len(r.l),bool); rm[ti[ok]]=True; F=features(t); L=W&far(t); mult=np.zeros(len(t.l)); mult[tw]=n
orb=t.w*t.Kphot/t.semi_amplitude_primary
for lab,yy,yr in(('listed',1e3*t.parallax*np.log(np.maximum(t.parallax,1e-3)/orb),1e3*r.p-r.x),('corrected',t.d,r.y),('after the function',t.d-hump(t.l,t.b),r.y-hump(r.l,r.b))):
    a,i,j=contrast(t,F,m,L,4,3.4,yy); out(f'common sky, binaries, {lab}',a); b,_,_=contrast(r,FR,rm,q&far(r),4,2.5,yr); out(f'common sky, clump, {lab}',b)
    # the same with each binary counted as often as a clump star chose it
    s_=wtukey(yy[i],t.s[i],mult[i]); c,nn=np.unique(j,return_counts=True); mc=np.zeros(len(t.l)); np.add.at(mc,j.ravel(),np.repeat(mult[i],4)); c=np.where(mc>0)[0]; out(f'common sky, binaries weighted to the clump, {lab}',f1(s_-wtukey(yy[c],t.s[c],mc[c])))
# the two tracers side by side in four quarters of the box
Wb=t.good&(t.f<.08)&(t.phot_g_mean_mag>=8)&(t.phot_g_mean_mag<13)
for nm,z in(('north',lambda u:u.b>0),('south',lambda u:u.b<=0),('l 150-180',lambda u:u.l<180),('l 180-210',lambda u:u.l>=180),('field 13: l 172-189, b -22 to -10',None)):
    A=(lambda u:(u.l>=172)&(u.l<189)&(u.b>-22)&(u.b<-10)) if z is None else (lambda u,z=z: reg(u)&z(u))
    a,_,_=contrast(t,F,Wb&A(t),Wb&far(t),4,3.4,t.d); b,_,_=contrast(r,FR,q&A(r),q&far(r),4,2.5,r.y); out('binaries, corrected, '+nm,a); out('clump, corrected, '+nm,b)
for nm,A in((f'|b| {b0}-{b1}',(lambda u,b0=b0,b1=b1:(u.l>=150)&(u.l<210)&(abs(u.b)>=b0)&(abs(u.b)<b1))) for b0,b1 in((0,5),(5,10),(10,15),(5,15))):
    a,_,_=contrast(t,F,Wb&A(t),Wb&far(t),4,3.4,t.d); b,_,_=contrast(r,FR,q&A(r),q&far(r),4,2.5,r.y); out('binaries, corrected, '+nm,a); out('clump, corrected, '+nm,b)
A=lambda u:(u.l>=150)&(u.l<180)&(abs(u.b)<10); a,_,_=contrast(t,F,Wb&A(t),Wb&far(t),4,3.4,t.d); b,_,_=contrast(r,FR,q&A(r),q&far(r),4,2.5,r.y); out('binaries, corrected, l 150-180, |b|<10',a); out('clump, corrected, l 150-180, |b|<10',b)
A=lambda u:(u.l>=172)&(u.l<189)&(u.b>-22)&(u.b<-10)&reg(u); b,_,_=contrast(r,FR,q&A(r),q&far(r),4,2.5,r.y); out('clump, corrected, part of the field 13 rectangle inside the box',b); out('clump stars that pass the cuts, of these neither in the box nor far',[int(q.sum()),int((q&~reg(r)&~far(r)).sum())])
A=lambda u: reg(u)&~((u.l<180)&(abs(u.b)<10)); a,_,_=contrast(t,F,Wb&A(t),Wb&far(t),4,3.4,t.d); b,_,_=contrast(r,FR,q&A(r),q&far(r),4,2.5,r.y); out('binaries, corrected, rest of the box',a); out('clump, corrected, rest of the box',b)
out('published bias, clump, box minus twins',round(float(1e3*(np.average(r.bias[ti],weights=r.s[ti]**-2)-np.average(r.bias[tj].ravel(),weights=r.s[tj].ravel()**-2))),1))
json.dump(N,open('out/step3.json','w'),indent=1,default=float)
