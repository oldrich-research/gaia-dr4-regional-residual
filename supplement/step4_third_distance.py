"""Step 4: a third distance. Giants whose oscillations give the radius (K2), with 2MASS K magnitude: corrected parallax minus 1/distance, box against twins in other fields"""
from common import *
import json
from contrast import *
from step1_function import hump as H_
N={}
def out(k,v): v={a:float(b) if a in('region','far','diff') else b for a,b in v.items()} if isinstance(v,dict) else v; N[k]=v; print(k,v,flush=True)
Z=np.load('gaia/seismic.npz'); q=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); H=json.load(open('out/step1.json')); hump=lambda l,b: H_(H,l,b)
ok=np.isfinite(np.c_[q.R,q.eR,q.Teff,q.FeH,q.J,q.K,q.p,q.bias,q.G,q.col]).all(1)&(q.eR/q.R<.12)&~(q.ruwe>1.4)&(q.R>4)&(q.R<35)&(q.Teff>4000)&(q.Teff<5400)
# dust from the colour excess in J-K: intrinsic colour from temperature and metals of the stars far from the plane
jk=q.J-q.K; x=(q.Teff-4800)/300; A=np.c_[np.ones(len(x)),x,x*x,q.FeH,q.FeH*x]; z=ok&(abs(q.b)>45); c=rob(jk[z],np.full(z.sum(),.03),A[z])[0]; q['AK']=.528*(jk-A@c)
MK=lambda R,T_: 4.74-5*np.log10(R)-10*np.log10(T_/5772)-(2.33-8.5*np.log10(T_/4800)*1.0)   # adopted K-band model at fixed radius: flux proportional to T^0.6; the zero point cancels against the twins
far=(q.l<120)|(q.l>=240); box=(q.l>=150)&(q.l<210)&(abs(q.b)<15)
def build(R,eR,AK,name):
    d=10**((q.K-AK-MK(R,q.Teff)-10)/5); z=ok&far; lp=np.log(np.maximum(q.p-q.bias,.02)*d); d=d*np.exp(-rob(lp[z],np.hypot(q.e/np.maximum(q.p,.05),.05)[z])[0]); q['x']=1e3/d;   # zero point of the K scale: set by the fields outside l 120-240, only differences count
    q['s']=np.sqrt((1e3*q.e)**2+(q.x*np.hypot(eR/R,.025))**2); q['y']=1e3*(q.p-q.bias)-q.x; return d
def feat(d): return np.c_[np.log(d)/.25,q.K/.6,q.Teff/110,q.FeH/.15,q.logg/.18,q.evol/.7]
for name,R,eR,AK in(('main',q.R,q.eR,q.AK),('no dust correction',q.R,q.eR,0*q.AK),('dust as measured, 20 per cent steeper',q.R,q.eR,1.2*q.AK)):
    d=build(R,eR,AK,name); F=feat(d); g=ok&(q.x>150)&(q.x<3000)
    a,i,j=contrast(q,F,g&box,g&far,4,2.8,q.y); out(f'seismic, box minus twins, {name}',a); out(f'function averaged over these stars, {name}',round(float(np.average(hump(q.l[i],q.b[i]),weights=1/q.s[i]**2)),1))
    if name=='main':
        print('medians box, twins',[(k,round(float(np.median(q[k][i])),2),round(float(np.median(q[k][j.ravel()])),2)) for k in('x','K','G','Teff','FeH','logg','AK','M','e')])
        b,_,_=contrast(q,F,g&box,g&far,4,2.8,1e3*q.p-q.x); out('seismic, listed parallaxes, box minus twins',b)
        t=load_giants(); W=t.good&(t.f<.08); near=(t.l>=172)&(t.l<189)&(t.b<-10)&(t.b>-22); a_,_,_=contrast(t,features(t),W&near,W&t.far,4,3.4,t.d); out('binaries on the same field (l 172-189, b -22 to -10) minus twins',a_); a_,_,_=contrast(t,features(t),W&near&t.region,W&t.far,4,3.4,t.d); out('binaries, part of that rectangle inside the box',a_); v=g&box; out('seismic targets: longitude and latitude from, to, sky tiles',[round(float(x),1) for x in(q.l[v].min(),q.l[v].max(),q.b[v].min(),q.b[v].max())]+[len(np.unique(tile(q)[v]))])
        a_,_,_=contrast(q,F,g&box&(q.G<13),g&far&(q.G<13),4,2.8,q.y); out('seismic, box minus twins, G<13',a_)
        a_,_,_=contrast(q,np.c_[F,q.M/.25,q.aM/.06],g&box,g&far,4,3.4,q.y); out('seismic, box minus twins, mass and alpha matched too',a_)
        # one regression with free scale, temperature, metals, dust: box
        s=g&(box|far); X=q.x[s]; M=np.c_[np.ones(s.sum()),box[s],X,X*x[s],X*q.FeH[s],X*q.AK[s],X*(q.logg[s]-2.5),X*(q.evol[s]==1)]; r=rob(q.y[s],q.s[s],M); out('regression, box',[round(float(r[0][1]),1),round(float(r[1][1]),1)])
        for e_,n in((0,'first ascent'),(1,'clump')): m=g&(q.evol==e_); a,_,_=contrast(q,F,m&box,m&far,4,2.8,q.y); out(f'seismic, box minus twins, {n}',a)
        m4=g&(q.camp==4); a,i,_=contrast(q,F,m4,g&far,4,2.8,q.y); out('field 4 (l 171, b -26) minus twins',a); out('function there',round(float(np.mean(hump(q.l[i],q.b[i]))),1))
        # every field outside l 120-240 against the other fields: what a single field can be off by
        C={}
        for k in sorted(set(q.camp[g&far].astype(int))):
            m=g&far&(q.camp==k)
            if m.sum()<80: continue
            a,_,_=contrast(q,F,m,g&far&(q.camp!=k),4,2.8,q.y); C[k]=(a['full'][0],a['full'][1],a['n'])
        # version 2: the smaller fields that the limit of 80 stars leaves out, and the match without the evolutionary state, which the rule did not name
        n_=[int((g&far&(q.camp==k)).sum()) for k in sorted(set(q.camp[g&far].astype(int)))]; out('eligible stars per field outside l 120-240',dict(zip(map(str,sorted(set(q.camp[g&far].astype(int)))),n_)))
        m=g&far&(q.camp==8); a_,_,_=contrast(q,F,m,g&far&(q.camp!=8),4,2.8,q.y); out('field 8 against the others',a_); v=[x[0] for x in C.values()]+[a_['full'][0]]; sd=float(np.std(v,ddof=1)); to=(N['seismic, box minus twins, main']['full'][1]**2+sd**2)**.5; M_=N['seismic, box minus twins, main']['full'][0]; fu=N['function averaged over these stars, main']
        out('scatter of the fields with field 8, total error, distance from the point and from 11 and from 0 in total errors',[round(float(x),2) for x in(sd,to,(fu-M_)/to,(11-M_)/to,M_/to)])
        a_,_,_=contrast(q,F[:,:5],g&box,g&far,4,2.8,q.y); out('seismic, box minus twins, evolutionary state not matched',a_); out('catalogue entries in the box, without a parallax, used',[int(box.sum()),int((box&~np.isfinite(q.p)).sum()),int((g&box).sum())])
        out('single fields against the others',{str(k):v for k,v in C.items()}); v=np.array([[a,b] for a,b,_ in C.values()]); out('scatter of the fields: seen, expected from star noise',[round(float(np.std(v[:,0],ddof=1)),1),round(float(np.sqrt((v[:,1]**2).mean())),1)])
json.dump(N,open('out/step4.json','w'),indent=1,default=float)
