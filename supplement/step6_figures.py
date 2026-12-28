"""Step 6: the two figures. Every point is a group of stars minus its twins outside longitudes 120-240 (its own group left out)."""
from contrast import *
import json
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
plt.rcParams.update({'font.family':'serif','font.serif':['STIXGeneral'],'mathtext.fontset':'stix','font.size':9,'axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6,'pdf.fonttype':42})
B,R_='#1f4e79','#b5482a'; import os; os.makedirs('figures',exist_ok=True); F_='figures/'
t=load_giants(); Wd=t.good&(t.f<.08); Ft=features(t); t['orb']=t.w*t.Kphot/t.semi_amplitude_primary; tl=1e3*t.parallax*np.log(np.maximum(t.parallax,1e-3)/t.orb)
Z=np.load('gaia/red_clump.npz'); r=T({k:Z['X'][:,i] for i,k in enumerate(Z['names'])}); _,first=np.unique(np.c_[r.dist,r.l.round(5),r.b.round(5)],axis=0,return_index=True); one=np.zeros(len(r.l),bool); one[first]=True
r['x']=1e3/r.dist; r['w']=r.p-r.bias; r['y']=1e3*r.w-r.x; r['s']=np.sqrt((1e3*r.e)**2+(.05*r.x)**2); rl=1e3*r.p-r.x
q=one&np.isfinite(np.c_[r.dist,r.AK,r.FeH,r.p,r.bias,r.Teff,r.G,r.col]).all(1)&(r.dist>1)&(r.dist<8)&(r.AK>-.05)&(r.AK<1)&~(r.ruwe>1.4)&(r.FeH>-1.5)&(r.G>=8)&(r.G<13)&(r.col>.95); Fr=np.c_[np.log(r.dist)/.2,r.G/.5,r.col/.2,abs(r.b)/6,r.FeH/.15,r.AK/.08,r.Teff/120]
far=lambda u:(u.l<120)|(u.l>=240); S=((t,Wd,Ft,tl,t.d,3.4),(r,q,Fr,rl,r.y,2.5)); rec={}
fig,ax=plt.subplots(1,2,figsize=(6.6,2.45),sharey=True,constrained_layout=True)
for a,(u,ok,FT,li,co,rad),nm in zip(ax,S,('(a) binaries: parallax from two orbits','(b) red clump stars: parallax from luminosity')):
    P=[]
    for lo in range(0,360,30):
        m=ok&(abs(u.b)<15)&(u.l>=lo)&(u.l<lo+30)
        if m.sum()<60: continue
        c=ok&far(u)&~m; x,i,j=contrast(u,FT,m,c,4,rad,li,nb=100); y,_,_=contrast(u,FT,m,c,4,rad,co,nb=100); w=u.s**-2.; z=1e3*(np.average(u.bias[i],weights=w[i])-np.average(u.bias[j].ravel(),weights=w[j].ravel())); P.append((lo+15,x['diff'],x['err'],y['diff'],y['err'],z,x['n']))
    P=np.array(P,float); rec[nm]=P.round(1).tolist(); a.axvspan(150,210,color='0.92',zorder=0); a.axhline(0,color='0.6',lw=.6); a.plot(P[:,0],P[:,5],'-',color='0.25',lw=1.3,label='published correction'); a.errorbar(P[:,0]+4,P[:,1],P[:,2],fmt='s',ms=3.6,lw=.9,mfc='white',color=R_,label='listed parallax'); a.errorbar(P[:,0]-4,P[:,3],P[:,4],fmt='o',ms=3.6,lw=.9,color=B,label='corrected parallax')
    a.set_xlim(360,0); a.set_xticks(range(0,361,60)); a.set_xlabel('galactic longitude (deg), $|b|<15^\\circ$'); a.set_title(nm,loc='left',fontsize=9)
ax[0].set_ylabel('group minus its twins ($\\mu$as)'); ax[0].legend(frameon=False,fontsize=7.8,loc='upper left',handletextpad=.4,borderaxespad=.2); ax[0].set_ylim(-26,30); fig.savefig(F_+'fig1.pdf',metadata=dict(CreationDate=None)); plt.close(fig)
# maps of the corrected parallax minus the indicator
edge=[-90,-45,-20,-10,0,10,20,45,90]; pos=lambda b: np.interp(b,edge,range(9)); fig,ax=plt.subplots(2,1,figsize=(6.6,3.3),sharex=True,constrained_layout=True); cells={}
for a,(u,ok,FT,li,co,rad),nm in zip(ax,S,('(a) binaries','(b) red clump stars')):
    L=[]
    for b0,b1 in zip(edge[:-1],edge[1:]):
        for lo in range(0,360,60 if abs(b0+b1)>100 else 30):
            hi=lo+(60 if abs(b0+b1)>100 else 30); m=ok&(u.l>=lo)&(u.l<hi)&(u.b>=b0)&(u.b<b1); y0,y1=pos(b0),pos(b1); v=e=None
            if m.sum()>=40: x,_,_=contrast(u,FT,m,ok&far(u)&~m,4,rad,co,nb=60); v,e=(float(x['diff']),x['err']) if x else (None,None)
            if v is None or e>9: a.add_patch(Rectangle((lo,y0),hi-lo,y1-y0,fc='white',ec='0.85',lw=.5)); continue
            L.append((lo,hi,b0,b1,v,e,int(m.sum()))); edgec=(lo>=150 and hi<=210 and 10<=min(abs(b0),abs(b1))<20)
            a.add_patch(Rectangle((lo,y0),hi-lo,y1-y0,fc=plt.cm.RdBu_r(.5+v/40),ec='white',lw=.5)); a.text((lo+hi)/2,(y0+y1)/2-.03,f'{v:.0f}'.replace('-0','0').replace('-','\u2212'),ha='center',va='center',fontsize=7,color='white' if abs(v)>13 else 'black',zorder=5,bbox=dict(fc=plt.cm.RdBu_r(.5+v/40),ec='none',pad=.8) if edgec else None)
    cells[nm]=L; a.add_patch(Rectangle((150,pos(-15)),60,pos(15)-pos(-15),fill=False,ec='black',lw=1.2)); [a.axvline(x,color='black',lw=.8,ls=':') for x in(120,240)]; a.set_xlim(360,0); a.set_ylim(0,8); a.set_yticks(range(9)); a.set_yticklabels([str(e).replace('-','\u2212') for e in edge],fontsize=7); a.set_ylabel('latitude (deg)'); a.set_title(nm,fontsize=9,loc='left')
ax[1].set_xticks(range(0,361,30)); ax[1].set_xlabel('galactic longitude (deg)'); sm=plt.cm.ScalarMappable(cmap='RdBu_r',norm=plt.Normalize(-20,20)); cb=fig.colorbar(sm,ax=ax,shrink=.7,pad=.02); cb.set_label('cell minus its twins ($\\mu$as)'); fig.savefig(F_+'fig2.pdf',metadata=dict(CreationDate=None)); plt.close(fig)
e=lambda k:[c[5] for c in cells[k] if abs(c[2]+c[3])<=30]; rec['cell errors within 20 deg of the plane, 10 to 90 pct']={k:[round(float(v),1) for v in np.percentile(e(k),[10,90])] for k in cells}; rec['cells']=cells
json.dump(rec,open('out/step6.json','w'),indent=1,default=float); [print(k,v) for k,v in rec.items() if k!='cells']
