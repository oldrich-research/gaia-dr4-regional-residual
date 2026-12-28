"""Region against twins with errors from whole sky tiles of 10 x 5 degrees"""
from common import *
from scipy.spatial import cKDTree
tile=lambda u:(np.floor(u.l/10)*100+np.floor((u.b+90)/5)).astype(int)
def contrast(u,FT,m1,m2,k,rad,y,wt=None,nb=200,seed=5):
    """k nearest twins with replacement; error from resampling whole tiles of 10 x 5 deg on both sides"""
    i1,i2=np.where(m1)[0],np.where(m2)[0]; D,J=cKDTree(FT[i2]).query(FT[i1],k=k); ok=D[:,-1]<rad; i,j=i1[ok],i2[J[ok]]
    if len(i)<20: return None,i,j
    ti=tile(u); rng=np.random.default_rng(seed)
    c,n=np.unique(j,return_counts=True); a=rob(y[i],u.s[i],it=15)[0]; g=lambda idx,mult: wtukey(y[idx],u.s[idx],mult); b=g(c,n); B=[]
    Ta,Tc=np.unique(ti[i]),np.unique(ti[c]); Ia={v:np.where(ti[i]==v)[0] for v in Ta}; Ic={v:np.where(ti[c]==v)[0] for v in Tc}
    for _ in range(nb):
        p=np.concatenate([Ia[v] for v in rng.choice(Ta,len(Ta))]); o=np.concatenate([Ic[v] for v in rng.choice(Tc,len(Tc))]); B.append(g(i[p],1.)-g(c[o],n[o]))
    return dict(n=len(i),of=len(i1),controls=len(c),region=round(a,1),far=round(b,1),diff=round(a-b,1),err=round(float(np.std(B)),1),full=[round(float(a-b),3),round(float(np.std(B)),3)]),i,j
def wtukey(y,s,m,it=15):
    w=m/s**2; c=np.average(y,weights=w)
    for _ in range(it): z=(y-c)/s; sc=max(1.4826*np.median(abs(z-np.median(z))),.2); u=np.where(abs(z)<4.685*sc,(1-(z/4.685/sc)**2)**2,0); c=np.average(y,weights=w*u) if u.any() else np.median(y)
    return c
