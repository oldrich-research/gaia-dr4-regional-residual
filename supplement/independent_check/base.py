import numpy as np
from types import SimpleNamespace
from scipy.spatial import cKDTree
from scipy.special import eval_legendre, j0
from scipy.stats import norm
path='../gaia/'
def load(file):
 z=np.load(path+file+'.npz')
 return SimpleNamespace(**(dict(zip(z['names'],z['X'].astype(float).T)) if 'names' in z else {}),**{k:z[k] for k in z.files if k not in ['names','X']})
def hump(l,b,A=19.8,L=182.5,w=39.4,v=15.2,B=-.5):
 return A*np.exp(-.5*(((l-L+180)%360-180)**2/w**2+(b-B)**2/v**2))
def hub(y,s,xx=None,blocks=None,cut=1.5,mult=None,inf=False):
 X=np.ones((len(s),1)) if xx is None else np.asarray(xx).T
 wt=1/s**2 if mult is None else mult/s**2
 w=wt
 for _ in range(25):
  V=np.linalg.inv((X.T*w)@X); t=V@(X.T@(w*y))
  r=(y-X@t)/s; w=wt/np.maximum(1,abs(r)/cut)
 J=np.linalg.inv((X.T*(wt*(abs(r)<cut)))@X)
 U=(X@J)*(w*s*r)[:,None]
 if inf: return t,U,J,wt*(abs(r)<cut)
 if blocks is not None:
  _,k=np.unique(blocks,return_inverse=True)
  U=np.array([np.bincount(k,weights=u) for u in U.T]).T
 return t,np.linalg.norm(U,axis=0)
def r(x):return np.round(x,3)
def giants():
 t=load('giants')
 P,dP,e,de,a,da,inc,di,pi,dp,K,dK,nr,na,g,c,be,z,l,b,nu=list(vars(t).values())[:21]
 with np.errstate(all='ignore'):
  i=np.deg2rad(inc); si=np.sin(i); T=P*86400
  A=K*T*np.sqrt(1-e*e)/(2*np.pi*si*149597870.7)
  p=pi-z; po=a/A; y=(p-po)*1000
  rel=np.sqrt((da/a)**2+(dK/K)**2+(np.deg2rad(di)/np.tan(i))**2+(dP/P)**2+(de*e/(1-e*e))**2)
  fK=(P*1.0361e-7)*(K*np.sqrt(1-e*e)/si)**3
  f=fK*(po/p*29.7846918/(2*np.pi*149597870.7/(365.25*86400)))**1.5
  mg=g+5*np.log10(p/100)
  good=(pi/dp>15)&(rel<.12)&(da/a<.125)&(dK/K<.125)&(nr>0)&(na>0)&(abs(inc-90)<62)&(de<.1)&(mg<2)&(c>.95)
  s=np.sqrt((p*rel*1000)**2+(dp*1000)**2+15**2)
  R=(l>=150)&(l<210)&(abs(b)<15); O=(l<120)|(l>=240)
  D=good&(f<.03); W=good&(f<.08); M=good&(fK>=.03)&(fK<.08)
  bright=(g>=8)&(g<13)
  F=np.array([g/.55,c/.28,np.log(p)/.22,np.log(P)/.45,e/.25,np.log(nr)/.4,np.log(na)/.4,be/11, abs(np.cos(i))/.26,np.log(dK/K)/.5,np.log(da/a)/.5]).T
  B=(l//10)*100+((b+90)//5)
 return locals()
if __name__=='__main__':
 globals().update(giants())
 for C in (D,W,M):
  print(C.sum(),(C&R).sum(),(C&R&bright).sum(),np.percentile(p[C&R],[1,5,50,95]),(C&R&(p<=.25)).sum())
 q=load('pairs')
 for k in [q.p1==q.p2,q.e1==q.e2,np.isfinite(q.p1),q.p1>0]: print('pairs',len(k),k.sum())
 print('pairs diff',np.nanpercentile((q.p1-q.p2)/np.hypot(q.e1,q.e2),[0,1,5,25,50,75,95,99,100]))
 print('pairs sep',np.nanpercentile(q.sep,[0,10,50,90,100]))
 print('ids',len(t.source_id),len(np.unique(t.source_id)))
