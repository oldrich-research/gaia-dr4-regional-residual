from base import *
globals().update(giants())
def matched(C,reg=R,ctrl=O,m=3,features=F,cal=4.2):
 i=np.where(C&reg)[0]; j=np.where(C&ctrl)[0]
 d,u=cKDTree(features[j]).query(features[i],k=m)
 k=d[:,-1]<cal
 return i[k],j[u[k]]
def delta(i,j,Y=y,S=s,extr=(),show=False):
 k,n=np.unique(j,return_counts=True)
 def sub(h,m):return hub(Y[h],S[h],[np.ones(len(h))]+[X[h] for X in extr],mult=m,inf=True)
 u,uu,J1,t1=sub(i,None);v,vv,J2,t2=sub(k,n)
 L=np.r_[i,k]; U=np.vstack((uu,-vv)); groups=np.unique(B[L],return_inverse=True)[1]
 sig=np.linalg.norm(U,axis=0); sky=np.array([np.linalg.norm(np.bincount(groups,weights=h)) for h in U.T])
 if show: print('level1,2',r(u),r(v),'controls unique,max reuse',len(k),n.max(),'medians',r(np.median(F[i],0)-np.median(F[j.ravel()],0)))
 return r(u-v),r(sig),r(sky),L,np.r_[t1*J1[0,0],-t2*J2[0,0]]
if __name__=='__main__':
 yr=np.abs(P/365.25-1)<.15; hy=np.abs(P/182.625-1)<.15
 for label,C in [('dark',D),('wide',W),('velocity',good&(fK<.03)),('held',M),('held disjoint',M&~D),('dark bright',D&bright),('wide bright',W&bright),('d non alias',D&~(yr|hy)),('w non alias',W&~(yr|hy)),('w yr',W&yr),('w hy',W&hy),('dark strong',D&(da/a<.05)&(dK/K<.05)),('wide strong',W&(da/a<.05)&(dK/K<.05)),('deep',W&(p<.4)),('near dark',D&(p>1)),('near wide',W&(p>1)),('w strong pi',W&(pi/dp>30)),('w vstrong pi',W&(pi/dp>50)),('w away cut',W&(pi/dp>1.5*np.maximum(15,700/P**(2/3)))&(rel<.09)),('w blue',W&(c<1.35)),('w red',W&(c>=1.9)),('dark low f',D&(fK<.015)),('8-9',W&(g>=8)&(g<9)),('g13+',W&(g>=13)),('long',W&(P>500)&(P<1500)),('short',W&(P<500))]:
  i1,j1=matched(C)
  print(label,(R&C).sum(),len(i1),*delta(i1,j1,show=label=='dark')[:3])
 for label,C in [('dark',D),('wide',W),('held',M)]:
  i1,j1=matched(C)
  for ex in [[p],[1/A],[p,1/A,p/K]]:
   print(label,'offset terms',*delta(i1,j1,extr=ex)[:3])
  for desc,Y in [('raw',1000*(pi-po)),('recipe',1000*z),('log',p*1000*np.log(p/po))]: print(label,desc,*delta(i1,j1,Y)[:3])
  for ctrl in [O&(abs(b)<15),((l>=330)|(l<30))&(abs(b)<15)]:
   ii,jj=matched(C,ctrl=ctrl); print(label,'plane control',len(ii),*delta(ii,jj)[:3])
  print(label,'all-sky',r(hub(y[C],s[C])),r(hub(y[C],s[C],blocks=B[C])))
  for Z in [M,M&~D,M&~D&~(yr|hy)] if label=='held' else []:
   print('whole strip',Z.sum(),(Z&~O).sum(),r(hub(y[Z],s[Z],[np.ones(Z.sum()),1.-O[Z]])),r(hub(y[Z],s[Z],[np.ones(Z.sum()),1.-O[Z]],B[Z])))
 print('count dark K DR4 filter',(D&(pi/dp<700/P**(2/3))).sum())
 print('delta archive filter raw phot K', (D&((K*po/pi<.5*K-5.8)|(.4*K*po/pi-12>K))).sum())
 print('light cut',r(np.percentile(K[D&R],[5,50,95])),r(np.percentile(A[D&R],[5,50,95])))
 print('dark G outside', (D&~bright).sum(),(W&~bright).sum())
 print('K and neutral', (D&M).sum(),(D&M&R).sum())
 print('same ASA')
 ag=load('single_star_parallax')
 ids=np.argsort(t.source_id); ix=ids[np.searchsorted(t.source_id[ids],ag.source_id)]
 assert np.all(t.source_id[ix]==ag.source_id)
 for sel in (R[ix],O[ix],R[ix]&~(yr|hy)[ix]):
  for S in (np.maximum(ag.parallax_error,dp[ix])*1e3,s[ix]):
   print(sel.sum(),r(hub(1e3*(ag.parallax-pi[ix])[sel],S[sel])),r(hub(1e3*(ag.parallax-z[ix]-po[ix])[sel],S[sel])))
