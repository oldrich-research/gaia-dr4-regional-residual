"""Inputs, estimator and functions shared by all steps. Unit of every parallax difference: microarcseconds (uas)."""
import os; os.environ.setdefault('OPENBLAS_NUM_THREADS','1')
import numpy as np
A_V=29.7846918            # adopted approximation to 2 pi au / (365.25 d) in km/s; 18.9 ppm low
class T(dict): __getattr__=dict.__getitem__
def load_giants():
    Z=np.load('gaia/giants.npz'); X=Z['X'].astype(float); c={k:X[:,i] for i,k in enumerate(Z['names'])}; t=T(c); t['id']=Z['source_id']; return derive(t)
def derive(t):
    P=t.period/365.25; e=t.eccentricity; inc=np.radians(t.inclination); si=abs(np.sin(inc)); t['w']=t.parallax-t.bias
    t['Kphot']=A_V*t.semi_major_axis/t.w*si/(P*np.sqrt(1-e*e)); t['ra']=t.semi_major_axis_error/t.semi_major_axis; t['rk']=t.semi_amplitude_primary_error/t.semi_amplitude_primary
    ee=np.nan_to_num(t.eccentricity_error,nan=.05); t['rel']=np.sqrt(t.ra**2+t.rk**2+(np.radians(t.inclination_error)/np.tan(inc))**2+(t.period_error/t.period)**2+(e*ee/(1-e*e))**2)
    t['d']=1e3*t.w*np.log(t.semi_amplitude_primary/t.Kphot)                   # corrected parallax times log(corrected / orbital parallax), Eq. 1 of the paper
    t['dlin']=1e3*t.w*(1-t.Kphot/t.semi_amplitude_primary)                    # same without the logarithm (biased by the noise of K)
    t['s']=1e3*np.sqrt((t.w*t.rel)**2+t.parallax_error**2+(.03*t.w)**2)
    t['fK']=1.0361e-7*t.semi_amplitude_primary**3*t.period*(1-e*e)**1.5/si**3; t['f']=t.fK*(t.Kphot/t.semi_amplitude_primary)**1.5  # neutral: geometric mean of the two amplitudes, so that the cut does not prefer an error of either side
    t['MG']=t.phot_g_mean_mag+5*np.log10(np.maximum(t.w,1e-3)/100)
    t['good']=(t.MG<2)&(t.bp_rp>.95)&(t.rel<.12)&(t.ra<1/8)&(t.rk<1/8)&(t.parallax/t.parallax_error>15)&(abs(t.inclination-90)<62)&(np.nan_to_num(t.eccentricity_error,nan=9)<.1)&(t.rv_n_good_obs_primary>0)&(t.astrometric_n_good_obs_al>0)
    t['region']=(abs(t.b)<15)&(t.l>=150)&(t.l<210); t['far']=~((t.l>=120)&(t.l<240)); return t
def mad(x): return 1.4826*np.median(abs(x-np.median(x)))
def rob(y,s,A=None,it=30):
    """weighted linear fit with Tukey weights; returns values, errors (scaled by the scatter if above 1), scatter"""
    one=A is None; A=np.ones((len(y),1)) if one else A; W=1/s; u=np.ones(len(y))
    for _ in range(it):
        q=np.linalg.lstsq(A*(W*np.sqrt(u))[:,None],y*W*np.sqrt(u),rcond=None)[0]; r=(y-A@q)*W; sc=mad(r); z=r/(4.685*sc); u=np.where(abs(z)<1,(1-z*z)**2,0)
    M=A*(W*np.sqrt(u))[:,None]; E=np.sqrt(np.diag(np.linalg.inv(M.T@M)))*max(1,sc); return (q[0],E[0],sc) if one else (q,E,sc)
def half(ids):
    """fixed random half: first byte of sha256 of the source number"""
    import hashlib; return np.array([hashlib.sha256(str(i).encode()).digest()[0]<128 for i in ids])
def features(t): return np.c_[np.log(t.w)/.25,t.phot_g_mean_mag/.7,t.bp_rp/.25,np.log(t.period)/.7,np.log(t.ra)/.4,np.log(t.rk)/.4,abs(t.ecl_lat)/8,np.log(t.rv_n_good_obs_primary)/.35,np.log(t.astrometric_n_good_obs_al)/.35,t.eccentricity/.25]
def twins(t,cl,reg,rest,F,k=4,rad=3.4,nb=300,seed=3,key='d'):
    """stars of reg against their k nearest neighbours in ten properties among rest; bootstrap error of the difference"""
    from scipy.spatial import cKDTree
    rng=np.random.default_rng(seed); i1=np.where(cl&reg)[0]; i2=np.where(cl&rest)[0]
    if len(i1)<40: return None
    D,J=cKDTree(F[i2]).query(F[i1],k=k); ok=D[:,-1]<rad; i,j=i1[ok],i2[J[ok]]
    if len(i)<40: return None
    y,s=t[key],t.s; est=lambda a,c:(rob(y[a],s[a],it=15)[0],rob(y[c.ravel()],s[c.ravel()],it=15)[0]); u,v=est(i,j)
    B=np.array([np.subtract(*est(i[q],j[q])) for q in (rng.integers(0,len(i),len(i)) for _ in range(nb))]); return dict(N=len(i),of=len(i1),region=u,twins=v,diff=u-v,err=B.std(),i=i,j=j)
def wmean(x,s,clip=4,infl=1.08):
    w=1/s**2; c=np.median(x)
    for _ in range(10): k=abs(x-c)<clip*infl*s; c=(x[k]*w[k]).sum()/w[k].sum()
    f=max(1,mad((x[k]-c)/s[k])); return c,f/np.sqrt(w[k].sum()),int(k.sum())
