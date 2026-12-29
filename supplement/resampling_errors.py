"""How far the resampled errors depend on the number of draws and on the seed. The errors printed in the paper come from 200 draws of sky tiles (pairs: 300).
Here every contrast of steps 2, 3, 4 and 8 again with 5000 draws and two seeds, the pairs with 10000 draws and two seeds. Not part of run_all.sh: about 50 minutes on one processor.
In the output: value, error with the first seed, with the second, error of steps 2, 3, 4 and 8 (the pairs have no such last entry).
Usage: python3 resampling_errors.py [number of processes]   (after run_all.sh; writes out/resampling_errors.json and prints the table)"""
import sys,os,json,shutil,tempfile,runpy,contextlib,io
import numpy as np, multiprocessing as mp
import contrast as C
from common import *
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); NP=int(sys.argv[1]) if len(sys.argv)>1 else 1; DRAWS,SEEDS=5000,(11,12); G={}
def split(n): q=[n//40]*40; q[0]+=n-sum(q); return [v for v in q if v]     # always 40 series of random numbers, so the result does not depend on the number of processes
def chunk(a):
    n,ss=a; r=np.random.default_rng(ss); g=G['g']; return [g(r) for _ in range(n)]
def draw(g,n,seed):
    G['g']=g; w=split(n); ss=np.random.SeedSequence(seed).spawn(len(w))
    if NP==1: return np.std(sum((chunk(x) for x in zip(w,ss)),[]))
    with mp.get_context('fork').Pool(NP) as p: return np.std(sum(p.map(chunk,list(zip(w,ss)),chunksize=1),[]))
def tk(y,s,m=1.):                                                         # same estimator as contrast.wtukey
    return C.wtukey(y,s,m)
plain=C.contrast
def many(u,FT,m1,m2,k,rad,y,**kw):
    a,i,j=plain(u,FT,m1,m2,k,rad,y,nb=2)
    if a is None: return a,i,j
    ti=C.tile(u); c,n=np.unique(j,return_counts=True); A=[i[ti[i]==v] for v in np.unique(ti[i])]; B=[(c[ti[c]==v],n[ti[c]==v]) for v in np.unique(ti[c])]
    def g(r):
        p=np.concatenate([A[v] for v in r.integers(0,len(A),len(A))]); o=[B[v] for v in r.integers(0,len(B),len(B))]; o0,o1=np.concatenate([x[0] for x in o]),np.concatenate([x[1] for x in o]); return tk(y[p],u.s[p])-tk(y[o0],u.s[o0],o1)
    e=[float(draw(g,DRAWS,s)) for s in SEEDS]; a['full']=[a['full'][0],round(e[0],3),round(e[1],3)]; a['err']=round(e[0],1); return a,i,j
if __name__=='__main__':
    os.chdir(HERE); q=np.load('gaia/pairs.npz'); w=T({k:q['X'][:,i].astype(float) for i,k in enumerate(q['names'])}); w1,w2=1e3*(w.p1-w.b1),1e3*(w.p2-w.b2); y=w1-w2; s=1e3*np.hypot(w.e1,w.e2); g0=np.isfinite(y+s)&(w.g1+5*np.log10(np.maximum(w1/1e3,1e-3)/100)<2.5); c1=g0&(abs(y)<5*s+50); c2=c1&(abs(y)<.25*np.maximum(w1,200)+3*s); box=(abs(w.b)<15)&(w.l>=150)&(w.l<210); far=(w.l<120)|(w.l>=240); e=1.4*np.hypot(s,10); ty=C.tile(w); out={}
    for nm,A,B in(('pairs, all',c2&box,c2&far),('pairs, companion G 13-16',c2&box&(w.g2>=13)&(w.g2<16),c2&far&(w.g2>=13)&(w.g2<16)),('pairs, companion G 16-17',c2&box&(w.g2>=16)&(w.g2<17),c2&far&(w.g2>=16)&(w.g2<17)),('pairs, only the written cut',c1&box,c1&far),('pairs, neither cut',g0&box,g0&far),('pairs, box minus everything else',c2&box,c2&~box)):
        a,b=np.where(A)[0],np.where(B)[0]; P,Q=[a[ty[a]==v] for v in np.unique(ty[a])],[b[ty[b]==v] for v in np.unique(ty[b])]
        def g(r): i=np.concatenate([P[v] for v in r.integers(0,len(P),len(P))]); j=np.concatenate([Q[v] for v in r.integers(0,len(Q),len(Q))]); return tk(y[i],e[i])-tk(y[j],e[j])
        out[nm]=[round(float(tk(y[a],e[a])-tk(y[b],e[b])),2)]+[round(float(draw(g,2*DRAWS,v)),3) for v in SEEDS]; print(nm,out[nm],flush=True)
    C.contrast=many; W=tempfile.mkdtemp(); os.symlink(HERE+'/gaia',W+'/gaia'); os.mkdir(W+'/out'); shutil.copy('out/step1.json',W+'/out/'); os.chdir(W)
    for n,f in((2,'step2_binaries'),(3,'step3_red_clump'),(4,'step4_third_distance'),(8,'step8_version2')):
        with contextlib.redirect_stdout(io.StringIO()): runpy.run_path(f'{HERE}/{f}.py',run_name='steps')
        new,old=json.load(open(f'out/step{n}.json')),json.load(open(f'{HERE}/out/step{n}.json'))
        for k,v in new.items():
            if isinstance(v,dict) and 'full' in v and len(v['full'])==3: out[k]=[v['full'][0],v['full'][1],v['full'][2],old[k]['err']]; print(k,out[k],flush=True)
    os.chdir(HERE); json.dump(out,open('out/resampling_errors.json','w'),indent=1); shutil.rmtree(W)
