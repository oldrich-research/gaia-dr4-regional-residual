"""Step 8, new in version 2: the classes with only the cuts that version 1 of the paper printed, beside the classes with all cuts of common.py.
The three cuts that version 1 did not print: relative error of the orbital parallax below 0.12, inclination between 28 and 152 degrees, error of the eccentricity below 0.1."""
from contrast import *
import json
N={}
def out(k,v): v={a:float(b) if a in('region','far','diff') else b for a,b in v.items()} if isinstance(v,dict) else v; N[k]=v; print(k,v,flush=True)
t=load_giants(); F=features(t); printed=(t.MG<2)&(t.bp_rp>.95)&(t.ra<1/8)&(t.rk<1/8)&(t.parallax/t.parallax_error>15)
for nm,lim in(('strict',.03),('wide',.08)):
    for lab,c in(('all cuts',t.good),('only the cuts printed in version 1',printed)): c=c&(t.f<lim); out(f'{nm} class, {lab}: stars',int(c.sum())); a,_,_=contrast(t,F,c&t.region,c&t.far,4,3.4,t.d); out(f'{nm} class, {lab}: corrected, box minus twins',a)
json.dump(N,open('out/step8.json','w'),indent=1,default=float)
