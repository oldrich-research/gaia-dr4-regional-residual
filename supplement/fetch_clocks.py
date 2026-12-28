"""Fetches what step 7 needs and is not shipped, and writes input/clocks.npz.
1. The pulsation clocks of Murphy et al. 2018 (MNRAS 474, 4322), tables orbits1 and orbits2 of catalogue J/MNRAS/474/4322, from VizieR.
2. The orbits of Gaia DR4 in the Kepler field from the Gaia Archive.
Then joins them: same place within 1.5 arcsec (epoch J2000), same period within 3 standard deviations or 5 per cent, one row per star.
Needs numpy and a connection; no account. Takes 1 to 5 minutes. Usage: python3 fetch_clocks.py"""
import csv,io,os,re,sys,time,urllib.parse,urllib.request
import numpy as np
VIZIER=('https://vizier.cds.unistra.fr/viz-bin/asu-tsv','https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'); TAP='https://gea.esac.esa.int/tap-server/tap/async'
def get(url,data=None,t=120):
    with urllib.request.urlopen(urllib.request.Request(url,data=data,headers={'User-Agent':'Mozilla/5.0'}),timeout=t) as r: return r.geturl(),r.read().decode('utf-8','replace')
def vizier(table):
    for base in VIZIER:
        try: text=get(f'{base}?-source=J/MNRAS/474/4322/{table}&-out.max=9999&-out.all')[1]
        except OSError as e: print('no answer from',base,e); continue
        rows=[]; head=None; skip=0
        for l in text.splitlines():
            if l.startswith('#') or not l.strip(): head=None if l.startswith('#Table') else head; continue
            c=[x.strip() for x in l.split('\t')]
            if 'KIC' in c and 'P' in c: head=c; skip=2; continue
            if head is None: continue
            if skip: skip-=1; continue
            rows.append(dict(zip(head,c)))
        if rows: return rows
        print('no table in the answer of',base)
    sys.exit(f'The table {table} could not be fetched from VizieR; try again later.')
COLS='n.source_id,n.solution_type,n.ra,n.dec,n.pmra,n.pmdec,n.parallax,n.parallax_error,n.period,n.period_error,n.eccentricity,n.semi_major_axis,n.semi_major_axis_error,n.inclination,n.inclination_error,'+','.join(f'n.{k}_thiele_innes{e}' for e in('','_error') for k in 'abfg')+',g.tentative_parallax_bias,g.phot_g_mean_mag,g.bp_rp'
def gaia(r0,r1):
    q=f"select {COLS} from gaiadr4.nss_two_body_orbit as n join gaiadr4.gaia_source as g on g.source_id=n.source_id where n.ra>={r0} and n.ra<{r1} and n.dec between 35.5 and 53 and g.phot_g_mean_mag<14.5"
    job=get(TAP,urllib.parse.urlencode(dict(PHASE='RUN',REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q)).encode())[0]
    for _ in range(100):
        phase=get(job+'/phase')[1].strip()
        if phase in('COMPLETED','ERROR','ABORTED'): break
        time.sleep(3)
    if phase!='COMPLETED': sys.exit(f'The Gaia Archive ended the query for right ascension {r0} to {r1} with {phase}; try again later.')
    rows=list(csv.DictReader(io.StringIO(get(job+'/results/result',t=300)[1])))
    if len(rows)>=50000: sys.exit('A result was cut at 50000 rows; use smaller steps in right ascension.')
    return rows
f=lambda r,k: float(r[k]) if r.get(k) not in(None,'','null') else np.nan
def shape(g):                                                             # size and inclination from the orbit constants when not listed
    if np.isfinite(f(g,'semi_major_axis')): return f(g,'semi_major_axis'),f(g,'semi_major_axis_error'),f(g,'inclination'),f(g,'inclination_error')
    A,B,F,H=(f(g,k+'_thiele_innes') for k in 'abfg'); e=np.array([f(g,k+'_thiele_innes_error') for k in 'abfg']); rng=np.random.default_rng(1)
    def el(A,B,F,H): k=(A*A+B*B+F*F+H*H)/2; m=A*H-B*F; a=np.sqrt(k+np.sqrt(np.maximum(k*k-m*m,0))); return a,np.degrees(np.arccos(np.clip(m/a**2,-1,1)))
    a,i=el(A,B,F,H); s=np.array([el(*(np.array([A,B,F,H])+e*rng.standard_normal(4))) for _ in range(300)]); return a,s[:,0].std(),i,s[:,1].std()
if __name__=='__main__':
    C=vizier('orbits1')+vizier('orbits2'); print('clock orbits',len(C)); G=[]
    for r0,r1 in((278,284),(284,287),(287,290),(290,293),(293,296),(296,299),(299,304)): G+=gaia(r0,r1); print('Gaia orbits, right ascension to',r1,':',len(G),flush=True)
    G=[g for g in G if np.isfinite(f(g,'semi_major_axis')) or np.isfinite(f(g,'a_thiele_innes'))]
    ra=np.array([f(g,'ra')-f(g,'pmra')*17.5/3.6e6/np.cos(np.radians(f(g,'dec'))) for g in G]); de=np.array([f(g,'dec')-f(g,'pmdec')*17.5/3.6e6 for g in G]); out={}
    for r in C:
        d=3600*np.hypot((ra-f(r,'_RA'))*np.cos(np.radians(f(r,'_DE'))),de-f(r,'_DE')); k=int(np.argmin(d))
        if d[k]>1.5: continue
        g=G[k]; P,eP=f(r,'P'),max(f(r,'E_P'),f(r,'e_P')); Pg,ePg=f(g,'period'),f(g,'period_error')
        if abs(P-Pg)>max(3*np.hypot(eP,ePg),.05*P): continue
        a,ea,i,ei=shape(g); row=[f(r,'a1'),(f(r,'E_a1')+f(r,'e_a1'))/2,P,Pg,f(r,'e'),f(g,'eccentricity'),a,ea,i,0. if not np.isfinite(ei) else ei,f(g,'parallax'),f(g,'parallax_error'),f(g,'tentative_parallax_bias'),f(g,'phot_g_mean_mag'),f(g,'bp_rp')]; s=int(g['source_id'])
        if s not in out or row[1]/row[0]<out[s][1]/out[s][0]: out[s]=row                                  # two pulsators of one star: the better clock
    os.makedirs('input',exist_ok=True); np.savez_compressed('input/clocks.npz',source_id=np.array(list(out)),names=np.array(['a1','ea1','P','Pg','e1','e2','a0','ea0','inc','einc','p','ep','bias','G','col']),X=np.array(list(out.values()))); print('stars with one orbit in both',len(out),'-> input/clocks.npz')
