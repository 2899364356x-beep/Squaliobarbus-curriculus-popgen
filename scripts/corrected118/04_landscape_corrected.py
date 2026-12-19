#!/usr/bin/env python3
import csv, json, math
from pathlib import Path
import numpy as np
G=Path('/home/USER/chiyanzunchuli/genomic')
OUT=G/'36_corrected118_20261130'
RES=OUT/'results'
SEED=20261130
PERMS=9999

with (G/'24_审稿证据'/'82_FST_matrix_15sites_118.tsv').open(encoding='utf-8-sig') as f:
    rows=list(csv.reader(f,delimiter='\t'))
sites=rows[0][1:]
F=np.array([[float(x) for x in r[1:]] for r in rows[1:]])
assert F.shape==(15,15) and np.allclose(F,F.T) and np.allclose(np.diag(F),0)
meta=list(csv.DictReader((OUT/'metadata'/'samples118.tsv').open(),delimiter='\t'))
assert set(sites)=={r['site'] for r in meta}

geo={}; env={}
with (G/'13.环境变量与采样地图'/'tables'/'13_env_full_origin.txt').open(encoding='utf-8-sig') as f:
    for r in csv.DictReader(f,delimiter='\t'):
        if not r or not r.get('site'): continue
        s=r['site'].replace('HH_XX','HH-XX')
        geo[s]=(float(r['lon']),float(r['lat']))
        env[s]=np.array([float(r['Bio03']),float(r['Bio05']),float(r['Bio08']),float(r['Bio15']),float(r['Bio19'])])
keep=[i for i,s in enumerate(sites) if s!='HSH-HC']
sites=[sites[i] for i in keep]; F=F[np.ix_(keep,keep)]; n=len(sites)
assert n==14 and set(sites)<=set(geo) and set(sites)<=set(env)
X=F/(1-F); X[np.diag_indices(n)]=0
Gdist=np.zeros((n,n)); Eraw=np.zeros((n,n)); Ez=np.zeros((n,n))
env_matrix=np.array([env[s] for s in sites]); env_sd=env_matrix.std(axis=0,ddof=1)
assert np.all(env_sd>0)
for i in range(n):
    for j in range(i+1,n):
        lon1,lat1=map(math.radians,geo[sites[i]]); lon2,lat2=map(math.radians,geo[sites[j]])
        a=math.sin((lat2-lat1)/2)**2+math.cos(lat1)*math.cos(lat2)*math.sin((lon2-lon1)/2)**2
        Gdist[i,j]=Gdist[j,i]=6371*2*math.asin(math.sqrt(a))
        d=env[sites[i]]-env[sites[j]]
        Eraw[i,j]=Eraw[j,i]=np.linalg.norm(d)
        Ez[i,j]=Ez[j,i]=np.linalg.norm(d/env_sd)
tri=np.triu_indices(n,1); N=len(tri[0]); assert N==91

def corr(a,b): return float(np.corrcoef(a,b)[0,1])
def design(*cols): return np.column_stack([np.ones(N),*cols])
def r2(y,*cols):
    A=design(*cols); fit=A@np.linalg.lstsq(A,y,rcond=None)[0]
    return float(1-np.sum((y-fit)**2)/np.sum((y-y.mean())**2))
def adjr2(y,*cols):
    p=len(cols); v=r2(y,*cols); return float(1-(1-v)*(N-1)/(N-p-1))
def resid(y,*cols):
    A=design(*cols); return y-A@np.linalg.lstsq(A,y,rcond=None)[0]
def two_sided(stat):
    rng=np.random.default_rng(SEED); obs=stat(np.arange(n)); cnt=0
    for _ in range(PERMS):
        p=rng.permutation(n)
        if abs(stat(p))>=abs(obs): cnt+=1
    return obs,(cnt+1)/(PERMS+1)
def mantel(A,B):
    def st(p): return corr(A[np.ix_(p,p)][tri],B[tri])
    return two_sided(st)
def partial(A,B,C):
    y=resid(B[tri],C[tri])
    def st(p): return corr(resid(A[np.ix_(p,p)][tri],C[tri]),y)
    return two_sided(st)

results=[]
for name,A,B in [('genetic_vs_geographic',X,Gdist),('genetic_vs_environment_z',X,Ez),
                 ('genetic_vs_environment_raw_sensitivity',X,Eraw),('FST_vs_geographic_sensitivity',F,Gdist)]:
    r,p=mantel(A,B); results.append({'test':name,'n_sites':n,'n_pairs':N,'r':r,'P_two_sided':p,'permutations':PERMS,'seed':SEED})
for name,A,B,C in [('partial_geo_given_env',X,Gdist,Ez),('partial_env_given_geo',X,Ez,Gdist),
                   ('partial_geo_given_envraw_sensitivity',X,Gdist,Eraw)]:
    r,p=partial(A,B,C); results.append({'test':name,'n_sites':n,'n_pairs':N,'r':r,'P_two_sided':p,'permutations':PERMS,'seed':SEED})
with (RES/'landscape14_mantel_corrected.tsv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(results[0]),delimiter='\t');w.writeheader();w.writerows(results)

def vp(p,adjusted=False):
    x=X[np.ix_(p,p)][tri]; g=Gdist[tri]; e=Ez[tri]; fun=adjr2 if adjusted else r2
    full=fun(x,g,e); rg=fun(x,g); re=fun(x,e)
    return np.array([rg+re-full,full-rg,full-re,1-full])
vp_results={}
for adjusted in [False,True]:
    rng=np.random.default_rng(SEED); obs=vp(np.arange(n),adjusted)
    vals=np.array([vp(rng.permutation(n),adjusted) for _ in range(PERMS)])
    p=(1+(np.abs(vals)>=np.abs(obs)).sum(axis=0))/(PERMS+1)
    key='adjusted_R2' if adjusted else 'unadjusted_R2'
    vp_results[key]={'shared':obs[0],'environment_unique':obs[1],'geography_unique':obs[2],'unexplained':obs[3],
                     'two_sided_empirical_P':{'shared':p[0],'environment_unique':p[1],'geography_unique':p[2],'unexplained':p[3]},
                     'permutations':PERMS,'seed':SEED}
(RES/'landscape14_varpart_corrected.json').write_text(json.dumps(vp_results,ensure_ascii=False,indent=2)+'\n')
with (RES/'landscape14_site_environment_z.tsv').open('w',newline='',encoding='utf-8') as f:
    w=csv.writer(f,delimiter='\t'); w.writerow(['site','lon','lat','Bio03','Bio05','Bio08','Bio15','Bio19','Bio03_z','Bio05_z','Bio08_z','Bio15_z','Bio19_z'])
    means=env_matrix.mean(axis=0)
    for i,s in enumerate(sites): w.writerow([s,*geo[s],*env_matrix[i],*((env_matrix[i]-means)/env_sd)])
print(json.dumps({'Mantel':results,'Varpart':vp_results},ensure_ascii=False,indent=2))
