# -*- coding: utf-8 -*-
import csv, json, math
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(r'C:\Users\USER\Desktop\3\赤眼鳟_修复版_20261130')
EV=Path(r'C:\Users\USER\AppData\Local\Doubao\User Data\Profile 4\.doubao\agent_mode\workspace\.sessions\38449179860062210\agents\m_0cw3EMeCaUN\evidence')
D08=Path(r'C:\Users\USER\Desktop\vector_data_20261108')
D17=Path(r'C:\Users\USER\Desktop\plot_data_20261117\figdata')
OLD=Path(r'C:\Users\USER\AppData\Local\Doubao\User Data\Profile 4\.doubao\agent_mode\workspace\.sessions\38449179860062210\agents\m_0cw3EMeCaUN\oldimgs')
OUT=ROOT/'pearl_internal'; OUT.mkdir(exist_ok=True)
SEED=20261130; PERMS=9999
SITES=['HSH-HC','LJ-LZ','LQJ-LZ','XJ-GP','XJ-WZ','YJ-GG']
NS={'HSH-HC':2,'LJ-LZ':10,'LQJ-LZ':6,'XJ-GP':9,'XJ-WZ':10,'YJ-GG':4}

# Final 118-sample pairwise matrix.
mat=pd.read_csv(EV/'82_FST_matrix_15sites_118.tsv',sep='\t',index_col=0).loc[SITES,SITES]
mat.to_csv(OUT/'pearl6_pairwise_FST.tsv',sep='\t')
pairs=[]
for i,a in enumerate(SITES):
    for b in SITES[i+1:]:
        pairs.append({'site1':a,'site2':b,'n1':NS[a],'n2':NS[b],'FST':mat.loc[a,b],
                      'FST_linearized':mat.loc[a,b]/(1-mat.loc[a,b])})
pd.DataFrame(pairs).to_csv(OUT/'pearl6_pairwise_long.tsv',sep='\t',index=False)

# Coordinates and environment.
coord=pd.read_csv(OLD/'table1_sites.tsv',sep='\t')
coord={r['样点代码']:(float(r['经度 (°E)']),float(r['纬度 (°N)'])) for _,r in coord.iterrows() if r['样点代码'] in SITES}
env=pd.read_csv(EV/'13_env_full_origin.txt',sep='\t')
env['site']=env.site.str.replace('HH_XX','HH-XX',regex=False)
env=env.set_index('site').loc[SITES]
bios=['Bio03','Bio05','Bio08','Bio15','Bio19']

def hav(a,b):
    lo1,la1=map(math.radians,coord[a]);lo2,la2=map(math.radians,coord[b])
    h=math.sin((la2-la1)/2)**2+math.cos(la1)*math.cos(la2)*math.sin((lo2-lo1)/2)**2
    return 6371*2*math.asin(math.sqrt(h))

def dist_frames(sites):
    n=len(sites); G=pd.DataFrame(np.zeros((n,n)),index=sites,columns=sites)
    E=G.copy()
    sd=env.loc[sites,bios].std(axis=0,ddof=1).values
    for i,a in enumerate(sites):
        for j,b in enumerate(sites[i+1:],i+1):
            G.loc[a,b]=G.loc[b,a]=hav(a,b)
            E.loc[a,b]=E.loc[b,a]=np.linalg.norm((env.loc[a,bios].values-env.loc[b,bios].values)/sd)
    return G,E

def mantel(A,B,perms=PERMS,seed=SEED):
    A=np.asarray(A,float);B=np.asarray(B,float);n=A.shape[0];tri=np.triu_indices(n,1)
    obs=np.corrcoef(A[tri],B[tri])[0,1];rng=np.random.default_rng(seed);count=0
    for _ in range(perms):
        p=rng.permutation(n);r=np.corrcoef(A[np.ix_(p,p)][tri],B[tri])[0,1]
        if abs(r)>=abs(obs):count+=1
    return float(obs),(count+1)/(perms+1)

mantel_rows=[]
for label,sites in [('six_sites',SITES),('excluding_HSH',SITES[1:])]:
    F=mat.loc[sites,sites].values;G,E=dist_frames(sites)
    for transform,A in [('FST',F),('FST_linearized',F/(1-F))]:
        for predictor,B in [('geography',G),('environment_z',E)]:
            r,p=mantel(A,B)
            mantel_rows.append({'sites':label,'n_sites':len(sites),'n_pairs':len(sites)*(len(sites)-1)//2,
                                'genetic_transform':transform,'predictor':predictor,'r':r,'P_two_sided':p,
                                'permutations':PERMS,'seed':SEED})
pd.DataFrame(mantel_rows).to_csv(OUT/'pearl_mantel_sensitivity.tsv',sep='\t',index=False)

# Global PCA scores: exploratory site association, not a new within-Pearl SNP PCA.
pca=pd.read_csv(D08/'02_118尾重算'/'pca118.eigenvec',sep=r'\s+')
pops=pd.read_csv(EV/'pop_site118.txt',sep='\t',header=None,names=['IID','site'])
pca=pca.merge(pops,on='IID',how='left',validate='one_to_one')
pearl=pca[pca.site.isin(SITES)].copy();assert len(pearl)==41
pcs=[f'PC{i}' for i in range(1,21)]

def permanova(df,features,seed=SEED):
    X=df[features].values;labels=df.site.values;n=len(df)
    d2=((X[:,None,:]-X[None,:,:])**2).sum(axis=2)
    def stat(lab):
        total=sum(d2[i,j] for i in range(n) for j in range(i+1,n))/n
        within=0.0
        for g in np.unique(lab):
            ix=np.where(lab==g)[0];ng=len(ix)
            within+=sum(d2[ix[i],ix[j]] for i in range(ng) for j in range(i+1,ng))/ng
        among=total-within;k=len(np.unique(lab))
        R2=among/total;F=(among/(k-1))/(within/(n-k))
        return R2,F
    obs=stat(labels);rng=np.random.default_rng(seed);cnt=0
    for _ in range(PERMS):
        val=stat(rng.permutation(labels))[1]
        if val>=obs[1]:cnt+=1
    return {'n_individuals':n,'n_sites':len(np.unique(labels)),'features':','.join(features),
            'R2_among_sites':obs[0],'pseudo_F':obs[1],'P_upper':(cnt+1)/(PERMS+1),'permutations':PERMS,'seed':seed}
perm_rows=[]
feature_sets={'PC1-2':pcs[:2],'PC1-5':pcs[:5],'PC1-20':pcs,
              'PC3-5':pcs[2:5],'PC3-10':pcs[2:10],'PC3-20':pcs[2:]}
for label,df in [('six_sites',pearl),('excluding_HSH',pearl[pearl.site!='HSH-HC'])]:
    for feature_label,fs in feature_sets.items():
        perm_rows.append({'sites':label,'feature_set':feature_label,**permanova(df,fs)})
# Leave-one-site-out tests on axes that exclude the dominant among-basin PC1/PC2.
loo=[]
for omitted in SITES:
    df=pearl[pearl.site!=omitted]
    loo.append({'omitted_site':omitted,**permanova(df,pcs[2:])})
pd.DataFrame(loo).to_csv(OUT/'pearl_leave_one_site_out_PC3_20.tsv',sep='\t',index=False)
# Pairwise tests among the five adequately sampled sites; BH across ten pairs.
pair_perm=[]
for i,a in enumerate(SITES[1:]):
    for b in SITES[1:][i+1:]:
        df=pearl[pearl.site.isin([a,b])]
        pair_perm.append({'site1':a,'site2':b,**permanova(df,pcs[2:])})
pvals=np.array([r['P_upper'] for r in pair_perm]);order=np.argsort(pvals);m=len(pvals)
adj=np.empty(m);running=1.0
for rank,idx in reversed(list(enumerate(order,1))):
    running=min(running,pvals[idx]*m/rank);adj[idx]=running
for r,a in zip(pair_perm,adj):r['BH_FDR']=float(a)
pd.DataFrame(pair_perm).to_csv(OUT/'pearl_pairwise_site_PERMANOVA_PC3_20.tsv',sep='\t',index=False)
pd.DataFrame(perm_rows).to_csv(OUT/'pearl_global_PC_score_PERMANOVA.tsv',sep='\t',index=False)
summary=pearl.groupby('site').agg(n=('IID','size'),PC1_mean=('PC1','mean'),PC1_sd=('PC1','std'),
                                  PC2_mean=('PC2','mean'),PC2_sd=('PC2','std')).reindex(SITES)
summary.to_csv(OUT/'pearl_PCA_score_by_site.tsv',sep='\t')
pearl[['IID','site']+pcs].to_csv(OUT/'pearl41_global_PC_scores.tsv',sep='\t',index=False)

# ADMIXTURE K=3: align using the same explicit order rules as the plotting pipeline.
Q=np.loadtxt(D17/'Fig3b_admixture_K3.Q')
keep=[x.strip() for x in (EV/'keep118_1col.txt').read_text().splitlines() if x.strip()]
drop=[x.strip() for x in (D08/'02_118尾重算'/'drop12.txt').read_text().splitlines() if x.strip()]
if len(Q)==130:
    order=sorted(keep+drop);Q=Q[[order.index(x) for x in keep]]
assert Q.shape==(118,3)
qdf=pd.DataFrame(Q,columns=['Q1','Q2','Q3']);qdf['IID']=keep
qdf=qdf.merge(pops,on='IID',validate='one_to_one');qdf=qdf[qdf.site.isin(SITES)].copy()
site_basin={**{s:'Pearl' for s in SITES}}
# Pearl component is the one with greatest mean ancestry among Pearl individuals.
pearl_component=qdf[['Q1','Q2','Q3']].mean().idxmax()
qdf['Pearl_ancestry']=qdf[pearl_component]
qsummary=qdf.groupby('site').agg(n=('IID','size'),mean_Pearl_ancestry=('Pearl_ancestry','mean'),
                                 min_Pearl_ancestry=('Pearl_ancestry','min'),max_Pearl_ancestry=('Pearl_ancestry','max')).reindex(SITES)
qsummary.to_csv(OUT/'pearl_ADMIXTURE_K3_by_site.tsv',sep='\t')

# Descriptive contrasts, with no P value because individual-level genotypes are not used for a new FST test.
def desc(df):
    return {'n_pairs':len(df),'mean':float(df.FST.mean()),'median':float(df.FST.median()),
            'min':float(df.FST.min()),'max':float(df.FST.max())}
long=pd.DataFrame(pairs)
contrasts={'all_15_pairs':desc(long),
           'HSH_vs_other_Pearl':desc(long[(long.site1=='HSH-HC')|(long.site2=='HSH-HC')]),
           'core_Pearl_5_sites':desc(long[(long.site1!='HSH-HC')&(long.site2!='HSH-HC')])}
result={'pairwise_FST_contrasts':contrasts,'Mantel':mantel_rows,'PERMANOVA_global_PC_scores':perm_rows,
        'leave_one_site_out_PC3_20':loo,'pairwise_site_PERMANOVA_PC3_20':pair_perm,
        'Pearl_dominant_ADMIXTURE_component':pearl_component,
        'Pearl_ancestry_overall_mean':float(qdf.Pearl_ancestry.mean()),
        'Pearl_ancestry_overall_min':float(qdf.Pearl_ancestry.min()),
        'interpretation_boundary':'PERMANOVA uses global PC scores, not a new within-Pearl SNP PCA; HSH-HC n=2 and six failed libraries make HSH-specific conclusions provisional.'}
(OUT/'pearl_internal_results.json').write_text(json.dumps(result,ensure_ascii=False,indent=2),encoding='utf-8')
print(json.dumps(result,ensure_ascii=False,indent=2))
print('\nADMIXTURE BY SITE\n',qsummary.to_string())
print('\nPAIRWISE FST\n',mat.to_string())
