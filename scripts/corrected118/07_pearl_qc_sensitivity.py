# -*- coding: utf-8 -*-
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
ROOT=Path(r'C:\Users\USER\Desktop\3\赤眼鳟_修复版_20261130')
D08=Path(r'C:\Users\USER\Desktop\vector_data_20261108')
OUT=ROOT/'pearl_internal'; SEED=20261130; PERMS=9999
pcs=[f'PC{i}' for i in range(3,21)]
df=pd.read_csv(OUT/'pearl41_global_PC_scores.tsv',sep='\t')
miss=pd.read_csv(D08/'01_新图数据'/'49_图_139样本缺失率.tsv',sep='\t')
df=df.merge(miss,left_on='IID',right_on='sample',validate='one_to_one')
assert (df.status=='retained').all()

def bh(p):
    p=np.asarray(p);m=len(p);o=np.argsort(p);out=np.empty(m);run=1.0
    for rank,idx in reversed(list(enumerate(o,1))):
        run=min(run,p[idx]*m/rank);out[idx]=run
    return out
cors=[]
for pc in [f'PC{i}' for i in range(1,21)]:
    r,p=spearmanr(df.missing_rate,df[pc]);cors.append({'PC':pc,'Spearman_rho_with_missing':r,'P':p})
adj=bh([x['P'] for x in cors])
for x,a in zip(cors,adj):x['BH_FDR']=float(a)
pd.DataFrame(cors).to_csv(OUT/'pearl_PC_missingness_correlations.tsv',sep='\t',index=False)

def permanova(data,features):
    X=data[features].values;lab=data.site.values;n=len(data);d2=((X[:,None]-X[None,:])**2).sum(axis=2)
    def stat(labels):
        total=sum(d2[i,j] for i in range(n) for j in range(i+1,n))/n;within=0.0
        for g in np.unique(labels):
            ix=np.where(labels==g)[0];ng=len(ix)
            within+=sum(d2[ix[i],ix[j]] for i in range(ng) for j in range(i+1,ng))/ng
        among=total-within;k=len(np.unique(labels));F=(among/(k-1))/(within/(n-k))
        return among/total,F
    obs=stat(lab);rng=np.random.default_rng(SEED);cnt=0
    for _ in range(PERMS):
        if stat(rng.permutation(lab))[1]>=obs[1]:cnt+=1
    return {'n_individuals':n,'n_sites':len(np.unique(lab)),'R2':obs[0],'pseudo_F':obs[1],'P':(cnt+1)/(PERMS+1)}

rows=[]
configs=[('raw',df,pcs),('exclude_LQJ007',df[df.IID!='LQJ-LZ007'],pcs),
         ('exclude_YJ008',df[df.IID!='YJ-GG008'],pcs),
         ('exclude_LQJ007_YJ008',df[~df.IID.isin(['LQJ-LZ007','YJ-GG008'])],pcs),
         ('missing_le_0.10',df[df.missing_rate<=0.10],pcs)]
# Residualize each PC against individual missingness (linear QC sensitivity only).
Z=np.column_stack([np.ones(len(df)),df.missing_rate.values])
resid=df.copy()
for pc in pcs:
    beta=np.linalg.lstsq(Z,df[pc].values,rcond=None)[0];resid[pc]=df[pc].values-Z@beta
configs += [('missing_residualized',resid,pcs),
            ('missing_residualized_exclude_LQJ007',resid[resid.IID!='LQJ-LZ007'],pcs)]
for config,data,features in configs:
    for subset,dd in [('six_sites',data),('excluding_HSH',data[data.site!='HSH-HC'])]:
        if dd.site.nunique()<2:continue
        rows.append({'configuration':config,'subset':subset,**permanova(dd,features)})
pd.DataFrame(rows).to_csv(OUT/'pearl_QC_sensitivity_PERMANOVA.tsv',sep='\t',index=False)
df.groupby('site').agg(n=('IID','size'),mean_missing=('missing_rate','mean'),min_missing=('missing_rate','min'),max_missing=('missing_rate','max')).to_csv(OUT/'pearl_missingness_by_site.tsv',sep='\t')
print(pd.DataFrame(rows).to_string(index=False))
print('\nPC-missingness correlations with BH<0.05')
print(pd.DataFrame(cors)[pd.DataFrame(cors).BH_FDR<0.05].to_string(index=False))
print('\nMissingness by site')
print(df.groupby('site').missing_rate.agg(['count','mean','min','max']).to_string())
