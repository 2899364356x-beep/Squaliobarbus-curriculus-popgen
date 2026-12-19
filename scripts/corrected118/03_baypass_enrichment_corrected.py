#!/usr/bin/env python3
import csv, json, math
from pathlib import Path
import numpy as np
G = Path('/home/USER/chiyanzunchuli/genomic')
SRC = G / '35_subset118'
OUT = G / '36_corrected118_20261130' / 'results'
B = SRC / 'baypass' / 'fixed'
CH = {f'CM{100259+i}.1': i for i in range(1,25)}

fai = G / 'GCA_046118805.1_ASM4611880v1_genomic' / 'ref_1-24.fa.fai'
length_by_chr = {}
for line in fai.read_text().splitlines():
    p=line.split('\t')
    if p[0] in CH: length_by_chr[CH[p[0]]] = int(p[1])
    elif p[0].isdigit() and 1 <= int(p[0]) <= 24: length_by_chr[int(p[0])] = int(p[1])
assert set(length_by_chr)==set(range(1,25))
genome_bp = sum(length_by_chr.values())
assert 900_000_000 < genome_bp < 920_000_000, genome_bp

def load_islands(path):
    ans=[]
    for line in path.read_text().splitlines():
        p=line.split()
        if len(p)<3: continue
        try: c,s,e=int(p[0]),int(p[1]),int(p[2])
        except ValueError: continue
        assert c in length_by_chr and 1 <= s <= e
        ans.append((c,s,e))
    return ans
IS = {'L1':load_islands(SRC/'island_full'/'islands_relaxed.tsv'),
      'L2':load_islands(SRC/'rigor'/'islands_level2.tsv'),
      'L3':load_islands(SRC/'rigor'/'islands_level3.tsv')}
print('island counts', {k:len(v) for k,v in IS.items()})

bim=[]
for line in (SRC/'plink'/'gea118.bim').read_text().splitlines():
    p=line.split(); c=CH.get(p[0]); pos=int(p[3])
    if c is not None: bim.append((c,pos))
assert len(bim)>0

def hit(level,c,p):
    return any(c==cc and s<=p<=e for cc,s,e in IS[level])
marker_hit={level:np.array([hit(level,c,p) for c,p in bim],dtype=bool) for level in IS}

mrk=[];xtx=[];lp=[]
with (B/'s1'/'core_summary_pi_xtx.out').open() as f:
    f.readline()
    for line in f:
        p=line.split()
        if len(p)<7: continue
        mrk.append(int(p[0])); xtx.append(float(p[5])); lp.append(float(p[6]))
mrk=np.array(mrk); xtx=np.array(xtx); lp=np.array(lp)
assert len(mrk)==len(bim) and np.all(mrk==np.arange(1,len(bim)+1))

# Hypergeometric tail, computed without prefiltering terms.
def logC(n,k):
    if k<0 or k>n: return -math.inf
    return math.lgamma(n+1)-math.lgamma(k+1)-math.lgamma(n-k+1)
def logsum(vals):
    m=max(vals)
    return m+math.log(sum(math.exp(x-m) for x in vals)) if m>-math.inf else m
def hyper_tail(N,M,n,k,upper=True):
    lo=max(0,n-(N-M)); hi=min(n,M)
    ks=range(k,hi+1) if upper else range(lo,k+1)
    vals=[logC(M,i)+logC(N-M,n-i)-logC(N,n) for i in ks]
    return min(1.0,math.exp(logsum(vals))) if vals else 1.0

def bh(pvals):
    m=len(pvals); order=sorted(range(m),key=lambda i:pvals[i]); q=[1.0]*m; prev=1.0
    for rank in range(m,0,-1):
        i=order[rank-1]; prev=min(prev,pvals[i]*m/rank); q[i]=prev
    return q

rows=[]
for threshold in [3,4,5]:
    out=lp>threshold; n=int(out.sum()); idx=np.where(out)[0]
    for level in IS:
        k=int(sum(marker_hit[level][i] for i in idx))
        M=int(marker_hit[level].sum()); N=len(bim)
        physical_bp=sum(e-s+1 for c,s,e in IS[level])
        marker_frac=M/N; physical_frac=physical_bp/genome_bp
        rows.append({'threshold_log10_1_p':threshold,'level':level,'n_outliers':n,
                     'observed':k,'tested_markers_in_island':M,'total_markers':N,
                     'island_bp':physical_bp,'genome_24chr_bp':genome_bp,
                     'expected_marker_based':n*marker_frac,'fold_marker_based':k/(n*marker_frac) if n and M else float('nan'),
                     'p_enrichment_marker_based':hyper_tail(N,M,n,k,True),
                     'p_depletion_marker_based':hyper_tail(N,M,n,k,False),
                     'expected_physical_length':n*physical_frac,'fold_physical_length':k/(n*physical_frac) if n else float('nan')})
q=bh([r['p_enrichment_marker_based'] for r in rows])
qd=bh([r['p_depletion_marker_based'] for r in rows])
for r,a,b in zip(rows,q,qd): r['BH_enrichment_within_9_tests']=a; r['BH_depletion_within_9_tests']=b
with (OUT/'baypass_island_enrichment_corrected.tsv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]),delimiter='\t');w.writeheader();w.writerows(rows)
summary={'genome_24chr_bp':genome_bp,'reference_fai':str(fai),'n_markers':len(bim),
         'primary_expectation':'marker-based hypergeometric expectation; physical-length expectation retained as sensitivity only',
         'rows':rows}
(OUT/'baypass_island_enrichment_corrected.json').write_text(json.dumps(summary,ensure_ascii=False,indent=2)+'\n')
print(json.dumps(summary,ensure_ascii=False,indent=2))
