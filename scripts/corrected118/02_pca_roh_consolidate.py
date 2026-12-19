#!/usr/bin/env python3
import csv, hashlib, json, re, shutil
from pathlib import Path
G = Path('/home/USER/chiyanzunchuli/genomic')
SRC = G / '35_subset118'
OUT = G / '36_corrected118_20261130' / 'results'

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024*1024), b''): h.update(block)
    return h.hexdigest()

# PCA: consolidate the verified final 118-sample PLINK result, not the old 130-sample Fig3a table.
eigenval_path = SRC / 'pca' / 'pca118.eigenval'
eigenvec_path = SRC / 'pca' / 'pca118.eigenvec'
eigenvalues = [float(x) for x in eigenval_path.read_text().split()]
with eigenvec_path.open() as f:
    header = f.readline().split()
    pca_rows = [line.split() for line in f if line.strip()]
assert len(eigenvalues) == 20 and len(pca_rows) == 118
assert header[:4] == ['#FID', 'IID', 'PC1', 'PC2']
assert len({r[1] for r in pca_rows}) == 118
assert not any(r[1].startswith('HH-ZZ') for r in pca_rows)
percent = [100*x/sum(eigenvalues[:10]) for x in eigenvalues[:10]]
shutil.copyfile(eigenval_path, OUT / 'pca118.eigenval')
shutil.copyfile(eigenvec_path, OUT / 'pca118.eigenvec')
with (OUT / 'pca118_variance.tsv').open('w', newline='', encoding='utf-8') as f:
    w = csv.writer(f, delimiter='\t'); w.writerow(['PC','eigenvalue','percent_of_first10'])
    for i,(e,p) in enumerate(zip(eigenvalues[:10],percent),1): w.writerow([f'PC{i}',e,p])
pca = {'n_samples':118,'n_eigenvalues':len(eigenvalues),'PC1_percent':percent[0],'PC2_percent':percent[1],
       'denominator':'sum of first 10 eigenvalues','source_software':'PLINK output pca118; see source log',
       'source_sha256':{'eigenval':sha256(eigenval_path),'eigenvec':sha256(eigenvec_path)}}
(OUT / 'pca118_summary.json').write_text(json.dumps(pca,indent=2)+'\n')

# ROH: independently summarize final per-sample PLINK output and reconcile segment count.
roh_dir = SRC / 'roh_final'
meta = list(csv.DictReader((G/'36_corrected118_20261130'/'metadata'/'samples118.tsv').open(),delimiter='\t'))
basin = {r['sample']:r['basin'] for r in meta}
indiv = []
with (roh_dir/'roh.hom.indiv').open() as f:
    hdr=f.readline().split(); ix={x:i for i,x in enumerate(hdr)}
    for line in f:
        p=line.split()
        if not p: continue
        sample=p[ix['IID']]
        indiv.append({'sample':sample,'basin':basin[sample],
                      'NSEG':int(p[ix['NSEG']]),'KB':float(p[ix['KB']]),'KBAVG':float(p[ix['KBAVG']])})
assert len(indiv)==118
with (roh_dir/'roh.hom').open() as f:
    hdr=f.readline().split(); n_segments=sum(1 for line in f if line.strip())
assert n_segments==39704
reference_bp=910277320
roh_summary=[]
for b in ['Pearl','Yangtze','Yellow','Huaihe']:
    rr=[r for r in indiv if r['basin']==b]
    fros=[r['KB']*1000/reference_bp for r in rr]
    import statistics
    roh_summary.append({'basin':b,'n':len(rr),'mean_F_ROH':statistics.mean(fros),
                        'sd_F_ROH':statistics.stdev(fros),'mean_NSEG':statistics.mean(r['NSEG'] for r in rr),
                        'total_NSEG':sum(r['NSEG'] for r in rr)})
assert sum(r['total_NSEG'] for r in roh_summary)==n_segments
with (OUT/'roh118_summary_recalculated.tsv').open('w',newline='',encoding='utf-8') as f:
    w=csv.DictWriter(f,fieldnames=list(roh_summary[0]),delimiter='\t');w.writeheader();w.writerows(roh_summary)
roh={'n_samples':118,'n_segments':n_segments,'reference_denominator_bp':reference_bp,
     'formula':'F_ROH=sum PLINK KB*1000/910277320','summary':roh_summary,
     'source_sha256':sha256(roh_dir/'roh.hom.indiv')}
(OUT/'roh118_summary.json').write_text(json.dumps(roh,indent=2)+'\n')
print(json.dumps({'PCA':pca,'ROH':roh},indent=2))
