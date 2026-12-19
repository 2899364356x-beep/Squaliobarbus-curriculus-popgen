#!/usr/bin/env python3
import csv, hashlib, json
from pathlib import Path

G = Path('/home/USER/chiyanzunchuli/genomic')
SRC = G / '35_subset118'
OUT = G / '36_corrected118_20261130'
META = OUT / 'metadata'
META.mkdir(parents=True, exist_ok=True)

keep = [x.strip() for x in (SRC / 'keep118_1col.txt').read_text().splitlines() if x.strip()]
site = {}
for line in (SRC / 'pop_site118.txt').read_text().splitlines():
    p = line.split()
    if len(p) >= 2:
        site[p[0]] = p[1]
basin130 = {}
for line in (G / 'pop_basin.link.txt').read_text().splitlines():
    p = line.split()
    if len(p) >= 2:
        basin130[p[0]] = p[1]

assert len(keep) == len(set(keep)) == 118, 'keep118 must contain 118 unique samples'
assert set(keep) == set(site), 'sample and site maps differ'
assert not any(s.startswith('HH-ZZ') for s in keep), 'HH-ZZ must be excluded'
assert set(keep) <= set(basin130), 'missing basin assignment'

rows = []
for sample in keep:
    s = site[sample]
    b = basin130[sample]
    assert not (s == 'HH-ZZ'), 'HH-ZZ site leaked into final cohort'
    if s.startswith(('HSH', 'LJ', 'LQJ', 'XJ', 'YJ')):
        expected = 'Pearl'
    elif s.startswith('CJ'):
        expected = 'Yangtze'
    elif s.startswith('HH-'):
        expected = 'Yellow'
    elif s.startswith('HHu-'):
        expected = 'Huaihe'
    else:
        raise ValueError(s)
    assert b == expected, (sample, s, b, expected)
    alias = 'HH-XX008' if sample == 'HH_XX008' else sample
    rows.append({'sample': sample, 'site': s, 'basin': b, 'bam_alias': alias})

counts = {b: sum(r['basin'] == b for r in rows) for b in ['Pearl', 'Yangtze', 'Yellow', 'Huaihe']}
assert counts == {'Pearl': 41, 'Yangtze': 23, 'Yellow': 26, 'Huaihe': 28}, counts
assert len({r['site'] for r in rows}) == 15

with (META / 'samples118.tsv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=['sample', 'site', 'basin', 'bam_alias'], delimiter='\t')
    w.writeheader(); w.writerows(rows)
for b in counts:
    (META / f'keep_{b}.txt').write_text('\n'.join(r['sample'] for r in rows if r['basin'] == b) + '\n')
(META / 'keep_north77.txt').write_text('\n'.join(r['sample'] for r in rows if r['basin'] != 'Pearl') + '\n')
(META / 'sites15.txt').write_text('\n'.join(sorted({r['site'] for r in rows})) + '\n')
(META / 'sites14_landscape.txt').write_text('\n'.join(sorted({r['site'] for r in rows if r['site'] != 'HSH-HC'})) + '\n')

def sha256(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()

manifest = {
    'cohort': 'final118',
    'n_samples': len(rows),
    'n_sites': len({r['site'] for r in rows}),
    'basin_counts': counts,
    'excluded_site': 'HH-ZZ',
    'landscape_excluded_site': 'HSH-HC',
    'source_files': {}
}
for p in [SRC / 'keep118_1col.txt', SRC / 'pop_site118.txt', G / 'pop_basin.link.txt', SRC / 'snp118.vcf.gz']:
    manifest['source_files'][str(p)] = {'bytes': p.stat().st_size, 'sha256': sha256(p)}
(OUT / 'results' / 'cohort_manifest.json').write_text(json.dumps(manifest, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
print(json.dumps(manifest, ensure_ascii=False, indent=2))
