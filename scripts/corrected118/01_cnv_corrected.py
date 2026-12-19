#!/usr/bin/env python3
import csv, json, math, statistics
from pathlib import Path

G = Path('/home/USER/chiyanzunchuli/genomic')
P = G / '29_CNV_139'
OUT = G / '36_corrected118_20261130'
META = OUT / 'metadata'
RES = OUT / 'results'

samples = list(csv.DictReader((META / 'samples118.tsv').open(encoding='utf-8'), delimiter='\t'))
assert len(samples) == 118
basin = {r['sample']: r['basin'] for r in samples}
alias_to_sample = {r['bam_alias']: r['sample'] for r in samples}
lengths = []
windows = []
for line in (P / 'windows.bed').read_text().splitlines():
    p = line.split('\t')
    if len(p) >= 3:
        c, s, e = p[0], int(p[1]), int(p[2])
        assert e > s
        windows.append((c, s, e)); lengths.append(e - s)
assert len(windows) == 9127

per_sample = []
missing_files = []
for r in samples:
    sample = r['sample']; alias = r['bam_alias']
    fn = P / 'per_bam' / f'{alias}.depth'
    if not fn.exists():
        missing_files.append(str(fn)); continue
    depth_sum = [float(x) for x in fn.read_text().split()]
    assert len(depth_sum) == len(lengths), (sample, len(depth_sum))
    depth = [x / L for x, L in zip(depth_sum, lengths)]
    med = statistics.median(depth)
    ndel = ndup = nnormal = 0
    zero = 0
    if med <= 0:
        raise ValueError(f'nonpositive median depth: {sample}')
    for x in depth:
        if x == 0:
            ndel += 1; zero += 1
        else:
            lr = math.log2(x / med)
            if lr > 0.25: ndup += 1
            elif lr < -0.25: ndel += 1
            else: nnormal += 1
    assert ndel + ndup + nnormal == len(depth)
    per_sample.append({
        'sample': sample, 'bam_alias': alias, 'site': r['site'], 'basin': r['basin'],
        'n_windows': len(depth), 'median_depth_per_bp': med,
        'n_deletion': ndel, 'n_duplication': ndup, 'n_normal': nnormal,
        'n_zero_depth': zero,
        'deletion_pct': 100 * ndel / len(depth),
        'duplication_pct': 100 * ndup / len(depth)
    })
assert not missing_files, missing_files
assert len(per_sample) == 118

fields = list(per_sample[0])
with (RES / 'cnv118_per_sample_length_normalized.tsv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=fields, delimiter='\t'); w.writeheader(); w.writerows(per_sample)

def mean(xs): return statistics.mean(xs)
def sd(xs): return statistics.stdev(xs) if len(xs) > 1 else float('nan')
def welch(a, b):
    ma, mb = mean(a), mean(b); va, vb = statistics.variance(a), statistics.variance(b)
    na, nb = len(a), len(b)
    se2 = va / na + vb / nb
    t = (ma - mb) / math.sqrt(se2)
    df = se2 ** 2 / ((va / na) ** 2 / (na - 1) + (vb / nb) ** 2 / (nb - 1))
    return {'mean_a': ma, 'mean_b': mb, 'difference_a_minus_b': ma-mb, 't': t, 'df': df, 'n_a': na, 'n_b': nb}

summary = []
for b in ['Pearl', 'Yangtze', 'Yellow', 'Huaihe']:
    rr = [r for r in per_sample if r['basin'] == b]
    summary.append({
        'basin': b, 'n_samples': len(rr),
        'total_sample_windows': sum(r['n_windows'] for r in rr),
        'deletion_pct_mean_of_samples': mean([r['deletion_pct'] for r in rr]),
        'deletion_pct_sd': sd([r['deletion_pct'] for r in rr]),
        'duplication_pct_mean_of_samples': mean([r['duplication_pct'] for r in rr]),
        'duplication_pct_sd': sd([r['duplication_pct'] for r in rr]),
        'deletion_pct_pooled_windows': 100 * sum(r['n_deletion'] for r in rr) / sum(r['n_windows'] for r in rr),
        'duplication_pct_pooled_windows': 100 * sum(r['n_duplication'] for r in rr) / sum(r['n_windows'] for r in rr)
    })
with (RES / 'cnv118_basin_summary.tsv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0]), delimiter='\t'); w.writeheader(); w.writerows(summary)

north = [r for r in per_sample if r['basin'] != 'Pearl']
pearl = [r for r in per_sample if r['basin'] == 'Pearl']
tests = {
    'deletion_North_minus_Pearl': welch([r['deletion_pct'] for r in north], [r['deletion_pct'] for r in pearl]),
    'duplication_North_minus_Pearl': welch([r['duplication_pct'] for r in north], [r['duplication_pct'] for r in pearl])
}
from scipy.stats import t as student_t
for result in tests.values():
    result['P_two_sided'] = float(2 * student_t.sf(abs(result['t']), result['df']))
    result['test'] = 'Welch two-sample t-test on per-individual percentages, two-sided'
with (RES / 'cnv118_welch_tests.json').open('w', encoding='utf-8') as f:
    json.dump(tests, f, ensure_ascii=False, indent=2)
qc = {
    'n_samples': len(per_sample), 'n_windows_per_sample': len(windows),
    'total_sample_windows': sum(r['n_windows'] for r in per_sample),
    'window_length_min_bp': min(lengths), 'window_length_max_bp': max(lengths),
    'n_windows_shorter_than_100kb': sum(L < 100000 for L in lengths),
    'normalization': 'samtools bedcov total depth divided by actual window length; per-sample median across 9127 windows',
    'calling': 'zero depth is deletion; otherwise log2(depth_per_bp / individual_median_depth_per_bp), duplication >0.25, deletion <-0.25',
    'alias_handling': 'HH-XX008 in BAM mapped to HH_XX008 in metadata',
    'welch_tests': tests
}
(RES / 'cnv118_qc.json').write_text(json.dumps(qc, ensure_ascii=False, indent=2) + '\n', encoding='utf-8')
print(json.dumps(qc, ensure_ascii=False, indent=2))
for row in summary: print(row)
