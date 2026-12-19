#!/usr/bin/env python3
# 26_snpeff_candidates.py  从 cand.ann.vcf 抽出 HIGH/MODERATE 变异，按候选窗口汇总成 ME 风格候选表
import sys, collections

G = '/home/USER/chiyanzunchuli/genomic'
W = G + '/37_ME_bu/tables/snpeff'
CW = G + '/16.选择清除与候选基因/tables/16_candidate_windows_origin.txt'

# 窗口统计量
win = {}
with open(CW) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    idx = {k: i for i, k in enumerate(hdr)}
    for line in f:
        fl = line.rstrip('\n').split('\t')
        if len(fl) <= idx['is_candidate']:
            continue
        if fl[idx['is_candidate']] != 'True':
            continue
        key = (fl[idx['chromosome']], int(fl[idx['window_pos_1']]), int(fl[idx['window_pos_2']]))
        win[key] = (float(fl[idx['pearl_fst']]), float(fl[idx['mean_fst_all']]))

rows = []
cnt = collections.Counter()
impact_win = collections.Counter()
for line in open(W + '/cand.ann.vcf'):
    if line.startswith('#'):
        continue
    fl = line.rstrip('\n').split('\t')
    chrom, pos, ref, alt, info = fl[0], int(fl[1]), fl[3], fl[4], fl[7]
    ann = None
    for kv in info.split(';'):
        if kv.startswith('ANN='):
            ann = kv[4:]
            break
    if not ann:
        continue
    # 找所属窗口
    wkey = None
    for (c, s, e) in win:
        if c == chrom and s <= pos <= e:
            wkey = (c, s, e)
            break
    if wkey is None:
        continue
    pfst = win[wkey][0]
    # 每个转录本的注释
    for al in ann.split(','):
        f = al.split('|')
        if len(f) < 5:
            continue
        eff, imp, gene = f[1], f[2], f[3]
        cnt[(eff, imp)] += 1
        if imp in ('HIGH', 'MODERATE'):
            rows.append('%s\t%d\t%s:%d-%d\t%.4f\t%s\t%s\t%s\t%s>%s' % (
                chrom, pos, wkey[0], wkey[1], wkey[2], pfst, gene, eff, imp, ref, alt))
            impact_win[(wkey, imp)] += 1

with open(W + '/26_high_mod_variants.tsv', 'w') as f:
    f.write('chrom\tpos\twindow\tpearl_fst\tgene\teffect\timpact\tchange\n')
    f.write('\n'.join(rows) + '\n')

# 窗口级汇总
per = collections.defaultdict(lambda: collections.Counter())
for r in rows:
    fl = r.split('\t')
    per[(fl[2], fl[3])][fl[6]] += 1
with open(W + '/26_candidate_windows_summary.tsv', 'w') as f:
    f.write('window\tpearl_fst\tn_HIGH\tn_MODERATE\n')
    for k, v in sorted(per.items(), key=lambda x: -float(x[0][1])):
        f.write('%s\t%s\t%d\t%d\n' % (k[0], k[1], v['HIGH'], v['MODERATE']))

print('HIGH+MOD variants:', len(rows))
print('windows with HIGH/MOD:', len(per))
top = sorted(per.items(), key=lambda x: -float(x[0][1]))[:10]
for k, v in top:
    print(k, dict(v))
