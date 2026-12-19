#!/usr/bin/env python3
# 32_compare_sens.py  比较 118 尾与 117 尾（剔除 HH-YC001）SNP 树的 Pearl 单系性
import os, re
from collections import Counter
W = os.path.expanduser("~/chiyanzunchuli/genomic/38_cytb_tree")
POP = os.path.expanduser("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")
pop = {}
for l in open(POP):
    f = l.split()
    if len(f) >= 2: pop[f[0]] = f[1]

class N:
    __slots__ = ('ch', 'name', 'bl')
    def __init__(self): self.ch = []; self.name = None; self.bl = None

def load(p):
    s = open(p).read().strip().rstrip(';')
    i = 0
    def sub():
        nonlocal i
        n = N()
        if s[i] == '(':
            i += 1
            while True:
                n.ch.append(sub())
                if s[i] == ',': i += 1; continue
                if s[i] == ')': i += 1; break
        m = re.match(r"[^:,()\s']+", s[i:])
        if m: n.name = m.group(0); i += len(m.group(0))
        if i < len(s) and s[i] == ':':
            i += 1
            m = re.match(r'[-\d.eE+]+', s[i:]); n.bl = float(m.group(0)); i += len(m.group(0))
        return n
    return sub()

def report(path, tag):
    root = load(path)
    def comp(n):
        c = Counter()
        def w(x):
            if not x.ch: c[pop.get(x.name, 'NA')] += 1
            for y in x.ch: w(y)
        w(n); return c
    found = []
    def walk(n):
        if n.ch:
            c = comp(n); t = sum(c.values())
            if set(c.keys()) == {'Pearl'} and t >= 20:
                try: sup = float(n.name)
                except: sup = None
                found.append((t, sup, n.bl))
            for x in n.ch: walk(x)
    walk(root)
    print("%s: Pearl-only clades -> %s" % (tag, found))
    # North 单系性
    north = []
    def walk2(n):
        if n.ch:
            c = comp(n); t = sum(c.values())
            if set(c.keys()) <= {'Yangtze', 'Yellow', 'Huaihe'} and t >= 60:
                try: sup = float(n.name)
                except: sup = None
                north.append((t, sup, dict(c)))
            for x in n.ch: walk2(x)
    walk2(root)
    print("   North-only (>=60 tips) ->", sorted(north, key=lambda x: -x[0])[:3])

report(os.path.join(W, "out/snp118_asc.treefile"), "118 tips")
report(os.path.join(W, "out/snp117_asc2.treefile"), "117 tips (no HH-YC001)")