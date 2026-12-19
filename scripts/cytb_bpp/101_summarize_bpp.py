#!/usr/bin/env python3
# 101_summarize_bpp.py  解析 BPP A01 日志与 mcmc.txt，输出物种界定汇总
import re, sys, collections, json

def parse_log(path):
    txt = open(path, errors="replace").read()
    out = {}
    # 分节
    def section(tag):
        m = re.search(r"\(" + tag + r"\)[^\n]*\n(.*?)(?=\n\([A-Z]\)|\Z)", txt, re.S)
        return m.group(1) if m else ""
    out["A_species_tree"] = section("A")
    out["B_model"] = section("B")
    out["C_delimited"] = section("C")
    out["D_nspecies"] = section("D")
    m = re.search(r"\(A\)\s*Posterior mean.*?\n\s*(\(.*?;)", txt, re.S)
    out["mean_tree"] = m.group(1).strip() if m else ""
    return out

def parse_mcmc(path):
    models = collections.Counter()
    ns = collections.Counter()
    n = 0
    for line in open(path, errors="replace"):
        line = line.strip()
        if not line:
            continue
        n += 1
        k = line.rsplit(";", 1)[-1].strip()
        ns[int(float(k))] += 1
        models[line] += 1
    return n, models, ns

for job in sys.argv[1:]:
    log = f"run_{job}.log"
    mcmc = f"{job}.mcmc.txt"
    print("#" * 70)
    print("###", job)
    try:
        n, models, ns = parse_mcmc(mcmc)
    except FileNotFoundError:
        print("mcmc 文件缺失"); continue
    print(f"样本数 {n}")
    tot = sum(ns.values())
    print("物种数后验:", ", ".join(f"{k}物种={v/tot:.3f}" for k, v in sorted(ns.items())))
    print("前 5 个模型:")
    for m, c in models.most_common(5):
        print(f"  {c/tot:.3f}  {m[:120]}")
    try:
        d = parse_log(log)
        print("--- 日志 (C) 界定物种 ---")
        print(d["C_delimited"].strip()[:600])
        print("--- 日志 (D) 物种数 ---")
        print(d["D_nspecies"].strip()[:300])
        if d["mean_tree"]:
            print("--- 后验均值树 ---"); print(d["mean_tree"][:300])
    except FileNotFoundError:
        print("日志缺失")