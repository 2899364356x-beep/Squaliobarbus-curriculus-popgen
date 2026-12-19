import re, statistics, collections

def stats(path):
    th = collections.defaultdict(list)
    tau = collections.defaultdict(list)
    pat_tip = re.compile(r"\b(Pearl|Yangtze|Yellow|Huaihe) #([0-9.]+): ([0-9.]+)")
    pat_pair = re.compile(r"\(Yellow: [0-9.]+, Huaihe: [0-9.]+\) #([0-9.]+): ([0-9.]+)")
    pat_root = re.compile(r"\) #([0-9.]+): ([0-9.]+)\s*;")
    n = 0
    for line in open(path):
        line = line.strip()
        if not line:
            continue
        n += 1
        for m in pat_tip.finditer(line):
            th[m.group(1)].append(float(m.group(2)))
        m = pat_pair.search(line)
        if m:
            th["HuaiheYellow"].append(float(m.group(1)))
            tau["t_YH"].append(float(m.group(2)))
        m = pat_root.search(line)
        if m:
            tau["t_root"].append(float(m.group(1)))
    print(f"# {path}  样本 {n}")
    for k, v in th.items():
        print(f"  theta_{k}: mean={statistics.mean(v):.6f}  sd={statistics.pstdev(v):.6f}  n={len(v)}")
    for k, v in tau.items():
        print(f"  tau_{k}: mean={statistics.mean(v):.6f}  sd={statistics.pstdev(v):.6f}  n={len(v)}")

for f in ("A01_s1.mcmc.txt", "A01_s2.mcmc.txt"):
    stats(f)