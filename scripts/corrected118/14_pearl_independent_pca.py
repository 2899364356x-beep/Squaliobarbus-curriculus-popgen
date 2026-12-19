# -*- coding: utf-8 -*-
from pathlib import Path
import json
import numpy as np
import pandas as pd

ROOT = Path(r"C:\Users\USER\Desktop\3\赤眼鳟_修复版_20261130")
OUT = ROOT / "pearl_internal"
RAW = Path(r"C:\Users\USER\Desktop\dsh\qcmaf\data\maf005_A.raw")
KEEP = Path(r"C:\Users\USER\Desktop\vector_data_20261108\02_118尾重算\keep118_1col.txt")
RNG = np.random.default_rng(20261130)
NPERM = 9999

def site_of(iid):
    return iid.rsplit("_", 1)[0].rsplit("-", 1)[0] + "-" + iid.rsplit("_", 1)[0].rsplit("-", 1)[1][:2] if False else iid.replace("_", "-")[:-3]

def permanova(scores, groups, nperm=NPERM, seed=20261130):
    scores = np.asarray(scores, float)
    groups = np.asarray(groups)
    n = len(groups)
    total = ((scores - scores.mean(axis=0)) ** 2).sum()
    def ss_between(g):
        ss = 0.0
        for x in np.unique(g):
            z = scores[g == x]
            ss += len(z) * ((z.mean(axis=0) - scores.mean(axis=0)) ** 2).sum()
        return ss
    between = ss_between(groups)
    r2 = between / total
    df1 = len(np.unique(groups)) - 1
    df2 = n - df1 - 1
    f = (between / df1) / ((total - between) / df2)
    rng = np.random.default_rng(seed)
    exceed = 0
    for _ in range(nperm):
        if ss_between(rng.permutation(groups)) >= between - 1e-12:
            exceed += 1
    p = (exceed + 1) / (nperm + 1)
    return {"n": int(n), "groups": int(df1 + 1), "R2": float(r2), "F": float(f), "P": float(p), "permutations": int(nperm)}

def bh(p):
    p = np.asarray(p, float)
    order = np.argsort(p)
    q = np.empty_like(p)
    vals = p[order] * len(p) / np.arange(1, len(p) + 1)
    vals = np.minimum.accumulate(vals[::-1])[::-1]
    q[order] = np.minimum(vals, 1)
    return q

def main():
    df = pd.read_csv(RAW, sep=r"\s+", low_memory=False)
    ids_all = df.IID.astype(str).to_numpy()
    sites_all = np.array([x.replace("_", "-")[:-3] for x in ids_all])
    pearl_prefix = ("HSH-HC", "LJ-LZ", "LQJ-LZ", "XJ-GP", "XJ-WZ", "YJ-GG")
    take = np.array([x.startswith(pearl_prefix) for x in sites_all])
    df = df.iloc[np.where(take)[0]].copy()
    ids = df.IID.astype(str).to_numpy()
    sites = np.array([x.replace("_", "-")[:-3] for x in ids])
    assert len(ids) == 41
    assert dict(pd.Series(sites).value_counts()) == {"LJ-LZ":10,"XJ-WZ":10,"XJ-GP":9,"LQJ-LZ":6,"YJ-GG":4,"HSH-HC":2}
    snp = df.iloc[:, 6:].apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    snp[snp == -9] = np.nan
    individual_missing = np.isnan(snp).mean(axis=1)
    miss = np.isnan(snp).mean(axis=0)
    with np.errstate(invalid="ignore"):
        af = np.nanmean(snp, axis=0) / 2.0
    maf = np.minimum(af, 1-af)
    ok = (miss <= 0.20) & (maf >= 0.05)
    Y = snp[:, ok]
    means = np.nanmean(Y, axis=0)
    ii = np.where(np.isnan(Y))
    Y[ii] = means[ii[1]]
    Y -= Y.mean(axis=0)
    U, S, Vt = np.linalg.svd(Y, full_matrices=False)
    eig = S**2 / (len(ids)-1)
    explained = eig / eig.sum()
    scores = U * S
    score_df = pd.DataFrame({"IID":ids,"site":sites,"individual_missing_rate":individual_missing})
    for k in range(20):
        score_df[f"PC{k+1}"] = scores[:,k]
    score_df.to_csv(OUT / "pearl41_independent_PCA_scores.tsv", sep="\t", index=False)
    pd.DataFrame({"PC":np.arange(1,len(eig)+1),"eigenvalue":eig,"explained_fraction":explained}).to_csv(OUT / "pearl41_independent_PCA_eigenvalues.tsv", sep="\t", index=False)
    X20 = scores[:,:20]
    results = {}
    results["six_sites"] = permanova(X20, sites)
    keep5 = sites != "HSH-HC"
    results["five_sites_without_HSH"] = permanova(X20[keep5], sites[keep5], seed=20261131)
    keep_no_yj = sites != "YJ-GG"
    results["without_YJ"] = permanova(X20[keep_no_yj], sites[keep_no_yj], seed=20261132)
    keep_no_lq007 = ids != "LQJ-LZ007"
    results["without_HSH_and_LQJ007"] = permanova(X20[keep5 & keep_no_lq007], sites[keep5 & keep_no_lq007], seed=20261133)
    miss = individual_missing
    Z = np.column_stack([np.ones(len(miss)), miss])
    resid = scores - Z @ np.linalg.lstsq(Z, scores, rcond=None)[0]
    results["five_sites_missingness_residualized"] = permanova(resid[keep5,:20], sites[keep5], seed=20261134)
    pairs = []
    uniq = sorted(np.unique(sites))
    for i,a in enumerate(uniq):
        for b in uniq[i+1:]:
            ix = (sites==a)|(sites==b)
            r = permanova(X20[ix], sites[ix], nperm=1999, seed=20261200+len(pairs))
            pairs.append({"site1":a,"site2":b,"n1":int((sites==a).sum()),"n2":int((sites==b).sum()),**r})
    pairdf = pd.DataFrame(pairs)
    pairdf["P_BH"] = bh(pairdf.P)
    pairdf.to_csv(OUT / "pearl41_independent_PCA_pairwise_PERMANOVA.tsv", sep="\t", index=False)
    axis_rows = []
    for k in (2, 5, 10, 20, 30, 40):
        axis_rows.append({"analysis":"six_sites","n_axes":k,**permanova(scores[:,:k],sites,seed=20261300+k)})
        axis_rows.append({"analysis":"five_sites_without_HSH","n_axes":k,**permanova(scores[keep5,:k],sites[keep5],seed=20261400+k)})
        axis_rows.append({"analysis":"five_sites_missingness_residualized","n_axes":k,**permanova(resid[keep5,:k],sites[keep5],seed=20261500+k)})
    axis_df = pd.DataFrame(axis_rows)
    axis_df.to_csv(OUT / "pearl41_independent_PCA_axis_sensitivity.tsv",sep="\t",index=False)
    summary = {
        "input_individuals": int(len(ids)),
        "input_SNPs": int(snp.shape[1]),
        "retained_SNPs_missing_le_0.20_and_Pearl_MAF_ge_0.05": int(Y.shape[1]),
        "PC1_percent": float(100*explained[0]),
        "PC2_percent": float(100*explained[1]),
        "PC20_cumulative_percent": float(100*explained[:20].sum()),
        "permanova_space": "first 20 within-Pearl PCs; Euclidean distance",
        "tests": results,
        "axis_sensitivity": axis_rows,
        "YJ_pairwise_after_BH": pairdf[(pairdf.site1=="YJ-GG")|(pairdf.site2=="YJ-GG")].to_dict(orient="records")
    }
    (OUT / "pearl41_independent_PCA_summary.json").write_text(json.dumps(summary,ensure_ascii=False,indent=2),encoding="utf-8")
    print(json.dumps(summary,ensure_ascii=False,indent=2))

if __name__ == "__main__":
    main()
