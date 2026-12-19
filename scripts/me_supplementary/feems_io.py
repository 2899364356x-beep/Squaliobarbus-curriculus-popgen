#!/usr/bin/env python3
# feems_io.py  PLINK .bed 读取备用实现（不依赖 pandas-plink）
import numpy as np

_MAP = {0: np.nan, 1: np.nan, 2: np.nan, 3: np.nan}  # placeholder


def read_bed(prefix):
    """返回 (bim, fam, G)，G 形状 (n_snps, n_inds)，取值为 0/1/2/nan（按 A1 剂量计数）。"""
    fam = []
    for line in open(prefix + '.fam'):
        f = line.split()
        fam.append((f[0], f[1]))
    bim = []
    for line in open(prefix + '.bim'):
        f = line.split()
        bim.append((f[0], f[1], f[3], f[4], f[5]))
    n_ind = len(fam)
    n_snp = len(bim)
    with open(prefix + '.bed', 'rb') as fh:
        magic = fh.read(3)
        if magic[:2] != b'\x6c\x1b':
            raise ValueError('bad .bed magic')
        data = np.frombuffer(fh.read(), dtype=np.uint8)
    per_snp = (n_ind + 3) // 4
    if data.size < per_snp * n_snp:
        raise ValueError('bed size mismatch')
    data = data[: per_snp * n_snp].reshape(n_snp, per_snp)
    # 每个字节 4 个个体的 2-bit 编码（LSB 优先）
    codes = np.zeros((n_snp, per_snp * 4), dtype=np.uint8)
    for k in range(4):
        codes[:, k::4] = (data >> (2 * k)) & 3
    codes = codes[:, :n_ind]
    # 00 -> 0 拷贝(A1), 10 -> 1 杂合, 11 -> 2 拷贝(A2), 01 -> 缺失
    G = np.full(codes.shape, np.nan, dtype=float)
    G[codes == 0] = 0.0
    G[codes == 2] = 1.0
    G[codes == 3] = 2.0
    return bim, fam, G
