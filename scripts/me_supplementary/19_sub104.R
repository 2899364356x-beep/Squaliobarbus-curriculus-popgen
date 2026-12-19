#!/usr/bin/env Rscript
suppressMessages(library(data.table))
G <- "/home/USER/chiyanzunchuli/genomic"
W <- file.path(G, "37_ME_bu")
TB <- file.path(W, "tables")

pop <- fread(file.path(W, "tables", "pop_basin_104.txt"), header = FALSE)
setnames(pop, c("IID", "basin"))

# ---- 通用：从 .raw (0/1/2 计数, -9 缺失) 计算流域 pi 与 Hudson FST ----
hudson <- function(raw, ids) {
  # raw: data.table，第1-6列为 FID IID PAT MAT SEX PHENOTYPE，其后为 SNP
  snpcols <- 7:ncol(raw)
  m <- as.matrix(raw[, ..snpcols])
  m[m < 0] <- NA
  basins <- ids$basin[match(raw$IID, ids$IID)]
  ub <- unique(basins[!is.na(basins)])
  res_pi <- data.table(basin = ub, n = NA_integer_, pi = NA_real_)
  for (k in seq_along(ub)) {
    sub <- m[basins == ub[k], , drop = FALSE]
    n <- nrow(sub)
    ac <- colSums(sub, na.rm = TRUE); nn <- 2 * colSums(!is.na(sub))
    p <- ac / nn; q <- 1 - p
    pi_site <- 2 * p * q * (nn / (nn - 1))
    res_pi[k, `:=`(n = n, pi = mean(pi_site, na.rm = TRUE))]  # 与 pixy 一致：位点等权
  }
  # Hudson FST（比值 of means）
  pairs <- t(combn(ub, 2))
  res_fst <- data.table(p1 = pairs[, 1], p2 = pairs[, 2], fst = NA_real_)
  for (k in seq_len(nrow(pairs))) {
    a <- m[basins == pairs[k, 1], , drop = FALSE]; b <- m[basins == pairs[k, 2], , drop = FALSE]
    ac1 <- colSums(a, na.rm = TRUE); n1 <- 2 * colSums(!is.na(a))
    ac2 <- colSums(b, na.rm = TRUE); n2 <- 2 * colSums(!is.na(b))
    p1 <- ac1 / n1; p2 <- ac2 / n2
    ok <- n1 > 0 & n2 > 0
    Hw <- (2 * p1 * (1 - p1) * n1 / (n1 - 1) + 2 * p2 * (1 - p2) * n2 / (n2 - 1)) / 2
    Hb <- p1 * (1 - p2) + p2 * (1 - p1)
    res_fst[k, fst := 1 - sum(Hw[ok], na.rm = TRUE) / sum(Hb[ok], na.rm = TRUE)]
  }
  list(pi = res_pi, fst = res_fst)
}

raw104 <- fread(file.path(TB, "sub104.raw"), skip = 1, header = FALSE)
setnames(raw104, 1:6, c("FID", "IID", "PAT", "MAT", "SEX", "PHENO"))
r104 <- hudson(raw104, pop)
cat("---- 104 尾无关个体 (92,436 SNP) ----\n")
print(r104$pi); print(r104$fst)
fwrite(r104$pi,  file.path(TB, "12_sub104_pi.tsv"),  sep = "\t")
fwrite(r104$fst, file.path(TB, "12_sub104_fst.tsv"), sep = "\t")

raw118 <- fread(file.path(TB, "sub118.raw"), skip = 1, header = FALSE)
setnames(raw118, 1:6, c("FID", "IID", "PAT", "MAT", "SEX", "PHENO"))
set.seed(1)
if (ncol(raw118) - 6 > 120000) {
  keep_cols <- c(1:6, sort(sample(7:ncol(raw118), 120000)))
  raw118 <- raw118[, ..keep_cols]
}
pop118 <- fread(file.path(G, "12.多样性与分化", "inputs", "pop_basin.txt"), header = FALSE)
setnames(pop118, c("IID", "basin"))
r118 <- hudson(raw118, pop118)
cat("---- 118 尾全样本 (同口径抽样) ----\n")
print(r118$pi); print(r118$fst)
fwrite(r118$pi,  file.path(TB, "12_sub118_pi.tsv"),  sep = "\t")
fwrite(r118$fst, file.path(TB, "12_sub118_fst.tsv"), sep = "\t")

cmp <- merge(r118$fst, r104$fst, by = c("p1", "p2"), suffixes = c("_118", "_104"))
cmp[, abs_diff := round(abs(fst_118 - fst_104), 5)]
cmp[, rel := round(abs_diff / fst_118, 4)]
fwrite(cmp, file.path(TB, "12_kinship_subset_delta.tsv"), sep = "\t")
cat("---- FST 118 vs 104 ----\n"); print(cmp)
