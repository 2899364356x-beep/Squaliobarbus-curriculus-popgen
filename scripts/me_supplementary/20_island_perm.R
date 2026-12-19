#!/usr/bin/env Rscript
suppressMessages(library(data.table))
G <- "/home/USER/chiyanzunchuli/genomic"
f <- file.path(G, "12.多样性与分化", "outputs", "basin_50kb_fst.txt")
d <- fread(f)
north <- c("Yangtze", "Yellow", "Huaihe")
d[, pair := paste(pmin(pop1, pop2), pmax(pop1, pop2), sep = "_")]
sub <- d[(pop1 == "Pearl" & pop2 %in% north) | (pop2 == "Pearl" & pop1 %in% north)]
w <- sub[, .(fst = mean(avg_wc_fst, na.rm = TRUE)), by = .(chromosome, window_pos_1)]
setorder(w, chromosome, window_pos_1)
thr <- as.numeric(quantile(w$fst, 0.95, na.rm = TRUE))
cat("全基因组窗口FST 95百分位阈值 =", round(thr, 4), " 窗口数 =", nrow(w), "\n")

regions <- data.table(
  id = c("chr1:19.30-19.45", "chr1:32.90-33.05", "chr2:13.60-13.75", "chr7:29.90-30.05",
         "chr10:20.45-20.60", "chr10:23.25-23.40", "chr12:15.15-15.35", "chr12:19.40-19.55",
         "chr15:21.00-21.20", "chr21:19.55-19.70", "chr24:11.00-11.20"),
  chrom = c(1, 1, 2, 7, 10, 10, 12, 12, 15, 21, 24),
  start = c(19300001, 32900001, 13600001, 29900001, 20450001, 23250001,
            15150001, 19400001, 21000001, 19550001, 11000001)
)

set.seed(42)
res <- rbindlist(lapply(seq_len(nrow(regions)), function(i) {
  r <- regions[i]
  chr <- r$chrom
  x <- w[chromosome == chr]
  pos <- (r$start - 1) / 50000 + 1          # 1-based window index on the 50 kb grid
  idx <- match(pos + 0:2, (x$window_pos_1 - 1) / 50000 + 1)
  obs_vals <- x$fst[idx]
  obs <- all(obs_vals > thr, na.rm = TRUE)
  n <- nrow(x); keep <- !is.na(x$fst)
  vals <- x$fst[keep]; npad <- length(vals)
  cnt <- 0L
  for (p in seq_len(10000)) {
    perm <- vals[sample.int(npad, npad, replace = FALSE)]
    # 用同一索引窗口在打乱序列上的相对位置取值
    if (all(perm[idx] > thr)) cnt <- cnt + 1L
  }
  data.table(region = r$id, chrom = chr, n_windows = length(idx), observed = obs,
             fst_values = paste(round(obs_vals, 3), collapse = "/"),
             perms = cnt, P = (cnt + 1) / 10001)
}))
print(res)
fwrite(res, file.path(G, "37_ME_bu", "tables", "13_island_permutation_all11.tsv"), sep = "\t")

# 全基因组游程：连续 >=3 个窗口全部 > 阈值的段数，随机期望
run_obs <- 0L
for (chr in unique(w$chromosome)) {
  v <- w[chromosome == chr]$fst
  rr <- rle(!is.na(v) & v > thr)
  run_obs <- run_obs + sum(rr$lengths[rr$values] >= 3)
}
cnt <- 0L
for (p in seq_len(1000)) {
  tot <- 0L
  for (chr in unique(w$chromosome)) {
    v <- w[chromosome == chr]$fst
    perm <- v[sample.int(length(v), length(v), replace = FALSE)]
    rr <- rle(!is.na(perm) & perm > thr)
    tot <- tot + sum(rr$lengths[rr$values] >= 3)
  }
  if (tot >= run_obs) cnt <- cnt + 1L
}
cat("全基因组>=3窗口游程:", run_obs, " 置换均值近似 P =", (cnt + 1) / 1001, "\n")
