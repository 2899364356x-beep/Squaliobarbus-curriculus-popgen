#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables"); setwd(OUT)

bim <- fread(file.path(D, "15.环境关联分析GEA/inputs/gea100k.bim"))
raw <- fread(file.path(D, "15.环境关联分析GEA/inputs/gea100k_A.raw"))
A <- as.matrix(raw[, 7:ncol(raw), with = FALSE]); storage.mode(A) <- "double"
pop <- fread(file.path(D, "10.analysis_set/pop130.txt"), header = FALSE)
setnames(pop, c("IID", "site"))
env <- fread(file.path(D, "13.环境变量与采样地图/tables/13_env_reduced_origin.txt"))
env[, site := gsub("_", "-", site)]
pop[, site := gsub("_", "-", site)]
pop <- merge(pop, env[, .(site, basin)], by = "site")
pop <- pop[!grepl("^HH-ZZ", IID) & !is.na(basin)]
A <- A[match(pop$IID, raw$IID), ]
keep <- pop
n_by_basin <- keep[, .N, by = basin][order(N)]
print(n_by_basin); nmin <- min(n_by_basin$N)

hudson <- function(p1, p2, n1, n2) {
  num <- (p1 - p2)^2 - p1 * (1 - p1) / (n1 - 1) - p2 * (1 - p2) / (n2 - 1)
  den <- p1 * (1 - p2) + p2 * (1 - p1)
  ok <- !is.na(num) & !is.na(den) & den > 0
  sum(num[ok]) / sum(den[ok])
}
pifun <- function(p, n) mean(2 * p * (1 - p) * n / (n - 1), na.rm = TRUE)

set.seed(42); B <- 100; bs <- n_by_basin$basin
res <- rbindlist(lapply(seq_len(B), function(b) {
  idx <- unlist(lapply(bs, function(bb) { pool <- which(keep$basin == bb); pool[sample.int(length(pool), nmin)] }))
  sub <- keep[idx]; M <- A[idx, , drop = FALSE]; M[M < 0] <- NA
  out <- data.table(rep = b)
  for (i in 1:(length(bs) - 1)) for (j in (i + 1):length(bs)) {
    i1 <- which(sub$basin == bs[i]); i2 <- which(sub$basin == bs[j])
    p1 <- colSums(M[i1, , drop = FALSE], na.rm = TRUE) / (2 * length(i1))
    p2 <- colSums(M[i2, , drop = FALSE], na.rm = TRUE) / (2 * length(i2))
    set(out, j = paste0("FST_", bs[i], "_", bs[j]), value = hudson(p1, p2, 2 * length(i1), 2 * length(i2)))
  }
  for (bb in bs) { ii <- which(sub$basin == bb)
    p <- colSums(M[ii, , drop = FALSE], na.rm = TRUE) / (2 * length(ii))
    set(out, j = paste0("pi_", bb), value = pifun(p, 2 * length(ii))) }
  out
}))
summ <- rbindlist(lapply(setdiff(names(res), "rep"), function(v) {
  x <- res[[v]]
  data.table(stat = v, mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE),
             q025 = quantile(x, 0.025, na.rm = TRUE), q975 = quantile(x, 0.975, na.rm = TRUE)) }))
fwrite(res, "09_balanced_resample_100reps.tsv", sep = "\t")
fwrite(summ, "09_balanced_resample_summary.tsv", sep = "\t")
sink("09_balanced_resample_summary.txt")
cat("== 平衡样本量重抽样（每流域 n =", nmin, "，100 次，88,005 SNP 面板）==\n"); print(summ)
cat("\n判读：95% 区间窄、流域间相对大小不变 = 结论不依赖流域样本量不均\n")
sink()
cat("DONE 09\n")
