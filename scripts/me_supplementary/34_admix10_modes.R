#!/usr/bin/env Rscript
# 34_admix10_modes.R  按 pong 的判定逻辑（列相关对齐 + Jaccard 相似度 + 0.97 模式阈值）评估 10 seed 聚类稳定性
base <- "/home/USER/chiyanzunchuli/genomic/37_ME_bu/admix10s"
outdir <- dirname(base)

align_q <- function(ref, q) {
  k <- ncol(ref)
  cors <- matrix(NA, k, k)
  for (i in 1:k) for (j in 1:k) cors[i, j] <- suppressWarnings(cor(ref[, i], q[, j]))
  used <- rep(FALSE, k); map <- integer(k)
  for (step in 1:k) {
    best <- -Inf; bi <- NA; bj <- NA
    for (i in 1:k) for (j in 1:k) {
      if (!used[j] && !is.na(cors[i, j]) && cors[i, j] > best) { best <- cors[i, j]; bi <- i; bj <- j }
    }
    used[bj] <- TRUE; map[bi] <- bj
  }
  q[, map, drop = FALSE]
}

jaccard_mem <- function(m1, m2, k) {
  vals <- numeric(k)
  for (c in 1:k) {
    a <- which(m1 == c); b <- which(m2 == c)
    vals[c] <- length(intersect(a, b)) / max(1, length(union(a, b)))
  }
  mean(vals)
}

res <- data.frame()
sims <- list()
for (k in 2:8) {
  files <- sprintf("%s/K%d_s%d/admix.thin.%d.Q", base, k, 1:10, k)
  files <- files[file.exists(files)]
  if (length(files) < 3) next
  Qs <- lapply(files, function(f) as.matrix(read.table(f)))
  ref <- Qs[[1]]
  aligned <- lapply(Qs, function(q) align_q(ref, q))
  mem <- lapply(aligned, function(q) max.col(q, ties.method = "first"))
  n <- length(Qs)
  sim <- matrix(1, n, n)
  for (i in seq_len(n - 1)) for (j in (i + 1):n) {
    s <- jaccard_mem(mem[[i]], mem[[j]], k)
    sim[i, j] <- s; sim[j, i] <- s
  }
  hc <- hclust(as.dist(1 - sim), method = "complete")
  nmodes <- length(unique(cutree(hc, h = 0.03)))
  offdiag <- sim[upper.tri(sim)]
  res <- rbind(res, data.frame(K = k, n_runs = n,
                               mean_pairwise_jaccard = round(mean(offdiag), 4),
                               min_pairwise_jaccard = round(min(offdiag), 4),
                               n_modes_jaccard097 = nmodes))
  sims[[as.character(k)]] <- sim
  write.table(sim, sprintf("%s/34_admix10_sim_K%d.tsv", outdir, k), sep = "\t",
              quote = FALSE, col.names = FALSE)
}
write.table(res, sprintf("%s/34_admix10_modes.tsv", outdir), sep = "\t", quote = FALSE, row.names = FALSE)

cv <- read.table(sprintf("%s/cv_all.tsv", base), header = FALSE, sep = "\t",
                 col.names = c("run", "K", "cv"), stringsAsFactors = FALSE)
cv$K <- as.integer(sub("K([0-9]+)_s.*", "\\1", cv$run))
cv <- cv[!is.na(cv$cv), ]
agg <- aggregate(cv ~ K, cv, function(x) c(min = min(x), max = max(x), mean = mean(x)))
cvtab <- data.frame(K = agg$K, cv_min = round(agg$cv[, "min"], 5),
                    cv_max = round(agg$cv[, "max"], 5), cv_mean = round(agg$cv[, "mean"], 5))
write.table(cvtab, sprintf("%s/34_admix10_cv.tsv", outdir), sep = "\t", quote = FALSE, row.names = FALSE)
print(res)
print(cvtab)
cat("MODES_DONE\n")
