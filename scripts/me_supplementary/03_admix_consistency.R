#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
AD <- file.path(D, "0.9-2Adminxture")

read_q <- function(k, rep) {
  f <- file.path(AD, sprintf("K%d_rep%d", k, rep), sprintf("admix.thin.%d.Q", k))
  if (!file.exists(f)) return(NULL)
  as.matrix(fread(f, header = FALSE))
}
cvraw <- fread(file.path(AD, "cv_all.csv"))
kcol <- names(cvraw)[grep("^K$|^k$", names(cvraw))]
cvcol <- names(cvraw)[grep("CV|^cv$", names(cvraw), ignore.case = TRUE)]
cv <- if (length(kcol) && length(cvcol)) data.table(K = cvraw[[kcol[1]]], CV = cvraw[[cvcol[1]]]) else
      data.table(K = cvraw[[1]], CV = cvraw[[ncol(cvraw)]])

align_greedy <- function(A, B) {
  k <- ncol(A); used <- rep(FALSE, k); idx <- integer(k); cm <- cor(A, B)
  for (i in seq_len(k)) { cand <- which(!used); j <- cand[which.max(cm[i, cand])]; idx[i] <- j; used[j] <- TRUE }
  B[, idx, drop = FALSE]
}
rows <- list()
for (k in 2:8) {
  Qs <- lapply(1:3, function(r) read_q(k, r))
  if (any(sapply(Qs, is.null))) next
  Q2 <- align_greedy(Qs[[1]], Qs[[2]]); Q3 <- align_greedy(Qs[[1]], Qs[[3]])
  cvk <- cv[K == k]
  rows[[length(rows) + 1]] <- data.table(
    K = k, n_ind = nrow(Qs[[1]]),
    CV_min = if (nrow(cvk)) min(cvk$CV, na.rm = TRUE) else NA_real_,
    CV_range = if (nrow(cvk)) diff(range(cvk$CV, na.rm = TRUE)) else NA_real_,
    mean_abs_diff_12 = mean(abs(Qs[[1]] - Q2)),
    mean_abs_diff_13 = mean(abs(Qs[[1]] - Q3)),
    mean_abs_diff_23 = mean(abs(Q2 - Q3)),
    mean_col_r = mean(diag(cor(Qs[[1]], Q2))),
    max_abs_diff = max(abs(Qs[[1]] - Q2), abs(Qs[[1]] - Q3)))
}
res <- rbindlist(rows)
fwrite(res, file.path(OUT, "03_admixture_replicate_consistency.tsv"), sep = "\t")
sink(file.path(OUT, "03_admixture_consistency_summary.txt"))
cat("== ADMIXTURE 每个 K 三次独立运行一致性（列按相关系数贪心对齐）==\n"); print(res)
cat("\n判读：mean_abs_diff<0.05 且 mean_col_r>0.95 = 聚类稳定\n")
cat("\n== CV 全表 ==\n"); print(cv)
sink()
cat("DONE 03\n")
