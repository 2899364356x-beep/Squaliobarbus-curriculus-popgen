#!/usr/bin/env Rscript
suppressMessages({library(data.table); library(lfmm); library(qvalue)})
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables"); setwd(OUT)

bim <- fread(file.path(D, "15.环境关联分析GEA/inputs/gea100k.bim"))
snp_id <- paste0(bim$V1, ":", bim$V4)
raw <- fread(file.path(D, "15.环境关联分析GEA/inputs/gea100k_A.raw"))
ids <- raw$IID
Y0 <- as.matrix(raw[, 7:ncol(raw), with = FALSE]); storage.mode(Y0) <- "double"
Y0[Y0 == -9] <- NA; colnames(Y0) <- snp_id
pop <- fread(file.path(D, "10.analysis_set/pop130.txt"), header = FALSE)
setnames(pop, c("IID", "site")); pop[, site := gsub("_", "-", site)]
env <- fread(file.path(D, "13.环境变量与采样地图/tables/13_env_reduced_origin.txt"))
env[, site := gsub("_", "-", site)]
keep <- pop[!grepl("^HH-ZZ", IID) & site %in% env$site]
Y <- Y0[match(keep$IID, ids), ]
cm <- colMeans(Y, na.rm = TRUE); ix <- which(is.na(Y), arr.ind = TRUE)
if (nrow(ix) > 0) Y[ix] <- cm[ix[, 2]]
envs <- c("Bio03", "Bio05", "Bio08", "Bio15", "Bio19")
X_all <- as.matrix(env[match(keep$site, env$site), ..envs])

run_lfmm <- function(Ym, Xm, K, seed) {
  set.seed(seed)
  mod <- lfmm_ridge(Ym, Xm, K = K)
  pv <- lfmm_test(Ym, Xm, mod, calibrate = "gif")
  apply(pv$pvalue, 2, function(p) tryCatch(qvalue(p)$qvalues, error = function(e) rep(NA, length(p))))
}

Ks <- c(1, 2, 3, 4, 6); sig_list <- list(); rows <- list()
for (K in Ks) {
  q <- run_lfmm(Y, X_all, K, 2024)
  sig <- rowSums(!is.na(q) & q < 0.05, na.rm = TRUE) >= 1
  sig_list[[as.character(K)]] <- sig
  rows[[length(rows) + 1]] <- data.table(analysis = "all118", K = K,
    n_sig = sum(sig), pct = round(100 * sum(sig) / length(sig), 2),
    per_env = paste(colSums(q < 0.05, na.rm = TRUE), collapse = "/"))
  cat("all118 K=", K, " union=", sum(sig), " per_env=", paste(colSums(q < 0.05, na.rm = TRUE), collapse = "/"), "\n", sep = "")
  fwrite(rbindlist(rows), "06_lfmm_K_sensitivity.tsv", sep = "\t")
}
base <- sig_list[["3"]]
ov <- rbindlist(lapply(setdiff(Ks, 3), function(K) {
  b <- sig_list[[as.character(K)]]
  data.table(K_vs_3 = K, n_K = sum(b), n_K3 = sum(base), n_shared = sum(b & base),
             jaccard = round(sum(b & base) / max(1, sum(b | base)), 3)) }))
fwrite(ov, "06_lfmm_K_overlap_vs_K3.tsv", sep = "\t")

clade <- copy(keep)
north <- c("HH-XX", "HH-YC", "HHu-BB", "HHu-BZ", "HHu-FY", "HHu-ZK")
clade[, grp := fifelse(site %in% north, "North", fifelse(grepl("^CJ|^HSH", site), "Pearl", "Yangtze"))]
print(clade[, .N, by = grp])
wr <- list()
for (g in c("North", "Pearl", "Yangtze")) {
  idx <- which(clade$grp == g)
  combos <- nrow(unique(env[match(clade$site[idx], env$site), ..envs]))
  if (length(idx) < 10 || combos < 8) {
    wr[[g]] <- data.table(group = g, n = length(idx), env_combos = combos, n_sig = NA,
      note = "样本或环境变异不足，谱系内 GEA 检验力受限"); next }
  q <- run_lfmm(Y[idx, , drop = FALSE], X_all[idx, , drop = FALSE], 3, 2024)
  sig <- rowSums(!is.na(q) & q < 0.05, na.rm = TRUE) >= 1
  wr[[g]] <- data.table(group = g, n = length(idx), env_combos = combos, n_sig = sum(sig),
    pct = round(100 * sum(sig) / length(sig), 2),
    shared_with_all118 = sum(sig & base),
    pct_of_all118_hits = round(100 * sum(sig & base) / max(1, sum(base)), 1), note = "ok")
  cat("within", g, " n=", length(idx), " sig=", sum(sig), "\n", sep = "")
}
fwrite(rbindlist(wr, fill = TRUE), "07_lfmm_within_lineage.tsv", sep = "\t")
cat("DONE 06/07\n")
