#!/usr/bin/env Rscript
suppressMessages({library(data.table)})
G  <- "/home/USER/chiyanzunchuli/genomic"
W  <- file.path(G, "37_ME_bu")
TB <- file.path(W, "tables"); dir.create(TB, showWarnings = FALSE)

## -------- A. batch proxy: sequencing quality vs genetic structure --------
ev <- fread(file.path(G, "0.9-1PCA", "pca.eigenvec"), header = FALSE)
setnames(ev, c("FID", "IID", paste0("PC", 1:(ncol(ev) - 2))))
im <- fread(file.path(G, "24_审稿证据", "46_全部139样本缺失率.imiss"))
setnames(im, "INDV", "IID")
pb <- fread(file.path(G, "12.多样性与分化", "inputs", "pop_basin.txt"), header = FALSE)
setnames(pb, c("IID", "basin"))

dep_files <- list.files(file.path(G, "29_CNV_139", "per_bam"), pattern = "\\.depth$", full.names = TRUE)
depth_mean <- sapply(dep_files, function(f) mean(fread(f, header = FALSE)[[1]], na.rm = TRUE))
dep <- data.table(IID = sub("\\.depth$", "", basename(dep_files)), meanDepth = as.numeric(depth_mean))

m <- merge(ev[, .(IID, PC1, PC2, PC3)], im[, .(IID, N_DATA, F_MISS)], by = "IID")
m <- merge(m, pb, by = "IID", all.x = TRUE)
m <- merge(m, dep, by = "IID", all.x = TRUE)
m <- m[!is.na(basin)]
cat("samples merged:", nrow(m), "\n")

stat <- function(y, x, lab) {
  f <- lm(y ~ x); s <- summary(f)
  data.table(metric = lab, R2 = round(s$r.squared, 4),
             slope = signif(coef(f)[2], 3),
             p = signif(pf(s$fstatistic[1], s$fstatistic[2], s$fstatistic[3], lower.tail = FALSE), 4))
}
res <- rbind(
  stat(m$PC1, m$F_MISS,    "PC1_vs_FMISS"),
  stat(m$PC1, m$meanDepth, "PC1_vs_meanDepth"),
  stat(m$PC2, m$F_MISS,    "PC2_vs_FMISS"),
  stat(m$PC2, m$meanDepth, "PC2_vs_meanDepth"),
  stat(m$PC3, m$F_MISS,    "PC3_vs_FMISS")
)
f_b <- lm(PC1 ~ basin, data = m); s_b <- summary(f_b)
res <- rbind(res, data.table(metric = "PC1_vs_basin", R2 = round(s_b$r.squared, 4),
       slope = NA_real_, p = signif(pf(s_b$fstatistic[1], s_b$fstatistic[2], s_b$fstatistic[3], lower.tail = FALSE), 4)))
bas <- m[, .(metric = paste0("FMISS_mean_", .BY$basin),
             R2 = round(mean(F_MISS), 5), slope = round(sd(F_MISS), 5), p = NA_real_), by = basin][, -1]
res <- rbind(res, bas)
fwrite(res, file.path(TB, "10_batch_proxy.tsv"), sep = "\t")
cat("---- batch proxy ----\n"); print(res)

## -------- B. TreeMix likelihood ratio --------
ll <- sapply(0:5, function(k) {
  f <- file.path(W, "treemix", sprintf("tm_m%d.llik", k))
  if (!file.exists(f)) return(NA_real_)
  v <- readLines(f); as.numeric(sub(".*: *", "", v[length(v)]))
})
tm <- data.table(m = 0:5, lnL = round(ll, 3))
tm[, dlnL2 := round(c(NA, 2 * diff(ll)), 3)]
tm[, p_LRT := c(NA, signif(pchisq(2 * diff(ll), df = 3, lower.tail = FALSE), 4))]
tm[, AIC := round(-2 * ll + 2 * (2 * (15 - 2) + 3 * (0:5)), 1)]
fwrite(tm, file.path(TB, "11_treemix_lrt.tsv"), sep = "\t")
cat("---- TreeMix LRT ----\n"); print(tm)

best <- max(tm[!is.na(p_LRT) & p_LRT < 0.05]$m)
cat("best m =", best, "\n")
ed <- fread(cmd = sprintf("zcat %s", file.path(W, "treemix", sprintf("tm_m%d.edges.gz", best))))
if (ncol(ed) >= 6) {
  names(ed)[1:6] <- c("from", "to", "w1", "w2", "w3", "weight")
  ed[, weight := as.numeric(weight)]
  ew <- ed[order(-abs(weight))]
  fwrite(ew[, .(from, to, weight)], file.path(TB, "11_treemix_edges_best.tsv"), sep = "\t")
  cat("---- migration edges ----\n"); print(ew[, .(from, to, weight)])
}

## -------- C. fsc 9-combination sensitivity --------
tg <- fread(file.path(TB, "02_fsc_TDIV_time_grid.tsv"))
ng <- fread(file.path(TB, "02_fsc_Ne_mutation_grid.tsv"))
cat("---- fsc time grid ----\n"); print(tg)
cat("---- fsc Ne/mutation grid ----\n"); print(ng)
