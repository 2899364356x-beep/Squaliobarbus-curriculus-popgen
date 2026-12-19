#!/usr/bin/env Rscript
# TreeMix 1.13 read_counts: 第一行是群体名表头(start=0)，数据行 = 每群体 "c1,c2"
# 不加 -snpinfo 时，绝对不能有 rsid/chr/pos 列
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]; out <- args[2]
suppressMessages(library(data.table))
d <- fread(f, header = TRUE)
d[, snp := seq_len(.N), by = CLST]
pops <- sort(unique(d$CLST))
w <- dcast(d, snp ~ CLST, value.var = c("MAF", "NCHROBS"))
fc <- paste0("MAF_", pops); nc <- paste0("NCHROBS_", pops)
w <- w[complete.cases(w[, c(fc, nc), with = FALSE])]
freq <- as.matrix(w[, fc, with = FALSE]); nn <- as.matrix(w[, nc, with = FALSE])
c1 <- round(freq * nn); c2 <- nn - c1
keep <- rowSums(c1 >= 1 & c2 >= 1) >= 8          # 至少 8 个群体同时具多态，降低假单态
c1 <- c1[keep, , drop = FALSE]; c2 <- c2[keep, , drop = FALSE]
cnt <- matrix(paste0(c1, ",", c2), nrow(c1), ncol(c1))
con <- gzfile(out, "w")
writeLines(paste(pops, collapse = " "), con)
writeLines(do.call(paste, c(as.data.frame(cnt, stringsAsFactors = FALSE), list(sep = " ")), quote = FALSE), con)
close(con)
cat("pops:", length(pops), " SNPs kept:", nrow(cnt), "\n")
cat("pop order:", paste(pops, collapse = ","), "\n")
cat("header preview:", paste(pops, collapse = " "), "\n")
