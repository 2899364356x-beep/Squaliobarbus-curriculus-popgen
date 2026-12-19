#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
f <- args[1]; out <- args[2]
suppressMessages(library(data.table))
d <- fread(f, header = TRUE)
d[, snp := seq_len(.N), by = CLST]
pops <- sort(unique(d$CLST))
w <- dcast(d, snp + CHR + A1 + A2 ~ CLST, value.var = c("MAF", "NCHROBS"))
fc <- paste0("MAF_", pops); nc <- paste0("NCHROBS_", pops)
w <- w[complete.cases(w[, c(fc, nc), with = FALSE])]
freq <- as.matrix(w[, fc, with = FALSE]); nn <- as.matrix(w[, nc, with = FALSE])
c1 <- round(freq * nn); c2 <- nn - c1
keep <- rowSums(c1 > 0 & c2 > 0) >= 2
c1 <- c1[keep, , drop = FALSE]; c2 <- c2[keep, , drop = FALSE]; w <- w[keep]
cnt <- matrix(paste0(c1, ",", c2), nrow(c1), ncol(c1))
con <- gzfile(out, "w")
writeLines(paste(c("rsid", "chr", "pos", "a1", "a2", pops), collapse = " "), con)
lines <- do.call(paste, c(list(paste0("snp", w$snp), w$CHR, w$snp, w$A1, w$A2),
                          as.data.frame(cnt, stringsAsFactors = FALSE), list(sep = " ")))
writeLines(lines, con); close(con)
cat("pops:", length(pops), " SNPs kept:", nrow(w), "\n")
cat("pop order:", paste(pops, collapse = ","), "\n")
