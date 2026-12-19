#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables")
P <- file.path(D, "12.多样性与分化/outputs")

fst10 <- fread(file.path(P, "basin_10kb_fst.txt")); fst50 <- fread(file.path(P, "basin_50kb_fst.txt"))
pi10  <- fread(file.path(P, "basin_10kb_pi.txt"));  pi50  <- fread(file.path(P, "basin_50kb_pi.txt"))

agg10 <- function(dt, val) {
  dt <- dt[!is.na(get(val))]
  dt[, bin := floor((window_pos_1 - 1) / 50000) + 1]
  dt[, .(v = mean(get(val)), n = .N), by = .(pop_tag, chromosome, bin)]
}
a <- copy(fst10)[, pop_tag := paste(pop1, pop2, sep = "_")]
b <- copy(fst50)[, pop_tag := paste(pop1, pop2, sep = "_")]
ag <- agg10(a, "avg_wc_fst")
bg <- b[, .(pop_tag, chromosome, bin = floor((window_pos_1 - 1) / 50000) + 1, v50 = avg_wc_fst)]
m <- merge(ag, bg, by = c("pop_tag", "chromosome", "bin"))[!is.na(v) & !is.na(v50)]
rf <- m[, .(n_bins = .N, spearman = cor(v, v50, method = "spearman"),
            pearson = cor(v, v50), mean_10kb = mean(v), mean_50kb = mean(v50)), by = pop_tag]

ap <- agg10(pi10[, pop_tag := pop], "avg_pi")
bp <- pi50[, .(pop_tag = pop, chromosome, bin = floor((window_pos_1 - 1) / 50000) + 1, v50 = avg_pi)]
mp <- merge(ap, bp, by = c("pop_tag", "chromosome", "bin"))[!is.na(v) & !is.na(v50)]
rp <- mp[, .(n_bins = .N, spearman = cor(v, v50, method = "spearman"),
             pearson = cor(v, v50), mean_10kb = mean(v), mean_50kb = mean(v50)), by = pop_tag]

fwrite(rf, file.path(OUT, "04_window_fst_10kb_vs_50kb.tsv"), sep = "\t")
fwrite(rp, file.path(OUT, "04_window_pi_10kb_vs_50kb.tsv"), sep = "\t")

rank_check <- function(dt, val) { dt <- dt[!is.na(get(val))]; d <- dt[, .(mean_v = mean(get(val))), by = pop]
  setorder(d, -mean_v); d[, rank := .I]; d }
sink(file.path(OUT, "04_window_size_sensitivity_summary.txt"))
cat("== FST：10kb 聚合到 50kb 箱 vs 50kb 直接计算 ==\n"); print(rf)
cat("\n== pi 同法 ==\n"); print(rp)
cat("\n== 流域 pi 排序（10kb）==\n"); print(rank_check(pi10, "avg_pi"))
cat("\n== 流域 pi 排序（50kb）==\n"); print(rank_check(pi50, "avg_pi"))
cat("\n判读：spearman>0.8 视为稳健；流域排序一致=结论不依赖窗口尺度\n")
sink()
cat("DONE 04\n")
