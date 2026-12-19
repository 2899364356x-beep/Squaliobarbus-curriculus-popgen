#!/usr/bin/env Rscript
# 25_figs_v5.R  Cytb phylogram 最终版 + SNP phylogram（同一风格）
suppressPackageStartupMessages({ library(ape) })
W <- path.expand("~/chiyanzunchuli/genomic/38_cytb_tree")
OUTF <- file.path(W, "figs"); dir.create(OUTF, showWarnings = FALSE)
POP <- path.expand("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")
pp <- read.table(POP, header = FALSE, stringsAsFactors = FALSE); pop <- setNames(pp$V2, pp$V1)
BC <- c(Pearl = "#D62728", Yangtze = "#1F78B4", Yellow = "#E6AB02", Huaihe = "#33A02C")
OG <- c("Acipenser_sinensis","Ctenopharyngodon_idella","Mylopharyngodon_piceus","Elopichthys_bambusa",
        "Hypophthalmichthys_molitrix","Hypophthalmichthys_nobilis","Hemiculter_leucisculus",
        "Opsariichthys_bidens","Zacco_platypus","Parabramis_pekinensis","Xenocypris_argentea","Xenocypris_davidi")
tipcol <- function(labs) { cc <- BC[pop[labs]]; cc[is.na(cc)] <- "grey20"; unname(cc) }
lab2 <- function(labs) { x <- labs; x[labs %in% OG] <- sub("_", " ", labs[labs %in% OG]); x }

tr <- ladderize(read.tree(file.path(W, "out/cytb_ml.treefile")))
tr$tip.label <- lab2(tr$tip.label)
v <- suppressWarnings(as.numeric(tr$node.label))
dep <- max(node.depth.edgelength(tr))

drawA <- function() {
  par(mar = c(0.5, 0.5, 2.8, 0.5), family = "sans")
  plot(tr, type = "phylogram", cex = 0.40, edge.width = 0.85, tip.color = tipcol(tr$tip.label),
       x.lim = c(0, dep * 1.06), label.offset = dep * 0.002)
  k <- which(!is.na(v) & v >= 70)
  nodelabels(text = v[k], node = k + length(tr$tip.label), cex = 0.28, frame = "none",
             adj = c(-0.25, 0.5), col = "grey30")
  title("Cytochrome b (1,140 bp) maximum-likelihood tree", cex.main = 0.92, line = 1.4)
  mtext("GTR+F+G4, UFBoot 1,000; values ≥70 shown; rooted with Acipenser sinensis + 10 xenocypridid outgroups",
        side = 3, line = 0.5, cex = 0.48, col = "grey30")
  legend("bottomleft", legend = c(names(BC), "outgroup"), fill = c(unname(BC), "grey20"),
         border = NA, bty = "o", bg = "white", box.col = NA, cex = 0.65)
}
png(file.path(OUTF, "Fig_cytb_ML.png"), width = 7.6, height = 14, units = "in", res = 400); drawA(); dev.off()
pdf(file.path(OUTF, "Fig_cytb_ML.pdf"), width = 7.6, height = 14); drawA(); dev.off()

## SNP 树：phylogram（枝长 ×0.15 压缩以便观察内部结构）
trs <- ladderize(read.tree(file.path(W, "out/snp118_asc.treefile")))
vs <- suppressWarnings(as.numeric(trs$node.label))
deps <- max(node.depth.edgelength(trs))
cat("snp depth:", deps, "\n")
drawB <- function() {
  par(mar = c(0.5, 0.5, 2.8, 0.5), family = "sans")
  plot(trs, type = "phylogram", cex = 0.38, edge.width = 0.85, tip.color = tipcol(trs$tip.label),
       x.lim = c(0, deps), label.offset = deps * 0.002)
  k <- which(!is.na(vs) & vs >= 70)
  nodelabels(text = vs[k], node = k + length(trs$tip.label), cex = 0.28, frame = "none",
             adj = c(-0.25, 0.5), col = "grey30")
  title("Nuclear SNP maximum-likelihood tree (118 individuals)", cex.main = 0.92, line = 1.4)
  mtext("100,000 pruned SNPs, GTR+F+ASC, UFBoot 1,000; values ≥70 shown; unrooted",
        side = 3, line = 0.5, cex = 0.48, col = "grey30")
  legend("topright", legend = names(BC), fill = BC, border = NA, bty = "o", bg = "white",
         box.col = NA, cex = 0.65)
}
png(file.path(OUTF, "Fig_snp_ML.png"), width = 7.2, height = 13, units = "in", res = 400); drawB(); dev.off()
pdf(file.path(OUTF, "Fig_snp_ML.pdf"), width = 7.2, height = 13); drawB(); dev.off()
cat("done\n")