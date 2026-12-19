#!/usr/bin/env Rscript
# 14_plot_trees.R  绘制 Cytb ML 树与核 SNP ML 树（按流域着色）
suppressPackageStartupMessages({
  library(ape)
})
W <- path.expand("~/chiyanzunchuli/genomic/38_cytb_tree")
OUTF <- file.path(W, "figs")
dir.create(OUTF, showWarnings = FALSE)
POP <- path.expand("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")

pp <- read.table(POP, header = FALSE, stringsAsFactors = FALSE)
pop <- setNames(pp$V2, pp$V1)

cols <- c(Yangtze = "#1f78b4", Yellow = "#e6ab02", Huaihe = "#33a02c", Pearl = "#d62728",
          Acipenser_sinensis = "grey20", Ctenopharyngodon_idella = "grey45",
          Mylopharyngodon_piceus = "grey45", Elopichthys_bambusa = "grey45",
          Hypophthalmichthys_molitrix = "grey45", Hypophthalmichthys_nobilis = "grey45",
          Hemiculter_leucisculus = "grey45", Opsariichthys_bidens = "grey45",
          Zacco_platypus = "grey45", Parabramis_pekinensis = "grey45",
          Xenocypris_argentea = "grey45", Xenocypris_davidi = "grey45")

plot_tree <- function(trefile, outbase, title, cex_tip = 0.55, width = 8, height = 12, xlim_pad = 0.02) {
  tr <- read.tree(trefile)
  tr <- ladderize(tr)
  tipcol <- cols[pop[tr$tip.label]]
  tipcol[is.na(tipcol)] <- "grey40"
  png(paste0(outbase, ".png"), width = width, height = height, units = "in", res = 400)
  par(mar = c(1, 1, 2.5, 1), xpd = FALSE)
  plot(tr, type = "phylogram", cex = cex_tip, label.offset = 0.001,
       edge.width = 1.1, tip.color = tipcol, main = title, cex.main = 0.9)
  # 节点支持率
  if (!is.null(tr$node.label)) {
    bs <- suppressWarnings(as.numeric(tr$node.label))
    keep <- which(!is.na(bs) & bs >= 70 & tr$Nnode > 0)
    if (length(keep)) {
      nodelabels(text = bs[keep], node = keep + length(tr$tip.label),
                 cex = 0.4, frame = "none", adj = c(-0.15, 0.5), col = "grey25")
    }
  }
  legend("topleft", legend = names(cols)[1:4], col = cols[1:4], pch = 19,
         bty = "n", cex = 0.7, inset = 0.005)
  dev.off()
  pdf(paste0(outbase, ".pdf"), width = width, height = height)
  par(mar = c(1, 1, 2.5, 1))
  plot(tr, type = "phylogram", cex = cex_tip, label.offset = 0.001,
       edge.width = 1.1, tip.color = tipcol, main = title, cex.main = 0.9)
  if (!is.null(tr$node.label)) {
    bs <- suppressWarnings(as.numeric(tr$node.label))
    keep <- which(!is.na(bs) & bs >= 70)
    if (length(keep)) nodelabels(text = bs[keep], node = keep + length(tr$tip.label),
                                 cex = 0.4, frame = "none", adj = c(-0.15, 0.5), col = "grey25")
  }
  legend("topleft", legend = names(cols)[1:4], col = cols[1:4], pch = 19,
         bty = "n", cex = 0.7, inset = 0.005)
  dev.off()
  cat("wrote", outbase, "\n")
}

cytb_tree <- file.path(W, "out/cytb_ml.treefile")
snp_tree <- file.path(W, "out/snp118_asc.treefile")
if (file.exists(cytb_tree)) plot_tree(cytb_tree, file.path(OUTF, "Fig_cytb_ML"), "Cytochrome b ML tree (GTR+F+G4, UFBoot 1000)", cex_tip = 0.5, width = 8, height = 13)
if (file.exists(snp_tree)) plot_tree(snp_tree, file.path(OUTF, "Fig_snp_ML"), "Nuclear SNP ML tree (118 individuals, GTR+F+ASC, UFBoot 1000)", cex_tip = 0.45, width = 8, height = 14)