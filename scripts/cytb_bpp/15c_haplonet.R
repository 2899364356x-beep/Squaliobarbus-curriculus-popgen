#!/usr/bin/env Rscript
# 15c_haplonet.R  Cytb 单倍型网络（用 attr(h,"index") 映射样本→单倍型）
suppressPackageStartupMessages({ library(ape); library(pegas) })
W <- path.expand("~/chiyanzunchuli/genomic/38_cytb_tree")
OUTF <- file.path(W, "figs"); dir.create(OUTF, showWarnings = FALSE)
POP <- path.expand("~/chiyanzunchuli/genomic/12.多样性与分化/inputs/pop_basin.txt")
pp <- read.table(POP, header = FALSE, stringsAsFactors = FALSE); pop <- setNames(pp$V2, pp$V1)

fa <- read.dna(file.path(W, "data/cytb_tree/cytb118.fa"), format = "fasta", as.matrix = TRUE)
h <- haplotype(fa)
idx <- attr(h, "index")
cat("haplotypes:", nrow(h), " index length:", length(idx), "\n")

basins <- c("Pearl", "Yangtze", "Yellow", "Huaihe")
bcol <- c(Pearl = "#d62728", Yangtze = "#1f78b4", Yellow = "#e6ab02", Huaihe = "#33a02c")

comp <- matrix(0L, nrow = nrow(h), ncol = length(basins), dimnames = list(paste0("H", 1:nrow(h)), basins))
sn <- rownames(fa)
for (k in seq_len(nrow(h))) {
  ss <- sn[idx[[k]]]
  tb <- table(factor(pop[ss], levels = basins))
  comp[k, ] <- as.integer(tb)
}
freq <- as.integer(rowSums(comp))
cat("frequency check sum:", sum(freq), "\n")
print(head(comp, 6))

net <- haploNet(h)
cat("links:", nrow(net), "\n")
set.seed(11)

draw <- function() {
  par(mar = c(0.5, 0.5, 2.2, 0.5))
  plot(net, size = freq, scale.ratio = 1.8, pie = comp, labels = FALSE,
       col = bcol[basins], legend = FALSE, fast = FALSE, shape = "circles", cex = 0.9)
  title("Cytochrome b haplotype network (118 individuals, 33 haplotypes)", cex.main = 0.9)
  tot <- colSums(comp)
  legend("topleft", legend = paste0(names(tot), " (n=", tot, ")"),
         fill = bcol[names(tot)], bty = "n", cex = 0.78, border = NA)
}
png(file.path(OUTF, "Fig_cytb_haplonet.png"), width = 9, height = 8, units = "in", res = 400); draw(); dev.off()
pdf(file.path(OUTF, "Fig_cytb_haplonet.pdf"), width = 9, height = 8); draw(); dev.off()
write.csv(comp, file.path(W, "data/cytb_tree/hap_composition.csv"))
cat("done\n")