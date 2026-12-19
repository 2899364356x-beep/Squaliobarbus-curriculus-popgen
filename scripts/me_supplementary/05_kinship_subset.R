#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables")
k <- fread(file.path(D, "35_subset118/king/king118.kin0"), skip = 1)
setnames(k, c("FID1","IID1","FID2","IID2","NSNP","HETHET","IBS0","KINSHIP"))
pop <- fread(file.path(D, "10.analysis_set/pop130.txt"), header = FALSE)
setnames(pop, c("IID", "site"))
k <- merge(k, pop[, .(IID1 = IID, site1 = site)], by = "IID1", all.x = TRUE)
k <- merge(k, pop[, .(IID2 = IID, site2 = site)], by = "IID2", all.x = TRUE)
k[, same_site := site1 == site2]

summ <- data.table(
  metric = c("n_pairs","max_kinship","q99","q95","median",
             "n_gt_0.177","n_gt_0.177_same_site","n_gt_0.177_diff_site",
             "n_0.0884_0.177","n_gt_0.177_same_site_IBS0_lt_0.01"),
  value = c(nrow(k), max(k$KINSHIP), quantile(k$KINSHIP, 0.99), quantile(k$KINSHIP, 0.95), median(k$KINSHIP),
            sum(k$KINSHIP > 0.177), sum(k$KINSHIP > 0.177 & k$same_site), sum(k$KINSHIP > 0.177 & !k$same_site),
            sum(k$KINSHIP > 0.0884 & k$KINSHIP <= 0.177),
            sum(k$KINSHIP > 0.177 & k$same_site & k$IBS0 < 0.01)))

# 只认同一样点内的对：跨样点高值由群体结构抬高，不能当亲属
hi <- k[KINSHIP > 0.177 & same_site]
mk_comp <- function(dt) {
  env <- new.env()
  find <- function(x) { p <- env[[x]]; if (is.null(p)) x else { r <- find(p); env[[x]] <- r; r } }
  uni <- function(a, b) { ra <- find(a); rb <- find(b); if (ra != rb) env[[ra]] <- rb }
  for (i in seq_len(nrow(dt))) uni(dt$IID1[i], dt$IID2[i])
  ids <- unique(c(dt$IID1, dt$IID2))
  data.table(IID = ids, cluster = sapply(ids, find))
}
fam <- mk_comp(hi)
fam <- merge(fam, pop, by = "IID")
famsize <- fam[, .N, by = .(site, cluster)][order(-N)]

keep_one <- fam[, {
  sub <- hi[(IID1 %in% IID) & (IID2 %in% IID)]
  mx <- rbind(sub[, .(IID = IID1, kin = KINSHIP)], sub[, .(IID = IID2, kin = KINSHIP)])
  s <- mx[, .(mean_kin = mean(kin)), by = IID]
  s[which.min(mean_kin), IID]
}, by = .(site, cluster)]
all118 <- fread(file.path(D, "35_subset118/keep118.txt"), header = FALSE)$V1
drop_ids <- setdiff(fam$IID, keep_one$V1)
unrel <- setdiff(all118, drop_ids)

fwrite(k[order(-KINSHIP)], file.path(OUT, "05_kinship_pairs_all.tsv"), sep = "\t")
fwrite(famsize, file.path(OUT, "05_kinship_family_clusters.tsv"), sep = "\t")
fwrite(data.table(dropped = drop_ids), file.path(OUT, "05_kinship_drop_list.tsv"), sep = "\t")
fwrite(data.table(IID = unrel), file.path(OUT, "05_keep_unrelated.tsv"), sep = "\t")

sink(file.path(OUT, "05_kinship_summary.txt"))
cat("== KING kinship 分布（118 尾）==\n"); print(summ)
cat("\n== >0.177 对按样点组合 ==\n"); print(k[KINSHIP > 0.177, .N, by = .(site1, site2)][order(-N)])
cat("\n== 同一样点内家系簇 ==\n"); print(famsize)
cat("\n剔除", length(drop_ids), "尾后剩余 =", length(unrel), "尾\n")
cat("\n判读要点：\n")
cat("1) 跨样点高 KINSHIP 是强群体结构（FST 0.73-0.82）造成的估算抬高，不作为亲缘证据；\n")
cat("2) 同一样点内 KINSHIP>0.177 且 IBS0<0.01 才是可信一级亲缘；\n")
cat("3) 家系集中在淮河样点（HHu-BB / HH-XX / HH-YC），说明淮河采样存在家系取样。\n")
sink()
cat("DONE 05\n")
