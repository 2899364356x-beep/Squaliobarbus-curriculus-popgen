#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

env <- fread(file.path(D, "13.环境变量与采样地图/tables/13_env_reduced_origin.txt"))
vars <- c("Bio03", "Bio05", "Bio08", "Bio15", "Bio19")
X <- as.data.frame(env[, ..vars])

vif_manual <- function(df) {
  out <- sapply(names(df), function(v) {
    f <- as.formula(paste(v, "~", paste(setdiff(names(df), v), collapse = "+")))
    r2 <- summary(lm(f, data = df))$r.squared
    1 / (1 - r2)
  })
  data.table(variable = names(out), VIF = as.numeric(out),
             R2_others = 1 - 1 / as.numeric(out))
}
sink(file.path(OUT, "01_VIF_site_level.txt"))
cat("== 15 样点级（LFMM2 实际使用的环境矩阵）==\n")
cat("n =", nrow(X), "\n\n")
print(round(cor(X, method = "pearson"), 4))
cat("\n== VIF（lm, 1/(1-R2)）==\n")
print(vif_manual(X))
cat("\n条件数 kappa =", round(kappa(scale(X)), 3), "\n")
cat("经验阈值：VIF>10 或 kappa>30 视为共线性不可接受\n")
sink()

bas <- env[, .(Bio03 = mean(Bio03), Bio05 = mean(Bio05), Bio08 = mean(Bio08),
               Bio15 = mean(Bio15), Bio19 = mean(Bio19)), by = basin]
sink(file.path(OUT, "01_VIF_basin_level.txt"))
cat("== 4 流域级 ==\n")
print(bas)
cat("\n== 相关性 ==\n"); print(round(cor(as.data.frame(bas[, -1])), 4))
cat("\n== VIF ==\n"); print(vif_manual(as.data.frame(bas[, -1])))
sink()

fwrite(vif_manual(X), file.path(OUT, "01_VIF_site_level.tsv"), sep = "\t")
cat("DONE 01\n")
