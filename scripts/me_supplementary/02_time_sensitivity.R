#!/usr/bin/env Rscript
suppressMessages(library(data.table))
D <- "/home/USER/chiyanzunchuli/genomic"
OUT <- file.path(D, "37_ME_bu/tables")
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)

# ---- 1. fastsimcoal2：TDIV 世代数 -> 年（仅受世代时间影响） ----
fsc <- fread(file.path(D, "17.种群历史动态/tables/17_fsc_best_params_origin.txt"))
sel <- fread(file.path(D, "17.种群历史动态/tables/17_fsc_model_selection_origin.txt"))
g <- c(2, 3)
res <- rbindlist(lapply(seq_len(nrow(fsc)), function(i) {
  rbindlist(lapply(g, function(gg) data.table(
    model = fsc$model[i], TDIV_gen = fsc$TDIV[i],
    generation_time_yr = gg,
    TDIV_yr = fsc$TDIV[i] * gg,
    TDIV_Ma = fsc$TDIV[i] * gg / 1e6)))
}))
fwrite(res, file.path(OUT, "02_fsc_TDIV_time_grid.tsv"), sep = "\t")

# ---- 2. fastsimcoal2：Ne 对突变率的敏感性（Ne ∝ 1/mu，按基线 mu0 缩放） ----
mu0 <- 3.5e-9
mu_grid <- c(2.5e-9, 3.5e-9, 5.0e-9)
ne <- rbindlist(lapply(seq_len(nrow(fsc)), function(i) {
  rbindlist(lapply(mu_grid, function(m) data.table(
    model = fsc$model[i], mu = m,
    Ne_pop1 = fsc$NPOP1[i] * mu0 / m,
    Ne_pop2 = fsc$NPOP2[i] * mu0 / m,
    Ne_anc  = fsc$NANC[i]  * mu0 / m)))
}))
fwrite(ne, file.path(OUT, "02_fsc_Ne_mutation_grid.tsv"), sep = "\t")

# ---- 3. PSMC：时间轴对 mu 与 g 的敏感性（t ∝ 1/mu，t ∝ g）----
ps <- fread(file.path(D, "17.种群历史动态/tables/17_psmc_Ne_final_origin.txt"))
base_mu <- 3.5e-9; base_g <- 2
psg <- rbindlist(lapply(mu_grid, function(m) rbindlist(lapply(g, function(gg) data.table(
  basin = ps$basin, k = ps$k,
  time_Ma_baseline = ps$time_years / 1e6,
  mu = m, generation_time_yr = gg,
  time_Ma_rescaled = ps$time_years / 1e6 * (base_mu / m) * (gg / base_g),
  Ne_rescaled = ps$Ne * (base_mu / m)
)))))
fwrite(psg, file.path(OUT, "02_psmc_time_grid.tsv"), sep = "\t")

# ---- 4. 与稿件数值对照 ----
sink(file.path(OUT, "02_time_sensitivity_summary.txt"))
cat("== fsc 表内 TDIV（世代）==\n"); print(fsc[, .(model, TDIV)])
cat("\n按 g=2 / g=3 换算为年：\n"); print(dcast(res, model + TDIV_gen ~ generation_time_yr,
      value.var = "TDIV_Ma")[, .(model, TDIV_gen, Ma_g2 = `2`, Ma_g3 = `3`)])
cat("\n== 稿件声称：TDIV 248,816-379,330 代，0.50-0.76 Ma（g=2）==\n")
cat("集群 fsc 输出最大值 =", max(fsc$TDIV), "代\n")
cat("结论：集群现有 fsc 结果无法复现稿件 TDIV，需核对来源或按集群结果改写。\n")
cat("\n== 模型选择（AIC）==\n"); print(sel)
sink()
cat("DONE 02\n")
