suppressMessages({library(data.table); library(lfmm); library(qvalue)})
D15 <- "/home/USER/chiyanzunchuli/genomic/15.环境关联分析GEA"
D13 <- "/home/USER/chiyanzunchuli/genomic/13.环境变量与采样地图"
OUT <- "/home/USER/chiyanzunchuli/genomic/36_LFMM2_118"
bim <- fread(file.path(D15,"inputs/gea100k.bim")); snp_id <- paste0(bim$V1,":",bim$V4)
raw <- fread(file.path(D15,"inputs/gea100k_A.raw")); ids <- raw$IID
Y <- as.matrix(raw[, 7:ncol(raw), with=FALSE]); storage.mode(Y) <- "double"; Y[Y==-9] <- NA
colnames(Y) <- snp_id
pop <- fread("/home/USER/chiyanzunchuli/genomic/10.analysis_set/pop130.txt", header=FALSE)
setnames(pop,c("IID","site")); pop[,site:=gsub("_","-",site)]
env <- fread(file.path(D13,"tables/13_env_reduced_origin.txt")); env[,site:=gsub("_","-",site)]
keep <- pop[!grepl("^HH-ZZ", IID) & site %in% env$site]
Y <- Y[match(keep$IID, ids),]
cm <- colMeans(Y,na.rm=TRUE); ix <- which(is.na(Y),arr.ind=TRUE); if(nrow(ix)>0) Y[ix] <- cm[ix[,2]]
X <- as.matrix(env[match(keep$site, env$site), .(Bio03,Bio05,Bio08,Bio15,Bio19)])
set.seed(2024)
cat("LFMM start: individuals=",nrow(Y)," snps=",ncol(Y)," sites=",length(unique(keep$site))," K=3\n")
mod <- lfmm_ridge(Y, X, K=3)
pv <- lfmm_test(Y, X, mod, calibrate="gif")
qmat <- apply(pv$pvalue, 2, function(p) tryCatch(qvalue(p)$qvalues, error=function(e) rep(NA,length(p))))
out <- data.table(snp=colnames(Y)); out[,(paste0("q_Bio",c("03","05","08","15","19"))):=as.data.table(qmat)]
out[,is_out:=rowSums(!is.na(qmat)&qmat<0.05,na.rm=TRUE)>=1]
fwrite(out, file.path(OUT,"tables/LFMM2_118.txt"), sep="\t")
fwrite(data.table(env=c("Bio03","Bio05","Bio08","Bio15","Bio19"),
  n_sig=colSums(qmat<0.05, na.rm=TRUE),
  n_total=nrow(qmat)), file.path(OUT,"tables/LFMM2_118_summary.txt"), sep="\t")
cat("counts:", paste(colSums(qmat<0.05,na.rm=TRUE), collapse=" "), " union:", out[,sum(is_out)], "\nLFMM DONE\n")
