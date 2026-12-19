suppressMessages({library(data.table); library(GO.db)})
G <- "/home/USER/chiyanzunchuli/genomic"
SRC <- file.path(G,"35_subset118/island_full")
O <- file.path(G,"36_corrected118_20261130/results")
ANN <- "/home/USER/chiyanzunchuli/eggnog_annotation/query.emapper.annotations"
GFF <- "/home/USER/chiyanzunchuli/ncbi_dataset/ScurGenomeFigshare/ScurGenomeFigshare/Scur.gff"

cand <- unique(fread(file.path(SRC,"island64_geneids.txt"),header=FALSE)$V1)
cand <- cand[nzchar(cand)]
stopifnot(length(cand)==64)
gff <- fread(GFF,sep="\t",header=FALSE,quote="")
ids <- gff[V3=="mRNA"]
att <- function(s,key){
  z <- strsplit(s,";",fixed=TRUE)[[1]]; z <- z[startsWith(z,paste0(key,"="))]
  if(length(z)) sub(paste0("^",key,"="),"",z[1]) else NA_character_
}
map <- unique(ids[,.(mRNA=vapply(V9,att,"",key="ID"),gene=vapply(V9,att,"",key="Parent"))])
map <- map[!is.na(mRNA) & !is.na(gene)]
ann <- fread(cmd=paste("grep -v '^##'",ANN),sep="\t",header=TRUE,quote="")
setnames(ann,1,"query")
ann[,query_base:=sub("\\..*$","",query)]
map[,mRNA_base:=sub("\\..*$","",mRNA)]
go <- ann[GOs!="" & GOs!="-" & !is.na(GOs),.(GO=trimws(unlist(strsplit(GOs,",",fixed=TRUE)))),by=query_base]
go <- go[grepl("^GO:[0-9]{7}$",GO)]
gene2go <- unique(merge(map,go,by.x="mRNA_base",by.y="query_base")[,.(gene,GO)])
BG <- unique(gene2go$gene)
FG <- intersect(cand,BG)
stopifnot(length(BG)>1000,length(FG)>0)
N <- length(BG); n <- length(FG)
terms <- unique(gene2go$GO)
M <- gene2go[,.(M=uniqueN(gene)),by=GO]
k <- gene2go[gene %in% FG,.(k=uniqueN(gene)),by=GO]
tab <- merge(data.table(GO=terms),M,by="GO",all.x=TRUE)
tab <- merge(tab,k,by="GO",all.x=TRUE); tab[is.na(k),k:=0]
tab[,N:=N]; tab[,n:=n]
tab[,pvalue:=phyper(k-1,M,N-M,n,lower.tail=FALSE)]
tab[,FDR_BH_all_terms:=p.adjust(pvalue,method="BH")]
raw_go <- as.data.frame(GO.db::GOTERM)
goterm <- unique(data.table(GO=raw_go[[1]],Description=raw_go[[2]]))
tab <- merge(tab,goterm,by="GO",all.x=TRUE)
tab[,fg_fraction:=k/n]; tab[,bg_fraction:=M/N]
tab[,fold_enrichment:=(k/n)/(M/N)]
setorder(tab,pvalue,GO)
fwrite(tab,file.path(O,"islands64_GO_all_terms.tsv"),sep="\t")

# KEGG pathways (map IDs), not KO identifiers mislabeled as pathways.
kp <- ann[KEGG_Pathway!="" & KEGG_Pathway!="-" & !is.na(KEGG_Pathway),
          .(Pathway=trimws(unlist(strsplit(KEGG_Pathway,",",fixed=TRUE)))),by=query_base]
kp <- kp[grepl("^map[0-9]{5}$",Pathway)]
gene2kp <- unique(merge(map,kp,by.x="mRNA_base",by.y="query_base")[,.(gene,Pathway)])
BGK <- unique(gene2kp$gene); FGK <- intersect(cand,BGK)
NK <- length(BGK); nK <- length(FGK)
termsK <- unique(gene2kp$Pathway)
MK <- gene2kp[,.(M=uniqueN(gene)),by=Pathway]
kK <- gene2kp[gene %in% FGK,.(k=uniqueN(gene)),by=Pathway]
kt <- merge(data.table(Pathway=termsK),MK,by="Pathway",all.x=TRUE)
kt <- merge(kt,kK,by="Pathway",all.x=TRUE); kt[is.na(k),k:=0]
kt[,N:=NK];kt[,n:=nK]
kt[,pvalue:=phyper(k-1,M,N-M,n,lower.tail=FALSE)]
kt[,FDR_BH_all_terms:=p.adjust(pvalue,method="BH")]
kt[,fg_fraction:=k/n];kt[,bg_fraction:=M/N];kt[,fold_enrichment:=(k/n)/(M/N)]
setorder(kt,pvalue,Pathway)
fwrite(kt,file.path(O,"islands64_KEGG_pathway_all_terms.tsv"),sep="\t")

cat("CANDIDATES",length(cand),"GO_BACKGROUND",N,"GO_FOREGROUND",n,"GO_TERMS",nrow(tab),"\n")
cat("GO_FDR_LT_0.05",sum(tab$FDR_BH_all_terms<0.05),"\n")
cat("KEGG_BACKGROUND",NK,"KEGG_FOREGROUND",nK,"KEGG_TERMS",nrow(kt),"KEGG_FDR_LT_0.05",sum(kt$FDR_BH_all_terms<0.05),"\n")
cat("GO_0009952\n"); print(tab[GO=="GO:0009952"])
cat("TOP_GO\n"); print(tab[1:min(12,.N),.(GO,Description,k,M,pvalue,FDR_BH_all_terms)])
cat("TOP_KEGG\n"); print(kt[1:min(12,.N),.(Pathway,k,M,pvalue,FDR_BH_all_terms)])
