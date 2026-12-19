#!/bin/bash
################################################################################
# 00_install.sh —— 赤眼鳟群体基因组流水线软件一键安装（dsh 执行）
# 用法：
#   bash 00_install.sh all      # 全部安装
#   bash 00_install.sh conda    # 仅conda环境
#   bash 00_install.sh r        # 仅R包
#   bash 00_install.sh src      # 仅源码软件(BayPass/PSMC/fsc/easySFS)
#   bash 00_install.sh check    # 核对
# 幂等：可重复运行，已装的跳过；失败项写入 install_check.txt 不中断。
################################################################################
set -u
source /home/USER/.bashrc 2>/dev/null
ENVDEPLOY="$(cd "$(dirname "$0")" && pwd)"
SRC="${ENVDEPLOY}/src"
mkdir -p "$SRC"
REPORT="${ENVDEPLOY}/install_check.txt"
log(){ echo "[$(date '+%T')] $*"; }

# ----------------------------------------------------------------- conda 渠道
setup_channels(){
  conda config --add channels conda-forge >/dev/null 2>&1
  conda config --add channels bioconda >/dev/null 2>&1
  conda config --set channel_priority strict >/dev/null 2>&1
  log "conda 渠道已配置(bioconda/conda-forge)"
}

# ----------------------------------------------------------------- 1. popgen_env
install_conda(){
  setup_channels
  if conda env list | grep -q "popgen_env"; then
    log "popgen_env 已存在，跳过创建"
  else
    log "创建 popgen_env ..."
    conda create -y -n popgen_env -c conda-forge -c bioconda \
      python=3.11 \
      bcftools samtools tabix htslib vcftools plink plink2 \
      iqtree2 selscan pixy snpsift snpeff \
      angsd beagle \
      r-base=4.3.2 r-ggplot2 r-data.table r-ape \
      wget git gfortran make zlib
  fi
  log "popgen_env 完成（pixy/iqtree2/selscan/plink/angsd/snpeff/beagle）"
}

# ----------------------------------------------------------------- 2. R 包
install_r(){
  conda activate r_env
  # 2.1 CRAN 包（缺失才装）
  Rscript - <<'RSCRIPT'
repos <- "https://mirrors.tuna.tsinghua.edu.cn/CRAN/"
options(repos=repos)
cran <- c("data.table","dplyr","tidyr","readr","stringr","purrr","RColorBrewer",
          "viridis","cowplot","patchwork","ggrepel","scales","optparse","reshape2",
          "ape","phangorn","hierfstat","poppr","adegenet","pegas",
          "sf","raster","terra","ggspatial","rnaturalearth","rnaturalearthdata",
          "geosphere","maps","classInt","R.utils",
          "vegan","adespatial","ecodist","SoDA","lfmm","candisc","psych","devtools","remotes")
todo <- cran[!sapply(cran, requireNamespace, quietly=TRUE)]
if(length(todo)>0) install.packages(todo, repos=repos, Ncpus=8)
# Bioconductor
if(!requireNamespace("BiocManager",quietly=TRUE)) install.packages("BiocManager",repos=repos)
bio <- c("treeio","ggtree","qvalue","clusterProfiler","enrichplot","AnnotationHub")
tobio <- bio[!sapply(bio, requireNamespace, quietly=TRUE)]
if(length(tobio)>0) BiocManager::install(tobio, ask=FALSE, update=FALSE)
# GitHub：MMRR、OutFLANK
gh <- c("connor-french/MMRR")
if(!requireNamespace("MMRR",quietly=TRUE))
  try(remotes::install_github("connor-french/MMRR", upgrade="never"), silent=TRUE)
if(!requireNamespace("OutFLANK",quietly=TRUE))
  try(devtools::install_github("whitlock/OutFLANK", upgrade="never"), silent=TRUE)
# 汇总状态
allp <- c(cran,bio,"MMRR","OutFLANK")
ok <- sapply(allp, function(p) requireNamespace(p, quietly=TRUE))
cat("R包安装结果：", sum(ok), "/", length(ok), " 成功\n")
cat("失败：", paste(names(ok)[!ok], collapse=", "), "\n")
RSCRIPT
  log "R 包安装完成（失败项见上方，请手动重试）"
}

# ----------------------------------------------------------------- 3. 源码软件
install_src(){
  conda activate popgen_env
  cd "$SRC"
  # 3.1 PSMC
  if [ ! -d "$SRC/psmc" ]; then
    log "编译 PSMC ..."
    git clone https://github.com/lh3/psmc.git
    ( cd psmc && make && cd utils && make ) || log "PSMC 编译失败（检查zlib）"
  fi
  # 3.2 easySFS
  if [ ! -d "$SRC/easySFS" ]; then
    git clone https://github.com/isaacovercast/easySFS.git
  fi
  # 3.3 BayPass
  if [ ! -d "$SRC/baypass" ]; then
    log "下载并编译 BayPass ..."
    mkdir -p baypass && cd baypass
    wget -q "http://www1.montpellier.inrae.fr/CBGP/software/baypass/files/baypass_2.4.tar.gz" -O bp.tar.gz || log "BayPass 下载失败(需联网或手工下)"
    if [ -s bp.tar.gz ]; then tar xzf bp.tar.gz; ( cd baypass_2.4/src && make ) || log "BayPass make失败(需gfortran)"; fi
    cd "$SRC"
  fi
  # 3.4 fastsimcoal2
  if ! command -v fsc27 >/dev/null 2>&1 && [ ! -f "$SRC/fsc/fsc27" ]; then
    log "下载 fastsimcoal2 ..."
    mkdir -p fsc && cd fsc
    wget -q "https://github.com/CN-Curry/fastsimcoal2/raw/master/fsc27_linux64.zip" -o /dev/null -O fsc.zip || true
    # 官网地址常变，失败则提示手工下载（见清单）
    [ -s fsc.zip ] && unzip -o fsc.zip && chmod +x fsc27 || log "fsc 请按清单手工下载"
    cd "$SRC"
  fi
  log "源码软件处理完成（失败项见 install_check.txt）"
}

# ----------------------------------------------------------------- 4. 核对
check(){
  {
  echo "########## 安装核对  $(date) ##########"
  for e in gatk4_env ldprune_env r_env admixture_env popgen_env; do
    echo "===== $e ====="
    conda run -n $e bash -c 'for s in bcftools vcftools plink plink2 iqtree2 pixy selscan beagle angsd snpEff Rscript; do printf "%-10s " $s; which $s 2>/dev/null || echo -; done' 2>/dev/null
  done
  echo "===== 源码软件 ====="
  ls -d "$SRC/psmc" "$SRC/easySFS" "$SRC/baypass" "$SRC/fsc" 2>/dev/null
  echo "===== R 关键包 ====="
  conda run -n r_env Rscript -e 'for(p in c("sf","ggspatial","vegan","adespatial","lfmm","lfmm2","data.table","ggtree","clusterProfiler","OutFLANK","MMRR")) cat(p, requireNamespace(p,quietly=TRUE),"\n")' 2>/dev/null
  } > "$REPORT" 2>&1
  cat "$REPORT"
}

case "${1:-check}" in
  all)   install_conda; install_r; install_src; check ;;
  conda) install_conda ;;
  r)     install_r ;;
  src)   install_src ;;
  check) check ;;
  *) echo "用法: bash 00_install.sh [all|conda|r|src|check]" ;;
esac
