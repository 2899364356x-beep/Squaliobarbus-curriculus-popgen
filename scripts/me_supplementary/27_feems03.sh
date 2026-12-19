#!/bin/bash
# 27_feems03.sh 在 py3.9 环境装 feems 0.3.0（带 workflow 的版本）
ROOT=$HOME/chiyanzunchuli/genomic/37_ME_bu
LOG=$ROOT/logs/feems03.log
{
echo "=== START $(date) ==="
PY=$HOME/miniforge3/envs/feems_env/bin/python
$PY -m pip install -i https://pypi.tuna.tsinghua.edu.cn/simple "pyshp" "dask-ml" "statsmodels" "pyyaml"
echo "extra_rc=$?"
$PY -m pip install -i https://pypi.tuna.tsinghua.edu.cn/simple "feems==0.3.0"
echo "feems_rc=$?"
$PY -c "import feems; from feems.workflow import run_feems_workflow; print('WF_OK')"
echo "wf_rc=$?"
echo "=== END $(date) ==="
} > "$LOG" 2>&1
echo DONE >> "$LOG"
