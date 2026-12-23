#!/usr/bin/env bash
# =============================================================================
# run_all.sh —— 交叉核对一键执行
#
# 用法：
#   ./run_all.sh                 # 默认规模：GRID_N=7, CPROP_N=3, BOOT_N=50
#   GRID_N=3 CPROP_N=2 BOOT_N=5 ./run_all.sh   # 冒烟测试
# =============================================================================
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"

export GRID_N="${GRID_N:-7}"
export CPROP_N="${CPROP_N:-3}"
export BOOT_N="${BOOT_N:-50}"

LOG="out/run_all.log"
mkdir -p out
: > "$LOG"

echo "=== [1/3] 原始程序版本 ===" | tee -a "$LOG"
Rscript run_src.R 2>&1 | tee -a "$LOG"

echo "=== [2/3] principalType 包 ===" | tee -a "$LOG"
Rscript run_pkg.R 2>&1 | tee -a "$LOG"

echo "=== [3/3] 逐元素比对 ===" | tee -a "$LOG"
Rscript compare.R 2>&1 | tee -a "$LOG"

echo "=== 完成，见 out/compare_report.txt ===" | tee -a "$LOG"
