#!/bin/bash
# 提交脚本会把本文件复制为输出目录里的 merge.sh。等 Condor 结束后再运行。
set -e
cd "$(dirname "$0")"
source /usr/local/root/6.26.14/bin/thisroot.sh

# 同一次提交中不同样本各自合并，避免把 Pythia 和 Herwig 加在一起。
for list in hadd_*.txt; do
    sample=${list#hadd_}
    sample=${sample%.txt}
    echo "准备合并 $sample，共 $(wc -l < "$list") 个分块"

    # 缺文件时先停下，防止 hadd 留下空文件或误用不完整的结果。
    while read -r file; do
        if [ ! -s "$file" ]; then
            echo "缺少 $file，请先查看任务状态和 log 目录"
            exit 1
        fi
    done < "$list"

    # 所有分块齐全后先加权求和，再拟合和画图。
    merged="rootfile/merged_$sample.root"
    hadd -f "$merged" @"$list"
    ./Merge_E1C_Reco "$merged" "rootfile/Reco_Complex_$sample.root" "pdf/Reco_Complex_$sample.pdf"
done
