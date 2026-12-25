#!/bin/bash
# 在 e1c 目录运行。平时只需要改第 1 步。
# 预演前 6 个任务    END_CHUNK=5 bash scripts/CMS_Complex/E1C_Reco.sh --dry-run
# 正式提交全部任务   bash scripts/CMS_Complex/E1C_Reco.sh
set -e  # 编译或提交出错就停下来

# -------- 1. 选样本和 Chunk 范围 --------
baseDirectory="/data/xiaoxue/data/CMS/AK4_MC_allPar"
files_block=(
    "QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24"
    # "QCD_Bin-PT-15to7000_herwig7-RunIIISummer24"
)

# 起点和终点都包含在内。命令行没指定时，默认从 0 跑到最后一个文件。
start_chunk="${START_CHUNK:-0}"
end_chunk="${END_CHUNK:-}"     # 也可以直接写 end_chunk=5

# 防止把 --dry-run 拼错后意外提交。编号只允许填数字。
if [ "$#" -gt 0 ] && [ "$*" != "--dry-run" ]; then
    echo "用法  bash $0 [--dry-run]"
    exit 1
fi
if [[ ! "$start_chunk" =~ ^[0-9]+$ || ! "$end_chunk" =~ ^[0-9]*$ ]]; then
    echo "Chunk 编号必须是非负整数，结束编号可以留空"
    exit 1
fi

# -------- 2. 建立本次输出目录，编译一次，所有任务共用 --------
cd /storage/xiaoxue/code/e1c
source /usr/local/root/6.26.14/bin/thisroot.sh
# 让提交节点和计算节点都能找到 ROOT 和 FastJet。
export PATH="$ROOTSYS/bin:/storage/xiaoxue/.local/bin:/usr/local/bin:/usr/bin:/bin"
export LD_LIBRARY_PATH="$ROOTSYS/lib:/storage/xiaoxue/.local/lib"

TIMESTAMP="${TIMESTAMP:-$(date +%Y%m%d_%H%M%S)}"
OUTPUT_DIR="$PWD/output/CMS_Complex_Reco_$TIMESTAMP"
echo "本次输出目录  $OUTPUT_DIR"
mkdir -p output
mkdir "$OUTPUT_DIR"   # 同名目录已存在就停止，避免混入上次的结果

cppname="E1C_Reco"
source_file="src/CMS_Complex/$cppname.cpp"
# 留下本次使用的源码，之后改粒子 pT 下限时也能查到之前的设置。
cp "$source_file" src/CMS_Complex/Merge_E1C_Reco.cpp \
    src/CMS_Complex/{Merge_E1C,Draw_Complex_Slices,Draw_Complex_3D}.h "$OUTPUT_DIR/"
cp scripts/CMS_Complex/Merge_E1C_Reco.sh "$OUTPUT_DIR/merge.sh"
g++ -O3 "$source_file" -o "$OUTPUT_DIR/$cppname" \
    $(root-config --cflags --libs) $(fastjet-config --cxxflags --libs)

g++ -O2 src/CMS_Complex/Merge_E1C_Reco.cpp -o "$OUTPUT_DIR/Merge_E1C_Reco" \
    $(root-config --cflags --libs)

# > 新建提交文件，>> 继续往里面写。前三行告诉 Condor 在哪里运行、运行哪个程序、去哪里读数据。
submit_file="$OUTPUT_DIR/E1C_Reco.sub"
echo "initialdir = $OUTPUT_DIR" > "$submit_file"
echo "executable = $OUTPUT_DIR/$cppname" >> "$submit_file"
echo "baseDirectory = $baseDirectory" >> "$submit_file"
cat scripts/CMS_Complex/E1C_Reco.sub >> "$submit_file"

cd "$OUTPUT_DIR"
mkdir -p rootfile/parts log

# -------- 3. 生成任务清单。外层选样本，内层选这个样本的 Chunk --------
for filename in "${files_block[@]}"; do
    input_dir="$baseDirectory/$filename"

    for file in "$input_dir"/Chunk*.root; do
        [ -f "$file" ] || continue
        name=$(basename "$file" .root)   # /路径/Chunk12.root 变成 Chunk12
        i=${name#Chunk}                  # 去掉开头的 Chunk，得到 12

        # continue 表示跳过当前文件。只保留编号正确且在范围内的 Chunk。
        [[ "$i" =~ ^(0|[1-9][0-9]*)$ ]] || continue
        if [ "$i" -lt "$start_chunk" ]; then continue; fi   # 小于起点
        if [ -n "$end_chunk" ] && [ "$i" -gt "$end_chunk" ]; then continue; fi   # 超过终点

        echo "$filename $i $file" >> candidates.txt
    done
done

# 有的 Chunk 虽然文件存在，里面却没有事件树。提交前用 ROOT 检查一次。
# 只把能读到 JetsAndDaughters 的输入写进 jobs.txt，其他文件记在 skipped.txt。
touch candidates.txt
sort -Vu -o candidates.txt candidates.txt
root -l -b > log/check_inputs.log 2>&1 <<'ROOT'
{
    ifstream input("candidates.txt");
    ofstream jobs("jobs.txt"), skipped("skipped.txt");
    string sample, path;
    int chunk;
    while (input >> sample >> chunk >> path)
    {
        TFile file(path.c_str(), "READ");
        TTree *tree = file.Get<TTree>("JetsAndDaughters");
        if (tree && tree->GetEntries() > 0)
            jobs << sample << " " << chunk << endl;
        else
            skipped << path << endl;
    }
}
ROOT

if [ -s skipped.txt ]; then
    echo "以下文件没有可读的事件树，本次跳过"
    cat skipped.txt
fi
if [ ! -s jobs.txt ]; then
    echo "没有可提交的输入，请检查样本目录、Chunk 范围和 log/check_inputs.log"
    exit 1
fi
echo "本次 Reco 任务数 $(wc -l < jobs.txt)"

# 每个样本单独保存 hadd 清单，和 C++ 实际输出的文件名一致。
while read -r sample i; do
    echo "rootfile/parts/${sample}_Complex_${i}_${i}.root" >> "hadd_$sample.txt"
done < jobs.txt

# -------- 4. 预演只检查任务。正式提交后，Condor 会自行安排并行运行 --------
if [ "$1" = "--dry-run" ]; then
    condor_submit -dry-run /dev/null E1C_Reco.sub
    echo "预演结束，未提交。任务清单在 $OUTPUT_DIR/jobs.txt"
    exit 0
fi

condor_submit -batch-name "Reco_Complex_$TIMESTAMP" E1C_Reco.sub

echo "等任务结束后，执行下面两行来合并、拟合和画图"
echo "cd $OUTPUT_DIR"
echo "bash merge.sh"
