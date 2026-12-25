// Condor 结束后，先核对分块清单，再用 hadd 合并同一样本的加权和。每个 Chunk 只计一次。
// 例如两个任务分别处理 Chunk0–2 和 Chunk3–5，可在 e1c 根目录执行以下命令。
// source /usr/local/root/6.26.14/bin/thisroot.sh
// hadd rootfile/merged.root rootfile/parts/Gen_Complex_0_2.root rootfile/parts/Gen_Complex_3_5.root
// g++ -O2 src/CMS_Complex/Merge_E1C_Gen.cpp -o src/CMS_Complex/Merge_E1C_Gen $(root-config --cflags --libs)
// ./src/CMS_Complex/Merge_E1C_Gen rootfile/merged.root
//
// 默认输出 rootfile/Gen_Complex.root 和 pdf/Gen_Complex.pdf。也可以指定输出路径，例如
// ./src/CMS_Complex/Merge_E1C_Gen rootfile/merged.root rootfile/Gen_Complex_0_5.root pdf/Gen_Complex.pdf
// Gen 和 Reco 共用拟合与绘图代码。画图和筛选参数见 Merge_E1C.h。
#include "Merge_E1C.h"

int main(int argc, char *argv[])
{
    return MergeE1C(argc, argv, "Gen");
}
