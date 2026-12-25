// g++ -O2 src/draw/Draw_Complex_Gen.cpp -o src/draw/Draw_Complex_Gen $(root-config --cflags --libs)
// ./src/draw/Draw_Complex_Gen rootfile/Gen_Complex_0_5.root pdf/Gen_Complex.pdf
//
// 读取 Merge_E1C_Gen 或 Merge_E1C_Reco 已保存的拟合结果。Reco_ 开头的文件使用 Reco 标题。
// 按 ROOT 中实部和虚部各自的筛选表 重画普通和严格筛选的切片与曲面。
#include "../CMS_Complex/Draw_Complex_Slices.h"

int main(int argc, char *argv[])
{
    // 第一步，不带参数时读默认样本。也可以依次传入 ROOT 文件名和输出 PDF 文件名。
    TString input = argc > 1 ? argv[1] : "rootfile/Gen_Complex_0_5.root";
    TString level = TString(gSystem->BaseName(input)).BeginsWith("Reco_") ? "Reco" : "Gen";
    TString pdf = argc > 2 ? TString(argv[2]) : "pdf/" + level + "_Complex.pdf";
    return DrawComplexPlots(input, pdf, level, false);
}
