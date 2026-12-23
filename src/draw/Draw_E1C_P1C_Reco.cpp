// 在 e1c 项目根目录下编译、运行，也可以给程序传入其他 Reco ROOT 文件。
// source /usr/local/root/6.26.14/bin/thisroot.sh
// g++ -O2 src/draw/Draw_E1C_P1C_Reco.cpp -o src/draw/Draw_E1C_P1C_Reco $(root-config --cflags --libs) -lz
// ./src/draw/Draw_E1C_P1C_Reco [rootfile/xxx.root] [pdf]
#include "Draw_E1C_P1C.h"

int main(int argc, char *argv[])
{
    TString input = "rootfile/QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24_Reco_0_5.root";
    TString output = "pdf";
    if (argc > 1) input = argv[1];
    if (argc > 2) output = argv[2];
    return DrawE1CP1C(input, output, "Reco");
}
// g++ -O2 src/draw/Draw_E1C_P1C_Reco.cpp -o src/draw/Draw_E1C_P1C_Reco $(root-config --cflags --libs) -lz