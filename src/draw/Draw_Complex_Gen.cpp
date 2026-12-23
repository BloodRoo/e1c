// g++ -O2 src/draw/Draw_Complex_Gen.cpp -o src/draw/Draw_Complex_Gen $(root-config --cflags --libs)
// ./src/draw/Draw_Complex_Gen rootfile/Gen_Complex_0_5.root pdf/Gen_Complex.pdf
//
// 读取 Merge_E1C_Gen 或 Merge_E1C_Reco 已保存的拟合结果。Reco_ 开头的文件使用 Reco 标题。
// 可以从 main() 开始读。每组先调用 DrawMap 画二维图，再调用两次 DrawLines 画两种切片。
//
// 读图时分清三个量。
//   输入 nu = x + i*y。二维图的横轴是 x，纵轴是 y。
//   输出 1 - Delta_L = nu + c(nu)。左图显示输出的实部，右图显示输出的虚部。
//   相位检查值 max_phase_jump。每个 nu 都有一个值，来自该点背后的 pT 分箱。
// 在切片图上沿一条线走，改变的是 nu 的一个分量。判断是否画圈时，固定 nu 看 pT 的变化。

#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TMath.h>
#include <TMultiGraph.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <cmath>
#include <iostream>
#include <vector>

using namespace std;

// 想换切片，改下面的数值后重新编译、运行画图程序即可。FindBin 取所在格子的值，不做插值。
// 最好选计算网格上的点（默认间隔 0.05）。每个数对应一条线，图例给出这条线固定的分量。
// 两个方向共用取值和颜色。例如 1.4 对应 nu = 1.4 + i*y 或 nu = x + 1.4i。
struct Slice
{
    double value;
    int color;
};
const vector<Slice> slices = {
    {0.0, kBlack},    {0.2, kOrange-1}, {0.4, kViolet+2}, {0.6, kBlue+1},
    {0.8, kAzure+2},  {1.0, kAzure+7},  {1.2, kCyan+1},   {1.4, kTeal+3},
    {1.6, kGreen+2},  {1.8, kSpring-6}, {2.0, kOrange-3}, {2.2, kOrange+7},
    {2.4, kRed},      {2.6, kRed+2},    {2.8, kPink+7},   {3.0, kMagenta+1}
};

// 计算程序的 FitSlope 做过相位展开，然后记录相邻有效 pT 箱之间最大的绝对相位差。
// 这里用 pi/2（90 度）作为切片图的提醒阈值。若改阈值，记得同步更新切片图注。
// |F| 接近零时，轻微的变化就可能使相位转动很大。判断条件只检查角差，无法单独确定成因。
const double phaseLimit = TMath::Pi() / 2.;  // 只控制切片上的空心圆

// 二维图的横纵坐标是输入 nu 的实部和虚部，颜色是拟合结果的实部或虚部。
void DrawMap(TH2D *h)
{
    gPad->SetRightMargin(0.17);
    h->DrawCopy("COLZ");  // 所有拟合结果直接参与着色和色标范围计算
}

// 固定 Re(nu) 就沿着 y 轴读一列，固定 Im(nu) 就沿着 x 轴读一行。
void DrawLines(TH2D *h, TH2D *jump, bool fixReal, TLegend *legend)
{
    // fixed 决定取哪一列或哪一行，scan 是切片图真正的横轴。
    // fixReal 为 true  时，固定 Re(nu)，横轴 Im(nu) 从 0 到 3.7。
    // fixReal 为 false 时，固定 Im(nu)，横轴 Re(nu) 从 0 到 3，与实数版全范围图一致。
    // 这里的范围只影响切片的显示，ROOT 仍保存完整的 [0,3] x [0,4] 网格。
    TAxis *fixed = fixReal ? h->GetXaxis() : h->GetYaxis();
    TAxis *scan  = fixReal ? h->GetYaxis() : h->GetXaxis();
    const double low = 0.;
    double high = fixReal ? 3.7 : 3.;
    auto *lines = new TMultiGraph();
    lines->SetBit(kCanDelete);
    for (const auto &slice : slices)
    {
        // 外层循环每次画一条曲线。line 保存全部有效点，warning 只保存其中需要加圈的点。
        int bin = fixed->FindBin(slice.value);
        auto *line = new TGraph();
        auto *warning = new TGraph();
        for (int b = scan->FindBin(low); b <= scan->FindBin(high); ++b)
        {
            // 内层循环每次读曲线上的一个点。这里的 b 是沿切片移动的格子编号。
            // 无论固定哪一轴，GetBinContent 的第一个下标始终选 Re(nu)，第二个选 Im(nu)。
            int i = fixReal ? bin : b;
            int j = fixReal ? b : bin;
            // x 取正在扫描的 nu 分量，y 取拟合后的输出。h 由 main 选择实部图或虚部图。
            double x = scan->GetBinCenter(b);
            double y = h->GetBinContent(i, j);
            if (!isfinite(y)) continue;
            line->AddPoint(x, y);

            // 例子取自 Chunk0–5 的 P1C/all。固定 Re(nu) = 1.4，走到 Im(nu) = 1.75 时，
            // 背后 300 和 350 GeV 两箱的相位约为 -41.15 度和 -146.06 度，相差约 105 度。
            // 最大角差超过 90 度，所以在相同的 (x, y) 处叠加一个圈。曲线的陡峭程度不参与判断。
            // 左右图读取同一张 jump 表，即使当前画的是输出实部，也会标出这次相位变化。
            if (jump->GetBinContent(i, j) > phaseLimit) warning->AddPoint(x, y);
        }
        line->SetLineColor(slice.color);
        line->SetLineStyle(1);
        line->SetLineWidth(2);
        lines->Add(line, "L");
        // 在曲线上叠加空心圆，标出相邻有效 pT 箱的相位差超过阈值的点。
        if (warning->GetN() > 0)
        {
            warning->SetMarkerStyle(24);  // ROOT 的 24 号点型是空心圆，大小不代表误差
            warning->SetMarkerColor(line->GetLineColor());
            lines->Add(warning, "P");     // P 只画标记，避免把不相邻的警告点连成另一条线
        }
        else delete warning;
        if (legend) legend->AddEntry(line, Form("%.1f", slice.value), "l");
    }
    gPad->SetGrid();
    lines->Draw("A");
    lines->GetXaxis()->SetLimits(low, high);
    lines->GetXaxis()->SetTitle(scan->GetTitle());
    lines->GetYaxis()->SetTitle(h->GetTitle());
}

int main(int argc, char *argv[])
{
    // 第一步，不带参数时读默认样本。也可以依次传入 ROOT 文件名和输出 PDF 文件名。
    TString input = argc > 1 ? argv[1] : "rootfile/Gen_Complex_0_5.root";
    TString level = TString(gSystem->BaseName(input)).BeginsWith("Reco_") ? "Reco" : "Gen";
    TString pdf = argc > 2 ? TString(argv[2]) : "pdf/" + level + "_Complex.pdf";
    TFile file(input, "READ");
    if (file.IsZombie()) return 1;
    gSystem->mkdir(gSystem->DirName(pdf), true);
    // 批处理模式下不弹出窗口。以下设置控制色标、坐标文字和页面尺寸。
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kViridis);
    gStyle->SetNumberContours(100);
    gStyle->SetGridColor(kGray);
    gStyle->SetTitleSize(0.045, "XY");
    gStyle->SetLabelSize(0.035, "XYZ");
    TCanvas canvas("canvas", "", 1460, 800);
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextFont(42);

    // 第二步，打开一个多页 PDF。遍历 all、q、g，每类分别画 E1C 和 P1C。
    // other 仍保存在 ROOT 里，也包含在 all 的统计中，这里没有为它单独生成页面。
    canvas.Print(pdf + "[");
    for (TString flavor : {"all", "q", "g"})
    for (TString observable : {"E1C", "P1C"})
    {
        // 同一目录的三张表一一对应。例如 P1C/all 下的同一格都对应同一个 nu。
        // 原始 16 个复数可在该目录的 Re_F 和 Im_F 中查到，画切片无需重新做 pT 拟合。
        TString dir = observable + "/" + flavor + "/";
        TH2D *re = file.Get<TH2D>(dir + "Re_trajectory");
        TH2D *im = file.Get<TH2D>(dir + "Im_trajectory");
        TH2D *jump = file.Get<TH2D>(dir + "max_phase_jump");
        if (!re || !im || !jump)
        {
            cerr << "找不到 " << dir << " 下的复数结果，请先运行 Merge_E1C_" << level << endl;
            canvas.Print(pdf + "]");
            return 1;
        }
        if (re->GetMaximum() < re->GetMinimum()) continue;

        // 第三步，每组按顺序输出 3 页。page = 0 画二维图，1 固定实部，2 固定虚部。
        // 例如默认 PDF 的第 4 至 6 页是 P1C/all，第 5 页就是固定实部的曲线。
        TString pages[] = {"Complex plane", "Fixed Re(#nu)", "Fixed Im(#nu)"};
        for (int page = 0; page < 3; ++page)
        {
            canvas.Clear();
            canvas.Divide(2, 1, 0.002, 0.002);
            TLegend legend(0.10, 0.015, 0.90, 0.115);
            legend.SetNColumns((slices.size() + 1) / 2);  // 图例分两行
            legend.SetBorderSize(0);
            legend.SetTextSize(0.031);
            for (int side = 0; side < 2; ++side)
            {
                // 左边 side = 0 画 Re(1-Delta_L)，右边 side = 1 画 Im(1-Delta_L)。
                canvas.cd(side + 1);
                gPad->SetMargin(0.13, 0.04, page == 0 ? 0.13 : 0.23, 0.16);
                gPad->SetTicks();
                TH2D *h = side == 0 ? re : im;
                if (page == 0)
                {
                    DrawMap(h);
                    text.SetTextSize(0.039);
                    text.DrawLatexNDC(0.5, 0.885, h->GetTitle());
                }
                // 左右图共用图例，只在画左图时添加条目，避免每种颜色出现两次。
                else DrawLines(h, jump, page == 1, side == 0 ? &legend : nullptr);
            }
            canvas.cd();
            text.SetTextSize(0.044);
            text.DrawLatexNDC(0.5, 0.956, level + "   /   " + observable + "   /   " + flavor + " jets     #font[62]{" + pages[page] + "}");
            if (page != 0)
            {
                text.SetTextSize(0.028);
                text.DrawLatexNDC(0.5, 0.889, "Open circles mark phase steps above #pi/2 between adjacent p_{T} bins.");
                legend.DrawClone();
            }
            canvas.Print(pdf, "Title:" + dir + pages[page]);  // 左右面板都画完后，整页写入 PDF
        }
    }
    canvas.Print(pdf + "]");  // 关闭多页 PDF，完整样本共 3 类 x 2 种测量 x 3 页 = 18 页
    return 0;
}
