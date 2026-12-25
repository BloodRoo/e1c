#pragma once
// Merge 和独立重画程序读取同一组 ROOT 表，使用相同的切片与筛选。
#include "Draw_Complex_3D.h"
#include <TFile.h>
#include <TGraph.h>
#include <TLegend.h>
#include <TLegendEntry.h>
#include <TMath.h>
#include <TMultiGraph.h>
#include <TROOT.h>
#include <TStyle.h>
#include <iostream>

namespace
{
using namespace std;

TString PdfStem(TString pdf)
{
    if (pdf.EndsWith(".pdf", TString::kIgnoreCase)) pdf.Remove(pdf.Length() - 4);
    return pdf;
}

// 想换切片，改下面的数值后重新编译本程序，继续使用同一份 hadd 输出即可。
// FindBin 取所在格子的值，不做插值。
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

// 第十步拟合时会展开相位，记录相邻有效 pT 箱之间最大的绝对相位差。
// 这里用 pi/2（90 度）作为切片图的提醒阈值。若改阈值，记得同步更新切片图注。
// |F| 接近零时，轻微的变化就可能使相位转动很大。判断条件只检查角差，无法单独确定成因。
const double phaseLimit = TMath::Pi() / 2.;  // 用于切片空心圆和旧版 U 形缺口图，不改变拟合
constexpr bool drawRegionMask = false;      // 需要额外的 *_3D_masked.pdf 时开启

// 二维图的横纵坐标是输入 nu 的实部和虚部，颜色是拟合结果的实部或虚部。
void DrawMap(TH2D *h)
{
    gPad->SetRightMargin(0.17);
    h->DrawCopy("COLZ");  // 所有拟合结果直接参与着色和色标范围计算
}

// 每个连续区段用独立的 TGraph，以免跨过缺失的格子画线。孤立点保留为圆点。
void DrawLines(TH2D *h, TH2D *jump, bool fixReal, TH2D *keep = nullptr)
{
    TAxis *fixed = fixReal ? h->GetXaxis() : h->GetYaxis();
    TAxis *scan  = fixReal ? h->GetYaxis() : h->GetXaxis();
    // 三种切片都显示整个扫描轴，便于逐点对照。
    const int last = scan->GetNbins();
    const double high = scan->GetBinCenter(last);
    auto *lines = new TMultiGraph();
    lines->SetBit(kCanDelete);
    for (const auto &slice : slices)
    {
        const int bin = fixed->FindBin(slice.value);
        TGraph *line = nullptr;
        auto finish = [&]() {
            if (!line) return;
            line->SetLineColor(slice.color);
            line->SetLineWidth(2);
            line->SetMarkerStyle(20);
            line->SetMarkerSize(0.75);
            line->SetMarkerColor(slice.color);
            lines->Add(line, line->GetN() == 1 ? "P" : "L");
            line = nullptr;
        };
        TGraph *warning = nullptr;
        for (int b = 1; b <= last; ++b)
        {
            const int i = fixReal ? bin : b;
            const int j = fixReal ? b : bin;
            const double x = scan->GetBinCenter(b);
            const double y = h->GetBinContent(i, j);
            if (!isfinite(y) || (keep && keep->GetBinContent(i, j) != 1.))
            {
                finish();
                continue;
            }
            if (!line) line = new TGraph();
            line->AddPoint(x, y);
            if (!keep && jump->GetBinContent(i, j) > phaseLimit)
            {
                if (!warning) warning = new TGraph();
                warning->AddPoint(x, y);
            }
        }
        finish();
        if (warning)
        {
            warning->SetMarkerStyle(24);
            warning->SetMarkerColor(slice.color);
            lines->Add(warning, "P");
        }
    }
    gPad->SetGrid();
    if (!lines->GetListOfGraphs() || lines->GetListOfGraphs()->IsEmpty())
    {
        delete lines;
        TLatex text;
        text.SetTextAlign(22);
        text.DrawLatexNDC(0.5, 0.5, "No valid points on these slices");
        return;
    }
    lines->Draw("A");
    lines->GetXaxis()->SetLimits(0., high);
    lines->GetXaxis()->SetTitle(scan->GetTitle());
    lines->GetYaxis()->SetTitle(h->GetTitle());
    if (keep)
    {
        for (auto *axis : {lines->GetXaxis(), lines->GetYaxis()})
        {
            axis->SetTitleSize(0.056);
            axis->SetLabelSize(0.047);
            axis->SetTitleOffset(1.04);
            axis->SetNdivisions(505);
        }
    }
}

// 颜色只编码固定分量的数值，两个方向共用图例。
void DrawSliceLegend(bool quality)
{
    TLegend legend(0.10, 0.012, 0.90, quality ? 0.091 : 0.115);
    legend.SetNColumns((slices.size() + 1) / 2);
    legend.SetBorderSize(0);
    legend.SetTextSize(quality ? 0.023 : 0.031);
    for (const auto &slice : slices)
    {
        auto *entry = legend.AddEntry(static_cast<TObject *>(nullptr), Form("%.1f", slice.value), "l");
        entry->SetLineColor(slice.color);
        entry->SetLineWidth(2);
    }
    legend.DrawClone();
}

// 每页两列对照固定虚部和固定实部。两行是输出轨迹的实部和虚部。
bool DrawQualitySlices(const TString &pdf, const TString &level, const vector<SurfacePage> &pages,
                       SurfaceMode mode)
{
    const TString label = mode == SurfaceMode::Strict ? "strict fit quality" : "fit quality";
    TCanvas canvas("quality_slices", "", 1500, 1150);
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextFont(42);
    canvas.Print(pdf + "[");
    for (const auto &page : pages)
    {
        canvas.Clear();
        const auto masks = page.Masks(mode);
        for (int side = 0; side < 2; ++side)
        for (int col = 0; col < 2; ++col)
        {
            const double left = 0.008 + col * 0.494;
            const double top = 0.857 - side * 0.38;
            canvas.cd();
            auto *pad = new TPad(Form("slice_%d_%d", side, col), "", left, top - 0.38, left + 0.49, top);
            pad->Draw();
            pad->cd();
            pad->SetMargin(0.12, 0.043, 0.165, 0.045);
            pad->SetTicks();
            DrawLines(side == 0 ? page.re : page.im, page.jump, col == 1, side == 0 ? masks.re : masks.im);
        }
        canvas.cd();
        text.SetTextSize(0.033);
        text.DrawLatexNDC(0.5, 0.967, level + "   /   " + page.observable + "   /   " + page.flavor
                          + " jets     #bf{Slices (" + label + ")}");
        text.SetTextSize(0.022);
        text.DrawLatexNDC(0.5, 0.923, page.QualityLabel(mode));
        text.SetTextSize(0.028);
        text.DrawLatexNDC(0.26, 0.874, "#bf{Fixed Im(#nu)}");
        text.DrawLatexNDC(0.75, 0.874, "#bf{Fixed Re(#nu)}");
        DrawSliceLegend(true);
        canvas.Print(&page == &pages.back() ? pdf + ")" : pdf,
                     "Title:" + page.observable + "/" + page.flavor + "/" + label);
    }
    return !gSystem->AccessPathName(pdf, kReadPermission);
}

int DrawComplexPlots(const TString &path, const TString &pdf, const TString &level, bool fromMerge)
{
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gSystem->mkdir(gSystem->DirName(pdf), true);
    const TString stem = PdfStem(pdf);
    // 第十二步，重新打开刚写好的 ROOT 文件，用同一组二维表画出分布和切片。
    // 固定虚部时横轴 Re(nu) 仍从 0 开始。other 保存在 ROOT 中，PDF 只画 all、q、g。
    TFile file(path, "READ");
    if (file.IsZombie()) return 1;
    // 以下设置控制色标、坐标文字和页面尺寸。
    gStyle->SetPalette(kViridis);
    gStyle->SetNumberContours(100);
    gStyle->SetGridColor(kGray);
    gStyle->SetTitleSize(0.045, "XY");
    gStyle->SetLabelSize(0.035, "XYZ");
    TCanvas canvas("canvas", "", 1460, 800);
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextFont(42);

    // 打开一个多页 PDF。遍历 all、q、g，每类分别画 E1C 和 P1C。
    vector<SurfacePage> surfaces;
    canvas.Print(pdf + "[");
    for (TString flavor : {"all", "q", "g"})
    for (TString observable : {"E1C", "P1C"})
    {
        // 同一目录的各张表一一对应。例如 P1C/all 下的同一格都对应同一个 nu。
        // 原始 16 个复数可在该目录的 Re_F 和 Im_F 中查到，画切片无需重新做 pT 拟合。
        TString dir = observable + "/" + flavor + "/";
        TH2D *re = file.Get<TH2D>(dir + "Re_trajectory");
        TH2D *im = file.Get<TH2D>(dir + "Im_trajectory");
        TH2D *jump = file.Get<TH2D>(dir + "max_phase_jump");
        if (!re || !im || !jump)
        {
            cerr << "找不到 " << dir << " 下的复数结果" << endl;
            canvas.Print(pdf + "]");
            return 1;
        }
        if (re->GetMaximum() < re->GetMinimum() && im->GetMaximum() < im->GetMinimum()) continue;
        auto readMasks = [&](TString key) -> ComponentMasks {
            auto *real = file.Get<TH2D>(dir + key + "_re");
            auto *imag = file.Get<TH2D>(dir + key + "_im");
            // 只有旧文件才回退到联合筛选。缺一张分量表时不混用两套规则。
            if (!real && !imag && !fromMerge) real = imag = file.Get<TH2D>(dir + key);
            return {real, imag};
        };
        surfaces.push_back({observable, flavor, re, im, jump, readMasks("fit_keep"), readMasks("fit_keep_strict")});

        // 每组按顺序输出 3 页。page = 0 画二维图，1 固定实部，2 固定虚部。
        // 例如默认 PDF 的第 4 至 6 页是 P1C/all，第 5 页就是固定实部的曲线。
        TString pages[] = {"Complex plane", "Fixed Re(#nu)", "Fixed Im(#nu)"};
        for (int page = 0; page < 3; ++page)
        {
            canvas.Clear();
            canvas.Divide(2, 1, 0.002, 0.002);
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
                else DrawLines(h, jump, page == 1);
            }
            canvas.cd();
            text.SetTextSize(0.044);
            text.DrawLatexNDC(0.5, 0.956, level + "   /   " + observable + "   /   " + flavor + " jets     #font[62]{" + pages[page] + "}");
            if (page != 0)
            {
                text.SetTextSize(0.028);
                text.DrawLatexNDC(0.5, 0.889, "Open circles mark phase steps above #pi/2 between adjacent p_{T} bins.");
                DrawSliceLegend(false);
            }
            canvas.Print(pdf, "Title:" + dir + pages[page]);  // 左右面板都画完后，整页写入 PDF
        }
    }
    canvas.Print(pdf + "]");  // 关闭多页 PDF，完整样本共 3 类 x 2 种测量 x 3 页 = 18 页
    cout << "已写入 " << pdf << endl;

    // 第十三步，沿用二维图的轨迹和页序。输入文件保持打开，直到所有曲面绘制完成。
    if (surfaces.empty()) return 0;
    if (!DrawSurfacePdf(canvas, stem + "_3D.pdf", level, surfaces, SurfaceMode::Full, phaseLimit))
        return 1;
    if (drawRegionMask &&
        !DrawSurfacePdf(canvas, stem + "_3D_masked.pdf", level, surfaces, SurfaceMode::Region, phaseLimit))
        return 1;
    // 独立重画时兼容只有完整轨迹或只有普通筛选表的旧 ROOT。
    for (SurfaceMode mode : {SurfaceMode::Quality, SurfaceMode::Strict})
    {
        const bool strict = mode == SurfaceMode::Strict;
        const TString suffix = strict ? "_strict.pdf" : "_quality.pdf";
        for (const auto &page : surfaces)
            if (!page.Masks(mode).re || !page.Masks(mode).im)
            {
                cerr << "ROOT 文件中缺少 " << (strict ? "fit_keep_strict" : "fit_keep") << "_re 或 _im"
                     << "，生成对应筛选图请重新运行 Merge_E1C_" << level << endl;
                return fromMerge ? 1 : 0;
            }
        if (!DrawSurfacePdf(canvas, stem + "_3D" + suffix, level, surfaces, mode, phaseLimit)
            || !DrawQualitySlices(stem + "_Slices" + suffix, level, surfaces, mode))
        {
            cerr << "无法写入质量筛选图 " << stem << suffix << endl;
            return 1;
        }
    }
    return 0;
}
}
