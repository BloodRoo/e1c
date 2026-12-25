#pragma once
// 全区间拟合和斜率稳定性检查只做一遍。两套逐点拟合图共用结果。
// 完整轨迹、诊断量及普通和严格两套逐点筛选结果一起保存在 ROOT 里。

#include "Draw_Complex_Slices.h"
#include <TAxis.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TDirectory.h>
#include <TError.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <fstream>
#include <iostream>
#include <vector>

namespace
{
using namespace std;

// 这里的分箱和类别编号与另一个程序保持一致。
// 横轴 x = Re(nu)，纵轴 y = Im(nu)。步长 0.05，包含 y = 0 这条实数线。
const int Steps = 20;                  // 每单位取 20 格，改成 40 可加密网格
const double Step = 1. / Steps;
const int NRe = 3 * Steps + 1;         // 0 到 3
const int NIm = 4 * Steps + 1;         // 0 到 4
const int NPt = 16;                    // 250, 300, ..., 1000 GeV
const double PtFirst = 250., PtWidth = 50.;
const bool drawFits = true;            // 改成 false 可跳过逐点拟合图，仍输出二维图、切片和三维图
const int imPerPdf = 9;               // 每份固定虚部图 9 × 61 页
const int rePerPdf = 7;               // 每份固定实部图 7 × 81 页，末份按实际数量
static_assert(imPerPdf > 0 && rePerPdf > 0, "每份 PDF 至少包含一个固定值");

// 两条直线分别检查。近水平线的总方差很小，允许绝对残差足够小的线通过。
constexpr double minR2 = 0.95;
constexpr double maxRMSE = 0.02;       // ln|F| 或弧度
constexpr int minFitBins = 3;          // 两点可定一直线，但没有剩余自由度
// 严格版在普通筛选基础上检查斜率。要求全部 pT 箱有效，避免跨过空箱拼接窗口。
constexpr int windowBins = 8;
constexpr int nWindows = NPt - windowBins + 1;
constexpr double maxWindowShift = 0.10;  // 连续 8 箱，平移 1 箱
constexpr double maxOmitShift = 0.05;    // 每次去掉不同的 1 箱
constexpr double slopeZero = 1.e-12;     // 数值零，避免水平线出现 0/0
static_assert(windowBins >= minFitBins && windowBins < NPt, "滑窗宽度不合适");
static_assert(maxWindowShift >= 0. && maxOmitShift >= 0., "斜率偏移上限应非负");

// 喷注类别 f 的四个取值。
const int all = 0;                    // 所有喷注
const int q = 1;                      // 夸克或反夸克喷注
const int g = 2;                      // 胶子喷注
const int other = 3;                  // 其余喷注

// 所有分块累加后的结果。下标依次是喷注类别 f、pT 箱 b、nu 实部 i、nu 虚部 j。
Long64_t jetCount[4][NPt] = {};
double sumWeight[4][NPt] = {};
complex<double> sumE1C[4][NPt][NRe][NIm] = {};
complex<double> sumP1C[4][NPt][NRe][NIm] = {};

// 这两个数组存放加权平均值 F，下标顺序和上面的加权和完全相同。
complex<double> F_E1C[4][NPt][NRe][NIm] = {};
complex<double> F_P1C[4][NPt][NRe][NIm] = {};

struct LineFit
{
    double slope = NAN, intercept = NAN;
    double r2 = NAN, rmse = NAN;
    array<double, nWindows> windows;
    array<double, NPt> omissions;
    double windowShift = NAN, omitShift = NAN;

    LineFit()
    {
        windows.fill(NAN);
        omissions.fill(NAN);
    }

    bool Pass(bool strict) const
    {
        if (!isfinite(slope) || !isfinite(rmse)) return false;
        if (!(r2 >= minR2 || rmse <= maxRMSE)) return false;
        return !strict || (windowShift <= maxWindowShift && omitShift <= maxOmitShift);
    }
};

struct ComplexFit
{
    int n = 0;
    double maxJump = 0.;
    // 缓存有效箱，按两个方向翻页时共用相同的散点和直线。
    double x[NPt], y[2][NPt];
    LineFit line[2];  // 0 为 ln|F|，1 为展开相位

    bool Pass(int side, bool strict = false) const
    {
        return n >= (strict ? NPt : minFitBins) && line[side].Pass(strict);
    }
    bool BothPass(bool strict = false) const { return Pass(0, strict) && Pass(1, strict); }

    const char *Reason(bool strict) const
    {
        if (BothPass(strict)) return "keep";
        if (n < (strict ? NPt : minFitBins)) return "too_few_bins";
        if (Pass(0, strict)) return "phase";
        if (Pass(1, strict)) return "logabs";
        return "both";
    }
};
ComplexFit results[NRe][NIm][4][2];  // 下标依次为实部、虚部、喷注类别、观测量

// 在全区间展开相位后取子集，删箱时不重新选择相位分支。区间为 [first, stop)。
double RefitSlope(const double *x, const double *y, int first, int stop, int omit = -1)
{
    double meanX = 0., meanY = 0.;
    int n = 0;
    for (int b = first; b < stop; ++b)
    {
        if (b == omit) continue;
        meanX += x[b];
        meanY += y[b];
        ++n;
    }
    meanX /= n;
    meanY /= n;
    double xx = 0., xy = 0.;
    for (int b = first; b < stop; ++b)
    {
        if (b == omit) continue;
        const double dx = x[b] - meanX;
        xx += dx * dx;
        xy += dx * (y[b] - meanY);
    }
    return xy / xx;
}

template<size_t N>
double MaxRelativeShift(double full, const array<double, N> &slopes)
{
    if (!isfinite(full)) return NAN;
    double shift = 0.;
    for (double slope : slopes)
    {
        if (!isfinite(slope)) return NAN;
        if (abs(full) <= slopeZero)
        {
            if (abs(slope) > slopeZero) return INFINITY;
        }
        else shift = max(shift, abs(slope - full) / abs(full));
    }
    return shift;
}

ComplexFit FitSlope(const complex<double> F[][NRe][NIm], int i, int j)
{
    // 与原拟合相同的有效箱、相位展开顺序和等权最小二乘公式。
    ComplexFit fit{};
    double sumX = 0., sumXX = 0.;
    complex<double> sumY = 0., sumXY = 0.;
    for (int b = 0; b < NPt; ++b)
    {
        const auto value = F[b][i][j];
        if (!isfinite(abs(value)) || abs(value) == 0.) continue;
        double phase = arg(value);
        if (fit.n > 0)
        {
            // 取最短带符号角差。这里假设相邻有效箱之间的真实相位变化小于 pi。
            const double previous = fit.y[1][fit.n-1];
            const double jump = remainder(phase - previous, 2. * TMath::Pi());
            phase = previous + jump;
            fit.maxJump = max(fit.maxJump, abs(jump));
        }
        const double x = log(PtFirst + b * PtWidth);
        const complex<double> y(log(abs(value)), phase);
        fit.x[fit.n] = x;
        fit.y[0][fit.n] = y.real();
        fit.y[1][fit.n] = y.imag();
        ++fit.n;
        sumX += x;
        sumXX += x * x;
        sumY += y;
        sumXY += x * y;
    }

    // 斜率和质量用同一批原始散点。两点拟合仍写入完整轨迹。
    const int n = fit.n;
    if (n < 2) return fit;
    const auto slope = (double(n) * sumXY - sumX * sumY) / (n * sumXX - sumX * sumX);
    for (int side = 0; side < 2; ++side)
    {
        LineFit &line = fit.line[side];
        line.slope = side == 0 ? slope.real() : slope.imag();
        const double mean = (side == 0 ? sumY.real() : sumY.imag()) / n;
        line.intercept = mean - line.slope * (sumX / n);
        double residual = 0., total = 0.;
        for (int b = 0; b < n; ++b)
        {
            const double y = fit.y[side][b];
            residual += pow(y - (line.intercept + line.slope * fit.x[b]), 2);
            total += pow(y - mean, 2);
        }
        line.rmse = sqrt(residual / n);
        if (total > 1.e-20) line.r2 = 1. - residual / total;

        if (n != NPt) continue;
        for (int start = 0; start < nWindows; ++start)
            line.windows[start] = RefitSlope(fit.x, fit.y[side], start, start + windowBins);
        for (int b = 0; b < NPt; ++b)
            line.omissions[b] = RefitSlope(fit.x, fit.y[side], 0, NPt, b);
        line.windowShift = MaxRelativeShift(line.slope, line.windows);
        line.omitShift = MaxRelativeShift(line.slope, line.omissions);
    }
    return fit;
}

struct CutCounts
{
    int re = 0, im = 0;
    bool Any() const { return re || im; }
};

void DrawFitPage(TCanvas &canvas, const TString &pdf, const TString &level,
                 int i, int j, int page, int pages, bool fixReal, CutCounts rejected, CutCounts strictRejected);

// 两个程序的网格必须相同。读入时核对 bin 数和每个 bin 的边界。
bool SameAxis(TAxis *axis, int n, double firstCenter, double width)
{
    if (axis->GetNbins() != n) return false;
    for (int k = 0; k <= n; k++)
    {
        double edge = firstCenter + (k - 0.5) * width;
        if (abs(axis->GetBinLowEdge(k+1) - edge) > 1.e-9) return false;
    }
    return true;
}

// 输出文件可能已存在。检查不同写法的路径是否指向同一个文件，避免覆盖输入。
bool SameFile(TString a, TString b)
{
    if (a == b) return true;
    FileStat_t first, second;
    if (gSystem->GetPathInfo(a, first) != 0 || gSystem->GetPathInfo(b, second) != 0)
        return false;
    return first.fDev == second.fDev && first.fIno == second.fIno;
}

// 实部和虚部各有 6 条线。CSV 的旧列保留至少一条线失败的组数。
CutCounts RecordRejected(ofstream &review, const TString &name, int page, int i, int j, bool strict)
{
    CutCounts counts;
    int rejected = 0;
    for (int f : {all, q, g})
        for (const auto &fit : results[i][j][f])
        {
            if (!fit.Pass(0, strict)) ++counts.re;
            if (!fit.Pass(1, strict)) ++counts.im;
            if (!fit.BothPass(strict)) ++rejected;
        }
    if (rejected)
    {
        review << gSystem->BaseName(name) << ',' << page << ',' << i * Step
               << ',' << j * Step << ',' << rejected;
        for (int f : {all, q, g})
            for (const auto &fit : results[i][j][f]) review << ',' << fit.Reason(strict);
        review << ',' << counts.re << ',' << counts.im << '\n';
    }
    return counts;
}

// 每个方向单独分册。固定分量慢变，扫描分量按 0.05 递增。
bool DrawFitBooks(const TString &stem, const TString &level, const vector<TString> &files)
{
    TCanvas canvas("fits", "", 1440, 1060);
    gStyle->SetGridColor(TColor::GetColor("#DDE5ED"));
    for (bool fixReal : {false, true})
    {
        const TString dir = stem + (fixReal ? "_Fits_Re" : "_Fits");
        gSystem->mkdir(dir, true);
        const TString index = dir + "/rejected_pages.csv";
        const TString strictIndex = dir + "/rejected_pages_strict.csv";
        for (const auto &file : files)
            if (SameFile(file, index) || SameFile(file, strictIndex))
            {
                cerr << "舍弃页清单与其他文件同名 " << file << endl;
                return false;
            }
        ofstream review(index.Data()), strictReview(strictIndex.Data());
        if (!review || !strictReview)
        {
            cerr << "无法创建舍弃页清单 " << dir << endl;
            return false;
        }
        for (auto *csv : {&review, &strictReview})
            *csv << "pdf,page,Re_nu,Im_nu,rejected_count,E1C_all,P1C_all,E1C_q,P1C_q,E1C_g,P1C_g,rejected_re,rejected_im\n";
        const int fixed = fixReal ? NRe : NIm;
        const int scan = fixReal ? NIm : NRe;
        const int perPdf = fixReal ? rePerPdf : imPerPdf;
        for (int first = 0; first < fixed; first += perPdf)
        {
            const int stop = min(first + perPdf, fixed);
            const int pages = (stop - first) * scan;
            const TString name = dir + Form("/%02d_%sNu_%.2f-%.2f.pdf", first / perPdf + 1,
                                             fixReal ? "Re" : "Im", first * Step, (stop-1) * Step);
            for (const auto &file : files)
                if (SameFile(file, name))
                {
                    cerr << "拟合图与其他文件同名 " << name << endl;
                    return false;
                }
            cout << "正在绘制 " << name << "，共 " << pages << " 页" << endl;
            canvas.Print(name + "[");
            for (int page = 0; page < pages; ++page)
            {
                const int a = first + page / scan, b = page % scan;
                const int i = fixReal ? a : b, j = fixReal ? b : a;
                const auto rejected = RecordRejected(review, name, page + 1, i, j, false);
                const auto strictRejected = RecordRejected(strictReview, name, page + 1, i, j, true);
                DrawFitPage(canvas, name, level, i, j, page + 1, pages, fixReal, rejected, strictRejected);
            }
            if (gSystem->AccessPathName(name, kReadPermission))
            {
                cerr << "无法写入拟合图 " << name << endl;
                return false;
            }
        }
        review.close();
        strictReview.close();
        if (!review || !strictReview)
        {
            cerr << "舍弃页清单写入失败 " << dir << endl;
            return false;
        }
    }
    return true;
}

// 保存每次重拟合的斜率和判定使用的最大相对偏移。第三轴直接用对应箱的 pT 中心。
void WriteStability(int f, int obs, const TString &axes)
{
    const double h = Step / 2., low = PtFirst - PtWidth / 2.;
    for (int side = 0; side < 2; ++side)
    {
        const TString tag = side == 0 ? "logabs" : "phase";
        TH3D windows("fit_window_slope_" + tag, Form("%d-bin slope", windowBins) + axes + ";First p_{T} [GeV]",
                     NRe, -h, 3+h, NIm, -h, 4+h, nWindows, low, low + nWindows * PtWidth);
        TH3D omissions("fit_omit_slope_" + tag, "Leave-one-out slope" + axes + ";Omitted p_{T} [GeV]",
                       NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, low + NPt * PtWidth);
        TH2D windowRel("fit_window_rel_" + tag, "Max relative slope shift (windows)" + axes,
                       NRe, -h, 3+h, NIm, -h, 4+h);
        TH2D omitRel("fit_omit_rel_" + tag, "Max relative slope shift (leave one out)" + axes,
                     NRe, -h, 3+h, NIm, -h, 4+h);
        for (int i = 0; i < NRe; ++i)
        for (int j = 0; j < NIm; ++j)
        {
            const auto &line = results[i][j][f][obs].line[side];
            for (int k = 0; k < nWindows; ++k)
                windows.SetBinContent(i+1, j+1, k+1, line.windows[k]);
            for (int k = 0; k < NPt; ++k)
                omissions.SetBinContent(i+1, j+1, k+1, line.omissions[k]);
            windowRel.SetBinContent(i+1, j+1, line.windowShift);
            omitRel.SetBinContent(i+1, j+1, line.omitShift);
        }
        windows.Write();
        omissions.Write();
        windowRel.Write();
        omitRel.Write();
    }
}

int MergeE1C(int argc, char *argv[], const TString &level)
{
    if (argc < 2 || argc > 4)
    {
        cerr << "用法  Merge_E1C_" << level << " 合并后的.root [输出.root] [输出.pdf]" << endl;
        return 1;
    }
    TString InputFile_Name = argv[1];
    TString path = "rootfile/" + level + "_Complex.root";
    TString pdf = "pdf/" + level + "_Complex.pdf";
    if (argc >= 3) path = argv[2];
    if (argc == 4) pdf = argv[3];

    const TString stem = PdfStem(pdf);
    vector<TString> files = {InputFile_Name, path, pdf, stem + "_3D.pdf",
                             stem + "_3D_quality.pdf", stem + "_Slices_quality.pdf",
                             stem + "_3D_strict.pdf", stem + "_Slices_strict.pdf"};
    if (drawRegionMask) files.push_back(stem + "_3D_masked.pdf");
    for (size_t i = 0; i < files.size(); ++i)
    for (size_t j = 0; j < i; ++j)
    if (SameFile(files[i], files[j]))
    {
        cerr << "输入 ROOT、输出 ROOT 和 PDF 需要使用不同的文件" << endl;
        return 1;
    }

    // 读取第八步经过 hadd 合并的直方图。分块是否完整需要在 hadd 前核对。
    TFile input(InputFile_Name, "READ");
    if (input.IsZombie() || input.TestBit(TFile::kRecovered))
    {
        cerr << "无法读取合并后的 ROOT 文件 " << InputFile_Name << endl;
        return 1;
    }

    TString flavorName[4] = {"all", "q", "g", "other"};
    for (int f : {all, q, g, other})
    {
        TString folder = flavorName[f] + "/";
        TH1D *count = input.Get<TH1D>(folder + "jet_count");
        TH1D *sumW = input.Get<TH1D>(folder + "jet_sumw");
        TH3D *reE = input.Get<TH3D>(folder + "Re_sumE1C");
        TH3D *imE = input.Get<TH3D>(folder + "Im_sumE1C");
        TH3D *reP = input.Get<TH3D>(folder + "Re_sumP1C");
        TH3D *imP = input.Get<TH3D>(folder + "Im_sumP1C");

        if (!count || !sumW || !SameAxis(count->GetXaxis(), NPt, PtFirst, PtWidth)
            || !SameAxis(sumW->GetXaxis(), NPt, PtFirst, PtWidth))
        {
            cerr << "喷注统计缺失或 pT 分箱不一致 " << InputFile_Name << " " << folder << endl;
            return 1;
        }
        for (TH3D *hist : {reE, imE, reP, imP})
        {
            if (!hist || !SameAxis(hist->GetXaxis(), NRe, 0., Step)
                      || !SameAxis(hist->GetYaxis(), NIm, 0., Step)
                      || !SameAxis(hist->GetZaxis(), NPt, PtFirst, PtWidth))
            {
                cerr << "加权和缺失或网格不一致 " << InputFile_Name << " " << folder << endl;
                return 1;
            }
        }

        for (int b = 0; b < NPt; b++)
        {
            // hadd 已经完成逐箱求和。直接读出总喷注数和总权重，E1C 和 P1C 共用。
            jetCount[f][b] = Long64_t(count->GetBinContent(b+1));
            sumWeight[f][b] = sumW->GetBinContent(b+1);

            for (int i = 0; i < NRe; i++)
            {
                for (int j = 0; j < NIm; j++)
                {
                    // 把对应格子的实部和虚部合成一个复数，得到所有任务的加权和。
                    double reE1C = reE->GetBinContent(i+1, j+1, b+1);
                    double imE1C = imE->GetBinContent(i+1, j+1, b+1);
                    double reP1C = reP->GetBinContent(i+1, j+1, b+1);
                    double imP1C = imP->GetBinContent(i+1, j+1, b+1);
                    sumE1C[f][b][i][j] = complex<double>(reE1C, imE1C);
                    sumP1C[f][b][i][j] = complex<double>(reP1C, imP1C);
                }
            }
        }
    }
    input.Close();

    // 第九步，所有喷注都已累加完毕。分别计算每个类别、每个 pT 箱的加权平均值 F。
    // 同一箱中，所有 nu 共用这个箱的权重和 sumWeight[f][b]。
    for (int f : {all, q, g, other})
    {
        for (int b = 0; b < NPt; b++)
        {
            for (int i = 0; i < NRe; i++)
            {
                for (int j = 0; j < NIm; j++)
                {
                    // 权重和为零时无法求平均，标为 NaN，第十步拟合时跳过这个箱。
                    if (sumWeight[f][b] == 0.)
                    {
                        F_E1C[f][b][i][j] = complex<double>(NAN, NAN);
                        F_P1C[f][b][i][j] = complex<double>(NAN, NAN);
                        continue;
                    }

                    // F = sum(w*M) / sum(w)。先对复数做加权平均，拟合时再求模和相位。
                    F_E1C[f][b][i][j] = sumE1C[f][b][i][j] / sumWeight[f][b];
                    F_P1C[f][b][i][j] = sumP1C[f][b][i][j] / sumWeight[f][b];
                }
            }
        }
    }

    // 第十步，固定喷注类别和 nu，用 16 个 pT 箱的 F 拟合复数斜率 c。
    // F = C * Q^c，取对数后 x = ln Q，y = ln|F| + i*phi。
    // ln|F| 随 x 的斜率是 c 的实部，展开后的相位 phi 随 x 的斜率是 c 的虚部。
    gROOT->SetBatch(true);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gSystem->mkdir(gSystem->DirName(pdf), true);
    for (int j = 0; j < NIm; ++j)
    for (int i = 0; i < NRe; ++i)
    for (int f : {all, q, g, other})
    {
        results[i][j][f][0] = FitSlope(F_E1C[f], i, j);
        results[i][j][f][1] = FitSlope(F_P1C[f], i, j);
    }
    if (drawFits)
    {
        int oldLevel = gErrorIgnoreLevel;
        gErrorIgnoreLevel = kWarning;
        bool ok = DrawFitBooks(stem, level, files);
        gErrorIgnoreLevel = oldLevel;
        if (!ok) return 1;
    }

    // 第十一步，把喷注统计、第九步的 F 和第十步的拟合结果写入 ROOT。
    gSystem->mkdir(gSystem->DirName(path), true);
    TFile output(path, "RECREATE");
    if (output.IsZombie()) return 1;

    for (TString observable : {"E1C", "P1C"})
    {
        TDirectory *dir = output.mkdir(observable);
        for (int f : {all, q, g, other})
        {
            TDirectory *flavorDir = dir->mkdir(flavorName[f]);
            flavorDir->cd();

            // ROOT 用边界定义直方图。两端各延伸半格，使 0、0.05、... 正好位于格子中心。
            double h = Step / 2.;
            TString axes = ";Re(#nu);Im(#nu)";
            TH2D re("Re_trajectory", "Re(1 - #Delta_{L})" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D im("Im_trajectory", "Im(1 - #Delta_{L})" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D jump("max_phase_jump", "Max phase jump [rad]" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D bins("fit_n", "Valid bins" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D r2Abs("fit_r2_logabs", "R^{2} of ln|F|" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D r2Phase("fit_r2_phase", "R^{2} of phase" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D rmsAbs("fit_rmse_logabs", "RMSE of ln|F|" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D rmsPhase("fit_rmse_phase", "RMSE of phase [rad]" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            // 规则随掩码保存，重画 PDF 时显示生成该文件时实际用的阈值。
            TString rule = Form("n #geq %d    /    R^{2} #geq %g or RMSE #leq %g",
                                minFitBins, minR2, maxRMSE);
            TString strictRule = Form("n = %d   /   R^{2} #geq %g or RMSE #leq %g   /   Max shift: %d-bin windows #leq %g%%, drop one #leq %g%%",
                                      NPt, minR2, maxRMSE, windowBins, 100 * maxWindowShift, 100 * maxOmitShift);
            TH2D keepRe("fit_keep_re", rule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D keepIm("fit_keep_im", rule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D strictRe("fit_keep_strict_re", strictRule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D strictIm("fit_keep_strict_im", strictRule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            // 为旧分析脚本保留交集表。分量图全都读取上面的独立表。
            TH2D keep("fit_keep", "Both components   /   " + rule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D strictKeep("fit_keep_strict", "Both components   /   " + strictRule + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            double low = PtFirst - PtWidth / 2., high = low + NPt * PtWidth;
            TH1D count("jet_count", ";p_{T,jet} [GeV];Jets", NPt, low, high);
            TH1D sumW("jet_sumw", ";p_{T,jet} [GeV];Sum of weights", NPt, low, high);
            // Re_F、Im_F 保存取对数之前的 F。固定前两轴，沿第三轴就能读出用于拟合的 16 个复数。
            // 例如 nu = 1.40 + 1.75i 在 C++ 中是 [28][35]。ROOT 的普通箱从 1 开始编号，
            // 所以读取 Re_F 和 Im_F 的 GetBinContent(29, 36, 2) 就得到 300 GeV 箱的实部和虚部。
            TH3D fRe("Re_F", "Re(F)" + axes + ";p_{T,jet} [GeV]", NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);
            TH3D fIm("Im_F", "Im(F)" + axes + ";p_{T,jet} [GeV]", NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);

            // 一维图按 pT 分箱，保存喷注数和权重和。
            for (int b = 0; b < NPt; b++)
            {
                count.SetBinContent(b+1, jetCount[f][b]);
                sumW.SetBinContent(b+1, sumWeight[f][b]);
            }

            for (int i = 0; i < NRe; i++)
            {
                for (int j = 0; j < NIm; j++)
                {
                    // 三维图保存拟合前的 F。每个 nu 对应 16 个 pT 箱。
                    for (int b = 0; b < NPt; b++)
                    {
                        complex<double> F;
                        if (observable == "E1C")
                            F = F_E1C[f][b][i][j];
                        else
                            F = F_P1C[f][b][i][j];

                        fRe.SetBinContent(i+1, j+1, b+1, F.real());
                        fIm.SetBinContent(i+1, j+1, b+1, F.imag());
                    }

                    const auto &fit = results[i][j][f][observable == "E1C" ? 0 : 1];
                    // 1 - Delta_L = nu + c。完整轨迹不受 fit_keep 影响。
                    re.SetBinContent(i+1, j+1, i * Step + fit.line[0].slope);
                    im.SetBinContent(i+1, j+1, j * Step + fit.line[1].slope);
                    jump.SetBinContent(i+1, j+1, fit.maxJump);
                    bins.SetBinContent(i+1, j+1, fit.n);
                    r2Abs.SetBinContent(i+1, j+1, fit.line[0].r2);
                    r2Phase.SetBinContent(i+1, j+1, fit.line[1].r2);
                    rmsAbs.SetBinContent(i+1, j+1, fit.line[0].rmse);
                    rmsPhase.SetBinContent(i+1, j+1, fit.line[1].rmse);
                    keepRe.SetBinContent(i+1, j+1, fit.Pass(0));
                    keepIm.SetBinContent(i+1, j+1, fit.Pass(1));
                    strictRe.SetBinContent(i+1, j+1, fit.Pass(0, true));
                    strictIm.SetBinContent(i+1, j+1, fit.Pass(1, true));
                    keep.SetBinContent(i+1, j+1, fit.BothPass());
                    strictKeep.SetBinContent(i+1, j+1, fit.BothPass(true));
                }
            }

            count.Write();
            sumW.Write();
            fRe.Write();
            fIm.Write();
            re.Write();
            im.Write();
            for (auto *hist : {&jump, &bins, &r2Abs, &r2Phase, &rmsAbs, &rmsPhase,
                               &keepRe, &keepIm, &strictRe, &strictIm, &keep, &strictKeep})
                hist->Write();
            WriteStability(f, observable == "E1C" ? 0 : 1, axes);
            cout << observable << "/" << flavorName[f] << "  总点数 " << NRe * NIm
                 << "  普通保留 Re " << keepRe.Integral() << " Im " << keepIm.Integral()
                 << "  严格保留 Re " << strictRe.Integral() << " Im " << strictIm.Integral() << endl;
        }
    }
    output.Close();
    if (output.TestBit(TFile::kWriteError))
    {
        cerr << "最终 ROOT 文件写入失败 " << path << endl;
        return 1;
    }
    cout << "已写入 " << path << endl;

    return DrawComplexPlots(path, pdf, level, true);
}

TString ShiftLabel(double shift)
{
    if (isnan(shift)) return "n/a";
    if (isinf(shift)) return "inf";
    return shift < 10. ? Form("%.2f%%", 100 * shift) : Form("%.1e%%", 100 * shift);
}

// 一页对应一个 nu。三行从上到下为 all、q、g。每个小图里蓝色是 E1C，橙色是 P1C。
void DrawFitPage(TCanvas &canvas, const TString &pdf, const TString &level,
                 int i, int j, int page, int pages, bool fixReal, CutCounts rejected, CutCounts strictRejected)
{
    canvas.Clear();
    canvas.cd();
    const int blue = TColor::GetColor("#1265A3");
    const int orange = TColor::GetColor("#D7521D");
    const int ink = TColor::GetColor("#162F4D");
    const int red = TColor::GetColor("#B21735");
    const int amber = TColor::GetColor("#946000");
    const int color[2] = {blue, orange};
    TString flavor[3] = {"all", "q", "g"};
    TGraph pointsBySide[2][3][2];
    const auto &fits = results[i][j];

    TLatex text;
    text.SetTextFont(42);
    text.SetTextAlign(12);
    text.SetTextColor(ink);
    text.SetTextSize(0.032);
    text.DrawLatexNDC(0.025, 0.958, "#bf{" + level + " jet fits}");
    text.DrawLatexNDC(0.184, 0.958, Form("#nu = %.2f + %.2fi", i * Step, j * Step));
    text.SetTextSize(0.020);
    text.DrawLatexNDC(0.375, 0.958, fixReal ? "Fixed Re(#nu)" : "Fixed Im(#nu)");
    text.SetTextSize(0.016);
    text.DrawLatexNDC(0.486, 0.933, Form("Max shift   Win%d #leq %g%%    Drop1 #leq %g%%",
                                       windowBins, 100 * maxWindowShift, 100 * maxOmitShift));
    text.SetTextAlign(32);
    if (strictRejected.Any())
    {
        text.SetTextSize(0.020);
        text.SetTextColor(red);
        if (rejected.Any()) text.DrawLatexNDC(0.880, 0.975, Form("#bf{CUT   Re %d/6   Im %d/6}", rejected.re, rejected.im));
        text.SetTextColor(amber);
        text.DrawLatexNDC(0.880, 0.941, Form("#bf{STRICT   Re %d/6   Im %d/6}", strictRejected.re, strictRejected.im));
    }
    text.SetTextColor(ink);
    text.SetTextSize(0.022);
    text.DrawLatexNDC(0.976, 0.958, Form("%d  /  %d", page, pages));
    text.SetTextAlign(12);

    // 左列拟合 ln|F|，右列拟合已经展开的相位。两列的横坐标都是 ln(pT / GeV)。
    for (int f : {all, q, g})
    for (int side = 0; side < 2; side++)
    {
        canvas.cd();
        double left = 0.012 + side * 0.49;
        double top = 0.918 - f * 0.302;
        TPad *pad = new TPad(Form("fit_%d_%d", f, side), "", left, top - 0.297, left + 0.486, top);
        pad->Draw();
        pad->cd();
        pad->SetMargin(0.145, 0.036, 0.205, 0.261);
        pad->SetTicks(1, 1);
        pad->SetGrid();

        TGraph *points = pointsBySide[side][f];
        double c[2], a[2];
        double ymin = INFINITY, ymax = -INFINITY;
        TString info[2], quality[2];

        for (int k = 0; k < 2; k++)
        {
            const auto &fit = fits[f][k];
            const auto &line = fit.line[side];
            TGraph &p = points[k];
            for (int b = 0; b < fit.n; ++b) p.AddPoint(fit.x[b], fit.y[side][b]);
            p.SetLineColor(color[k]);
            p.SetLineStyle(k + 1);
            p.SetLineWidth(2);
            p.SetMarkerColor(color[k]);
            p.SetMarkerStyle(k == 0 ? 24 : 20);
            p.SetMarkerSize(k == 0 ? 1.40 : 0.80);

            c[k] = line.slope;
            a[k] = line.intercept;
            for (int b = 0; b < fit.n; ++b)
            {
                const double y = p.GetPointY(b);
                const double pred = a[k] + c[k] * p.GetPointX(b);
                ymin = min(ymin, min(y, pred));
                ymax = max(ymax, max(y, pred));
            }

            info[k] = k == 0 ? "#bf{E1C}   " : "#bf{P1C}   ";
            if (isfinite(c[k]))
            {
                double shown = abs(c[k]) < 0.000005 ? 0. : c[k];
                info[k] += Form("%s(c) = %.5f", side == 0 ? "Re" : "Im", shown);
                quality[k] = isfinite(line.r2) ? Form("R^{2} = %.4f", line.r2) : "R^{2} = n/a";
                quality[k] += Form("    RMSE = %.4f", line.rmse);
            }
            else quality[k] = "No fit";
            if (fit.n < NPt) quality[k] += Form("   n = %d", fit.n);
        }

        // 两种测量共用纵坐标。特别是 Im(nu) = 0 时，右列通常是一条零线。
        if (ymin > ymax) { ymin = -1.; ymax = 1.; }
        double margin = max(0.14 * (ymax - ymin), 0.001);
        TH1 *frame = pad->DrawFrame(log(PtFirst) - 0.05, ymin - margin,
                                    log(PtFirst + (NPt - 1) * PtWidth) + 0.05, ymax + margin);
        frame->GetXaxis()->SetTitle("ln(p_{T,jet} / GeV)");
        frame->GetYaxis()->SetTitle(side == 0 ? "ln |F|" : "Unwrapped #phi [rad]");
        for (TAxis *axis : {frame->GetXaxis(), frame->GetYaxis()})
        {
            axis->CenterTitle();
            axis->SetNdivisions(505);
            axis->SetTitleSize(0.064);
            axis->SetLabelSize(0.055);
            axis->SetTitleColor(ink);
            axis->SetLabelColor(ink);
        }
        frame->GetXaxis()->SetTitleOffset(1.12);
        frame->GetYaxis()->SetTitleOffset(1.05);

        // DrawFrame 会清空小图，标题和拟合数值要放在它之后画。
        text.SetTextSize(0.076);
        text.SetTextColor(ink);
        text.DrawLatexNDC(0.035, 0.905, "#bf{" + flavor[f] + "}");
        for (int k = 0; k < 2; k++)
        {
            const double x = 0.135 + 0.43 * k;
            text.SetTextSize(0.060);
            text.SetTextColor(color[k]);
            text.DrawLatexNDC(x, 0.945, info[k]);
            if (!fits[f][k].Pass(side, true))
            {
                const bool strictOnly = fits[f][k].Pass(side);
                text.SetTextColor(strictOnly ? amber : red);
                text.DrawLatexNDC(x + 0.300, 0.945, strictOnly ? "#bf{S-CUT}" : "#bf{CUT}");
            }
            text.SetTextSize(0.050);
            text.SetTextColor(ink);
            text.DrawLatexNDC(x, 0.868, quality[k]);
            const auto &line = fits[f][k].line[side];
            text.SetTextColor(line.windowShift <= maxWindowShift ? ink : amber);
            text.DrawLatexNDC(x, 0.795, Form("Win%d  %s", windowBins, ShiftLabel(line.windowShift).Data()));
            text.SetTextColor(line.omitShift <= maxOmitShift ? ink : amber);
            text.DrawLatexNDC(x + 0.187, 0.795, "Drop1  " + ShiftLabel(line.omitShift));
        }

        // 只在第一个和最后一个有效点之间画拟合线，散点之间不连线。
        for (int k = 0; k < 2; k++)
        {
            if (!isfinite(c[k])) continue;
            double x1 = points[k].GetPointX(0);
            double x2 = points[k].GetPointX(points[k].GetN() - 1);
            TLine line;
            line.SetLineColor(color[k]);
            line.SetLineStyle(k + 1);
            line.SetLineWidth(2);
            line.DrawLine(x1, a[k] + c[k] * x1, x2, a[k] + c[k] * x2);
        }
        for (int k = 0; k < 2; k++)
            if (points[k].GetN() > 0) points[k].Draw("P SAME");
    }

    canvas.cd();
    TLegend legend(0.472, 0.950, 0.697, 0.992);
    legend.SetNColumns(2);
    legend.SetBorderSize(0);
    legend.SetTextSize(0.021);
    legend.AddEntry(&pointsBySide[0][all][0], "E1C   energy", "lp");
    legend.AddEntry(&pointsBySide[0][all][1], "P1C   p_{T}", "lp");
    legend.Draw();
    TString title = "Title:";
    if (rejected.Any()) title += Form("[CUT Re %d/6 Im %d/6] ", rejected.re, rejected.im);
    if (strictRejected.Any()) title += Form("[STRICT Re %d/6 Im %d/6] ", strictRejected.re, strictRejected.im);
    title += Form("p.%d  nu = %.2f + %.2fi", page, i * Step, j * Step);
    // 最后一页随图关闭 PDF，保留这一页的 nu 书签。
    canvas.Print(page == pages ? pdf + ")" : pdf, title);
}
}
