// Condor 结束后，先核对分块清单，再用 hadd 合并同一样本的加权和。每个 Chunk 只计一次。
// 例如两个任务分别处理 Chunk0–2 和 Chunk3–5，可在 e1c 根目录执行以下命令。
// source /usr/local/root/6.26.14/bin/thisroot.sh
// hadd rootfile/merged.root rootfile/parts/Reco_Complex_0_2.root rootfile/parts/Reco_Complex_3_5.root
// g++ -O2 src/CMS_Complex/Merge_E1C_Reco.cpp -o src/CMS_Complex/Merge_E1C_Reco $(root-config --cflags --libs)
// ./src/CMS_Complex/Merge_E1C_Reco rootfile/merged.root
//
// 默认输出 rootfile/Reco_Complex.root 和 pdf/Reco_Complex.pdf。也可以指定输出路径，例如
// ./src/CMS_Complex/Merge_E1C_Reco rootfile/merged.root rootfile/Reco_Complex_0_5.root pdf/Reco_Complex.pdf
// 若指定 pdf/Reco_Complex_673.pdf，拟合图就按虚部范围分开存入 pdf/Reco_Complex_673_Fits/。
// 每个 nu 一页。先按 Im(nu) 选文件，再按 PDF 书签查找 nu。每份文件从第 1 页开始。
// 完整曲面 *_3D.pdf 和带 U 形缺口的 *_3D_masked.pdf 各 6 页，按 all、q、g 依次画 E1C 和 P1C。
// 重跑会覆盖同名的最终 ROOT 和 PDF。输入的合并文件会保留。
//
// main() 从一个 ROOT 文件读取加权和，依次求平均、拟合、写 ROOT、画分布图。
// 拟合过程中每算完一个 nu 就画一页。三维图见 Draw_Complex_3D.h，其余画图函数在文件末尾。

#include "Draw_Complex_3D.h"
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
#include <TMultiGraph.h>
#include <TPad.h>
#include <TROOT.h>
#include <TString.h>
#include <TStyle.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <complex>
#include <iostream>
#include <vector>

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
const int imPerPdf = 9;               // 每份拟合图放几个虚部值。默认 9 × 61 = 549 页
static_assert(imPerPdf > 0, "每份 PDF 至少包含一个虚部值");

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

// 拟合后，每个类别、每个 nu 只得到一个结果，所以下标中不再有 pT 箱 b。
// trajectory 存 nu + 斜率，maxJump 存相邻有效 pT 箱之间最大的相位变化（弧度）。
complex<double> trajectory_E1C[4][NRe][NIm] = {};
complex<double> trajectory_P1C[4][NRe][NIm] = {};
double maxJump_E1C[4][NRe][NIm] = {};
double maxJump_P1C[4][NRe][NIm] = {};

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
const double phaseLimit = TMath::Pi() / 2.;  // 用于切片空心圆和带缺口的三维图，不改变拟合

void DrawMap(TH2D *h);
void DrawLines(TH2D *h, TH2D *jump, bool fixReal, TLegend *legend);
void DrawFitPage(TCanvas &canvas, TString pdf, int i, int j,
                 TGraph logAbs[][2], TGraph angle[][2], complex<double> slopes[][2]);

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

int main(int argc, char *argv[])
{
    if (argc < 2 || argc > 4)
    {
        cerr << "用法  Merge_E1C_Reco 合并后的.root [输出.root] [输出.pdf]" << endl;
        return 1;
    }
    TString InputFile_Name = argv[1];
    TString path = "rootfile/Reco_Complex.root";
    TString pdf = "pdf/Reco_Complex.pdf";
    if (argc >= 3) path = argv[2];
    if (argc == 4) pdf = argv[3];

    TString stem = pdf;
    if (stem.EndsWith(".pdf", TString::kIgnoreCase)) stem.Remove(stem.Length() - 4);
    const TString surfacePdf = stem + "_3D.pdf", maskedPdf = stem + "_3D_masked.pdf";
    const vector<TString> files = {InputFile_Name, path, pdf, surfacePdf, maskedPdf};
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
    TCanvas fits("fits", "", 1440, 1060);
    int oldLevel = gErrorIgnoreLevel;
    vector<TString> fitFiles;
    if (drawFits)
    {
        const TString fitDir = stem + "_Fits";
        gSystem->mkdir(fitDir, true);

        // 第一份放 j = 0 到 8，即 Im(nu) = 0.00 到 0.40。第二份从 0.45 开始。
        for (int first = 0; first < NIm; first += imPerPdf)
        {
            int last = min(first + imPerPdf, NIm) - 1;
            int part = first / imPerPdf + 1;
            TString name = fitDir + Form("/%02d_ImNu_%.2f-%.2f.pdf", part, first * Step, last * Step);
            if (any_of(files.begin(), files.end(), [&](const TString &file) { return SameFile(file, name); }))
            {
                cerr << "拟合图与其他文件同名 " << name << endl;
                return 1;
            }
            fitFiles.push_back(name);
        }
        gErrorIgnoreLevel = kWarning;  // 不在终端逐页打印 ROOT 的提示，保留警告和错误
        gStyle->SetGridColor(TColor::GetColor("#DDE5ED"));
    }

    // 外面两层循环决定这一页的 nu。前 61 页都是 Im(nu) = 0。
    for (int j = 0; j < NIm; j++)
    {
        for (int i = 0; i < NRe; i++)
        {
            complex<double> nu(i * Step, j * Step);

            // 只暂存这一页。第一个下标是喷注类别，第二个下标 0 是 E1C，1 是 P1C。
            TGraph logAbs[4][2], angle[4][2];
            complex<double> slopes[4][2];
            for (int f : {all, q, g, other})
            {
                for (int k = 0; k < 2; k++)
                {
                    // 每换一个 nu，就从头累加这一次直线拟合需要的四个和。
                    double sumX = 0., sumXX = 0.;
                    complex<double> sumY = 0., sumXY = 0.;
                    int n = 0;                 // 参与拟合的有效 pT 箱数
                    double previous = 0.;      // 上一个有效箱展开后的相位
                    double maxJump = 0.;

                    for (int b = 0; b < NPt; b++)
                    {
                        // 依次取 Q = 250, 300, ..., 1000 GeV 和对应的复数平均值 F。
                        double Q = PtFirst + b * PtWidth;
                        complex<double> F;
                        if (k == 0)
                            F = F_E1C[f][b][i][j];
                        else
                            F = F_P1C[f][b][i][j];

                        // 空箱的 F 为 NaN。F 为零时无法取对数，也跳过。
                        if (!isfinite(abs(F)) || abs(F) == 0.)
                            continue;

                        // arg 只返回 [-pi, pi] 内的相位。第一个有效箱用原始相位。
                        // 后续取最短的带符号角差，例如从 179 度到 -179 度，展开后是 181 度。
                        // 这里假设相邻有效箱的真实相位差小于 pi，仅凭两个点无法判断是否多转了一圈。
                        double phase = arg(F);
                        if (n > 0)
                        {
                            double jump = remainder(phase - previous, 2. * TMath::Pi());
                            phase = previous + jump;
                            // 最大角差供画图时使用，角差大的点仍然参与拟合。
                            maxJump = max(maxJump, abs(jump));
                        }
                        previous = phase;

                        // 第九步已经用过喷注权重。这里每个有效 pT 箱的拟合权重相同。
                        double x = log(Q);
                        complex<double> y(log(abs(F)), phase);
                        // 散点和下面拟合使用完全相同的 x 和 y。空箱已经在上面跳过。
                        if (drawFits && f != other)
                        {
                            logAbs[f][k].AddPoint(x, y.real());
                            angle[f][k].AddPoint(x, y.imag());
                        }
                        sumX += x;
                        sumXX += x * x;
                        sumY += y;
                        sumXY += x * y;
                        n++;
                    }

                    // 带截距的最小二乘直线拟合。少于两个有效箱时斜率保持为 NaN。
                    complex<double> slope(NAN, NAN);
                    if (n >= 2)
                        slope = (double(n) * sumXY - sumX * sumY) / (n * sumXX - sumX * sumX);
                    slopes[f][k] = slope;  // 直线的斜率是 c，下面的轨迹才加上 nu

                    // 最终画的是 1 - Delta_L = nu + c。
                    if (k == 0)
                    {
                        trajectory_E1C[f][i][j] = nu + slope;
                        maxJump_E1C[f][i][j] = maxJump;
                    }
                    else
                    {
                        trajectory_P1C[f][i][j] = nu + slope;
                        maxJump_P1C[f][i][j] = maxJump;
                    }
                }
            }
            if (drawFits) DrawFitPage(fits, fitFiles[j / imPerPdf], i, j, logAbs, angle, slopes);
        }
    }
    if (drawFits)
    {
        gErrorIgnoreLevel = oldLevel;
        for (TString name : fitFiles)
        {
            if (gSystem->AccessPathName(name, kReadPermission))
            {
                cerr << "无法写入拟合图 " << name << endl;
                return 1;
            }
        }
        cout << "拟合图已写入 " << fitFiles.size() << " 份 PDF，共 " << NRe * NIm << " 页" << endl;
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
            // 三张二维表使用同一套输入坐标。前两张存最终结果的实部和虚部，第三张存相位检查值。
            TH2D re("Re_trajectory", "Re(1 - #Delta_{L})" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D im("Im_trajectory", "Im(1 - #Delta_{L})" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
            TH2D jump("max_phase_jump", "Max phase jump [rad]" + axes, NRe, -h, 3+h, NIm, -h, 4+h);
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

                    // 二维图保存拟合后的结果。每个 nu 对应一个复数和一个最大相位差。
                    if (observable == "E1C")
                    {
                        re.SetBinContent(i+1, j+1, trajectory_E1C[f][i][j].real());
                        im.SetBinContent(i+1, j+1, trajectory_E1C[f][i][j].imag());
                        jump.SetBinContent(i+1, j+1, maxJump_E1C[f][i][j]);
                    }
                    else
                    {
                        re.SetBinContent(i+1, j+1, trajectory_P1C[f][i][j].real());
                        im.SetBinContent(i+1, j+1, trajectory_P1C[f][i][j].imag());
                        jump.SetBinContent(i+1, j+1, maxJump_P1C[f][i][j]);
                    }
                }
            }

            count.Write();
            sumW.Write();
            fRe.Write();
            fIm.Write();
            re.Write();
            im.Write();
            jump.Write();
        }
    }
    output.Close();
    if (output.TestBit(TFile::kWriteError))
    {
        cerr << "最终 ROOT 文件写入失败 " << path << endl;
        return 1;
    }
    cout << "已写入 " << path << endl;

    // 第十二步，重新打开刚写好的 ROOT 文件，用三张二维图画出分布和切片。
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
        // 同一目录的三张表一一对应。例如 P1C/all 下的同一格都对应同一个 nu。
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
        if (re->GetMaximum() < re->GetMinimum()) continue;
        surfaces.push_back({observable, flavor, re, im, jump});

        // 每组按顺序输出 3 页。page = 0 画二维图，1 固定实部，2 固定虚部。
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
            text.DrawLatexNDC(0.5, 0.956, "Reco   /   " + observable + "   /   " + flavor + " jets     #font[62]{" + pages[page] + "}");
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
    cout << "已写入 " << pdf << endl;

    // 第十三步，沿用二维图的轨迹和页序。输入文件保持打开，直到所有曲面绘制完成。
    if (surfaces.empty()) return 0;
    for (bool masked : {false, true})
    {
        const TString &target = masked ? maskedPdf : surfacePdf;
        if (!DrawSurfacePdf(canvas, target, "Reco", surfaces, masked, phaseLimit))
        {
            cerr << "无法写入三维图 " << target << endl;
            return 1;
        }
        cout << "三维图已写入 " << target << "，共 " << surfaces.size() << " 页" << endl;
    }
    return 0;
}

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

// 一页对应一个 nu。三行从上到下为 all、q、g。每个小图里蓝色是 E1C，橙色是 P1C。
void DrawFitPage(TCanvas &canvas, TString pdf, int i, int j,
                 TGraph logAbs[][2], TGraph angle[][2], complex<double> slopes[][2])
{
    canvas.Clear();
    canvas.cd();
    const int blue = TColor::GetColor("#1265A3");
    const int orange = TColor::GetColor("#D7521D");
    const int ink = TColor::GetColor("#162F4D");
    const int color[2] = {blue, orange};
    TString flavor[3] = {"all", "q", "g"};
    // first 是本文件起始的虚部编号。最后一份可能不足 imPerPdf 个虚部值。
    int first = (j / imPerPdf) * imPerPdf;
    int page = (j - first) * NRe + i + 1;
    int pages = min(imPerPdf, NIm - first) * NRe;
    if (page == 1)
    {
        cout << "正在绘制 " << pdf << "，共 " << pages << " 页" << endl;
        canvas.Print(pdf + "[");
    }

    TLatex text;
    text.SetTextFont(42);
    text.SetTextAlign(12);
    text.SetTextColor(ink);
    text.SetTextSize(0.032);
    text.DrawLatexNDC(0.035, 0.958, "#bf{Reco jet fits}");
    text.DrawLatexNDC(0.224, 0.958, Form("#nu = %.2f + %.2fi", i * Step, j * Step));
    text.SetTextSize(0.020);
    text.DrawLatexNDC(0.865, 0.958, Form("%d  /  %d", page, pages));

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
        pad->SetMargin(0.145, 0.036, 0.205, 0.155);
        pad->SetTicks(1, 1);
        pad->SetGrid();

        TGraph *points = (side == 0) ? logAbs[f] : angle[f];
        double c[2], a[2];
        double ymin = INFINITY, ymax = -INFINITY;
        TString info[2];

        for (int k = 0; k < 2; k++)
        {
            TGraph &p = points[k];
            p.SetLineColor(color[k]);
            p.SetLineStyle(k + 1);
            p.SetLineWidth(2);
            p.SetMarkerColor(color[k]);
            p.SetMarkerStyle(k == 0 ? 24 : 20);
            p.SetMarkerSize(k == 0 ? 1.40 : 0.80);

            // 直接沿用第十步的斜率。带截距的拟合直线经过 (x平均值, y平均值)。
            c[k] = (side == 0) ? slopes[f][k].real() : slopes[f][k].imag();
            double meanY = p.GetMean(2);
            a[k] = meanY - c[k] * p.GetMean(1);
            double residual = 0., total = 0.;
            for (int b = 0; b < p.GetN(); b++)
            {
                double y = p.GetPointY(b);
                ymin = min(ymin, y);
                ymax = max(ymax, y);
                if (!isfinite(c[k])) continue;
                double line = a[k] + c[k] * p.GetPointX(b);
                ymin = min(ymin, line);
                ymax = max(ymax, line);
                residual += pow(y - line, 2);
                total += pow(y - meanY, 2);
            }

            // R² 描述散点与拟合线的接近程度。纵坐标为常数时不显示 R²。
            info[k] = Form("n = %d, no fit", p.GetN());
            if (isfinite(c[k]))
            {
                // 图上保留 5 位小数。避免把接近零的负数显示成 -0.00000。
                double shown = abs(c[k]) < 0.000005 ? 0. : c[k];
                info[k] = Form("%s(c) = %.5f", side == 0 ? "Re" : "Im", shown);
                if (total > 1.e-20) info[k] += Form("   R^{2} = %.4f", 1. - residual / total);
                if (p.GetN() < NPt) info[k] += Form("   n = %d", p.GetN());
            }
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
        text.DrawLatexNDC(0.035, 0.93, "#bf{" + flavor[f] + "}");
        text.SetTextSize(0.060);
        for (int k = 0; k < 2; k++)
        {
            text.SetTextColor(color[k]);
            text.DrawLatexNDC(0.135 + 0.43 * k, 0.93, info[k]);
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
    TLegend legend(0.495, 0.928, 0.835, 0.986);
    legend.SetNColumns(2);
    legend.SetBorderSize(0);
    legend.SetTextSize(0.021);
    legend.AddEntry(&logAbs[all][0], "E1C   energy", "lp");
    legend.AddEntry(&logAbs[all][1], "P1C   p_{T}", "lp");
    legend.Draw();
    TString title = Form("Title:nu = %.2f + %.2fi", i * Step, j * Step);
    // 最后一页随图关闭 PDF，保留这一页的 nu 书签。
    canvas.Print(page == pages ? pdf + ")" : pdf, title);
}
