#pragma once
// Gen 与 Reco 共用绘图代码，各自的 cpp 指定 ROOT 文件和输出前缀。
#include <TNamed.h>
#include <TBase64.h>
#include <TCanvas.h>
#include <TColor.h>
#include <TError.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLine.h>
#include <TMarker.h>
#include <TROOT.h>
#include <TStyle.h>
#include <TSystem.h>
#include <zlib.h>
#include <algorithm>
#include <cmath>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>

namespace
{
using namespace std;

const TString Observable[] = {"E1C", "P1C"};
const TString Flavor[] = {"all", "q", "g"};
int Ink, Gray, Blue, Orange, Band, Color[3];

// ---------- 1. 直接读取论文 notebook 保存的坐标，不从 PDF 图片取点 ----------
struct Reference
{
    TGraph quark, gluon, cms;
    vector<TGraph> theory;
};

string ReadFile(const string &path)
{
    ifstream file(path);
    if (!file) throw runtime_error("无法打开 " + path + "，请在 e1c 根目录运行");
    ostringstream content;
    content << file.rdbuf();
    return content.str();
}

// Mathematica 的 CompressedData 中，!boRe 后依次是维数、行数、列数和 double 坐标。
TGraph ReadPoints(const string &cell, size_t pos)
{
    size_t start = cell.find("1:", pos);
    if (start == string::npos) throw runtime_error("找不到 notebook 中的坐标");
    string data = cell.substr(start + 2, cell.find('"', start) - start - 2);
    data.erase(remove_if(data.begin(), data.end(), [](unsigned char c) { return isspace(c); }), data.end());
    TString bytes = TBase64::Decode(data.c_str());
    Bytef buffer[65536];
    uLongf length = sizeof(buffer);
    uint32_t shape[3];
    if (uncompress(buffer, &length, (const Bytef *)bytes.Data(), bytes.Length()) != Z_OK ||
        length < 17 || memcmp(buffer, "!boRe", 5) != 0)
        throw runtime_error("无法解压 notebook 中的实数矩阵");
    memcpy(shape, buffer + 5, sizeof(shape));
    if (shape[0] != 2 || shape[2] != 2 || length != 17 + 16UL * shape[1])
        throw runtime_error("需要两列坐标");
    TGraph graph;
    for (unsigned i = 0; i < shape[1]; ++i)
    {
        double xy[2];
        memcpy(xy, buffer + 17 + 16 * i, sizeof(xy));
        graph.AddPoint(xy[0], xy[1]);
    }
    return graph;
}

Reference ReadReference()
{
    Reference ref;
    const string nb = ReadFile("one-point-measurement/Pythia_e+e-/read_data_all.nb");
    size_t section = nb.find("Cell[\"Comparison Near Intersection\", \"Section\"");
    size_t begin = nb.find("GraphicsBox[", section);
    if (begin == string::npos) throw runtime_error("找不到图 22 的输出单元");
    const string cell = nb.substr(begin, nb.find("\nCell[", begin) - begin);
    const string point = "PointBox[CompressedData[";
    size_t q = cell.find(point), g = cell.find(point, q + 1);
    if (q == string::npos || g == string::npos ||
        nb.find("temp$quark$data$list2", section) >= nb.find("temp$gluon$data$list2", section))
        throw runtime_error("请检查图 22 的 q、g 数据顺序");
    ref.quark = ReadPoints(cell, q);
    ref.gluon = ReadPoints(cell, g);

    // 浅蓝色理论带是三组 GraphicsComplex 的多边形，顶点编号从 1 开始。
    const string matrix = "GraphicsComplexBox[CompressedData[", polygon = "PolygonBox[{{";
    for (size_t m = cell.find(matrix); m != string::npos; m = cell.find(matrix, m + 1))
    {
        TGraph vertices = ReadPoints(cell, m);
        size_t end = cell.find(matrix, m + 1);
        for (size_t p = cell.find(polygon, m); p < end; p = cell.find(polygon, p + 1))
        {
            size_t first = p + polygon.size();
            string list = cell.substr(first, cell.find("}}", first) - first);
            replace(list.begin(), list.end(), ',', ' ');
            istringstream indices(list);
            TGraph area;
            int index;
            while (indices >> index)
            {
                if (index < 1 || index > vertices.GetN()) throw runtime_error("理论带顶点越界");
                area.AddPoint(vertices.GetPointX(index - 1), vertices.GetPointY(index - 1));
            }
            ref.theory.push_back(area);
        }
    }
    const string cms = ReadFile("one-point-measurement/CMS_OpenData/read_data.nb");
    ref.cms = ReadPoints(cms, cms.find(point));
    if (ref.quark.GetN() != 35 || ref.gluon.GetN() != 35 || ref.theory.size() != 6 || ref.cms.GetN() != 299)
        throw runtime_error("notebook 的数据结构已变化，请检查参考曲线");
    return ref;
}

// ---------- 2. 两份 PDF 共用的画图设置 ----------
TGraph *GetGraph(TFile &file, const TString &name)
{
    TGraph *graph = file.Get<TGraph>(name);
    if (!graph) throw runtime_error("ROOT 中缺少 " + string(name.Data()));
    return graph;
}

void Label(double x, double y, TString text, double size, int color, int align = 12)
{
    TLatex label;
    label.SetTextFont(42);
    label.SetTextAlign(align);
    label.SetTextSize(size);
    label.SetTextColor(color);
    label.DrawLatexNDC(x, y, text);
}

void Line(double x1, double y1, double x2, double y2, int color, int style = 1, int width = 2)
{
    TLine line;
    line.SetLineColor(color);
    line.SetLineStyle(style);
    line.SetLineWidth(width);
    line.DrawLine(x1, y1, x2, y2);
}

void Key(double x, double y, TString text, int color, int style = 1, int marker = 0)
{
    Line(x, y, x + 0.032, y, color, style, color == Band ? 9 : 2);
    if (marker)
    {
        TMarker point;
        point.SetMarkerColor(kWhite);
        point.SetMarkerStyle(marker == 26 ? 22 : 20);
        point.SetMarkerSize(1.22);
        point.DrawMarker(x + 0.016, y);
        point.SetMarkerColor(color);
        point.SetMarkerStyle(marker);
        point.SetMarkerSize(marker == 20 ? 0.82 : 1.25);
        point.DrawMarker(x + 0.016, y);
    }
    Label(x + 0.04, y, text, 0.020, Ink);
}

// 在画布中开一个小图，坐标范围由调用处指定。
void Panel(TCanvas &canvas, const TString &name, double x, double y, double w, double h,
           double xmin, double xmax, double ymin, double ymax, TString xtitle, TString ytitle)
{
    canvas.cd();
    TPad *pad = new TPad(name, name, x, y, x + w, y + h);
    pad->Draw();
    pad->cd();
    pad->SetMargin(0.064 / w, 0.018 / w, 0.063 / h, 0.014 / h);
    pad->SetTicks(1, 1);
    pad->SetGrid();
    TH1 *frame = pad->DrawFrame(xmin, ymin, xmax, ymax);
    frame->GetXaxis()->SetTitle(xtitle);
    frame->GetYaxis()->SetTitle(ytitle);
    for (TAxis *axis : {frame->GetXaxis(), frame->GetYaxis()})
    {
        axis->SetNdivisions(506);
        axis->SetTitleSize(0.021 / h);
        axis->SetLabelSize(0.018 / h);
        axis->SetTitleColor(Ink);
        axis->SetLabelColor(Ink);
        axis->SetAxisColor(Gray);
        axis->CenterTitle();
    }
    frame->GetXaxis()->SetTitleOffset(1.12);
    frame->GetYaxis()->SetTitleOffset(1.36 * (0.472 / w) * (h / 0.445));
}

// ---------- 3. 每个指数一页，四种喷注各占一个小图 ----------
TString FitInfo(TGraph &points, TF1 *fit)
{
    if (!fit) return "too few points";
    double mean = points.GetMean(2), total = 0., residual = 0.;
    for (int i = 0; i < points.GetN(); ++i)
    {
        double y = points.GetPointY(i);
        total += pow(y - mean, 2);
        residual += pow(y - fit->Eval(points.GetPointX(i)), 2);
    }
    TString text = TString::Format("c = %.5f", fit->GetParameter(1));
    if (total > 0.) text += TString::Format("    R^{2} = %.4f", 1. - residual / total);
    return text;
}

void DrawFits(TFile &file, TCanvas &canvas, const TString &pdf,
              const TString &level, const TString &tag, const TString &source)
{
    const TString name = "E1C/F_" + tag + "_all";
    TH2D *hist = file.Get<TH2D>(name);
    if (!hist) throw runtime_error("ROOT 中缺少 " + string(name.Data()));
    double ptMin = hist->GetXaxis()->GetBinCenter(1);
    double ptMax = hist->GetXaxis()->GetBinCenter(hist->GetNbinsX());
    // 如果没有可用的 q/g 标签，只画 all，不留下空的拟合面板。
    bool show[3] = {true, false, false};
    for (int f = 1; f < 3; ++f)
    {
        auto counts = file.Get<TH1D>("E1C/jet_count_" + tag + "_" + Flavor[f]);
        show[f] = counts && counts->Integral() > 0.;
    }
    bool allOnly = !show[1] && !show[2];
    int pages = hist->GetNbinsY();
    canvas.Print(pdf + "[");
    for (int i = 1; i <= pages; ++i)
    {
        double s = hist->GetYaxis()->GetBinCenter(i);
        double nu = s + 1.;
        if (abs(nu) < 1.e-9) nu = 0.;
        TString key = TString::Format("nu_%.6f", nu);
        canvas.Clear();
        canvas.cd();
        Label(0.045, 0.954, "#bf{" + level + " jet fits}", 0.036, Ink);
        Label(0.245, 0.954, TString::Format("#nu = %.6f      s = %.6f", nu, s), 0.027, Ink);
        Key(0.602, 0.954, "E1C   energy fraction", Blue, 1, 24);
        Key(0.797, 0.954, "P1C   p_{T} fraction", Orange, 2, 20);
        Label(0.045, 0.905, "ln F = ln C + c(s) ln(p_{T,jet} / GeV)", 0.021, Gray);
        Label(0.405, 0.905, TString::Format("Fit range    %.0f - %.0f GeV", ptMin, ptMax), 0.020, Gray);
        Label(0.700, 0.905, source, 0.018, Gray, 22);
        Label(0.956, 0.905, TString::Format("%d  /  %d", i, pages), 0.020, Gray, 32);
        Line(0.045, 0.878, 0.956, 0.878, Gray, 1, 1);

        for (int f = 0; f < 3; ++f)
        {
            // 第一行画 all，第二行并排画 q 和 g。
            if (!show[f]) continue;
            bool halfWidth = f != 0 && show[1] && show[2];
            double x = halfWidth && f == 2 ? 0.506 : 0.021;
            double y = f == 0 && !allOnly ? 0.443 : 0.016;
            double width = halfWidth ? 0.472 : 0.957;
            double height = allOnly ? 0.803 : 0.376;
            TGraph *points[2];
            TF1 *fit[2];
            double ymin = INFINITY, ymax = -INFINITY;
            canvas.cd();
            Label(x + 0.023, y + height + 0.022, "#bf{" + Flavor[f] + "}", 0.025, Ink);

            for (int j = 0; j < 2; ++j)
            {
                TString path = Observable[j] + "/fit_" + tag + "/" + Flavor[f] + "/log/" + key;
                points[j] = GetGraph(file, path);
                fit[j] = points[j]->GetFunction("fit_line");
                if (!fit[j] && points[j]->GetN() >= 2)
                    throw runtime_error("缺少拟合直线 " + string(path.Data()));
                Label(x + 0.090 + 0.193 * j, y + height + 0.022, FitInfo(*points[j], fit[j]),
                      0.0175, j == 0 ? Blue : Orange);
                for (int k = 0; k < points[j]->GetN(); ++k)
                {
                    double value = points[j]->GetPointY(k);
                    ymin = min(ymin, value);
                    ymax = max(ymax, value);
                }
                if (fit[j])
                {
                    for (double pt : {ptMin, ptMax})
                    {
                        double value = fit[j]->Eval(log(pt));
                        ymin = min(ymin, value);
                        ymax = max(ymax, value);
                    }
                }
            }
            if (ymin > ymax) { ymin = -1.; ymax = 1.; }
            double dy = max(0.12 * (ymax - ymin), 1.e-6);
            Panel(canvas, Flavor[f], x, y, width, height, log(ptMin) - 0.055, log(ptMax) + 0.055,
                  ymin - dy, ymax + dy, "ln(p_{T,jet} / GeV)", "ln F(s, p_{T,jet})");

            // 用 ROOT 里保存的 pol1 参数画直线，不重做拟合。散点不连线。
            for (int j = 0; j < 2; ++j)
            {
                if (!fit[j]) continue;
                double a = fit[j]->GetXmin(), b = fit[j]->GetXmax();
                Line(a, fit[j]->Eval(a), b, fit[j]->Eval(b), j == 0 ? Blue : Orange, j + 1, 2);
            }
            for (int j = 0; j < 2; ++j)
            {
                // 空心大圆和实心小圆在两组数据重合时也能看见。
                TGraph &graph = *points[j];
                graph.SetMarkerColor(j == 0 ? Blue : Orange);
                graph.SetMarkerStyle(j == 0 ? 24 : 20);
                graph.SetMarkerSize(j == 0 ? 1.36 : 0.77);
                if (graph.GetN()) graph.DrawGraph(graph.GetN(), graph.GetX(), graph.GetY(), "P");
                delete points[j];
            }
        }
        canvas.cd();
        // 最后一页随图关闭 PDF，让 ROOT 保留最后一个 nu 的书签。
        canvas.Print(i == pages ? pdf + ")" : pdf, "Title:" + key);
    }
    cout << pdf << "    " << pages << " pages" << endl;
}

// ---------- 4. 最终分布，左右分别是 E1C 和 P1C ----------
void DrawReference(Reference &ref)
{
    for (auto &area : ref.theory)
    {
        area.SetFillColor(Band);
        area.Draw("F");
    }
    ref.cms.SetLineColor(Gray);
    ref.cms.SetLineWidth(2);
    ref.cms.SetLineStyle(7);
    ref.cms.Draw("L");
    for (int i = 0; i < 2; ++i)
    {
        TGraph &graph = i == 0 ? ref.quark : ref.gluon;
        graph.SetLineColor(Color[i + 1]);
        graph.SetLineStyle(2);
        graph.SetLineWidth(2);
        graph.Draw("L");
    }
}

void DrawTrajectories(TFile &file, TCanvas &canvas, const TString &pdf, Reference &ref,
                      const TString &level, const TString &tag, const TString &source)
{
    TGraph *trajectory[2][3];
    for (int f = 0; f < 3; ++f)
    {
        for (int j = 0; j < 2; ++j)
        {
            TGraph *graph = GetGraph(file, Observable[j] + "/trajectory_" + tag + "_" + Flavor[f]);
            graph->SetLineColor(Color[f]);
            graph->SetLineWidth(2);
            trajectory[j][f] = graph;
        }
    }

    canvas.Print(pdf + "[");
    for (bool zoom : {false, true})
    {
        double xmax = zoom ? 1. : 3.;
        double ymin = zoom ? 1.08 : 0.5, ymax = zoom ? 1.47 : 3.25;
        // 两张图使用相同纵轴，必要时放宽范围，避免截掉 Reco 的点。
        for (auto &set : trajectory)
            for (auto graph : set)
                for (int i = 0; i < graph->GetN() && graph->GetPointX(i) <= xmax; ++i)
                {
                    ymin = min(ymin, graph->GetPointY(i) - 0.02);
                    ymax = max(ymax, graph->GetPointY(i) + 0.02);
                }
        canvas.Clear();
        canvas.cd();
        TString title = "#bf{" + level + " jet trajectories}    /    pp";
        if (zoom) title += ", small #nu";
        Label(0.044, 0.951, title, 0.035, Ink);
        Label(0.60, 0.951, source, 0.020, Gray, 22);
        Label(0.956, 0.951, "1 - #Delta_{L} = #nu + c(#nu - 1)", 0.026, Ink, 32);
        for (int f = 0; f < 3; ++f)
            if (trajectory[0][f]->GetN() || trajectory[1][f]->GetN())
                Key(0.045 + 0.101 * f, 0.891, Flavor[f], Color[f]);
        Key(0.401, 0.891, "#gamma^{*} #rightarrow q#bar{q}", Color[1], 2, 24);
        Key(0.527, 0.891, "h^{*} #rightarrow gg", Color[2], 2, 26);
        Key(0.652, 0.891, "QCD bands", Band);
        Key(0.811, 0.891, "CMS Open Data", Gray, 7);
        Line(0.045, 0.857, 0.956, 0.857, Gray, 1, 1);

        for (int j = 0; j < 2; ++j)
        {
            canvas.cd();
            double x = 0.021 + 0.485 * j;
            Label(x + 0.258, 0.824, j == 0 ? "#bf{E1C}    energy fraction" : "#bf{P1C}    p_{T} fraction",
                  0.024, Ink, 22);
            Panel(canvas, Observable[j], x, 0.055, 0.472, 0.738, 0., xmax, ymin, ymax, "#nu", "1 - #Delta_{L}");
            if (!zoom)
            {
                Line(0., 1., xmax, 1., Gray, 3, 1);
                Line(ymin, ymin, xmax, xmax, Gray, 3, 1);
            }
            DrawReference(ref);
            for (auto graph : trajectory[j])
                if (graph->GetN()) graph->Draw("L");
            // 论文的点放在实线上方，白底可以区分非常接近的两条曲线。
            for (int i = 0; i < 2; ++i)
            {
                TGraph &graph = i == 0 ? ref.quark : ref.gluon;
                graph.SetMarkerSize(1.12);
                graph.SetMarkerColor(kWhite);
                graph.SetMarkerStyle(i == 0 ? 20 : 22);
                graph.DrawGraph(graph.GetN(), graph.GetX(), graph.GetY(), "P");
                graph.SetMarkerColor(Color[i + 1]);
                graph.SetMarkerStyle(i == 0 ? 24 : 26);
                graph.DrawGraph(graph.GetN(), graph.GetX(), graph.GetY(), "P");
            }
            gPad->RedrawAxis();
        }

        canvas.cd();
        canvas.Print(zoom ? pdf + ")" : pdf, zoom ? "Title:Small nu" : "Title:Full range");
    }
    canvas.Clear();
    cout << pdf << "    2 pages" << endl;
}

int DrawE1CP1C(const TString &input, const TString &output, const TString &level)
{
    TString tag = level;
    tag.ToLower();
    gROOT->SetBatch(kTRUE);
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetGridColor(TColor::GetColor("#E0E5EC"));
    gStyle->SetGridStyle(1);
    gErrorIgnoreLevel = kWarning;
    Ink = TColor::GetColor("#162F4D");
    Gray = TColor::GetColor("#53677D");
    Blue = TColor::GetColor("#1265A3");
    Orange = TColor::GetColor("#D7521D");
    Band = TColor::GetColor("#C5E5FB");
    Color[0] = Ink;
    Color[1] = TColor::GetColor("#C34C12");
    Color[2] = TColor::GetColor("#007B70");

    try
    {
        TFile file(input, "READ");
        if (file.IsZombie()) return 1;
        gSystem->mkdir(output, true);
        if (gSystem->AccessPathName(output, kWritePermission))
            throw runtime_error("无法写入 " + string(output.Data()));
        Reference ref = ReadReference();
        TNamed *info = file.Get<TNamed>("flavour_source");
        TString source = info ? info->GetTitle() : "";
        TCanvas canvas("canvas", level, 1440, 1000);
        TString prefix = output + "/" + level;
        DrawFits(file, canvas, prefix + "_Fits.pdf", level, tag, source);
        DrawTrajectories(file, canvas, prefix + "_Trajectories.pdf", ref, level, tag, source);
    }
    catch (const exception &error)
    {
        cerr << error.what() << endl;
        return 1;
    }
    return 0;
}
} // namespace
