#ifndef TOOL_H
#define TOOL_H

// 库依赖统一由 SEAL.h 提供，此处仅保留项目内部依赖
#include "plotratio.h"

void test(TString name = "Success!")
{
    std::cout << name << std::endl;
}

void test(TString name, double name_value)
{
    std::cout << name << ": " << name_value << std::endl;
}

void testVI(TString name = "Success!", std::vector<int> name_values = {})
{
    std::cout << name << ": " << std::endl;
    for (auto &name_value : name_values)
        std::cout << name_value << " ";
    std::cout << " " << std::endl;
}

void testV(TString name = "Success!", std::vector<double> name_values = {})
{
    std::cout << name << ": " << std::endl;
    for (auto &name_value : name_values)
        std::cout << name_value << " ";
    std::cout << " " << std::endl;
}

// 生成 PDF 文件
void PDF_Generate(TH1D *hist, TString PDF_name, int Rebin = 1)
{
    TCanvas *canvas = new TCanvas("PDF_" + PDF_name, "PDF_" + PDF_name, 800, 600);
    hist->Rebin(Rebin);
    hist->Draw();
    canvas->SaveAs("./pdf/" + PDF_name + ".pdf");
    delete canvas;
}

// 生成 ROOT 文件
void RootFile_Generate(const std::vector<TH1D *> &hists, TString root_name, const std::vector<TString> &hist_names = {})
{
    TFile *file = TFile::Open("./rootfile/" + root_name + ".root", "RECREATE");
    for (size_t i = 0; i < hists.size(); ++i)
    {
        if (!hist_names.empty())
            hists[i]->SetName(hist_names[i]);
        hists[i]->Write();
    }
    file->Close();
    std::cout << root_name << " create successfully!" << std::endl;
    delete file;
}

// 输入：<TH1D>，是否除以bin宽
// 输出：<归一化后的TH1D>
void Normalize(std::vector<TH1D *> TH1Ds, bool isNormalize = true, bool isBinWidth = true, std::vector<double> Normal_TH1D = {})
{
    for (int i = 0; i < TH1Ds.size(); i++)
    {
        double Sum = 1.;
        if (isNormalize)
            Sum = (Normal_TH1D.size() != 0) ? Normal_TH1D.at(i) : TH1Ds.at(i)->Integral(0, TH1Ds.at(i)->GetNbinsX() + 1);
        for (int k = 0; k <= TH1Ds.at(i)->GetNbinsX() + 1; k++)
        {
            if (Sum != 0)
            {
                double BinWith = 1;
                if (isBinWidth)
                    BinWith = TH1Ds.at(i)->GetXaxis()->GetBinWidth(k);
                double Content = TH1Ds.at(i)->GetBinContent(k) * 1.0 / Sum / BinWith;
                double Error = TH1Ds.at(i)->GetBinError(k) * 1.0 / Sum / BinWith;
                // std::cout<<"TH1Ds.at(i)->GetBinContent(k): "<<TH1Ds.at(i)->GetBinContent(k)<<std::endl;
                // std::cout<<"Sum: "<<Sum<<std::endl;
                // std::cout<<"Content: "<<Content<<std::endl;
                TH1Ds.at(i)->SetBinContent(k, Content);
                TH1Ds.at(i)->SetBinError(k, Error);
            }
        }
    }
}

void rebin(std::vector<TH1D *> hists, int rebinnum = 2)
{
    for (auto &hist : hists)
    {
        hist->Rebin(rebinnum);
    }
}

// 输入：<TH1D>，常数拟合范围 [xMin, xMax]
// 输出：<{常数拟合值, 拟合误差}>
std::vector<double> RootFit(TH1D *TH1D_Fit, double xMin, double xMax)
{
    TH1D *h_for_fit = (TH1D *)TH1D_Fit->Clone();
    Normalize({h_for_fit}, true, true);
    TF1 *fconst = new TF1("fconst", "[0]", xMin, xMax);
    fconst->SetLineColor(kRed);
    fconst->SetLineStyle(7);                       // 虚线
    h_for_fit->Fit(fconst, "RQ+", "", xMin, xMax); // 使用 "+" 选项保留函数
    double constant = fconst->GetParameter(0);
    double error = fconst->GetParError(0);
    double chi2 = fconst->GetChisquare();
    int ndf = fconst->GetNDF();
    delete fconst;
    delete h_for_fit;
    return {constant, error};
}

// 可选输出。同一批有效箱分别保存原始均值和实际参与拟合的对数坐标。
struct E1CFitPoints
{
    TGraph raw;
    TGraph logLog;
};

// 假定F(E)∝E^c，拟合 log(F) = log(C) + c * log(E)，返回 c
double RootFit_E1C(TH1D *TH1D_JetEnergy_E1C_Slice, double JetEnergyMin, double JetEnergyMax,
                   E1CFitPoints *points = nullptr)
{
    TGraph localGraph;
    TGraph &logGraph = points ? points->logLog : localGraph;
    for (int b = 1; b <= TH1D_JetEnergy_E1C_Slice->GetNbinsX(); b++)
    {
        double JetEnergyBinCenter = TH1D_JetEnergy_E1C_Slice->GetBinCenter(b);
        double E1C_WeightedMean = TH1D_JetEnergy_E1C_Slice->GetBinContent(b);
        if (JetEnergyBinCenter < JetEnergyMin || JetEnergyBinCenter > JetEnergyMax ||
            E1C_WeightedMean <= 0. || !std::isfinite(E1C_WeightedMean))
            continue;
        if (points)
            points->raw.AddPoint(JetEnergyBinCenter, E1C_WeightedMean);
        logGraph.AddPoint(log(JetEnergyBinCenter), log(E1C_WeightedMean));
    }
    if (logGraph.GetN() < 2)  // 至少需要两个能量点才能求斜率
        return NAN;

    TF1 line("fit_line", "pol1", log(JetEnergyMin), log(JetEnergyMax));
    // 0 让 ROOT 保存这次拟合的直线而不在批处理时绘图。未请求点集时沿用 N。
    logGraph.Fit(&line, points ? "RQ0" : "RQN");
    if (points)
    {
        if (TF1 *saved = logGraph.GetFunction(line.GetName()))
        {
            saved->ResetBit(TF1::kNotDraw);
            saved->SetLineColor(kRed + 1);
            saved->SetLineWidth(2);
        }
    }
    return line.GetParameter(1);
}

void symmetrize(std::vector<TH1D *> &graph_1d)
{
    for (int i = 0; i < graph_1d.size(); i++)
    {
        int binnum = graph_1d.at(i)->GetNbinsX();
        double binlowedge = graph_1d.at(i)->GetXaxis()->GetBinLowEdge(0);
        double binupedge = graph_1d.at(i)->GetXaxis()->GetBinUpEdge(binnum);
        TH1D *graph = new TH1D(TString::Format("graph%d", rand()), "graph", binnum, binlowedge, binupedge);
        for (int j = 1; j <= graph->GetNbinsX() / 2; j++)
        {
            graph->SetBinContent(j, (graph_1d.at(i)->GetBinContent(j) + graph_1d.at(i)->GetBinContent(binnum + 1 - j)) / 2);
            graph->SetBinError(j, sqrt((pow(graph_1d.at(i)->GetBinError(j), 2) + pow(graph_1d.at(i)->GetBinError(binnum + 1 - j), 2)) / 2));

            graph->SetBinContent(binnum + 1 - j, (graph_1d.at(i)->GetBinContent(j) + graph_1d.at(i)->GetBinContent(binnum + 1 - j)) / 2);
            graph->SetBinError(binnum + 1 - j, sqrt((pow(graph_1d.at(i)->GetBinError(j), 2) + pow(graph_1d.at(i)->GetBinError(binnum + 1 - j), 2)) / 2));
        }
        graph_1d.at(i) = graph;
    }
}

void plot_function(std::vector<TH1D *> hists, TString PDF_Name,
                   std::vector<TString> Sample_Name = {},
                   std::vector<TString> Broad = {},
                   int Rebin = 1,
                   TString X_Axis_Name = "",
                   TString Y_Axis_Name = "",
                   std::vector<double> X_Range = {},
                   std::vector<double> Y_Range = {},
                   bool isLogX = false,
                   bool isLogY = false,
                   bool isNormalize = true,
                   bool isBinWith = true,
                   std::vector<double> ColumnLines = {},
                   std::vector<std::vector<double>> RowLines = {})
{
    rebin(hists, Rebin);
    Normalize(hists, isNormalize, isBinWith);
    // symmetrize(hists);

    Plots::Plot plot(hists);
    plot.Draw();
    plot.SetLegPosition(0.65, 0.8, 0.85, 0.9);
    plot.AddLegend(Sample_Name);
    plot.SetPavePosition(0.15, 0.9, 0.3, 0.95);
    plot.AddPave(Broad, 0.06);
    if (X_Axis_Name == "Phi2")
        X_Axis_Name = "#Delta#varphi";
    plot.SetXTitle(X_Axis_Name);
    plot.SetYTitile(Y_Axis_Name);
    if (!X_Range.empty())
        plot.SetXRange(X_Range[0], X_Range[1]);
    if (!Y_Range.empty())
        plot.SetYRange(Y_Range[0], Y_Range[1]);
    if (isLogX)
        plot.SetLogX();
    if (isLogY)
        plot.SetLogY();
    if (!ColumnLines.empty())
    {
        for (auto &Line : ColumnLines)
        {
            TVirtualPad *p1 = gPad;
            p1->cd();
            p1->Update(); // 必须 Update 才能获取正确的 Uymin/max
            TLine *l1 = new TLine(Line, p1->GetUymin(), Line, p1->GetUymax());
            l1->SetLineColor(kRed);
            l1->SetLineStyle(2);
            l1->SetLineWidth(2);
            l1->Draw("same");
            // 坐标说明：X 取 Line 值，Y 取 pad 高度的 10% 处 (可根据需要调整)
            // Form("%.5f", Line) 用于格式化浮点数为字符串
            double textY = p1->GetUymin() + (p1->GetUymax() - p1->GetUymin()) * 0.1;
            TLatex *t1 = new TLatex(Line, textY, Form(" %.5f", Line));
            t1->SetTextColor(kRed);
            t1->SetTextSize(0.04); // 字体大小
            t1->SetTextAngle(90);  // 旋转90度，让文字顺着线写；如果想横着写，删掉这行
            t1->Draw("same");
        }
    }
    if (!RowLines.empty())
    {
        for (int i = 0; i < (int)RowLines.at(0).size(); i++)
        {
            double yVal = RowLines.at(0).at(i);
            double yErr = (RowLines.size() >= 2) ? RowLines.at(1).at(i) : 0;
            TVirtualPad *p1 = gPad;

            p1->cd();
            p1->Update();
            double xmin = p1->PadtoX(p1->GetUxmin());
            double xmax = p1->PadtoX(p1->GetUxmax());

            // 1. 绘制水平参考线
            TLine *lRow = new TLine(xmin, yVal, xmax, yVal);
            lRow->SetLineColor(kRed);
            lRow->SetLineStyle(2);
            lRow->SetLineWidth(2);
            lRow->Draw("same");

            // 2. 对于误差，建议画一个半透明带，否则看不见
            TBox *errBand = new TBox(xmin, yVal - yErr, xmax, yVal + yErr);
            errBand->SetFillColorAlpha(kRed, 0.3);
            errBand->SetLineWidth(0);
            errBand->Draw("same");

            // 3. 标注文字 (使用 #pm)
            double textX = p1->GetLogx() ? xmin * 1.1 : xmin + (xmax - xmin) * 0.05;
            TLatex *tRow = new TLatex(textX, yVal + (p1->GetUymax() - p1->GetUymin()) * 0.02,
                                      Form("Fit: %.5f #pm %.5f", yVal, yErr));
            tRow->SetTextColor(kRed + 1);
            tRow->SetTextSize(0.03);
            tRow->Draw("same");
        }
    }

    plot.Write("./pdf/" + PDF_Name + ".pdf");
}

void plot_function_ratio(std::vector<TH1D *> hists, TString PDF_Name,
                         std::vector<TString> Sample_Name = {},
                         std::vector<TString> Broad = {},
                         int Rebin = 1,
                         TString X_Axis_Name = "",
                         TString Y_Axis_Name = "",
                         std::vector<double> RatioY_Range = {},
                         std::vector<double> X_Range = {},
                         std::vector<double> Y_Range = {},
                         bool isLogX = false,
                         bool isLogY = false,
                         bool isNormalize = true,
                         bool isBinWith = true,
                         std::vector<double> Normal_TH1D = {},
                         std::vector<double> ColumnLines = {},
                         std::vector<std::vector<double>> RowLines = {},
                         std::vector<int> Colors = {},
                         std::vector<int> LineStyles = {})
{
    rebin(hists, Rebin);
    Normalize(hists, isNormalize, isBinWith);
    // symmetrize(hists);

    Plots::Plotratio plot(hists);
    // 曲线颜色/线型：长度与直方图数量一致时由调用方指定，否则沿用 plotratio.h 的默认调色板
    if (Colors.size() == hists.size())
        plot.SetColor(Colors);
    if (LineStyles.size() == hists.size())
        plot.SetLineStyle(LineStyles);
    plot.Draw();
    // 图例条目多时（比如同图比较多组 PDF/alpha_s 样本）缩小字号并分两列，
    // 位置上放到曲线下方的空白区，避免和曲线、Fit 标注重叠
    if (Sample_Name.size() > 6)
    {
        plot.SetLegPosition(0.35, 0.32, 0.98, 0.68);
        plot.AddLegend(Sample_Name, 0.022, 2);
    }
    else
    {
        plot.SetLegPosition(0.7, 0.6, 0.9, 0.92);
        plot.AddLegend(Sample_Name);
    }
    plot.SetPavePosition(0.3, 0.8, 0.6, 0.95);
    plot.AddPave(Broad, 0.05);
    if (X_Axis_Name == "Phi2")
        X_Axis_Name = "#Delta#varphi";
    plot.SetXRatioTitle(X_Axis_Name);
    plot.SetYTitile(Y_Axis_Name);
    if (!RatioY_Range.empty())
        plot.SetYRatioRange(RatioY_Range[0], RatioY_Range[1]);
    if (!X_Range.empty())
        plot.SetXRange(X_Range[0], X_Range[1]);
    if (!Y_Range.empty())
        plot.SetYRange(Y_Range[0], Y_Range[1]);
    if (isLogX)
        plot.SetLogX();
    if (isLogY)
        plot.SetLogY();
    if (!ColumnLines.empty())
    {
        TPad *p1 = plot.GetPad1();
        TPad *p2 = plot.GetPad2();
        for (auto &Line : ColumnLines)
        {
            // --- 关键：通过名字找到 Pad 并进入 ---
            if (p1)
            {
                p1->cd();
                p1->Update(); // 必须 Update 才能获取正确的 Uymin/max
                TLine *l1 = new TLine(Line, p1->GetUymin(), Line, p1->GetUymax());
                l1->SetLineColor(kRed);
                l1->SetLineStyle(2);
                l1->SetLineWidth(2);
                l1->Draw("same");
                // 坐标说明：X 取 Line 值，Y 取 pad 高度的 10% 处 (可根据需要调整)
                // Form("%.5f", Line) 用于格式化浮点数为字符串
                double textY = p1->GetUymin() + (p1->GetUymax() - p1->GetUymin()) * 0.1;
                TLatex *t1 = new TLatex(Line, textY, Form(" %.5f", Line));
                t1->SetTextColor(kRed);
                t1->SetTextSize(0.04); // 字体大小
                t1->SetTextAngle(90);  // 旋转90度，让文字顺着线写；如果想横着写，删掉这行
                t1->Draw("same");
            }

            if (p2)
            {
                p2->cd();
                p2->Update();
                TLine *l2 = new TLine(Line, p2->GetUymin(), Line, p2->GetUymax());
                l2->SetLineColor(kRed);
                l2->SetLineStyle(2);
                l2->SetLineWidth(2);
                l2->Draw("same");
            }
        }
    }
    if (!RowLines.empty() && RowLines.size() >= 2)
    {
        TPad *p1 = plot.GetPad1();
        TPad *p2 = plot.GetPad2();

        for (int i = 0; i < (int)RowLines.at(0).size(); i++)
        {
            double yVal = RowLines.at(0).at(i);
            double yErr = (RowLines.size() >= 2) ? RowLines.at(1).at(i) : 0;

            // --- 在主图 Pad1 绘制 ---
            if (p1)
            {
                p1->cd();
                p1->Update();
                double xmin = p1->PadtoX(p1->GetUxmin());
                double xmax = p1->PadtoX(p1->GetUxmax());

                // 1. 绘制水平参考线
                TLine *lRow = new TLine(xmin, yVal, xmax, yVal);
                lRow->SetLineColor(kRed);
                lRow->SetLineStyle(2);
                lRow->SetLineWidth(2);
                lRow->Draw("same");

                // 2. 对于极小误差，建议画一个半透明带，否则看不见
                TBox *errBand = new TBox(xmin, yVal - yErr, xmax, yVal + yErr);
                errBand->SetFillColorAlpha(kRed, 0.3);
                errBand->SetLineWidth(0);
                errBand->Draw("same");

                // 3. 标注文字 (使用 #pm)：多条参考线时逐行抬高，避免文字互相覆盖
                double textX = p1->GetLogx() ? xmin * 1.1 : xmin + (xmax - xmin) * 0.05;
                TLatex *tRow = new TLatex(textX, yVal + (p1->GetUymax() - p1->GetUymin()) * (0.02 + 0.045 * i),
                                          Form("Fit: %.5f #pm %.5f", yVal, yErr));
                tRow->SetTextColor(kRed + 1);
                tRow->SetTextSize(0.03);
                tRow->Draw("same");
            }
        }
    }
    plot.Write("./pdf/" + PDF_Name + ".pdf");
}

bool OverWeightedEventRemoval_15to7000MC(double weight, double jetPt)
{
    static TFile *weightcut = nullptr;
    static TH1D *hist = nullptr;
    if (!weightcut)
    {
        weightcut = TFile::Open("/storage/shuangyuan/code/analysis_eec/Jpsi/GeneratorWeightcut.root");
        hist = dynamic_cast<TH1D *>(weightcut->Get("GeneratorWeightCutSmoothHist"));
    }
    int bin = hist->FindBin(jetPt);
    if (!weight > hist->GetBinContent(bin))
    {
        test("weight", weight);
        test("hist->GetBinContent(bin)", hist->GetBinContent(bin));
        test("overweight!");
    }
    return weight <= hist->GetBinContent(bin);
}

bool DiJetSelection_Private(const std::vector<fastjet::PseudoJet> &jets, double ptcut_min, double ptcut_max, double etacut)
{
    if (jets.size() < 2)
        return false;

    double dphi = jets[0].phi() - jets[1].phi();
    if (dphi > M_PI)
        dphi -= 2.0 * M_PI;
    if (dphi <= -M_PI)
        dphi += 2.0 * M_PI;

    double dpt = jets[0].pt() - jets[1].pt();
    double spt = jets[0].pt() + jets[1].pt();

    return jets[0].pt() > ptcut_min && jets[1].pt() > ptcut_min &&
           jets[0].pt() < ptcut_max && jets[1].pt() < ptcut_max &&
           std::abs(jets[0].eta()) < etacut && std::abs(jets[1].eta()) < etacut &&
           std::abs(dphi) > 2 && std::abs(dpt) / spt < 0.3;
}

bool DiJetSelection_CMS(const std::vector<double> *JetsPt,
                        const std::vector<double> *JetsEta,
                        const std::vector<double> *JetsPhi,
                        const std::vector<double> *JetsEnergy,
                        double ptcut_min, double ptcut_max, double etacut,
                        int leadingJetNum = 0,
                        int subJetNum = 1)
{
    if (JetsPt->size() < 2)
        return false;

    double dphi = JetsPhi->at(leadingJetNum) - JetsPhi->at(subJetNum);
    if (dphi > M_PI)
        dphi -= 2.0 * M_PI;
    if (dphi <= -M_PI)
        dphi += 2.0 * M_PI;

    double dpt = JetsPt->at(leadingJetNum) - JetsPt->at(subJetNum);
    double spt = JetsPt->at(leadingJetNum) + JetsPt->at(subJetNum);

    // test("Dijet", JetsPt->at(leadingJetNum) > ptcut_min && JetsPt->at(subJetNum) > ptcut_min &&
    //                   JetsPt->at(leadingJetNum) < ptcut_max && JetsPt->at(subJetNum) < ptcut_max &&
    //                   std::abs(JetsEta->at(leadingJetNum)) < etacut && std::abs(JetsEta->at(subJetNum)) < etacut &&
    //                   std::abs(dphi) > 2 && std::abs(dpt) / spt < 0.3);

    return JetsPt->at(leadingJetNum) > ptcut_min && JetsPt->at(subJetNum) > ptcut_min &&
           JetsPt->at(leadingJetNum) < ptcut_max && JetsPt->at(subJetNum) < ptcut_max &&
           std::abs(JetsEta->at(leadingJetNum)) < etacut && std::abs(JetsEta->at(subJetNum)) < etacut &&
           std::abs(dphi) > 2 && std::abs(dpt) / spt < 0.3;
}

bool MetFilter_Reco(std::vector<bool> *MetFilterBits)
{
    for (int i = 0; i < MetFilterBits->size(); i++)
        if (!MetFilterBits->at(i))
            return false;
    return true;
}

bool HotZone(std::vector<bool> *RecoJetPassHotZone, int jetnum)
{
    if (RecoJetPassHotZone->at(jetnum))
        return true;
    else
        return false;
}

#endif // TOOL_H
