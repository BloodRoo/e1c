// 库依赖统一由 SEAL.h 提供

namespace Plots
{
    // ==================== 直方图处理工具函数 ====================
    // 注：Normalize / rebin / symmetrize 等常用功能已上移到 Tool.h，作为独立函数。
    //     这里只保留绘图（BasePlot / Plotratio）内部需要的辅助函数。

    // 输入：单张 TH1D；输出：该直方图所有 bin 内容的 (min, max)
    inline std::pair<double, double> findMinMaxBinContent(TH1D *hist)
    {
        int nBins = hist->GetNbinsX();
        double minVal = hist->GetBinContent(1);
        double maxVal = hist->GetBinContent(1);
        for (int i = 2; i <= nBins; i++)
        {
            double binContent = hist->GetBinContent(i);
            if (binContent < minVal)
                minVal = binContent;
            if (binContent > maxVal)
                maxVal = binContent;
        }
        return std::make_pair(minVal, maxVal);
    }

    // 输入：一组 TH1D；输出：所有直方图 bin 内容的全局 (min, max)
    inline std::pair<double, double> findGlobalMinMax(std::vector<TH1D *> hists)
    {
        double globalMin = std::numeric_limits<double>::max();
        double globalMax = std::numeric_limits<double>::lowest();
        for (TH1D *hist : hists)
        {
            std::pair<double, double> localMinMax = findMinMaxBinContent(hist);
            if (localMinMax.first < globalMin)
                globalMin = localMinMax.first;
            if (localMinMax.second > globalMax)
                globalMax = localMinMax.second;
        }
        return std::make_pair(globalMin, globalMax);
    }

    // 输入：TH1D, TH1D, 作为 Error 的 TH1D（可选）；输出：两个 TH1D 的 chi2
    inline double Chi_Square_Normalize(TH1D *TH1D0, TH1D *TH1D1, std::vector<TH1D *> TH1Ds_Error = {})
    {
        int XBin_Num = TH1D0->GetXaxis()->GetNbins();
        double Chi_Square = 0.0;
        for (int i = 1; i <= XBin_Num; i++)
        {
            double Variance = 0.0;
            if (!TH1Ds_Error.empty())
                for (auto &errorHist : TH1Ds_Error)
                    Variance += std::pow(errorHist->GetBinError(i), 2);
            else
                Variance = std::pow(TH1D0->GetBinError(i), 2);
            if (Variance == 0.0)
                continue;
            double Minus = TH1D1->GetBinContent(i) - TH1D0->GetBinContent(i);
            Chi_Square += std::pow(Minus, 2) / Variance;
        }
        return Chi_Square;
    }

    // 输入：一组 TH1D, 作为 Error 的 TH1D（可选）；输出：第 i 个 TH1D 与第 0 个 TH1D 的 chi2
    inline std::vector<double> Chi_Squares(std::vector<TH1D *> TH1Ds, std::vector<TH1D *> TH1Ds_Error = {})
    {
        TH1D *TH1D_0 = TH1Ds.at(0);
        std::vector<double> chi_squares;
        for (int i = 1; i < TH1Ds.size(); i++)
        {
            chi_squares.push_back(Chi_Square_Normalize(TH1D_0, TH1Ds.at(i), TH1Ds_Error));
        }
        return chi_squares;
    }


    class BasePlot // 基础库，请不要调用
    {
    public:
        BasePlot(std::vector<TH1D *> input) : hists(input)
        {
            gStyle->SetOptStat(0);
            std::random_device rd;
            std::uniform_int_distribution<int> dist(1, 100000);
            int random_num = dist(rd);
            cc = new TCanvas(TString::Format("cc%d", random_num), "canvas", 900, 800);
            for (int i = 0; i < hists.size(); i++)
            {
                hists.at(i)->SetLineColor(color.at(i));
                hists.at(i)->SetLineWidth(3);
                hists.at(i)->SetMarkerColor(color.at(i));
                hists.at(i)->SetMarkerSize(0.5);
                hists.at(i)->SetTitle("");
                // hists.at(i)->GetXaxis()->SetRangeUser(0, 0.5);
                std::random_device rd;
                std::uniform_int_distribution<int> dist(1, 100000);
                int random_num = dist(rd);
                TH1D *h = (TH1D *)hists.at(i)->Clone(TString::Format("h_clone%d", random_num));
                h->Divide(hists.at(0));
                // if (i == 0)
                // {
                //     for (int bin_num = 1; bin_num <= hists.at(0)->GetNbinsX(); bin_num++)
                //     {
                //         double content_before = hists.at(i)->GetBinContent(bin_num);
                //         // double content_after = h->GetBinContent(bin_num);
                //         double error_before = hists.at(i)->GetBinError(bin_num);
                //         double error_after = error_before / content_before;
                //         h->SetBinError(bin_num, error_after);
                //     }
                // }
                hists_clone.push_back(h);
            }
            std::pair<double, double> minmax = findGlobalMinMax(hists);
            double low1 = minmax.first;
            double up1 = minmax.second;
            // std::cout << up1 << " " << low1 << std::endl;
            double minus1 = up1 - low1;
            empty_hist1 = (TH1D *)hists.at(0)->Clone();
            empty_hist1->Reset();
            empty_hist1->GetYaxis()->SetRangeUser(low1 - minus1 * 0.1, up1 + minus1 * 0.1);
            empty_hist1->SetLabelColor(kWhite);
            empty_hist1->SetLabelSize(0.0000001);
            empty_hist1->SetLineColor(kWhite);
            empty_hist1->SetLineWidth(0);

            std::pair<double, double> minmax_ratio = findGlobalMinMax(hists_clone);
            double low2 = minmax_ratio.first;
            double up2 = minmax_ratio.second;
            double minus2 = up2 - low2;
            empty_hist2 = (TH1D *)hists_clone.at(0)->Clone();
            empty_hist2->Reset();
            empty_hist2->GetYaxis()->SetRangeUser(low2 - minus2 * 0.1, up2 + minus2 * 0.1);
            empty_hist2->SetLineColor(kWhite);
            empty_hist2->SetLineWidth(0);
            empty_hist2->GetXaxis()->SetLabelSize(0.08);
            empty_hist2->GetYaxis()->SetTitle("Ratio");
            empty_hist2->GetYaxis()->SetLabelSize(0.08);
            empty_hist2->GetYaxis()->SetTitleSize(0.15);
            empty_hist2->GetYaxis()->SetTitleOffset(0.3);
            empty_hist2->GetYaxis()->CenterTitle();
        }

        ~BasePlot()
        {
            delete cc;
            delete empty_hist1;
            delete empty_hist2;
            for (auto &hist : hists_clone)
            {
                delete hist;
            }
        }

    protected:
        TCanvas *cc;
        std::vector<TH1D *> hists;
        TH1D *empty_hist1, *empty_hist2;
        std::vector<TH1D *> hists_clone;
        std::vector<double> up_vec, low_vec;
        std::vector<double> up_vec_ratio, low_vec_ratio;
        std::vector<double> pave_position = {0.15, 0.75, 0.26, 0.9};
        std::vector<double> leg_position = {0.7, 0.75, 0.85, 0.85};
        std::vector<int> linestyle = {2, 2, 2, 2, 2};
        std::vector<double> linewidth = {2, 1, 1, 1, 1};
        // 默认调色板：条目顺序尽量保持稳定（前面几条被已有脚本隐式依赖），
        // 后面的颜色用于同图比较很多条曲线的情况（如多组 PDF/alpha_s 样本），由 SetColor 覆盖
        std::vector<int> color = {kBlack, kBlue, kRed, kOrange, kGreen, kViolet, kCyan, 25, 26, 27, 28,
                                  kMagenta, kTeal, kSpring + 3, kPink, kAzure, kYellow, kGreen - 9, kRed - 9, kBlue - 9};
        std::vector<int> marker = {20, 3, 22, 23};
        std::vector<int> histslinestyle = {};

        void SetColor(std::vector<int> color_)
        {
            color = color_;
            for (int i = 0; i < hists.size(); i++)
            {
                hists.at(i)->SetLineColor(color.at(i));
                hists_clone.at(i)->SetLineColor(color.at(i));
            }
        }
        void SetLineStyle(std::vector<int> linestyle_)
        {
            histslinestyle = linestyle_;
            for (int i = 0; i < hists.size(); i++)
            {
                hists.at(i)->SetLineStyle(histslinestyle.at(i));
                hists_clone.at(i)->SetLineStyle(histslinestyle.at(i));
            }
        }

        void SetXRange(double xlow, double xup)
        {
            empty_hist1->GetXaxis()->SetRangeUser(xlow, xup);
            empty_hist2->GetXaxis()->SetRangeUser(xlow, xup);
        }

        void SetYRange(double ylow, double yup)
        {
            empty_hist1->GetYaxis()->SetRangeUser(ylow, yup);
        }
        void SetYRatioRange(double ylow, double yup)
        {
            empty_hist2->GetYaxis()->SetRangeUser(ylow, yup);
        }

        void SetYTitile(TString title, double size = 0.05, double offset = 1.05)
        {
            empty_hist1->GetYaxis()->SetTitle(title);
            empty_hist1->GetYaxis()->SetTitleSize(size);
            empty_hist1->GetYaxis()->SetTitleOffset(offset);
        }

        void SetLegPosition(std::vector<double> pos)
        {
            leg_position = pos;
        }
        void SetLegPosition(double pos1, double pos2, double pos3, double pos4)
        {
            leg_position = {pos1, pos2, pos3, pos4};
        }
        void AddLegend(std::vector<TString> legend, double size = 0.04, int column = 1)
        {
            TLegend *leg = new TLegend(leg_position.at(0), leg_position.at(1), leg_position.at(2), leg_position.at(3));
            for (int i = 0; i < legend.size(); i++)
            {
                hists.at(i)->SetLineColor(color.at(i));
                leg->AddEntry(hists.at(i), legend.at(i), "lq");
            }
            leg->SetNColumns(column);
            // 条目多时给一个半透明白底，避免和曲线重叠时文字看不清
            if (legend.size() > 6)
            {
                leg->SetFillStyle(1001);
                leg->SetFillColorAlpha(kWhite, 0.85);
            }
            else
            {
                leg->SetFillStyle(0);
                leg->SetFillColorAlpha(0, 0);
            }
            leg->SetBorderSize(0);
            leg->SetTextSize(size);
            leg->Draw("same");
        }

        void SetPavePosition(std::vector<double> pos)
        {
            pave_position = pos;
        }
        void SetPavePosition(double pos1, double pos2, double pos3, double pos4)
        {
            pave_position = {pos1, pos2, pos3, pos4};
        }

        void AddPave(std::vector<TString> paves, double size = 0.04, int font = 42)
        {
            cc->cd();
            TPaveText *paveText = new TPaveText(pave_position.at(0), pave_position.at(1), pave_position.at(2), pave_position.at(3), "NDC");
            for (int i = 0; i < paves.size(); i++)
                paveText->AddText(paves.at(i));
            paveText->SetBorderSize(0);
            paveText->SetFillColor(0);
            // paveText->SetFillColorAlpha(0, 0);
            paveText->SetFillStyle(0);
            paveText->SetTextFont(font);
            paveText->SetTextSize(size);
            paveText->SetTextAlign(12);
            paveText->Draw("same");
            // cc->RedrawAxis();
            // cc->Update();
        }

        void AddLatex(const char *tex, double x = 0.91, double y = 0.02)
        {
            TLatex latex;
            latex.DrawLatexNDC(x, y, tex);
        }

        void AddLines(std::vector<std::vector<double>> lines)
        {
            for (int i = 0; i < lines.size(); i++)
            {
                TLine *line1 = new TLine(lines.at(i).at(0), lines.at(i).at(1), lines.at(i).at(2), lines.at(i).at(3));
                line1->SetLineStyle(linestyle.at(i));
                line1->SetLineWidth(linewidth.at(i));
                line1->SetLineColor(kBlack);
                line1->Draw("same");
            }
        }

        void AddChisquare(std::vector<double> pos = {0.42, 0.35, 0.55, 0.45}, double size = 0.035)
        {
            std::vector<double> chi_squares = Chi_Squares(hists);
            int nums = hists.size() - 1;
            TPaveText *paveText = new TPaveText(pos.at(0), pos.at(1), pos.at(2), pos.at(3), "NDC");
            for (int i = 0; i < nums; i++)
            {
                TText *text = paveText->AddText(TString::Format("#chi^{2}_{%d} = %.2f", i + 1, chi_squares.at(i)));
                text->SetTextColor(color.at(i + 1));
            }
            paveText->SetBorderSize(0);
            paveText->SetFillColor(0);
            paveText->SetFillColorAlpha(0, 0);
            paveText->SetTextFont(42);
            paveText->SetTextSize(size);
            paveText->SetTextAlign(12);
            paveText->Draw("same");
        }
    };

    class Plotratio : public BasePlot
    {
    public:
        Plotratio(std::vector<TH1D *> h) : BasePlot(h), pad1(nullptr), pad2(nullptr)
        {
            if (pad1 != nullptr)
            {
                delete pad1;
                pad1 = nullptr;
            }
            pad1 = new TPad("pad1", "Pad 1", 0, 0.3, 1, 1.0);
            if (pad2 != nullptr)
            {
                delete pad2;
                pad2 = nullptr;
            }
            pad2 = new TPad("pad2", "Pad 2", 0, 0, 1, 0.3);
            pad1->SetBottomMargin(0.001);
            pad1->SetLeftMargin(0.12);
            pad1->Draw();
            pad2->SetTopMargin(0.01);
            pad2->SetBottomMargin(0.2);
            pad2->SetLeftMargin(0.12);
            pad2->Draw();
        }

        ~Plotratio()
        {
            if (pad1)
            {
                delete pad1;
                pad1 = nullptr;
            }
            if (pad2)
            {
                delete pad2;
                pad2 = nullptr;
            }
        }

        using BasePlot::AddChisquare;
        using BasePlot::AddLatex;
        using BasePlot::AddLegend;
        using BasePlot::AddLines;
        using BasePlot::AddPave;
        using BasePlot::SetColor;
        using BasePlot::SetLegPosition;
        using BasePlot::SetLineStyle;
        using BasePlot::SetPavePosition;
        using BasePlot::SetXRange;
        using BasePlot::SetYRange;
        using BasePlot::SetYRatioRange;
        using BasePlot::SetYTitile;

        void SetXRatioTitle(TString xtitle, double size = 0.15, double offset = 0.5)
        {
            BasePlot::empty_hist2->GetXaxis()->SetTitle(xtitle);
            BasePlot::empty_hist2->GetXaxis()->SetTitleSize(size);
            BasePlot::empty_hist2->GetXaxis()->SetTitleOffset(offset);
        }
        void SetLogX()
        {
            pad1->SetLogx();
            pad2->SetLogx();
        }
        void SetLogY()
        {
            pad1->SetLogy();
            // pad2->SetLogy();
        }
        void Draw()
        {
            pad1->cd();
            empty_hist1->Draw();
            for (int i = 0; i < BasePlot::hists.size(); i++)
                BasePlot::hists.at(i)->Draw("same");
            pad2->cd();
            empty_hist2->Draw();
            for (int i = 0; i < BasePlot::hists_clone.size(); i++)
                BasePlot::hists_clone.at(i)->Draw("same");
            BasePlot::cc->cd();
        }
        void Write(TString filename)
        {
            BasePlot::cc->SaveAs(filename);
        }
        TPad *GetPad1() { return pad1; }
        TPad *GetPad2() { return pad2; }

    private:
        TPad *pad1, *pad2;
    };

    class Plot : public BasePlot
    {
    public:
        Plot(std::vector<TH1D *> h) : BasePlot(h)
        {
            BasePlot::empty_hist1->GetXaxis()->SetLabelSize(0.04);
            BasePlot::empty_hist1->GetXaxis()->SetLabelColor(kBlack);
        }

        using BasePlot::AddChisquare;
        using BasePlot::AddLatex;
        using BasePlot::AddLegend;
        using BasePlot::AddLines;
        using BasePlot::AddPave;
        using BasePlot::SetColor;
        using BasePlot::SetLegPosition;
        using BasePlot::SetPavePosition;
        using BasePlot::SetXRange;
        using BasePlot::SetYRange;
        using BasePlot::SetYTitile;

        void SetXTitle(TString xtitle, double size = 0.06, double offset = 0.7)
        {
            BasePlot::empty_hist1->GetXaxis()->SetTitle(xtitle);
            BasePlot::empty_hist1->GetXaxis()->SetTitleSize(size);
            BasePlot::empty_hist1->GetXaxis()->SetTitleOffset(offset);
        }
        void SetLogX()
        {
            BasePlot::cc->SetLogx();
        }
        void SetLogY()
        {
            BasePlot::cc->SetLogy();
        }
        void Draw()
        {
            BasePlot::cc->cd();
            empty_hist1->Draw();
            for (int i = 0; i < BasePlot::hists.size(); i++)
                BasePlot::hists.at(i)->Draw("same");
            BasePlot::cc->cd();
        }
        void Write(TString filename)
        {
            BasePlot::cc->SaveAs(filename);
        }
    };

    class Projection
    {
    public:
        Projection(TH2D *input) : hist(input) {}

        void ProjectX(int binwith)
        {
            pairs = CreateProjectionsX(binwith);
        }

        void ProjectY(int binwith)
        {
            pairs = CreateProjectionsY(binwith);
        }

        void Initialize(int begin_, int end_)
        {
            binbegin = begin_;
            binend = end_;
        }

        std::vector<TH1D *> Gethists()
        {
            std::vector<TH1D *> vecs;
            for (int i = binbegin; i <= binend; i++)
            {
                TH1D *h = pairs.at(i).first;
                vecs.push_back(h);
            }
            return vecs;
        }

        std::vector<TString> Getlegends(TString variable, int decimal = 2)
        {
            std::vector<TString> legends;
            for (int i = binbegin; i <= binend; i++)
            {
                std::vector<double> ranges = pairs.at(i).second;
                TString legend = TString::Format(("%." + std::to_string(decimal) + "f < ").c_str(), ranges.at(0)) + variable +
                                 TString::Format((" < %." + std::to_string(decimal) + "f").c_str(), ranges.at(1));
                legends.push_back(legend);
            }
            return legends;
        }

    protected:
        std::vector<std::pair<TH1D *, std::vector<double>>> CreateProjectionsX(int binWidth)
        {
            std::vector<std::pair<TH1D *, std::vector<double>>> hist1D_X_and_Ranges;
            int nBinsY = hist->GetNbinsY();
            for (int i = 1; i <= nBinsY; i += binWidth)
            {
                int binMin = i;
                int binMax = std::min(i + binWidth - 1, nBinsY); // 确保不超过最大bin数
                double binMin_value = hist->GetYaxis()->GetBinLowEdge(binMin);
                double binMax_value = hist->GetYaxis()->GetBinUpEdge(binMax);
                TString name = Form("projX_ybin%f-%f", binMin_value, binMax_value);
                TH1D *projX = hist->ProjectionX(name, binMin, binMax);
                std::vector<double> yRange = {binMin_value, binMax_value};
                hist1D_X_and_Ranges.push_back(make_pair(projX, yRange));
            }
            return hist1D_X_and_Ranges;
        }

        std::vector<std::pair<TH1D *, std::vector<double>>> CreateProjectionsY(int binWidth)
        {
            std::vector<std::pair<TH1D *, std::vector<double>>> hist1D_Y_and_Ranges;
            int nBinsX = hist->GetNbinsX();
            for (int i = 1; i <= nBinsX; i += binWidth)
            {
                int binMin = i;
                int binMax = std::min(i + binWidth - 1, nBinsX); // 确保不超过最大bin数
                double binMin_value = hist->GetXaxis()->GetBinLowEdge(binMin);
                double binMax_value = hist->GetXaxis()->GetBinUpEdge(binMax);
                TString name = Form("projY_xbin%f-%f", binMin_value, binMax_value);
                TH1D *projY = hist->ProjectionY(name, binMin, binMax);
                std::vector<double> xRange = {binMin_value, binMax_value};
                hist1D_Y_and_Ranges.push_back(make_pair(projY, xRange));
            }
            return hist1D_Y_and_Ranges;
        }

    private:
        TH2D *hist;
        std::vector<TH1D *> vecs_1dx, vecs_1dy;
        std::vector<std::pair<TH1D *, std::vector<double>>> pairs;
        int binbegin = 0;
        int binend = 2;
    };

    class Plot_TH2D
    {
    public:
        Plot_TH2D(TH2D *input) : hist(input)
        {
            if (!hist)
            {
                std::cerr << "Invalid histogram pointer" << std::endl;
                return;
            }
            cc = new TCanvas("cc", "cc", 900, 800);
            gStyle->SetOptStat(0);
            cc->SetRightMargin(0.15); // 确保右边的间距足够显示 z 轴标签
        }
        ~Plot_TH2D()
        {
            if (cc)
            {
                delete cc;
            }
        }

        void Normalize(char axis)
        {
            if (!hist)
            {
                std::cerr << "Invalid histogram pointer" << std::endl;
                return;
            }
            if (axis == 'x' || axis == 'X')
            {
                for (int j = 1; j <= hist->GetNbinsY(); ++j)
                {
                    double total = 0;
                    for (int i = 1; i <= hist->GetNbinsX(); ++i)
                    {
                        total += hist->GetBinContent(i, j);
                    }
                    if (total == 0)
                        continue;
                    for (int i = 1; i <= hist->GetNbinsX(); ++i)
                    {
                        hist->SetBinContent(i, j, hist->GetBinContent(i, j) / total);
                    }
                }
            }
            else if (axis == 'y' || axis == 'Y')
            {
                for (int i = 1; i <= hist->GetNbinsX(); ++i)
                {
                    double total = 0;
                    for (int j = 1; j <= hist->GetNbinsY(); ++j)
                    {
                        total += hist->GetBinContent(i, j);
                    }
                    if (total == 0)
                        continue;
                    for (int j = 1; j <= hist->GetNbinsY(); ++j)
                    {
                        hist->SetBinContent(i, j, hist->GetBinContent(i, j) / total);
                    }
                }
            }
            else
            {
                std::cerr << "Invalid axis. Use 'x' or 'y'." << std::endl;
            }
            cc->Update();
        }

        void Rebin(int rebin_x = 2, int rebin_y = 2)
        {
            if (!hist)
            {
                std::cerr << "Invalid histogram pointer" << std::endl;
                return;
            }
            hist->Rebin2D(rebin_x, rebin_y);
        }

        void Settitle(TString xtitle, TString ytitle,
                      std::vector<double> xsize_offset = {0.05, 0.95},
                      std::vector<double> ysize_offset = {0.05, 0.95})
        {
            hist->GetXaxis()->SetTitle(xtitle);
            hist->GetXaxis()->SetTitleSize(xsize_offset.at(0));
            hist->GetXaxis()->SetTitleOffset(xsize_offset.at(1));
            hist->GetYaxis()->SetTitle(ytitle);
            hist->GetYaxis()->SetTitleSize(ysize_offset.at(0));
            hist->GetYaxis()->SetTitleOffset(ysize_offset.at(1));
        }

        void Draw()
        {
            if (cc)
            {
                cc->cd();
                hist->Draw("COLZ");
                cc->Update();
            }
        }
        void Write(TString name)
        {
            if (cc)
            {
                cc->SaveAs(name);
            }
        }

    private:
        TH2D *hist;
        TCanvas *cc;
    };
}