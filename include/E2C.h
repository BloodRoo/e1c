std::vector<double> LinearBins(double start, double end, int bins)
{
    std::vector<double> binEdges(bins + 1);
    double step = (end - start) / bins;
    for (int i = 0; i <= bins; i++)
        binEdges[i] = start + i * step;
    return binEdges;
}

std::vector<double> LogBins(double start, double end, int bins)
{
    std::vector<double> binEdges(bins + 1);
    binEdges[0] = 0;
    double step = std::pow(end / start, 1.0 / bins);
    for (int i = 0; i <= bins - 1; i++)
        binEdges[i] = start * std::pow(step, i);
    return binEdges;
}

inline std::vector<double> LogBins_DeltaR(double start, double end, int bins,
                                          std::vector<int> skipIndices = {},
                                          std::vector<double> AddtionalBin = {})
{
    std::vector<double> binEdges_Original(bins + 1);
    binEdges_Original[0] = -100;
    binEdges_Original[1] = 0;

    double step = std::pow(end / start, 1.0 / (bins - 1));
    for (int i = 1; i <= bins - 1; i++)
        binEdges_Original[i + 1] = start * std::pow(step, i - 1);

    // 检查当前的索引 i 是否在 skipIndices 列表中
    // 如果在列表中，说明这个边界要被“删除”，从而实现前后 bin 合并
    std::vector<double> binEdges;
    for (int i = 0; i < (int)binEdges_Original.size(); i++)
        if (std::find(skipIndices.begin(), skipIndices.end(), i) == skipIndices.end())
            binEdges.push_back(binEdges_Original[i]);

    if (!AddtionalBin.empty())
        binEdges.insert(binEdges.end(), AddtionalBin.begin(), AddtionalBin.end());

    return binEdges;
}

inline std::vector<double> LogBins_EEC(double start, double end, int bins, std::vector<int> skip = {})
{
    std::vector<double> binEdges_Original(bins + 3);
    std::vector<double> binEdges = {};
    binEdges_Original[0] = 0;
    double step = std::pow(end / start, 1.0 / bins);
    for (int i = 0; i <= bins; i++)
        binEdges_Original[i + 1] = start * std::pow(step, i);
    binEdges_Original[bins + 2] = 1.1;
    for (int i = 0; i < binEdges_Original.size(); i++)
    {
        if (skip.size() == 0)
            binEdges.push_back(binEdges_Original[i]);
        else if (i <= skip.at(0) || i >= skip.at(1))
            binEdges.push_back(binEdges_Original[i]);
    }
    return binEdges;
}

int FirstBin(TH1D *TH1D_E2C, std::vector<double> E2CbinEdges)
{
    double Sum = TH1D_E2C->Integral(0, TH1D_E2C->GetNbinsX() + 1);
    if (Sum <= 0)
        return -1;
    double Part = 0;
    for (int i = 1; i <= TH1D_E2C->GetNbinsX(); ++i)
    {
        Part += TH1D_E2C->GetBinContent(i);
        if (Part / Sum > 0.1)
            return i;
    }
    return -1;
}

int LastBin(TH1D *TH1D_E2C, std::vector<double> E2CbinEdges)
{
    double Sum = TH1D_E2C->Integral(0, TH1D_E2C->GetNbinsX() + 1);
    if (Sum <= 0)
        return -1;
    double Fraction = 0;
    for (int i = TH1D_E2C->GetNbinsX(); i >= 1; --i)
    {
        Fraction += TH1D_E2C->GetBinContent(i) / Sum;
        if (Fraction > 0.05)
            return i;
    }
    return -1;
}

// std::vector<double> RootFit(TH1D *_TH1D, double xMin, double xMax)
// {
//     TH1D *h_for_fit = (TH1D *)_TH1D->Clone("h_for_fit");
//     Normalize({h_for_fit}, true, true);
//     TF1 *fconst = new TF1("fconst", "[0]", xMin, xMax);
//     fconst->SetLineColor(kRed);
//     fconst->SetLineStyle(7);                       // 虚线
//     h_for_fit->Fit(fconst, "RQ+", "", xMin, xMax); // 使用 "+" 选项保留函数
//     double constant = fconst->GetParameter(0);
//     double error = fconst->GetParError(0);
//     double chi2 = fconst->GetChisquare();
//     int ndf = fconst->GetNDF();
//     delete fconst;
//     delete h_for_fit;
//     return {constant, error};
// }

// std::vector<std::vector<double>> GetBinRange(std::vector<std::vector<double>> DeltaR2Bins, std::vector<std::vector<std::vector<double>>> E2CBins,
//                                              std::vector<double> PtBins, int ComplexBin)
// {
//     int Position = 0;
//     for (int x = 0; x < PtBins.size() - 1; x++)
//         for (int y = 0; y < E2CBins.at(x).at(0).size() - 1; y++)
//             for (int z = 0; z < DeltaR2Bins.at(x).size() - 1; z++)
//             {
//                 if (ComplexBin == Position)
//                     return {{PtBins.at(x), PtBins.at(x + 1)},
//                             {E2CBins.at(x).at(z).at(y), E2CBins.at(x).at(z).at(y + 1)},
//                             {DeltaR2Bins.at(x).at(z), DeltaR2Bins.at(x).at(z + 1)}};
//                 Position += 1;
//             }
//     return {{-1, -1}, {-1, -1}, {-1, -1}};
// }

// double GetMedian(TH1D *TH1D_E2C_inDeltaR2QQ, double RangeBegin, double RangeEnd)
// {
//     int BeginBin = TH1D_E2C_inDeltaR2QQ->FindBin(RangeBegin);
//     int EndBin = TH1D_E2C_inDeltaR2QQ->FindBin(RangeEnd);

//     double total = TH1D_E2C_inDeltaR2QQ->Integral(BeginBin, EndBin);

//     double target = total * 0.6;
//     double sum = 0;

//     for (int i = BeginBin; i <= EndBin; i++)
//     {
//         double content = TH1D_E2C_inDeltaR2QQ->GetBinContent(i);
//         if (sum + content >= target)
//         {
//             // 线性插值：假设数据在 bin 内均匀分布，以获得更准的坐标
//             double binLow = TH1D_E2C_inDeltaR2QQ->GetBinLowEdge(i);
//             double binWidth = TH1D_E2C_inDeltaR2QQ->GetBinWidth(i);
//             double fractionNeeded = (target - sum) / content;
//             return binLow + fractionNeeded * binWidth;
//         }
//         sum += content;
//     }
//     return -1;
// }

// void ThreeDToOneD(TH1D *TH1D_3N, std::vector<std::vector<double>> DeltaR2QQBins,
//                   std::vector<std::vector<std::vector<double>>> E2CBins_Vector, std::vector<double> PtBins,
//                   TFile *TFile_CMSMC_TH2D, TH1D *TH1D_pesudoData, TH1D *TH1D_result, TFile *TFile_CMSMC)
// {
//     Hists E2CHists;
//     for (int i = 0; i < PtBins.size() - 1; i++)
//     {
//         // 统一命名规则：DeltaR2_EEC_Unfold_Pt_LOW_UP
//         std::string PtSuffix = "Pt_" + std::to_string((int)PtBins.at(i)) + "_" + std::to_string((int)PtBins.at(i + 1));
//         std::string histName = "DeltaR2_EEC_Unfold_" + PtSuffix;

//         E2CHists.addHist(histName, DeltaR2QQBins.at(i));
//         E2CHists.addHist(histName + "_Unfold", DeltaR2QQBins.at(i));
//         E2CHists.get<TH1D>(histName)->Sumw2();             // 开启权重平方和记录
//         E2CHists.get<TH1D>(histName + "_Unfold")->Sumw2(); // 开启权重平方和记录
//     }
//     // 用于手动计算误差传播的 map
//     std::map<std::string, std::vector<double>> error2_sum;

//     int TotalBinNumber = 0;
//     for (int x = 0; x < PtBins.size() - 1; x++)
//         for (int z = 0; z < DeltaR2QQBins.at(x).size() - 1; z++)
//             TotalBinNumber += (E2CBins_Vector.at(x).at(z).size() - 1);
//     for (int i = 0; i < TotalBinNumber; i++)
//     {
//         std::vector<std::vector<double>> BinRange = GetBinRange(DeltaR2QQBins, E2CBins_Vector, PtBins, i);
//         //     double E2C_Mean = (BinRange.at(1).at(0) * 6 + BinRange.at(1).at(1)) / 7.0;
//         double JetPt_Mean = (BinRange.at(0).at(0) + BinRange.at(0).at(1)) / 2.0;
//         double DeltaR2_Mean = (BinRange.at(2).at(0) + BinRange.at(2).at(1)) / 2.0;
//         TString suffix = TString::Format("Pt_%d_%d", (int)BinRange.at(0).at(0), (int)BinRange.at(0).at(1));
//         TH2D *TH2D_DeltaR_EEC = (TH2D *)TFile_CMSMC_TH2D->Get("TH2D_DeltaR2QQ_E2C_Match_Reco_Charged_" + suffix);
//         TAxis *xAxis = TH2D_DeltaR_EEC->GetXaxis();
//         int nBinsX = xAxis->FindBin(DeltaR2_Mean);
//         TString projName = Form("%s_py_%d", TH2D_DeltaR_EEC->GetName(), nBinsX);
//         TH1D *h_py = TH2D_DeltaR_EEC->ProjectionY(projName, nBinsX, nBinsX);
//         double E2C_Mean = GetMedian(h_py, BinRange.at(1).at(0), BinRange.at(1).at(1));

//         int ptBinIdx = -1;
//         for (int b = 0; b < PtBins.size() - 1; ++b)
//         {
//             if (JetPt_Mean >= PtBins[b] && JetPt_Mean < PtBins[b + 1])
//             {
//                 ptBinIdx = b;
//                 break;
//             }
//         }
//         if (ptBinIdx == -1)
//             continue;

//         //     // --- 2. 确保这里的名字和上面 addHist 的完全一致 ---
//         std::string PtSuffix = "Pt_" + std::to_string((int)PtBins[ptBinIdx]) + "_" + std::to_string((int)PtBins[ptBinIdx + 1]);
//         std::string histName = "DeltaR2_EEC_Unfold_" + PtSuffix;

//         double content = TH1D_pesudoData->GetBinContent(i + 1); // ROOT bin 从 1 开始
//         double error = TH1D_pesudoData->GetBinError(i + 1);

//         double weightedContent = content * E2C_Mean;
//         double weightedError = error * E2C_Mean;

//         double content_Unfold = TH1D_result->GetBinContent(i + 1); // ROOT bin 从 1 开始
//         double error_Unfold = TH1D_result->GetBinError(i + 1);
//         // if (content_Unfold < 0)
//         // {
//         //     content_Unfold = 0;
//         //     error_Unfold = 0;
//         // }
//         double weightedContent_Unfold = content_Unfold * E2C_Mean;
//         double weightedError_Unfold = error_Unfold * E2C_Mean;

//         TH1D *h = E2CHists.get<TH1D>(histName);
//         h->Fill(DeltaR2_Mean, weightedContent);

//         TH1D *h_Unfold = E2CHists.get<TH1D>(histName + "_Unfold");
//         h_Unfold->Fill(DeltaR2_Mean, weightedContent_Unfold);

//         // 记录误差平方和
//         int targetBin = h->FindBin(DeltaR2_Mean);
//         if (error2_sum[histName].empty())
//             error2_sum[histName].assign(h->GetNbinsX() + 2, 0.0);
//         error2_sum[histName][targetBin] += (weightedError * weightedError);

//         int targetBin_Unfold = h_Unfold->FindBin(DeltaR2_Mean);
//         if (error2_sum[histName + "_Unfold"].empty())
//             error2_sum[histName + "_Unfold"].assign(h_Unfold->GetNbinsX() + 2, 0.0);
//         error2_sum[histName + "_Unfold"][targetBin_Unfold] += (weightedError_Unfold * weightedError_Unfold);
//     }

//     // --- 3. 修正误差并绘图 ---
//     for (int i = 0; i < PtBins.size() - 1; i++)
//     {
//         std::string PtSuffix = "Pt_" + std::to_string((int)PtBins.at(i)) + "_" + std::to_string((int)PtBins.at(i + 1));
//         std::string histName = "DeltaR2_EEC_Unfold_" + PtSuffix;

//         TH1D *h = E2CHists.get<TH1D>(histName);
//         TH1D *h_Unfold = E2CHists.get<TH1D>(histName + "_Unfold");

//         // 将手动计算的正确误差设置到直方图中
//         for (int b = 1; b <= h->GetNbinsX(); b++)
//         {
//             if (error2_sum[histName + "_Unfold"].size() > b)
//             {
//                 h->SetBinError(b, std::sqrt(error2_sum[histName][b]));
//                 h_Unfold->SetBinError(b, std::sqrt(error2_sum[histName + "_Unfold"][b]));
//             }
//         }
//         TH1D *TH1D_Gen_Inclusive = (TH1D *)TFile_CMSMC->Get(TString::Format("DeltaR2QQ_E2C_Inclusive_Gen_Charged_Pt%d_%d",
//                                                                             (int)PtBins.at(i), (int)PtBins.at(i + 1)));
//         // test(TString::Format("DeltaR2QQ_E2C_Inclusive_Gen_Charged_Pt%d_%d", (int)PtBins.at(i), (int)PtBins.at(i + 1)));
//         std::vector<TH1D *> TH1Ds_to_plot = {TH1D_Gen_Inclusive, h, h_Unfold};
//         // test("TH1D_Gen_Inclusive", TH1D_Gen_Inclusive->Integral());

//         // 进行常数拟合
//         TH1D *h_for_fit = (TH1D *)h_Unfold->Clone("h_for_fit");
//         // TH1D *h_for_fit = (TH1D *)TH1D_Gen_Inclusive->Clone("h_for_fit");
//         Normalize({h_for_fit}, true, true);

//         // 2. 执行拟合
//         TF1 *fconst = new TF1("fconst", "[0]", 0.01469, 0.21948);
//         fconst->SetLineColor(kRed);
//         fconst->SetLineStyle(7);                             // 虚线
//         h_for_fit->Fit(fconst, "RQ+", "", 0.01469, 0.21948); // 使用 "+" 选项保留函数

//         // 3. 提取结果
//         double constant = fconst->GetParameter(0);
//         double error = fconst->GetParError(0);
//         double chi2 = fconst->GetChisquare();
//         int ndf = fconst->GetNDF();

//         plot_function_ratio(TH1Ds_to_plot, "3N_" + TString(PtSuffix) + "_gen", {"3N", "1N->3N", "1N->3N(Unfold)"},
//                             {TString(PtSuffix), TString::Format("constant: %f", constant), TString::Format("error: %f", error)},
//                             1, "#DeltaR^{2}QQ", "E2C",
//                             {0.6, 1.3}, {0.01469, 1}, {}, true, false, true, true, {}, {}, {{constant}, {error}});
//     }
//     E2CHists.hists.clear();
// }

// ===================================================================
//  PtBins: Jet Pt 分箱边界
// ===================================================================
inline std::vector<double> GetPtBins()
{
    // return {30, 60,100, 140, 200, 270, 370, 520, 720, 1000, 20000};
    // return {50, 70, 100, 140, 200, 270, 370, 520, 720, 1000};
    return {60, 82, 106, 179, 257, 330, 418, 485, 529, 577, 640, 7000};
}

// // ===================================================================
// //  DeltaR2QQBins: DeltaR2QQ 分箱边界
// // ===================================================================
// inline std::vector<std::vector<double>> GetDeltaR2QQBins()
// {
//     // 做过Pt scale之后的DeltaR2QQ分箱，合并之后的（测试过了，修改了crossection也是这样）
//     std::vector<std::vector<double>> DeltaR2QQBins = {LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5),
//                                                       LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3}),
//                                                       LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3, 5}), LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3, 5}),
//                                                       LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3, 5}), LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3, 5}),
//                                                       LogBins_DeltaR2QQ(0.01469, 0.21948, 5, {3, 5})};

//     // std::vector<std::vector<double>> DeltaR2QQBins = {LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5),
//     //                                                   LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5),
//     //                                                   LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5),
//     //                                                   LogBins_DeltaR2QQ(0.01469, 0.21948, 5), LogBins_DeltaR2QQ(0.01469, 0.21948, 5),
//     //                                                   LogBins_DeltaR2QQ(0.01469, 0.21948, 5)};

//     // // 用没有PtScale之下的DeltaR2QQ的能量权重分布
//     // std::vector<std::vector<double>> DeltaR2QQBins = {LogBins_DeltaR2QQ(0.0116, 0.31624, 5), LogBins_DeltaR2QQ(0.0116, 0.31624, 5),
//     //                                                   LogBins_DeltaR2QQ(0.0116, 0.31624, 5), LogBins_DeltaR2QQ(0.0116, 0.31624, 5),
//     //                                                   LogBins_DeltaR2QQ(0.0116, 0.31624, 5), LogBins_DeltaR2QQ(0.0116, 0.31624, 5),
//     //                                                   LogBins_DeltaR2QQ(0.0116, 0.31624, 5), LogBins_DeltaR2QQ(0.0116, 0.31624, 5),
//     //                                                   LogBins_DeltaR2QQ(0.0116, 0.31624, 5)};
//     // // 专门用来做测试的
//     // std::vector<std::vector<double>> DeltaR2QQBins = {LogBins_DeltaR2QQ1(1e-3, 4, 250), LogBins_DeltaR2QQ1(1e-3, 4, 250),
//     //                                                   LogBins_DeltaR2QQ1(1e-3, 4, 250), LogBins_DeltaR2QQ1(1e-3, 4, 250),
//     //                                                   LogBins_DeltaR2QQ1(1e-3, 4, 250), LogBins_DeltaR2QQ1(1e-3, 4, 250),
//     //                                                   LogBins_DeltaR2QQ1(1e-3, 4, 250), LogBins_DeltaR2QQ1(1e-3, 4, 250),
//     //                                                   LogBins_DeltaR2QQ1(1e-3, 4, 250)};
//     // return LogBins_DeltaR2QQ(0.01469, 0.21948, 5);
//     return DeltaR2QQBins;
//     // return {-100, 0, 1e-2, 2e-2, 4e-2, 7e-2, 1.5e-1, 3e-1, 5e-1, 1, 1e10};
// }

// // ===================================================================
// //  GetE2CBins_Vector: 组装三维分箱向量
// //  E2CBins_Vector[PtIdx][DeltaR2QQIdx][E2CBinIdx]
// //  每个 Pt 区间内有 10 个 DeltaR2QQ bin，每个对应一个 E2C 对数分箱
// // ===================================================================
// inline std::vector<std::vector<std::vector<double>>> GetE2CBins_Vector()
// {
//     std::vector<double> E2CBins_Log = LogBins_EEC1(1e-7, 1 + 1e-9, 500);

//     // Pt 30-100 GeV: E2C 范围从 ~1e-7 到 ~1e-1

//     /*
//     最新版有DeltaR2QQ没有合并的能量权重分布
// // ---------- Pt_30_60 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_30_60_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(453), 6), LogBins_EEC(E2CBins_Log.at(337), E2CBins_Log.at(437), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(340), E2CBins_Log.at(439), 6), LogBins_EEC(E2CBins_Log.at(342), E2CBins_Log.at(439), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(343), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(344), E2CBins_Log.at(440), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(439), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(333), E2CBins_Log.at(421), 6), LogBins_EEC(E2CBins_Log.at(313), E2CBins_Log.at(393), 6)}; //

// // ---------- Pt_60_100 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_60_100_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(445), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(432), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(318), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(319), E2CBins_Log.at(435), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(323), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(325), E2CBins_Log.at(436), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(327), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(329), E2CBins_Log.at(436), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(415), 6), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(384), 6)}; //

// // ---------- Pt_100_140 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_100_140_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(263), E2CBins_Log.at(438), 6), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(429), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(431), 6), LogBins_EEC(E2CBins_Log.at(302), E2CBins_Log.at(432), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(305), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(308), E2CBins_Log.at(433), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(311), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(434), 6),
//                                                                   LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(411), 6), LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(375), 6)}; //

//                                                                   // ---------- Pt_140_200 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_140_200_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(244), E2CBins_Log.at(432), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(429), 6, {0, 3}),
//                                                                   LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(430), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(431), 6, {0, 3}),
//                                                                   LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(431), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(297), E2CBins_Log.at(432), 6, {0, 3}),
//                                                                   LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(433), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(307), E2CBins_Log.at(433), 6, {0, 3}),
//                                                                   LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(409), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(257), E2CBins_Log.at(368), 6, {0, 3})}; //

//                                                                   // ---------- Pt_200_270 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_200_270_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(226), E2CBins_Log.at(428), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(429), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(429), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(430), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(286), E2CBins_Log.at(431), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(288), E2CBins_Log.at(431), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(299), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(243), E2CBins_Log.at(362), 6, {0, 4})}; //

//                                                                   // ---------- Pt_270_370 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_270_370_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(211), E2CBins_Log.at(425), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(429), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(279), E2CBins_Log.at(430), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(431), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(282), E2CBins_Log.at(431), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(229), E2CBins_Log.at(357), 6, {0, 4})}; //

//                                                                   // ---------- Pt_370_520 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_370_520_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(194), E2CBins_Log.at(421), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(430), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(431), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(431), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(432), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(286), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(215), E2CBins_Log.at(351), 6, {0, 4})}; //

//                                                                   // ---------- Pt_520_720 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_520_720_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(178), E2CBins_Log.at(418), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(432), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(281), E2CBins_Log.at(434), 6, {0, 4}),
//                                                                   LogBins_EEC(E2CBins_Log.at(268), E2CBins_Log.at(409), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(200), E2CBins_Log.at(346), 6, {0, 4})}; //

//                                                                   // ---------- Pt_720_1000 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_720_1000_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(163), E2CBins_Log.at(417), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}),
//                                                                   LogBins_EEC(E2CBins_Log.at(269), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(269), E2CBins_Log.at(434), 6, {0, 5}),
//                                                                   LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(435), 6, {0, 5}),
//                                                                   LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(277), E2CBins_Log.at(435), 6, {0, 5}),
//                                                                   LogBins_EEC(E2CBins_Log.at(264), E2CBins_Log.at(410), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(187), E2CBins_Log.at(341), 6, {0, 5})}; //
//     */

//     // 最新版有DeltaR2QQ合并的能量权重分布
//     // ---------- Pt_30_60 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_30_60_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(453), 6), LogBins_EEC(E2CBins_Log.at(337), E2CBins_Log.at(437), 6),
//                                                                    LogBins_EEC(E2CBins_Log.at(340), E2CBins_Log.at(439), 6), LogBins_EEC(E2CBins_Log.at(342), E2CBins_Log.at(439), 6),
//                                                                    LogBins_EEC(E2CBins_Log.at(343), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(344), E2CBins_Log.at(440), 6),
//                                                                    LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(439), 6),
//                                                                    LogBins_EEC(E2CBins_Log.at(333), E2CBins_Log.at(421), 6), LogBins_EEC(E2CBins_Log.at(313), E2CBins_Log.at(393), 6)}; //

//     // ---------- Pt_60_100 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_60_100_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(445), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(432), 6),
//                                                                     LogBins_EEC(E2CBins_Log.at(318), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(319), E2CBins_Log.at(435), 6),
//                                                                     LogBins_EEC(E2CBins_Log.at(323), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(325), E2CBins_Log.at(436), 6),
//                                                                     LogBins_EEC(E2CBins_Log.at(327), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(329), E2CBins_Log.at(436), 6),
//                                                                     LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(415), 6), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(384), 6)}; //

//     // ---------- Pt_100_140 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_100_140_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(263), E2CBins_Log.at(438), 6), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(429), 6),
//                                                                      LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(431), 6), LogBins_EEC(E2CBins_Log.at(302), E2CBins_Log.at(432), 6),
//                                                                      LogBins_EEC(E2CBins_Log.at(305), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(308), E2CBins_Log.at(433), 6),
//                                                                      LogBins_EEC(E2CBins_Log.at(311), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(434), 6),
//                                                                      LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(411), 6), LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(375), 6)}; //

//     // ---------- Pt_140_200 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_140_200_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(244), E2CBins_Log.at(432), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(429), 6, {0, 3}),
//                                                                      LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(430), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(431), 6, {0, 3}),
//                                                                      LogBins_EEC(E2CBins_Log.at(297), E2CBins_Log.at(432), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(433), 6, {0, 3}),
//                                                                      LogBins_EEC(E2CBins_Log.at(307), E2CBins_Log.at(433), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(409), 6, {0, 3}),
//                                                                      LogBins_EEC(E2CBins_Log.at(257), E2CBins_Log.at(368), 6, {0, 3})}; //

//     // ---------- Pt_200_270 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_200_270_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(226), E2CBins_Log.at(428), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(429), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(431), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(299), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(243), E2CBins_Log.at(362), 6, {0, 4})}; //

//     // ---------- Pt_270_370 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_270_370_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(211), E2CBins_Log.at(425), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(429), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(279), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(281), E2CBins_Log.at(431), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(229), E2CBins_Log.at(357), 6, {0, 4})}; //

//     // ---------- Pt_370_520 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_370_520_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(194), E2CBins_Log.at(421), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(430), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(432), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(286), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(408), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(215), E2CBins_Log.at(351), 6, {0, 4})}; //

//     // ---------- Pt_520_720 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_520_720_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(178), E2CBins_Log.at(418), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(432), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(281), E2CBins_Log.at(434), 6, {0, 4}),
//                                                                      LogBins_EEC(E2CBins_Log.at(268), E2CBins_Log.at(409), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(200), E2CBins_Log.at(346), 6, {0, 4})}; //

//     // ---------- Pt_720_1000 汇总 ----------
//     std::vector<std::vector<double>> E2CBins_Pt_720_1000_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(163), E2CBins_Log.at(417), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}),
//                                                                       LogBins_EEC(E2CBins_Log.at(269), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}),
//                                                                       LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(277), E2CBins_Log.at(435), 6, {0, 5}),
//                                                                       LogBins_EEC(E2CBins_Log.at(264), E2CBins_Log.at(410), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(187), E2CBins_Log.at(341), 6, {0, 5})}; //

//     /*
// // 用没有PtScale之下的DeltaR2QQ的能量权重分布
// // ---------- Pt_30_60 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_30_60_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(453), 6), LogBins_EEC(E2CBins_Log.at(337), E2CBins_Log.at(436), 6),
//  LogBins_EEC(E2CBins_Log.at(340), E2CBins_Log.at(439), 6), LogBins_EEC(E2CBins_Log.at(343), E2CBins_Log.at(439), 6),
//  LogBins_EEC(E2CBins_Log.at(344), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6),
//  LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(438), 6),
//  LogBins_EEC(E2CBins_Log.at(331), E2CBins_Log.at(419), 6), LogBins_EEC(E2CBins_Log.at(310), E2CBins_Log.at(388), 6)}; //

// // ---------- Pt_60_100 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_60_100_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(445), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(432), 6),
//   LogBins_EEC(E2CBins_Log.at(318), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(321), E2CBins_Log.at(435), 6),
//   LogBins_EEC(E2CBins_Log.at(324), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(327), E2CBins_Log.at(436), 6),
//   LogBins_EEC(E2CBins_Log.at(328), E2CBins_Log.at(437), 6), LogBins_EEC(E2CBins_Log.at(329), E2CBins_Log.at(435), 6),
//   LogBins_EEC(E2CBins_Log.at(313), E2CBins_Log.at(413), 6), LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(381), 6)}; //

// // ---------- Pt_100_140 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_100_140_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(263), E2CBins_Log.at(438), 6), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(429), 6),
//    LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(431), 6), LogBins_EEC(E2CBins_Log.at(303), E2CBins_Log.at(432), 6),
//    LogBins_EEC(E2CBins_Log.at(307), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(311), E2CBins_Log.at(434), 6),
//    LogBins_EEC(E2CBins_Log.at(314), E2CBins_Log.at(435), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(434), 6),
//    LogBins_EEC(E2CBins_Log.at(298), E2CBins_Log.at(409), 6), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(373), 6)}; //

// // ---------- Pt_140_200 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_140_200_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(244), E2CBins_Log.at(432), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(429), 6, {0, 3}),
//    LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(430), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(431), 6, {0, 3}),
//    LogBins_EEC(E2CBins_Log.at(296), E2CBins_Log.at(432), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(432), 6, {0, 3}),
//    LogBins_EEC(E2CBins_Log.at(304), E2CBins_Log.at(434), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(308), E2CBins_Log.at(433), 6, {0, 3}),
//    LogBins_EEC(E2CBins_Log.at(289), E2CBins_Log.at(407), 6, {0, 3}), LogBins_EEC(E2CBins_Log.at(256), E2CBins_Log.at(366), 6, {0, 3})}; //

// // ---------- Pt_200_270 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_200_270_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(226), E2CBins_Log.at(428), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(429), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(429), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(430), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(431), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(290), E2CBins_Log.at(432), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(433), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(282), E2CBins_Log.at(406), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(242), E2CBins_Log.at(360), 6, {0, 4})}; //

// // ---------- Pt_270_370 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_270_370_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(211), E2CBins_Log.at(425), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(429), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(431), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(281), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(432), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(288), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(433), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(406), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(229), E2CBins_Log.at(355), 6, {0, 4})}; //

// // ---------- Pt_370_520 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_370_520_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(194), E2CBins_Log.at(421), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(431), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(430), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(431), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(432), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(282), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(288), E2CBins_Log.at(433), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(406), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(214), E2CBins_Log.at(350), 6, {0, 4})}; //

// // ---------- Pt_520_720 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_520_720_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(178), E2CBins_Log.at(419), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(432), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(432), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(433), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(277), E2CBins_Log.at(434), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(283), E2CBins_Log.at(434), 6, {0, 4}),
//    LogBins_EEC(E2CBins_Log.at(266), E2CBins_Log.at(407), 6, {0, 4}), LogBins_EEC(E2CBins_Log.at(200), E2CBins_Log.at(345), 6, {0, 4})}; //

// // ---------- Pt_720_1000 汇总 ----------
// std::vector<std::vector<double>> E2CBins_Pt_720_1000_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(163), E2CBins_Log.at(416), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}),
//     LogBins_EEC(E2CBins_Log.at(269), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}),
//     LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(435), 6, {0, 5}),
//     LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(435), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(435), 6, {0, 5}),
//     LogBins_EEC(E2CBins_Log.at(262), E2CBins_Log.at(408), 6, {0, 5}), LogBins_EEC(E2CBins_Log.at(186), E2CBins_Log.at(340), 6, {0, 5})}; //
// */

//     // // ---------- Pt_30_60 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_30_60_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(315), E2CBins_Log.at(453), 6), LogBins_EEC(E2CBins_Log.at(337), E2CBins_Log.at(436), 6),
//     //                                                                    LogBins_EEC(E2CBins_Log.at(340), E2CBins_Log.at(439), 6), LogBins_EEC(E2CBins_Log.at(343), E2CBins_Log.at(439), 6),
//     //                                                                    LogBins_EEC(E2CBins_Log.at(344), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6),
//     //                                                                    LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(440), 6), LogBins_EEC(E2CBins_Log.at(345), E2CBins_Log.at(438), 6),
//     //                                                                    LogBins_EEC(E2CBins_Log.at(331), E2CBins_Log.at(419), 6), LogBins_EEC(E2CBins_Log.at(310), E2CBins_Log.at(388), 6)}; //

//     //     // ---------- Pt_60_100 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_60_100_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(445), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(432), 6),
//     //                                                                     LogBins_EEC(E2CBins_Log.at(318), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(321), E2CBins_Log.at(435), 6),
//     //                                                                     LogBins_EEC(E2CBins_Log.at(324), E2CBins_Log.at(436), 6), LogBins_EEC(E2CBins_Log.at(327), E2CBins_Log.at(436), 6),
//     //                                                                     LogBins_EEC(E2CBins_Log.at(328), E2CBins_Log.at(437), 6), LogBins_EEC(E2CBins_Log.at(329), E2CBins_Log.at(435), 6),
//     //                                                                     LogBins_EEC(E2CBins_Log.at(313), E2CBins_Log.at(413), 6), LogBins_EEC(E2CBins_Log.at(291), E2CBins_Log.at(381), 6)}; //

//     //     // ---------- Pt_100_140 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_100_140_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(263), E2CBins_Log.at(438), 6), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(429), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(431), 6), LogBins_EEC(E2CBins_Log.at(303), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(307), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(311), E2CBins_Log.at(434), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(314), E2CBins_Log.at(435), 6), LogBins_EEC(E2CBins_Log.at(316), E2CBins_Log.at(434), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(298), E2CBins_Log.at(409), 6), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(373), 6)}; //

//     //     // ---------- Pt_140_200 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_140_200_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(244), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(429), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(292), E2CBins_Log.at(430), 6), LogBins_EEC(E2CBins_Log.at(293), E2CBins_Log.at(431), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(296), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(300), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(304), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(308), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(289), E2CBins_Log.at(407), 6), LogBins_EEC(E2CBins_Log.at(256), E2CBins_Log.at(366), 6)}; //

//     //     // ---------- Pt_200_270 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_200_270_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(226), E2CBins_Log.at(428), 6), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(429), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(429), 6), LogBins_EEC(E2CBins_Log.at(285), E2CBins_Log.at(430), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(287), E2CBins_Log.at(431), 6), LogBins_EEC(E2CBins_Log.at(290), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(301), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(282), E2CBins_Log.at(406), 6), LogBins_EEC(E2CBins_Log.at(242), E2CBins_Log.at(360), 6)}; //

//     //     // ---------- Pt_270_370 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_270_370_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(211), E2CBins_Log.at(425), 6), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(429), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(430), 6), LogBins_EEC(E2CBins_Log.at(280), E2CBins_Log.at(431), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(281), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(284), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(288), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(295), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(406), 6), LogBins_EEC(E2CBins_Log.at(229), E2CBins_Log.at(355), 6)}; //

//     //     // ---------- Pt_370_520 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_370_520_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(194), E2CBins_Log.at(421), 6), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(431), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(430), 6), LogBins_EEC(E2CBins_Log.at(275), E2CBins_Log.at(431), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(276), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(282), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(288), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(406), 6), LogBins_EEC(E2CBins_Log.at(214), E2CBins_Log.at(350), 6)}; //

//     //     // ---------- Pt_520_720 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_520_720_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(178), E2CBins_Log.at(419), 6), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(432), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(432), 6), LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(272), E2CBins_Log.at(433), 6), LogBins_EEC(E2CBins_Log.at(274), E2CBins_Log.at(433), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(277), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(283), E2CBins_Log.at(434), 6),
//     //                                                                      LogBins_EEC(E2CBins_Log.at(266), E2CBins_Log.at(407), 6), LogBins_EEC(E2CBins_Log.at(200), E2CBins_Log.at(345), 6)}; //

//     //     // ---------- Pt_720_1000 汇总 ----------
//     //     std::vector<std::vector<double>> E2CBins_Pt_720_1000_DeltaR2QQ = {LogBins_EEC(E2CBins_Log.at(163), E2CBins_Log.at(416), 6), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6),
//     //                                                                       LogBins_EEC(E2CBins_Log.at(269), E2CBins_Log.at(435), 6), LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6),
//     //                                                                       LogBins_EEC(E2CBins_Log.at(270), E2CBins_Log.at(434), 6), LogBins_EEC(E2CBins_Log.at(271), E2CBins_Log.at(435), 6),
//     //                                                                       LogBins_EEC(E2CBins_Log.at(273), E2CBins_Log.at(435), 6), LogBins_EEC(E2CBins_Log.at(278), E2CBins_Log.at(435), 6),
//     //                                                                       LogBins_EEC(E2CBins_Log.at(262), E2CBins_Log.at(408), 6), LogBins_EEC(E2CBins_Log.at(186), E2CBins_Log.at(340), 6)}; //

//     /*
//     std::vector<std::vector<double>> E2CBins_Pt30_100_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(56), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(61), E2CBins_Log.at(84), 6),
//         LogBins_EEC(E2CBins_Log.at(61), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(61), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(62), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(62), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(62), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(62), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(62), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(61), E2CBins_Log.at(82), 6)};

//     // Pt 100-140 GeV
//     std::vector<std::vector<double>> E2CBins_Pt100_140_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(53), E2CBins_Log.at(84), 6),
//         LogBins_EEC(E2CBins_Log.at(53), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(53), E2CBins_Log.at(84), 6),
//         LogBins_EEC(E2CBins_Log.at(53), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(53), E2CBins_Log.at(84), 6),
//         LogBins_EEC(E2CBins_Log.at(54), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(54), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(55), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(54), E2CBins_Log.at(82), 6)};

//     // Pt 140-200 GeV
//     std::vector<std::vector<double>> E2CBins_Pt140_200_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(42), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6),
//         LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(85), 6), LogBins_EEC(E2CBins_Log.at(52), E2CBins_Log.at(85), 6)};

//     // Pt 200-270 GeV
//     std::vector<std::vector<double>> E2CBins_Pt200_270_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(39), E2CBins_Log.at(83), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(86), 6), LogBins_EEC(E2CBins_Log.at(50), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(51), E2CBins_Log.at(86), 6), LogBins_EEC(E2CBins_Log.at(50), E2CBins_Log.at(83), 6)};

//     // Pt 270-370 GeV
//     std::vector<std::vector<double>> E2CBins_Pt270_370_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(35), E2CBins_Log.at(83), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(86), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(86), 6),
//         LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(83), 6)};

//     // Pt 370-520 GeV
//     std::vector<std::vector<double>> E2CBins_Pt370_520_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(31), E2CBins_Log.at(83), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(84), 6)};

//     // Pt 520-720 GeV
//     std::vector<std::vector<double>> E2CBins_Pt520_720_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(27), E2CBins_Log.at(83), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(48), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(84), 6)};

//     // Pt 720-1000 GeV
//     std::vector<std::vector<double>> E2CBins_Pt720_1000_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(23), E2CBins_Log.at(83), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(85), 6)};

//     // Pt 1000-20000 GeV
//     std::vector<std::vector<double>> E2CBins_Pt1000_20000_DeltaRQQ = {
//         LogBins_EEC(E2CBins_Log.at(19), E2CBins_Log.at(84), 6), LogBins_EEC(E2CBins_Log.at(49), E2CBins_Log.at(87), 6),
//         LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(88), 6),
//         LogBins_EEC(E2CBins_Log.at(47), E2CBins_Log.at(87), 6), LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(88), 6),
//         LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(88), 6), LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(88), 6),
//         LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(88), 6), LogBins_EEC(E2CBins_Log.at(46), E2CBins_Log.at(85), 6)};
//     */

//     return {E2CBins_Pt_30_60_DeltaR2QQ, E2CBins_Pt_60_100_DeltaR2QQ, E2CBins_Pt_100_140_DeltaR2QQ,
//             E2CBins_Pt_140_200_DeltaR2QQ, E2CBins_Pt_200_270_DeltaR2QQ, E2CBins_Pt_270_370_DeltaR2QQ,
//             E2CBins_Pt_370_520_DeltaR2QQ, E2CBins_Pt_520_720_DeltaR2QQ, E2CBins_Pt_720_1000_DeltaR2QQ};
// }