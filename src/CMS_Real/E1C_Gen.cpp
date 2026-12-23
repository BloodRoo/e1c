#include <TSystem.h>
#include <TNamed.h>
#include "../../include/SEAL.h"

int main(int argc, char *argv[])
{
    TString InputFile_Name = argv[1];
    TString OutputFile_Name = argv[2];
    int Chunk_Begin = atoi(argv[3]);
    int Chunk_End = atoi(argv[4]);

    TChain *TChain_File = new TChain("JetsAndDaughters");
    for (int i = Chunk_Begin; i <= Chunk_End; ++i)
        TChain_File->Add(TString::Format(InputFile_Name + "/Chunk%d.root", i));

    // --- Gen 粒子和喷注 ---
    vector<double> *GenDaughterPt = nullptr;
    vector<double> *GenDaughterEta = nullptr;
    vector<double> *GenDaughterPhi = nullptr;
    vector<double> *GenDaughterEnergy = nullptr;
    vector<int> *GenDaughterCharge = nullptr;
    vector<int> *GenDaughterJetId = nullptr;
    vector<double> *GenJetPt = nullptr;
    vector<double> *GenJetEta = nullptr;
    vector<double> *GenJetPhi = nullptr;
    vector<double> *GenJetEnergy = nullptr;
    vector<int> *GenJetPartonFlavourSoft = nullptr;

    // --- Reco 粒子和喷注 ---
    vector<double> *RecoDaughterEnergy = nullptr;
    vector<int> *RecoDaughterJetId = nullptr;
    vector<double> *RecoJetPt = nullptr;
    vector<double> *RecoJetEta = nullptr;

    double GeneratorWeight = 0.;
    TChain_File->SetBranchAddress("GenDaughterPt", &GenDaughterPt);
    TChain_File->SetBranchAddress("GenDaughterEta", &GenDaughterEta);
    TChain_File->SetBranchAddress("GenDaughterPhi", &GenDaughterPhi);
    TChain_File->SetBranchAddress("GenDaughterEnergy", &GenDaughterEnergy);
    TChain_File->SetBranchAddress("GenDaughterCharge", &GenDaughterCharge);
    TChain_File->SetBranchAddress("GenDaughterJetId", &GenDaughterJetId);
    TChain_File->SetBranchAddress("GenJetPt", &GenJetPt);
    TChain_File->SetBranchAddress("GenJetEta", &GenJetEta);
    TChain_File->SetBranchAddress("GenJetPhi", &GenJetPhi);
    TChain_File->SetBranchAddress("GenJetEnergy", &GenJetEnergy);
    TChain_File->SetBranchAddress("GenJetPartonFlavourSoft", &GenJetPartonFlavourSoft);

    TChain_File->SetBranchAddress("RecoDaughterEnergy", &RecoDaughterEnergy);
    TChain_File->SetBranchAddress("RecoDaughterJetId", &RecoDaughterJetId);
    TChain_File->SetBranchAddress("RecoJetPt", &RecoJetPt);
    TChain_File->SetBranchAddress("RecoJetEta", &RecoJetEta);
    TChain_File->SetBranchAddress("GeneratorWeight", &GeneratorWeight);

    // ========== 3. 设置喷注选择、pT 分箱和要扫描的指数 s ==========
    const double ptcut_min = 30., ptcut_max = 7500., etacut = 2.1;
    // pT 箱中心为 250、300、…、1000 GeV。双喷注选择仍单独由 ptcut_min 控制。
    constexpr double JetPtFitMin = 250., JetPtFitMax = 1000., JetPtBinWidth = 50.;
    constexpr int NJetPtBins = static_cast<int>((JetPtFitMax - JetPtFitMin) / JetPtBinWidth) + 1;
    constexpr double JetPtHalfWidth = JetPtBinWidth / 2;
    constexpr double JetPtMin = JetPtFitMin - JetPtHalfWidth;
    constexpr double JetPtMax = JetPtFitMax + JetPtHalfWidth;
    const int NExponentBins = 300;
    const double ExponentMin = -1., ExponentMax = 2.;
    const double ExponentStep = (ExponentMax - ExponentMin) / (NExponentBins - 1);
    double Exponent[NExponentBins];
    for (int i = 0; i < NExponentBins; i++)
        Exponent[i] = ExponentMin + i * ExponentStep;

    // E1C 和 P1C 使用同一批喷注，共用喷注数和权重和，分别累加两种测量值。
    struct FlavorHists
    {
        TString flavor;
        TH1D *jetCount = nullptr;
        TH1D *jetSumW = nullptr;
        double weightedSumE1C[NJetPtBins][NExponentBins] = {};
        double weightedSumP1C[NJetPtBins][NExponentBins] = {};
    };
    FlavorHists groups[] = {{"all"}, {"q"}, {"g"}, {"other"}};
    Hists JetHists;
    for (auto &group : groups)
    {
        const TString countName = "jet_count_gen_" + group.flavor;
        const TString sumwName = "jet_sumw_gen_" + group.flavor;
        JetHists.addHist(countName, NJetPtBins, JetPtMin, JetPtMax);
        JetHists.addHist(sumwName, NJetPtBins, JetPtMin, JetPtMax);
        group.jetCount = JetHists.get<TH1D>(countName);
        group.jetSumW = JetHists.get<TH1D>(sumwName);
        group.jetCount->SetTitle(countName + ";p_{T,jet} [GeV];Jets");
        group.jetSumW->SetTitle(sumwName + ";p_{T,jet} [GeV];Sum of weights");
    }

    Long64_t skippedEnergies = 0;
    int entries = TChain_File->GetEntries();
    // entries = 100;  // 测试用，限制事件数
    ProcessBar Process(entries);
    std::cout << "entries: " << entries << std::endl;

    for (int k = 0; k < entries; k++)
    {
        Process.show2(k);
        TChain_File->GetEntry(k);

        if (!DiJetSelection_CMS(GenJetPt, GenJetEta, GenJetPhi, GenJetEnergy, ptcut_min, ptcut_max, etacut))
            continue;
        int LeadingJetNum = (GenJetPt->at(0) >= GenJetPt->at(1)) ? 0 : 1;
        int SubLeadingJetNum = 1 - LeadingJetNum;
        if (!InputFile_Name.Contains("15to7000") && GeneratorWeight != 1)
            continue;
        if (InputFile_Name.Contains("15to7000") && !OverWeightedEventRemoval_15to7000MC(GeneratorWeight, GenJetPt->at(LeadingJetNum)))
            continue;

        for (int jetIndex : {LeadingJetNum, SubLeadingJetNum})
        {
            const double jetPt_Gen = GenJetPt->at(jetIndex);
            if (jetPt_Gen < JetPtMin || jetPt_Gen > JetPtMax)
                continue;

            const int partonId = GenJetPartonFlavourSoft->at(jetIndex);
            TString flavor = "other";
            if (partonId == 21)
                flavor = "g";
            else if (partonId != 0 && std::abs(partonId) <= 5)
                flavor = "q";

            // ---------- 收集当前 Gen 喷注中的带电和中性粒子，缩放前要求 pT >= 1 GeV ----------
            vector<ParInfo> Particles_CN_Gen;
            for (int i = 0; i < GenDaughterPt->size(); i++)
            {
                if (GenDaughterJetId->at(i) != jetIndex)
                    continue;
                // if (GenDaughterPt->at(i) < 1. )
                    // continue;
                if (!std::isfinite(GenDaughterPt->at(i)) || !std::isfinite(GenDaughterEta->at(i)) || !std::isfinite(GenDaughterPhi->at(i)))
                    continue;
                const double energy = GenDaughterEnergy->at(i);
                if (!(energy > 0.) || !std::isfinite(energy))
                {
                    ++skippedEnergies;
                    continue;
                }
                ParInfo p(GenDaughterPt->at(i), GenDaughterEta->at(i), GenDaughterPhi->at(i), energy,
                          1., GenDaughterCharge->at(i));
                Particles_CN_Gen.push_back(p);
            }

            // ---------- E1C 用缩放前的粒子能量，分母为通过筛选的粒子能量之和 ----------
            const double sumEnergyCN_Gen = SumE(Particles_CN_Gen);
            if (!(sumEnergyCN_Gen > 0.) || !std::isfinite(sumEnergyCN_Gen))
                continue;

            double E1C_SingleJet_Gen_CN[NExponentBins] = {};
            for (const auto &Particle_CN_Gen : Particles_CN_Gen)
            {
                const double z = Particle_CN_Gen.E() / sumEnergyCN_Gen;
                if (!(z > 0.) || !std::isfinite(z))
                    continue;
                for (int i = 0; i < NExponentBins; i++)
                    E1C_SingleJet_Gen_CN[i] += pow(z, Exponent[i]);
            }

            // ---------- 和 E2C 一样，按 pT 排序，再将粒子的矢量和缩放到 GenJetPt ----------
            std::sort(Particles_CN_Gen.begin(), Particles_CN_Gen.end(), [](const ParInfo &a, const ParInfo &b)
                      { return a.Pt() > b.Pt(); });

            // SumPt 先加所有粒子的 px、py，再取模长。
            const double sumPtCN_Gen = SumPt(Particles_CN_Gen);
            if (!(sumPtCN_Gen > 0.) || !std::isfinite(sumPtCN_Gen))
                continue;
            const double scaleFactor_Gen = jetPt_Gen / sumPtCN_Gen;
            ScaleParticlesPtToJet(Particles_CN_Gen, jetPt_Gen, scaleFactor_Gen);

            // ---------- 计算 P1C(s) = Σ_i (pT_i / totalVectorPt_Gen)^s ----------
            // 分子和分母都使用缩放后的粒子，totalVectorPt_Gen 应等于 jetPt_Gen。
            const double totalVectorPt_Gen = SumPt(Particles_CN_Gen);
            if (!(totalVectorPt_Gen > 0.) || !std::isfinite(totalVectorPt_Gen))
                continue;

            double P1C_SingleJet_Gen_CN[NExponentBins] = {};
            for (const auto &Particle_CN_Gen : Particles_CN_Gen)
            {
                const double z = Particle_CN_Gen.Pt() / totalVectorPt_Gen;
                if (!(z > 0.) || !std::isfinite(z))
                    continue;
                for (int i = 0; i < NExponentBins; i++)
                    P1C_SingleJet_Gen_CN[i] += pow(z, Exponent[i]);
            }

            // 与 private pp 相同，独立判断每个闭区间 [Q - 25, Q + 25]。
            // 恰好在公共边界的喷注对相邻两个窗口各贡献一次。
            for (int b = 0; b < NJetPtBins; ++b)
            {
                const double Q = JetPtFitMin + b * JetPtBinWidth;
                if (jetPt_Gen < Q - JetPtHalfWidth || jetPt_Gen > Q + JetPtHalfWidth)
                    continue;

                // ROOT 的 Fill 不包含右端点，填图时仅把该端点向本箱内移一个浮点间隔。
                const double fillPt = jetPt_Gen == Q + JetPtHalfWidth ? std::nextafter(jetPt_Gen, Q) : jetPt_Gen;
                // 两种测量同时填入 all 和 q、g、other 中匹配的一组，喷注只计数一次。
                for (auto &group : groups)
                {
                    if (group.flavor != "all" && group.flavor != flavor)
                        continue;
                    group.jetCount->Fill(fillPt);
                    group.jetSumW->Fill(fillPt, GeneratorWeight);
                    for (int i = 0; i < NExponentBins; ++i)
                    {
                        group.weightedSumE1C[b][i] += GeneratorWeight * E1C_SingleJet_Gen_CN[i];
                        group.weightedSumP1C[b][i] += GeneratorWeight * P1C_SingleJet_Gen_CN[i];
                    }
                }
            }
        }
    }

    if (skippedEnergies > 0)
        std::cerr << "Skipped nonpositive/nonfinite Gen daughter energies: " << skippedEnergies << std::endl;

    // 逐个指数写出点集，避免同时在内存中保留所有拟合图。
    TString FullOutputFile_Name = TString::Format("rootfile/" + OutputFile_Name + "_%d_%d.root", Chunk_Begin, Chunk_End);
    gSystem->mkdir(gSystem->DirName(FullOutputFile_Name), true);
    TFile *rootfile = TFile::Open(FullOutputFile_Name, "RECREATE");
    if (!rootfile || rootfile->IsZombie())
    {
        std::cerr << "无法创建 ROOT 文件 " << FullOutputFile_Name << std::endl;
        return 1;
    }

    TNamed tagInfo("flavour_source", "Gen soft q/g tags");
    rootfile->WriteObject(&tagInfo, tagInfo.GetName());

    // ROOT 文件中分 E1C 和 P1C 两个目录，目录内沿用相同的对象名。
    for (TString observable : {"E1C", "P1C"})
    {
        TDirectory *resultDir = rootfile->mkdir(observable);
        TDirectory *fitDir = resultDir->mkdir("fit_gen");
        for (auto &group : groups)
        {
            TDirectory *flavorDir = fitDir->mkdir(group.flavor);
            TDirectory *rawDir = flavorDir->mkdir("raw");
            TDirectory *logDir = flavorDir->mkdir("log");

            // 各自用本组的加权和计算 F(s,pT)，权重和为零的箱在拟合时跳过。
            const auto &weightedSum = (observable == "E1C") ? group.weightedSumE1C : group.weightedSumP1C;
            const TString meanName = "F_gen_" + group.flavor;
            const TString axisF = "F_{" + observable + "}(s,p_{T,jet})";
            TH2D meanF(meanName, meanName + ";p_{T,jet} [GeV];s;" + axisF,
                       NJetPtBins, JetPtMin, JetPtMax,
                       NExponentBins, ExponentMin - ExponentStep / 2, ExponentMax + ExponentStep / 2);
            meanF.SetDirectory(nullptr);
            for (int b = 0; b < NJetPtBins; ++b)
            {
                const double sumW = group.jetSumW->GetBinContent(b + 1);
                for (int i = 0; i < NExponentBins; ++i)
                {
                    const double mean = sumW != 0. ? weightedSum[b][i] / sumW : NAN;
                    meanF.SetBinContent(b + 1, i + 1, mean);
                    meanF.SetBinError(b + 1, i + 1, 0.);
                }
            }

            // 固定 s，分别拟合 E1C 和 P1C 的 log F = log C + c(s) × log Q。
            TGraph slopeGraph, trajectory;
            const TString title = "Gen " + observable + " " + group.flavor;
            slopeGraph.SetNameTitle("slope_gen_" + group.flavor, title + ";s;c(s)");
            trajectory.SetNameTitle("trajectory_gen_" + group.flavor, title + ";#nu;1 - #Delta_{L}^{jet}");
            for (int i = 0; i < NExponentBins; ++i)
            {
                const double s = Exponent[i];
                const double nu = s + 1.;
                E1CFitPoints points;
                TH1D *slice = meanF.ProjectionX("F_gen_slice_" + group.flavor, i + 1, i + 1);
                const double slope = RootFit_E1C(slice, JetPtFitMin, JetPtFitMax, &points);
                delete slice;

                // 例如 E1C/fit_gen/all/log/nu_0.000000 和 P1C/fit_gen/all/log/nu_0.000000。
                const TString name = TString::Format("nu_%.6f", nu);
                const TString fitTitle = title + TString::Format("  #nu = %.6f, s = %.6f", nu, s);
                points.raw.SetNameTitle(name, fitTitle + ";p_{T,jet} [GeV];" + axisF);
                points.logLog.SetNameTitle(name, fitTitle + ";ln(p_{T,jet}/GeV);ln " + axisF);
                for (TGraph *graph : {&points.raw, &points.logLog})
                {
                    graph->SetMarkerStyle(20);
                    graph->SetMarkerColor(kBlue + 2);
                    graph->SetMarkerSize(1.);
                }
                rawDir->WriteObject(&points.raw, name);
                logDir->WriteObject(&points.logLog, name);

                if (!std::isfinite(slope))
                    continue;
                slopeGraph.AddPoint(s, slope);
                trajectory.AddPoint(nu, nu + slope);
            }

            resultDir->WriteObject(group.jetCount, group.jetCount->GetName());
            resultDir->WriteObject(group.jetSumW, group.jetSumW->GetName());
            resultDir->WriteObject(&meanF, meanF.GetName());
            resultDir->WriteObject(&slopeGraph, slopeGraph.GetName());
            resultDir->WriteObject(&trajectory, trajectory.GetName());
        }
    }
    rootfile->Close();

    for (auto &pair : JetHists.hists)
        delete pair.second;
    JetHists.hists.clear();
    delete rootfile;
    delete TChain_File;
    std::cout << "--------------------RootFile Generate Successfully!--------------------" << std::endl;
    return 0;
}
// ./src/CMS_Real/E1C_Gen /data/xiaoxue/data/CMS/AK4_MC_allPar/QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24 QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24 0 5
