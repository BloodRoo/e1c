// 每个 Condor 任务运行一次本程序，只保存这批 Chunk 的喷注数、权重和、E1C 和 P1C 加权和。
// 在 e1c 根目录编译。Chunk 起止编号都包含在内，最后两个参数相同表示只处理一个 Chunk。
// source /usr/local/root/6.26.14/bin/thisroot.sh
// g++ -O3 src/CMS_Complex/E1C_Gen.cpp -o src/CMS_Complex/E1C_Gen $(root-config --cflags --libs) $(fastjet-config --cxxflags --libs)
// ./src/CMS_Complex/E1C_Gen /data/xiaoxue/data/CMS/AK4_MC_allPar/QCD_Bin-PT-15to7000_flat2022_pythia8-RunIIISummer24 Gen 0 0
// 这条命令输出 rootfile/parts/Gen_Complex_0_0.root。其他任务依次用 Gen 1 1、Gen 2 2 等。
// 各任务共用工作目录和样本名。修改筛选条件后请换一个样本名，避免混用之前的分块。
// 全部完成后，先用 hadd 合并这些文件，再用 Merge_E1C_Gen.cpp 求平均、拟合和画图。

#include "../../include/SEAL.h"
#include <TChain.h>
#include <TH3D.h>
#include <TNamed.h>
#include <TParameter.h>
#include <TSystem.h>
#include <complex>
#include <cstdlib>

using namespace std;

// 这里的分箱和类别编号与另一个程序保持一致。
// 横轴 x = Re(nu)，纵轴 y = Im(nu)。步长 0.05，包含 y = 0 这条实数线。
const int Steps = 20;                  // 每单位取 20 格，改成 40 可加密网格
const double Step = 1. / Steps;
const int NRe = 3 * Steps + 1;         // 0 到 3
const int NIm = 4 * Steps + 1;         // 0 到 4
const int NPt = 16;                    // 250, 300, ..., 1000 GeV
const double PtFirst = 250., PtWidth = 50.;

// 缩放前的 Gen 粒子 pT 下限，单位 GeV。0.0 沿用无 cut 版本，要加阈值只改这一行。
const double ParticlePtCut = 1.;

// 喷注类别 f 的四个取值。
const int all = 0;                    // 所有喷注
const int q = 1;                      // 夸克或反夸克喷注
const int g = 2;                      // 胶子喷注
const int other = 3;                  // 其余喷注

// E1C[i][j] 和 P1C[i][j] 各存一个复数。下标 i 选 nu 的实部，j 选虚部。
// 默认有 61 x 81 个 nu。例如 [28][35] 对应 nu = 1.40 + 1.75i。
// 图上的横纵坐标用 nu，粒子分数真正要取的幂是 s = nu - 1。

// main 在事件循环中逐个喷注累加下面四个数组。
// [f][b] 表示 [喷注类别][pT 箱]，例如 jetCount[g][0] 是 250 GeV 箱的胶子喷注数。
Long64_t jetCount[4][NPt] = {};
double sumWeight[4][NPt] = {};

// [f][b][i][j] 表示 [喷注类别][pT 箱][nu 实部下标][nu 虚部下标]。
// 这里保存加权和，合并所有任务后再除以总权重。
complex<double> sumE1C[4][NPt][NRe][NIm] = {};
complex<double> sumP1C[4][NPt][NRe][NIm] = {};

int main(int argc, char *argv[])
{
    // 第一步，读入文件，绑定需要的分支。
    if (argc != 5 || !TString(argv[3]).IsDigit() || !TString(argv[4]).IsDigit())
    {
        cerr << "用法  E1C_Gen 输入目录 样本名 起始Chunk 结束Chunk" << endl;
        return 1;
    }
    TString InputFile_Name = argv[1];
    TString OutputFile_Name = argv[2];
    int Chunk_Begin = atoi(argv[3]);
    int Chunk_End = atoi(argv[4]);
    if (Chunk_Begin < 0 || Chunk_End < Chunk_Begin)
    {
        cerr << "Chunk 范围无效" << endl;
        return 1;
    }

    TChain *TChain_File = new TChain("JetsAndDaughters");
    for (int i = Chunk_Begin; i <= Chunk_End; i++)
    {
        // Add 的第二个参数设为 0，让 ROOT 在这里就检查文件和树，避免漏掉整个 Chunk。
        TString input = TString::Format("%s/Chunk%d.root", InputFile_Name.Data(), i);
        if (TChain_File->Add(input, 0) == 0)
        {
            cerr << "无法读取 " << input << " 中的 JetsAndDaughters" << endl;
            delete TChain_File;
            return 1;
        }
    }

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
    TChain_File->SetBranchAddress("GeneratorWeight", &GeneratorWeight);

    // 第二步，读取事件总数，开始逐个处理事件。
    Long64_t entries = TChain_File->GetEntries();
    if (entries <= 0)
    {
        cerr << "输入样本没有可读事件" << endl;
        delete TChain_File;
        return 1;
    }
    cout << "Gen particle pT cut = " << ParticlePtCut << " GeV" << endl;
    ProcessBar Process(entries);
    std::cout << "entries: " << entries << std::endl;

    for (Long64_t k = 0; k < entries; k++)
    {
        Process.show2(k);
        if (TChain_File->GetEntry(k) <= 0)
        {
            cerr << "读取事件失败，事件编号 " << k << endl;
            delete TChain_File;
            return 1;
        }
        // 第三步，dijet selection
        // 前两个喷注都满足 30 < pT < 7500 GeV、|eta| < 2.1，且 |DeltaPhi| > 2，
        // |pT1 - pT2| / (pT1 + pT2) < 0.3。通过后再按 pT 大小区分主喷注和次主喷注。
        if (!DiJetSelection_CMS(GenJetPt, GenJetEta, GenJetPhi, GenJetEnergy, 30., 7500., 2.1))
            continue;
        int LeadingJetNum = (GenJetPt->at(0) >= GenJetPt->at(1)) ? 0 : 1;
        int SubLeadingJetNum = 1 - LeadingJetNum;
        // 沿用原来的样本判别。路径含 15to7000 时，按主喷注 pT 查询允许的权重上限。
        // 其他路径只保留 GeneratorWeight 等于 1 的事件。
        if (!InputFile_Name.Contains("15to7000") && GeneratorWeight != 1)
            continue;
        if (InputFile_Name.Contains("15to7000") && !OverWeightedEventRemoval_15to7000MC(GeneratorWeight, GenJetPt->at(LeadingJetNum)))
            continue;

        for (int jetIndex : {LeadingJetNum, SubLeadingJetNum})
        {
            // 第四步，跳过 pT 范围外的喷注，判断当前喷注属于 q、g 还是 other。
            const double jetPt_Gen = GenJetPt->at(jetIndex);
            if (jetPt_Gen < PtFirst - PtWidth / 2. || jetPt_Gen > PtFirst + (NPt - 0.5) * PtWidth)
                continue;

            // 读取当前喷注的 Soft 标签。21 为胶子，±1 到 ±5 为夸克或反夸克。
            const int partonId = GenJetPartonFlavourSoft->at(jetIndex);
            int flavor = other;
            if (partonId == 21) flavor = g;
            else if (partonId != 0 && std::abs(partonId) <= 5) flavor = q;

            // 第五步，选出当前喷注的带电和中性粒子。此处的 i 是事件中的粒子编号。
            // 用 ParticlePtCut 筛选缩放前的粒子，要求运动学量有限且能量为正。
            // E1C 和 P1C 后续都使用这一份粒子列表，分母也只用通过这些筛选的粒子。
            vector<ParInfo> Particles_CN_Gen;
            for (int i = 0; i < GenDaughterPt->size(); i++)
            {
                if (GenDaughterJetId->at(i) != jetIndex)
                    continue;
                if (ParticlePtCut > 0. && GenDaughterPt->at(i) < ParticlePtCut)
                    continue;
                if (!std::isfinite(GenDaughterPt->at(i)) || !std::isfinite(GenDaughterEta->at(i)) || !std::isfinite(GenDaughterPhi->at(i)))
                    continue;
                const double energy = GenDaughterEnergy->at(i);
                if (!(energy > 0.) || !std::isfinite(energy))
                    continue;
                ParInfo p(GenDaughterPt->at(i), GenDaughterEta->at(i), GenDaughterPhi->at(i), energy,
                          1., GenDaughterCharge->at(i));
                Particles_CN_Gen.push_back(p);
            }

            // 第六步，计算 E1C。分数 z_E = E_i / sum(E_j)，分母由筛选后的粒子能量相加得到。
            // 后面缩放粒子时能量也会改变，所以在这里先算完 E1C。
            const double sumEnergyCN_Gen = SumE(Particles_CN_Gen);
            if (!(sumEnergyCN_Gen > 0.) || !std::isfinite(sumEnergyCN_Gen))
                continue;

            // 这两张表只属于当前喷注，换下一个喷注时清零。遍历粒子后，每格存 M = sum(z^s)。
            // 令 nu 的虚部为 0，可以用以下两个点自检。
            //   nu = 1 时 s = 0，每个粒子贡献 1，E1C 和 P1C 都等于选中的粒子数。
            //   nu = 2 时 s = 1，E1C 的能量分数之和为 1，拟合斜率应接近 0。
            complex<double> E1C[NRe][NIm] = {};
            complex<double> P1C[NRe][NIm] = {};

            for (const auto &p : Particles_CN_Gen)
            {
                double z = p.E() / sumEnergyCN_Gen;
                if (z <= 0. || !std::isfinite(z))
                    continue;

                // 对当前粒子，逐个构造复数 nu，把能量分数的 s 次方加到对应的格子里。
                for (int i = 0; i < NRe; i++)
                {
                    for (int j = 0; j < NIm; j++)
                    {
                        double Re = i * Step;
                        double Im = j * Step;
                        complex<double> nu(Re, Im);
                        complex<double> s = nu - 1.0;

                        E1C[i][j] += pow(z, s);
                    }
                }
            }

            // 第七步，按与 E2C 相同的顺序处理 P1C。先按 pT 降序排列，再统一缩放。
            std::sort(Particles_CN_Gen.begin(), Particles_CN_Gen.end(), [](const ParInfo &a, const ParInfo &b)
                      { return a.Pt() > b.Pt(); });

            // include/ParInfo.h 中 SumPt 计算的是 sqrt((sum px)^2 + (sum py)^2)。
            // 它保留横向动量的方向信息，因此一般与各粒子的 pT 标量之和不同。
            const double sumPtCN_Gen = SumPt(Particles_CN_Gen);
            if (!(sumPtCN_Gen > 0.) || !std::isfinite(sumPtCN_Gen))
                continue;
            const double scaleFactor_Gen = jetPt_Gen / sumPtCN_Gen;
            ScaleParticlesPtToJet(Particles_CN_Gen, jetPt_Gen, scaleFactor_Gen);

            const double totalVectorPt_Gen = SumPt(Particles_CN_Gen);
            if (!(totalVectorPt_Gen > 0.) || !std::isfinite(totalVectorPt_Gen))
                continue;
            // 计算和存储P1C^s次方
            for (const auto &p : Particles_CN_Gen)
            {
                double z = p.Pt() / totalVectorPt_Gen;
                if (z <= 0. || !std::isfinite(z))
                    continue;
                // P1C 使用缩放后的横动量分数，nu 和 s 的取法与 E1C 相同。
                for (int i = 0; i < NRe; i++)
                {
                    for (int j = 0; j < NIm; j++)
                    {
                        double Re = i * Step;
                        double Im = j * Step;
                        complex<double> nu(Re, Im);
                        complex<double> s = nu - 1.0;

                        P1C[i][j] += pow(z, s);
                    }
                }
            }

            // 第八步，将这个喷注的两张表累加到相应的 pT 箱
            for (int b = 0; b < NPt; ++b)
            {
                double Q = PtFirst + b * PtWidth;
                if (abs(jetPt_Gen - Q) > PtWidth / 2.) continue;
                // 每个喷注给 all 和自身类别各贡献一次。all 包含 other，并独立做平均和拟合。
                for (int f : {all, flavor})
                {
                    // 每个喷注在这个类别、这个 pT 箱中只计数一次，权重也只加一次。
                    jetCount[f][b]++;
                    sumWeight[f][b] += GeneratorWeight;

                    // 右边是当前喷注的结果，左边是这个箱中所有喷注的加权和。
                    for (int i = 0; i < NRe; i++)
                    {
                        for (int j = 0; j < NIm; j++)
                        {
                            sumE1C[f][b][i][j] += GeneratorWeight * E1C[i][j];
                            sumP1C[f][b][i][j] += GeneratorWeight * P1C[i][j];
                        }
                    }
                }
            }
        }
    }

    delete TChain_File;

    // 第八步的输出。这里的数值都可以直接与其他 Chunk 相加。
    // 即使这个任务中某个箱的权重和为零，也保留它的分子，等合并后再判断。
    gSystem->mkdir("rootfile/parts", true);
    TString path = TString::Format("rootfile/parts/%s_Complex_%d_%d.root",
                                   OutputFile_Name.Data(), Chunk_Begin, Chunk_End);
    // 先写临时文件，正常关闭后再改名，避免 hadd 读到尚未写完的文件。
    TString tempPath = path + ".tmp";
    TFile output(tempPath, "RECREATE");
    if (output.IsZombie()) return 1;

    // 这三项供 hadd 之前核对单个任务的样本和 Chunk 范围。合并后的拟合只读取直方图。
    TNamed source("input_directory", InputFile_Name.Data());
    TParameter<int> firstChunk("chunk_begin", Chunk_Begin);
    TParameter<int> lastChunk("chunk_end", Chunk_End);
    source.Write();
    firstChunk.Write();
    lastChunk.Write();

    double h = Step / 2.;
    double low = PtFirst - PtWidth / 2.;
    double high = low + NPt * PtWidth;
    TString axes = ";Re(#nu);Im(#nu);p_{T,jet} [GeV]";
    TString flavorName[4] = {"all", "q", "g", "other"};

    for (int f : {all, q, g, other})
    {
        TDirectory *dir = output.mkdir(flavorName[f]);
        dir->cd();

        // E1C 和 P1C 选取同一批喷注，两者共用喷注数和权重和。
        TH1D count("jet_count", ";p_{T,jet} [GeV];Jets", NPt, low, high);
        TH1D sumW("jet_sumw", ";p_{T,jet} [GeV];Sum of weights", NPt, low, high);

        // 每个复数加权和分成实部和虚部两张图，三个轴依次为 Re(nu)、Im(nu)、pT。
        TH3D reE("Re_sumE1C", "Re(sumE1C)" + axes, NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);
        TH3D imE("Im_sumE1C", "Im(sumE1C)" + axes, NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);
        TH3D reP("Re_sumP1C", "Re(sumP1C)" + axes, NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);
        TH3D imP("Im_sumP1C", "Im(sumP1C)" + axes, NRe, -h, 3+h, NIm, -h, 4+h, NPt, low, high);

        for (int b = 0; b < NPt; b++)
        {
            count.SetBinContent(b+1, jetCount[f][b]);
            sumW.SetBinContent(b+1, sumWeight[f][b]);

            for (int i = 0; i < NRe; i++)
            {
                for (int j = 0; j < NIm; j++)
                {
                    // C++ 数组从 0 开始，ROOT 的普通 bin 从 1 开始。
                    reE.SetBinContent(i+1, j+1, b+1, sumE1C[f][b][i][j].real());
                    imE.SetBinContent(i+1, j+1, b+1, sumE1C[f][b][i][j].imag());
                    reP.SetBinContent(i+1, j+1, b+1, sumP1C[f][b][i][j].real());
                    imP.SetBinContent(i+1, j+1, b+1, sumP1C[f][b][i][j].imag());
                }
            }
        }

        count.Write();
        sumW.Write();
        reE.Write();
        imE.Write();
        reP.Write();
        imP.Write();
    }

    output.Close();
    if (output.TestBit(TFile::kWriteError) || gSystem->Rename(tempPath, path) != 0)
    {
        cerr << "分块结果写入失败 " << path << endl;
        return 1;
    }
    cout << "已写入 " << path << endl;
    return 0;
}
