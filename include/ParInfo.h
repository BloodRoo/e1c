class ParInfo
{
private:
    int p_Index;
    int p_TripleCharge;
    double p_Pt, p_Eta, p_Phi, p_E, p_Weight;
    TLorentzVector p_p4;
    // 内部辅助函数：确保 p4 与当前成员变量同步
    void updateP4()
    {
        p_p4.SetPtEtaPhiE(p_Pt, p_Eta, p_Phi, p_E);
    }

public:
    ParInfo(double _Pt, double _Eta, double _Phi, double _E, double _Weight, int _Charge)
        : p_Pt(_Pt), p_Eta(_Eta), p_Phi(_Phi), p_E(_E),
          p_Weight(_Weight), p_TripleCharge(_Charge), p_Index(0)
    {
        updateP4();
    }

    const TLorentzVector &P4() const { return p_p4; }

    double Pt() const { return p_Pt; }
    double Eta() const { return p_Eta; }
    double Phi() const { return p_Phi; }
    double E() const { return p_E; }
    double Px() const { return p_p4.Px(); }
    double Py() const { return p_p4.Py(); }
    double Pz() const { return p_p4.Pz(); }
    double M() const { return p_p4.M(); }
    double Weight() const { return p_Weight; }
    int Charge() const { return p_TripleCharge; }
    // void SetPt(double newPt) { p_Pt = newPt; }
    // void SetE(double newE) { p_E = newE; }
    // 修改点：在修改 Pt 或 E 后必须重新构造 p_p4
    void SetPt(double newPt)
    {
        p_Pt = newPt;
        updateP4();
    }
    void SetE(double newE)
    {
        p_E = newE;
        updateP4();
    }

    // 也可以提供一个一次性缩放的方法，减少 updateP4 的调用次数
    void Scale(double factor)
    {
        p_Pt *= factor;
        p_E *= factor;
        updateP4();
    }
};

double CalDeltaR(const ParInfo &p1, const ParInfo &p2)
{
    return p1.P4().DeltaR(p2.P4());
}
double SumPt(const std::vector<ParInfo> &Particles)
{
    TLorentzVector all_Particles(0, 0, 0, 0);
    for (const auto &Particle : Particles)
        all_Particles += Particle.P4();
    return all_Particles.Pt();
}
double SumE(const std::vector<ParInfo> &Particles)
{
    TLorentzVector all_Particles(0, 0, 0, 0);
    for (const auto &Particle : Particles)
        all_Particles += Particle.P4();
    return all_Particles.E();
}
void ScaleParticlesPtToJet(std::vector<ParInfo> &Particles, double JetPt, double ScaleFactor = -1)
{
    if (ScaleFactor < 0)
    {
        TLorentzVector sumP4(0, 0, 0, 0);
        for (const auto &Particle : Particles)
            sumP4 += Particle.P4();
        double vectorSumPt = sumP4.Pt();
        ScaleFactor = JetPt / vectorSumPt;
    }
    // 遍历并修改每一个粒子的 Pt 和 E
    for (auto &Particle : Particles)
        Particle.Scale(ScaleFactor);
}
double PtDot(const ParInfo &p1, const ParInfo &p2)
{
    const TLorentzVector &v1 = p1.P4();
    const TLorentzVector &v2 = p2.P4();

    return v1.Px() * v2.Px() + v1.Py() * v2.Py();
}
void MatchID(const std::vector<ParInfo> Particle_Gen,
             const std::vector<ParInfo> Particle_Reco,
             std::vector<int> &MatchID_Gen,
             std::vector<int> &MatchID_Reco,
             double DeltaR_cut)
{
    // 记录已被匹配的 Reco 粒子，防止重复匹配
    std::vector<int> MatchRecoPars = {};
    for (int i = 0; i < Particle_Gen.size(); i++)
    {
        int MatchingRecoParticleId = -1;
        double Best_MatchingRecoParticlePt = 7500;

        for (int ii = 0; ii < Particle_Reco.size(); ii++)
        {
            // 带电/中性不能混合匹配
            if (Particle_Gen.at(i).Charge() == 0 && Particle_Reco.at(ii).Charge() != 0)
                continue;
            if (Particle_Gen.at(i).Charge() != 0 && Particle_Reco.at(ii).Charge() == 0)
                continue;

            // 在 DeltaR 窗口内寻找 Pt 差异最小的 Reco 粒子
            if (CalDeltaR(Particle_Reco.at(ii), Particle_Gen.at(i)) < DeltaR_cut &&
                std::abs(Particle_Reco.at(ii).Pt() - Particle_Gen.at(i).Pt()) < Best_MatchingRecoParticlePt)
            {
                // 检查该 Reco 粒子是否已被其他 Gen 粒子占用
                bool Occupied = false;
                for (auto &MatchRecoPar : MatchRecoPars)
                {
                    if (ii == MatchRecoPar)
                    {
                        Occupied = true;
                        break;
                    }
                }
                if (!Occupied)
                {
                    Best_MatchingRecoParticlePt = std::abs(Particle_Reco.at(ii).Pt() - Particle_Gen.at(i).Pt());
                    MatchingRecoParticleId = ii;
                }
            }
        }
        if (MatchingRecoParticleId == -1)
        {
            // 未找到匹配的 Reco 粒子
            MatchID_Gen.push_back(-1);
            continue;
        }

        MatchRecoPars.push_back(MatchingRecoParticleId);
        MatchID_Reco.at(MatchingRecoParticleId) = i;
        MatchID_Gen.push_back(MatchingRecoParticleId);
    }
}