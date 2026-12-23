class Hists
{
private:
public:
    std::map<TString, TH1 *> hists;
    Hists() {}
    Hists(TString filename)
    {
        Hists::Load(filename);
    }

    // 添加直方图
    void addHist(const TString &histName, int nbins, double binbegin, double binend)
    {
        TH1D *hist = new TH1D(getUniqueName(histName), histName, nbins, binbegin, binend);
        hists[histName] = hist;
    }
    void addHist(const TString &histName, int nbinsX, double binbeginX, double binendX, int nbinsY, double binbeginY, double binendY)
    {
        TH2D *hist = new TH2D(getUniqueName(histName), histName, nbinsX, binbeginX, binendX, nbinsY, binbeginY, binendY);
        hists[histName] = hist;
    }
    void addHist(const TString &histName, const std::vector<double> &bins)
    {
        // bins.size() - 1 是 bin 的数量，bins.data() 获取底层数组指针
        TH1D *hist = new TH1D(getUniqueName(histName), histName, bins.size() - 1, bins.data());
        hists[histName] = hist;
    }
    void addHist(const TString &histName, const std::vector<double> &binsX, const std::vector<double> &binsY)
    {
        TH2D *hist = new TH2D(getUniqueName(histName), histName,
                              binsX.size() - 1, binsX.data(),
                              binsY.size() - 1, binsY.data());
        hists[histName] = hist;
    }

    // 如果定义了 Hists myHists;，可以直接写 myHists["h1"]->Fill(5);
    TH1 *operator[](const TString &histName)
    {
        auto it = hists.find(histName);
        if (it != hists.end())
        {
            return it->second;
        }
        else
        {
            std::cerr << "Error: Histogram not found: " << histName << std::endl;
            exit(0);
            return nullptr;
        }
    }
    // myHists.get<TH2D>("h_map")->Fill(1.2, 3.4);
    template <typename T>
    T *get(const TString &histName)
    {
        TH1 *h = (*this)[histName];
        T *h_typed = dynamic_cast<T *>(h);
        if (!h_typed)
        {
            std::cerr << "Error: Histogram '" << histName << "' cannot be cast to requested type!" << std::endl;
            exit(0);
        }
        return h_typed;
    }
    int size()
    {
        return hists.size();
    }
    TString getUniqueName(TString baseName)
    {
        int suffix = 1;
        TString uniqueName = baseName;
        while (gDirectory->Get(uniqueName))
        {
            suffix++;
            uniqueName = baseName + TString::Itoa(suffix, 10);
        }
        return uniqueName;
    }
    void list()
    {
        for (const auto &pair : hists)
        {
            const TString &histName = pair.first;
            std::cout << histName << std::endl;
        }
    }
    void Add(Hists &histIn, double scale = 1)
    {
        for (const auto &pair : hists)
        {
            const TString &histName = pair.first;
            hists[histName]->Add(histIn[histName], scale);
        }
    }
    void Add(TString root_file, double scale = 1)
    {
        Hists histIn(root_file);
        this->Add(histIn, scale);
    }
    void Scale(double scale, bool isstderr = false)
    {
        for (auto &pair : hists)
        {
            pair.second->Scale(scale);
            if (isstderr)
            {
                for (int i = 0; i < pair.second->GetNcells() + 2; i++)
                {
                    pair.second->SetBinError(i, sqrt(pair.second->GetBinContent(i)));
                }
            }
        }
    }
    void Write(const TString &filename = "output.root")
    {
        TFile file(filename, "RECREATE");
        if (!file.IsOpen())
        {
            std::cerr << "Failed to open file: " << filename << std::endl;
            return;
        }

        for (auto &pair : hists)
        {
            pair.second->Write(pair.second->GetTitle());
        }

        file.Close();
    }
    void Write(TFile *file)
    {
        file->cd();
        for (auto &pair : hists)
        {
            pair.second->Write(pair.second->GetTitle());
        }
    }
    void Load(TString filename)
    {
        // 打开ROOT文件
        TFile *file = TFile::Open(filename);
        if (!file || file->IsZombie())
        {
            std::cerr << "Error opening file: " << filename << std::endl;
            return;
        }
        TKey *key;
        TIter nextkey(file->GetListOfKeys());
        while ((key = (TKey *)nextkey()))
        {
            auto obj = key->ReadObj();
            if (auto hist = dynamic_cast<TH1 *>(obj))
            {
                hists[hist->GetTitle()] = (TH1 *)hist->Clone();
                hists[hist->GetTitle()]->SetDirectory(0);
            }
        }
        file->Close();
        delete file;
    }
    // ~Hists()
    // {
    //     for (auto &pair : hists)
    //     {
    //         delete pair.second;
    //     }
    //     hists.clear();
    // }
};