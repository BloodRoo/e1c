#pragma once

#include <TCanvas.h>
#include <TCutG.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TPad.h>
#include <TPave.h>
#include <TString.h>
#include <TSystem.h>
#include <algorithm>
#include <cmath>
#include <vector>

enum class SurfaceMode { Full, Region, Quality, Strict };

struct ComponentMasks
{
    TH2D *re, *im;
};

// 与二维图共用 ROOT 文件里的轨迹。三维图左侧画虚部，右侧画实部。
struct SurfacePage
{
    TString observable, flavor;
    TH2D *re, *im, *jump;
    ComponentMasks keep, strictKeep;

    ComponentMasks Masks(SurfaceMode mode) const
    {
        if (mode == SurfaceMode::Quality) return keep;
        if (mode == SurfaceMode::Strict) return strictKeep;
        return {nullptr, nullptr};
    }

    TString QualityLabel(SurfaceMode mode) const
    {
        const auto masks = Masks(mode);
        return TString(masks.re->GetTitle()) + Form("   /   Kept: Re %.0f, Im %.0f of %d",
            masks.re->Integral(), masks.im->Integral(), re->GetNbinsX() * re->GetNbinsY());
    }
};

// 两个分量各自检查四角，另一个分量的缺口不影响本面片。
class SurfaceMask final : public TCutG
{
    const SurfacePage &page;
    const TH2D *trajectory, *keep;
    const SurfaceMode mode;
    const double limit;

public:
    SurfaceMask(const SurfacePage &p, TH2D *h, SurfaceMode m, double phaseLimit)
        : TCutG(h == p.re ? "e1c_mask_re" : "e1c_mask_im"), page(p), trajectory(h),
          keep(h == p.re ? p.Masks(m).re : p.Masks(m).im), mode(m), limit(phaseLimit) {}

    bool KeepPoint(int i, int j) const
    {
        if (i < 1 || i > trajectory->GetNbinsX() || j < 1 || j > trajectory->GetNbinsY()
            || !std::isfinite(trajectory->GetBinContent(i, j)))
            return false;
        if (mode == SurfaceMode::Full) return true;
        if (mode != SurfaceMode::Region) return keep->GetBinContent(i, j) == 1.;
        // Region 复现 Pythia_pp 笔记本的 notebook_region 和相位筛选。
        const double x = page.jump->GetXaxis()->GetBinCenter(i);
        const double y = page.jump->GetYaxis()->GetBinCenter(j);
        // 到从 (1.15, 1.2) 竖直向上的射线的距离。下端为半径 0.39 的半圆。
        const double distance = std::hypot(x - 1.15, std::min(y - 1.2, 0.));
        return distance >= 0.39 && page.jump->GetBinContent(i, j) <= limit;
    }

    Int_t IsInside(double x, double y) const override
    {
        // ROOT 的 SURF2 用左下角查询一个面片。四角都通过才连面，避免跨过缺口。
        const int i = page.jump->GetXaxis()->FindFixBin(x);
        const int j = page.jump->GetYaxis()->FindFixBin(y);
        return KeepPoint(i, j) && KeepPoint(i+1, j) && KeepPoint(i, j+1) && KeepPoint(i+1, j+1);
    }
};

inline TH1 *DrawMaskedSurface(TH2D *h, SurfaceMode mode, const SurfaceMask &mask)
{
    // 用独立的绘图窗口，使 ROOT 查询面片坐标时从窗口的第一格开始计数。
    const auto *x = h->GetXaxis(), *y = h->GetYaxis();
    const bool quality = mode != SurfaceMode::Region;
    const int x1 = quality ? 1 : x->FindFixBin(0.4), x2 = x->GetNbins();
    const int y1 = 1, y2 = quality ? y->GetNbins() : y->FindFixBin(3.7);
    TH2D window("surface_window", ";Re(#nu);Im(#nu)",
                x2-x1+1, x->GetBinLowEdge(x1), x->GetBinUpEdge(x2),
                y2-y1+1, y->GetBinLowEdge(y1), y->GetBinUpEdge(y2));
    window.SetDirectory(nullptr);
    double lo = INFINITY, hi = -INFINITY;
    for (int i = x1; i <= x2; ++i)
        for (int j = y1; j <= y2; ++j)
        {
            if (quality && !mask.KeepPoint(i, j)) continue;
            const double z = h->GetBinContent(i, j);
            window.SetBinContent(i-x1+1, j-y1+1, z);
            lo = std::min(lo, z);
            hi = std::max(hi, z);
        }
    // 被挖掉的极值和空格的默认零值都不应影响色标。
    if (quality)
    {
        if (lo > hi) return nullptr;
        window.SetMinimum(lo == hi ? lo - 0.01 : lo);
        window.SetMaximum(lo == hi ? hi + 0.01 : hi);
    }
    return window.DrawCopy(Form("SURF2Z FB [%s]", mask.GetName()));
}

inline void DrawSurface(TH2D *trajectory, SurfaceMode mode, const SurfaceMask &mask)
{
    gPad->SetMargin(0.108, 0.201, 0.155, 0.174);
    // 三种曲面共用同一视角，底面左轴为 Im(nu)，右轴为 Re(nu)。
    gPad->SetTheta(30.);
    gPad->SetPhi(45.);

    // SURF2 按高度着色，Z 显示色标，FB 隐去前框。
    auto *view = mode == SurfaceMode::Full ? trajectory->DrawCopy("SURF2Z FB")
                                          : DrawMaskedSurface(trajectory, mode, mask);
    if (!view)
    {
        TLatex label;
        label.SetTextAlign(22);
        label.DrawLatexNDC(0.5, 0.5, "No fits passed");
        return;
    }
    view->SetContour(72);  // ROOT 的曲面色阶数须小于 100
    for (auto *axis : {view->GetXaxis(), view->GetYaxis()})
    {
        axis->CenterTitle();
        axis->SetTitleOffset(1.75);
        axis->SetNdivisions(505);
    }
    view->GetZaxis()->SetNdivisions(505);

    // ROOT 首次绘制后才创建色标。将其向右移，避免压住 Re(nu) 的末端刻度。
    gPad->Update();
    auto *bar = dynamic_cast<TPave *>(view->GetListOfFunctions()->FindObject("palette"));
    if (bar)
    {
        bar->SetX1NDC(0.852);
        bar->SetX2NDC(0.890);
        bar->SetY1NDC(0.195);
        bar->SetY2NDC(0.785);
        gPad->Modified();
    }
}

inline bool DrawSurfacePdf(TCanvas &canvas, const TString &pdf, const TString &level,
                           const std::vector<SurfacePage> &pages, SurfaceMode mode, double phaseLimit)
{
    const TString title = mode == SurfaceMode::Strict ? "3D surface (strict fit quality)" :
                          mode == SurfaceMode::Quality ? "3D surface (fit quality)" :
                          mode == SurfaceMode::Region ? "3D surface (masked)" : "3D surface";
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextFont(42);
    canvas.Print(pdf + "[");
    for (std::size_t i = 0; i < pages.size(); ++i)
    {
        const auto &page = pages[i];
        canvas.Clear();
        // ROOT 通过名称查找 TCutG，必须一直保留到本页打印完毕。
        SurfaceMask imMask(page, page.im, mode, phaseLimit);
        SurfaceMask reMask(page, page.re, mode, phaseLimit);
        canvas.Divide(2, 1, 0.002, 0.002);
        for (int side = 0; side < 2; ++side)
        {
            canvas.cd(side + 1);
            TH2D *h = side == 0 ? page.im : page.re;
            DrawSurface(h, mode, side == 0 ? imMask : reMask);
            text.SetTextSize(0.042);
            text.DrawLatexNDC(0.5, 0.878, h->GetTitle());
        }
        canvas.cd();
        text.SetTextSize(0.044);
        text.DrawLatexNDC(0.5, 0.956, level + "   /   " + page.observable + "   /   "
                          + page.flavor + " jets     #font[62]{" + title + "}");
        if (mode != SurfaceMode::Full)
        {
            text.SetTextSize(0.026);
            const TString note = mode == SurfaceMode::Region ?
                TString("U-shaped region and phase steps above #pi/2 omitted for display only.") :
                page.QualityLabel(mode);
            text.DrawLatexNDC(0.5, 0.042, note);
        }
        // 最后一页连同书签一起写入并关闭，避免 ROOT 把末页书签重置为页码。
        const TString target = i + 1 == pages.size() ? pdf + ")" : pdf;
        canvas.Print(target, "Title:" + page.observable + "/" + page.flavor + "/" + title);
    }
    return !gSystem->AccessPathName(pdf, kReadPermission);
}
