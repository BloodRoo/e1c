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

// 与二维图共用 ROOT 文件里的轨迹。每页左图画实部，右图画虚部。
struct SurfacePage
{
    TString observable, flavor;
    TH2D *re, *im, *jump;
};

// 复现 Pythia_pp/analyze_q_dependence_pp.ipynb 的 notebook_region 和相位筛选。
// 只筛选绘制的面片，不改拟合、二维图或完整曲面。两个分量使用同一块区域。
class SurfaceMask final : public TCutG
{
    const SurfacePage &page;
    const double limit;

public:
    SurfaceMask(const SurfacePage &p, double phaseLimit)
        : TCutG("e1c_surface_mask"), page(p), limit(phaseLimit) {}

    bool KeepPoint(int i, int j) const
    {
        const double x = page.jump->GetXaxis()->GetBinCenter(i);
        const double y = page.jump->GetYaxis()->GetBinCenter(j);
        // 到从 (1.15, 1.2) 竖直向上的射线的距离。下端为半径 0.39 的半圆。
        const double distance = std::hypot(x - 1.15, std::min(y - 1.2, 0.));
        return distance >= 0.39 && page.jump->GetBinContent(i, j) <= limit
            && std::isfinite(page.re->GetBinContent(i, j)) && std::isfinite(page.im->GetBinContent(i, j));
    }

    Int_t IsInside(double x, double y) const override
    {
        // ROOT 的 SURF2 用左下角查询一个面片。四角都通过才连面，避免跨过缺口。
        const int i = page.jump->GetXaxis()->FindFixBin(x);
        const int j = page.jump->GetYaxis()->FindFixBin(y);
        return KeepPoint(i, j) && KeepPoint(i+1, j) && KeepPoint(i, j+1) && KeepPoint(i+1, j+1);
    }
};

inline TH1 *DrawMaskedSurface(TH2D *h)
{
    // 用独立的绘图窗口，使 ROOT 查询面片坐标时从窗口的第一格开始计数。
    const auto *x = h->GetXaxis(), *y = h->GetYaxis();
    const int x1 = x->FindFixBin(0.4), x2 = x->FindFixBin(3.);
    const int y1 = y->FindFixBin(0.),   y2 = y->FindFixBin(3.7);
    TH2D window("surface_window", ";Re(#nu);Im(#nu)",
                x2-x1+1, x->GetBinLowEdge(x1), x->GetBinUpEdge(x2),
                y2-y1+1, y->GetBinLowEdge(y1), y->GetBinUpEdge(y2));
    window.SetDirectory(nullptr);
    for (int i = x1; i <= x2; ++i)
        for (int j = y1; j <= y2; ++j)
            window.SetBinContent(i-x1+1, j-y1+1, h->GetBinContent(i, j));
    return window.DrawCopy("SURF2Z FB [e1c_surface_mask]");
}

inline void DrawSurface(TH2D *trajectory, bool masked)
{
    gPad->SetMargin(0.108, 0.201, 0.155, 0.174);
    gPad->SetTheta(masked ? 43. : 30.);
    gPad->SetPhi(masked ? -28. : 45.);

    // SURF2 按高度着色，Z 显示色标，FB 隐去前框。
    auto *view = masked ? DrawMaskedSurface(trajectory) : trajectory->DrawCopy("SURF2Z FB");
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
                           const std::vector<SurfacePage> &pages, bool masked, double phaseLimit)
{
    const TString title = masked ? "3D surface (masked)" : "3D surface";
    TLatex text;
    text.SetTextAlign(22);
    text.SetTextFont(42);
    canvas.Print(pdf + "[");
    for (std::size_t i = 0; i < pages.size(); ++i)
    {
        const auto &page = pages[i];
        canvas.Clear();
        // ROOT 通过名称查找 TCutG，必须一直保留到本页打印完毕。
        SurfaceMask mask(page, phaseLimit);
        canvas.Divide(2, 1, 0.002, 0.002);
        for (int side = 0; side < 2; ++side)
        {
            canvas.cd(side + 1);
            TH2D *h = side == 0 ? page.re : page.im;
            DrawSurface(h, masked);
            text.SetTextSize(0.042);
            text.DrawLatexNDC(0.5, 0.878, h->GetTitle());
        }
        canvas.cd();
        text.SetTextSize(0.044);
        text.DrawLatexNDC(0.5, 0.956, level + "   /   " + page.observable + "   /   "
                          + page.flavor + " jets     #font[62]{" + title + "}");
        if (masked)
        {
            text.SetTextSize(0.026);
            text.DrawLatexNDC(0.5, 0.042, "U-shaped region and phase steps above #pi/2 omitted for display only.");
        }
        // 最后一页连同书签一起写入并关闭，避免 ROOT 把末页书签重置为页码。
        const TString target = i + 1 == pages.size() ? pdf + ")" : pdf;
        canvas.Print(target, "Title:" + page.observable + "/" + page.flavor + "/" + title);
    }
    return !gSystem->AccessPathName(pdf, kReadPermission);
}
