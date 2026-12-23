"""从 Merge_E1C 的 ROOT 文件画实部、虚部曲面。依赖 numpy、uproot 和 matplotlib。

python3.8 src/draw/Draw_Complex_3D.py output/CMS_Complex_Gen_20261223_134648/rootfile/Gen_Complex_*.root --pt-cut 1
加 --html 同时生成可离线旋转的双图。交互版使用 plotly 5.24.1。
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot


def read_surfaces(path, group):
    with uproot.open(path) as root:
        re = root[f"{group}/Re_trajectory"]
        im = root[f"{group}/Im_trajectory"]
        if any(not np.array_equal(a.edges(), b.edges()) for a, b in zip(re.axes, im.axes)):
            raise ValueError("轨迹实部和虚部的分箱不一致")
        x, y = (axis.centers().round(12) + 0.0 for axis in re.axes)
        # ROOT 的第一个下标是 Re(nu)。画图时每行固定 Im(nu)，每列固定 Re(nu)。
        surfaces = (re.values().T, im.values().T)
    if not np.isfinite(surfaces).all():
        raise ValueError("网格中存在缺失的拟合值，无法绘制完整曲面")
    return x, y, surfaces


def draw_static(prefix, title, subtitle, x, y, surfaces):
    xx, yy = np.meshgrid(x, y)
    ink, dim = "#132f45", "#465f72"
    plt.rcParams.update({"pdf.fonttype": 42, "font.size": 11, "text.color": ink,
                         "axes.labelcolor": ink, "axes.edgecolor": "#91a6b3",
                         "xtick.color": dim, "ytick.color": dim, "axes.labelsize": 14})
    fig = plt.figure(figsize=(14, 7.6))
    fig.text(.045, .933, title, size=21, weight="semibold", va="center")
    fig.text(.955, .933, subtitle.replace("pT", "$p_T$"), size=12, color=dim, ha="right", va="center")
    fig.add_artist(plt.Line2D([.045, .955], [.876, .876], transform=fig.transFigure,
                              lw=.9, color="#ccd9e0"))

    for center, part, z in zip((.26, .74), ("Re", "Im"), surfaces):
        fig.text(center, .831, rf"$\mathrm{{{part}}}(1-\Delta_L)$",
                 size=18, ha="center", va="center")
        ax = fig.add_axes([center - .225, .118, .45, .70], projection="3d")
        ax.view_init(elev=29, azim=-137)
        ax.set_proj_type("ortho")
        ax.set_box_aspect((3, 4, 2.65), zoom=1.04)
        for axis in (ax.xaxis, ax.yaxis, ax.zaxis):
            axis.set_pane_color((.968, .978, .985, 1))
            axis._axinfo["grid"].update(color="#cfdae2", linewidth=.55)
        ax.tick_params(labelsize=10, pad=2)
        ax.set_xlabel(r"$\mathrm{Re}(\nu)$", labelpad=7)
        ax.set_ylabel(r"$\mathrm{Im}(\nu)$", labelpad=10)
        ax.set(xlim=(x[0], x[-1]), ylim=(y[0], y[-1]))
        ax.set_xticks(np.arange(0, 3.1, .5))
        ax.set_yticks(np.arange(0, 4.1, .5))
        lo, hi = z.min(), z.max()
        floor = lo - .10 * (hi - lo)
        ax.set_zlim(floor, hi + .03 * (hi - lo))
        ax.set_zticks(np.arange(np.ceil(floor), np.floor(hi + .03 * (hi - lo)) + 1))
        # 每个网格点都作为曲面顶点，包括相位差较大的点。底面等高线帮助辨认被遮挡的谷底。
        surface = ax.plot_surface(xx, yy, z, rstride=1, cstride=1, cmap="viridis",
                                  vmin=lo, vmax=hi, edgecolor=(.05, .11, .18, .15),
                                  linewidth=.22, antialiased=True)
        ax.contour(xx, yy, z, zdir="z", offset=floor, levels=12, linewidths=.85,
                   cmap="viridis", vmin=lo, vmax=hi, alpha=.85)
        bar_ax = fig.add_axes([center - .15, .068, .30, .015])
        bar = fig.colorbar(surface, cax=bar_ax, orientation="horizontal")
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=3, width=.7, labelsize=10)
    fig.savefig(prefix.with_suffix(".pdf"), metadata={"Title": title})
    fig.savefig(prefix.with_suffix(".png"), dpi=200)
    plt.close(fig)


def draw_interactive(prefix, title, subtitle, x, y, surfaces):
    from plotly.offline import get_plotlyjs

    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    data = dict(title=title, subtitle=subtitle, x=x.tolist(), y=y.tolist(),
                z=[z.tolist() for z in surfaces])
    payload = json.dumps(data, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    page = template.replace("SURFACE_DATA", payload).replace("PLOTLY_LIBRARY", get_plotlyjs())
    prefix.with_suffix(".html").write_text(page, encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--observable", choices=("P1C", "E1C"), default="P1C")
    parser.add_argument("--flavor", choices=("all", "q", "g"), default="g")
    parser.add_argument("--pt-cut", type=float, help="图中标注的粒子 pT 下限，单位 GeV")
    parser.add_argument("--output", type=Path, help="输出文件前缀")
    parser.add_argument("--html", action="store_true", help="额外输出可交互的 HTML")
    args = parser.parse_args()
    x, y, surfaces = read_surfaces(args.root, f"{args.observable}/{args.flavor}")
    level = args.root.stem.split("_")[0]
    flavor = {"all": "All jets", "g": "Gluon jets", "q": "Quark jets"}[args.flavor]
    title = f"{level}   /   {args.observable}   /   {flavor}"
    subtitle = f"{len(x)} × {len(y)} grid"
    if args.pt_cut is not None:
        subtitle = f"Particle pT ≥ {args.pt_cut:g} GeV     ·     {subtitle}"
    prefix = args.output or args.root.parent.parent / "pdf" / f"{level}_{args.observable}_{args.flavor}_3D"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    draw_static(prefix, title, subtitle, x, y, surfaces)
    if args.html:
        draw_interactive(prefix, title, subtitle, x, y, surfaces)


if __name__ == "__main__":
    main()
