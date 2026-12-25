"""从 Merge_E1C 的 ROOT 文件画三维曲面，左虚部、右实部。依赖 numpy、uproot 和 matplotlib。

python3.8 src/draw/Draw_Complex_3D.py output/CMS_Complex_Gen_20261223_134648/rootfile/Gen_Complex_*.root --pt-cut 1
加 --html 同时生成可离线旋转的双图。交互版使用 plotly 5.24.1。
加 --quality 或 --strict 读取普通或严格筛选表，静态图和交互图只连接四角都通过的面片。
"""

import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import uproot


def read_surfaces(path, group, quality=False, strict=False):
    with uproot.open(path) as root:
        re = root[f"{group}/Re_trajectory"]
        im = root[f"{group}/Im_trajectory"]
        if any(not np.array_equal(a.edges(), b.edges()) for a, b in zip(re.axes, im.axes)):
            raise ValueError("轨迹实部和虚部的分箱不一致")
        x, y = (axis.centers().round(12) + 0.0 for axis in re.axes)
        # ROOT 的第一个下标是 Re(nu)。画图时每行固定 Im(nu)，每列固定 Re(nu)。
        # 静态图和交互图共用同一组分量名称及绘制顺序。
        surfaces = {"Im": im.values().T, "Re": re.values().T}
        if quality or strict:
            base = f"{group}/fit_keep" + ("_strict" if strict else "")
            separate = any(f"{base}_{p.lower()}" in root for p in surfaces)
            for part, z in surfaces.items():
                key = f"{base}_{part.lower()}" if separate else base
                if key not in root:
                    raise ValueError(f"ROOT 文件中缺少 {key}，请先用新版 Merge 生成拟合质量表")
                mask = root[key]
                if any(not np.array_equal(a.edges(), b.edges()) for a, b in zip(re.axes, mask.axes)):
                    raise ValueError("拟合质量表与轨迹的分箱不一致")
                surfaces[part] = np.where((mask.values().T == 1) & np.isfinite(z), z, np.nan)
            return x, y, surfaces
    if not all(np.isfinite(z).all() for z in surfaces.values()):
        raise ValueError("网格中存在缺失的拟合值，无法绘制完整曲面")
    return x, y, surfaces


def quality_mesh(x, y, z):
    # 仅传入通过的四边形，每块拆成两个三角形，避免自动三角剖分补上缺口。
    valid = np.isfinite(z)
    cells = valid[:-1, :-1] & valid[:-1, 1:] & valid[1:, :-1] & valid[1:, 1:]
    j, i = np.nonzero(cells)
    first = j * len(x) + i
    corners = first[:, None] + [0, 1, len(x) + 1, len(x)]
    vertices, indices = np.unique(corners, return_inverse=True)
    faces = indices.reshape(-1, 4)[:, [[0, 1, 2], [0, 2, 3]]].reshape(-1, 3)
    return x[vertices % len(x)], y[vertices // len(x)], vertices, faces


def draw_static(prefix, title, subtitle, x, y, surfaces, mesh=None):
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

    for center, (part, z) in zip((.26, .74), surfaces.items()):
        fig.text(center, .831, rf"$\mathrm{{{part}}}(1-\Delta_L)$",
                 size=18, ha="center", va="center")
        ax = fig.add_axes([center - .225, .118, .45, .70], projection="3d")
        ax.view_init(elev=30, azim=-135)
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
        if mesh is not None and not len(mesh[part][3]):
            ax.text2D(.5, .5, "No complete cells", transform=ax.transAxes, ha="center")
            continue
        lo, hi = np.nanmin(z), np.nanmax(z)
        floor = lo - .10 * (hi - lo)
        ax.set_zlim(floor, hi + .03 * (hi - lo))
        ax.set_zticks(np.arange(np.ceil(floor), np.floor(hi + .03 * (hi - lo)) + 1))
        style = dict(cmap="viridis", vmin=lo, vmax=hi, edgecolor=(.05, .11, .18, .15),
                     linewidth=.22, antialiased=True)
        if mesh is None:
            surface = ax.plot_surface(xx, yy, z, rstride=1, cstride=1, **style)
        else:
            vx, vy, vertices, faces = mesh[part]
            surface = ax.plot_trisurf(vx, vy, z.ravel()[vertices], triangles=faces, **style)
        ax.contour(xx, yy, z, corner_mask=False, zdir="z", offset=floor, levels=12, linewidths=.85,
                   cmap="viridis", vmin=lo, vmax=hi, alpha=.85)
        bar_ax = fig.add_axes([center - .15, .068, .30, .015])
        bar = fig.colorbar(surface, cax=bar_ax, orientation="horizontal")
        bar.outline.set_visible(False)
        bar.ax.tick_params(length=3, width=.7, labelsize=10)
    fig.savefig(prefix.with_suffix(".pdf"), metadata={"Title": title})
    fig.savefig(prefix.with_suffix(".png"), dpi=200)
    plt.close(fig)


def draw_interactive(prefix, title, subtitle, x, y, surfaces, mesh=None):
    from plotly.offline import get_plotlyjs

    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    data = dict(title=title, subtitle=subtitle, parts=list(surfaces))
    if mesh is None:
        data.update(x=x.tolist(), y=y.tolist(), z=[z.tolist() for z in surfaces.values()])
    else:
        data["meshes"] = []
        for part, z in surfaces.items():
            vx, vy, vertices, faces = mesh[part]
            other = surfaces["Re" if part == "Im" else "Im"].ravel()[vertices]
            data["meshes"].append(dict(x=vx.tolist(), y=vy.tolist(), faces=faces.T.tolist(),
                                       z=z.ravel()[vertices].tolist(),
                                       other=[f"{v:.5f}" if np.isfinite(v) else "未通过" for v in other]))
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
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--quality", action="store_true", help="按分量使用 Merge 的普通筛选")
    mode.add_argument("--strict", action="store_true", help="按分量使用 Merge 的严格筛选")
    args = parser.parse_args()
    x, y, surfaces = read_surfaces(args.root, f"{args.observable}/{args.flavor}", args.quality, args.strict)
    mesh = None
    if args.quality or args.strict:
        mesh = {part: quality_mesh(x, y, z) for part, z in surfaces.items()}
    level = args.root.stem.split("_")[0]
    flavor = {"all": "All jets", "g": "Gluon jets", "q": "Quark jets"}[args.flavor]
    title = f"{level}   /   {args.observable}   /   {flavor}"
    subtitle = f"{len(x)} × {len(y)} grid"
    if mesh is not None:
        label = "Strict fit quality" if args.strict else "Fit quality"
        counts = ", ".join(f"{p} {np.isfinite(z).sum()}" for p, z in surfaces.items())
        subtitle = f"{label}     ·     {counts} of {len(x)*len(y)} kept"
    if args.pt_cut is not None:
        subtitle = f"Particle pT ≥ {args.pt_cut:g} GeV     ·     {subtitle}"
    suffix = "_3D_strict" if args.strict else "_3D_quality" if args.quality else "_3D"
    prefix = args.output or args.root.parent.parent / "pdf" / f"{level}_{args.observable}_{args.flavor}{suffix}"
    prefix.parent.mkdir(parents=True, exist_ok=True)
    draw_static(prefix, title, subtitle, x, y, surfaces, mesh)
    if args.html:
        draw_interactive(prefix, title, subtitle, x, y, surfaces, mesh)


if __name__ == "__main__":
    main()
