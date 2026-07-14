#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import os
from pathlib import Path

os.environ.setdefault("MPLCONFIGDIR", "/tmp/matplotlib_config")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.backends.backend_pdf import PdfPages


BASE_DIR = Path(__file__).resolve().parent
DEFAULT_Q_VALUES = np.arange(250, 1001, 50, dtype=float)
DEFAULT_GRID_SHAPE = (200, 200)
DEFAULT_NORMALIZATION = 1.0e5
PLOT_RE_RANGE = (0.4, 3.0)
PLOT_IM_RANGE = (0.0, 3.7)
FIXED_RE_SLICE_SPEC = (0.4, 3.0, 0.2)
FIXED_IM_SLICE_SPEC = (0.0, 3.6, 0.3)


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Extract e+e- Q-dependence slope exponent following analyze_data.nb."
    )
    parser.add_argument("--base-dir", type=Path, default=BASE_DIR)
    parser.add_argument("--output-dir", type=Path, default=None)
    parser.add_argument("--normalization", type=float, default=DEFAULT_NORMALIZATION)
    parser.add_argument("--grid-size", type=int, default=200)
    parser.add_argument("--sample-grid", type=int, default=20)
    parser.add_argument("--skip-fit-pdf", action="store_true")
    return parser.parse_args()


def load_complex_matrix(path: Path, normalize: float = 1.0, grid_size: int = 200) -> np.ndarray:
    raw = np.loadtxt(path, dtype=float)
    if raw.shape != (grid_size, 2 * grid_size):
        raise ValueError(f"{path} has shape {raw.shape}, expected {(grid_size, 2 * grid_size)}")
    pairs = raw.reshape(grid_size, grid_size, 2)
    return (pairs[:, :, 0] + 1j * pairs[:, :, 1]) / normalize


def load_inputs(base_dir: Path, q_values: np.ndarray, normalization: float, grid_size: int):
    s_grid = load_complex_matrix(base_dir / "exponent_list.dat", grid_size=grid_size)
    values = []
    for q in q_values.astype(int):
        path = base_dir / "data_eec" / f"{q}GeV_quark_hadron_100000events_16_lin.dat"
        values.append(load_complex_matrix(path, normalize=normalization, grid_size=grid_size))
    return s_grid, np.stack(values, axis=0)


def fix_im_mathematica(phase: np.ndarray, threshold: float = np.pi / 2):
    """Vectorized equivalent of analyze_data.nb fixIm on the imaginary log part."""
    out = phase.copy()
    corrections = np.zeros(phase.shape[1:], dtype=np.int16)
    signed_corrections = np.zeros(phase.shape[1:], dtype=np.int16)
    for iq in range(1, phase.shape[0]):
        delta = out[iq] - out[iq - 1]
        high = delta > threshold
        low = (~high) & (delta < -threshold)
        out[iq, high] -= 2 * np.pi
        out[iq, low] += 2 * np.pi
        corrections += high | low
        signed_corrections -= high.astype(np.int16)
        signed_corrections += low.astype(np.int16)
    return out, corrections, signed_corrections


def fit_log_slope(q_values: np.ndarray, values: np.ndarray):
    if np.any(values == 0):
        raise ValueError("Complex log is undefined for zero-valued matrix entries")

    log_q = np.log(q_values)
    phase, corrections, signed_corrections = fix_im_mathematica(np.angle(values))
    log_values = np.log(np.abs(values)) + 1j * phase

    x = log_q - log_q.mean()
    y = log_values - log_values.mean(axis=0)
    slope = np.tensordot(x, y, axes=(0, 0)) / np.dot(x, x)
    intercept = log_values.mean(axis=0) - slope * log_q.mean()
    fitted = intercept[None, :, :] + slope[None, :, :] * log_q[:, None, None]
    residual = log_values - fitted

    rss = np.sum(np.abs(residual) ** 2, axis=0)
    tss = np.sum(np.abs(log_values - log_values.mean(axis=0)) ** 2, axis=0)
    r2 = 1.0 - np.divide(rss, tss, out=np.full_like(rss, np.nan), where=tss > 0)
    fit_rms = np.sqrt(np.mean(np.abs(residual) ** 2, axis=0))
    max_resid = np.max(np.abs(residual), axis=0)
    return slope, intercept, fitted, log_values, residual, fit_rms, max_resid, r2, corrections, signed_corrections


def notebook_region(nu_grid: np.ndarray) -> np.ndarray:
    x = nu_grid.real
    y = nu_grid.imag
    region = ((np.abs(x - 1.15) >= 0.39) | (y <= 1.2)) & (
        np.sqrt((x - 1.15) ** 2 + (y - 1.2) ** 2) >= 0.39
    )
    region &= (x >= PLOT_RE_RANGE[0]) & (x <= PLOT_RE_RANGE[1])
    region &= (y >= PLOT_IM_RANGE[0]) & (y <= PLOT_IM_RANGE[1])
    return region


def write_csv(
    path: Path,
    s_grid: np.ndarray,
    slope: np.ndarray,
    one_minus_delta_l: np.ndarray,
    fit_rms: np.ndarray,
    max_resid: np.ndarray,
    r2: np.ndarray,
    corrections: np.ndarray,
    signed_corrections: np.ndarray,
) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(
            [
                "row",
                "col",
                "s_real",
                "s_imag",
                "nu_real",
                "nu_imag",
                "slope_real",
                "slope_imag",
                "one_minus_deltaL_real",
                "one_minus_deltaL_imag",
                "fit_rms",
                "max_residual",
                "r2",
                "branch_corrections",
                "signed_branch_corrections",
            ]
        )
        for row in range(s_grid.shape[0]):
            for col in range(s_grid.shape[1]):
                s = s_grid[row, col]
                nu = s + 1.0
                gamma = slope[row, col]
                delta = one_minus_delta_l[row, col]
                writer.writerow(
                    [
                        row + 1,
                        col + 1,
                        f"{s.real:.12g}",
                        f"{s.imag:.12g}",
                        f"{nu.real:.12g}",
                        f"{nu.imag:.12g}",
                        f"{gamma.real:.12g}",
                        f"{gamma.imag:.12g}",
                        f"{delta.real:.12g}",
                        f"{delta.imag:.12g}",
                        f"{fit_rms[row, col]:.12g}",
                        f"{max_resid[row, col]:.12g}",
                        f"{r2[row, col]:.12g}",
                        int(corrections[row, col]),
                        int(signed_corrections[row, col]),
                    ]
                )


def plot_surface(path: Path, nu_grid: np.ndarray, quantity: np.ndarray, z_label: str, zlim=None) -> None:
    mask = notebook_region(nu_grid)
    z = np.where(mask, quantity, np.nan)
    fig = plt.figure(figsize=(8.2, 5.8), constrained_layout=True)
    ax = fig.add_subplot(111, projection="3d")
    kwargs = {}
    if zlim is not None:
        kwargs = {"vmin": zlim[0], "vmax": zlim[1]}
    surf = ax.plot_surface(
        nu_grid.real,
        nu_grid.imag,
        z,
        rstride=2,
        cstride=2,
        cmap="viridis",
        linewidth=0,
        antialiased=True,
        **kwargs,
    )
    ax.set_xlabel(r"$\mathrm{Re}(\nu)$")
    ax.set_ylabel(r"$\mathrm{Im}(\nu)$")
    ax.set_zlabel(z_label)
    ax.set_xlim(*PLOT_RE_RANGE)
    ax.set_ylim(*PLOT_IM_RANGE)
    if zlim is not None:
        ax.set_zlim(*zlim)
    ax.view_init(elev=24, azim=-135)
    fig.colorbar(surf, ax=ax, shrink=0.68, pad=0.08, label=z_label)
    fig.savefig(path)
    plt.close(fig)


def inclusive_slice_values(spec: tuple[float, float, float]) -> np.ndarray:
    start, stop, step = spec
    count = int(round((stop - start) / step))
    values = start + step * np.arange(count + 1)
    if not np.isclose(values[-1], stop):
        raise ValueError(f"Slice range {spec} does not end on the requested stop value")
    values[-1] = stop
    return values


def interpolate_grid_slice(
    quantity: np.ndarray,
    coordinates: np.ndarray,
    target: float,
    axis: int,
) -> np.ndarray:
    coordinates = np.asarray(coordinates)
    if coordinates.ndim != 1 or coordinates.size < 2 or np.any(np.diff(coordinates) <= 0):
        raise ValueError("Slice coordinates must be a strictly increasing one-dimensional array")

    half_edge_bin = 0.5 * max(coordinates[1] - coordinates[0], coordinates[-1] - coordinates[-2])
    edge_tolerance = half_edge_bin + 32 * np.finfo(float).eps * max(1.0, abs(target))
    if target < coordinates[0] - edge_tolerance or target > coordinates[-1] + edge_tolerance:
        raise ValueError(f"Requested slice {target} is outside the grid range")

    position = float(np.clip(target, coordinates[0], coordinates[-1]))
    upper = int(np.searchsorted(coordinates, position, side="right"))
    if upper == 0:
        return np.take(quantity, 0, axis=axis)
    if upper == coordinates.size:
        return np.take(quantity, -1, axis=axis)

    lower = upper - 1
    weight = (position - coordinates[lower]) / (coordinates[upper] - coordinates[lower])
    return (
        (1.0 - weight) * np.take(quantity, lower, axis=axis)
        + weight * np.take(quantity, upper, axis=axis)
    )


def plot_slice_family(
    path: Path,
    nu_grid: np.ndarray,
    quantity: np.ndarray,
    quantity_label: str,
    fixed_component: str,
) -> None:
    # The e+e- exponent matrix stores Im(nu) along rows and Re(nu) along columns.
    re_nu_axis = nu_grid.real[0, :]
    im_nu_axis = nu_grid.imag[:, 0]

    if fixed_component == "re":
        targets = inclusive_slice_values(FIXED_RE_SLICE_SPEC)
        fixed_axis = re_nu_axis
        interpolation_axis = 1
        horizontal_axis = im_nu_axis
        horizontal_range = PLOT_IM_RANGE
        horizontal_label = r"$\mathrm{Im}(\nu)$"
        legend_title = r"fixed $\mathrm{Re}(\nu)$"
    elif fixed_component == "im":
        targets = inclusive_slice_values(FIXED_IM_SLICE_SPEC)
        fixed_axis = im_nu_axis
        interpolation_axis = 0
        horizontal_axis = re_nu_axis
        horizontal_range = PLOT_RE_RANGE
        horizontal_label = r"$\mathrm{Re}(\nu)$"
        legend_title = r"fixed $\mathrm{Im}(\nu)$"
    else:
        raise ValueError("fixed_component must be 're' or 'im'")

    in_range = (horizontal_axis >= horizontal_range[0]) & (horizontal_axis <= horizontal_range[1])
    colors = plt.get_cmap("turbo")(np.linspace(0.02, 0.98, len(targets)))
    fig, ax = plt.subplots(figsize=(9.2, 5.4))
    for target, color in zip(targets, colors):
        curve = interpolate_grid_slice(quantity, fixed_axis, target, interpolation_axis)
        ax.plot(
            horizontal_axis[in_range],
            curve[in_range],
            color=color,
            lw=1.45,
            label=f"{target:.2f}",
        )

    ax.axhline(0.0, color="0.35", lw=0.7, alpha=0.65)
    ax.set_xlim(*horizontal_range)
    ax.set_xlabel(horizontal_label)
    ax.set_ylabel(quantity_label)
    ax.set_title(r"Pythia $e^+e^-$ quark hadron")
    ax.legend(
        title=legend_title,
        loc="center left",
        bbox_to_anchor=(1.02, 0.5),
        ncol=2,
        fontsize=8,
        title_fontsize=9,
        frameon=False,
    )
    fig.subplots_adjust(left=0.11, right=0.70, bottom=0.13, top=0.91)
    fig.savefig(path)
    plt.close(fig)


def complex_text(z: complex, digits: int = 3) -> str:
    sign = "+" if z.imag >= 0 else "-"
    return f"{z.real:.{digits}f}{sign}{abs(z.imag):.{digits}f}i"


def sampled_grid_indices(shape: tuple[int, int], sample_grid: int):
    rows = np.unique(np.round(np.linspace(0, shape[0] - 1, sample_grid)).astype(int))
    cols = np.unique(np.round(np.linspace(0, shape[1] - 1, sample_grid)).astype(int))
    return [(int(row), int(col)) for row in rows for col in cols]


def write_fit_pdf(
    path: Path,
    q_values: np.ndarray,
    nu_grid: np.ndarray,
    slope: np.ndarray,
    one_minus_delta_l: np.ndarray,
    log_values: np.ndarray,
    fitted: np.ndarray,
    fit_rms: np.ndarray,
    corrections: np.ndarray,
    sample_grid: int,
) -> None:
    log_q = np.log(q_values)
    selected = sampled_grid_indices(nu_grid.shape, sample_grid)
    with PdfPages(path) as pdf:
        fig, axes = plt.subplots(1, 2, figsize=(8.6, 3.3), constrained_layout=False)
        fig.subplots_adjust(left=0.08, right=0.98, bottom=0.18, top=0.76, wspace=0.32)
        for page, (row, col) in enumerate(selected, start=1):
            for ax in axes:
                ax.clear()
            panels = [
                (axes[0], log_values[:, row, col].real, fitted[:, row, col].real, r"$\mathrm{Re}[\log f(s,Q)]$"),
                (axes[1], log_values[:, row, col].imag, fitted[:, row, col].imag, r"$\mathrm{Im}[\log f(s,Q)]$"),
            ]
            for ax, y_data, y_fit, ylabel in panels:
                ax.scatter(log_q, y_data, s=12, label="data")
                ax.plot(log_q, y_fit, lw=1.4, label="linear fit")
                ax.set_xlabel(r"$\log(Q/\mathrm{GeV})$")
                ax.set_ylabel(ylabel)
                ax.legend(fontsize=7)
            fig.suptitle(
                rf"grid=({row + 1},{col + 1}), $\nu={complex_text(nu_grid[row, col])}$, "
                rf"$\mathrm{{slope}}={complex_text(slope[row, col])}$, "
                rf"$1-\Delta_L={complex_text(one_minus_delta_l[row, col])}$, "
                rf"RMS={fit_rms[row, col]:.3g}, corr={int(corrections[row, col])}",
                fontsize=9.5,
            )
            pdf.savefig(fig)
            if page == 1 or page % 100 == 0 or page == len(selected):
                print(f"wrote {page}/{len(selected)} pages -> {path.name}")
        plt.close(fig)


def main() -> None:
    args = parse_args()
    base_dir = args.base_dir.resolve()
    output_dir = args.output_dir.resolve() if args.output_dir else base_dir / "slope_exponent_outputs"
    output_dir.mkdir(parents=True, exist_ok=True)

    q_values = DEFAULT_Q_VALUES
    s_grid, values = load_inputs(base_dir, q_values, args.normalization, args.grid_size)
    nu_grid = s_grid + 1.0

    (
        slope,
        intercept,
        fitted,
        log_values,
        residual,
        fit_rms,
        max_resid,
        r2,
        corrections,
        signed_corrections,
    ) = fit_log_slope(q_values, values)
    one_minus_delta_l = slope + nu_grid

    csv_path = output_dir / "ee_slope_exponent.csv"
    write_csv(
        csv_path,
        s_grid,
        slope,
        one_minus_delta_l,
        fit_rms,
        max_resid,
        r2,
        corrections,
        signed_corrections,
    )

    npz_path = output_dir / "ee_slope_exponent.npz"
    np.savez_compressed(
        npz_path,
        q_values=q_values,
        s_grid=s_grid,
        nu_grid=nu_grid,
        slope=slope,
        intercept=intercept,
        one_minus_delta_l=one_minus_delta_l,
        fit_rms=fit_rms,
        max_resid=max_resid,
        r2=r2,
        branch_corrections=corrections,
        signed_branch_corrections=signed_corrections,
        residual=residual,
    )

    plot_surface(
        output_dir / "re_one_minus_deltaL_surface.pdf",
        nu_grid,
        one_minus_delta_l.real,
        r"$\mathrm{Re}(1-\Delta_L)$",
    )
    plot_surface(
        output_dir / "im_one_minus_deltaL_surface.pdf",
        nu_grid,
        one_minus_delta_l.imag,
        r"$\mathrm{Im}(1-\Delta_L)$",
        zlim=(-0.3, 4.0),
    )

    slice_paths = [
        output_dir / "re_one_minus_deltaL_vs_im_nu_fixed_re.pdf",
        output_dir / "im_one_minus_deltaL_vs_im_nu_fixed_re.pdf",
        output_dir / "re_one_minus_deltaL_vs_re_nu_fixed_im.pdf",
        output_dir / "im_one_minus_deltaL_vs_re_nu_fixed_im.pdf",
    ]
    plot_slice_family(
        slice_paths[0],
        nu_grid,
        one_minus_delta_l.real,
        r"$\mathrm{Re}(1-\Delta_L)$",
        "re",
    )
    plot_slice_family(
        slice_paths[1],
        nu_grid,
        one_minus_delta_l.imag,
        r"$\mathrm{Im}(1-\Delta_L)$",
        "re",
    )
    plot_slice_family(
        slice_paths[2],
        nu_grid,
        one_minus_delta_l.real,
        r"$\mathrm{Re}(1-\Delta_L)$",
        "im",
    )
    plot_slice_family(
        slice_paths[3],
        nu_grid,
        one_minus_delta_l.imag,
        r"$\mathrm{Im}(1-\Delta_L)$",
        "im",
    )

    if not args.skip_fit_pdf:
        write_fit_pdf(
            output_dir / f"slope_fits_{args.sample_grid}x{args.sample_grid}_grid_points.pdf",
            q_values,
            nu_grid,
            slope,
            one_minus_delta_l,
            log_values,
            fitted,
            fit_rms,
            corrections,
            args.sample_grid,
        )

    mask = notebook_region(nu_grid)
    print(f"loaded values: Q={int(q_values[0])}..{int(q_values[-1])} GeV, grid={s_grid.shape}")
    print(f"slope Re range: {np.nanmin(slope.real):.6g} .. {np.nanmax(slope.real):.6g}")
    print(f"slope Im range: {np.nanmin(slope.imag):.6g} .. {np.nanmax(slope.imag):.6g}")
    print(
        "1-Delta_L Re range: "
        f"{np.nanmin(one_minus_delta_l.real):.6g} .. {np.nanmax(one_minus_delta_l.real):.6g}"
    )
    print(
        "1-Delta_L Im range: "
        f"{np.nanmin(one_minus_delta_l.imag):.6g} .. {np.nanmax(one_minus_delta_l.imag):.6g}"
    )
    print(
        "surface-region 1-Delta_L Im range: "
        f"{np.nanmin(one_minus_delta_l.imag[mask]):.6g} .. {np.nanmax(one_minus_delta_l.imag[mask]):.6g}"
    )
    print(f"fit RMS median/95%/max: {np.median(fit_rms):.6g} / {np.percentile(fit_rms, 95):.6g} / {np.max(fit_rms):.6g}")
    print(f"branch corrections: {np.count_nonzero(corrections)} / {corrections.size} points, max={int(corrections.max())}")
    print(f"wrote {csv_path}")
    print(f"wrote {npz_path}")
    for path in slice_paths:
        print(f"wrote {path}")


if __name__ == "__main__":
    main()
