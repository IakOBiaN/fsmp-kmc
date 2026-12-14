#!/usr/bin/env python3
"""Time-averaged 2D molecular density map from an FSMP-kMC extended XYZ trajectory.

Reads the atomistic extended XYZ frames written by the engine, detects
intramolecular covalent bonds, samples them onto a periodic 2D grid over the
simulation cell, and saves the averaged density map directly as an image
(PNG/PDF/SVG) and optionally as a raw numeric matrix (.dat).

Example:
    python xyz_modification/time_averaging_from_xyz.py trajectory.xyz
    python xyz_modification/time_averaging_from_xyz.py trajectory.xyz \
        --from-frame 50 --to-frame 100 --scale 5 -o density.png
"""

import argparse
import re
from collections import deque
from pathlib import Path

import numpy as np

# Covalent radii in angstroms (Cordero et al. 2008), matching FSMP-kMC Studio.
COVALENT_RADII = {
    "H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57,
    "Na": 1.66, "Mg": 1.41, "Si": 1.11, "P": 1.07, "S": 1.05, "Cl": 1.02,
    "K": 2.03, "Ca": 1.76, "Fe": 1.32, "Cu": 1.32, "Zn": 1.22, "Br": 1.20,
    "Ag": 1.45, "I": 1.39, "Au": 1.36,
}
BOND_TOLERANCE = 1.15
_LATTICE_RE = re.compile(r'Lattice="([^"]+)"')


def _radius(symbol: str) -> float:
    key = symbol.strip().capitalize()
    return COVALENT_RADII.get(key, 1.0)


def _find_bonds(elements: list[str], coords: np.ndarray) -> np.ndarray:
    """Return intramolecular covalent bond pairs (i, j) with i < j."""
    n = len(elements)
    radii = np.array([_radius(e) for e in elements], dtype=np.float64)
    diff = coords[:, None, :] - coords[None, :, :]
    dist = np.linalg.norm(diff, axis=2)
    cutoff = BOND_TOLERANCE * (radii[:, None] + radii[None, :])
    ii, jj = np.where((dist < cutoff) & (np.triu(np.ones((n, n), dtype=bool), k=1)))
    if len(ii) == 0:
        return np.empty((0, 2), dtype=np.intp)
    return np.column_stack((ii, jj))


def _load_model_xyz(path: Path) -> tuple[list[str], np.ndarray]:
    with path.open("r", encoding="utf-8") as f:
        count = int(f.readline().strip())
        f.readline()
        elements = []
        coords = np.empty((count, 3), dtype=np.float64)
        for i in range(count):
            parts = f.readline().split()
            elements.append(parts[0])
            coords[i] = (float(parts[1]), float(parts[2]), float(parts[3]))
    return elements, coords


def _infer_molecule_size(elements: list[str], coords: np.ndarray) -> int:
    """Infer atoms per molecule from the first frame.

    The engine writes each molecule whole and consecutively. A BFS over
    covalent bonds from atom 0 finds the first molecule directly; for
    unbonded (site) models we fall back to the smallest repeating element
    pattern.
    """
    n_atoms = len(elements)
    radii = np.array([_radius(e) for e in elements], dtype=np.float64)
    max_cut = 2.0 * BOND_TOLERANCE * float(radii.max())

    # BFS over covalently bonded neighbors starting at atom 0.
    visited = {0}
    queue = deque([0])
    while queue:
        i = queue.popleft()
        d = np.linalg.norm(coords - coords[i], axis=1)
        near = np.where(d < max_cut)[0]
        for j in near:
            j = int(j)
            if j in visited:
                continue
            if d[j] < BOND_TOLERANCE * (radii[i] + radii[j]):
                visited.add(j)
                queue.append(j)

    comp = max(visited) + 1
    if len(visited) == comp and comp > 1 and n_atoms % comp == 0:
        if elements == elements[:comp] * (n_atoms // comp):
            return comp

    # Fallback for unbonded / multi-fragment models: repeating element period.
    for period in range(1, n_atoms + 1):
        if n_atoms % period == 0 and elements == elements[:period] * (n_atoms // period):
            return period
    return n_atoms


def _parse_lattice(comment: str) -> tuple[float, float]:
    m = _LATTICE_RE.search(comment)
    if m is None:
        raise ValueError(f"missing Lattice=\"...\" in frame header: {comment!r}")
    vals = [float(t) for t in m.group(1).split()]
    if len(vals) < 5 or vals[0] <= 0 or vals[4] <= 0:
        raise ValueError(f"invalid Lattice in frame header: {comment!r}")
    return vals[0], vals[4]


def _iter_frames(path: Path, from_frame: int, to_frame: int | None, step: int):
    """Stream selected frames as (frame_idx, lx, ly, elements, coords_xyz, lambdas)."""
    with path.open("r", encoding="utf-8", errors="replace") as f:
        idx = 0
        while True:
            head = f.readline()
            if not head:
                break
            head = head.strip()
            if not head:
                continue
            n_atoms = int(head)
            comment = f.readline()
            if not comment:
                break

            if to_frame is not None and idx >= to_frame:
                break

            if idx < from_frame or (idx - from_frame) % step != 0:
                for _ in range(n_atoms):
                    if not f.readline():
                        return
                idx += 1
                continue

            lx, ly = _parse_lattice(comment)
            elements = []
            coords = np.empty((n_atoms, 3), dtype=np.float64)
            lambdas = np.ones(n_atoms, dtype=np.float64)
            for i in range(n_atoms):
                line = f.readline()
                if not line:
                    return
                parts = line.split()
                elements.append(parts[0])
                coords[i, 0] = float(parts[1])
                coords[i, 1] = float(parts[2])
                coords[i, 2] = float(parts[3])
                if len(parts) > 4:
                    lambdas[i] = float(parts[4])

            yield idx, lx, ly, elements, coords, lambdas
            idx += 1


def compute_density_map(
    xyz_path: Path,
    from_frame: int = 0,
    to_frame: int | None = None,
    step: int = 1,
    scale: float = 5.0,
    points_per_bond: int = 20,
    model_path: Path | None = None,
    weight_lambda: bool = False,
    min_lambda: float | None = None,
) -> tuple[np.ndarray, float, float, int]:
    """Accumulate a periodic time-averaged 2D density map (ny, nx)."""
    model_size = None
    bonds = None
    if model_path is not None:
        m_el, m_xyz = _load_model_xyz(model_path)
        model_size = len(m_el)
        bonds = _find_bonds(m_el, m_xyz)

    grid = None
    lx_sum = 0.0
    ly_sum = 0.0
    n_frames = 0
    nx = ny = 0
    t_param = np.linspace(0.0, 1.0, points_per_bond, dtype=np.float64)

    for _, lx, ly, elements, coords, lambdas in _iter_frames(
        xyz_path, from_frame, to_frame, step
    ):
        n_atoms = len(elements)
        if model_size is None:
            model_size = _infer_molecule_size(elements, coords)
            bonds = _find_bonds(elements[:model_size], coords[:model_size])
        if n_atoms % model_size != 0:
            raise ValueError(
                f"atom count ({n_atoms}) is not a multiple of molecule size ({model_size})"
            )

        if grid is None:
            nx = max(1, int(round(scale * lx)))
            ny = max(1, int(round(scale * ly)))
            grid = np.zeros((ny, nx), dtype=np.float64)

        n_mol = n_atoms // model_size
        xy = coords[:, :2].reshape(n_mol, model_size, 2)
        mol_lam = lambdas.reshape(n_mol, model_size)[:, 0]

        if min_lambda is not None:
            keep = mol_lam >= min_lambda
            xy = xy[keep]
            mol_lam = mol_lam[keep]

        if len(xy) > 0:
            if len(bonds) > 0:
                p0 = xy[:, bonds[:, 0], :]
                p1 = xy[:, bonds[:, 1], :]
                pts = p0[:, :, None, :] + (p1 - p0)[:, :, None, :] * t_param[None, None, :, None]
                pts_x = pts[..., 0]
                pts_y = pts[..., 1]
                weights = (
                    np.broadcast_to(mol_lam[:, None, None], pts_x.shape).ravel()
                    if weight_lambda
                    else None
                )
            else:
                pts_x = xy[..., 0]
                pts_y = xy[..., 1]
                weights = (
                    np.broadcast_to(mol_lam[:, None], pts_x.shape).ravel()
                    if weight_lambda
                    else None
                )

            ix = np.floor(np.mod(pts_x, lx) / lx * nx).astype(np.intp) % nx
            iy = np.floor(np.mod(pts_y, ly) / ly * ny).astype(np.intp) % ny
            flat = (iy * nx + ix).ravel()
            grid += np.bincount(flat, weights=weights, minlength=ny * nx).reshape(ny, nx)

        lx_sum += lx
        ly_sum += ly
        n_frames += 1

    if n_frames == 0 or grid is None:
        raise ValueError("no frames selected from the trajectory")

    grid /= n_frames
    return grid, lx_sum / n_frames, ly_sum / n_frames, n_frames


def _gaussian_blur_periodic(grid: np.ndarray, sigma_px: float) -> np.ndarray:
    """Separable periodic Gaussian blur in pure NumPy."""
    if sigma_px <= 0:
        return grid
    radius = max(1, int(round(3.0 * sigma_px)))
    x = np.arange(-radius, radius + 1, dtype=np.float64)
    kernel = np.exp(-0.5 * (x / sigma_px) ** 2)
    kernel /= kernel.sum()
    padded = np.pad(grid, ((0, 0), (radius, radius)), mode="wrap")
    tmp = np.apply_along_axis(lambda row: np.convolve(row, kernel, mode="valid"), 1, padded)
    padded = np.pad(tmp, ((radius, radius), (0, 0)), mode="wrap")
    return np.apply_along_axis(lambda col: np.convolve(col, kernel, mode="valid"), 0, padded)


def _get_cmap(name: str):
    import matplotlib.pyplot as plt
    from matplotlib.colors import LinearSegmentedColormap

    if name == "density":
        return LinearSegmentedColormap.from_list(
            "density",
            [
                (0.00, "#1432ff"),
                (0.18, "#6cb848"),
                (0.45, "#ffee1a"),
                (0.75, "#ff7800"),
                (1.00, "#ff2200"),
            ],
        )
    return plt.get_cmap(name)


def save_figure(
    grid: np.ndarray,
    lx: float,
    ly: float,
    out_path: Path,
    cmap: str = "density",
    gamma: float = 0.55,
    vmax_percentile: float = 99.5,
    dpi: int = 300,
    show_zones: bool = False,
) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import PowerNorm

    positive = grid[grid > 0]
    vmax = float(np.percentile(positive, vmax_percentile)) if positive.size else 1.0
    if vmax <= 0:
        vmax = 1.0

    cmap_obj = _get_cmap(cmap)
    fig_w = 10.0
    fig_h = max(2.6, fig_w * (ly / lx) + 0.9)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    norm = PowerNorm(gamma=gamma, vmin=0.0, vmax=vmax) if gamma != 1.0 else None
    imshow_kwargs = {"vmin": 0.0, "vmax": vmax} if norm is None else {"norm": norm}
    ax.imshow(
        grid,
        origin="lower",
        extent=[0.0, lx, 0.0, ly],
        aspect="equal",
        cmap=cmap_obj,
        interpolation="bilinear",
        **imshow_kwargs,
    )

    if show_zones:
        # Pick a contrasting line color based on the colormap background.
        r0, g0, b0, _ = cmap_obj(0.0)
        zone_color = "#444444" if (0.299 * r0 + 0.587 * g0 + 0.114 * b0) > 0.5 else "white"
        # Field boundaries from fields.h: ksi = 32 * |x - Lx/2| / Lx at 5, 7, 9, 11.
        for ksi, ls in ((5.0, "--"), (7.0, ":"), (9.0, ":"), (11.0, "--")):
            dx = ksi * lx / 32.0
            for x in (lx / 2.0 - dx, lx / 2.0 + dx):
                ax.axvline(x, color=zone_color, linestyle=ls, linewidth=0.7, alpha=0.6)

    ax.set_xlabel("x (Å)")
    ax.set_ylabel("y (Å)")
    fig.tight_layout()
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight")
    plt.close(fig)


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Build a time-averaged 2D density map from an FSMP-kMC extended XYZ trajectory."
    )
    parser.add_argument("trajectory", type=Path, help="Input extended XYZ trajectory")
    parser.add_argument(
        "-o", "--out", type=Path, default=None,
        help="Output image path (default: <trajectory>_averaged.png; format from extension)",
    )
    parser.add_argument(
        "--dat", type=Path, default=None,
        help="Optional path to also save the raw 2D matrix as whitespace-separated text",
    )
    parser.add_argument(
        "--model", type=Path, default=None,
        help="Optional molecule .xyz model (otherwise inferred from the first frame)",
    )
    parser.add_argument("--from-frame", type=int, default=0, help="First frame index (0-based)")
    parser.add_argument("--to-frame", type=int, default=None, help="Stop before this frame index")
    parser.add_argument("--step", type=int, default=1, help="Use every N-th frame")
    parser.add_argument("--scale", type=float, default=5.0, help="Grid resolution in pixels per Å (default: 5)")
    parser.add_argument("--points", type=int, default=20, help="Samples along each covalent bond")
    parser.add_argument(
        "--cmap", default="density",
        help="Colormap: built-in 'density' (blue-green-yellow-red, default) or any matplotlib cmap",
    )
    parser.add_argument(
        "--gamma", type=float, default=0.55,
        help="Power-law gamma for contrast (default: 0.55; 1.0 is linear)",
    )
    parser.add_argument(
        "--blur", type=float, default=0.0,
        help="Optional Gaussian smoothing width in Å (default: 0, off)",
    )
    parser.add_argument(
        "--vmax-percentile", type=float, default=99.5,
        help="Upper clip percentile over non-zero pixels (default: 99.5)",
    )
    parser.add_argument("--dpi", type=int, default=300, help="Output image DPI (default: 300)")
    parser.add_argument(
        "--weight-lambda", action="store_true",
        help="Weight each molecule by its damping field lambda (fades out the gas)",
    )
    parser.add_argument(
        "--min-lambda", type=float, default=None,
        help="Include only molecules with lambda >= MIN_LAMBDA",
    )
    parser.add_argument(
        "--show-zones", action="store_true",
        help="Draw dashed markers at the damping/external field zone boundaries",
    )
    args = parser.parse_args(argv)

    if args.step < 1:
        parser.error("--step must be at least 1")
    if args.scale <= 0:
        parser.error("--scale must be positive")
    if args.points < 1:
        parser.error("--points must be at least 1")
    if args.gamma <= 0:
        parser.error("--gamma must be positive")
    if args.blur < 0:
        parser.error("--blur must not be negative")

    grid, lx, ly, n_frames = compute_density_map(
        args.trajectory,
        from_frame=args.from_frame,
        to_frame=args.to_frame,
        step=args.step,
        scale=args.scale,
        points_per_bond=args.points,
        model_path=args.model,
        weight_lambda=args.weight_lambda,
        min_lambda=args.min_lambda,
    )
    if args.blur > 0:
        grid = _gaussian_blur_periodic(grid, args.blur * args.scale)

    out_path = args.out
    if out_path is None and args.dat is None:
        out_path = args.trajectory.with_name(f"{args.trajectory.stem}_averaged.png")

    if out_path is not None:
        save_figure(
            grid, lx, ly, out_path,
            cmap=args.cmap,
            gamma=args.gamma,
            vmax_percentile=args.vmax_percentile,
            dpi=args.dpi,
            show_zones=args.show_zones,
        )
        print(f"Averaged {n_frames} frames ({lx:.2f} x {ly:.2f} A) -> {out_path}")

    if args.dat is not None:
        np.savetxt(args.dat, grid[::-1], fmt="%.6g")
        print(f"Saved raw matrix ({grid.shape[0]} x {grid.shape[1]}) -> {args.dat}")

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
