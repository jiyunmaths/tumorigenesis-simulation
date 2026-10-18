"""Figures for tissue snapshots, homeostasis time series and crypt-height profiles."""
from __future__ import annotations

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import ListedColormap  # noqa: E402

from .cells import PHASE_NAMES  # noqa: E402
from .geometry import LUMEN, STROMA, VESSEL  # noqa: E402

TISSUE_RGB = {LUMEN: (0.93, 0.93, 0.90), STROMA: (0.97, 0.88, 0.85), VESSEL: (0.75, 0.10, 0.12)}
PHASE_COLORS = ["#9aa5b1", "#2a7fd4", "#e8a317", "#d6336c"]   # G1 S G2 M


def _background(tissue) -> np.ndarray:
    img = np.ones(tissue.shape + (3,))
    for t, rgb in TISSUE_RGB.items():
        img[tissue.types == t] = rgb
    return img


def _extent(tissue):
    dx = tissue.dx
    return (0, tissue.nx * dx, tissue.ny * dx, 0)


def plot_snapshot(sim, snap: dict, path: str) -> None:
    tissue = sim.tissue
    ext = _extent(tissue)
    fig, axes = plt.subplots(1, 4, figsize=(17, 5.6), constrained_layout=True)

    ax = axes[0]
    img = _background(tissue)
    for ph, colour in enumerate(PHASE_COLORS):
        img[snap["phase"] == ph] = matplotlib.colors.to_rgb(colour)
    ax.imshow(img, extent=ext, interpolation="nearest")
    handles = [plt.Line2D([], [], ls="", marker="s", color=c, label=n)
               for n, c in zip(PHASE_NAMES, PHASE_COLORS)]
    ax.legend(handles=handles, loc="lower left", fontsize=7, ncol=4, framealpha=0.9)
    ax.set_title(f"Cell-cycle phase, t = {snap['t'] / 24:.1f} d")

    ax = axes[1]
    clone = snap["clone"]
    img = _background(tissue)
    ids = np.unique(clone[clone >= 0])
    palette = plt.get_cmap("tab20")(np.linspace(0, 1, 20))[:, :3]
    for cid in ids:
        img[clone == cid] = palette[cid % 20]
    ax.imshow(img, extent=ext, interpolation="nearest")
    ax.set_title(f"Clones ({len(ids)} lineages)")

    ax = axes[2]
    im = ax.imshow(snap["o2"], extent=ext, cmap="magma", interpolation="bilinear")
    fig.colorbar(im, ax=ax, shrink=0.8, label="O$_2$ (mmHg)")
    ax.set_title("Oxygen")

    ax = axes[3]
    rgb = np.dstack([sim.micro.bmp, np.zeros(tissue.shape), sim.micro.wnt])
    ax.imshow(np.clip(rgb, 0, 1), extent=ext, interpolation="bilinear")
    ax.set_title("Wnt (blue) / BMP (red)")

    for ax in axes:
        ax.set_xlabel("x (µm)")
    axes[0].set_ylabel("depth (µm)")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_timeseries(rec, path: str, burn_in_h: float = 0.0) -> None:
    a = rec.arrays()
    days = a["t"] / 24
    fig, axes = plt.subplots(2, 2, figsize=(12, 7.5), constrained_layout=True)

    ax = axes[0, 0]
    ax.plot(days, a["cells"], lw=1)
    ax.set_ylim(0, a["cells"].max() * 1.15)
    ax.set_title("Epithelial cells per crypt")

    ax = axes[0, 1]
    dt_days = np.diff(days)
    for key, colour in (("births", "C2"), ("shed", "C0"), ("apoptosis", "C3"), ("necrosis", "k")):
        rate = np.diff(a[key].sum(axis=1)) / dt_days / a["cells"].shape[1]
        ax.plot(days[1:], _smooth(rate, 24), label=key, color=colour)
    ax.set_title("Event rates per crypt (cells/day, 24 h mean)")
    ax.legend(fontsize=8)

    ax = axes[1, 0]
    ax.step(days, a["clones"], where="post", lw=1)
    ax.set_yscale("log")
    ax.set_title("Distinct clones per crypt (neutral drift)")

    ax = axes[1, 1]
    frac = a["phase"] / a["phase"].sum(axis=1, keepdims=True)
    ax.stackplot(days, frac.T, labels=PHASE_NAMES, colors=PHASE_COLORS)
    ax.set_ylim(0, 1)
    ax.set_title("Phase fractions (all epithelium)")
    ax.legend(fontsize=8, loc="upper right")

    for ax in axes.ravel():
        ax.set_xlabel("time (days)")
        if burn_in_h:
            ax.axvspan(0, burn_in_h / 24, color="0.9", zorder=-1)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_profile(rec, dx_um: float, path: str) -> None:
    li = rec.labelling_index()
    h = np.arange(len(li)) * dx_um
    fig, ax = plt.subplots(figsize=(6, 4), constrained_layout=True)
    ax.plot(h, li, marker="o", ms=3)
    ax.set_xlabel("distance from crypt base along wall (µm)")
    ax.set_ylabel("labelling index (fraction in S/G2/M)")
    ax.set_title("Proliferation profile along the crypt axis")
    ax.set_ylim(0, 1)
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _smooth(y: np.ndarray, w: int) -> np.ndarray:
    if len(y) < w:
        return y
    k = np.ones(w)
    return np.convolve(y, k, mode="same") / np.convolve(np.ones_like(y), k, mode="same")


# ---------------------------------------------------------------- Phase 2: genotypes
def _genotype_colours(keys) -> dict[int, tuple]:
    """Stable colour per genotype class; the class without driver loss is grey."""
    palette = plt.get_cmap("tab10").colors + plt.get_cmap("Dark2").colors
    return {k: (0.72, 0.74, 0.78) if k == 0 else palette[(k * 7) % len(palette)] for k in keys}


def plot_genotype_snapshot(sim, snap: dict, path: str) -> None:
    from .genotype import key_label
    tissue = sim.tissue
    ext = _extent(tissue)
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.2), constrained_layout=True)

    ax = axes[0]
    img = _background(tissue)
    keys = sorted(int(k) for k in np.unique(snap["genotype"]) if k >= 0)
    colours = _genotype_colours(keys)
    for k in keys:
        img[snap["genotype"] == k] = colours[k]
    ax.imshow(img, extent=ext, interpolation="nearest")
    free_r, free_c = np.nonzero(snap["free"])
    ax.scatter((free_c + 0.5) * tissue.dx, (free_r + 0.5) * tissue.dx, s=2, c="k",
               marker=".", label="off the layer")
    handles = [plt.Line2D([], [], ls="", marker="s", color=colours[k], label=key_label(k))
               for k in keys]
    ax.legend(handles=handles, loc="lower left", fontsize=7, ncol=2, framealpha=0.9)
    ax.set_title(f"Driver genotype, t = {snap['t'] / 24:.1f} d")

    ax = axes[1]
    im = ax.imshow(snap["o2"], extent=ext, cmap="magma", interpolation="bilinear")
    fig.colorbar(im, ax=ax, shrink=0.8, label="O$_2$ (mmHg)")
    ax.set_title("Oxygen")
    if "new_vessels" in snap:
        _draw_new_vessels(axes, snap, tissue.dx)
    if "immune" in snap and len(snap["immune"]):
        _draw_immune(axes[0], snap["immune"], tissue.dx)
    for ax in axes:
        ax.set_xlabel("x (µm)")
    axes[0].set_ylabel("depth (µm)")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def plot_evolution(rec, milestones: dict, path: str, top: int = 8) -> None:
    from .genotype import key_label
    a = rec.arrays()
    days = a["t"] / 24
    counts = a["genotypes"]
    order = np.argsort(counts.max(axis=0))[::-1]
    shown = [int(k) for k in order[:top] if counts[:, k].max() > 0]
    colours = _genotype_colours(shown)

    fig, axes = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
    ax = axes[0]
    for k in shown:
        ax.plot(days, counts[:, k], color=colours[k], label=key_label(k), lw=1.5)
    ax.set_yscale("symlog", linthresh=1)
    ax.set_ylabel("cells")
    ax.set_title("Cells per driver genotype")
    ax.legend(fontsize=8)

    ax = axes[1]
    ax.plot(days, a["free_lumen"], label="off the layer (lumen)", color="C1")
    ax.plot(days, a["free_stroma"], label="invading stroma", color="C3")
    ax.set_yscale("symlog", linthresh=1)
    ax.set_title("Escape from the monolayer")
    ax.legend(fontsize=8)

    for ax in axes:
        ax.set_xlabel("time (days)")
        for name, t in milestones.items():
            ax.axvline(t / 24, color="0.5", ls=":", lw=1)
            ax.text(t / 24, ax.get_ylim()[1], name, rotation=90, fontsize=7,
                    va="top", ha="right", color="0.3")
    fig.savefig(path, dpi=130)
    plt.close(fig)


def _draw_new_vessels(axes, snap: dict, dx: float) -> None:
    """New capillary segments: filled = perfused, open = still maturing."""
    new = snap["new_vessels"]
    for mask, face, label in ((new & snap["perfused"], "#7a0010", "new vessel (perfused)"),
                              (new & ~snap["perfused"], "none", "new vessel (maturing)")):
        r, c = np.nonzero(mask)
        if not len(r):
            continue
        for ax in axes:
            ax.scatter((c + 0.5) * dx, (r + 0.5) * dx, s=9, marker="s", facecolor=face,
                       edgecolor="#7a0010", lw=0.8, label=label, zorder=4)


def _draw_immune(ax, immune: np.ndarray, dx: float) -> None:
    """CD8 T cells as green triangles, NK cells as cyan diamonds."""
    for kind, marker, colour, label in ((0, "^", "#008300", "CD8 T cell"),
                                        (1, "D", "#1baf7a", "NK cell")):
        sel = immune[immune[:, 2] == kind]
        if len(sel):
            ax.scatter((sel[:, 1] + 0.5) * dx, (sel[:, 0] + 0.5) * dx, s=14, marker=marker,
                       facecolor=colour, edgecolor="white", lw=0.5, zorder=5, label=label)
