"""Methods overview figure for the README.

    python -m scripts.make_methods_figure        # → docs/figures/methods_overview.png
"""
from __future__ import annotations

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.patches import ArrowStyle, FancyArrowPatch, FancyBboxPatch  # noqa: E402

from tumorsim.config import Config  # noqa: E402
from tumorsim.geometry import EPITHELIUM, LUMEN, STROMA, VESSEL, Tissue  # noqa: E402
from tumorsim.microenvironment import Microenvironment  # noqa: E402

INK = "#26303b"
MUTED = "#5d6b7a"
STYLE = {   # face, edge
    "env": ("#e3ebf5", "#5b7da8"),
    "tsg": ("#dcf1e3", "#2e8b57"),
    "onc": ("#fde3cc", "#d9771e"),
    "core": ("#ebe3fb", "#6a4fb3"),
    "brake": ("#fbe0e0", "#c0392b"),
    "out": ("#fff4c2", "#b8860b"),
    "layer": ("#f4f6f9", "#8795a6"),
}
ACT = ArrowStyle("-|>", head_length=0.5, head_width=0.28)
INH = ArrowStyle("-[", widthB=0.55, lengthB=0.0)


def box(ax, x, y, w, h, text, kind="layer", fs=9, bold=False, mutable=False):
    fc, ec = STYLE[kind]
    patch = FancyBboxPatch((x - w / 2, y - h / 2), w, h, transform=ax.transData,
                           boxstyle="round,pad=0.006,rounding_size=0.015",
                           fc=fc, ec=ec, lw=2.4 if mutable else 1.2,
                           ls="--" if mutable else "-", zorder=2)
    ax.add_patch(patch)
    ax.text(x, y, text, ha="center", va="center", fontsize=fs, color=INK,
            fontweight="bold" if bold else "normal", zorder=3, linespacing=1.25)
    return patch


def link(ax, a, b, kind="act", color=INK, rad=0.0, lw=1.3, label=None, label_pos=0.5,
         label_offset=(0, 0), fs=7.5, ls="-"):
    arrow = FancyArrowPatch(patchA=a, patchB=b, posA=_centre(a), posB=_centre(b),
                            arrowstyle=ACT if kind == "act" else INH, mutation_scale=14,
                            connectionstyle=f"arc3,rad={rad}", color=color, lw=lw, ls=ls,
                            shrinkA=2, shrinkB=2, zorder=1)
    ax.add_patch(arrow)
    if label:
        (x0, y0), (x1, y1) = _centre(a), _centre(b)
        x = x0 + (x1 - x0) * label_pos + label_offset[0]
        y = y0 + (y1 - y0) * label_pos + label_offset[1]
        ax.text(x, y, label, fontsize=fs, color=MUTED, ha="center", va="center",
                style="italic", zorder=4,
                bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.9))
    return arrow


def _centre(patch):
    bb = patch.get_bbox()
    return ((bb.x0 + bb.x1) / 2, (bb.y0 + bb.y1) / 2)


def panel(fig, rect, letter, title):
    ax = fig.add_axes(rect)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    ax.text(0.0, 1.0, letter, fontsize=15, fontweight="bold", color=INK,
            transform=ax.transAxes, va="bottom")
    ax.text(0.05, 1.0, title, fontsize=12, color=INK, transform=ax.transAxes, va="bottom")
    return ax


# ---------------------------------------------------------------- (A) architecture
def draw_architecture(ax):
    micro = box(ax, 0.5, 0.86, 0.9, 0.17,
                "MICROENVIRONMENT  ·  reaction–diffusion PDEs (quasi-steady)\n"
                "O$_2$, glucose from capillaries   ·   Wnt, BMP, EGF from stroma\n"
                "hypoxic cells → VEGF → new capillaries  ·  dysplastic cells → chemokine",
                "env", fs=9)
    tissue = box(ax, 0.5, 0.52, 0.9, 0.19,
                 "TISSUE  ·  cell agents on a 2D grid (dx = 10 µm)\n"
                 "8 crypts; epithelium = conveyor belt from niche to surface\n"
                 "cells off the layer: lumen (polyp) or stroma (invasion)\n"
                 "immune agents (CD8 T, NK) on their own layer", "layer", fs=9)
    intra = box(ax, 0.24, 0.15, 0.42, 0.22,
                "INTRACELLULAR  ·  14-variable ODE\nper cell (numba)\n"
                "Wnt/β-catenin, KRAS–ERK,\nRb–E2F switch, p53, CKIs, KLF4", "core", fs=8.6)
    geno = box(ax, 0.8, 0.15, 0.34, 0.22,
               "GENOTYPE  ·  2 alleles per gene\nAPC · KRAS · TP53 · SMAD4\nMLH1 · B2M · CD274\n"
               "hits + passengers (TMB)\nat every division", "tsg", fs=8.4)
    link(ax, micro, tissue, rad=0.0, label="local O$_2$, glucose,\nWnt, BMP, EGF",
         label_offset=(-0.2, 0))
    link(ax, tissue, micro, rad=-0.0, label="uptake where\ncells are", label_offset=(0.2, 0))
    ax.patches[-1].set_positions((0.7, 0.62), (0.7, 0.775))
    ax.patches[-2].set_positions((0.3, 0.775), (0.3, 0.62))
    link(ax, tissue, intra, rad=0.25, label="inputs, contact", label_pos=0.45,
         label_offset=(-0.12, 0.0))
    link(ax, intra, tissue, rad=0.25, label="commit to S,\narrest, death",
         label_pos=0.55, label_offset=(0.1, 0.0))
    link(ax, geno, intra, label="gene\nfunction", label_offset=(0, 0.075))
    link(ax, tissue, geno, rad=-0.2, label="division →\nmutation", label_pos=0.5,
         label_offset=(0.12, 0.02))


# ---------------------------------------------------------------- (B) crypt geometry
def draw_crypt(ax):
    cfg = Config()
    cfg.geometry.n_crypts = 2
    tissue = Tissue(cfg.geometry)
    micro = Microenvironment(tissue, cfg.fields)
    micro.update(tissue.types == EPITHELIUM)
    top = tissue.surface_row - 10
    types = tissue.types[top:]
    wnt, bmp, o2 = micro.wnt[top:], micro.bmp[top:], micro.o2[top:]

    img = np.ones(types.shape + (3,))
    stroma = types == STROMA
    tint = np.dstack([0.98 - 0.25 * wnt, 0.93 - 0.25 * (wnt + bmp), 0.92 - 0.3 * bmp])
    base_rgb = np.array([0.97, 0.90, 0.88])
    blue, red = np.array([0.30, 0.48, 0.85]), np.array([0.85, 0.30, 0.30])
    mix = base_rgb + 0.55 * wnt[..., None] * (blue - base_rgb) + 0.45 * bmp[..., None] * (red - base_rgb)
    img[stroma] = np.clip(mix, 0, 1)[stroma]
    lumen_shade = np.clip(o2 / 8.0, 0, 1)[..., None] * np.array([0.93, 0.93, 0.90]) + \
        (1 - np.clip(o2 / 8.0, 0, 1))[..., None] * np.array([0.25, 0.25, 0.32])
    img[types == LUMEN] = lumen_shade[types == LUMEN]
    img[types == EPITHELIUM] = (0.45, 0.50, 0.58)
    img[types == VESSEL] = (0.80, 0.08, 0.12)
    del tint

    dx = tissue.dx
    ny, nx = types.shape
    ax.set_xlim(0, nx * dx)
    ax.set_ylim(ny * dx, 0)
    ax.imshow(img, extent=(0, nx * dx, ny * dx, 0), interpolation="nearest")
    ax.set_aspect("equal")

    crypt = tissue.crypts[0]
    wall_x = (crypt.slots[crypt.base_lo - 1, 1] + 0.5) * dx
    right_x = (crypt.slots[crypt.base_hi + 1, 1] + 0.5) * dx
    surface_y = (tissue.surface_row - top + 0.5) * dx
    base_y = (tissue.base_row - top + 0.5) * dx
    for x in (wall_x - 14, right_x + 14):
        ax.annotate("", xy=(x, surface_y + 30), xytext=(x, base_y - 30),
                    arrowprops=dict(arrowstyle="-|>", color=INK, lw=1.6))
    ax.text(wall_x - 22, (surface_y + base_y) / 2, "cell flow", rotation=90, fontsize=8,
            color=INK, ha="right", va="center")
    ax.annotate("stem-cell niche\n(high Wnt)", xy=((wall_x + right_x) / 2, base_y),
                xytext=((wall_x + right_x) / 2 + 45, base_y + 40), fontsize=8, color=INK,
                ha="left", arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    ax.annotate("shedding", xy=(right_x + 40, surface_y - 4), xytext=(right_x + 20, surface_y - 60),
                fontsize=8, color=INK, arrowprops=dict(arrowstyle="-|>", color=INK, lw=0.8))
    ax.text(nx * dx / 2, 20, "gut lumen: O$_2$ sink", fontsize=8, color="white",
            ha="center", va="center")
    vessels = np.argwhere(types == VESSEL)
    vr, vc = vessels[np.argmax(vessels[:, 0])]               # capillary below the crypt base
    ax.annotate("capillary (O$_2$, glucose)", xy=((vc + 0.5) * dx, (vr + 0.5) * dx),
                xytext=(6, (vr + 6) * dx), fontsize=8, color=INK, ha="left",
                arrowprops=dict(arrowstyle="-", color=INK, lw=0.8))
    ax.text(nx * dx - 6, surface_y + 45, "BMP", color=red * 0.8, fontsize=9, ha="right",
            fontweight="bold")
    ax.text(nx * dx - 6, base_y - 20, "Wnt", color=blue * 0.8, fontsize=9, ha="right",
            fontweight="bold")
    ax.set_xticks([0, 100, 200])
    ax.set_yticks([0, 200, 400])
    ax.tick_params(labelsize=7, colors=MUTED)
    ax.set_xlabel("µm", fontsize=8, color=MUTED)
    for spine in ax.spines.values():
        spine.set_color("#c7cdd4")


# ---------------------------------------------------------------- (C) signalling network
def draw_network(ax):
    ax.set_xlim(0, 1.12)
    n = {}
    n["Wnt"] = box(ax, 0.06, 0.86, 0.09, 0.09, "Wnt", "env")
    n["APC"] = box(ax, 0.20, 0.86, 0.09, 0.09, "APC", "tsg", bold=True, mutable=True)
    n["bcat"] = box(ax, 0.35, 0.86, 0.11, 0.09, "β-catenin", "core")
    n["EGF"] = box(ax, 0.06, 0.63, 0.09, 0.09, "EGF", "env")
    n["KRAS"] = box(ax, 0.20, 0.63, 0.09, 0.09, "KRAS", "onc", bold=True, mutable=True)
    n["ERK"] = box(ax, 0.35, 0.63, 0.09, 0.09, "ERK", "core")
    n["S"] = box(ax, 0.51, 0.745, 0.11, 0.11, "mitogenic\ndrive S", "core", fs=8.5)
    n["MYC"] = box(ax, 0.66, 0.86, 0.09, 0.09, "MYC", "core")
    n["CycD"] = box(ax, 0.66, 0.63, 0.11, 0.09, "CycD–CDK4", "core", fs=8.5)
    n["Rb"] = box(ax, 0.82, 0.63, 0.07, 0.09, "Rb", "core")
    n["E2F"] = box(ax, 0.82, 0.86, 0.08, 0.09, "E2F", "core", bold=True)
    n["CycE"] = box(ax, 0.96, 0.745, 0.09, 0.09, "CycE", "core")
    n["Sphase"] = box(ax, 1.05, 0.93, 0.12, 0.09, "S-phase entry\n(E2F > 0.5)", "out", fs=8)

    n["BMP"] = box(ax, 0.06, 0.40, 0.09, 0.09, "BMP", "env")
    n["SMAD4"] = box(ax, 0.20, 0.40, 0.10, 0.09, "SMAD4", "tsg", bold=True, mutable=True)
    n["contact"] = box(ax, 0.06, 0.24, 0.10, 0.09, "cell\ncontact", "env", fs=8.5)
    n["stress"] = box(ax, 0.07, 0.07, 0.13, 0.10, "DNA damage,\nhypoxia, ARF", "env", fs=8)
    n["TP53"] = box(ax, 0.24, 0.07, 0.09, 0.09, "TP53", "tsg", bold=True, mutable=True)
    n["KLF4"] = box(ax, 0.46, 0.50, 0.09, 0.09, "KLF4", "brake")
    n["CKI"] = box(ax, 0.56, 0.31, 0.19, 0.14, "CDK inhibitors\np15 · p21 · p27", "brake", fs=8.5)
    n["apop"] = box(ax, 0.56, 0.07, 0.15, 0.09, "apoptosis", "out")
    n["MLH1"] = box(ax, 0.85, 0.27, 0.15, 0.12, "MLH1 (MMR)\nloss → mutation\nrate × 100",
                    "tsg", fs=7.8, mutable=True)
    n["evasion"] = box(ax, 1.02, 0.27, 0.16, 0.12, "B2M loss → no MHC-I\nCD274 gain → PD-L1\n(immune evasion)",
                       "tsg", fs=7.6, mutable=True)

    link(ax, n["Wnt"], n["APC"], "inh")
    link(ax, n["APC"], n["bcat"], "inh")
    link(ax, n["EGF"], n["KRAS"])
    link(ax, n["KRAS"], n["ERK"])
    link(ax, n["bcat"], n["S"])
    link(ax, n["ERK"], n["S"])
    link(ax, n["S"], n["MYC"])
    link(ax, n["S"], n["CycD"])
    link(ax, n["MYC"], n["CycD"])
    link(ax, n["CycD"], n["Rb"], "inh")
    link(ax, n["Rb"], n["E2F"], "inh")
    link(ax, n["E2F"], n["CycE"], rad=-0.3)
    link(ax, n["CycE"], n["Rb"], "inh", rad=-0.3)
    link(ax, n["E2F"], n["Sphase"])
    link(ax, n["MYC"], n["E2F"])
    ax.text(0.96, 0.6, "E2F–CycE–Rb positive\nfeedback → bistable\nrestriction-point switch",
            fontsize=7.2, color=MUTED, ha="center", va="top", style="italic")

    link(ax, n["BMP"], n["SMAD4"])
    link(ax, n["SMAD4"], n["CKI"], label="p15", label_pos=0.4)
    link(ax, n["contact"], n["CKI"], label="p27", label_pos=0.55)
    link(ax, n["stress"], n["TP53"])
    link(ax, n["TP53"], n["CKI"], label="p21", label_pos=0.5)
    link(ax, n["TP53"], n["apop"])
    link(ax, n["bcat"], n["KLF4"], "inh", rad=0.0)
    link(ax, n["KLF4"], n["CKI"], label="p21", label_pos=0.45, label_offset=(0.03, 0))
    link(ax, n["CKI"], n["CycD"], "inh", color=STYLE["brake"][1])
    link(ax, n["CKI"], n["CycE"], "inh", color=STYLE["brake"][1], rad=0.25)

    handles = [plt.Rectangle((0, 0), 1, 1, fc=STYLE[k][0], ec=STYLE[k][1], lw=1.2, ls=ls)
               for k, ls in (("env", "-"), ("core", "-"), ("brake", "-"), ("tsg", "--"),
                             ("onc", "--"), ("out", "-"))]
    labels = ["environment input", "proliferation signal", "brake",
              "tumour suppressor (mutable)", "oncogene (mutable)", "cell decision"]
    handles += [plt.Line2D([], [], color=INK, marker=">", ms=5, lw=1.2),
                plt.Line2D([], [], color=INK, marker="|", ms=8, mew=1.6, lw=1.2)]
    labels += ["activates", "inhibits"]
    ax.legend(handles, labels, loc="lower right", bbox_to_anchor=(1.0, -0.02), fontsize=7.2,
              ncol=2, frameon=False, handlelength=1.6, columnspacing=1.0)


# ---------------------------------------------------------------- (D) update loop
def draw_loop(ax):
    steps = [
        ("env", "1  Vessels & fields (every 0.5 h)", "VEGF from hypoxic cells → sprout, tip migration,\n"
                                                    "perfusion after 12 h → O$_2$ / glucose re-solved"),
        ("core", "2  Intracellular ODEs", "all cells, exponential predictor–corrector\n"
                                          "Δt$_{ODE}$ = 0.0025 h (error < 5 % vs Radau)"),
        ("out", "3  Cell cycle", "G1 →(E2F > 0.5)→ S 8 h → G2 4 h → M 1 h\n"
                                 "G2 held while DNA damage > 0.5"),
        ("brake", "4  Death (competing risks)", "apoptosis ∝ p53 · necrosis O$_2$ < 0.5 mmHg\n"
                                                "anoikis off the layer (KRAS: 99 % protected)"),
        ("layer", "5  Division", "chain: push toward surface, shed at the end\n"
                                 "misoriented: 1 % (APC$^{-/-}$: 20 %) → off the layer\n"
                                 "off-layer: push ≤ 3 sites · stroma only if\n"
                                 "SMAD4$^{-/-}$ & TP53$^{-/-}$"),
        ("tsg", "6  Mutation", "both daughters: μ = 10$^{-3}$/allele, LOH 10 μ, KRAS 0.05 μ,\n"
                               "MLH1$^{-/-}$ × 100; passengers raise mutation burden"),
        ("brake", "7  Immune", "recruit from vessels by chemokine; CD8 T kill ∝\n"
                               "neoantigens × MHC-I; NK kill MHC-I-negative cells"),
        ("env", "8  Milestones", "checked every step; adenoma / carcinoma\nmust persist 48 h"),
    ]
    heights = [0.08, 0.085, 0.085, 0.085, 0.13, 0.085, 0.085, 0.075]
    gap = 0.025
    y = 0.95
    patches = []
    for (kind, title, body), h in zip(steps, heights):
        p = box(ax, 0.47, y - h / 2, 0.86, h, "", kind)
        ax.text(0.06, y - 0.012, title, fontsize=9.2, fontweight="bold", color=INK, va="top")
        ax.text(0.06, y - 0.038, body, fontsize=8, color=INK, va="top", linespacing=1.3)
        patches.append(p)
        y -= h + gap
    for a, b in zip(patches[:-1], patches[1:]):
        link(ax, a, b)
    (_, y_first), (_, y_last) = _centre(patches[0]), _centre(patches[-1])
    ax.plot([0.905, 0.95, 0.95], [y_last, y_last, y_first], color=MUTED, lw=1.3, ls="--")
    ax.add_patch(FancyArrowPatch((0.95, y_first), (0.905, y_first), arrowstyle=ACT,
                                 mutation_scale=14, color=MUTED, lw=1.3))
    ax.text(0.975, 0.5, "repeat every Δt = 0.1 h", rotation=270, fontsize=8.5, color=MUTED,
            va="center", ha="center")


# ---------------------------------------------------------------- (E) progression
def draw_progression(ax):
    stages = [
        ("layer", "Normal crypt", "Wnt-dependent proliferation\nat the base; KLF4 / BMP\nstop it higher up"),
        ("tsg", "Dysplastic crypt", "Wnt-independent division;\nmisoriented daughters\ndie by anoikis"),
        ("onc", "Adenoma", "detached cells survive\nand fill the crypt / lumen\n(≥ 30 cells, 48 h)"),
        ("brake", "Carcinoma", "basement membrane breached;\ncells grow in the stroma\n(≥ 10 cells, 48 h)"),
    ]
    hits = ["APC$^{-/-}$", "+ KRAS*", "+ SMAD4$^{-/-}$\n+ TP53$^{-/-}$"]
    xs = np.linspace(0.11, 0.89, len(stages))
    patches = []
    for x, (kind, title, body) in zip(xs, stages):
        p = box(ax, x, 0.45, 0.19, 0.78, "", kind)
        ax.text(x, 0.74, title, fontsize=10, fontweight="bold", color=INK, ha="center")
        ax.text(x, 0.36, body, fontsize=9, color=INK, ha="center", va="center",
                linespacing=1.3)
        patches.append(p)
    for a, b, label in zip(patches[:-1], patches[1:], hits):
        link(ax, a, b, lw=2.0)
        (x0, _), (x1, _) = _centre(a), _centre(b)
        ax.text((x0 + x1) / 2, 0.93, label, fontsize=8.5, color=INK, ha="center", va="top",
                fontweight="bold")


def main() -> None:
    plt.rcParams["font.family"] = "DejaVu Sans"
    fig = plt.figure(figsize=(18, 13.5))
    fig.patch.set_facecolor("white")
    fig.text(0.01, 0.985, "Colon-crypt tumorigenesis model: methods overview", fontsize=16,
             fontweight="bold", color=INK, va="top")

    draw_architecture(panel(fig, [0.01, 0.56, 0.37, 0.38], "A", "Multiscale hybrid model"))
    axb = fig.add_axes([0.42, 0.56, 0.2, 0.38])
    axb.text(-0.02, 1.0, "B", fontsize=15, fontweight="bold", color=INK,
             transform=axb.transAxes, va="bottom", ha="right")
    axb.text(0.06, 1.0, "Crypt section (model fields)", fontsize=12, color=INK,
             transform=axb.transAxes, va="bottom")
    draw_crypt(axb)
    draw_network(panel(fig, [0.01, 0.2, 0.62, 0.32], "C",
                       "Intracellular signalling and mutable driver genes"))
    draw_loop(panel(fig, [0.66, 0.2, 0.33, 0.74], "D", "Update loop per time step"))
    draw_progression(panel(fig, [0.01, 0.01, 0.98, 0.15], "E",
                           "Progression that emerges from successive hits"))

    out = Path("docs/figures")
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / "methods_overview.png", dpi=150)
    print(f"wrote {out / 'methods_overview.png'}")


if __name__ == "__main__":
    main()
