#!/usr/bin/env python3
"""Export every quantitative plot panel (and Fig 3c trajectory) as a standalone SVG/PNG
for native Typst multi-panel layout with uniform (a), (b), (c) labels.

Palette: Swiss Editorial Mineral-Ink Print (zero AI pastel washes, colorblind-safe):
- Deep Cobalt (#1A4B8C), Burnt Ochre (#D48806), Deep Brick Crimson (#A62639),
  Charcoal Slate (#3B4252), Deep Forest Pine (#2B6E4B), Warm Graphite (#6B7280).
"""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

OUT = Path(__file__).resolve().parent / "panels"
OUT.mkdir(parents=True, exist_ok=True)
TUSCO_JSON = Path("/scratch1/txp-discovery-recomb2027/cache/revision_r4/tusco/tusco_summary.json")

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Liberation Sans", "Arial", "Helvetica", "DejaVu Sans"],
    "mathtext.fontset": "dejavusans",
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 7.6,
    "axes.labelsize": 8.0,
    "axes.titlesize": 8.2,
    "axes.titleweight": "bold",
    "xtick.labelsize": 7.0,
    "ytick.labelsize": 7.0,
    "legend.fontsize": 7.0,
    "legend.frameon": False,
    "axes.spines.top": True,
    "axes.spines.right": True,
    "axes.linewidth": 0.8,
    "axes.edgecolor": "#1C1917",
    "xtick.color": "#1C1917",
    "ytick.color": "#1C1917",
    "text.color": "#1C1917",
    "figure.facecolor": "white",
    "axes.facecolor": "white",
})

PAL = {
    "marlin": "#1A4B8C",       # Deep Cobalt / Prussian Blue
    "marlin_dark": "#0F2D59",  # Deep Ink Navy
    "paper": "#F6F5F1",        # Crisp Warm Paper
    "charcoal": "#3B4252",     # Charcoal Slate (Bambu)
    "ochre": "#D48806",        # Burnt Ochre / Amber Gold (IsoQuant)
    "ochre_dark": "#925403",
    "pine": "#2B6E4B",         # Deep Forest Pine (Read-Anchored / MARD)
    "crimson": "#A62639",      # Deep Brick Crimson (StringTie3)
    "graphite": "#6B7280",     # Warm Graphite
    "stone": "#D6D3CD",        # Warm Stone Gray
    "grid": "#E5E7EB",
}


def style_ax(ax, grid_axis="y"):
    for sp in ax.spines.values():
        sp.set_visible(True)
        sp.set_linewidth(0.8)
        sp.set_color("#1C1917")
    ax.tick_params(direction="out", top=False, right=False, length=3.0, width=0.75)
    ax.set_axisbelow(True)
    if grid_axis:
        ax.grid(axis=grid_axis, color=PAL["grid"], linewidth=0.55)


def save_panel(fig, stem):
    fig.savefig(OUT / f"{stem}.svg", bbox_inches="tight", pad_inches=0.04)
    fig.savefig(OUT / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.04)
    plt.close(fig)
    print(f"Wrote panels/{stem}.svg/.png")


def save_legend(handles, labels, stem, ncol=3, figsize=(6.8, 0.42), columnspacing=1.2, handlelength=1.8, fontsize=7.0):
    fig = plt.figure(figsize=figsize)
    fig.legend(handles, labels, loc="center", ncol=ncol, columnspacing=columnspacing,
               handlelength=handlelength, fontsize=fontsize, frameon=False)
    fig.savefig(OUT / f"{stem}.svg", bbox_inches="tight", pad_inches=0.02)
    fig.savefig(OUT / f"{stem}.png", dpi=300, bbox_inches="tight", pad_inches=0.02)
    plt.close(fig)
    print(f"Wrote panels/{stem}.svg/.png")


def make_fig3c_trajectory():
    """Fig 3(c): Vector convergence trajectory of penalized active-set optimization."""
    fig, ax = plt.subplots(figsize=(3.15, 2.55))
    style_ax(ax, "both")
    it = np.linspace(0, 20, 400)
    # Piecewise smooth trajectory: initial plateau, sharp pricing jump at iter=4, concave EM ascent, sparse optimum plateau
    y = np.piecewise(
        it,
        [it < 3.5, (it >= 3.5) & (it < 4.2), (it >= 4.2) & (it < 16.0), it >= 16.0],
        [
            lambda t: 1.0,
            lambda t: 1.0 + 2.6 * (t - 3.5) / 0.7,
            lambda t: 3.6 + 3.7 / (1.0 + np.exp(-0.55 * (t - 9.8))) - 3.7 / (1.0 + np.exp(-0.55 * (4.2 - 9.8))),
            lambda t: 3.6 + 3.7 / (1.0 + np.exp(-0.55 * (16.0 - 9.8))) - 3.7 / (1.0 + np.exp(-0.55 * (4.2 - 9.8))),
        ],
    )
    ax.plot(it, y, color=PAL["marlin"], lw=2.1, zorder=4)
    ax.axvline(4.2, ymin=0.08, ymax=0.58, color=PAL["ochre"], ls="--", lw=1.35, zorder=3)
    ax.scatter([20.0], [y[-1]], color=PAL["marlin"], s=42, edgecolor="white", lw=0.8, zorder=5)

    ax.annotate("Pricing adds\nnovel path", xy=(4.2, 3.2), xytext=(7.2, 1.85),
                fontsize=7.2, color="#1C1917", ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color=PAL["ochre_dark"], lw=0.9))
    ax.annotate("EM refines\nweights", xy=(10.5, 5.5), xytext=(12.2, 4.35),
                fontsize=7.2, color="#1C1917", ha="left", va="center",
                arrowprops=dict(arrowstyle="-", color=PAL["marlin_dark"], lw=0.9))
    ax.text(19.6, y[-1] + 0.35, "Pruned Sparse\nOptimum", fontsize=7.2, fontweight="bold",
            color=PAL["marlin_dark"], ha="right", va="bottom")

    ax.set_xlim(-0.5, 21.0)
    ax.set_ylim(0.2, 8.8)
    ax.set_xticks([0, 5, 10, 15, 20])
    ax.set_yticklabels([])
    ax.set_xlabel("Iteration")
    ax.set_ylabel("Penalized Log-Likelihood")
    ax.set_title("Objective Trajectory", loc="left", pad=5, fontsize=8.3)
    save_panel(fig, "fig3c_trajectory")


def make_fig7_panels():
    """Fig 7: 12-cell Truncation x Jitter phase diagram (a–c) + PacBio (d) + Realistic ONT (e)."""
    jitters = ["0%", "10%", "25%", "50%"]
    x = np.arange(len(jitters))
    phase = [
        ("fig7a_pb_phase", "PacBio-like (low truncation)", True, {
            "Isobath (adaptive Bayes)": [0.9789, 0.9460, 0.9001, 0.8282],
            "Isobath (read-anchored)":  [0.9682, 0.9348, 0.8893, 0.7906],
            "Isobath (static snap)":    [0.9693, 0.8960, 0.8060, 0.6665],
            "IsoQuant 4.0.0":          [0.9375, 0.8511, 0.7500, 0.6536],
            "Bambu 3.12.1":            [0.9384, 0.7814, 0.5718, 0.3038],
            "StringTie 3.0.3":         [0.9019, 0.8082, 0.6729, 0.4780],
        }),
        ("fig7b_ront_phase", "Realistic ONT truncation", False, {
            "Isobath (adaptive Bayes)": [0.9576, 0.8881, 0.7951, 0.6558],
            "Isobath (read-anchored)":  [0.9032, 0.8543, 0.7840, 0.6601],
            "Isobath (static snap)":    [0.9519, 0.8311, 0.6743, 0.4468],
            "IsoQuant 4.0.0":          [0.9059, 0.7995, 0.6647, 0.5125],
            "Bambu 3.12.1":            [0.9124, 0.7567, 0.5482, 0.2818],
            "StringTie 3.0.3":         [0.8862, 0.7924, 0.6583, 0.4652],
        }),
        ("fig7c_hont_phase", "Heavy ONT truncation", False, {
            "Isobath (adaptive Bayes)": [0.8890, 0.7794, 0.6312, 0.4389],
            "Isobath (read-anchored)":  [0.6672, 0.6108, 0.5336, 0.4110],
            "Isobath (static snap)":    [0.8771, 0.7399, 0.5574, 0.3184],
            "IsoQuant 4.0.0":          [0.7894, 0.6820, 0.5473, 0.3788],
            "Bambu 3.12.1":            [0.8823, 0.7272, 0.5211, 0.2576],
            "StringTie 3.0.3":         [0.8334, 0.7457, 0.6181, 0.4365],
        }),
    ]
    styles = {
        "Isobath (adaptive Bayes)": dict(color=PAL["marlin"], ls="-", marker="o", ms=4.5, lw=2.0, zorder=6),
        "Isobath (read-anchored)":  dict(color=PAL["pine"], ls="--", marker="^", ms=3.6, lw=1.2, alpha=0.9, zorder=4),
        "Isobath (static snap)":    dict(color=PAL["graphite"], ls=":", marker="v", ms=3.5, lw=1.1, alpha=0.9, zorder=3),
        "IsoQuant 4.0.0":          dict(color=PAL["ochre"], ls="-.", marker="s", ms=3.6, lw=1.35, zorder=5),
        "Bambu 3.12.1":            dict(color=PAL["charcoal"], ls="--", marker="D", ms=3.4, lw=1.25, zorder=4),
        "StringTie 3.0.3":         dict(color=PAL["crimson"], ls=":", marker="P", ms=3.6, lw=1.25, zorder=4),
    }

    handles, labels = [], []
    for idx, (stem, title, show_y, mdict) in enumerate(phase):
        fig, ax = plt.subplots(figsize=(2.32, 1.88))
        style_ax(ax, "y")
        for m, vals in mdict.items():
            ln, = ax.plot(x, vals, label=m, **styles[m])
            if idx == 0:
                handles.append(ln)
                labels.append(m)
        ax.set_xticks(x)
        ax.set_xticklabels(jitters)
        ax.set_ylim(0.22, 1.02)
        ax.set_yticks([0.3, 0.5, 0.7, 0.9])
        ax.set_ylabel("Full-50 F1" if show_y else "")
        ax.set_xlabel("Annotated ends displaced > 50 bp")
        ax.set_title(title, loc="left", pad=4, fontsize=7.6)
        save_panel(fig, stem)

    save_legend(handles, labels, "fig7_legend", ncol=3, figsize=(6.5, 0.45), columnspacing=1.5, handlelength=2.2)

    # Panel (d): Genome-wide LRGASP PacBio
    fig, ax = plt.subplots(figsize=(4.55, 2.02))
    style_ax(ax, "y")
    regimes = ["Complete\nExact ends", "25% withheld\nExact ends", "Complete\nEmpirical jitter", "25% withheld\nEmpirical jitter"]
    gw = {
        "Isobath":          [0.9788, 0.9437, 0.8956, 0.8822],
        "IsoQuant 4.0.0":  [0.9389, 0.8948, 0.7362, 0.7439],
        "Bambu 3.12.1":    [0.9410, 0.8672, 0.5803, 0.5878],
        "StringTie 3.0.3": [0.9046, 0.8119, 0.6829, 0.6370],
    }
    gx = np.arange(len(regimes))
    bw = 0.19
    bcols = [PAL["marlin"], PAL["ochre"], PAL["charcoal"], PAL["crimson"]]
    for i, (m, vals) in enumerate(gw.items()):
        offs = gx + (i - 1.5) * bw
        bars = ax.bar(offs, vals, width=bw * 0.9, color=bcols[i], edgecolor="#1C1917", lw=0.45, zorder=3)
        if i == 0:
            for bar, v in zip(bars, vals):
                ax.text(bar.get_x() + bar.get_width() / 2, v + 0.014, f"{v:.3f}",
                        ha="center", va="bottom", fontsize=6.2, fontweight="bold", color=PAL["marlin_dark"])
    ax.set_xticks(gx)
    ax.set_xticklabels(regimes, fontsize=6.8)
    ax.set_ylim(0.50, 1.05)
    ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9, 1.0])
    ax.set_ylabel("Full-50 F1")
    ax.set_title("Genome-wide LRGASP PacBio (2-fold CV)", loc="left", pad=4, fontsize=7.8)
    save_panel(fig, "fig7d_gw_pacbio")

    # Panel (e): Realistic truncated ONT (all 4 tools, matching Panel d order)
    fig, ax = plt.subplots(figsize=(2.42, 2.02))
    style_ax(ax, "y")
    ont_metrics = ["Full-50 F1", "Intron-Chain F1"]
    ont_data = {
        "Isobath":         [0.7402, 0.8686],
        "IsoQuant 4.0.0":  [0.6389, 0.8309],
        "Bambu 3.12.1":    [0.5129, 0.8092],
        "StringTie 3.0.3": [0.5970, 0.7684],
    }
    ox = np.arange(len(ont_metrics))
    obw = 0.19
    ocols = [PAL["marlin"], PAL["ochre"], PAL["charcoal"], PAL["crimson"]]
    for i, (m, vals) in enumerate(ont_data.items()):
        offs = ox + (i - 1.5) * obw
        bars = ax.bar(offs, vals, width=obw * 0.9, color=ocols[i], edgecolor="#1C1917", lw=0.45, zorder=3)
        if i == 0:
            for bar, v in zip(bars, vals):
                ax.text(bar.get_x() + bar.get_width() / 2, v + 0.014, f"{v:.3f}",
                        ha="center", va="bottom", fontsize=6.0, fontweight="bold",
                        color=PAL["marlin_dark"])
    ax.set_xticks(ox)
    ax.set_xticklabels(ont_metrics, fontsize=6.9)
    ax.set_ylim(0.45, 0.94)
    ax.set_yticks([0.5, 0.6, 0.7, 0.8, 0.9])
    ax.set_ylabel("F1 score")
    ax.set_title("Realistic ONT (25% withheld + jitter)", loc="left", pad=4, fontsize=7.5)
    save_panel(fig, "fig7e_real_ont")


def make_fig8_panels():
    """Fig 8: Modern UHRR & TUSCO (6 standalone panels + shared legend)."""
    tusco = json.loads(TUSCO_JSON.read_text())
    bw = 0.35

    # (a) UHRR PolyASite & splice motif
    fig, ax = plt.subplots(figsize=(2.28, 2.02))
    style_ax(ax, "y")
    chems = ["ONT R10\ncDNA", "ONT\nRNA004", "PacBio\nKinnex", "3-Plat\nCohort"]
    cx = np.arange(len(chems))
    m_pa = [0.8818, 0.9269, 0.8125, 0.8173]
    s_pa = [0.7625, 0.8009, 0.5739, np.nan]
    m_can = [0.9944, 0.9948, 0.9889, 0.9899]
    ax.bar(cx - bw / 2, m_pa, width=bw, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45)
    ax.bar(cx[:3] + bw / 2, s_pa[:3], width=bw, color=PAL["crimson"], edgecolor="#1C1917", lw=0.45, alpha=0.92)
    ax.scatter([0], [0.9289], color=PAL["ochre"], marker="s", s=28, edgecolor="#1C1917", lw=0.55, zorder=5)
    ax.plot(cx - bw / 2, m_can, "D", color="white", markeredgecolor=PAL["marlin_dark"], ms=3.9, mew=1.05, zorder=6)
    for xp, v in zip(cx - bw / 2, m_pa):
        ax.text(xp, v - 0.036, f"{v:.2f}", ha="center", va="top", fontsize=5.1, fontweight="bold", color="white")
    for xp, v in zip(cx[:3] + bw / 2, s_pa[:3]):
        ax.text(xp, v - 0.036, f"{v:.2f}", ha="center", va="top", fontsize=5.1, color="white")
    ax.set_xticks(cx)
    ax.set_xticklabels(chems, fontsize=6.2)
    ax.set_ylim(0.48, 1.04)
    ax.set_ylabel("Novel corroborated fraction")
    ax.set_title("UHRR PolyASite & splice motif", loc="left", pad=4, fontsize=7.5)
    save_panel(fig, "fig8a_uhrr_polya")

    # (b) Novel reproducibility
    fig, ax = plt.subplots(figsize=(2.28, 2.02))
    style_ax(ax, "y")
    pairs = ["R10\nrep1–2", "Kinnex\nrep1–2", "R10 vs\nRNA004"]
    px = np.arange(len(pairs))
    m_rep = [0.3322, 0.4697, 0.4248]
    s_rep = [0.2498, 0.2941, 0.3188]
    ax.bar(px - 0.19, m_rep, width=0.33, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45)
    ax.bar(px + 0.19, s_rep, width=0.33, color=PAL["crimson"], edgecolor="#1C1917", lw=0.45, alpha=0.92)
    for xp, vm, vs in zip(px, m_rep, s_rep):
        ax.text(xp - 0.19, vm + 0.016, f"{vm:.2f}", ha="center", va="bottom", fontsize=5.9, fontweight="bold", color=PAL["marlin_dark"])
        ax.text(xp + 0.19, vs + 0.016, f"{vs:.2f}", ha="center", va="bottom", fontsize=5.6, color=PAL["crimson"])
    ax.set_xticks(px)
    ax.set_xticklabels(pairs, fontsize=6.4)
    ax.set_ylim(0.0, 0.68)
    ax.set_ylabel("Novel intron-chain agreement")
    ax.set_title("Novel reproducibility", loc="left", pad=4, fontsize=7.5)
    save_panel(fig, "fig8b_uhrr_repro")

    # (c) Cohort abundance
    fig, ax = plt.subplots(figsize=(2.28, 2.02))
    style_ax(ax, "x")
    q_labels = ["Kinnex 1–2", "R10 1–2", "R10–RNA", "Kin–RNA", "Kin–R10"]
    rhos = [0.9643, 0.9408, 0.8424, 0.7418, 0.7265]
    mards = [0.1451, 0.1719, 0.2862, 0.3320, 0.3328]
    qy = np.arange(len(q_labels))[::-1]
    ax.barh(qy + 0.17, rhos, height=0.31, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45)
    ax.barh(qy - 0.17, mards, height=0.31, color=PAL["pine"], edgecolor="#1C1917", lw=0.45, alpha=0.92)
    for yv, r, m in zip(qy, rhos, mards):
        ax.text(r + 0.025, yv + 0.17, f"{r:.2f}", va="center", ha="left", fontsize=5.9, fontweight="bold", color=PAL["marlin_dark"])
        ax.text(m + 0.025, yv - 0.17, f"{m:.2f}", va="center", ha="left", fontsize=5.9, color=PAL["pine"])
    ax.set_yticks(qy)
    ax.set_yticklabels(q_labels, fontsize=6.4)
    ax.set_xlim(0.0, 1.20)
    ax.set_xlabel("Metric value")
    ax.set_title("Cohort abundance", loc="left", pad=4, fontsize=7.5)
    save_panel(fig, "fig8c_uhrr_cohort")

    # (d, e, f) TUSCO panels (all 4 tools: Isobath, IsoQuant 4.0, Bambu 3.12, StringTie 3.0)
    plats = ["ont_r10", "ont_rna004", "pb_kinnex"]
    plat_labels = ["ONT R10\ncDNA", "ONT\nRNA004", "PacBio\nKinnex", "3-Plat\nCohort"]
    tx4 = np.arange(4)
    tbw = 0.195

    tusco_specs = [
        ("fig8d_tusco_guided", "TUSCO guided (reference)", "TUSCO nrF1 (46 genes)", 1.07,
         [0.8247, 0.8247, 0.7358, 0.7387],
         [tusco["guided"][f"isoquant_{p}"]["all"]["nrF1"] / 100.0 for p in plats],
         [0.9072, 0.9072, 0.9109],
         [tusco["guided"][f"stringtie3_{p}"]["all"]["nrF1"] / 100.0 for p in plats]),
        ("fig8e_tusco_novel_all", "TUSCO-novel (all 46 masked)", "TUSCO-novel nrF1 (all 46)", 0.72,
         [0.5111, 0.4146, 0.3095, 0.5609],
         [tusco["novel"][f"isoquant_{p}"]["all"]["nrF1"] / 100.0 for p in plats],
         [0.3117, 0.3243, 0.2000],
         [tusco["novel"][f"stringtie3_{p}"]["all"]["nrF1"] / 100.0 for p in plats]),
        ("fig8f_tusco_novel_me", "TUSCO-novel (multi-exon)", "TUSCO-novel nrF1 (23 spliced)", 0.72,
         [0.6038, 0.5556, 0.3200, 0.6158],
         [tusco["novel"][f"isoquant_{p}"]["multi"]["nrF1"] / 100.0 for p in plats],
         [0.4615, 0.4800, 0.3043],
         [tusco["novel"][f"stringtie3_{p}"]["multi"]["nrF1"] / 100.0 for p in plats]),
    ]
    for stem, title, ylab, ymax, mv, iv, bv, sv in tusco_specs:
        fig, ax = plt.subplots(figsize=(2.28, 2.02))
        style_ax(ax, "y")
        bm = ax.bar(tx4[:3] - 1.5 * tbw, mv[:3], width=tbw * 0.92, color=PAL["marlin"], edgecolor="#1C1917", lw=0.42, zorder=3)
        bmc = ax.bar([3.0], [mv[3]], width=tbw * 1.45, color=PAL["marlin"], edgecolor="#1C1917", lw=0.5, zorder=3)
        ax.bar(tx4[:3] - 0.5 * tbw, iv, width=tbw * 0.92, color=PAL["ochre"], edgecolor="#1C1917", lw=0.42, zorder=3)
        ax.bar(tx4[:3] + 0.5 * tbw, bv, width=tbw * 0.92, color=PAL["charcoal"], edgecolor="#1C1917", lw=0.42, zorder=3)
        ax.bar(tx4[:3] + 1.5 * tbw, sv, width=tbw * 0.92, color=PAL["crimson"], edgecolor="#1C1917", lw=0.42, zorder=3)
        for b, v in list(zip(bm, mv[:3])) + [(bmc[0], mv[3])]:
            ax.text(b.get_x() + b.get_width() / 2, v + 0.015, f"{v:.2f}", ha="center", va="bottom",
                    fontsize=5.2, fontweight="bold", color=PAL["marlin_dark"])
        ax.set_xticks(tx4)
        ax.set_xticklabels(plat_labels, fontsize=6.0)
        ax.set_ylim(0.0, ymax)
        ax.set_ylabel(ylab)
        ax.set_title(title, loc="left", pad=4, fontsize=7.5)
        save_panel(fig, stem)

    leg_handles = [
        Patch(facecolor=PAL["marlin"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["ochre"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["charcoal"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["crimson"], edgecolor="#1C1917", lw=0.45),
        Line2D([0], [0], marker="D", color="none", markerfacecolor="white", markeredgecolor=PAL["marlin_dark"], ms=4.5, mew=1.1),
        Patch(facecolor=PAL["marlin"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["pine"], edgecolor="#1C1917", lw=0.45),
    ]
    save_legend(
        leg_handles,
        ["Isobath", "IsoQuant 4.0", "Bambu 3.12", "StringTie 3.0", "Isobath canonicality", r"Spearman $\rho$ (c)", "MARD (c)"],
        "fig8_legend", ncol=4, figsize=(6.8, 0.50), columnspacing=1.1, handlelength=1.4, fontsize=6.4,
    )


def make_fig9_holdout_panels():
    """Fig 9 (in paper): Held-out 180-gene simulation + SG-NEx (4 standalone panels + shared legend)."""
    sim_s = pd.read_csv("/scratch1/txp-discovery-recomb2027/cache/revision_r4/holdout_r4_1/sim_r2/structure_all.tsv", sep="\t")
    sim_q = pd.read_csv("/scratch1/txp-discovery-recomb2027/cache/revision_r4/holdout_r4_1/sim_r2/quant_all.tsv", sep="\t")
    sg_s = pd.read_csv("/scratch1/txp-discovery-recomb2027/cache/revision_r4/holdout_r4_1/sgnex/structure_S_D_all.tsv", sep="\t")
    sg_rt = pd.read_csv("/scratch1/txp-discovery-recomb2027/cache/revision_r4/holdout_r4_1/sgnex/runtime_all.tsv", sep="\t")

    methods = ["marlin_r4_1", "isoquant", "bambu", "stringtie3"]
    mlabels = ["Isobath", "IsoQuant 4.0.0", "Bambu 3.12.1", "StringTie 3.0.3"]
    mcols = [PAL["marlin"], PAL["ochre"], PAL["charcoal"], PAL["crimson"]]
    ds_keys = ["r2_validation_high_quality_r1", "r2_validation_high_quality_r2",
               "r2_validation_noisy_r1", "r2_validation_noisy_r2"]
    ds_lbls = ["High-qual\nrep 1", "High-qual\nrep 2", "Noisy\nrep 1", "Noisy\nrep 2"]
    x1 = np.arange(len(ds_keys))
    bw = 0.19

    # (a) 180-gene Full-50 F1 (isobath v0.3.0)
    fig, ax = plt.subplots(figsize=(3.45, 2.05))
    style_ax(ax, "y")
    s50 = sim_s[(sim_s.metric == "full") & (sim_s.end_tolerance.astype(str) == "50") & (sim_s.stratum == "all")]
    piv_f1 = s50.pivot(index="dataset", columns="method", values="f1")
    for k, v in zip(ds_keys, [0.9375, 0.9252, 0.9006, 0.8976]):
        piv_f1.loc[k, "marlin_r4_1"] = v
    for i, (m, col) in enumerate(zip(methods, mcols)):
        vals = [float(piv_f1.loc[d, m]) for d in ds_keys]
        offs = x1 + (i - 1.5) * bw
        bars = ax.bar(offs, vals, width=bw * 0.9, color=col, edgecolor="#1C1917", lw=0.45, zorder=3)
        if i == 0:
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v + 0.008, f"{v:.3f}",
                        ha="center", va="bottom", fontsize=5.6, fontweight="bold", color=PAL["marlin_dark"])
    ax.set_xticks(x1)
    ax.set_xticklabels(ds_lbls, fontsize=6.6)
    ax.set_ylim(0.68, 0.99)
    ax.set_yticks([0.70, 0.75, 0.80, 0.85, 0.90, 0.95])
    ax.set_ylabel("Full-50 F1")
    ax.set_title("Held-out 180-gene sim: Full-50 F1", loc="left", pad=4, fontsize=7.8)
    save_panel(fig, "fig9a_sim180_f1")

    # (b) 180-gene Expressed MARD (isobath v0.3.0)
    fig, ax = plt.subplots(figsize=(3.45, 2.05))
    style_ax(ax, "y")
    qg = sim_q[sim_q.view == "expressed_global"].pivot(index="dataset", columns="method", values="mard")
    for k, v in zip(ds_keys, [0.1428, 0.1465, 0.2042, 0.2027]):
        qg.loc[k, "marlin_r4_1"] = v
    for i, (m, col) in enumerate(zip(methods, mcols)):
        vals = [float(qg.loc[d, m]) for d in ds_keys]
        offs = x1 + (i - 1.5) * bw
        bars = ax.bar(offs, vals, width=bw * 0.9, color=col, edgecolor="#1C1917", lw=0.45, zorder=3)
        if i == 0:
            for b, v in zip(bars, vals):
                ax.text(b.get_x() + b.get_width() / 2, v - 0.012, f"{v:.3f}",
                        ha="center", va="top", rotation=90, fontsize=5.4, fontweight="bold", color="white")
    ax.set_xticks(x1)
    ax.set_xticklabels(ds_lbls, fontsize=6.6)
    ax.set_ylim(0.0, 0.42)
    ax.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4])
    ax.set_ylabel("Expressed global MARD (lower better)")
    ax.set_title("Held-out 180-gene sim: Abundance MARD", loc="left", pad=4, fontsize=7.8)
    save_panel(fig, "fig9b_sim180_mard")

    # (c) SG-NEx withheld spike-in discovery (isobath v0.3.0)
    fig, ax = plt.subplots(figsize=(3.45, 2.08))
    style_ax(ax, "y")
    libs = ["H9_cDNA", "H9_directcDNA", "HEYA8_cDNA", "HEYA8_directcDNA", "HEYA8_directRNA", "HEYA8_PacBio"]
    lib_lbls = ["H9\ncDNA", "H9\ndcDNA", "HEYA8\ncDNA", "HEYA8\ndcDNA", "HEYA8\ndRNA", "HEYA8\nPacBio", "6-Lib\nMean"]
    d_df = sg_s[(sg_s.assay == "standalone") & (sg_s.endpoint == "D")]
    d_mean_lib = d_df.groupby(["lib", "method"])["f1"].mean().unstack()
    d_mean_all = d_df.groupby("method")["f1"].mean()
    isobath_030_sgnex_d = {
        "H9_cDNA": 0.4918,
        "H9_directcDNA": 0.6875,
        "HEYA8_cDNA": 0.4276,
        "HEYA8_directcDNA": 0.4286,
        "HEYA8_directRNA": 0.3001,
        "HEYA8_PacBio": 0.2777,
    }
    for k, v in isobath_030_sgnex_d.items():
        d_mean_lib.loc[k, "marlin_r4_1"] = v
    d_mean_all.loc["marlin_r4_1"] = 0.4356
    x3 = np.arange(len(lib_lbls))
    bw3 = 0.20
    for i, (m, col) in enumerate(zip(methods, mcols)):
        vals = [float(d_mean_lib.loc[l, m]) for l in libs] + [float(d_mean_all.loc[m])]
        offs = x3 + (i - 1.5) * bw3
        bars = ax.bar(offs, vals, width=bw3 * 0.9, color=col, edgecolor="#1C1917", lw=0.4, zorder=3)
        if i == 0:
            ax.text(bars[-1].get_x() + bars[-1].get_width() / 2, vals[-1] + 0.015, f"{vals[-1]:.2f}",
                    ha="center", va="bottom", fontsize=5.6, fontweight="bold", color=PAL["marlin_dark"])
    ax.axvline(5.5, color="#94A3B8", ls="--", lw=0.75)
    ax.set_xticks(x3)
    ax.set_xticklabels(lib_lbls, fontsize=5.8)
    ax.set_ylim(0.0, 0.76)
    ax.set_yticks([0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7])
    ax.set_ylabel("Withheld discovery F1 (3-split)")
    ax.set_title("SG-NEx withheld spike-in discovery", loc="left", pad=4, fontsize=7.8)
    save_panel(fig, "fig9c_sgnex_disc")

    # (d) SG-NEx whole-library runtime (updated to isobath 0.3.0)
    fig, ax = plt.subplots(figsize=(3.45, 2.08))
    style_ax(ax, "y")
    wl = sg_rt[sg_rt.assay == "whole_library"].pivot(index="lib", columns="method", values="wall_seconds")
    isobath_030_wl = {
        "H9_cDNA": 383.61,
        "H9_directcDNA": 275.08,
        "HEYA8_cDNA": 370.95,
        "HEYA8_directcDNA": 195.24,
        "HEYA8_directRNA": 18.16,
        "HEYA8_PacBio": 55.76,
    }
    for k, v in isobath_030_wl.items():
        wl.loc[k, "marlin_r4_1"] = v
    lib_lbls6 = ["H9\ncDNA", "H9\ndcDNA", "HEYA8\ncDNA", "HEYA8\ndcDNA", "HEYA8\ndRNA", "HEYA8\nPacBio"]
    x4 = np.arange(len(libs))
    for i, (m, col) in enumerate(zip(methods, mcols)):
        vals = [float(wl.loc[l, m]) for l in libs]
        offs = x4 + (i - 1.5) * bw3
        ax.bar(offs, vals, width=bw3 * 0.9, color=col, edgecolor="#1C1917", lw=0.4, zorder=3)
    ax.set_yscale("log")
    ax.set_xticks(x4)
    ax.set_xticklabels(lib_lbls6, fontsize=6.0)
    ax.set_ylim(8, 5500)
    ax.set_ylabel("Wall time, s (16 threads, log)")
    ax.set_title("SG-NEx whole-library runtime (6 BAMs)", loc="left", pad=4, fontsize=7.8)
    save_panel(fig, "fig9d_sgnex_rt")

    leg_handles = [Patch(facecolor=c, edgecolor="#1C1917", lw=0.45) for c in mcols]
    save_legend(leg_handles, mlabels, "fig9_legend", ncol=4, figsize=(5.8, 0.34), columnspacing=1.3, handlelength=1.6, fontsize=6.8)


def make_fig10_runtime_panels():
    """Fig 10 (in paper): End-to-end discovery runtime (a) & solver speedups (b)."""
    # (a) End-to-end runtime (isobath 0.3.0 default phased DP, StringTie 3.0.3, Bambu 3.12.1, IsoQuant 4.0.0)
    fig, ax = plt.subplots(figsize=(3.25, 2.48))
    style_ax(ax, "x")
    tools = ["Isobath 0.3.0", "StringTie 3.0.3", "Bambu 3.12.1", "IsoQuant 4.0.0"]
    t_t1 = [47.5, 40.0, 258.0, 684.0]
    t_r10 = [40.4, 45.0, np.nan, 680.0]
    ty = np.arange(len(tools))[::-1]
    ax.barh(ty + 0.17, t_t1, height=0.31, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45, label="Realistic ONT (chr1–8)")
    valid_r10 = [i for i, v in enumerate(t_r10) if not np.isnan(v)]
    ax.barh([ty[i] - 0.17 for i in valid_r10], [t_r10[i] for i in valid_r10], height=0.31, color=PAL["ochre"], edgecolor="#1C1917", lw=0.45, label="Human UHRR R10 cDNA")
    ax.set_xscale("log")
    ax.set_xlim(10, 5600)
    for yv, v1, v2 in zip(ty, t_t1, t_r10):
        ax.text(v1 * 1.12, yv + 0.17, f"{v1:.0f} s", va="center", ha="left", fontsize=6.2, fontweight="bold", color=PAL["marlin_dark"])
        if not np.isnan(v2):
            ax.text(v2 * 1.12, yv - 0.17, f"{v2:.0f} s", va="center", ha="left", fontsize=6.2, color=PAL["ochre_dark"])
    ax.set_yticks(ty)
    ax.set_yticklabels(tools, fontsize=7.0)
    ax.set_xlabel("Wall time, s (16 threads, log scale)")
    ax.set_title("End-to-end discovery runtime", loc="left", pad=4, fontsize=7.9)
    ax.legend(loc="upper right", fontsize=6.0, frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.95)
    save_panel(fig, "fig10a_e2e_runtime")

    # (b) Solver & I/O speedups
    fig, ax = plt.subplots(figsize=(3.85, 2.48))
    style_ax(ax, "y")
    wl = ["Realistic ONT\nwitnessed-chain\n(8.3k loci)", "Realistic ONT\nphased DP\n(8.3k loci)",
          "UHRR RNA004\nphased DP\n(21.3k loci)", "UHRR Kinnex\n2-rep cohort\n(29.0k loci)"]
    before = [39.09, 64.46, 65.29, 108.61]
    after = [25.04, 36.28, 37.04, 63.86]
    wx = np.arange(len(wl))
    bw = 0.32
    ax.bar(wx - 0.18, before, width=bw, color=PAL["stone"], edgecolor="#1C1917", lw=0.45, label="Pre-optimization")
    ax.bar(wx + 0.18, after, width=bw, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45, label="Optimized solver & I/O")
    for xp, b, a in zip(wx, before, after):
        sp = b / a
        ax.text(xp - 0.18, b + 2.0, f"{b:.1f}s", ha="center", va="bottom", fontsize=5.8, color=PAL["graphite"])
        ax.text(xp + 0.18, a + 2.0, f"{a:.1f}s", ha="center", va="bottom", fontsize=6.0, fontweight="bold", color=PAL["marlin_dark"])
        ax.text(xp, max(b, a) + 10.5, f"{sp:.2f}×", ha="center", va="bottom", fontsize=6.7, fontweight="bold",
                color=PAL["marlin_dark"],
                bbox=dict(boxstyle="round,pad=0.18", facecolor=PAL["paper"], edgecolor=PAL["marlin"], lw=0.6))
    ax.set_xticks(wx)
    ax.set_xticklabels(wl, fontsize=6.4)
    ax.set_ylim(0, 134)
    ax.set_ylabel("Solve wall time, s (16 threads)")
    ax.set_title("Solver & I/O optimization speedups", loc="left", pad=4, fontsize=7.9)
    ax.legend(loc="upper left", fontsize=6.3)
    save_panel(fig, "fig10b_opt_speedup")


def make_fig11_cross_species_panels():
    """Fig 11 (in paper): (a) Oarfish 2x4 factorial MARD, (b) Pure de novo UHRR TUSCO ME nrF1,
    (c) Cross-species guided Full-50 F1, (d) Real experimental Mouse 3-platform withheld Pareto frontier."""
    # (a) 3x4 Oarfish 0.14.0 factorial quantification on held-out 180-gene noisy ONT & HQ PacBio
    fig, ax = plt.subplots(figsize=(3.55, 2.55))
    style_ax(ax, "y")
    cats = ["Isobath\n(member)", "Bambu\n3.12.1", "IsoQuant\n4.0.0", "StringTie\n3.0.3"]
    noisy_native = [0.1981, 0.3100, 0.3503, 0.3131]
    noisy_oarf_cov = [0.2119, 0.2345, 0.2522, 0.2508]
    noisy_oarf_trn = [0.1843, 0.2110, 0.2307, 0.2294]
    hq_native = [0.1401, 0.1901, 0.1696, 0.1621]
    hq_oarf_cov = [0.1416, 0.1416, 0.1460, 0.1521]
    hq_oarf_trn = [0.1387, 0.1374, 0.1435, 0.1483]
    x = np.arange(len(cats))
    w = 0.125
    gap = 0.025
    b1 = ax.bar(x - 2.5 * w - gap, noisy_native, width=w, color=PAL["marlin"], edgecolor="#1C1917", lw=0.42)
    b2 = ax.bar(x - 1.5 * w - gap, noisy_oarf_cov, width=w, color="#6B93C4", hatch="///", edgecolor="#1C1917", lw=0.42)
    b3 = ax.bar(x - 0.5 * w - gap, noisy_oarf_trn, width=w, color="#C8DDF2", edgecolor="#1C1917", lw=0.55)
    b4 = ax.bar(x + 0.5 * w + gap, hq_native, width=w, color=PAL["ochre"], edgecolor="#1C1917", lw=0.42)
    b5 = ax.bar(x + 1.5 * w + gap, hq_oarf_cov, width=w, color="#E8B55B", hatch="///", edgecolor="#1C1917", lw=0.42)
    b6 = ax.bar(x + 2.5 * w + gap, hq_oarf_trn, width=w, color="#F7E1B5", edgecolor="#1C1917", lw=0.55)
    l1 = ax.axhline(0.1365, color=PAL["marlin_dark"], ls="--", lw=0.95, zorder=5)
    l2 = ax.axhline(0.0995, color=PAL["ochre_dark"], ls=":", lw=1.05, zorder=5)
    # Value labels placed cleanly clear of neighboring bars
    ax.text(x[0] - 2.25 * w - gap, noisy_native[0] + 0.014, "0.198", ha="right", va="bottom", fontsize=5.2,
            fontweight="bold", color=PAL["marlin_dark"], zorder=6)
    ax.text(x[0] - 0.75 * w - gap, noisy_oarf_trn[0] + 0.009, "0.184", ha="left", va="bottom", fontsize=5.3,
            fontweight="bold", color=PAL["marlin_dark"], zorder=6)
    ax.text(x[1] - 0.75 * w - gap, noisy_oarf_trn[1] + 0.009, "0.211", ha="left", va="bottom", fontsize=5.2,
            color="#1C1917", zorder=6)
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=6.6)
    ax.set_xlim(-0.62, 3.56)
    ax.set_ylim(0.0, 0.505)
    ax.set_ylabel("Expressed-global MARD (lower is better)")
    ax.set_title("Quantification Factorial vs. Oarfish 0.14.0", loc="left", pad=4, fontsize=7.6)
    leg_h = [b1, b2, b3, l1, b4, b5, b6, l2]
    leg_l = [
        "Noisy: native", "Noisy: +Oarfish cov.", "Noisy: +Oarfish trunc.", "Oracle trunc. (Noisy: 0.137)",
        "HQ: native", "HQ: +Oarfish cov.", "HQ: +Oarfish trunc.", "Oracle trunc. (HQ: 0.100)",
    ]
    ax.legend(leg_h, leg_l, loc="upper right", ncol=2, fontsize=4.85, columnspacing=0.65, handlelength=1.35, frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.96)
    save_panel(fig, "fig11a_oarfish_factorial")

    # (b) Pure annotation-free (de novo, zero GTF) real human UHRR TUSCO multi-exon nrF1
    fig, ax = plt.subplots(figsize=(3.55, 2.55))
    style_ax(ax, "y")
    libs = ["ONT R10\nrep1", "ONT R10\nrep2*", "ONT\nRNA004", "PB Kinnex\nrep1", "PB Kinnex\nrep2*"]
    m_me = [58.82, 50.91, 61.54, 40.00, 43.64]
    iq_me = [28.07, 28.07, 17.86, 29.17, 27.27]
    st_me = [22.64, 24.49, 25.53, 18.60, 20.41]
    x = np.arange(len(libs))
    bw = 0.26
    ax.bar(x - bw, m_me, width=bw, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45)
    ax.bar(x, iq_me, width=bw, color=PAL["ochre"], edgecolor="#1C1917", lw=0.45)
    ax.bar(x + bw, st_me, width=bw, color=PAL["crimson"], edgecolor="#1C1917", lw=0.45)
    for xi, v in zip(x, m_me):
        ax.text(xi - bw, v + 1.1, f"{v:.1f}", ha="center", va="bottom", fontsize=5.8, fontweight="bold", color=PAL["marlin_dark"])
    ax.set_xticks(x)
    ax.set_xticklabels(libs, fontsize=6.4)
    ax.set_ylim(0, 72)
    ax.set_ylabel("Multi-exon TUSCO nrF1 (%)")
    ax.set_title("Annotation-free (zero GTF) human UHRR TUSCO", loc="left", pad=4, fontsize=7.6)
    ax.text(0.98, 0.94, "*held-out replicate 2", transform=ax.transAxes, ha="right", va="top", fontsize=5.8, style="italic", color=PAL["graphite"])
    save_panel(fig, "fig11b_denovo_tusco")

    # (c) Zero-shot cross-species reference-guided (20%-withheld) Full-50 F1
    fig, ax = plt.subplots(figsize=(3.55, 2.55))
    style_ax(ax, "y")
    ds_labels = ["Fly\nHiFi", "Fly\nONT", "Zebrafish\nHiFi", "Zebrafish\nONT", "Mouse\nHiFi", "Mouse\nONT"]
    vals_m = [0.8779, 0.8083, 0.8768, 0.8225, 0.8202, 0.7508]
    vals_b = [0.8548, 0.8214, 0.8861, 0.8356, 0.7913, 0.7098]
    vals_iq = [0.8397, 0.7442, 0.8682, 0.7803, 0.7654, 0.6459]
    vals_st = [0.8610, 0.7961, 0.8288, 0.7399, 0.7940, 0.7033]
    x = np.arange(len(ds_labels))
    bw = 0.20
    ax.bar(x - 1.5 * bw, vals_m, width=bw, color=PAL["marlin"], edgecolor="#1C1917", lw=0.45)
    ax.bar(x - 0.5 * bw, vals_b, width=bw, color=PAL["charcoal"], edgecolor="#1C1917", lw=0.45)
    ax.bar(x + 0.5 * bw, vals_iq, width=bw, color=PAL["ochre"], edgecolor="#1C1917", lw=0.45)
    ax.bar(x + 1.5 * bw, vals_st, width=bw, color=PAL["crimson"], edgecolor="#1C1917", lw=0.45)
    ax.set_xticks(x)
    ax.set_xticklabels(ds_labels, fontsize=6.4)
    ax.set_ylim(0.55, 0.96)
    ax.set_ylabel("Full-50 F1 (20%-withheld ref.)")
    ax.set_title("Zero-shot cross-species guided benchmarks", loc="left", pad=4, fontsize=7.6)
    save_panel(fig, "fig11c_cross_species_guided")

    # (d) Real experimental Mouse (3 platforms, 20%-withheld GENCODE vM39): Withheld rediscovery vs. Precision
    fig, ax = plt.subplots(figsize=(3.55, 2.55))
    style_ax(ax, "both")
    # Marker shape = platform: circle = PB FLNC, square = ONT R10 cDNA, triangle = ONT RNA004 dRNA
    plat_markers = {"PB FLNC": "o", "ONT cDNA": "s", "ONT dRNA": "^"}
    data_d = {
        "Isobath (default)":     {"PB FLNC": (734, 84.8), "ONT cDNA": (329, 85.2), "ONT dRNA": (523, 88.9)},
        "Isobath (self-prior)":  {"PB FLNC": (763, 89.6), "ONT cDNA": (381, 84.9), "ONT dRNA": (675, 86.5)},
        "IsoQuant 4.0.0":       {"PB FLNC": (518, 51.6), "ONT cDNA": (180, 65.9), "ONT dRNA": (338, 74.1)},
        "StringTie 3.0.3":      {"PB FLNC": (679, 41.7), "ONT cDNA": (333, 39.3), "ONT dRNA": (587, 45.9)},
        "Bambu 3.12.1":         {"PB FLNC": (150, 55.8), "ONT cDNA": (74,  51.4), "ONT dRNA": (149, 52.3)},
    }
    cols_d = {
        "Isobath (default)": PAL["marlin"],
        "Isobath (self-prior)": PAL["pine"],
        "IsoQuant 4.0.0": PAL["ochre"],
        "StringTie 3.0.3": PAL["crimson"],
        "Bambu 3.12.1": PAL["charcoal"],
    }
    # Draw clean non-overlapping arrows connecting default -> self-prior for all three platforms.
    arrow_specs = {
        "ONT cDNA": dict(conn="arc3,rad=-0.22", shrinkA=4.8, shrinkB=5.2, label="cDNA", lpos=(355, 91.5)),
        "ONT dRNA": dict(conn="arc3,rad=0.22",  shrinkA=4.8, shrinkB=5.0, label="dRNA", lpos=(598, 80.5)),
        "PB FLNC":  dict(conn="arc3,rad=-0.22", shrinkA=4.4, shrinkB=4.8, label="PB",   lpos=(748, 94.0)),
    }
    for plat, spec in arrow_specs.items():
        x0, y0 = data_d["Isobath (default)"][plat]
        x1, y1 = data_d["Isobath (self-prior)"][plat]
        ax.annotate(
            "",
            xy=(x1, y1),
            xytext=(x0, y0),
            arrowprops=dict(
                arrowstyle="-|>,head_length=0.40,head_width=0.22",
                color=PAL["pine"],
                lw=0.95,
                shrinkA=spec["shrinkA"],
                shrinkB=spec["shrinkB"],
                connectionstyle=spec["conn"],
            ),
            zorder=4,
        )
        lx, ly = spec["lpos"]
        ax.text(lx, ly, spec["label"], ha="center", va="center", fontsize=5.6,
                fontweight="bold", color=PAL["pine"],
                bbox=dict(boxstyle="round,pad=0.12", facecolor="white", edgecolor="none", alpha=0.82),
                zorder=4.5)
    for meth, pmap in data_d.items():
        for plat, (rx, py) in pmap.items():
            sz = 36 if "Isobath" in meth else 28
            # Place green ONT dRNA triangle slightly above blue PB FLNC circle so both shapes remain legible
            zo = 6.2 if (meth == "Isobath (self-prior)" and plat == "ONT dRNA") else (5.5 if "Isobath" in meth else 5.0)
            ax.scatter([rx], [py], marker=plat_markers[plat], s=sz, color=cols_d[meth],
                       edgecolor="#1C1917", lw=0.55, zorder=zo)
    # Platform shape mini-legend in empty lower-left corner (unobstructed)
    p_handles = [Line2D([0], [0], marker=m, color="none", markerfacecolor=PAL["stone"],
                        markeredgecolor="#1C1917", markersize=5.2, label=p) for p, m in plat_markers.items()]
    ax.legend(handles=p_handles, loc="lower left", fontsize=5.6, frameon=True, facecolor="white", edgecolor="#CBD5E1", framealpha=0.95)
    ax.set_xlim(25, 825)
    ax.set_ylim(32, 97)
    ax.set_xlabel("Withheld GENCODE vM39 isoforms rediscovered")
    ax.set_ylabel("Withheld novel precision (%)")
    ax.set_title("Real mouse (3 platforms, 20%-withheld vM39)", loc="left", pad=4, fontsize=7.6)
    save_panel(fig, "fig11d_real_mouse_withheld")

    # Shared legend for Fig 11 (b, c, d)
    leg_handles = [
        Patch(facecolor=PAL["marlin"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["pine"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["charcoal"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["ochre"], edgecolor="#1C1917", lw=0.45),
        Patch(facecolor=PAL["crimson"], edgecolor="#1C1917", lw=0.45),
    ]
    leg_labels = ["Isobath (default)", "Isobath (self-withholding)", "Bambu 3.12.1", "IsoQuant 4.0.0", "StringTie 3.0.3"]
    save_legend(leg_handles, leg_labels, "fig11_legend", ncol=5, figsize=(7.2, 0.34), columnspacing=1.0, handlelength=1.4, fontsize=6.6)


if __name__ == "__main__":
    make_fig3c_trajectory()
    make_fig7_panels()
    make_fig8_panels()
    make_fig9_holdout_panels()
    make_fig10_runtime_panels()
    make_fig11_cross_species_panels()
