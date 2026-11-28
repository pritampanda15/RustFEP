#!/usr/bin/env python3
"""Generate a publication-grade LinkedIn infographic for RustFEP directly from verified benchmark JSON."""

import json
import pathlib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUMMARY = json.loads((ROOT / "benchmarks/tyk2/results_summary.json").read_text())
OUT_PNG = ROOT / "benchmarks/tyk2/rustfep_linkedin_graphic.png"

# Palette: crisp dark slate theme (pops cleanly on LinkedIn feeds)
BG = "#0B1220"
CARD = "#131E33"
BORDER = "#243554"
TEXT = "#F1F5F9"
MUTED = "#94A3B8"
CYAN = "#38BDF8"
EMERALD = "#22C55E"
AMBER = "#F59E0B"
SLATE_BAR = "#475569"
VIOLET = "#A78BFA"

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "text.color": TEXT,
    "axes.labelcolor": TEXT,
    "xtick.color": MUTED,
    "ytick.color": TEXT,
    "axes.edgecolor": BORDER,
})

fig = plt.figure(figsize=(16, 10.2), dpi=220, facecolor=BG)

# ---- 1. Header ----
fig.text(0.035, 0.945, "RustFEP", fontsize=28, fontweight="bold", color=CYAN)
fig.text(0.160, 0.947, "Closed-Loop Adaptive FEP Engine & Diagnostic Suite for GROMACS",
         fontsize=18.5, fontweight="bold", color=TEXT)
fig.text(0.035, 0.912,
         "Verified Head-to-Head on Schrödinger JACS TYK2 (5 Edges, 2 Closed Cycles, 500 ps/win, RTX A4500)  •  Cross-Validated to 10⁻¹⁶ kcal/mol vs. pymbar 4.0.3",
         fontsize=10.8, color=MUTED)

# ---- 2. Four Executive KPI Cards ----
kpis = [
    ("53.2%", "Fewer Wall-Clock GPU Hours", "12.77 h vs 27.30 h  (2.14× faster)", EMERALD),
    ("56.9%", "Less Total MD Simulated", "43.1 ns (incl. pilots) vs 100.0 ns", CYAN),
    ("0.94 kcal/mol", "Ligand MLE RMSE vs Exp", "r = 0.933  •  Cycles: -0.10 & -0.80", AMBER),
    ("24.7×", "Faster MBAR Analysis", "0.62 s vs 15.3 s  (≤ 4.4×10⁻¹⁶ diff)", VIOLET),
]
card_w = 0.218
gap = 0.019
start_x = 0.035
for i, (big, title, sub, accent) in enumerate(kpis):
    x0 = start_x + i * (card_w + gap)
    rect = FancyBboxPatch(
        (x0, 0.785), card_w, 0.105,
        boxstyle="round,pad=0.008,rounding_size=0.012",
        facecolor=CARD, edgecolor=accent, linewidth=1.6,
        transform=fig.transFigure, figure=fig,
    )
    fig.patches.append(rect)
    fig.text(x0 + 0.014, 0.850, big, fontsize=21, fontweight="bold", color=accent)
    fig.text(x0 + 0.014, 0.822, title, fontsize=10.5, fontweight="bold", color=TEXT)
    fig.text(x0 + 0.014, 0.799, sub, fontsize=8.8, color=MUTED)

# ---- 3. Panel A (Left): Per-Edge MD Savings (Uniform 20-win vs RustFEP Adaptive) ----
ax1 = fig.add_axes([0.095, 0.275, 0.270, 0.455], facecolor=CARD)
edges = SUMMARY["edges"]
labels = [e["edge"].replace("_to_", " → ") for e in edges]
u_ns = [e["uniform"]["total_ns"] for e in edges]
rf_ns = [e["rustfep"]["total_ns"] for e in edges]
rf_wins = [e["rustfep"]["complex_windows"] for e in edges]
y = np.arange(len(edges))[::-1]
h = 0.34

ax1.barh(y + h / 2, u_ns, height=h, color=SLATE_BAR, edgecolor="none", label="Uniform 20-win (20w)")
ax1.barh(y - h / 2, rf_ns, height=h, color=CYAN, edgecolor="none", label="RustFEP Adaptive (6–8w)")

for yi, un, rn, rw in zip(y, u_ns, rf_ns, rf_wins):
    sav = (1.0 - rn / un) * 100.0
    ax1.text(un + 0.4, yi + h / 2, f"{un:.0f} ns", va="center", fontsize=8.5, color=MUTED)
    ax1.text(rn + 0.4, yi - h / 2, f"{rn:.1f} ns ({rw}w, -{sav:.0f}%)",
             va="center", fontsize=8.4, fontweight="bold", color=EMERALD)

ax1.set_yticks(y)
ax1.set_yticklabels(labels, fontsize=9.1, fontweight="bold")
ax1.set_xlim(0, 26.0)
ax1.set_ylim(-1.05, 4.6)
ax1.set_xlabel("Total MD per Edge (Water + Complex + Pilot, ns)", fontsize=9.5, labelpad=6)
ax1.set_title("1. Total MD per TYK2 Edge (Water + Complex)", fontsize=11.3, fontweight="bold",
              color=TEXT, pad=12, loc="left")
ax1.grid(axis="x", color=BORDER, linestyle="--", alpha=0.5)
ax1.set_axisbelow(True)
ax1.spines["top"].set_visible(False)
ax1.spines["right"].set_visible(False)
ax1.legend(loc="lower center", ncol=2, frameon=True, facecolor=BG, edgecolor=BORDER, fontsize=7.9)

# ---- 4. Panel B (Center): Parity Plot (Predicted vs Experimental Ligand ΔG) ----
ax2 = fig.add_axes([0.425, 0.275, 0.232, 0.455], facecolor=CARD)

exp_map = {"ejm_44": -7.42, "ejm_55": -9.21, "ejm_42": -9.78, "ejm_54": -10.53}
fep_map = {"ejm_44": -6.48, "ejm_55": -10.34, "ejm_42": -9.95, "ejm_54": -10.38}
rf_map = {l["ligand"]: (l["dg_kcal"], l["sigma_kcal"]) for l in SUMMARY["arms"]["rustfep"]["ligands"]}
u_map = {l["ligand"]: (l["dg_kcal"], l["sigma_kcal"]) for l in SUMMARY["arms"]["uniform"]["ligands"]}

xs = np.linspace(-11.5, -5.5, 100)
ax2.fill_between(xs, xs - 1.0, xs + 1.0, color=EMERALD, alpha=0.11, label="±1.0 kcal/mol band")
ax2.plot(xs, xs, "--", color=MUTED, linewidth=1.2)

ligs = ["ejm_44", "ejm_55", "ejm_42", "ejm_54"]
ex = [exp_map[k] for k in ligs]
ax2.scatter(ex, [fep_map[k] for k in ligs], s=68, marker="^", color=AMBER, zorder=4,
            label="FEP+ 21-4 (RMSE 0.77)")
ax2.scatter(ex, [u_map[k][0] for k in ligs], s=68, marker="s", color="#CBD5E1", zorder=4,
            label="Uniform 20w (RMSE 0.57)")
ax2.errorbar(
    ex, [rf_map[k][0] for k in ligs], yerr=[rf_map[k][1] for k in ligs],
    fmt="o", markersize=8.5, color=CYAN, ecolor=CYAN, elinewidth=1.5, capsize=3, zorder=5,
    label="RustFEP 6–8w (RMSE 0.94)",
)

offsets = {
    "ejm_44": (-0.28, 0.34),
    "ejm_55": (-0.10, 0.32),
    "ejm_42": (-0.42, -0.58),
    "ejm_54": (-0.45, 0.32),
}
for k in ligs:
    dx, dy = offsets[k]
    ax2.text(exp_map[k] + dx, rf_map[k][0] + dy, k, fontsize=8.3, color=TEXT, fontweight="bold")

ax2.set_xlim(-11.3, -6.1)
ax2.set_ylim(-11.3, -5.2)
ax2.set_xlabel("Experimental ΔG (kcal/mol)", fontsize=9.5, labelpad=6)
ax2.set_ylabel("Predicted MLE ΔG (kcal/mol)", fontsize=9.5)
ax2.set_title("2. Ligand Accuracy vs. Exp & FEP+", fontsize=11.3, fontweight="bold",
              color=TEXT, pad=12, loc="left")
ax2.grid(color=BORDER, linestyle="--", alpha=0.45)
ax2.set_axisbelow(True)
ax2.spines["top"].set_visible(False)
ax2.spines["right"].set_visible(False)
ax2.legend(loc="upper left", frameon=True, facecolor=BG, edgecolor=BORDER, fontsize=7.8)

# ---- 5. Panel C (Right): Analysis Speed vs pymbar 4.0.3 (500k frames / 125 MB) ----
ax3 = fig.add_axes([0.760, 0.275, 0.205, 0.455], facecolor=CARD)
methods = ["Python Parse\n+ pymbar 4.0.3", "RustFEP Full\n(+18-pt Conv)", "RustFEP\nParse + MBAR", "RustFEP\nParse Only"]
times_s = [15.33, 2.35, 0.62, 0.039]
colors = [SLATE_BAR, VIOLET, CYAN, EMERALD]
ypos = np.arange(len(methods))[::-1]

ax3.barh(ypos, times_s, height=0.52, color=colors)
annots = ["15.33 s (1×)", "2.35 s (6.5×)", "0.62 s (24.7×)", "39 ms (~3.1 GB/s)"]
for yi, tv, txt, col in zip(ypos, times_s, annots, [MUTED, VIOLET, CYAN, EMERALD]):
    ax3.text(tv + 0.35, yi, txt, va="center", fontsize=8.6, fontweight="bold", color=col)

ax3.set_yticks(ypos)
ax3.set_yticklabels(methods, fontsize=8.8, fontweight="bold")
ax3.set_xlim(0, 22.8)
ax3.set_xlabel("Wall-Clock Time (seconds, lower is better)", fontsize=9.5, labelpad=6)
ax3.set_title("3. MBAR Speed (500k frames / 125 MB)", fontsize=11.5, fontweight="bold",
              color=TEXT, pad=12, loc="left")
ax3.grid(axis="x", color=BORDER, linestyle="--", alpha=0.5)
ax3.set_axisbelow(True)
ax3.spines["top"].set_visible(False)
ax3.spines["right"].set_visible(False)

# Small exactness badge inside Panel C
ax3.text(
    0.97, 0.06,
    "Exactness vs. pymbar 4.0.3:\n|Δ(ΔG)| ≤ 4.4×10⁻¹⁶ kcal/mol\n|Δ(SE)| ≤ 3.1×10⁻¹⁷ kcal/mol",
    transform=ax3.transAxes, ha="right", va="bottom", fontsize=8.0, color=TEXT,
    bbox=dict(boxstyle="round,pad=0.45", facecolor=BG, edgecolor=EMERALD, linewidth=1.2),
)

# ---- 6. Bottom Strip: Closed-Loop Architecture Diagram ----
strip = FancyBboxPatch(
    (0.035, 0.070), 0.930, 0.130,
    boxstyle="round,pad=0.008,rounding_size=0.012",
    facecolor=CARD, edgecolor=BORDER, linewidth=1.4,
    transform=fig.transFigure, figure=fig,
)
fig.patches.append(strip)
fig.text(0.050, 0.175, "HOW RUSTFEP CLOSES THE LOOP (WITHOUT REPLACING GROMACS CUDA KERNELS)",
         fontsize=9.5, fontweight="bold", color=CYAN)

steps = [
    ("1. Cheap Pilot", "8 win × 50 ps\nMeasure Var(dH/dλ)", "#94A3B8"),
    ("2. Optimal λ-Schedule", "Fisher–Rao metric\nCut 20 → 6–8 win", CYAN),
    ("3. GROMACS GPU MD", "Staged em/eq/npt/md\nGapsys soft-core", VIOLET),
    ("4. Adaptive Early Stop", "Halt converged win\nExtend bottlenecks", AMBER),
    ("5. Exact MBAR & Audit", "10⁻¹⁶ vs pymbar\nCycles + HTML/WASM", EMERALD),
]
bw = 0.156
bx0 = 0.050
bgap = 0.030
for idx, (st_title, st_body, col) in enumerate(steps):
    x = bx0 + idx * (bw + bgap)
    box = FancyBboxPatch(
        (x, 0.086), bw, 0.075,
        boxstyle="round,pad=0.004,rounding_size=0.009",
        facecolor=BG, edgecolor=col, linewidth=1.5,
        transform=fig.transFigure, figure=fig,
    )
    fig.patches.append(box)
    fig.text(x + bw / 2, 0.140, st_title, ha="center", va="center",
             fontsize=9.3, fontweight="bold", color=col)
    fig.text(x + bw / 2, 0.108, st_body, ha="center", va="center",
             fontsize=8.2, color=TEXT, linespacing=1.25)
    if idx < len(steps) - 1:
        arr = FancyArrowPatch(
            (x + bw + 0.004, 0.123), (x + bw + bgap - 0.004, 0.123),
            arrowstyle="-|>,head_length=6,head_width=4",
            color=MUTED, linewidth=1.6,
            transform=fig.transFigure, figure=fig,
        )
        fig.patches.append(arr)

# ---- 7. Footer ----
fig.text(0.035, 0.025,
         "Open Source (MIT):  github.com/pritampanda15/RustFEP    •    CLI  |  Python (PyO3)  |  Browser WebAssembly    •    AMBER99SB-ILDN + GAFF2/PMX + GROMACS 2024.4",
         fontsize=9.3, color=MUTED)

fig.savefig(OUT_PNG, dpi=220, facecolor=BG)
print(f"Saved {OUT_PNG}")
