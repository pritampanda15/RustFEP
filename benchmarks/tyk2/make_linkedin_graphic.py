#!/usr/bin/env python3
"""Generate an Apple-style Bento Grid LinkedIn infographic for RustFEP from verified benchmark JSON.

Renders crisp HTML + inline SVG charts via headless Google Chrome at 2x Retina DPI.
"""

import json
import pathlib
import subprocess
import tempfile

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUMMARY = json.loads((ROOT / "benchmarks/tyk2/results_summary.json").read_text())
OUT_PNG = ROOT / "benchmarks/tyk2/rustfep_linkedin_graphic.png"


def build_edge_bars_svg(edges: list[dict]) -> str:
    """Panel 1: Clean Apple-style rounded horizontal pill comparison bars."""
    w, h = 550, 350
    pad_l, pad_r, pad_t, pad_b = 132, 54, 10, 28
    plot_w = w - pad_l - pad_r
    max_ns = 20.0

    def sx(val: float) -> float:
        return pad_l + (val / max_ns) * plot_w

    parts = [f'<svg viewBox="0 0 {w} {h}" style="width:100%;height:100%;display:block;" preserveAspectRatio="xMidYMid meet" xmlns="http://www.w3.org/2000/svg">']

    # Subtle vertical gridlines (0, 5, 10, 15, 20 ns)
    for tick in (0, 5, 10, 15, 20):
        x = sx(tick)
        stroke = "#EBEBF0" if tick > 0 else "#D2D2D7"
        parts.append(f'<line x1="{x:.1f}" y1="{pad_t}" x2="{x:.1f}" y2="{h - pad_b}" stroke="{stroke}" stroke-width="1"/>')
        parts.append(
            f'<text x="{x:.1f}" y="{h - 8}" text-anchor="middle" font-size="11.5" '
            f'fill="#86868B" font-weight="500">{tick} ns</text>'
        )

    row_h = (h - pad_t - pad_b) / len(edges)
    bar_h = 15

    for i, e in enumerate(edges):
        yc = pad_t + (i + 0.5) * row_h
        label = e["edge"].replace("_to_", " → ")
        u_ns = e["uniform"]["total_ns"]
        rf_ns = e["rustfep"]["total_ns"]
        rf_w = e["rustfep"]["complex_windows"]
        sav = (1.0 - rf_ns / u_ns) * 100.0

        # Edge label
        parts.append(
            f'<text x="{pad_l - 13}" y="{yc + 4:.1f}" text-anchor="end" '
            f'font-size="12.5" font-weight="600" fill="#1D1D1F">{label}</text>'
        )

        # Uniform bar (top of pair)
        y_u = yc - bar_h - 3
        wu = sx(u_ns) - pad_l
        parts.append(
            f'<rect x="{pad_l:.1f}" y="{y_u:.1f}" width="{wu:.1f}" height="{bar_h}" '
            f'rx="5.5" fill="#E5E5EA"/>'
        )
        parts.append(
            f'<text x="{pad_l + wu + 9:.1f}" y="{y_u + 11.5:.1f}" font-size="11.5" '
            f'font-weight="500" fill="#86868B">{u_ns:.0f} ns</text>'
        )

        # RustFEP bar (bottom of pair)
        y_r = yc + 3
        wr = sx(rf_ns) - pad_l
        parts.append(
            f'<rect x="{pad_l:.1f}" y="{y_r:.1f}" width="{wr:.1f}" height="{bar_h}" '
            f'rx="5.5" fill="#0071E3"/>'
        )
        parts.append(
            f'<text x="{pad_l + wr + 9:.1f}" y="{y_r + 11.5:.1f}" font-size="12" '
            f'font-weight="600" fill="#1D1D1F">{rf_ns:.1f} ns '
            f'<tspan fill="#0071E3" font-weight="600">−{sav:.0f}%</tspan>'
            f'<tspan fill="#86868B" font-weight="500"> · {rf_w}w</tspan></text>'
        )

    parts.append("</svg>")
    return "\n".join(parts)


def build_parity_svg(summary: dict) -> str:
    """Panel 2: Minimal Apple-grade parity scatter plot."""
    w, h = 435, 355
    pad_l, pad_r, pad_t, pad_b = 50, 16, 10, 42
    plot_w = w - pad_l - pad_r
    plot_h = h - pad_t - pad_b

    xmin, xmax = -11.3, -6.2
    ymin, ymax = -11.3, -5.3

    def sx(val: float) -> float:
        return pad_l + (val - xmin) / (xmax - xmin) * plot_w

    def sy(val: float) -> float:
        return pad_t + (ymax - val) / (ymax - ymin) * plot_h

    exp_map = {"ejm_44": -7.42, "ejm_55": -9.21, "ejm_42": -9.78, "ejm_54": -10.53}
    fep_map = {"ejm_44": -6.48, "ejm_55": -10.34, "ejm_42": -9.95, "ejm_54": -10.38}
    rf_map = {l["ligand"]: (l["dg_kcal"], l["sigma_kcal"]) for l in summary["arms"]["rustfep"]["ligands"]}
    u_map = {l["ligand"]: (l["dg_kcal"], l["sigma_kcal"]) for l in summary["arms"]["uniform"]["ligands"]}

    parts = [
        f'<svg viewBox="0 0 {w} {h}" style="width:100%;height:100%;display:block;" preserveAspectRatio="xMidYMid meet" xmlns="http://www.w3.org/2000/svg">',
        f'<defs><clipPath id="parityClip"><rect x="{pad_l}" y="{pad_t}" width="{plot_w}" height="{plot_h}" rx="10"/></clipPath></defs>',
    ]

    # Subtle gridlines
    for tick in (-11, -10, -9, -8, -7):
        x = sx(tick)
        parts.append(f'<line x1="{x:.1f}" y1="{pad_t}" x2="{x:.1f}" y2="{pad_t + plot_h}" stroke="#F0F0F3" stroke-width="1"/>')
        parts.append(
            f'<text x="{x:.1f}" y="{pad_t + plot_h + 18}" text-anchor="middle" '
            f'font-size="11.5" fill="#86868B" font-weight="500">{tick}</text>'
        )
    for tick in (-11, -10, -9, -8, -7, -6):
        y = sy(tick)
        parts.append(f'<line x1="{pad_l}" y1="{y:.1f}" x2="{pad_l + plot_w}" y2="{y:.1f}" stroke="#F0F0F3" stroke-width="1"/>')
        parts.append(
            f'<text x="{pad_l - 9}" y="{y + 4:.1f}" text-anchor="end" '
            f'font-size="11.5" fill="#86868B" font-weight="500">{tick}</text>'
        )

    # Axis titles
    parts.append(
        f'<text x="{pad_l + plot_w / 2:.1f}" y="{h - 4}" text-anchor="middle" '
        f'font-size="11.5" fill="#6E6E73" font-weight="500">Experimental ΔG (kcal/mol)</text>'
    )
    parts.append(
        f'<text transform="translate(14,{pad_t + plot_h / 2:.1f}) rotate(-90)" '
        f'text-anchor="middle" font-size="11.5" fill="#6E6E73" font-weight="500">Predicted MLE ΔG (kcal/mol)</text>'
    )

    # Clipped band + diagonal + points
    parts.append('<g clip-path="url(#parityClip)">')

    # ±1 kcal/mol shaded band
    band_pts = [
        (sx(-12), sy(-11)),
        (sx(-5), sy(-4)),
        (sx(-5), sy(-6)),
        (sx(-12), sy(-13)),
    ]
    pts_str = " ".join(f"{px:.1f},{py:.1f}" for px, py in band_pts)
    parts.append(f'<polygon points="{pts_str}" fill="#0071E3" fill-opacity="0.065"/>')

    # y = x diagonal
    parts.append(
        f'<line x1="{sx(-12):.1f}" y1="{sy(-12):.1f}" x2="{sx(-5):.1f}" y2="{sy(-5):.1f}" '
        f'stroke="#C7C7CC" stroke-width="1.25" stroke-dasharray="4 4"/>'
    )

    # Subtle ±1 band label along lower edge
    parts.append(
        f'<text x="{sx(-7.15):.1f}" y="{sy(-8.45):.1f}" font-size="10.5" font-weight="500" '
        f'fill="#0071E3" fill-opacity="0.72" transform="rotate(-37 {sx(-7.15):.1f} {sy(-8.45):.1f})">±1 kcal/mol</text>'
    )

    ligs = ["ejm_44", "ejm_55", "ejm_42", "ejm_54"]

    # FEP+ 21-4 (refined graphite diamond)
    for k in ligs:
        cx, cy = sx(exp_map[k]), sy(fep_map[k])
        parts.append(
            f'<polygon points="{cx:.1f},{cy - 5.8:.1f} {cx + 5.8:.1f},{cy:.1f} '
            f'{cx:.1f},{cy + 5.8:.1f} {cx - 5.8:.1f},{cy:.1f}" '
            f'fill="#FFFFFF" stroke="#1D1D1F" stroke-width="1.8"/>'
        )

    # Uniform 20w (muted aluminum dot)
    for k in ligs:
        cx, cy = sx(exp_map[k]), sy(u_map[k][0])
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="5.4" fill="#AEAEB2" stroke="#FFFFFF" stroke-width="1.8"/>'
        )

    # RustFEP (Apple Blue hero dot + subtle error bar)
    for k in ligs:
        cx = sx(exp_map[k])
        cy = sy(rf_map[k][0])
        y_hi = sy(rf_map[k][0] + rf_map[k][1])
        y_lo = sy(rf_map[k][0] - rf_map[k][1])
        parts.append(f'<line x1="{cx:.1f}" y1="{y_hi:.1f}" x2="{cx:.1f}" y2="{y_lo:.1f}" stroke="#0071E3" stroke-width="1.8"/>')
        parts.append(
            f'<circle cx="{cx:.1f}" cy="{cy:.1f}" r="6.4" fill="#0071E3" stroke="#FFFFFF" stroke-width="2.1"/>'
        )

    # Carefully placed ligand labels (generous whitespace, zero collision)
    label_pos = {
        "ejm_44": (sx(-7.42) - 11, sy(-5.93) + 4, "end"),
        "ejm_55": (sx(-9.21) + 12, sy(-8.96) + 4, "start"),
        "ejm_42": (sx(-9.78) - 11, sy(-9.78) + 16, "end"),
        "ejm_54": (sx(-10.53) + 2, sy(-9.41) - 13, "middle"),
    }
    for k, (lx, ly, anchor) in label_pos.items():
        parts.append(
            f'<text x="{lx:.1f}" y="{ly:.1f}" text-anchor="{anchor}" '
            f'font-size="11.5" font-weight="600" fill="#1D1D1F">{k}</text>'
        )

    parts.append("</g>")

    # Quiet cycle-closure pill in bottom-right of plot
    parts.append(
        f'<rect x="{pad_l + plot_w - 178}" y="{pad_t + plot_h - 34}" width="170" height="25" rx="12.5" fill="#F5F5F7"/>'
    )
    parts.append(
        f'<text x="{pad_l + plot_w - 93}" y="{pad_t + plot_h - 17.5}" text-anchor="middle" '
        f'font-size="10.5" font-weight="500" fill="#6E6E73">Cycles: −0.10 &amp; −0.80 kcal/mol</text>'
    )

    # Outer hairline frame
    parts.append(
        f'<rect x="{pad_l}" y="{pad_t}" width="{plot_w}" height="{plot_h}" rx="10" '
        f'fill="none" stroke="#E5E5EA" stroke-width="1"/>'
    )
    parts.append("</svg>")
    return "\n".join(parts)


def build_html(summary: dict) -> str:
    edges_svg = build_edge_bars_svg(summary["edges"])
    parity_svg = build_parity_svg(summary)

    # Speed panel rows (Apple Silicon Keynote horizontal progress-bar style)
    speed_rows = [
        ("Python Parse + pymbar 4.0.3", "15.33 s", "1× baseline", 100.0, "#D2D2D7", "#6E6E73"),
        ("RustFEP Full (+18-pt convergence)", "2.35 s", "6.5×", (2.35 / 15.33) * 100.0, "#8E8E93", "#1D1D1F"),
        ("RustFEP Parse + MBAR", "0.62 s", "24.7×", max((0.62 / 15.33) * 100.0, 5.0), "#0071E3", "#0071E3"),
        ("RustFEP Zero-Copy Parser", "39 ms", "3.1 GB/s", 2.2, "#1D1D1F", "#1D1D1F"),
    ]
    speed_html = []
    for title, time_str, badge, pct, bar_col, val_col in speed_rows:
        speed_html.append(f"""
        <div class="speed-item">
          <div class="speed-row-head">
            <span class="speed-name">{title}</span>
            <span class="speed-val" style="color:{val_col};">{time_str} <span class="speed-badge">{badge}</span></span>
          </div>
          <div class="speed-track">
            <div class="speed-fill" style="width:{pct:.2f}%; background:{bar_col};"></div>
          </div>
        </div>""")
    speed_block = "\n".join(speed_html)

    steps = [
        ("01", "Pilot Run", "8 windows × 50 ps to measure thermodynamic variance Var(dH/dλ)."),
        ("02", "Fisher–Rao Schedule", "Optimal non-uniform λ spacing compresses 20 windows down to 6–8."),
        ("03", "GROMACS GPU MD", "Staged em/eq/npt/md with Gapsys soft-core on native CUDA kernels."),
        ("04", "Adaptive Early Stop", "Halts converged windows live and allocates GPU budget to bottlenecks."),
        ("05", "Exact MBAR & Audit", "10⁻¹⁶ parity vs pymbar, MLE cycle closure, HTML & WebAssembly reports."),
    ]
    steps_html = "\n".join(
        f"""
        <div class="step">
          <div class="step-num">{num}</div>
          <div class="step-title">{title}</div>
          <div class="step-desc">{desc}</div>
        </div>"""
        for num, title, desc in steps
    )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="preconnect" href="https://fonts.gstatic.com" crossorigin>
<link href="https://fonts.googleapis.com/css2?family=Inter:wght@400;500;600;700&display=swap" rel="stylesheet">
<style>
  * {{
    box-sizing: border-box;
    margin: 0;
    padding: 0;
  }}

  html, body {{
    width: 1600px;
    height: 1080px;
    overflow: hidden;
    background: #F5F5F7;
    color: #1D1D1F;
    font-family: "Inter", "SF Pro Display", "SF Pro Text", "Nimbus Sans", -apple-system, BlinkMacSystemFont, sans-serif;
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    font-variant-numeric: tabular-nums;
  }}

  .canvas {{
    width: 1600px;
    height: 1080px;
    padding: 34px 44px 26px 44px;
    display: flex;
    flex-direction: column;
    gap: 16px;
  }}

  /* Header */
  .header {{
    display: flex;
    justify-content: space-between;
    align-items: flex-end;
    padding: 0 4px 2px 4px;
  }}

  .eyebrow {{
    font-size: 12px;
    font-weight: 600;
    letter-spacing: 0.08em;
    color: #6E6E73;
    text-transform: uppercase;
    margin-bottom: 6px;
  }}

  .headline {{
    font-size: 38px;
    font-weight: 700;
    letter-spacing: -0.035em;
    line-height: 1.08;
    color: #1D1D1F;
  }}

  .headline span {{
    color: #6E6E73;
    font-weight: 600;
  }}

  .meta-right {{
    text-align: right;
    padding-bottom: 4px;
  }}

  .meta-title {{
    font-size: 14px;
    font-weight: 600;
    color: #1D1D1F;
    letter-spacing: -0.01em;
  }}

  .meta-sub {{
    font-size: 12.5px;
    font-weight: 400;
    color: #6E6E73;
    margin-top: 3px;
  }}

  /* Shared Apple Bento Card */
  .card {{
    background: #FFFFFF;
    border-radius: 24px;
    box-shadow: 0 1px 2px rgba(0, 0, 0, 0.03), 0 8px 24px rgba(0, 0, 0, 0.032);
    border: 1px solid rgba(0, 0, 0, 0.035);
  }}

  /* Row 1: KPI Bento */
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(4, 1fr);
    gap: 18px;
  }}

  .kpi-card {{
    padding: 20px 26px 20px 26px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    min-height: 132px;
  }}

  .kpi-card.hero-dark {{
    background: #1D1D1F;
    color: #F5F5F7;
    box-shadow: 0 10px 28px rgba(0, 0, 0, 0.10);
    border: none;
  }}

  .kpi-label {{
    font-size: 11.5px;
    font-weight: 600;
    letter-spacing: 0.055em;
    text-transform: uppercase;
    color: #86868B;
  }}

  .hero-dark .kpi-label {{
    color: #A1A1A6;
  }}

  .kpi-metric {{
    margin-top: 8px;
    display: flex;
    align-items: baseline;
    gap: 8px;
  }}

  .kpi-num {{
    font-size: 46px;
    font-weight: 700;
    letter-spacing: -0.04em;
    line-height: 1;
    color: #1D1D1F;
  }}

  .hero-dark .kpi-num {{
    color: #FFFFFF;
  }}

  .kpi-num.blue {{
    color: #0071E3;
  }}

  .kpi-unit {{
    font-size: 16px;
    font-weight: 600;
    letter-spacing: -0.02em;
    color: #6E6E73;
  }}

  .hero-dark .kpi-unit {{
    color: #A1A1A6;
  }}

  .kpi-sub {{
    margin-top: 10px;
    font-size: 12.5px;
    font-weight: 500;
    color: #6E6E73;
  }}

  .hero-dark .kpi-sub {{
    color: #A1A1A6;
  }}

  /* Row 2: Three Data Cards */
  .charts-grid {{
    display: grid;
    grid-template-columns: 1.24fr 1.04fr 0.96fr;
    gap: 18px;
    height: 492px;
    flex: none;
  }}

  .chart-card {{
    padding: 22px 26px 20px 26px;
    display: flex;
    flex-direction: column;
    overflow: hidden;
  }}

  .card-head {{
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    margin-bottom: 10px;
  }}

  .card-title {{
    font-size: 18px;
    font-weight: 600;
    letter-spacing: -0.025em;
    color: #1D1D1F;
  }}

  .card-sub {{
    font-size: 12.5px;
    font-weight: 400;
    color: #6E6E73;
    margin-top: 2px;
  }}

  .legend-inline {{
    display: flex;
    align-items: center;
    gap: 14px;
    padding-top: 3px;
    flex-wrap: wrap;
  }}

  .legend-item {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
    font-size: 11.5px;
    font-weight: 500;
    color: #6E6E73;
  }}

  .dot {{
    width: 8px;
    height: 8px;
    border-radius: 50%;
    display: inline-block;
  }}

  .diamond-icon {{
    width: 8px;
    height: 8px;
    border: 1.8px solid #1D1D1F;
    background: #FFFFFF;
    transform: rotate(45deg);
    display: inline-block;
  }}

  .svg-wrap {{
    flex: 1;
    min-height: 0;
    overflow: hidden;
    display: flex;
    align-items: center;
    justify-content: center;
  }}

  /* Speed Panel */
  .speed-list {{
    display: flex;
    flex-direction: column;
    gap: 26px;
    margin-top: 22px;
    flex: 1;
  }}

  .speed-row-head {{
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    margin-bottom: 7px;
  }}

  .speed-name {{
    font-size: 12.5px;
    font-weight: 500;
    color: #1D1D1F;
  }}

  .speed-val {{
    font-size: 13px;
    font-weight: 700;
  }}

  .speed-badge {{
    font-size: 11.5px;
    font-weight: 500;
    color: #86868B;
    margin-left: 4px;
  }}

  .speed-track {{
    width: 100%;
    height: 11px;
    border-radius: 999px;
    background: #F5F5F7;
    overflow: hidden;
  }}

  .speed-fill {{
    height: 100%;
    border-radius: 999px;
  }}

  .exact-pill {{
    margin-top: auto;
    background: #F5F5F7;
    border-radius: 14px;
    padding: 13px 16px;
  }}

  .exact-title {{
    font-size: 11.5px;
    font-weight: 600;
    color: #1D1D1F;
    margin-bottom: 4px;
  }}

  .exact-vals {{
    font-size: 11.5px;
    font-weight: 500;
    color: #6E6E73;
    line-height: 1.4;
  }}

  /* Row 3: Architecture Pipeline Card */
  .pipeline-card {{
    padding: 18px 26px 20px 26px;
  }}

  .pipeline-head {{
    display: flex;
    align-items: baseline;
    gap: 12px;
    margin-bottom: 14px;
  }}

  .pipeline-eyebrow {{
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.07em;
    text-transform: uppercase;
    color: #0071E3;
  }}

  .pipeline-title {{
    font-size: 14.5px;
    font-weight: 600;
    letter-spacing: -0.015em;
    color: #1D1D1F;
  }}

  .steps-grid {{
    display: grid;
    grid-template-columns: repeat(5, 1fr);
    gap: 0;
  }}

  .step {{
    padding: 0 20px 0 20px;
    border-left: 1px solid #EFEFF4;
  }}

  .step:first-child {{
    padding-left: 0;
    border-left: none;
  }}

  .step:last-child {{
    padding-right: 0;
  }}

  .step-num {{
    font-size: 11.5px;
    font-weight: 700;
    color: #0071E3;
    letter-spacing: 0.02em;
    margin-bottom: 4px;
  }}

  .step-title {{
    font-size: 13.5px;
    font-weight: 600;
    letter-spacing: -0.015em;
    color: #1D1D1F;
    margin-bottom: 4px;
  }}

  .step-desc {{
    font-size: 11.8px;
    font-weight: 400;
    line-height: 1.42;
    color: #6E6E73;
  }}

  /* Footer */
  .footer {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    padding: 0 6px;
    font-size: 11.8px;
    font-weight: 500;
    color: #86868B;
  }}

  .footer strong {{
    color: #1D1D1F;
    font-weight: 600;
  }}
</style>
</head>
<body>
  <div class="canvas">
    <!-- Header -->
    <div class="header">
      <div>
        <div class="eyebrow">RustFEP · Closed-Loop Adaptive FEP for GROMACS</div>
        <div class="headline">Half the GPU hours. <span>Same thermodynamic rigor.</span></div>
      </div>
      <div class="meta-right">
        <div class="meta-title">Schrödinger JACS TYK2 Benchmark</div>
        <div class="meta-sub">5 edges · 2 closed cycles · 500 ps/window · RTX A4500</div>
      </div>
    </div>

    <!-- KPI Row -->
    <div class="kpi-grid">
      <div class="card kpi-card hero-dark">
        <div class="kpi-label">Wall-Clock GPU Time</div>
        <div class="kpi-metric">
          <div class="kpi-num">53.2%</div>
          <div class="kpi-unit">fewer hours</div>
        </div>
        <div class="kpi-sub">12.77 h vs 27.30 h · 2.14× faster</div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-label">Total MD Simulated</div>
        <div class="kpi-metric">
          <div class="kpi-num blue">56.9%</div>
          <div class="kpi-unit">less MD</div>
        </div>
        <div class="kpi-sub">43.1 ns (incl. pilots) vs 100.0 ns</div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-label">Ligand Accuracy vs Exp</div>
        <div class="kpi-metric">
          <div class="kpi-num">0.94</div>
          <div class="kpi-unit">kcal/mol</div>
        </div>
        <div class="kpi-sub">MLE RMSE · r = 0.933 · Edge RMSE 1.13</div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-label">MBAR Analysis Speed</div>
        <div class="kpi-metric">
          <div class="kpi-num">24.7×</div>
          <div class="kpi-unit">faster</div>
        </div>
        <div class="kpi-sub">0.62 s vs 15.3 s · ≤ 4.4×10⁻¹⁶ vs pymbar</div>
      </div>
    </div>

    <!-- Data Visualizations Row -->
    <div class="charts-grid">
      <!-- Panel 1 -->
      <div class="card chart-card">
        <div class="card-head">
          <div>
            <div class="card-title">Simulation per edge</div>
            <div class="card-sub">Water + complex + pilot (ns)</div>
          </div>
          <div class="legend-inline">
            <span class="legend-item"><span class="dot" style="background:#D2D2D7;"></span>Uniform 20w</span>
            <span class="legend-item"><span class="dot" style="background:#0071E3;"></span>RustFEP 6–8w</span>
          </div>
        </div>
        <div class="svg-wrap">
          {edges_svg}
        </div>
      </div>

      <!-- Panel 2 -->
      <div class="card chart-card">
        <div class="card-head" style="flex-direction:column; gap:8px; margin-bottom:6px;">
          <div>
            <div class="card-title">Ligand binding affinity</div>
            <div class="card-sub">Predicted MLE vs. experimental ΔG (kcal/mol)</div>
          </div>
          <div class="legend-inline" style="padding-top:0; gap:12px;">
            <span class="legend-item"><span class="dot" style="background:#0071E3;"></span>RustFEP (0.94)</span>
            <span class="legend-item"><span class="dot" style="background:#AEAEB2;"></span>Uniform (0.57)</span>
            <span class="legend-item"><span class="diamond-icon"></span>FEP+ 21-4 (0.77)</span>
          </div>
        </div>
        <div class="svg-wrap">
          {parity_svg}
        </div>
      </div>

      <!-- Panel 3 -->
      <div class="card chart-card">
        <div class="card-head">
          <div>
            <div class="card-title">MBAR engine speed</div>
            <div class="card-sub">Real BACE-1 dhdl.xvg · 500,020 frames (125 MB)</div>
          </div>
        </div>
        <div class="speed-list">
          {speed_block}
        </div>
        <div class="exact-pill">
          <div class="exact-title">Exact parity vs. pymbar 4.0.3</div>
          <div class="exact-vals">|Δ(ΔG)| ≤ 4.4×10⁻¹⁶ kcal/mol &nbsp;·&nbsp; |Δ(SE)| ≤ 3.1×10⁻¹⁷ kcal/mol</div>
        </div>
      </div>
    </div>

    <!-- Pipeline Row -->
    <div class="card pipeline-card">
      <div class="pipeline-head">
        <div class="pipeline-eyebrow">Architecture</div>
        <div class="pipeline-title">Closed-loop control around native GROMACS CUDA kernels</div>
      </div>
      <div class="steps-grid">
        {steps_html}
      </div>
    </div>

    <!-- Footer -->
    <div class="footer">
      <div><strong>github.com/pritampanda15/RustFEP</strong> &nbsp;·&nbsp; Open Source (MIT)</div>
      <div>Native CLI &nbsp;·&nbsp; Python (PyO3) &nbsp;·&nbsp; Browser WebAssembly &nbsp;·&nbsp; GROMACS 2024.4 · AMBER99SB-ILDN · GAFF2/PMX</div>
    </div>
  </div>
</body>
</html>
"""


def main() -> None:
    html = build_html(SUMMARY)
    with tempfile.NamedTemporaryFile("w", suffix=".html", delete=False, encoding="utf-8") as f:
        f.write(html)
        html_path = pathlib.Path(f.name)

    try:
        cmd = [
            "google-chrome",
            "--headless=new",
            "--disable-gpu",
            "--no-sandbox",
            "--hide-scrollbars",
            "--force-device-scale-factor=2",
            "--window-size=1600,1080",
            "--virtual-time-budget=3000",
            f"--screenshot={OUT_PNG}",
            html_path.as_uri(),
        ]
        subprocess.run(cmd, check=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        print(f"Saved {OUT_PNG}")
    finally:
        html_path.unlink(missing_ok=True)


if __name__ == "__main__":
    main()
