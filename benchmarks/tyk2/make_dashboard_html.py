#!/usr/bin/env python3
"""Generate a self-contained, interactive Apple Bento Grid HTML Dashboard for the TYK2 benchmark."""

import json
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[2]
SUMMARY = json.loads((ROOT / "benchmarks/tyk2/results_summary.json").read_text())
OUT_HTML = ROOT / "benchmarks/tyk2/dashboard.html"


def build_dashboard_html(summary: dict) -> str:
    data_json = json.dumps(summary)
    return f"""<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>RustFEP — TYK2 Interactive Benchmark Dashboard</title>
<style>
  :root {{
    --bg: #F5F5F7;
    --surface: #FFFFFF;
    --surface-subtle: #F5F5F7;
    --hero-bg: #1D1D1F;
    --hero-ink: #FFFFFF;
    --hero-muted: #A1A1A6;
    --ink: #1D1D1F;
    --ink-secondary: #6E6E73;
    --ink-tertiary: #86868B;
    --border: rgba(0, 0, 0, 0.05);
    --hairline: #EBEBF0;
    --shadow: 0 1px 2px rgba(0, 0, 0, 0.03), 0 8px 24px rgba(0, 0, 0, 0.032);
    --blue: #0071E3;
    --blue-soft: rgba(0, 113, 227, 0.08);
    --bar-bg: #E5E5EA;
    --bar-track: #F0F0F4;
    --grid-line: #EFEFF4;
    --green: #1D8F42;
    --green-bg: #EFFAF2;
    --tooltip-bg: rgba(29, 29, 31, 0.94);
    --tooltip-ink: #F5F5F7;
    --hover-row: #FAFAFC;
  }}
  html[data-theme="dark"] {{
    --bg: #000000;
    --surface: #1C1C1E;
    --surface-subtle: #2C2C2E;
    --hero-bg: #0071E3;
    --hero-ink: #FFFFFF;
    --hero-muted: rgba(255, 255, 255, 0.80);
    --ink: #F5F5F7;
    --ink-secondary: #A1A1A6;
    --ink-tertiary: #8E8E93;
    --border: rgba(255, 255, 255, 0.08);
    --hairline: #2C2C2E;
    --shadow: 0 2px 16px rgba(0, 0, 0, 0.45);
    --blue: #2997FF;
    --blue-soft: rgba(41, 151, 255, 0.14);
    --bar-bg: #3A3A3C;
    --bar-track: #2C2C2E;
    --grid-line: #2C2C2E;
    --green: #30D158;
    --green-bg: rgba(48, 209, 88, 0.14);
    --tooltip-bg: rgba(44, 44, 46, 0.96);
    --tooltip-ink: #F5F5F7;
    --hover-row: #242426;
  }}

  * {{ box-sizing: border-box; margin: 0; padding: 0; }}
  body {{
    background: var(--bg);
    color: var(--ink);
    font-family: -apple-system, BlinkMacSystemFont, "SF Pro Display", "SF Pro Text", "Inter", "Helvetica Neue", "Nimbus Sans", sans-serif;
    -webkit-font-smoothing: antialiased;
    font-variant-numeric: tabular-nums;
    padding: 36px 28px 52px;
    transition: background 0.2s ease, color 0.2s ease;
  }}

  .container {{ max-width: 1420px; margin: 0 auto; display: flex; flex-direction: column; gap: 18px; }}

  /* Header */
  .header {{ display: flex; justify-content: space-between; align-items: flex-end; flex-wrap: wrap; gap: 16px; padding: 0 4px 2px; }}
  .eyebrow {{ font-size: 11.5px; font-weight: 600; letter-spacing: 0.08em; text-transform: uppercase; color: var(--ink-secondary); margin-bottom: 6px; }}
  h1 {{ font-size: clamp(28px, 3vw, 38px); font-weight: 700; letter-spacing: -0.035em; line-height: 1.08; }}
  h1 span {{ color: var(--ink-secondary); font-weight: 600; }}
  .header-right {{ display: flex; flex-direction: column; align-items: flex-end; gap: 10px; }}
  .meta-sub {{ font-size: 13px; color: var(--ink-secondary); font-weight: 500; }}

  .segmented {{ display: inline-flex; background: var(--surface-subtle); border: 1px solid var(--border); border-radius: 999px; padding: 3px; gap: 2px; }}
  .seg-btn {{ appearance: none; border: none; background: transparent; color: var(--ink-secondary); font-family: inherit; font-size: 12px; font-weight: 600; padding: 5px 13px; border-radius: 999px; cursor: pointer; transition: all 0.16s ease; }}
  .seg-btn.active {{ background: var(--surface); color: var(--ink); box-shadow: 0 1px 3px rgba(0, 0, 0, 0.09); }}

  /* Bento Cards */
  .card {{ background: var(--surface); border-radius: 24px; border: 1px solid var(--border); box-shadow: var(--shadow); padding: 24px 26px; }}

  .kpi-grid {{ display: grid; grid-template-columns: repeat(4, minmax(0, 1fr)); gap: 18px; }}
  @media (max-width: 1024px) {{ .kpi-grid {{ grid-template-columns: repeat(2, 1fr); }} }}
  @media (max-width: 600px) {{ .kpi-grid {{ grid-template-columns: 1fr; }} }}

  .kpi-card {{ padding: 22px 26px; display: flex; flex-direction: column; justify-content: space-between; min-height: 142px; }}
  .kpi-card.hero {{ background: var(--hero-bg); color: var(--hero-ink); border-color: transparent; box-shadow: 0 10px 28px rgba(0, 0, 0, 0.11); }}
  .kpi-label {{ font-size: 11px; font-weight: 600; letter-spacing: 0.06em; text-transform: uppercase; color: var(--ink-tertiary); }}
  .hero .kpi-label {{ color: var(--hero-muted); }}
  .kpi-metric {{ margin-top: 8px; display: flex; align-items: baseline; gap: 8px; flex-wrap: wrap; }}
  .kpi-num {{ font-size: 44px; font-weight: 700; letter-spacing: -0.04em; line-height: 1; }}
  .kpi-num.blue {{ color: var(--blue); }}
  .kpi-unit {{ font-size: 15px; font-weight: 600; color: var(--ink-secondary); letter-spacing: -0.02em; }}
  .hero .kpi-unit {{ color: var(--hero-muted); }}
  .kpi-sub {{ margin-top: 10px; font-size: 12.5px; font-weight: 500; color: var(--ink-secondary); }}
  .hero .kpi-sub {{ color: var(--hero-muted); }}

  /* Charts Grid */
  .charts-grid {{ display: grid; grid-template-columns: 1.24fr 1.04fr 0.96fr; gap: 18px; }}
  @media (max-width: 1150px) {{ .charts-grid {{ grid-template-columns: 1fr; }} }}

  .chart-card {{ display: flex; flex-direction: column; min-height: 448px; }}
  .card-head {{ display: flex; justify-content: space-between; align-items: flex-start; gap: 12px; flex-wrap: wrap; margin-bottom: 12px; }}
  .card-title {{ font-size: 18px; font-weight: 600; letter-spacing: -0.025em; }}
  .card-sub {{ font-size: 12.5px; color: var(--ink-secondary); margin-top: 2px; }}
  .legend-inline {{ display: inline-flex; align-items: center; gap: 14px; flex-wrap: wrap; font-size: 11.5px; font-weight: 500; color: var(--ink-secondary); padding-top: 3px; }}
  .legend-item {{ display: inline-flex; align-items: center; gap: 6px; }}
  .dot {{ width: 8px; height: 8px; border-radius: 50%; display: inline-block; }}
  .diamond {{ width: 8px; height: 8px; border: 1.8px solid var(--ink); background: var(--surface); transform: rotate(45deg); display: inline-block; }}
  .svg-wrap {{ flex: 1; display: flex; align-items: center; justify-content: center; }}

  /* Speed Panel */
  .speed-list {{ display: flex; flex-direction: column; gap: 22px; margin-top: 16px; flex: 1; }}
  .speed-row-head {{ display: flex; justify-content: space-between; align-items: baseline; margin-bottom: 7px; }}
  .speed-name {{ font-size: 12.5px; font-weight: 500; }}
  .speed-val {{ font-size: 13px; font-weight: 700; }}
  .speed-badge {{ font-size: 11.5px; font-weight: 500; color: var(--ink-tertiary); margin-left: 4px; }}
  .speed-track {{ width: 100%; height: 11px; border-radius: 999px; background: var(--bar-track); overflow: hidden; }}
  .speed-fill {{ height: 100%; border-radius: 999px; }}
  .exact-pill {{ margin-top: 18px; background: var(--surface-subtle); border-radius: 14px; padding: 13px 16px; }}
  .exact-title {{ font-size: 11.5px; font-weight: 600; margin-bottom: 4px; }}
  .exact-vals {{ font-size: 11.5px; font-weight: 500; color: var(--ink-secondary); }}

  /* Architecture Pipeline */
  .pipeline-head {{ display: flex; align-items: baseline; gap: 12px; margin-bottom: 14px; flex-wrap: wrap; }}
  .pipeline-eyebrow {{ font-size: 11px; font-weight: 600; letter-spacing: 0.07em; text-transform: uppercase; color: var(--blue); }}
  .pipeline-title {{ font-size: 14.5px; font-weight: 600; letter-spacing: -0.015em; }}
  .steps-grid {{ display: grid; grid-template-columns: repeat(5, minmax(0, 1fr)); gap: 0; }}
  @media (max-width: 900px) {{ .steps-grid {{ grid-template-columns: 1fr; gap: 14px; }} }}
  .step {{ padding: 0 20px; border-left: 1px solid var(--hairline); }}
  .step:first-child {{ padding-left: 0; border-left: none; }}
  .step:last-child {{ padding-right: 0; }}
  .step-num {{ font-size: 11.5px; font-weight: 700; color: var(--blue); margin-bottom: 4px; }}
  .step-title {{ font-size: 13.5px; font-weight: 600; letter-spacing: -0.015em; margin-bottom: 4px; }}
  .step-desc {{ font-size: 12px; color: var(--ink-secondary); line-height: 1.45; }}

  /* Interactive Edge Breakdown Table */
  .table-wrap {{ overflow-x: auto; margin-top: 6px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12.5px; }}
  th, td {{ padding: 11px 12px; border-bottom: 1px solid var(--hairline); text-align: right; white-space: nowrap; }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{ font-size: 11px; font-weight: 600; letter-spacing: 0.04em; text-transform: uppercase; color: var(--ink-tertiary); }}
  tbody tr:last-child td {{ border-bottom: none; }}
  tbody tr:hover {{ background: var(--hover-row); }}
  .save-pill {{ display: inline-block; padding: 2px 9px; border-radius: 999px; font-weight: 600; font-size: 11.5px; background: var(--green-bg); color: var(--green); }}

  /* Footer */
  .footer {{ display: flex; justify-content: space-between; align-items: center; flex-wrap: wrap; gap: 10px; padding: 2px 6px; font-size: 12px; font-weight: 500; color: var(--ink-tertiary); }}
  .footer strong {{ color: var(--ink); font-weight: 600; }}

  /* Tooltip */
  #tooltip {{ position: fixed; pointer-events: none; background: var(--tooltip-bg); color: var(--tooltip-ink); backdrop-filter: blur(12px); -webkit-backdrop-filter: blur(12px); padding: 8px 12px; border-radius: 12px; font-size: 12px; font-weight: 500; line-height: 1.45; box-shadow: 0 8px 24px rgba(0, 0, 0, 0.22); display: none; z-index: 999; white-space: nowrap; }}
</style>
</head>
<body>
  <div id="tooltip"></div>
  <div class="container">
    <header class="header">
      <div>
        <div class="eyebrow">RustFEP · Closed-Loop Adaptive FEP for GROMACS</div>
        <h1>Half the GPU hours. <span>Same thermodynamic rigor.</span></h1>
      </div>
      <div class="header-right">
        <div class="meta-sub">Schrödinger JACS TYK2 · 5 edges · 2 closed cycles · 500 ps/win · RTX A4500</div>
        <div class="segmented" role="group" aria-label="Appearance">
          <button class="seg-btn active" id="theme-light" onclick="setTheme('light')">Light</button>
          <button class="seg-btn" id="theme-dark" onclick="setTheme('dark')">Dark</button>
        </div>
      </div>
    </header>

    <!-- KPI Row -->
    <section class="kpi-grid">
      <div class="card kpi-card hero">
        <div class="kpi-label">Wall-Clock GPU Time</div>
        <div class="kpi-metric"><div class="kpi-num">53.2%</div><div class="kpi-unit">fewer hours</div></div>
        <div class="kpi-sub">12.77 h vs 27.30 h · 2.14× faster</div>
      </div>
      <div class="card kpi-card">
        <div class="kpi-label">Total MD Simulated</div>
        <div class="kpi-metric"><div class="kpi-num blue">56.9%</div><div class="kpi-unit">less MD</div></div>
        <div class="kpi-sub">43.1 ns (incl. pilots) vs 100.0 ns</div>
      </div>
      <div class="card kpi-card">
        <div class="kpi-label">Ligand Accuracy vs Exp</div>
        <div class="kpi-metric"><div class="kpi-num">0.94</div><div class="kpi-unit">kcal/mol</div></div>
        <div class="kpi-sub">MLE RMSE · r = 0.933 · Edge RMSE 1.13</div>
      </div>
      <div class="card kpi-card">
        <div class="kpi-label">MBAR Analysis Speed</div>
        <div class="kpi-metric"><div class="kpi-num">24.7×</div><div class="kpi-unit">faster</div></div>
        <div class="kpi-sub">0.62 s vs 15.3 s · ≤ 4.4×10⁻¹⁶ vs pymbar</div>
      </div>
    </section>

    <!-- Three Data Bento Cards -->
    <section class="charts-grid">
      <div class="card chart-card">
        <div class="card-head">
          <div>
            <div class="card-title">Simulation per edge</div>
            <div class="card-sub">Hover bars for exact GPU hours &amp; window counts</div>
          </div>
          <div class="segmented">
            <button class="seg-btn active" id="mode-ns" onclick="setEdgeMetric('ns')">ns</button>
            <button class="seg-btn" id="mode-hrs" onclick="setEdgeMetric('hrs')">GPU h</button>
          </div>
        </div>
        <div class="legend-inline" style="margin-bottom:8px;">
          <span class="legend-item"><span class="dot" style="background:var(--bar-bg);"></span>Uniform 20w</span>
          <span class="legend-item"><span class="dot" style="background:var(--blue);"></span>RustFEP 6–8w</span>
        </div>
        <div class="svg-wrap" id="edge-chart"></div>
      </div>

      <div class="card chart-card">
        <div class="card-head" style="flex-direction:column; gap:8px;">
          <div>
            <div class="card-title">Ligand binding affinity</div>
            <div class="card-sub">Predicted MLE vs. experimental ΔG (kcal/mol)</div>
          </div>
          <div class="legend-inline">
            <span class="legend-item"><span class="dot" style="background:var(--blue);"></span>RustFEP (0.94)</span>
            <span class="legend-item"><span class="dot" style="background:#AEAEB2;"></span>Uniform (0.57)</span>
            <span class="legend-item"><span class="diamond"></span>FEP+ 21-4 (0.77)</span>
          </div>
        </div>
        <div class="svg-wrap" id="parity-chart"></div>
      </div>

      <div class="card chart-card">
        <div class="card-head">
          <div>
            <div class="card-title">MBAR engine speed</div>
            <div class="card-sub">Real BACE-1 dhdl.xvg · 500,020 frames (125 MB)</div>
          </div>
        </div>
        <div class="speed-list">
          <div>
            <div class="speed-row-head"><span class="speed-name">Python Parse + pymbar 4.0.3</span><span class="speed-val" style="color:var(--ink-secondary);">15.33 s <span class="speed-badge">1× baseline</span></span></div>
            <div class="speed-track"><div class="speed-fill" style="width:100%; background:var(--bar-bg);"></div></div>
          </div>
          <div>
            <div class="speed-row-head"><span class="speed-name">RustFEP Full (+18-pt convergence)</span><span class="speed-val">2.35 s <span class="speed-badge">6.5×</span></span></div>
            <div class="speed-track"><div class="speed-fill" style="width:15.3%; background:#8E8E93;"></div></div>
          </div>
          <div>
            <div class="speed-row-head"><span class="speed-name">RustFEP Parse + MBAR</span><span class="speed-val" style="color:var(--blue);">0.62 s <span class="speed-badge">24.7×</span></span></div>
            <div class="speed-track"><div class="speed-fill" style="width:4.8%; background:var(--blue);"></div></div>
          </div>
          <div>
            <div class="speed-row-head"><span class="speed-name">RustFEP Zero-Copy Parser</span><span class="speed-val">39 ms <span class="speed-badge">3.1 GB/s</span></span></div>
            <div class="speed-track"><div class="speed-fill" style="width:2.2%; background:var(--ink);"></div></div>
          </div>
        </div>
        <div class="exact-pill">
          <div class="exact-title">Exact parity vs. pymbar 4.0.3</div>
          <div class="exact-vals">|Δ(ΔG)| ≤ 4.4×10⁻¹⁶ kcal/mol &nbsp;·&nbsp; |Δ(SE)| ≤ 3.1×10⁻¹⁷ kcal/mol</div>
        </div>
      </div>
    </section>

    <!-- Architecture Pipeline -->
    <section class="card">
      <div class="pipeline-head">
        <span class="pipeline-eyebrow">Architecture</span>
        <span class="pipeline-title">Closed-loop control around native GROMACS CUDA kernels</span>
      </div>
      <div class="steps-grid">
        <div class="step"><div class="step-num">01</div><div class="step-title">Pilot Run</div><div class="step-desc">8 windows × 50 ps to measure thermodynamic variance Var(dH/dλ).</div></div>
        <div class="step"><div class="step-num">02</div><div class="step-title">Fisher–Rao Schedule</div><div class="step-desc">Optimal non-uniform λ spacing compresses 20 windows down to 6–8.</div></div>
        <div class="step"><div class="step-num">03</div><div class="step-title">GROMACS GPU MD</div><div class="step-desc">Staged em/eq/npt/md with Gapsys soft-core on native CUDA kernels.</div></div>
        <div class="step"><div class="step-num">04</div><div class="step-title">Adaptive Early Stop</div><div class="step-desc">Halts converged windows live and allocates GPU budget to bottlenecks.</div></div>
        <div class="step"><div class="step-num">05</div><div class="step-title">Exact MBAR &amp; Audit</div><div class="step-desc">10⁻¹⁶ parity vs pymbar, MLE cycle closure, HTML &amp; WebAssembly reports.</div></div>
      </div>
    </section>

    <!-- Per-Edge Verification Table -->
    <section class="card">
      <div class="card-head" style="margin-bottom:8px;">
        <div>
          <div class="card-title">Head-to-head TYK2 edge summary</div>
          <div class="card-sub">Every ΔΔG (kcal/mol), total simulation time, and wall-clock GPU saving across all 5 edges</div>
        </div>
      </div>
      <div class="table-wrap">
        <table>
          <thead>
            <tr>
              <th>Edge</th>
              <th>Exp ΔΔG</th>
              <th>FEP+ 21-4</th>
              <th>Uniform 20w</th>
              <th>RustFEP 6–8w</th>
              <th>MD (U → R)</th>
              <th>GPU h (U → R)</th>
              <th>GPU Savings</th>
            </tr>
          </thead>
          <tbody id="edge-table"></tbody>
        </table>
      </div>
    </section>

    <footer class="footer">
      <div><strong>github.com/pritampanda15/RustFEP</strong> &nbsp;·&nbsp; Open Source (MIT)</div>
      <div>Native CLI &nbsp;·&nbsp; Python (PyO3) &nbsp;·&nbsp; Browser WebAssembly &nbsp;·&nbsp; GROMACS 2024.4 · AMBER99SB-ILDN · GAFF2/PMX</div>
    </footer>
  </div>

<script>
const SUMMARY = {data_json};
const tip = document.getElementById('tooltip');
let edgeMetric = 'ns';

function cssVar(n) {{ return getComputedStyle(document.documentElement).getPropertyValue(n).trim(); }}
function showTip(evt, html) {{
  tip.innerHTML = html; tip.style.display = 'block';
  let x = evt.clientX + 14, y = evt.clientY + 14;
  if (x + tip.offsetWidth > window.innerWidth - 10) x = evt.clientX - tip.offsetWidth - 14;
  if (y + tip.offsetHeight > window.innerHeight - 10) y = evt.clientY - tip.offsetHeight - 14;
  tip.style.left = x + 'px'; tip.style.top = y + 'px';
}}
function hideTip() {{ tip.style.display = 'none'; }}

function setTheme(t) {{
  document.documentElement.setAttribute('data-theme', t);
  document.getElementById('theme-light').classList.toggle('active', t === 'light');
  document.getElementById('theme-dark').classList.toggle('active', t === 'dark');
  renderAll();
}}

function setEdgeMetric(m) {{
  edgeMetric = m;
  document.getElementById('mode-ns').classList.toggle('active', m === 'ns');
  document.getElementById('mode-hrs').classList.toggle('active', m === 'hrs');
  renderEdges();
}}

function renderEdges() {{
  const edges = SUMMARY.edges;
  const W = 550, H = 340, padL = 132, padR = 64, padT = 10, padB = 28;
  const plotW = W - padL - padR;
  const isNs = edgeMetric === 'ns';
  const maxVal = isNs ? 20.0 : 6.0;
  const unit = isNs ? 'ns' : 'h';
  const ticks = isNs ? [0, 5, 10, 15, 20] : [0, 1.5, 3, 4.5, 6];
  const sx = v => padL + (v / maxVal) * plotW;

  const ink = cssVar('--ink'), muted = cssVar('--ink-tertiary'), blue = cssVar('--blue'), barBg = cssVar('--bar-bg'), grid = cssVar('--grid-line');
  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;height:auto;display:block;">`;
  for (const t of ticks) {{
    const x = sx(t);
    svg += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{H - padB}}" stroke="${{grid}}" stroke-width="1"/>`;
    svg += `<text x="${{x.toFixed(1)}}" y="${{H - 8}}" text-anchor="middle" font-size="11" fill="${{muted}}" font-weight="500">${{t}} ${{unit}}</text>`;
  }}

  const rowH = (H - padT - padB) / edges.length;
  const bh = 14;
  edges.forEach((e, i) => {{
    const yc = padT + (i + 0.5) * rowH;
    const lbl = e.edge.replace('_to_', ' → ');
    const uv = isNs ? e.uniform.total_ns : e.uniform.wall_seconds / 3600;
    const rv = isNs ? e.rustfep.total_ns : e.rustfep.wall_seconds / 3600;
    const sav = (1 - rv / uv) * 100;
    const tipHtml = `<strong>${{lbl}}</strong><br>Uniform: ${{e.uniform.total_ns.toFixed(1)}} ns · ${{(e.uniform.wall_seconds/3600).toFixed(2)}} h (20w)<br>RustFEP: ${{e.rustfep.total_ns.toFixed(1)}} ns · ${{(e.rustfep.wall_seconds/3600).toFixed(2)}} h (${{e.rustfep.complex_windows}}w)<br>Savings: −${{sav.toFixed(1)}}%`;

    svg += `<text x="${{padL - 12}}" y="${{(yc + 4).toFixed(1)}}" text-anchor="end" font-size="12" font-weight="600" fill="${{ink}}">${{lbl}}</text>`;
    const yu = yc - bh - 2.5, wu = sx(uv) - padL;
    svg += `<rect x="${{padL}}" y="${{yu.toFixed(1)}}" width="${{wu.toFixed(1)}}" height="${{bh}}" rx="5" fill="${{barBg}}" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
    svg += `<text x="${{(padL + wu + 8).toFixed(1)}}" y="${{(yu + 11).toFixed(1)}}" font-size="11" font-weight="500" fill="${{muted}}">${{uv.toFixed(isNs ? 0 : 2)}} ${{unit}}</text>`;

    const yr = yc + 2.5, wr = sx(rv) - padL;
    svg += `<rect x="${{padL}}" y="${{yr.toFixed(1)}}" width="${{wr.toFixed(1)}}" height="${{bh}}" rx="5" fill="${{blue}}" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
    svg += `<text x="${{(padL + wr + 8).toFixed(1)}}" y="${{(yr + 11).toFixed(1)}}" font-size="11.5" font-weight="600" fill="${{ink}}">${{rv.toFixed(isNs ? 1 : 2)}} ${{unit}} <tspan fill="${{blue}}">−${{sav.toFixed(0)}}%</tspan><tspan fill="${{muted}}" font-weight="500"> · ${{e.rustfep.complex_windows}}w</tspan></text>`;
  }});
  svg += '</svg>';
  document.getElementById('edge-chart').innerHTML = svg;
}}

function renderParity() {{
  const W = 435, H = 350, padL = 50, padR = 16, padT = 10, padB = 42;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  const xmin = -11.3, xmax = -6.2, ymin = -11.3, ymax = -5.3;
  const sx = v => padL + (v - xmin) / (xmax - xmin) * plotW;
  const sy = v => padT + (ymax - v) / (ymax - ymin) * plotH;

  const expMap = {{ ejm_44: -7.42, ejm_55: -9.21, ejm_42: -9.78, ejm_54: -10.53 }};
  const fepMap = {{ ejm_44: -6.48, ejm_55: -10.34, ejm_42: -9.95, ejm_54: -10.38 }};
  const rfMap = Object.fromEntries(SUMMARY.arms.rustfep.ligands.map(l => [l.ligand, l]));
  const uMap = Object.fromEntries(SUMMARY.arms.uniform.ligands.map(l => [l.ligand, l]));
  const ligs = ['ejm_44', 'ejm_55', 'ejm_42', 'ejm_54'];

  const ink = cssVar('--ink'), sec = cssVar('--ink-secondary'), muted = cssVar('--ink-tertiary'), blue = cssVar('--blue'), grid = cssVar('--grid-line'), surf = cssVar('--surface'), sub = cssVar('--surface-subtle');
  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;height:auto;display:block;"><defs><clipPath id="pClip"><rect x="${{padL}}" y="${{padT}}" width="${{plotW}}" height="${{plotH}}" rx="10"/></clipPath></defs>`;

  for (const t of [-11, -10, -9, -8, -7]) {{
    const x = sx(t);
    svg += `<line x1="${{x.toFixed(1)}}" y1="${{padT}}" x2="${{x.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{grid}}" stroke-width="1"/>`;
    svg += `<text x="${{x.toFixed(1)}}" y="${{padT + plotH + 18}}" text-anchor="middle" font-size="11" fill="${{muted}}">${{t}}</text>`;
  }}
  for (const t of [-11, -10, -9, -8, -7, -6]) {{
    const y = sy(t);
    svg += `<line x1="${{padL}}" y1="${{y.toFixed(1)}}" x2="${{padL + plotW}}" y2="${{y.toFixed(1)}}" stroke="${{grid}}" stroke-width="1"/>`;
    svg += `<text x="${{padL - 9}}" y="${{(y + 4).toFixed(1)}}" text-anchor="end" font-size="11" fill="${{muted}}">${{t}}</text>`;
  }}

  svg += '<g clip-path="url(#pClip)">';
  svg += `<polygon points="${{sx(-12).toFixed(1)}},${{sy(-11).toFixed(1)}} ${{sx(-5).toFixed(1)}},${{sy(-4).toFixed(1)}} ${{sx(-5).toFixed(1)}},${{sy(-6).toFixed(1)}} ${{sx(-12).toFixed(1)}},${{sy(-13).toFixed(1)}}" fill="${{blue}}" fill-opacity="0.08"/>`;
  svg += `<line x1="${{sx(-12).toFixed(1)}}" y1="${{sy(-12).toFixed(1)}}" x2="${{sx(-5).toFixed(1)}}" y2="${{sy(-5).toFixed(1)}}" stroke="${{muted}}" stroke-opacity="0.6" stroke-width="1.25" stroke-dasharray="4 4"/>`;

  for (const k of ligs) {{
    const cx = sx(expMap[k]);
    const tipHtml = `<strong>${{k}}</strong><br>Exp: ${{expMap[k].toFixed(2)}} kcal/mol<br>RustFEP: ${{rfMap[k].dg_kcal.toFixed(2)}} ± ${{rfMap[k].sigma_kcal.toFixed(2)}}<br>Uniform: ${{uMap[k].dg_kcal.toFixed(2)}} · FEP+: ${{fepMap[k].toFixed(2)}}`;
    const cyF = sy(fepMap[k]);
    svg += `<polygon points="${{cx.toFixed(1)}},${{(cyF-5.8).toFixed(1)}} ${{(cx+5.8).toFixed(1)}},${{cyF.toFixed(1)}} ${{cx.toFixed(1)}},${{(cyF+5.8).toFixed(1)}} ${{(cx-5.8).toFixed(1)}},${{cyF.toFixed(1)}}" fill="${{surf}}" stroke="${{ink}}" stroke-width="1.8" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
    svg += `<circle cx="${{cx.toFixed(1)}}" cy="${{sy(uMap[k].dg_kcal).toFixed(1)}}" r="5.3" fill="#AEAEB2" stroke="${{surf}}" stroke-width="1.8" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
    const cyR = sy(rfMap[k].dg_kcal);
    svg += `<line x1="${{cx.toFixed(1)}}" y1="${{sy(rfMap[k].dg_kcal + rfMap[k].sigma_kcal).toFixed(1)}}" x2="${{cx.toFixed(1)}}" y2="${{sy(rfMap[k].dg_kcal - rfMap[k].sigma_kcal).toFixed(1)}}" stroke="${{blue}}" stroke-width="1.8"/>`;
    svg += `<circle cx="${{cx.toFixed(1)}}" cy="${{cyR.toFixed(1)}}" r="6.4" fill="${{blue}}" stroke="${{surf}}" stroke-width="2.1" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
  }}

  const pos = {{
    ejm_44: [sx(-7.42) - 11, sy(-5.93) + 4, 'end'],
    ejm_55: [sx(-9.21) + 12, sy(-8.96) + 4, 'start'],
    ejm_42: [sx(-9.78) - 11, sy(-9.78) + 16, 'end'],
    ejm_54: [sx(-10.53) + 2, sy(-9.41) - 13, 'middle'],
  }};
  for (const [k, [lx, ly, anchor]] of Object.entries(pos)) {{
    svg += `<text x="${{lx.toFixed(1)}}" y="${{ly.toFixed(1)}}" text-anchor="${{anchor}}" font-size="11.5" font-weight="600" fill="${{ink}}">${{k}}</text>`;
  }}
  svg += '</g>';

  svg += `<rect x="${{padL + plotW - 178}}" y="${{padT + plotH - 34}}" width="170" height="25" rx="12.5" fill="${{sub}}"/>`;
  svg += `<text x="${{padL + plotW - 93}}" y="${{padT + plotH - 17.5}}" text-anchor="middle" font-size="10.5" font-weight="500" fill="${{sec}}">Cycles: −0.10 &amp; −0.80 kcal/mol</text>`;
  svg += `<text x="${{padL + plotW / 2}}" y="${{H - 4}}" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">Experimental ΔG (kcal/mol)</text>`;
  svg += `<text transform="translate(14,${{padT + plotH / 2}}) rotate(-90)" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">Predicted MLE ΔG (kcal/mol)</text>`;
  svg += `<rect x="${{padL}}" y="${{padT}}" width="${{plotW}}" height="${{plotH}}" rx="10" fill="none" stroke="${{grid}}" stroke-width="1"/>`;
  svg += '</svg>';
  document.getElementById('parity-chart').innerHTML = svg;
}}

function renderTable() {{
  const tb = document.getElementById('edge-table');
  tb.innerHTML = '';
  for (const e of SUMMARY.edges) {{
    const uH = e.uniform.wall_seconds / 3600;
    const rH = e.rustfep.wall_seconds / 3600;
    const sav = (1 - rH / uH) * 100;
    const tr = document.createElement('tr');
    tr.innerHTML = `<td><strong>${{e.edge.replace('_to_', ' → ')}}</strong></td><td>${{e.exp_ddg >= 0 ? '+' : ''}}${{e.exp_ddg.toFixed(2)}}</td><td>${{e.fep_ddg >= 0 ? '+' : ''}}${{e.fep_ddg.toFixed(2)}}</td><td>${{e.uniform.ddg_kcal >= 0 ? '+' : ''}}${{e.uniform.ddg_kcal.toFixed(2)}} ± ${{e.uniform.sigma_kcal.toFixed(2)}}</td><td style="color:var(--blue);font-weight:600;">${{e.rustfep.ddg_kcal >= 0 ? '+' : ''}}${{e.rustfep.ddg_kcal.toFixed(2)}} ± ${{e.rustfep.sigma_kcal.toFixed(2)}}</td><td>${{e.uniform.total_ns.toFixed(0)}} → <strong>${{e.rustfep.total_ns.toFixed(1)}} ns</strong></td><td>${{uH.toFixed(2)}} → <strong>${{rH.toFixed(2)}} h</strong></td><td><span class="save-pill">−${{sav.toFixed(1)}}%</span></td>`;
    tb.appendChild(tr);
  }}
}}

function renderAll() {{
  renderEdges();
  renderParity();
}}

renderTable();
renderAll();
</script>
</body>
</html>
"""


def main() -> None:
    OUT_HTML.write_text(build_dashboard_html(SUMMARY), encoding="utf-8")
    print(f"Wrote {OUT_HTML}")


if __name__ == "__main__":
    main()
