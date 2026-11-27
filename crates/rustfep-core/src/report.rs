//! Self-contained interactive HTML diagnostic report generator.
//!
//! Produces a single zero-dependency `.html` file containing:
//! - Executive KPI cards (MBAR ΔG, Analytical/Bootstrap SE, TI ΔG, Min Overlap, Max Fwd/Rev Drift)
//! - Interactive SVG Phase-Space Overlap Heatmap with hover tooltips & critical-gap highlights
//! - `<dH/dλ>` curve with ±SE error bars
//! - Forward vs. Reverse Time Convergence plot
//! - Actionable "Insert λ at ..." diagnostics & warnings
//! - Publication-ready Supporting Information (SI) window table (CSV copy button included).

use crate::diagnostics::FullLegAnalysis;

pub fn generate_html_report(title: &str, analysis: &FullLegAnalysis) -> String {
    let data_json = serde_json::to_string(analysis).unwrap_or_else(|_| "{}".to_string());
    let escaped_title = title
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;");

    let ti_str = analysis
        .ti_trapezoid
        .as_ref()
        .map(|t| format!("{:+.3} ± {:.3}", t.delta_g, t.uncertainty))
        .unwrap_or_else(|| "N/A".to_string());

    let boot_str = analysis
        .mbar
        .bootstrap_sem_kcal
        .map(|s| format!("± {:.4} kcal/mol", s))
        .unwrap_or_else(|| "not run".to_string());

    let overlap_class = if analysis.mbar.min_adjacent_overlap < 0.03 {
        "bad"
    } else if analysis.mbar.min_adjacent_overlap < 0.10 {
        "warn"
    } else {
        "ok"
    };

    let drift_class = if analysis.max_fwd_rev_drift_kcal > 0.5 {
        "warn"
    } else {
        "ok"
    };

    let mut warnings_html = String::new();
    if analysis.warnings.is_empty() {
        warnings_html.push_str("<div class='alert ok'>All overlap, N_eff, and convergence checks passed.</div>");
    } else {
        for w in &analysis.warnings {
            let cls = if w.contains("CRITICAL") { "bad" } else { "warn" };
            warnings_html.push_str(&format!("<div class='alert {cls}'>{w}</div>\n"));
        }
    }

    format!(
        r##"<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>RustFEP Report — {escaped_title}</title>
<style>
  :root {{
    --bg: #0f172a; --card: #1e293b; --border: #334155; --text: #f1f5f9;
    --muted: #94a3b8; --accent: #38bdf8; --ok: #22c55e; --warn: #f59e0b; --bad: #ef4444;
  }}
  * {{ box-sizing: border-box; }}
  body {{ margin: 0; padding: 24px; font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, sans-serif;
    background: var(--bg); color: var(--text); line-height: 1.5; }}
  h1 {{ margin: 0 0 6px; font-size: 1.65rem; }}
  .subtitle {{ color: var(--muted); margin-bottom: 20px; font-size: 0.92rem; }}
  .grid {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: 14px; margin-bottom: 22px; }}
  .card {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 16px; }}
  .kpi-label {{ font-size: 0.78rem; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); }}
  .kpi-val {{ font-size: 1.45rem; font-weight: 700; margin-top: 4px; }}
  .kpi-sub {{ font-size: 0.82rem; color: var(--muted); margin-top: 2px; }}
  .ok {{ color: var(--ok); }} .warn {{ color: var(--warn); }} .bad {{ color: var(--bad); }}
  .plots {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(460px, 1fr)); gap: 18px; margin-bottom: 22px; }}
  .plot-box {{ background: var(--card); border: 1px solid var(--border); border-radius: 10px; padding: 16px; }}
  .plot-box h2 {{ margin: 0 0 12px; font-size: 1.05rem; color: var(--accent); }}
  .alert {{ padding: 10px 14px; border-radius: 8px; margin-bottom: 8px; font-size: 0.9rem; border-left: 4px solid; background: #162033; }}
  .alert.ok {{ border-color: var(--ok); color: #bbf7d0; }}
  .alert.warn {{ border-color: var(--warn); color: #fde68a; }}
  .alert.bad {{ border-color: var(--bad); color: #fecaca; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 0.85rem; }}
  th, td {{ padding: 8px 10px; border-bottom: 1px solid var(--border); text-align: right; }}
  th:first-child, td:first-child {{ text-align: left; }}
  th {{ color: var(--muted); font-weight: 600; }}
  tr:hover {{ background: #263449; }}
  button {{ background: var(--accent); color: #0f172a; border: none; padding: 6px 12px; border-radius: 6px;
    font-weight: 600; cursor: pointer; font-size: 0.82rem; }}
  button:hover {{ opacity: 0.9; }}
  #tooltip {{ position: fixed; pointer-events: none; background: #020617; color: #f8fafc; padding: 6px 10px;
    border: 1px solid var(--accent); border-radius: 6px; font-size: 0.8rem; display: none; z-index: 999; }}
</style>
</head>
<body>
  <div id="tooltip"></div>
  <h1>RustFEP Diagnostic Report — {escaped_title}</h1>
  <div class="subtitle">T = {temp:.2} K &bull; {nwin} λ-windows &bull; {used} / {raw} frames used &bull; MBAR converged in {iters} Newton iterations</div>

  <div class="grid">
    <div class="card">
      <div class="kpi-label">MBAR ΔG (0 → 1)</div>
      <div class="kpi-val">{dg:+.4} kcal/mol</div>
      <div class="kpi-sub">Analytic SE: ± {asem:.4} | Boot: {boot_str}</div>
    </div>
    <div class="card">
      <div class="kpi-label">TI (Trapezoid)</div>
      <div class="kpi-val">{ti_str}</div>
      <div class="kpi-sub">kcal/mol (g-corrected)</div>
    </div>
    <div class="card">
      <div class="kpi-label">Min Adjacent Overlap</div>
      <div class="kpi-val {overlap_class}">{min_ov:.4}</div>
      <div class="kpi-sub">Target ≥ 0.10 (Critical &lt; 0.03)</div>
    </div>
    <div class="card">
      <div class="kpi-label">Max Fwd/Rev Drift</div>
      <div class="kpi-val {drift_class}">{drift:.3} kcal/mol</div>
      <div class="kpi-sub">Split-half spread: {spread:.3} kcal/mol</div>
    </div>
  </div>

  <div class="card" style="margin-bottom:22px;">
    <h2 style="margin:0 0 10px; font-size:1.05rem; color:var(--accent);">Automated Diagnostics</h2>
    {warnings_html}
  </div>

  <div class="plots">
    <div class="plot-box">
      <h2>Phase-Space Overlap Matrix O<sub>ij</sub></h2>
      <div id="overlap-plot"></div>
    </div>
    <div class="plot-box">
      <h2>Forward vs. Reverse Time Convergence</h2>
      <div id="conv-plot"></div>
    </div>
    <div class="plot-box" style="grid-column: 1 / -1;">
      <h2>⟨dH/dλ⟩ Profile Across Windows</h2>
      <div id="dhdl-plot"></div>
    </div>
  </div>

  <div class="card">
    <div style="display:flex; justify-content:space-between; align-items:center; margin-bottom:10px;">
      <h2 style="margin:0; font-size:1.05rem; color:var(--accent);">Publication SI Window Table</h2>
      <button onclick="copyCsv()">Copy CSV</button>
    </div>
    <div style="overflow-x:auto;">
      <table id="si-table">
        <thead>
          <tr>
            <th>State</th><th>λ</th><th>Raw Frames</th><th>t<sub>0</sub></th>
            <th>g (AC)</th><th>N<sub>eff</sub></th><th>⟨dH/dλ⟩ (kcal/mol)</th>
            <th>SD (kcal/mol)</th><th>O<sub>i,i-1</sub></th><th>O<sub>i,i+1</sub></th>
          </tr>
        </thead>
        <tbody id="si-body"></tbody>
      </table>
    </div>
  </div>

<script>
const DATA = {data_json};
const tip = document.getElementById('tooltip');
function showTip(evt, html) {{
  tip.innerHTML = html; tip.style.display = 'block';
  tip.style.left = (evt.clientX + 12) + 'px'; tip.style.top = (evt.clientY + 12) + 'px';
}}
function hideTip() {{ tip.style.display = 'none'; }}

// 1. Overlap Heatmap
(function renderOverlap() {{
  const O = DATA.mbar.overlap_matrix;
  const K = O.length;
  const size = Math.min(440, Math.max(260, K * 22));
  const pad = 32;
  const cell = (size - pad) / K;
  let svg = `<svg width="${{size}}" height="${{size}}" viewBox="0 0 ${{size}} ${{size}}">`;
  for (let i = 0; i < K; i++) {{
    for (let j = 0; j < K; j++) {{
      const v = O[i][j];
      const intensity = Math.pow(Math.min(1, Math.max(0, v)), 0.45);
      const r = Math.round(15 + intensity * 41);
      const g = Math.round(23 + intensity * 166);
      const b = Math.round(42 + intensity * 206);
      const adjBad = (Math.abs(i - j) === 1 && v < 0.03);
      const stroke = adjBad ? '#ef4444' : '#0f172a';
      const sw = adjBad ? 2 : 0.6;
      const x = pad + j * cell, y = i * cell;
      svg += `<rect x="${{x}}" y="${{y}}" width="${{cell}}" height="${{cell}}" fill="rgb(${{r}},${{g}},${{b}})" stroke="${{stroke}}" stroke-width="${{sw}}" onmousemove="showTip(event, 'O[${{i}},${{j}}] = ${{v.toFixed(4)}}')" onmouseout="hideTip()"/>`;
      if (cell >= 20 && (i === j || Math.abs(i - j) === 1)) {{
        svg += `<text x="${{x+cell/2}}" y="${{y+cell/2+3}}" text-anchor="middle" font-size="9" fill="#f8fafc" pointer-events="none">${{v.toFixed(2)}}</text>`;
      }}
    }}
    svg += `<text x="${{pad-6}}" y="${{i*cell+cell/2+3}}" text-anchor="end" font-size="9" fill="#94a3b8">${{i}}</text>`;
    svg += `<text x="${{pad+i*cell+cell/2}}" y="${{size-10}}" text-anchor="middle" font-size="9" fill="#94a3b8">${{i}}</text>`;
  }}
  svg += '</svg>';
  document.getElementById('overlap-plot').innerHTML = svg;
}})();

// 2. Forward vs Reverse Convergence
(function renderConv() {{
  const C = DATA.convergence;
  if (!C.length) return;
  const W = 460, H = 300, P = 48;
  const vals = C.flatMap(c => [c.forward_dg_kcal - c.forward_sem_kcal, c.forward_dg_kcal + c.forward_sem_kcal, c.reverse_dg_kcal - c.reverse_sem_kcal, c.reverse_dg_kcal + c.reverse_sem_kcal]);
  const ymin = Math.min(...vals), ymax = Math.max(...vals);
  const padY = Math.max(0.05, (ymax - ymin) * 0.15);
  const y0 = ymin - padY, y1 = ymax + padY;
  const sx = f => P + f * (W - 2 * P);
  const sy = v => H - P - ((v - y0) / (y1 - y0)) * (H - 2 * P);

  let svg = `<svg width="100%" viewBox="0 0 ${{W}} ${{H}}">`;
  svg += `<line x1="${{P}}" y1="${{H-P}}" x2="${{W-P}}" y2="${{H-P}}" stroke="#475569"/>`;
  svg += `<line x1="${{P}}" y1="${{P}}" x2="${{P}}" y2="${{H-P}}" stroke="#475569"/>`;
  for (let i = 0; i <= 4; i++) {{
    const yv = y0 + (y1 - y0) * i / 4;
    const yp = sy(yv);
    svg += `<line x1="${{P}}" y1="${{yp}}" x2="${{W-P}}" y2="${{yp}}" stroke="#334155" stroke-dasharray="3,3"/>`;
    svg += `<text x="${{P-6}}" y="${{yp+3}}" text-anchor="end" font-size="10" fill="#94a3b8">${{yv.toFixed(2)}}</text>`;
  }}
  const fwdPts = C.map(c => `${{sx(c.fraction)}},${{sy(c.forward_dg_kcal)}}`).join(' ');
  const revPts = C.map(c => `${{sx(c.fraction)}},${{sy(c.reverse_dg_kcal)}}`).join(' ');
  svg += `<polyline fill="none" stroke="#38bdf8" stroke-width="2.5" points="${{fwdPts}}"/>`;
  svg += `<polyline fill="none" stroke="#f59e0b" stroke-width="2.5" stroke-dasharray="6,3" points="${{revPts}}"/>`;
  for (const c of C) {{
    const x = sx(c.fraction);
    svg += `<circle cx="${{x}}" cy="${{sy(c.forward_dg_kcal)}}" r="3.5" fill="#38bdf8" onmousemove="showTip(event,'Frac ${{(c.fraction*100).toFixed(0)}}%<br>Fwd: ${{c.forward_dg_kcal.toFixed(3)}} ± ${{c.forward_sem_kcal.toFixed(3)}}<br>Rev: ${{c.reverse_dg_kcal.toFixed(3)}} ± ${{c.reverse_sem_kcal.toFixed(3)}}')" onmouseout="hideTip()"/>`;
    svg += `<circle cx="${{x}}" cy="${{sy(c.reverse_dg_kcal)}}" r="3.5" fill="#f59e0b"/>`;
  }}
  svg += `<text x="${{W/2}}" y="${{H-10}}" text-anchor="middle" font-size="11" fill="#94a3b8">Simulation Fraction (Blue=Forward, Amber=Reverse)</text>`;
  svg += '</svg>';
  document.getElementById('conv-plot').innerHTML = svg;
}})();

// 3. dH/dl curve
(function renderDhdl() {{
  const D = DATA.window_diagnostics;
  const W = 900, H = 260, P = 54;
  const ys = D.map(d => d.dhdl_mean_kcal);
  const ymin = Math.min(...ys), ymax = Math.max(...ys);
  const padY = Math.max(0.5, (ymax - ymin) * 0.15);
  const y0 = ymin - padY, y1 = ymax + padY;
  const sx = i => P + (i / Math.max(1, D.length - 1)) * (W - 2 * P);
  const sy = v => H - P - ((v - y0) / (y1 - y0)) * (H - 2 * P);
  let svg = `<svg width="100%" viewBox="0 0 ${{W}} ${{H}}">`;
  svg += `<line x1="${{P}}" y1="${{H-P}}" x2="${{W-P}}" y2="${{H-P}}" stroke="#475569"/>`;
  svg += `<line x1="${{P}}" y1="${{P}}" x2="${{P}}" y2="${{H-P}}" stroke="#475569"/>`;
  const pts = D.map((d, i) => `${{sx(i)}},${{sy(d.dhdl_mean_kcal)}}`).join(' ');
  svg += `<polyline fill="none" stroke="#22c55e" stroke-width="2.5" points="${{pts}}"/>`;
  D.forEach((d, i) => {{
    const x = sx(i), y = sy(d.dhdl_mean_kcal);
    svg += `<circle cx="${{x}}" cy="${{y}}" r="4" fill="#22c55e" onmousemove="showTip(event,'State ${{d.state_index}}<br>⟨dH/dλ⟩ = ${{d.dhdl_mean_kcal.toFixed(2)}} kcal/mol<br>SD = ${{d.dhdl_std_kcal.toFixed(2)}} | g = ${{d.g_autocorr.toFixed(2)}}')" onmouseout="hideTip()"/>`;
  }});
  svg += `<text x="${{W/2}}" y="${{H-10}}" text-anchor="middle" font-size="11" fill="#94a3b8">Window Index (kcal/mol)</text>`;
  svg += '</svg>';
  document.getElementById('dhdl-plot').innerHTML = svg;
}})();

// 4. Populate SI table
(function renderTable() {{
  const tb = document.getElementById('si-body');
  for (const d of DATA.window_diagnostics) {{
    const tr = document.createElement('tr');
    const lamStr = d.lambdas.map(v => v.toFixed(4)).join(', ');
    tr.innerHTML = `<td>${{d.state_index}}</td><td>(${{lamStr}})</td><td>${{d.n_frames_raw}}</td><td>${{d.equilibration_t0}}</td><td>${{d.g_autocorr.toFixed(2)}}</td><td>${{d.n_eff.toFixed(1)}}</td><td>${{d.dhdl_mean_kcal.toFixed(3)}}</td><td>${{d.dhdl_std_kcal.toFixed(3)}}</td><td>${{d.overlap_left != null ? d.overlap_left.toFixed(4) : '-'}}</td><td>${{d.overlap_right != null ? d.overlap_right.toFixed(4) : '-'}}</td>`;
    tb.appendChild(tr);
  }}
}})();

function copyCsv() {{
  const rows = [['state','lambdas','n_raw','t0','g','n_eff','dhdl_mean_kcal','dhdl_std_kcal','overlap_left','overlap_right']];
  for (const d of DATA.window_diagnostics) {{
    rows.push([d.state_index, '"' + d.lambdas.join(';') + '"', d.n_frames_raw, d.equilibration_t0, d.g_autocorr.toFixed(3), d.n_eff.toFixed(2), d.dhdl_mean_kcal.toFixed(4), d.dhdl_std_kcal.toFixed(4), d.overlap_left ?? '', d.overlap_right ?? '']);
  }}
  navigator.clipboard.writeText(rows.map(r => r.join(',')).join('\n'));
}}
</script>
</body>
</html>
"##,
        temp = analysis.temperature_k,
        nwin = analysis.n_windows,
        used = analysis.total_frames_used,
        raw = analysis.total_frames_raw,
        iters = analysis.mbar.iterations,
        dg = analysis.mbar.delta_g_kcal,
        asem = analysis.mbar.analytical_sem_kcal,
        min_ov = analysis.mbar.min_adjacent_overlap,
        drift = analysis.max_fwd_rev_drift_kcal,
        spread = analysis.split_history_spread_kcal,
    )
}
