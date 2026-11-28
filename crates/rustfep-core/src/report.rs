//! Self-contained interactive HTML diagnostic dashboard generator.
//!
//! Produces a single zero-dependency, offline-ready `.html` file styled in a
//! clean Apple Bento Grid aesthetic containing:
//! - Executive Bento KPI tiles (MBAR ΔG hero card, TI ΔG, Min Adjacent Overlap, Max Fwd/Rev Drift)
//! - Automated diagnostics status bar with calm Apple-style severity pills
//! - Interactive SVG Phase-Space Overlap Matrix O_ij with frosted tooltips & critical-gap highlights
//! - Interactive Forward vs. Reverse Time Convergence plot with ±SE ribbon
//! - Multi-view Window Profile card with segmented control (⟨dH/dλ⟩, N_eff, Adjacent Overlap)
//! - Publication-ready Supporting Information (SI) window table with 1-click CSV copy & JSON export
//! - Built-in Light / Dark Apple appearance toggle.

use crate::diagnostics::FullLegAnalysis;

pub fn generate_html_report(title: &str, analysis: &FullLegAnalysis) -> String {
    let data_json = serde_json::to_string(analysis)
        .unwrap_or_else(|_| "{}".to_string())
        .replace("</", "<\\/");
    let escaped_title = title
        .replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;");

    let ti_val = analysis
        .ti_trapezoid
        .as_ref()
        .map(|t| format!("{:+.3}", t.delta_g))
        .unwrap_or_else(|| "N/A".to_string());
    let ti_sub = analysis
        .ti_trapezoid
        .as_ref()
        .map(|t| format!("± {:.3} kcal/mol · g-corrected", t.uncertainty))
        .unwrap_or_else(|| "dH/dλ channel unavailable".to_string());

    let boot_str = analysis
        .mbar
        .bootstrap_sem_kcal
        .map(|s| format!("Boot ± {:.4}", s))
        .unwrap_or_else(|| "Boot not run".to_string());

    let retention_pct = if analysis.total_frames_raw > 0 {
        (analysis.total_frames_used as f64 / analysis.total_frames_raw as f64) * 100.0
    } else {
        0.0
    };

    let (overlap_class, overlap_badge) = if analysis.mbar.min_adjacent_overlap < 0.03 {
        ("status-bad", "Critical gap")
    } else if analysis.mbar.min_adjacent_overlap < 0.10 {
        ("status-warn", "Below 0.10")
    } else {
        ("status-ok", "Healthy")
    };

    let (drift_class, drift_badge) = if analysis.max_fwd_rev_drift_kcal > 0.5 {
        ("status-warn", "Check convergence")
    } else {
        ("status-ok", "Converged")
    };

    let overlap_pct = ((analysis.mbar.min_adjacent_overlap / 0.15).clamp(0.0, 1.0)) * 100.0;

    let mut warnings_html = String::new();
    if analysis.warnings.is_empty() {
        warnings_html.push_str(
            "<div class='diag-pill ok'><span class='diag-dot'></span><span>All phase-space overlap, effective sample size, and forward/reverse convergence checks passed.</span></div>",
        );
    } else {
        for w in &analysis.warnings {
            let escaped_w = w
                .replace('&', "&amp;")
                .replace('<', "&lt;")
                .replace('>', "&gt;");
            let cls = if w.contains("CRITICAL") { "bad" } else { "warn" };
            warnings_html.push_str(&format!(
                "<div class='diag-pill {cls}'><span class='diag-dot'></span><span>{escaped_w}</span></div>\n"
            ));
        }
    }

    format!(
        r##"<!DOCTYPE html>
<html lang="en" data-theme="light">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>RustFEP — {escaped_title}</title>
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
    --border: rgba(0, 0, 0, 0.055);
    --hairline: #EBEBF0;
    --shadow: 0 1px 2px rgba(0, 0, 0, 0.03), 0 8px 24px rgba(0, 0, 0, 0.032);
    --blue: #0071E3;
    --blue-soft: rgba(0, 113, 227, 0.09);
    --green: #1D8F42;
    --green-bg: #EFFAF2;
    --amber: #B25E00;
    --amber-bg: #FFF7EB;
    --red: #D70015;
    --red-bg: #FFF0F1;
    --hover-row: #FAFAFC;
    --tooltip-bg: rgba(29, 29, 31, 0.92);
    --tooltip-ink: #F5F5F7;
    --grid-line: #EFEFF4;
    --axis-line: #D2D2D7;
    --rev-stroke: #1D1D1F;
    --bar-track: #ECECF0;
  }}

  html[data-theme="dark"] {{
    --bg: #000000;
    --surface: #1C1C1E;
    --surface-subtle: #2C2C2E;
    --hero-bg: #0071E3;
    --hero-ink: #FFFFFF;
    --hero-muted: rgba(255, 255, 255, 0.78);
    --ink: #F5F5F7;
    --ink-secondary: #A1A1A6;
    --ink-tertiary: #8E8E93;
    --border: rgba(255, 255, 255, 0.08);
    --hairline: #2C2C2E;
    --shadow: 0 2px 16px rgba(0, 0, 0, 0.45);
    --blue: #2997FF;
    --blue-soft: rgba(41, 151, 255, 0.14);
    --green: #30D158;
    --green-bg: rgba(48, 209, 88, 0.14);
    --amber: #FF9F0A;
    --amber-bg: rgba(255, 159, 10, 0.14);
    --red: #FF453A;
    --red-bg: rgba(255, 69, 58, 0.16);
    --hover-row: #242426;
    --tooltip-bg: rgba(44, 44, 46, 0.96);
    --tooltip-ink: #F5F5F7;
    --grid-line: #2C2C2E;
    --axis-line: #3A3A3C;
    --rev-stroke: #D1D1D6;
    --bar-track: #2C2C2E;
  }}

  * {{ box-sizing: border-box; margin: 0; padding: 0; }}

  body {{
    background: var(--bg);
    color: var(--ink);
    font-family: -apple-system, BlinkMacSystemFont, "SF Pro Display", "SF Pro Text", "Inter", "Helvetica Neue", "Nimbus Sans", sans-serif;
    -webkit-font-smoothing: antialiased;
    -moz-osx-font-smoothing: grayscale;
    font-variant-numeric: tabular-nums;
    line-height: 1.45;
    padding: 36px 28px 48px;
    transition: background 0.2s ease, color 0.2s ease;
  }}

  .container {{
    max-width: 1380px;
    margin: 0 auto;
    display: flex;
    flex-direction: column;
    gap: 18px;
  }}

  /* Header */
  .header {{
    display: flex;
    justify-content: space-between;
    align-items: flex-end;
    flex-wrap: wrap;
    gap: 16px;
    padding: 0 4px 4px;
  }}

  .header > div:first-child {{
    flex: 1 1 480px;
    min-width: 0;
  }}

  .eyebrow {{
    font-size: 11.5px;
    font-weight: 600;
    letter-spacing: 0.08em;
    text-transform: uppercase;
    color: var(--ink-secondary);
    margin-bottom: 6px;
  }}

  h1 {{
    font-size: clamp(22px, 2.2vw, 31px);
    font-weight: 700;
    letter-spacing: -0.03em;
    line-height: 1.15;
    color: var(--ink);
    overflow-wrap: anywhere;
  }}

  .header-right {{
    display: flex;
    flex-direction: column;
    align-items: flex-end;
    gap: 10px;
    flex-shrink: 0;
  }}

  .header-meta {{
    font-size: 13px;
    font-weight: 500;
    color: var(--ink-secondary);
    text-align: right;
  }}

  .toolbar {{
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
  }}

  /* Apple Segmented Control */
  .segmented {{
    display: inline-flex;
    background: var(--surface-subtle);
    border: 1px solid var(--border);
    border-radius: 999px;
    padding: 3px;
    gap: 2px;
  }}

  .seg-btn {{
    appearance: none;
    border: none;
    background: transparent;
    color: var(--ink-secondary);
    font-family: inherit;
    font-size: 12px;
    font-weight: 600;
    padding: 5px 12px;
    border-radius: 999px;
    cursor: pointer;
    transition: all 0.16s ease;
  }}

  .seg-btn.active {{
    background: var(--surface);
    color: var(--ink);
    box-shadow: 0 1px 3px rgba(0, 0, 0, 0.08);
  }}

  .pill-btn {{
    appearance: none;
    border: 1px solid var(--border);
    background: var(--surface);
    color: var(--ink);
    font-family: inherit;
    font-size: 12px;
    font-weight: 600;
    padding: 7px 14px;
    border-radius: 999px;
    cursor: pointer;
    box-shadow: 0 1px 2px rgba(0, 0, 0, 0.03);
    transition: transform 0.12s ease, background 0.15s ease, color 0.15s ease;
  }}

  .pill-btn:hover {{
    background: var(--surface-subtle);
  }}

  .pill-btn.primary {{
    background: var(--blue);
    color: #FFFFFF;
    border-color: transparent;
  }}

  .pill-btn.primary:hover {{
    filter: brightness(1.06);
  }}

  /* Bento Card Base */
  .card {{
    background: var(--surface);
    border-radius: 24px;
    border: 1px solid var(--border);
    box-shadow: var(--shadow);
    padding: 24px 26px;
  }}

  /* Row 1: KPI Bento */
  .kpi-grid {{
    display: grid;
    grid-template-columns: repeat(4, minmax(0, 1fr));
    gap: 18px;
  }}

  @media (max-width: 1024px) {{
    .kpi-grid {{ grid-template-columns: repeat(2, minmax(0, 1fr)); }}
  }}
  @media (max-width: 600px) {{
    .kpi-grid {{ grid-template-columns: 1fr; }}
  }}

  .kpi-card {{
    padding: 22px 26px;
    display: flex;
    flex-direction: column;
    justify-content: space-between;
    min-height: 146px;
  }}

  .kpi-card.hero {{
    background: var(--hero-bg);
    color: var(--hero-ink);
    border-color: transparent;
    box-shadow: 0 10px 28px rgba(0, 0, 0, 0.12);
  }}

  .kpi-top {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
  }}

  .kpi-label {{
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.06em;
    text-transform: uppercase;
    color: var(--ink-tertiary);
  }}

  .hero .kpi-label {{
    color: var(--hero-muted);
  }}

  .kpi-chip {{
    font-size: 11px;
    font-weight: 600;
    padding: 3px 9px;
    border-radius: 999px;
  }}

  .kpi-chip.status-ok {{ background: var(--green-bg); color: var(--green); }}
  .kpi-chip.status-warn {{ background: var(--amber-bg); color: var(--amber); }}
  .kpi-chip.status-bad {{ background: var(--red-bg); color: var(--red); }}

  .kpi-metric {{
    margin-top: 10px;
    display: flex;
    align-items: baseline;
    gap: 7px;
    flex-wrap: wrap;
  }}

  .kpi-val {{
    font-size: clamp(32px, 2.8vw, 42px);
    font-weight: 700;
    letter-spacing: -0.04em;
    line-height: 1;
    color: var(--ink);
  }}

  .hero .kpi-val {{ color: var(--hero-ink); }}
  .kpi-val.status-ok {{ color: var(--green); }}
  .kpi-val.status-warn {{ color: var(--amber); }}
  .kpi-val.status-bad {{ color: var(--red); }}

  .kpi-unit {{
    font-size: 14px;
    font-weight: 600;
    color: var(--ink-secondary);
    letter-spacing: -0.015em;
  }}

  .hero .kpi-unit {{ color: var(--hero-muted); }}

  .kpi-sub {{
    margin-top: 10px;
    font-size: 12.5px;
    font-weight: 500;
    color: var(--ink-secondary);
  }}

  .hero .kpi-sub {{ color: var(--hero-muted); }}

  .mini-track {{
    margin-top: 8px;
    height: 5px;
    width: 100%;
    border-radius: 999px;
    background: var(--bar-track);
    overflow: hidden;
  }}

  .mini-fill {{
    height: 100%;
    border-radius: 999px;
    background: var(--blue);
  }}

  .mini-fill.status-ok {{ background: var(--green); }}
  .mini-fill.status-warn {{ background: var(--amber); }}
  .mini-fill.status-bad {{ background: var(--red); }}

  /* Diagnostics Strip */
  .diag-card {{
    padding: 18px 24px;
    display: flex;
    flex-direction: column;
    gap: 10px;
  }}

  .diag-header {{
    display: flex;
    align-items: baseline;
    gap: 10px;
  }}

  .section-eyebrow {{
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.07em;
    text-transform: uppercase;
    color: var(--blue);
  }}

  .section-title {{
    font-size: 15px;
    font-weight: 600;
    letter-spacing: -0.015em;
    color: var(--ink);
  }}

  .diag-list {{
    display: grid;
    grid-template-columns: repeat(auto-fit, minmax(400px, 1fr));
    gap: 8px;
  }}

  .diag-pill {{
    display: flex;
    align-items: center;
    gap: 10px;
    padding: 10px 14px;
    border-radius: 14px;
    font-size: 13px;
    font-weight: 500;
  }}

  .diag-pill.ok {{ background: var(--green-bg); color: var(--green); }}
  .diag-pill.warn {{ background: var(--amber-bg); color: var(--amber); }}
  .diag-pill.bad {{ background: var(--red-bg); color: var(--red); }}

  .diag-dot {{
    width: 8px;
    height: 8px;
    border-radius: 50%;
    flex-shrink: 0;
    background: currentColor;
  }}

  /* Charts Bento Grid */
  .charts-row {{
    display: grid;
    grid-template-columns: 1fr 1.15fr;
    gap: 18px;
  }}

  @media (max-width: 960px) {{
    .charts-row {{ grid-template-columns: 1fr; }}
  }}

  .card-head {{
    display: flex;
    justify-content: space-between;
    align-items: flex-start;
    gap: 12px;
    flex-wrap: wrap;
    margin-bottom: 14px;
  }}

  .card-title {{
    font-size: 18px;
    font-weight: 600;
    letter-spacing: -0.025em;
    color: var(--ink);
  }}

  .card-sub {{
    font-size: 12.5px;
    font-weight: 400;
    color: var(--ink-secondary);
    margin-top: 2px;
  }}

  .legend-inline {{
    display: inline-flex;
    align-items: center;
    gap: 14px;
    flex-wrap: wrap;
    font-size: 11.5px;
    font-weight: 500;
    color: var(--ink-secondary);
    padding-top: 3px;
  }}

  .legend-item {{
    display: inline-flex;
    align-items: center;
    gap: 6px;
  }}

  .dot {{
    width: 8px;
    height: 8px;
    border-radius: 50%;
    display: inline-block;
  }}

  .dash-line {{
    width: 14px;
    height: 0;
    border-top: 2px dashed var(--rev-stroke);
    display: inline-block;
  }}

  .plot-stage {{
    width: 100%;
    display: flex;
    justify-content: center;
    align-items: center;
  }}

  /* Table Bento Card */
  .table-wrap {{
    overflow-x: auto;
    margin-top: 6px;
  }}

  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 12.5px;
  }}

  th, td {{
    padding: 10px 12px;
    border-bottom: 1px solid var(--hairline);
    text-align: right;
    white-space: nowrap;
  }}

  th:first-child, td:first-child,
  th:nth-child(2), td:nth-child(2) {{
    text-align: left;
  }}

  th {{
    font-size: 11px;
    font-weight: 600;
    letter-spacing: 0.04em;
    text-transform: uppercase;
    color: var(--ink-tertiary);
    padding-bottom: 11px;
  }}

  tbody tr:last-child td {{
    border-bottom: none;
  }}

  tbody tr:hover {{
    background: var(--hover-row);
  }}

  .ov-badge {{
    display: inline-block;
    padding: 2px 8px;
    border-radius: 999px;
    font-weight: 600;
    font-size: 11.5px;
  }}

  .ov-ok {{ background: var(--green-bg); color: var(--green); }}
  .ov-warn {{ background: var(--amber-bg); color: var(--amber); }}
  .ov-bad {{ background: var(--red-bg); color: var(--red); }}

  /* Footer */
  .footer {{
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    padding: 4px 6px 0;
    font-size: 12px;
    font-weight: 500;
    color: var(--ink-tertiary);
  }}

  .footer strong {{
    color: var(--ink);
    font-weight: 600;
  }}

  /* Frosted Tooltip */
  #tooltip {{
    position: fixed;
    pointer-events: none;
    background: var(--tooltip-bg);
    color: var(--tooltip-ink);
    backdrop-filter: blur(12px);
    -webkit-backdrop-filter: blur(12px);
    padding: 8px 12px;
    border-radius: 12px;
    font-size: 12px;
    font-weight: 500;
    line-height: 1.45;
    box-shadow: 0 8px 24px rgba(0, 0, 0, 0.22);
    display: none;
    z-index: 999;
    white-space: nowrap;
  }}
</style>
</head>
<body>
  <div id="tooltip"></div>
  <div class="container">
    <!-- Editorial Header -->
    <header class="header">
      <div>
        <div class="eyebrow">RustFEP · Diagnostic Dashboard</div>
        <h1>{escaped_title}</h1>
      </div>
      <div class="header-right">
        <div class="header-meta">
          T = {temp:.2} K &nbsp;·&nbsp; {nwin} λ-windows &nbsp;·&nbsp; {used} / {raw} frames ({retention_pct:.0}%) &nbsp;·&nbsp; {iters} Newton iters
        </div>
        <div class="toolbar">
          <div class="segmented" role="group" aria-label="Appearance">
            <button class="seg-btn active" id="theme-light" onclick="setTheme('light')">Light</button>
            <button class="seg-btn" id="theme-dark" onclick="setTheme('dark')">Dark</button>
          </div>
          <button class="pill-btn" id="copy-csv-btn" onclick="copyCsv()">Copy CSV</button>
          <button class="pill-btn primary" onclick="downloadJson()">Export JSON</button>
        </div>
      </div>
    </header>

    <!-- Row 1: Executive Bento KPIs -->
    <section class="kpi-grid">
      <div class="card kpi-card hero">
        <div class="kpi-top">
          <div class="kpi-label">MBAR ΔG (0 → 1)</div>
        </div>
        <div class="kpi-metric">
          <div class="kpi-val">{dg:+.4}</div>
          <div class="kpi-unit">kcal/mol</div>
        </div>
        <div class="kpi-sub">Analytic SE ± {asem:.4} &nbsp;·&nbsp; {boot_str}</div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-top">
          <div class="kpi-label">TI (Trapezoid)</div>
        </div>
        <div class="kpi-metric">
          <div class="kpi-val">{ti_val}</div>
          <div class="kpi-unit">kcal/mol</div>
        </div>
        <div class="kpi-sub">{ti_sub}</div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-top">
          <div class="kpi-label">Min Adjacent Overlap</div>
          <span class="kpi-chip {overlap_class}">{overlap_badge}</span>
        </div>
        <div class="kpi-metric">
          <div class="kpi-val {overlap_class}">{min_ov:.4}</div>
          <div class="kpi-unit">target ≥ 0.10</div>
        </div>
        <div class="mini-track">
          <div class="mini-fill {overlap_class}" style="width:{overlap_pct:.1}%;"></div>
        </div>
      </div>

      <div class="card kpi-card">
        <div class="kpi-top">
          <div class="kpi-label">Max Fwd / Rev Drift</div>
          <span class="kpi-chip {drift_class}">{drift_badge}</span>
        </div>
        <div class="kpi-metric">
          <div class="kpi-val {drift_class}">{drift:.3}</div>
          <div class="kpi-unit">kcal/mol</div>
        </div>
        <div class="kpi-sub">Split-half spread: {spread:.3} kcal/mol</div>
      </div>
    </section>

    <!-- Automated Diagnostics Bento Strip -->
    <section class="card diag-card">
      <div class="diag-header">
        <span class="section-eyebrow">Diagnostics</span>
        <span class="section-title">Automated Thermodynamic Quality Audit</span>
      </div>
      <div class="diag-list">
        {warnings_html}
      </div>
    </section>

    <!-- Row 2: Overlap Matrix & Convergence -->
    <section class="charts-row">
      <div class="card">
        <div class="card-head">
          <div>
            <div class="card-title">Phase-space overlap matrix</div>
            <div class="card-sub">Adjacent O<sub>i,i+1</sub> should stay ≥ 0.10 (red outline &lt; 0.03)</div>
          </div>
          <div class="legend-inline">
            <span class="legend-item">0.00</span>
            <span style="display:inline-block;width:68px;height:8px;border-radius:999px;background:linear-gradient(90deg,#EBEBF0,#66B2FF,#0071E3);"></span>
            <span class="legend-item">1.00</span>
          </div>
        </div>
        <div class="plot-stage" id="overlap-plot"></div>
      </div>

      <div class="card">
        <div class="card-head">
          <div>
            <div class="card-title">Forward vs. reverse convergence</div>
            <div class="card-sub">Cumulative MBAR ΔG across trajectory fraction with ±1 SE ribbon</div>
          </div>
          <div class="legend-inline">
            <span class="legend-item"><span class="dot" style="background:var(--blue);"></span>Forward</span>
            <span class="legend-item"><span class="dash-line"></span>Reverse</span>
          </div>
        </div>
        <div class="plot-stage" id="conv-plot"></div>
      </div>
    </section>

    <!-- Row 3: Multi-View Window Profile Card -->
    <section class="card">
      <div class="card-head">
        <div>
          <div class="card-title" id="profile-title">⟨dH/dλ⟩ profile across λ-windows</div>
          <div class="card-sub" id="profile-sub">Mean thermodynamic derivative with ±1 SD envelope</div>
        </div>
        <div class="segmented" role="tablist">
          <button class="seg-btn active" id="tab-dhdl" onclick="switchProfile('dhdl')">⟨dH/dλ⟩ Curve</button>
          <button class="seg-btn" id="tab-neff" onclick="switchProfile('neff')">N_eff &amp; g</button>
          <button class="seg-btn" id="tab-ov" onclick="switchProfile('ov')">Adjacent Overlap</button>
        </div>
      </div>
      <div class="plot-stage" id="profile-plot"></div>
    </section>

    <!-- Row 4: Publication SI Window Table -->
    <section class="card">
      <div class="card-head" style="margin-bottom:8px;">
        <div>
          <div class="card-title">Supporting Information window table</div>
          <div class="card-sub">Per-window equilibration t₀, autocorrelation g, N_eff, and adjacent overlap O</div>
        </div>
      </div>
      <div class="table-wrap">
        <table id="si-table">
          <thead>
            <tr>
              <th>State</th>
              <th>λ Vector</th>
              <th>Raw</th>
              <th>t<sub>0</sub></th>
              <th>g (AC)</th>
              <th>N<sub>eff</sub></th>
              <th>⟨dH/dλ⟩</th>
              <th>SD</th>
              <th>O<sub>i,i−1</sub></th>
              <th>O<sub>i,i+1</sub></th>
            </tr>
          </thead>
          <tbody id="si-body"></tbody>
        </table>
      </div>
    </section>

    <footer class="footer">
      <div><strong>RustFEP</strong> &nbsp;·&nbsp; Machine-Precision MBAR &amp; Adaptive FEP Diagnostics</div>
      <div>Self-contained offline report &nbsp;·&nbsp; Shirts &amp; Chodera (2008) analytical covariance</div>
    </footer>
  </div>

<script>
const DATA = {data_json};
const tip = document.getElementById('tooltip');
let activeProfile = 'dhdl';

function cssVar(name) {{
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}}

function showTip(evt, html) {{
  tip.innerHTML = html;
  tip.style.display = 'block';
  const pad = 14;
  let x = evt.clientX + pad;
  let y = evt.clientY + pad;
  if (x + tip.offsetWidth > window.innerWidth - 10) x = evt.clientX - tip.offsetWidth - pad;
  if (y + tip.offsetHeight > window.innerHeight - 10) y = evt.clientY - tip.offsetHeight - pad;
  tip.style.left = x + 'px';
  tip.style.top = y + 'px';
}}
function hideTip() {{ tip.style.display = 'none'; }}

function setTheme(theme) {{
  document.documentElement.setAttribute('data-theme', theme);
  document.getElementById('theme-light').classList.toggle('active', theme === 'light');
  document.getElementById('theme-dark').classList.toggle('active', theme === 'dark');
  renderAllPlots();
}}

function switchProfile(mode) {{
  activeProfile = mode;
  ['dhdl', 'neff', 'ov'].forEach(m => {{
    document.getElementById('tab-' + m).classList.toggle('active', m === mode);
  }});
  const titles = {{
    dhdl: ['⟨dH/dλ⟩ profile across λ-windows', 'Mean thermodynamic derivative with ±1 SD envelope (kcal/mol)'],
    neff: ['Effective sample size N_eff per window', 'Autocorrelation-adjusted independent frames (N_raw − t₀) / g'],
    ov: ['Adjacent phase-space overlap O(i, i+1)', 'Dashed lines mark target ≥ 0.10 (green) and critical 0.03 (red)']
  }};
  document.getElementById('profile-title').textContent = titles[mode][0];
  document.getElementById('profile-sub').textContent = titles[mode][1];
  renderProfile();
}}

function renderOverlap() {{
  const O = DATA.mbar.overlap_matrix;
  const K = O.length;
  const isDark = document.documentElement.getAttribute('data-theme') === 'dark';
  const padL = 28, padB = 24, padT = 6, padR = 6;
  const gridPx = Math.min(390, Math.max(320, K * 32));
  const W = gridPx + padL + padR;
  const H = gridPx + padT + padB;
  const cell = gridPx / K;
  const gap = K <= 12 ? 3 : 1.5;
  const rx = K <= 12 ? 5 : 2.5;
  const muted = cssVar('--ink-tertiary');
  const red = cssVar('--red');

  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;max-width:${{W}}px;height:auto;display:block;">`;
  for (let i = 0; i < K; i++) {{
    for (let j = 0; j < K; j++) {{
      const v = O[i][j];
      const t = Math.pow(Math.min(1, Math.max(0, v)), 0.55);
      let r, g, b;
      if (!isDark) {{
        // Soft alabaster #F2F2F7 -> Apple Blue #0071E3
        r = Math.round(242 + t * (0 - 242));
        g = Math.round(242 + t * (113 - 242));
        b = Math.round(247 + t * (227 - 247));
      }} else {{
        // Dark surface #2C2C2E -> Apple Blue #2997FF
        r = Math.round(44 + t * (41 - 44));
        g = Math.round(44 + t * (151 - 44));
        b = Math.round(46 + t * (255 - 46));
      }}
      const adjBad = (Math.abs(i - j) === 1 && v < 0.03);
      const x = padL + j * cell + gap / 2;
      const y = padT + i * cell + gap / 2;
      const cw = Math.max(2, cell - gap);
      const stroke = adjBad ? red : 'none';
      const sw = adjBad ? 2 : 0;
      svg += `<rect x="${{x.toFixed(1)}}" y="${{y.toFixed(1)}}" width="${{cw.toFixed(1)}}" height="${{cw.toFixed(1)}}" rx="${{rx}}" fill="rgb(${{r}},${{g}},${{b}})" stroke="${{stroke}}" stroke-width="${{sw}}" style="cursor:pointer;" onmousemove="showTip(event, '<strong>O[${{i}}, ${{j}}]</strong> = ${{v.toFixed(4)}}')" onmouseout="hideTip()"/>`;
      if (cell >= 24 && (i === j || Math.abs(i - j) === 1)) {{
        const txtCol = t > 0.42 ? '#FFFFFF' : (isDark ? '#E5E5EA' : '#1D1D1F');
        svg += `<text x="${{(x + cw / 2).toFixed(1)}}" y="${{(y + cw / 2 + 3.5).toFixed(1)}}" text-anchor="middle" font-size="9.5" font-weight="600" fill="${{txtCol}}" pointer-events="none">${{v.toFixed(2)}}</text>`;
      }}
    }}
    svg += `<text x="${{(padL - 8).toFixed(1)}}" y="${{(padT + i * cell + cell / 2 + 3.5).toFixed(1)}}" text-anchor="end" font-size="10" font-weight="500" fill="${{muted}}">${{i}}</text>`;
    svg += `<text x="${{(padL + i * cell + cell / 2).toFixed(1)}}" y="${{(H - 6).toFixed(1)}}" text-anchor="middle" font-size="10" font-weight="500" fill="${{muted}}">${{i}}</text>`;
  }}
  svg += '</svg>';
  document.getElementById('overlap-plot').innerHTML = svg;
}}

function renderConv() {{
  const C = DATA.convergence || [];
  if (!C.length) {{
    document.getElementById('conv-plot').innerHTML = '<div style="padding:48px;color:var(--ink-secondary);font-size:13px;">No convergence sweep data available.</div>';
    return;
  }}
  const W = 540, H = 340, padL = 58, padR = 18, padT = 16, padB = 44;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  const vals = C.flatMap(c => [
    c.forward_dg_kcal - c.forward_sem_kcal,
    c.forward_dg_kcal + c.forward_sem_kcal,
    c.reverse_dg_kcal - c.reverse_sem_kcal,
    c.reverse_dg_kcal + c.reverse_sem_kcal
  ]);
  const ymin = Math.min(...vals), ymax = Math.max(...vals);
  const padY = Math.max(0.08, (ymax - ymin) * 0.18);
  const y0 = ymin - padY, y1 = ymax + padY;
  const sx = f => padL + f * plotW;
  const sy = v => padT + (1 - (v - y0) / (y1 - y0)) * plotH;

  const blue = cssVar('--blue');
  const revCol = cssVar('--rev-stroke');
  const grid = cssVar('--grid-line');
  const muted = cssVar('--ink-tertiary');
  const sec = cssVar('--ink-secondary');
  const surf = cssVar('--surface');

  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;height:auto;display:block;">`;

  // Horizontal hairlines
  for (let i = 0; i <= 4; i++) {{
    const yv = y0 + (y1 - y0) * i / 4;
    const yp = sy(yv);
    svg += `<line x1="${{padL}}" y1="${{yp.toFixed(1)}}" x2="${{W - padR}}" y2="${{yp.toFixed(1)}}" stroke="${{grid}}" stroke-width="1"/>`;
    svg += `<text x="${{padL - 10}}" y="${{(yp + 4).toFixed(1)}}" text-anchor="end" font-size="10.5" font-weight="500" fill="${{muted}}">${{yv.toFixed(2)}}</text>`;
  }}
  // Vertical ticks
  for (const frac of [0.2, 0.4, 0.6, 0.8, 1.0]) {{
    const xp = sx(frac);
    svg += `<line x1="${{xp.toFixed(1)}}" y1="${{padT}}" x2="${{xp.toFixed(1)}}" y2="${{padT + plotH}}" stroke="${{grid}}" stroke-width="1"/>`;
    svg += `<text x="${{xp.toFixed(1)}}" y="${{padT + plotH + 18}}" text-anchor="middle" font-size="10.5" font-weight="500" fill="${{muted}}">${{(frac * 100).toFixed(0)}}%</text>`;
  }}

  // Forward ±1 SE confidence ribbon
  const upper = C.map(c => `${{sx(c.fraction).toFixed(1)}},${{sy(c.forward_dg_kcal + c.forward_sem_kcal).toFixed(1)}}`);
  const lower = [...C].reverse().map(c => `${{sx(c.fraction).toFixed(1)}},${{sy(c.forward_dg_kcal - c.forward_sem_kcal).toFixed(1)}}`);
  svg += `<polygon points="${{upper.concat(lower).join(' ')}}" fill="${{blue}}" fill-opacity="0.11"/>`;

  const fwdPts = C.map(c => `${{sx(c.fraction).toFixed(1)}},${{sy(c.forward_dg_kcal).toFixed(1)}}`).join(' ');
  const revPts = C.map(c => `${{sx(c.fraction).toFixed(1)}},${{sy(c.reverse_dg_kcal).toFixed(1)}}`).join(' ');
  svg += `<polyline fill="none" stroke="${{revCol}}" stroke-width="2" stroke-dasharray="5,4" stroke-linecap="round" points="${{revPts}}"/>`;
  svg += `<polyline fill="none" stroke="${{blue}}" stroke-width="2.6" stroke-linecap="round" stroke-linejoin="round" points="${{fwdPts}}"/>`;

  for (const c of C) {{
    const x = sx(c.fraction);
    const yf = sy(c.forward_dg_kcal);
    const yr = sy(c.reverse_dg_kcal);
    const tipHtml = `<strong>${{(c.fraction * 100).toFixed(0)}}% trajectory</strong><br>Forward: ${{c.forward_dg_kcal.toFixed(3)}} ± ${{c.forward_sem_kcal.toFixed(3)}} kcal/mol<br>Reverse: ${{c.reverse_dg_kcal.toFixed(3)}} ± ${{c.reverse_sem_kcal.toFixed(3)}} kcal/mol`;
    svg += `<circle cx="${{x.toFixed(1)}}" cy="${{yr.toFixed(1)}}" r="3.4" fill="${{surf}}" stroke="${{revCol}}" stroke-width="1.8" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
    svg += `<circle cx="${{x.toFixed(1)}}" cy="${{yf.toFixed(1)}}" r="4.2" fill="${{blue}}" stroke="${{surf}}" stroke-width="1.8" style="cursor:pointer;" onmousemove="showTip(event,'${{tipHtml}}')" onmouseout="hideTip()"/>`;
  }}

  svg += `<text x="${{padL + plotW / 2}}" y="${{H - 6}}" text-anchor="middle" font-size="11" font-weight="500" fill="${{sec}}">Trajectory Fraction</text>`;
  svg += `<text transform="translate(14,${{padT + plotH / 2}}) rotate(-90)" text-anchor="middle" font-size="11" font-weight="500" fill="${{sec}}">MBAR ΔG (kcal/mol)</text>`;
  svg += `<rect x="${{padL}}" y="${{padT}}" width="${{plotW}}" height="${{plotH}}" rx="10" fill="none" stroke="${{grid}}" stroke-width="1"/>`;
  svg += '</svg>';
  document.getElementById('conv-plot').innerHTML = svg;
}}

function renderProfile() {{
  const D = DATA.window_diagnostics || [];
  if (!D.length) return;
  const W = 1220, H = 260, padL = 62, padR = 24, padT = 18, padB = 42;
  const plotW = W - padL - padR, plotH = H - padT - padB;
  const blue = cssVar('--blue');
  const green = cssVar('--green');
  const amber = cssVar('--amber');
  const red = cssVar('--red');
  const grid = cssVar('--grid-line');
  const muted = cssVar('--ink-tertiary');
  const sec = cssVar('--ink-secondary');
  const surf = cssVar('--surface');

  let svg = `<svg viewBox="0 0 ${{W}} ${{H}}" style="width:100%;height:auto;display:block;">`;

  if (activeProfile === 'dhdl') {{
    const loVals = D.map(d => d.dhdl_mean_kcal - d.dhdl_std_kcal);
    const hiVals = D.map(d => d.dhdl_mean_kcal + d.dhdl_std_kcal);
    const ymin = Math.min(...loVals), ymax = Math.max(...hiVals);
    const padY = Math.max(0.5, (ymax - ymin) * 0.14);
    const y0 = ymin - padY, y1 = ymax + padY;
    const sx = i => padL + (D.length === 1 ? plotW / 2 : (i / (D.length - 1)) * plotW);
    const sy = v => padT + (1 - (v - y0) / (y1 - y0)) * plotH;

    for (let i = 0; i <= 4; i++) {{
      const yv = y0 + (y1 - y0) * i / 4;
      const yp = sy(yv);
      svg += `<line x1="${{padL}}" y1="${{yp.toFixed(1)}}" x2="${{W - padR}}" y2="${{yp.toFixed(1)}}" stroke="${{grid}}" stroke-width="1"/>`;
      svg += `<text x="${{padL - 10}}" y="${{(yp + 4).toFixed(1)}}" text-anchor="end" font-size="11" font-weight="500" fill="${{muted}}">${{yv.toFixed(1)}}</text>`;
    }}

    // ±1 SD envelope
    const topPts = D.map((d, i) => `${{sx(i).toFixed(1)}},${{sy(d.dhdl_mean_kcal + d.dhdl_std_kcal).toFixed(1)}}`);
    const botPts = [...D].reverse().map((d, idx) => `${{sx(D.length - 1 - idx).toFixed(1)}},${{sy(d.dhdl_mean_kcal - d.dhdl_std_kcal).toFixed(1)}}`);
    svg += `<polygon points="${{topPts.concat(botPts).join(' ')}}" fill="${{blue}}" fill-opacity="0.10"/>`;

    const pts = D.map((d, i) => `${{sx(i).toFixed(1)}},${{sy(d.dhdl_mean_kcal).toFixed(1)}}`).join(' ');
    svg += `<polyline fill="none" stroke="${{blue}}" stroke-width="2.8" stroke-linecap="round" stroke-linejoin="round" points="${{pts}}"/>`;

    D.forEach((d, i) => {{
      const x = sx(i), y = sy(d.dhdl_mean_kcal);
      svg += `<circle cx="${{x.toFixed(1)}}" cy="${{y.toFixed(1)}}" r="5" fill="${{blue}}" stroke="${{surf}}" stroke-width="2" style="cursor:pointer;" onmousemove="showTip(event,'<strong>Window ${{d.state_index}}</strong><br>⟨dH/dλ⟩ = ${{d.dhdl_mean_kcal.toFixed(2)}} ± ${{d.dhdl_std_kcal.toFixed(2)}} kcal/mol<br>g = ${{d.g_autocorr.toFixed(2)}} · N_eff = ${{d.n_eff.toFixed(0)}}')" onmouseout="hideTip()"/>`;
      svg += `<text x="${{x.toFixed(1)}}" y="${{padT + plotH + 18}}" text-anchor="middle" font-size="11" font-weight="500" fill="${{muted}}">${{d.state_index}}</text>`;
    }});

    svg += `<text x="${{padL + plotW / 2}}" y="${{H - 4}}" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">λ-Window Index</text>`;
    svg += `<text transform="translate(15,${{padT + plotH / 2}}) rotate(-90)" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">⟨dH/dλ⟩ (kcal/mol)</text>`;
  }} else if (activeProfile === 'neff') {{
    const maxN = Math.max(...D.map(d => d.n_eff), 10) * 1.15;
    const step = plotW / D.length;
    const bw = Math.min(44, step * 0.56);
    const sy = v => padT + (1 - v / maxN) * plotH;

    for (let i = 0; i <= 4; i++) {{
      const yv = maxN * i / 4;
      const yp = sy(yv);
      svg += `<line x1="${{padL}}" y1="${{yp.toFixed(1)}}" x2="${{W - padR}}" y2="${{yp.toFixed(1)}}" stroke="${{grid}}" stroke-width="1"/>`;
      svg += `<text x="${{padL - 10}}" y="${{(yp + 4).toFixed(1)}}" text-anchor="end" font-size="11" font-weight="500" fill="${{muted}}">${{yv.toFixed(0)}}</text>`;
    }}

    D.forEach((d, i) => {{
      const cx = padL + (i + 0.5) * step;
      const y = sy(d.n_eff);
      const bh = Math.max(2, padT + plotH - y);
      const col = d.n_eff < 50 ? amber : blue;
      svg += `<rect x="${{(cx - bw / 2).toFixed(1)}}" y="${{y.toFixed(1)}}" width="${{bw.toFixed(1)}}" height="${{bh.toFixed(1)}}" rx="6" fill="${{col}}" style="cursor:pointer;" onmousemove="showTip(event,'<strong>Window ${{d.state_index}}</strong><br>N_eff = ${{d.n_eff.toFixed(1)}}<br>Autocorr g = ${{d.g_autocorr.toFixed(2)}} · t₀ = ${{d.equilibration_t0}}')" onmouseout="hideTip()"/>`;
      svg += `<text x="${{cx.toFixed(1)}}" y="${{padT + plotH + 18}}" text-anchor="middle" font-size="11" font-weight="500" fill="${{muted}}">${{d.state_index}}</text>`;
    }});

    svg += `<text x="${{padL + plotW / 2}}" y="${{H - 4}}" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">λ-Window Index</text>`;
    svg += `<text transform="translate(15,${{padT + plotH / 2}}) rotate(-90)" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">Effective Samples (N_eff)</text>`;
  }} else {{
    const pairs = [];
    for (let i = 0; i < D.length - 1; i++) {{
      pairs.push({{ label: `${{i}}–${{i + 1}}`, val: D[i].overlap_right ?? 0 }});
    }}
    const maxV = Math.max(...pairs.map(p => p.val), 0.15) * 1.15;
    const step = plotW / Math.max(1, pairs.length);
    const bw = Math.min(48, step * 0.56);
    const sy = v => padT + (1 - v / maxV) * plotH;

    for (let i = 0; i <= 4; i++) {{
      const yv = maxV * i / 4;
      const yp = sy(yv);
      svg += `<line x1="${{padL}}" y1="${{yp.toFixed(1)}}" x2="${{W - padR}}" y2="${{yp.toFixed(1)}}" stroke="${{grid}}" stroke-width="1"/>`;
      svg += `<text x="${{padL - 10}}" y="${{(yp + 4).toFixed(1)}}" text-anchor="end" font-size="11" font-weight="500" fill="${{muted}}">${{yv.toFixed(2)}}</text>`;
    }}

    // Reference lines: 0.10 target, 0.03 critical
    if (0.10 <= maxV) {{
      const y10 = sy(0.10);
      svg += `<line x1="${{padL}}" y1="${{y10.toFixed(1)}}" x2="${{W - padR}}" y2="${{y10.toFixed(1)}}" stroke="${{green}}" stroke-width="1.3" stroke-dasharray="5,4"/>`;
    }}
    if (0.03 <= maxV) {{
      const y03 = sy(0.03);
      svg += `<line x1="${{padL}}" y1="${{y03.toFixed(1)}}" x2="${{W - padR}}" y2="${{y03.toFixed(1)}}" stroke="${{red}}" stroke-width="1.3" stroke-dasharray="4,4"/>`;
    }}

    pairs.forEach((p, i) => {{
      const cx = padL + (i + 0.5) * step;
      const y = sy(p.val);
      const bh = Math.max(2, padT + plotH - y);
      const col = p.val < 0.03 ? red : (p.val < 0.10 ? amber : blue);
      svg += `<rect x="${{(cx - bw / 2).toFixed(1)}}" y="${{y.toFixed(1)}}" width="${{bw.toFixed(1)}}" height="${{bh.toFixed(1)}}" rx="6" fill="${{col}}" style="cursor:pointer;" onmousemove="showTip(event,'<strong>Pair ${{p.label}}</strong><br>O = ${{p.val.toFixed(4)}}')" onmouseout="hideTip()"/>`;
      svg += `<text x="${{cx.toFixed(1)}}" y="${{padT + plotH + 18}}" text-anchor="middle" font-size="11" font-weight="500" fill="${{muted}}">${{p.label}}</text>`;
    }});

    svg += `<text x="${{padL + plotW / 2}}" y="${{H - 4}}" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">Adjacent Window Pair</text>`;
    svg += `<text transform="translate(15,${{padT + plotH / 2}}) rotate(-90)" text-anchor="middle" font-size="11.5" font-weight="500" fill="${{sec}}">Overlap O(i, i+1)</text>`;
  }}

  svg += `<rect x="${{padL}}" y="${{padT}}" width="${{plotW}}" height="${{plotH}}" rx="10" fill="none" stroke="${{grid}}" stroke-width="1"/>`;
  svg += '</svg>';
  document.getElementById('profile-plot').innerHTML = svg;
}}

function ovPill(v) {{
  if (v == null) return '<span style="color:var(--ink-tertiary)">—</span>';
  const cls = v < 0.03 ? 'ov-bad' : (v < 0.10 ? 'ov-warn' : 'ov-ok');
  return `<span class="ov-badge ${{cls}}">${{v.toFixed(4)}}</span>`;
}}

function renderTable() {{
  const tb = document.getElementById('si-body');
  tb.innerHTML = '';
  for (const d of DATA.window_diagnostics) {{
    const tr = document.createElement('tr');
    const lamStr = d.lambdas.map(v => v.toFixed(4)).join(', ');
    tr.innerHTML = `<td><strong>${{d.state_index}}</strong></td><td style="color:var(--ink-secondary);">(${{lamStr}})</td><td>${{d.n_frames_raw}}</td><td>${{d.equilibration_t0}}</td><td>${{d.g_autocorr.toFixed(2)}}</td><td>${{d.n_eff.toFixed(1)}}</td><td>${{d.dhdl_mean_kcal.toFixed(3)}}</td><td>${{d.dhdl_std_kcal.toFixed(3)}}</td><td>${{ovPill(d.overlap_left)}}</td><td>${{ovPill(d.overlap_right)}}</td>`;
    tb.appendChild(tr);
  }}
}}

function copyCsv() {{
  const rows = [['state','lambdas','n_raw','t0','g','n_eff','dhdl_mean_kcal','dhdl_std_kcal','overlap_left','overlap_right']];
  for (const d of DATA.window_diagnostics) {{
    rows.push([d.state_index, '"' + d.lambdas.join(';') + '"', d.n_frames_raw, d.equilibration_t0, d.g_autocorr.toFixed(3), d.n_eff.toFixed(2), d.dhdl_mean_kcal.toFixed(4), d.dhdl_std_kcal.toFixed(4), d.overlap_left ?? '', d.overlap_right ?? '']);
  }}
  navigator.clipboard.writeText(rows.map(r => r.join(',')).join('\n')).then(() => {{
    const btn = document.getElementById('copy-csv-btn');
    btn.textContent = 'Copied ✓';
    setTimeout(() => btn.textContent = 'Copy CSV', 1800);
  }});
}}

function downloadJson() {{
  const blob = new Blob([JSON.stringify(DATA, null, 2)], {{ type: 'application/json' }});
  const a = document.createElement('a');
  a.href = URL.createObjectURL(blob);
  a.download = 'rustfep_analysis.json';
  a.click();
}}

function renderAllPlots() {{
  renderOverlap();
  renderConv();
  renderProfile();
}}

renderTable();
renderAllPlots();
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
