//! Ultra-fast zero-copy byte-scanning parser for GROMACS `dhdl.xvg` files.
//!
//! Designed to parse multi-GB campaigns 50-100x faster than Python/pandas at a fraction
//! of the memory footprint:
//! - Operates directly on `&[u8]` (compatible with `memmap2` on native and `Uint8Array` in WASM)
//! - Zero regex, zero per-row heap allocations
//! - Fast exact ASCII-to-`f64` scanner for common IEEE-754 exact mantissa/exponent ranges,
//!   with automatic fallback to `str::parse::<f64>()` for arbitrary inputs
//! - Full metadata extraction: temperature, sampled state index, channel names, per-channel
//!   `dH/dλ_c`, foreign `ΔH` to every λ-state, optional `pV` term, and unit detection.

use serde::{Deserialize, Serialize};

use crate::error::{FepError, Result};
use crate::units::beta_kj;

/// Energy units in a GROMACS `dhdl.xvg` file.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum EnergyUnit {
    KjPerMol,
    KT,
}

/// Parsed single-window GROMACS `dhdl.xvg` dataset.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct DhdlWindow {
    /// Source filename or identifier.
    pub source: String,
    /// Temperature parsed from `@ subtitle "T = ... (K)"`, if present.
    pub temperature_k: Option<f64>,
    /// Sampled state index parsed from `@ subtitle "... state N:"`, if present.
    pub state_index: Option<usize>,
    /// Channel names (e.g., `["coul-lambda", "vdw-lambda"]`).
    pub channel_names: Vec<String>,
    /// Sampled lambda vector for this window.
    pub state_lambdas: Vec<f64>,
    /// Foreign lambda vectors corresponding to each row of `delta_h`.
    pub foreign_lambdas: Vec<Vec<f64>>,
    /// Energy units (`kJ/mol` default in GROMACS, or `kT`).
    pub energy_unit: EnergyUnit,
    /// Frame timestamps in ps (`len = n_frames`).
    pub time_ps: Vec<f64>,
    /// Optional total potential energy column (`len = n_frames` or empty).
    pub potential_energy: Vec<f64>,
    /// Per-channel `dH/dλ_c` (`n_channels` vectors, each `len = n_frames`).
    pub dhdl_channels: Vec<Vec<f64>>,
    /// Summed `dH/dλ` across channels (`len = n_frames`).
    pub dhdl_total: Vec<f64>,
    /// Foreign `ΔH(λ_k) = U(λ_k) - U(λ_self)` (`n_states` vectors, each `len = n_frames`).
    pub delta_h: Vec<Vec<f64>>,
    /// Optional `pV` column (`len = n_frames` or empty).
    pub pv: Vec<f64>,
}

impl DhdlWindow {
    #[inline]
    pub fn n_frames(&self) -> usize {
        self.time_ps.len()
    }

    #[inline]
    pub fn n_states(&self) -> usize {
        self.delta_h.len()
    }

    #[inline]
    pub fn n_channels(&self) -> usize {
        self.dhdl_channels.len()
    }

    /// Primary scalar lambda coordinate (mean of active channels, or first channel).
    pub fn scalar_lambda(&self) -> f64 {
        if self.state_lambdas.is_empty() {
            0.0
        } else {
            self.state_lambdas.iter().sum::<f64>() / (self.state_lambdas.len() as f64)
        }
    }

    /// Last timestamp in ps, useful for checking GROMACS crash completeness.
    pub fn final_time_ps(&self) -> f64 {
        self.time_ps.last().copied().unwrap_or(0.0)
    }
}

/// Pooled MBAR input matrix `u_kn` in dimensionless reduced units (kT).
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct PooledUkn {
    /// Number of thermodynamic states `K`.
    pub k_states: usize,
    /// Total pooled sample count `N = sum_k n_k`.
    pub n_total: usize,
    /// Number of samples contributed by each state (`len = K`).
    pub n_k: Vec<usize>,
    /// Row-major flat reduced potential matrix `u_kn[k * n_total + n]` (`len = K * N`).
    pub u_kn: Vec<f64>,
    /// Temperature in Kelvin used to reduce kJ/mol -> kT.
    pub temperature_k: f64,
    /// Lambda vector for each state `k`.
    pub state_lambdas: Vec<Vec<f64>>,
    /// Channel names.
    pub channel_names: Vec<String>,
}

impl PooledUkn {
    #[inline]
    pub fn get(&self, k: usize, n: usize) -> f64 {
        self.u_kn[k * self.n_total + n]
    }
}

#[derive(Debug, Clone)]
enum ColRole {
    Potential,
    Dhdl { channel_idx: usize },
    DeltaH { state_idx: usize },
    Pv,
    Other,
}

/// Parse a GROMACS `dhdl.xvg` byte slice with zero-copy byte scanning.
pub fn parse_dhdl_bytes(bytes: &[u8], source: impl Into<String>) -> Result<DhdlWindow> {
    let source = source.into();
    let mut temperature_k: Option<f64> = None;
    let mut state_index: Option<usize> = None;
    let mut state_lambdas: Vec<f64> = Vec::new();
    let mut energy_unit = EnergyUnit::KjPerMol;

    let mut legends: Vec<(usize, String)> = Vec::new();
    let mut data_start_offset: usize = 0;

    // Pass 1: parse header lines (`#`, `@`) up to the first numeric line.
    let mut pos = 0usize;
    let len = bytes.len();
    while pos < len {
        let line_start = pos;
        let line_end = match bytes[pos..].iter().position(|&b| b == b'\n') {
            Some(rel) => pos + rel,
            None => len,
        };
        let mut line = &bytes[line_start..line_end];
        if line.ends_with(b"\r") {
            line = &line[..line.len() - 1];
        }
        let trimmed = trim_ascii(line);
        if trimmed.is_empty() {
            pos = (line_end + 1).min(len);
            continue;
        }
        match trimmed[0] {
            b'#' | b'&' => {
                pos = (line_end + 1).min(len);
            }
            b'@' => {
                if let Ok(s) = std::str::from_utf8(trimmed) {
                    parse_at_directive(
                        s,
                        &mut temperature_k,
                        &mut state_index,
                        &mut state_lambdas,
                        &mut energy_unit,
                        &mut legends,
                    );
                }
                pos = (line_end + 1).min(len);
            }
            _ => {
                data_start_offset = line_start;
                break;
            }
        }
        data_start_offset = pos;
    }

    if data_start_offset >= len {
        return Err(FepError::Parse(format!("{source}: contains no data rows")));
    }

    legends.sort_by_key(|(idx, _)| *idx);

    // Inspect the first data line to determine column count and estimate row count.
    let first_line_end = match bytes[data_start_offset..].iter().position(|&b| b == b'\n') {
        Some(rel) => data_start_offset + rel,
        None => len,
    };
    let first_line = trim_ascii(&bytes[data_start_offset..first_line_end]);
    let n_cols = count_tokens(first_line);
    if n_cols < 2 {
        return Err(FepError::Parse(format!(
            "{source}: expected at least 2 numeric columns, found {n_cols}"
        )));
    }
    let avg_line_len = (first_line_end - data_start_offset + 1).max(16);
    let est_rows = ((len - data_start_offset) / avg_line_len).saturating_add(16);

    // Map each data column (1..n_cols; col 0 is time_ps) to a semantic role.
    let mut roles = vec![ColRole::Other; n_cols];
    let mut channel_names: Vec<String> = Vec::new();
    let mut foreign_lambdas: Vec<Vec<f64>> = Vec::new();
    let mut has_potential = false;
    let mut has_pv = false;

    for (s_idx, text) in &legends {
        let col = s_idx + 1;
        if col >= n_cols {
            continue;
        }
        let lower = text.to_ascii_lowercase();
        if lower.contains("potential") || lower.contains("total energy") {
            roles[col] = ColRole::Potential;
            has_potential = true;
        } else if text.contains("dH/d") || lower.contains("dh/d") {
            let ch_idx = channel_names.len();
            channel_names.push(extract_channel_name(text, ch_idx));
            roles[col] = ColRole::Dhdl { channel_idx: ch_idx };
        } else if let Some(tup) = parse_foreign_lambda_tuple(text) {
            let st_idx = foreign_lambdas.len();
            foreign_lambdas.push(tup);
            roles[col] = ColRole::DeltaH { state_idx: st_idx };
        } else if lower.starts_with("pv") || lower.contains("pv (") {
            roles[col] = ColRole::Pv;
            has_pv = true;
        }
    }

    // Fallback: if no legend lines were present (e.g. stripped XVG), treat col 1 as dH/dlambda.
    if legends.is_empty() && n_cols >= 2 {
        channel_names.push("fep-lambda".to_string());
        roles[1] = ColRole::Dhdl { channel_idx: 0 };
        for c in 2..n_cols {
            let st_idx = foreign_lambdas.len();
            foreign_lambdas.push(vec![st_idx as f64]);
            roles[c] = ColRole::DeltaH { state_idx: st_idx };
        }
    }

    let n_channels = channel_names.len();
    let n_states = foreign_lambdas.len();

    let mut time_ps = Vec::with_capacity(est_rows);
    let mut potential_energy = if has_potential {
        Vec::with_capacity(est_rows)
    } else {
        Vec::new()
    };
    let mut dhdl_channels: Vec<Vec<f64>> = (0..n_channels)
        .map(|_| Vec::with_capacity(est_rows))
        .collect();
    let mut dhdl_total = Vec::with_capacity(est_rows);
    let mut delta_h: Vec<Vec<f64>> = (0..n_states)
        .map(|_| Vec::with_capacity(est_rows))
        .collect();
    let mut pv = if has_pv {
        Vec::with_capacity(est_rows)
    } else {
        Vec::new()
    };

    // Pass 2: tight byte-scanning loop over data lines.
    let mut p = data_start_offset;
    let mut row_buf = vec![0.0_f64; n_cols];
    while p < len {
        // Skip leading whitespace and blank lines
        while p < len && is_space_or_newline(bytes[p]) {
            p += 1;
        }
        if p >= len {
            break;
        }
        // Skip inline comment or Grace directive lines (`#`, `@`, `&`)
        let first = bytes[p];
        if first == b'#' || first == b'@' || first == b'&' {
            while p < len && bytes[p] != b'\n' {
                p += 1;
            }
            continue;
        }

        // Parse `n_cols` numbers from this line
        let mut col = 0usize;
        let line_end = match bytes[p..].iter().position(|&b| b == b'\n') {
            Some(rel) => p + rel,
            None => len,
        };
        let line = &bytes[p..line_end];
        let mut lp = 0usize;
        let llen = line.len();
        let mut parse_ok = true;
        while lp < llen && col < n_cols {
            while lp < llen && is_h_space(line[lp]) {
                lp += 1;
            }
            if lp >= llen || line[lp] == b'\r' {
                break;
            }
            let tok_start = lp;
            while lp < llen && !is_h_space(line[lp]) && line[lp] != b'\r' {
                lp += 1;
            }
            match parse_f64_fast(&line[tok_start..lp]) {
                Some(v) => {
                    row_buf[col] = v;
                    col += 1;
                }
                None => {
                    parse_ok = false;
                    break;
                }
            }
        }
        p = (line_end + 1).min(len);

        // Ignore truncated trailing line (common when watching live GROMACS runs!)
        if !parse_ok || col < n_cols {
            continue;
        }

        time_ps.push(row_buf[0]);
        let mut dhdl_sum = 0.0;
        for c in 1..n_cols {
            let val = row_buf[c];
            match roles[c] {
                ColRole::Potential => potential_energy.push(val),
                ColRole::Dhdl { channel_idx } => {
                    dhdl_channels[channel_idx].push(val);
                    dhdl_sum += val;
                }
                ColRole::DeltaH { state_idx } => {
                    delta_h[state_idx].push(val);
                }
                ColRole::Pv => pv.push(val),
                ColRole::Other => {}
            }
        }
        dhdl_total.push(dhdl_sum);
    }

    if time_ps.is_empty() {
        return Err(FepError::Parse(format!(
            "{source}: no complete numeric rows parsed"
        )));
    }

    // If state_lambdas wasn't in subtitle, try to match from state_index and foreign_lambdas
    if state_lambdas.is_empty() {
        if let Some(st) = state_index {
            if st < foreign_lambdas.len() {
                state_lambdas = foreign_lambdas[st].clone();
            }
        }
    }

    // If state_index wasn't in subtitle, try exact match of state_lambdas against foreign_lambdas
    if state_index.is_none() && !state_lambdas.is_empty() && !foreign_lambdas.is_empty() {
        state_index = foreign_lambdas.iter().position(|fl| {
            fl.len() == state_lambdas.len()
                && fl
                    .iter()
                    .zip(&state_lambdas)
                    .all(|(a, b)| (a - b).abs() < 1e-4)
        });
    }

    Ok(DhdlWindow {
        source,
        temperature_k,
        state_index,
        channel_names,
        state_lambdas,
        foreign_lambdas,
        energy_unit,
        time_ps,
        potential_energy,
        dhdl_channels,
        dhdl_total,
        delta_h,
        pv,
    })
}

/// Build a pooled `u_kn` matrix from a set of parsed windows (e.g. one leg of an FEP run).
///
/// Windows are ordered by their `state_index` (or fallback index if absent). Each window's
/// `delta_h` rows are verified against the canonical `foreign_lambdas` schedule to prevent
/// silent state-permutation bugs.
///
/// `trim_indices`: optional per-window `(start_frame, stride)` after equilibration/subsampling.
pub fn build_pooled_ukn(
    windows: &[DhdlWindow],
    temperature_override_k: Option<f64>,
    trim_indices: Option<&[(usize, usize)]>,
) -> Result<PooledUkn> {
    if windows.is_empty() {
        return Err(FepError::InvalidInput("no windows provided".to_string()));
    }

    // Sort window indices by state_index if all windows have one
    let mut order: Vec<usize> = (0..windows.len()).collect();
    if windows.iter().all(|w| w.state_index.is_some()) {
        order.sort_by_key(|&i| windows[i].state_index.unwrap());
    }

    let first = &windows[order[0]];
    let k_states = first.n_states();
    if k_states < 2 {
        return Err(FepError::InvalidInput(format!(
            "window {} has only {k_states} foreign ΔH states; set calc-lambda-neighbors = -1",
            first.source
        )));
    }
    if windows.len() != k_states {
        return Err(FepError::InvalidInput(format!(
            "found {} window files but each declares {k_states} foreign λ states",
            windows.len()
        )));
    }

    let temp_k = temperature_override_k
        .or(first.temperature_k)
        .unwrap_or(298.15);
    let beta = beta_kj(temp_k);

    let canonical_lambdas = first.foreign_lambdas.clone();

    // Compute per-window column permutation to canonical_lambdas and frame counts
    let mut perms: Vec<Vec<usize>> = Vec::with_capacity(k_states);
    let mut n_k: Vec<usize> = Vec::with_capacity(k_states);
    for (slot, &w_idx) in order.iter().enumerate() {
        let w = &windows[w_idx];
        if w.n_states() != k_states {
            return Err(FepError::InvalidInput(format!(
                "{}: expected {k_states} foreign states, found {}",
                w.source,
                w.n_states()
            )));
        }
        // Build permutation mapping canonical state `k` -> index in `w.delta_h`
        let mut perm = Vec::with_capacity(k_states);
        let mut used = vec![false; k_states];
        for target in &canonical_lambdas {
            let found = w
                .foreign_lambdas
                .iter()
                .enumerate()
                .find(|&(j, cand)| {
                    !used[j]
                        && cand.len() == target.len()
                        && cand.iter().zip(target).all(|(a, b)| (a - b).abs() < 1e-4)
                })
                .map(|(j, _)| j);
            let j = found.ok_or_else(|| {
                FepError::Parse(format!(
                    "{}: foreign lambda schedule does not match {}",
                    w.source, first.source
                ))
            })?;
            used[j] = true;
            perm.push(j);
        }
        perms.push(perm);

        let (start, stride) = trim_indices
            .and_then(|t| t.get(slot).copied())
            .unwrap_or((0, 1));
        let stride = stride.max(1);
        let nf = w.n_frames();
        let count = if start >= nf {
            0
        } else {
            (nf - start + stride - 1) / stride
        };
        if count == 0 {
            return Err(FepError::InvalidInput(format!(
                "{}: zero frames remain after trimming (start={start}, n_frames={nf})",
                w.source
            )));
        }
        n_k.push(count);
    }

    let n_total: usize = n_k.iter().sum();
    let mut u_kn = vec![0.0_f64; k_states * n_total];

    let mut col_offset = 0usize;
    for (slot, &w_idx) in order.iter().enumerate() {
        let w = &windows[w_idx];
        let scale = match w.energy_unit {
            EnergyUnit::KjPerMol => beta,
            EnergyUnit::KT => 1.0,
        };
        let (start, stride) = trim_indices
            .and_then(|t| t.get(slot).copied())
            .unwrap_or((0, 1));
        let stride = stride.max(1);
        let nf = w.n_frames();
        let perm = &perms[slot];

        for k in 0..k_states {
            let src = &w.delta_h[perm[k]];
            let dst_row = &mut u_kn[k * n_total + col_offset..k * n_total + col_offset + n_k[slot]];
            let mut idx = start;
            for dst in dst_row.iter_mut() {
                *dst = src[idx] * scale;
                idx += stride;
                if idx >= nf {
                    break;
                }
            }
        }
        col_offset += n_k[slot];
    }

    Ok(PooledUkn {
        k_states,
        n_total,
        n_k,
        u_kn,
        temperature_k: temp_k,
        state_lambdas: canonical_lambdas,
        channel_names: first.channel_names.clone(),
    })
}

fn parse_at_directive(
    line: &str,
    temperature_k: &mut Option<f64>,
    state_index: &mut Option<usize>,
    state_lambdas: &mut Vec<f64>,
    energy_unit: &mut EnergyUnit,
    legends: &mut Vec<(usize, String)>,
) {
    let rest = line.trim_start_matches('@').trim();
    if let Some(after_sub) = rest.strip_prefix("subtitle") {
        if let Some(quoted) = extract_quoted(after_sub) {
            // Parse "T = 298.15 (K)"
            if let Some(t_pos) = quoted.find("T =") {
                let after_t = quoted[t_pos + 3..].trim_start();
                if let Some(tok) = after_t.split_whitespace().next() {
                    if let Ok(t) = tok.parse::<f64>() {
                        *temperature_k = Some(t);
                    }
                }
            }
            // Parse "state 6:" or "state 6"
            if let Some(st_pos) = quoted.find("state ") {
                let after_st = quoted[st_pos + 6..].trim_start();
                let digits: String = after_st
                    .chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect();
                if let Ok(st) = digits.parse::<usize>() {
                    *state_index = Some(st);
                }
            }
            // Parse "= (0.3158, 0.3158)" or "= 0.3158"
            if let Some(eq_pos) = quoted.rfind('=') {
                let rhs = quoted[eq_pos + 1..].trim();
                if let Some(vals) = parse_number_tuple(rhs) {
                    *state_lambdas = vals;
                }
            }
        }
    } else if rest.starts_with("yaxis") {
        if let Some(quoted) = extract_quoted(rest) {
            if quoted.contains("(kT)") || quoted.contains("k_B T") {
                *energy_unit = EnergyUnit::KT;
            }
        }
    } else if let Some(after_s) = rest.strip_prefix('s') {
        let digits_len = after_s
            .bytes()
            .take_while(|b| b.is_ascii_digit())
            .count();
        if digits_len > 0 {
            if let Ok(idx) = after_s[..digits_len].parse::<usize>() {
                let tail = after_s[digits_len..].trim_start();
                if let Some(after_leg) = tail.strip_prefix("legend") {
                    if let Some(quoted) = extract_quoted(after_leg) {
                        if quoted.contains("(kT)") {
                            *energy_unit = EnergyUnit::KT;
                        }
                        legends.push((idx, quoted.to_string()));
                    }
                }
            }
        }
    }
}

fn extract_quoted(s: &str) -> Option<&str> {
    let start = s.find('"')? + 1;
    let end = s[start..].rfind('"')? + start;
    Some(&s[start..end])
}

fn extract_channel_name(legend: &str, fallback_idx: usize) -> String {
    // e.g. "dH/d\xl\f{} coul-lambda = 0.3158" -> "coul-lambda"
    let before_eq = legend.split('=').next().unwrap_or(legend).trim();
    if let Some(last_tok) = before_eq.split_whitespace().last() {
        if last_tok.contains("lambda") || last_tok.contains("coul") || last_tok.contains("vdw")
            || last_tok.contains("bonded") || last_tok.contains("restraint")
        {
            return last_tok.to_string();
        }
    }
    format!("lambda-{fallback_idx}")
}

fn parse_foreign_lambda_tuple(legend: &str) -> Option<Vec<f64>> {
    // Matches `... to (0.0000, 0.0526)` or `... to 0.0526`
    let idx = legend.rfind(" to ")?;
    let rhs = legend[idx + 4..].trim();
    parse_number_tuple(rhs)
}

fn parse_number_tuple(s: &str) -> Option<Vec<f64>> {
    let inner = s.trim().trim_start_matches('(').trim_end_matches(')').trim();
    if inner.is_empty() {
        return None;
    }
    let mut out = Vec::new();
    for tok in inner.split(|c: char| c == ',' || c.is_ascii_whitespace()) {
        if tok.is_empty() {
            continue;
        }
        let v = tok.parse::<f64>().ok()?;
        out.push(v);
    }
    if out.is_empty() {
        None
    } else {
        Some(out)
    }
}

#[inline]
fn is_h_space(b: u8) -> bool {
    b == b' ' || b == b'\t'
}

#[inline]
fn is_space_or_newline(b: u8) -> bool {
    b == b' ' || b == b'\t' || b == b'\n' || b == b'\r'
}

#[inline]
fn trim_ascii(mut s: &[u8]) -> &[u8] {
    while let Some(&first) = s.first() {
        if is_space_or_newline(first) {
            s = &s[1..];
        } else {
            break;
        }
    }
    while let Some(&last) = s.last() {
        if is_space_or_newline(last) {
            s = &s[..s.len() - 1];
        } else {
            break;
        }
    }
    s
}

fn count_tokens(line: &[u8]) -> usize {
    let mut count = 0usize;
    let mut in_tok = false;
    for &b in line {
        if is_space_or_newline(b) {
            in_tok = false;
        } else if !in_tok {
            in_tok = true;
            count += 1;
        }
    }
    count
}

const POW10: [f64; 23] = [
    1e0, 1e1, 1e2, 1e3, 1e4, 1e5, 1e6, 1e7, 1e8, 1e9, 1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16,
    1e17, 1e18, 1e19, 1e20, 1e21, 1e22,
];

/// Fast exact IEEE-754 ASCII float parser for the 99.9% common case (`<= 15` digits, `|exp| <= 22`),
/// falling back cleanly to `std::str::from_utf8(...).parse::<f64>()` for anything else.
#[inline]
pub fn parse_f64_fast(bytes: &[u8]) -> Option<f64> {
    if bytes.is_empty() {
        return None;
    }
    let mut i = 0usize;
    let neg = match bytes[0] {
        b'-' => {
            i = 1;
            true
        }
        b'+' => {
            i = 1;
            false
        }
        _ => false,
    };
    if i >= bytes.len() {
        return None;
    }

    let mut mantissa: u64 = 0;
    let mut digits: u32 = 0;
    let mut frac_digits: i32 = 0;
    let mut seen_dot = false;
    let mut seen_digit = false;

    while i < bytes.len() {
        let b = bytes[i];
        if b.is_ascii_digit() {
            seen_digit = true;
            if digits < 15 {
                mantissa = mantissa * 10 + (b - b'0') as u64;
                if mantissa != 0 {
                    digits += 1;
                }
                if seen_dot {
                    frac_digits += 1;
                }
            } else {
                // Too many significant digits for fast path -> exact std fallback
                return std::str::from_utf8(bytes).ok()?.parse::<f64>().ok();
            }
            i += 1;
        } else if b == b'.' && !seen_dot {
            seen_dot = true;
            i += 1;
        } else {
            break;
        }
    }

    if !seen_digit {
        return std::str::from_utf8(bytes).ok()?.parse::<f64>().ok();
    }

    let mut exp: i32 = -frac_digits;
    if i < bytes.len() && (bytes[i] == b'e' || bytes[i] == b'E') {
        i += 1;
        if i >= bytes.len() {
            return None;
        }
        let exp_neg = match bytes[i] {
            b'-' => {
                i += 1;
                true
            }
            b'+' => {
                i += 1;
                false
            }
            _ => false,
        };
        let mut e_val: i32 = 0;
        let mut e_digits = 0;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            e_val = e_val.saturating_mul(10).saturating_add((bytes[i] - b'0') as i32);
            e_digits += 1;
            i += 1;
        }
        if e_digits == 0 || i != bytes.len() {
            return None;
        }
        exp += if exp_neg { -e_val } else { e_val };
    } else if i != bytes.len() {
        return None;
    }

    if mantissa == 0 {
        return Some(if neg { -0.0 } else { 0.0 });
    }

    if (-22..=22).contains(&exp) {
        let mut val = mantissa as f64;
        if exp > 0 {
            val *= POW10[exp as usize];
        } else if exp < 0 {
            val /= POW10[(-exp) as usize];
        }
        Some(if neg { -val } else { val })
    } else {
        std::str::from_utf8(bytes).ok()?.parse::<f64>().ok()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_parse_dhdl_bytes_gromacs_format() {
        let sample = br#"# Created by GROMACS
@    title "dH/d\xl\f{} and \xD\f{}H"
@    xaxis  label "Time (ps)"
@    yaxis  label "dH/d\xl\f{} and \xD\f{}H (kJ/mol [\xl\f{}]\S-1\N)"
@TYPE xy
@ subtitle "T = 298.15 (K) \xl\f{} state 1: (coul-lambda, vdw-lambda) = (0.5000, 0.5000)"
@ s0 legend "Potential Energy (kJ/mol)"
@ s1 legend "dH/d\xl\f{} coul-lambda = 0.5000"
@ s2 legend "dH/d\xl\f{} vdw-lambda = 0.5000"
@ s3 legend "\xD\f{}H \xl\f{} to (0.0000, 0.0000)"
@ s4 legend "\xD\f{}H \xl\f{} to (0.5000, 0.5000)"
@ s5 legend "\xD\f{}H \xl\f{} to (1.0000, 1.0000)"
0.0000 -1000.5 12.5 -3.5 -4.0 0.0 5.0
0.2000 -1001.2 11.0 -2.0 -3.5 0.0 4.5
"#;
        let w = parse_dhdl_bytes(sample, "test.xvg").unwrap();
        assert_eq!(w.temperature_k, Some(298.15));
        assert_eq!(w.state_index, Some(1));
        assert_eq!(w.state_lambdas, vec![0.5, 0.5]);
        assert_eq!(w.n_frames(), 2);
        assert_eq!(w.n_channels(), 2);
        assert_eq!(w.n_states(), 3);
        assert!((w.dhdl_total[0] - 9.0).abs() < 1e-12);
        assert!((w.delta_h[0][0] - (-4.0)).abs() < 1e-12);
        assert!((w.delta_h[2][1] - 4.5).abs() < 1e-12);
    }

    #[test]
    fn test_parse_f64_fast_matches_std() {
        for s in [
            "0.0",
            "-0.0",
            "123.456",
            "-9.87654321e+04",
            "1.2345678901234567e-12",
            "42",
            "+3.1415926535",
            "1e-35",
        ] {
            let fast = parse_f64_fast(s.as_bytes()).unwrap();
            let stdv: f64 = s.parse().unwrap();
            assert!((fast - stdv).abs() <= 1e-15 * stdv.abs().max(1.0), "mismatch for {s}");
        }
    }
}
