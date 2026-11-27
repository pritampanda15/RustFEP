//! Physical constants and unit conversions matching CODATA 2018 / GROMACS / PANDAFEP.

/// Gas constant R = k_B * N_A in kcal / (mol * K).
/// Matches PANDAFEP `fepplus.units.KB` and `stage0_pymbar_xcheck.py` (0.0019872043).
pub const KB_KCAL_PER_MOL_K: f64 = 0.00198720425864083;

/// Exact thermochemical calorie conversion: 1 kcal = 4.184 kJ.
pub const KJ_PER_KCAL: f64 = 4.184;

/// Gas constant R = k_B * N_A in kJ / (mol * K).
pub const KB_KJ_PER_MOL_K: f64 = KB_KCAL_PER_MOL_K * KJ_PER_KCAL; // 0.00831446261815324

/// Standard concentration 1 M in molecules / nm^3: 1 / V0 = 1 / 1.66053906660 nm^3.
/// V0 = 10^24 / N_A = 1.66053906660 nm^3 (1660.539 A^3).
pub const STANDARD_VOLUME_NM3: f64 = 1.660_539_066_60;

/// Thermal energy k_B * T in kcal/mol.
#[inline]
pub fn kt_kcal(temperature_k: f64) -> f64 {
    KB_KCAL_PER_MOL_K * temperature_k
}

/// Thermal energy k_B * T in kJ/mol.
#[inline]
pub fn kt_kj(temperature_k: f64) -> f64 {
    KB_KJ_PER_MOL_K * temperature_k
}

/// Inverse thermal energy beta = 1 / (k_B * T) in mol/kcal.
#[inline]
pub fn beta_kcal(temperature_k: f64) -> f64 {
    1.0 / kt_kcal(temperature_k)
}

/// Inverse thermal energy beta = 1 / (k_B * T) in mol/kJ.
#[inline]
pub fn beta_kj(temperature_k: f64) -> f64 {
    1.0 / kt_kj(temperature_k)
}

/// Convert kJ/mol to kcal/mol.
#[inline]
pub fn kj_to_kcal(kj: f64) -> f64 {
    kj / KJ_PER_KCAL
}

/// Convert kcal/mol to kJ/mol.
#[inline]
pub fn kcal_to_kj(kcal: f64) -> f64 {
    kcal * KJ_PER_KCAL
}
