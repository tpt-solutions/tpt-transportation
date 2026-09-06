// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Fatigue analysis utilities.
//!
//! Provides:
//! * Miner's-rule damage accumulation with optional mean-stress
//!   correction (Goodman / Gerber / Soderberg).
//! * Paris-law crack growth integration.

use serde::{Deserialize, Serialize};

/// Fatigue analysis method.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FatigueMethod {
    /// Stress-life (S-N / Basquin's law).
    StressLife,
    /// Strain-life (Coffin-Manson).
    StrainLife,
    /// Linear-elastic fracture-mechanics crack growth.
    CrackGrowth,
}

/// Loading regime.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum FatigueLoading {
    /// Single-amplitude loading.
    ConstantAmplitude,
    /// Variable-amplitude block loading.
    VariableAmplitude,
    /// Stochastic / PSD-driven loading.
    Random,
}

/// Mean-stress correction model.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum MeanStressCorrection {
    /// No correction.
    None,
    /// Goodman: `σ_a / (σ_u - σ_m)`.
    Goodman,
    /// Gerber (parabolic): `σ_a / (σ_u - σ_m)^2`.
    Gerber,
    /// Soderberg: `σ_a / (σ_y - σ_m)`.
    Soderberg,
}

/// Output of a crack-growth analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrackGrowthResult {
    /// Crack length history.
    pub crack_lengths: Vec<f64>,
    /// Number of cycles at each step.
    pub cycles: Vec<f64>,
    /// Final crack length.
    pub a_final: f64,
    /// Cycles to failure (`a >= a_critical`).
    pub cycles_to_failure: Option<f64>,
}

/// Fatigue analyser.
#[derive(Debug, Clone, Copy)]
pub struct FatigueAnalyzer {
    /// Ultimate tensile strength (used by mean-stress corrections).
    pub sigma_u: f64,
    /// Yield strength (used by Soderberg).
    pub sigma_y: f64,
    /// Mean-stress correction model.
    pub mean_correction: MeanStressCorrection,
    /// Fatigue method.
    pub method: FatigueMethod,
}

impl Default for FatigueAnalyzer {
    fn default() -> Self {
        Self {
            sigma_u: 1.0,
            sigma_y: 1.0,
            mean_correction: MeanStressCorrection::None,
            method: FatigueMethod::StressLife,
        }
    }
}

impl FatigueAnalyzer {
    /// Construct an analyser with the given parameters.
    pub fn new(sigma_u: f64, sigma_y: f64, mean_correction: MeanStressCorrection) -> Self {
        Self {
            sigma_u,
            sigma_y,
            mean_correction,
            method: FatigueMethod::StressLife,
        }
    }

    /// Apply the configured mean-stress correction to an alternating
    /// stress amplitude, returning the equivalent fully-reversed
    /// amplitude.
    pub fn corrected_amplitude(&self, sigma_a: f64, sigma_m: f64) -> f64 {
        if sigma_a.abs() < 1.0e-30 {
            return 0.0;
        }
        let sa = sigma_a.abs();
        match self.mean_correction {
            MeanStressCorrection::None => sa,
            MeanStressCorrection::Goodman => {
                let denom = 1.0 - sigma_m / self.sigma_u;
                if denom <= 0.0 {
                    f64::INFINITY
                } else {
                    sa / denom
                }
            }
            MeanStressCorrection::Gerber => {
                let denom = 1.0 - (sigma_m / self.sigma_u).powi(2);
                if denom <= 0.0 {
                    f64::INFINITY
                } else {
                    sa / denom
                }
            }
            MeanStressCorrection::Soderberg => {
                let denom = 1.0 - sigma_m / self.sigma_y;
                if denom <= 0.0 {
                    f64::INFINITY
                } else {
                    sa / denom
                }
            }
        }
    }

    /// Miner's-rule damage accumulation across a variable-amplitude load
    /// spectrum.
    ///
    /// * `s_n_cycles` — pairs of `(sigma_a, n_cycles)`.
    /// * `s_n_curve` — closure mapping a (corrected) alternating stress
    ///   to the cycles-to-failure. Negative or infinite returns are
    ///   treated as non-damaging.
    pub fn miner_damage<F>(&self, spectrum: &[(f64, f64, f64)], cycles_to_fail: F) -> f64
    where
        F: Fn(f64) -> f64,
    {
        let mut damage = 0.0;
        for &(sigma_a, sigma_m, n) in spectrum {
            let sa = self.corrected_amplitude(sigma_a, sigma_m);
            let n_f = cycles_to_fail(sa);
            if !n_f.is_finite() || n_f <= 0.0 {
                continue;
            }
            damage += n / n_f;
        }
        damage
    }

    /// Integrate the Paris law `da/dN = C (ΔK)^m`.
    ///
    /// * `c`, `m` — Paris-law coefficients.
    /// * `delta_k` — stress-intensity-factor range (constant).
    /// * `a_initial` — initial crack length.
    /// * `a_critical` — final crack length.
    /// * `n_steps` — number of integration sub-steps.
    ///
    /// Uses forward Euler; fine for verification work but not for
    /// production-grade analysis.
    pub fn paris_growth(
        &self,
        c: f64,
        m: f64,
        delta_k: f64,
        a_initial: f64,
        a_critical: f64,
        n_steps: usize,
    ) -> CrackGrowthResult {
        let mut a = a_initial;
        let dk_m = delta_k.powf(m);
        let da_dn = c * dk_m;
        let total_dn = if da_dn > 0.0 {
            (a_critical - a_initial) / da_dn
        } else {
            0.0
        };
        let dn = if n_steps > 0 {
            total_dn / n_steps as f64
        } else {
            0.0
        };
        let mut crack_lengths = Vec::with_capacity(n_steps + 1);
        let mut cycles = Vec::with_capacity(n_steps + 1);
        crack_lengths.push(a);
        cycles.push(0.0);
        for k in 1..=n_steps {
            a += da_dn * dn;
            crack_lengths.push(a);
            cycles.push(dn * k as f64);
        }
        CrackGrowthResult {
            crack_lengths,
            cycles,
            a_final: a,
            cycles_to_failure: if da_dn > 0.0 { Some(total_dn) } else { None },
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn goodman_correction_increases_damage() {
        let analyzer = FatigueAnalyzer::new(500.0, 350.0, MeanStressCorrection::Goodman);
        let sa = analyzer.corrected_amplitude(100.0, 200.0);
        assert!(
            sa > 100.0,
            "Goodman should increase effective amplitude under tension mean"
        );
    }

    #[test]
    fn soderberg_caps_above_yield() {
        let analyzer = FatigueAnalyzer::new(500.0, 350.0, MeanStressCorrection::Soderberg);
        // Soderberg blows up when mean stress reaches yield.
        let huge = analyzer.corrected_amplitude(50.0, 349.999);
        assert!(huge.is_finite());
        let inf = analyzer.corrected_amplitude(50.0, 350.0);
        assert!(!inf.is_finite());
    }

    #[test]
    fn miner_rule_sums_unit_damage() {
        let analyzer = FatigueAnalyzer::default();
        let spectrum = vec![(100.0, 0.0, 500.0), (100.0, 0.0, 500.0)];
        let damage = analyzer.miner_damage(&spectrum, |_| 1000.0);
        assert!((damage - 1.0).abs() < 1.0e-12);
    }

    #[test]
    fn paris_growth_advances_crack() {
        let analyzer = FatigueAnalyzer::default();
        let res = analyzer.paris_growth(1.0e-11, 3.0, 20.0, 1.0e-3, 3.0e-3, 10);
        assert!(res.a_final > 1.0e-3);
        assert!(res.cycles_to_failure.is_some());
    }
}
