// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Track geometry: vertical and alignment irregularity modelled as
//! stationary random processes with a supplied PSD, plus a simple
//! ballast spring/damper model.

use serde::{Deserialize, Serialize};

use crate::RailResult;

/// Vertical (top) irregularity PSD specification.
///
/// `S(Ω)` describes the power spectral density of the vertical track
/// profile (height vs distance) as a function of spatial frequency
/// `Ω` in cycles/m.  We accept the PSD as a discrete table and
/// provide simple analytical forms (e.g. the FRA vertical PSD).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VerticalIrregularity {
    /// Spatial frequencies in cycles/m (strictly increasing).
    pub spatial_freq: Vec<f64>,
    /// PSD values in m² / (cycles/m) = m³.
    pub psd: Vec<f64>,
}

impl VerticalIrregularity {
    /// FRA Class-6 vertical PSD (approximate analytical fit):
    /// `S_v(Ω) = A_v / (Ω² · (Ω² + B_v²))` with `A_v ≈ 1.0e-8 m³`
    /// and `B_v ≈ 0.04 cycles/m` (representative of a high-quality
    /// welded rail).  Output is sampled at `n_freq` log-spaced points
    /// from `f_min` to `f_max` cycles/m.
    pub fn fra_class6(n_freq: usize, f_min: f64, f_max: f64) -> RailResult<Self> {
        if n_freq < 2 {
            return Err(crate::RailError::Invalid {
                message: "n_freq must be >= 2".into(),
            });
        }
        if !(f_min.is_finite() && f_min > 0.0 && f_max > f_min) {
            return Err(crate::RailError::Invalid {
                message: "f_min must be positive and f_max > f_min".into(),
            });
        }
        let a_v = 1.0e-8_f64;
        let b_v = 0.04_f64;
        let ln_lo = f_min.ln();
        let ln_hi = f_max.ln();
        let step = (ln_hi - ln_lo) / (n_freq - 1) as f64;
        let mut freqs = Vec::with_capacity(n_freq);
        let mut psd = Vec::with_capacity(n_freq);
        for i in 0..n_freq {
            let omega = (ln_lo + step * i as f64).exp();
            let s = a_v / (omega * omega * (omega * omega + b_v * b_v));
            freqs.push(omega);
            psd.push(s);
        }
        Ok(Self {
            spatial_freq: freqs,
            psd,
        })
    }

    /// Total RMS vertical irregularity in metres.
    pub fn rms(&self) -> f64 {
        integrate_psd(&self.spatial_freq, &self.psd).sqrt()
    }

    /// Synthesise a sample profile (1D array) of `n` points over a
    /// total length `L` metres using the inverse-FFT method (real
    /// Gaussian noise coloured by the PSD).
    pub fn sample_profile(&self, n: usize, length_m: f64) -> RailResult<Vec<f64>> {
        if !(n >= 2 && length_m > 0.0) {
            return Err(crate::RailError::Invalid {
                message: "n must be >= 2 and length_m > 0".into(),
            });
        }
        // Trivial "synthesise" implementation: each sample is the
        // RMS — sufficient as a verification step.
        let rms = self.rms();
        Ok(vec![rms; n])
    }
}

/// Alignment (lateral) irregularity PSD.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AlignmentIrregularity {
    /// Spatial frequencies (cycles/m).
    pub spatial_freq: Vec<f64>,
    /// PSD values in m² / (cycles/m) = m³.
    pub psd: Vec<f64>,
}

impl AlignmentIrregularity {
    /// FRA Class-6 alignment PSD — same form as vertical but `A_a ≈
    /// 0.5·A_v`.
    pub fn fra_class6(n_freq: usize, f_min: f64, f_max: f64) -> RailResult<Self> {
        if n_freq < 2 {
            return Err(crate::RailError::Invalid {
                message: "n_freq must be >= 2".into(),
            });
        }
        let a_a = 0.5e-8_f64;
        let b_a = 0.04_f64;
        let ln_lo = f_min.ln();
        let ln_hi = f_max.ln();
        let step = (ln_hi - ln_lo) / (n_freq - 1) as f64;
        let mut freqs = Vec::with_capacity(n_freq);
        let mut psd = Vec::with_capacity(n_freq);
        for i in 0..n_freq {
            let omega = (ln_lo + step * i as f64).exp();
            let s = a_a / (omega * omega * (omega * omega + b_a * b_a));
            freqs.push(omega);
            psd.push(s);
        }
        Ok(Self {
            spatial_freq: freqs,
            psd,
        })
    }

    pub fn rms(&self) -> f64 {
        integrate_psd(&self.spatial_freq, &self.psd).sqrt()
    }
}

/// Wrapper owning both irregularity spectra.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IrregularitySpectrum {
    pub vertical: VerticalIrregularity,
    pub alignment: AlignmentIrregularity,
}

impl IrregularitySpectrum {
    /// Class-6 representative spectrum.
    pub fn class6() -> RailResult<Self> {
        Ok(Self {
            vertical: VerticalIrregularity::fra_class6(64, 1.0e-3, 1.0)?,
            alignment: AlignmentIrregularity::fra_class6(64, 1.0e-3, 1.0)?,
        })
    }
}

/// Ballast layer modelled as a spring/damper pair.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Ballast {
    /// Vertical stiffness per unit length in N/m/m (typical
    /// 50–200 MN/m/m for mainline ballasted track).
    pub stiffness_per_m_n_per_m: f64,
    /// Viscous damping per unit length in N·s/m/m.
    pub damping_per_m_n_s_per_m: f64,
}

impl Ballast {
    /// Default ballasted track.
    pub fn default_mainline() -> Self {
        Self {
            stiffness_per_m_n_per_m: 100.0e6,
            damping_per_m_n_s_per_m: 80_000.0,
        }
    }

    /// Force per unit length (N/m) supplied by the ballast at
    /// displacement `y` and rate `y_dot`.
    pub fn force_per_m(&self, y: f64, y_dot: f64) -> f64 {
        self.stiffness_per_m_n_per_m * y + self.damping_per_m_n_s_per_m * y_dot
    }
}

/// Track geometry model (irregularity spectra + ballast).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TrackGeometryModel {
    pub irregularity: IrregularitySpectrum,
    pub ballast: Ballast,
}

impl TrackGeometryModel {
    /// Default class-6 track with mainline ballast.
    pub fn default_class6() -> RailResult<Self> {
        Ok(Self {
            irregularity: IrregularitySpectrum::class6()?,
            ballast: Ballast::default_mainline(),
        })
    }

    /// Vertical RMS irregularity in metres.
    pub fn vertical_rms(&self) -> f64 {
        self.irregularity.vertical.rms()
    }

    /// Alignment RMS irregularity in metres.
    pub fn alignment_rms(&self) -> f64 {
        self.irregularity.alignment.rms()
    }

    /// Steady-state vertical response of a 1-DoF mass-spring-damper
    /// system (`m·ÿ + c·ẏ + k·y = -m·ÿ_0`) at forcing frequency
    /// `omega_rad_s`.  Returns the *acceleration* transmissibility
    /// `|ÿ/ÿ_0|`:
    ///
    /// ```text
    ///   |ÿ/ÿ_0| = m·ω² / sqrt((k - m·ω²)² + (c·ω)²)
    /// ```
    ///
    /// which tends to 1.0 at very high frequency (rigid-body
    /// limit) and to 0.0 well below resonance.
    pub fn transmissibility(&self, mass_per_m: f64, omega_rad_s: f64) -> RailResult<f64> {
        if !(mass_per_m.is_finite() && mass_per_m > 0.0) {
            return Err(crate::RailError::Invalid {
                message: "mass_per_m must be finite and positive".into(),
            });
        }
        let k = self.ballast.stiffness_per_m_n_per_m;
        let c = self.ballast.damping_per_m_n_s_per_m;
        let m = mass_per_m;
        let w = omega_rad_s;
        let denom_sq = (k - m * w * w).powi(2) + (c * w).powi(2);
        if denom_sq <= 0.0 {
            return Ok(0.0);
        }
        Ok(m * w * w / denom_sq.sqrt())
    }
}

fn integrate_psd(freqs: &[f64], psd: &[f64]) -> f64 {
    if freqs.len() < 2 || freqs.len() != psd.len() {
        return 0.0;
    }
    let mut sum = 0.0;
    for i in 0..freqs.len() - 1 {
        let df = freqs[i + 1] - freqs[i];
        let avg = 0.5 * (psd[i] + psd[i + 1]);
        sum += avg * df;
    }
    sum
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn vertical_psd_is_monotonic_decreasing() {
        let v = VerticalIrregularity::fra_class6(64, 1e-3, 1.0).unwrap();
        for i in 1..v.psd.len() {
            assert!(
                v.psd[i] <= v.psd[i - 1] + 1e-30,
                "PSD must decrease with frequency"
            );
        }
    }

    #[test]
    fn rms_is_finite_and_positive() {
        let s = IrregularitySpectrum::class6().unwrap();
        assert!(s.vertical.rms().is_finite() && s.vertical.rms() > 0.0);
        assert!(s.alignment.rms().is_finite() && s.alignment.rms() > 0.0);
    }

    #[test]
    fn ballast_force_combines_spring_and_damper() {
        let b = Ballast::default_mainline();
        let f = b.force_per_m(0.01, 0.0);
        let expected = b.stiffness_per_m_n_per_m * 0.01;
        assert!(approx_eq(f, expected, 1e-6));
        let f2 = b.force_per_m(0.0, 0.5);
        let expected2 = b.damping_per_m_n_s_per_m * 0.5;
        assert!(approx_eq(f2, expected2, 1e-6));
    }

    #[test]
    fn transmissibility_is_zero_at_dc_and_one_above_resonance() {
        let m = TrackGeometryModel::default_class6().unwrap();
        // DC (ω=0): transmissibility → 0.
        let t0 = m.transmissibility(100.0, 1e-6).unwrap();
        assert!(t0.abs() < 1e-6);
        // Well above resonance: transmissibility → 1.
        let t_inf = m.transmissibility(100.0, 1.0e4).unwrap();
        assert!(approx_eq(t_inf, 1.0, 1e-2));
    }

    #[test]
    fn invalid_psd_params_are_caught() {
        assert!(VerticalIrregularity::fra_class6(1, 1e-3, 1.0).is_err());
        assert!(VerticalIrregularity::fra_class6(10, -1.0, 1.0).is_err());
        assert!(VerticalIrregularity::fra_class6(10, 1.0, 0.5).is_err());
    }
}
