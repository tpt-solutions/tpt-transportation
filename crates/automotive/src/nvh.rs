// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Noise, vibration, and harshness (NVH) analysis.

use serde::{Deserialize, Serialize};

/// Sound-power spectrum: one bin per one-third-octave band.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct SoundPowerSpectrum {
    /// Centre frequencies of the one-third-octave bands (Hz).
    pub centre_frequencies_hz: Vec<f64>,
    /// Sound-power level in each band (dB re 1e-12 W).
    pub sound_power_db: Vec<f64>,
}

impl SoundPowerSpectrum {
    pub fn new(centre_frequencies_hz: Vec<f64>, sound_power_db: Vec<f64>) -> Self {
        Self {
            centre_frequencies_hz,
            sound_power_db,
        }
    }
}

/// Breakdown of cabin noise into structure-borne and airborne paths.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NoisePathBreakdown {
    /// Overall cabin SPL, A-weighted (dB(A)).
    pub total_spl_a_weighted: f64,
    /// Contribution from structure-borne path (dB(A)).
    pub structure_borne_spl: f64,
    /// Contribution from airborne path (dB(A)).
    pub airborne_spl: f64,
    /// Dominant 1/3-octave centre frequency (Hz).
    pub dominant_band_hz: f64,
}

/// NVH analyzer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct NvhAnalyzer {
    /// Cabin absorption / transmission attenuation (dB) applied to airborne sources.
    pub airborne_attenuation_db: f64,
    /// Structure-borne insertion loss (dB) — energy transmitted to cabin.
    pub structure_borne_attenuation_db: f64,
}

impl Default for NvhAnalyzer {
    fn default() -> Self {
        Self {
            airborne_attenuation_db: 25.0,
            structure_borne_attenuation_db: 30.0,
        }
    }
}

impl NvhAnalyzer {
    pub fn new(airborne_attenuation_db: f64, structure_borne_attenuation_db: f64) -> Self {
        Self {
            airborne_attenuation_db,
            structure_borne_attenuation_db,
        }
    }

    /// Cabin overall SPL from an airborne sound-power spectrum.
    ///
    /// Combines the supplied spectrum across all 1/3-octave bands using
    /// incoherent power summation, applies the A-weighting to each band,
    /// subtracts the configured airborne attenuation, and returns the
    /// resulting dB(A) overall.
    pub fn cabin_noise(
        &self,
        airborne_spectrum: &SoundPowerSpectrum,
        structure_borne_spectrum: Option<&SoundPowerSpectrum>,
    ) -> NoisePathBreakdown {
        assert_eq!(
            airborne_spectrum.centre_frequencies_hz.len(),
            airborne_spectrum.sound_power_db.len(),
            "airborne spectrum vectors must have equal length"
        );

        let a_weighted_air: f64 = incoherent_power_sum(
            &airborne_spectrum.centre_frequencies_hz,
            &airborne_spectrum.sound_power_db,
        );
        let cabin_air = a_weighted_air - self.airborne_attenuation_db;

        let cabin_structure = if let Some(sb) = structure_borne_spectrum {
            let a_weighted_sb = incoherent_power_sum(&sb.centre_frequencies_hz, &sb.sound_power_db);
            a_weighted_sb - self.structure_borne_attenuation_db
        } else {
            f64::NEG_INFINITY
        };

        let total = incoherent_sum_dbs(cabin_air, cabin_structure);

        // Find dominant 1/3-octave band (highest A-weighted band).
        let mut max_db = f64::NEG_INFINITY;
        let mut dom_hz = 0.0;
        for (i, &lvl) in airborne_spectrum.sound_power_db.iter().enumerate() {
            let f = airborne_spectrum.centre_frequencies_hz[i];
            let aw = lvl + a_weight_db(f);
            if aw > max_db {
                max_db = aw;
                dom_hz = f;
            }
        }

        NoisePathBreakdown {
            total_spl_a_weighted: total,
            structure_borne_spl: cabin_structure,
            airborne_spl: cabin_air,
            dominant_band_hz: dom_hz,
        }
    }
}

fn incoherent_power_sum(freqs_hz: &[f64], levels_db: &[f64]) -> f64 {
    let mut total_power = 0.0_f64;
    for (i, lvl) in levels_db.iter().enumerate() {
        let a_w = a_weight_db(freqs_hz[i]);
        let p = 10f64.powf((lvl + a_w) / 10.0);
        total_power += p;
    }
    if total_power > 0.0 {
        10.0 * total_power.log10()
    } else {
        f64::NEG_INFINITY
    }
}

fn incoherent_sum_dbs(a: f64, b: f64) -> f64 {
    if a == f64::NEG_INFINITY {
        return b;
    }
    if b == f64::NEG_INFINITY {
        return a;
    }
    let p = 10f64.powf(a / 10.0) + 10f64.powf(b / 10.0);
    10.0 * p.log10()
}

/// IEC 61672-1 A-weighting in dB at frequency `f` (Hz).
///
/// Reference: IEC 61672-1 / ANSI S1.4. Returns 0 dB near 1 kHz,
/// attenuated at low and high frequencies.
pub fn a_weight_db(f_hz: f64) -> f64 {
    let f2 = f_hz * f_hz;
    let num = 12194.0_f64.powi(2) * f2 * f2;
    let den = (f2 + 20.6_f64.powi(2))
        * ((f2 + 107.7_f64.powi(2)) * (f2 + 737.9_f64.powi(2))).sqrt()
        * (f2 + 12194.0_f64.powi(2));
    let ra = num / den;
    20.0 * ra.log10() + 2.0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_weighting_zero_at_1khz() {
        let w = a_weight_db(1000.0);
        assert!(w.abs() < 0.5, "got {w}");
    }

    #[test]
    fn a_weighting_attenuates_low_frequencies() {
        let w_low = a_weight_db(100.0);
        let w_mid = a_weight_db(1000.0);
        assert!(w_low < w_mid);
    }

    #[test]
    fn cabin_noise_summarises_bands() {
        let freqs = vec![100.0, 200.0, 500.0, 1000.0, 2000.0, 4000.0];
        let levels = vec![80.0, 82.0, 85.0, 87.0, 84.0, 80.0];
        let spec = SoundPowerSpectrum::new(freqs, levels);
        let analyzer = NvhAnalyzer::default();
        let r = analyzer.cabin_noise(&spec, None);
        assert!(r.total_spl_a_weighted.is_finite());
        assert!(r.dominant_band_hz > 0.0);
        // After airborne attenuation, the cabin SPL should be below
        // the unweighted source band level.
        assert!(r.airborne_spl < 90.0);
    }

    #[test]
    fn cabin_noise_with_structure_borne_path() {
        let freqs = vec![125.0, 250.0, 500.0, 1000.0, 2000.0];
        let air_levels = vec![75.0, 78.0, 80.0, 82.0, 78.0];
        let sb_levels = vec![70.0, 73.0, 75.0, 78.0, 73.0];
        let air = SoundPowerSpectrum::new(freqs.clone(), air_levels);
        let sb = SoundPowerSpectrum::new(freqs, sb_levels);
        let analyzer = NvhAnalyzer::default();
        let r = analyzer.cabin_noise(&air, Some(&sb));
        assert!(r.structure_borne_spl.is_finite());
        assert!(r.airborne_spl.is_finite());
        assert!(r.total_spl_a_weighted > r.airborne_spl);
    }
}
