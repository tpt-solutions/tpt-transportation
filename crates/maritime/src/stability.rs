// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Intact and damage stability, plus trim and heel.

use serde::{Deserialize, Serialize};

use crate::MaritimeError;
use crate::MaritimeResult;

/// Loading condition: displacement, KG, and metacentric GM.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LoadingCondition {
    /// Displacement (mass) \[tonnes\].
    pub displacement: f64,
    /// Vertical centre of gravity above keel \[m\].
    pub kg: f64,
    /// Metacentric height (GM) \[m\].
    pub gm: f64,
}

impl LoadingCondition {
    fn validate(&self) -> MaritimeResult<()> {
        if self.displacement <= 0.0 || self.displacement.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "LoadingCondition.displacement must be > 0".into(),
            });
        }
        if !self.kg.is_finite() || !self.gm.is_finite() {
            return Err(MaritimeError::NonFinite {
                context: "LoadingCondition",
            });
        }
        Ok(())
    }
}

/// One sample of the GZ (righting-arm) curve at a given heel angle.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct GzCurvePoint {
    /// Heel angle \[rad\].
    pub heel_rad: f64,
    /// Righting lever GZ \[m\].
    pub gz_m: f64,
}

/// Result of an intact-stability GZ analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct IntactStabilityResult {
    /// Sampled GZ curve, heel = 0…`max_heel_rad`.
    pub curve: Vec<GzCurvePoint>,
    /// Angle of maximum GZ \[rad\].
    pub max_gz_angle_rad: f64,
    /// Maximum GZ value \[m\].
    pub max_gz_m: f64,
    /// Range of positive GZ (vanishing stability) \[rad\].
    pub range_positive_rad: f64,
    /// Initial GM used (re-derived from the input).
    pub gm: f64,
    /// True if the IMO weather criterion (GM > 0.15 m) is satisfied.
    pub imo_weather_ok: bool,
}

/// Damage-stability result: residual GM after a flooded compartment.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DamageStabilityResult {
    /// Residual GM after flooding \[m\].
    pub residual_gm: f64,
    /// Loss of GM due to the flooded compartment \[m\].
    pub gm_loss: f64,
    /// Permeability of the flooded compartment (0–1).
    pub permeability: f64,
    /// Original (intact) GM \[m\].
    pub original_gm: f64,
}

/// Trim and heel result: longitudinal centre of flotation (LCF) and
/// moment to change trim by 1 cm (MCT).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TrimHeelResult {
    /// Longitudinal centre of flotation (x position forward of midship,
    /// positive forward) \[m\].
    pub lcf_m: f64,
    /// Moment to change trim by 1 cm \[tonnes·m / cm\].
    pub mct_ton_m_per_cm: f64,
    /// Resulting equilibrium trim \[m\] (positive by stern).
    pub trim_m: f64,
    /// Resulting equilibrium heel \[rad\].
    pub heel_rad: f64,
}

/// Ship-stability entry point.
#[derive(Debug, Clone, Default)]
pub struct ShipStability;

impl ShipStability {
    /// Build a new (stateless) analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Intact GZ curve from a static KN cross-curve and the given
    /// loading condition.
    ///
    /// `kn_cross_curve` is sampled at the heel angles in `heels_rad`
    /// (same length, in radians). The GZ curve is then
    /// `GZ(phi) = (KN(phi) - KG * sin(phi))`.
    pub fn intact_gz(
        &self,
        loading: &LoadingCondition,
        heels_rad: &[f64],
        kn_cross_curve: &[f64],
    ) -> MaritimeResult<IntactStabilityResult> {
        intact_gz_curve(loading, heels_rad, kn_cross_curve)
    }

    /// Residual GM after a compartment with the given loss of BM
    /// (ΔBM) floods with the given permeability.
    pub fn damage_gm(
        &self,
        loading: &LoadingCondition,
        bm_loss: f64,
        permeability: f64,
    ) -> MaritimeResult<DamageStabilityResult> {
        damage_gm(loading, bm_loss, permeability)
    }

    /// Equilibrium trim and heel under an applied moment about the
    /// design waterline.
    pub fn trim_and_heel(
        &self,
        loading: &LoadingCondition,
        lpp: f64,
        bm: f64,
        lcf_m: f64,
        moment_x_ton_m: f64,
        moment_z_ton_m: f64,
    ) -> MaritimeResult<TrimHeelResult> {
        trim_and_heel(loading, lpp, bm, lcf_m, moment_x_ton_m, moment_z_ton_m)
    }
}

/// Compute the GZ curve and IMO weather check.
pub fn intact_gz_curve(
    loading: &LoadingCondition,
    heels_rad: &[f64],
    kn_cross_curve: &[f64],
) -> MaritimeResult<IntactStabilityResult> {
    loading.validate()?;
    if heels_rad.len() != kn_cross_curve.len() || heels_rad.is_empty() {
        return Err(MaritimeError::Invalid {
            message: "heels_rad and kn_cross_curve must be non-empty and equal length".into(),
        });
    }
    let mut curve = Vec::with_capacity(heels_rad.len());
    let mut max_gz = f64::NEG_INFINITY;
    let mut max_angle = 0.0;
    for (&phi, &kn) in heels_rad.iter().zip(kn_cross_curve.iter()) {
        if !phi.is_finite() || !kn.is_finite() {
            return Err(MaritimeError::NonFinite {
                context: "intact_gz_curve input",
            });
        }
        let gz = kn - loading.kg * phi.sin();
        curve.push(GzCurvePoint {
            heel_rad: phi,
            gz_m: gz,
        });
        if gz > max_gz {
            max_gz = gz;
            max_angle = phi;
        }
    }
    // Range of positive GZ: integrate sign changes of GZ.
    let mut range = 0.0;
    for w in curve.windows(2) {
        let g0 = w[0].gz_m;
        let g1 = w[1].gz_m;
        if g0 > 0.0 && g1 > 0.0 {
            range += (w[1].heel_rad - w[0].heel_rad).abs();
        } else if g0.signum() * g1 < 0.0 {
            // Linear interpolation for vanishing-stability point.
            let frac = g0 / (g0 - g1);
            let phi_v = w[0].heel_rad + frac * (w[1].heel_rad - w[0].heel_rad);
            range += (phi_v - w[0].heel_rad).abs();
        }
    }
    Ok(IntactStabilityResult {
        curve,
        max_gz_angle_rad: max_angle,
        max_gz_m: max_gz,
        range_positive_rad: range,
        gm: loading.gm,
        imo_weather_ok: loading.gm > 0.15,
    })
}

/// Residual GM after a flooded compartment.
pub fn damage_gm(
    loading: &LoadingCondition,
    bm_loss: f64,
    permeability: f64,
) -> MaritimeResult<DamageStabilityResult> {
    loading.validate()?;
    if !(0.0..=1.0).contains(&permeability) {
        return Err(MaritimeError::Invalid {
            message: "permeability must be in [0, 1]".into(),
        });
    }
    if !bm_loss.is_finite() {
        return Err(MaritimeError::NonFinite {
            context: "damage_gm bm_loss",
        });
    }
    let residual = loading.gm - permeability * bm_loss;
    Ok(DamageStabilityResult {
        residual_gm: residual,
        gm_loss: permeability * bm_loss,
        permeability,
        original_gm: loading.gm,
    })
}

/// Equilibrium trim and heel.
pub fn trim_and_heel(
    loading: &LoadingCondition,
    lpp: f64,
    bm: f64,
    lcf_m: f64,
    moment_x_ton_m: f64,
    moment_z_ton_m: f64,
) -> MaritimeResult<TrimHeelResult> {
    loading.validate()?;
    if lpp <= 0.0 || lpp.is_nan() {
        return Err(MaritimeError::Invalid {
            message: "lpp must be > 0".into(),
        });
    }
    if !bm.is_finite() || bm <= 0.0 {
        return Err(MaritimeError::Invalid {
            message: "bm must be > 0".into(),
        });
    }
    // MCT [t·m / cm] = W * GM_T / (100 * L). Use GM_T = BM - KG ≈ BM
    // - KG when KB ≈ 0; we use the full GM_T = BM - KG approximation.
    let mct_per_cm = loading.displacement * (bm - loading.kg) / (100.0 * lpp);
    if mct_per_cm.abs() < 1e-9 {
        return Err(MaritimeError::Invalid {
            message: "computed MCT ~ 0 (no metacentric margin)".into(),
        });
    }
    // Trim in cm = Mx / MCT; convert to metres.
    let trim_cm = moment_x_ton_m / mct_per_cm;
    let trim_m = trim_cm * 0.01;
    // Heel [rad] = Mz / (W * GM * cos(heel)) ≈ Mz / (W * GM) for small angles.
    let heel_rad = moment_z_ton_m / (loading.displacement * loading.gm);
    Ok(TrimHeelResult {
        lcf_m,
        mct_ton_m_per_cm: mct_per_cm,
        trim_m,
        heel_rad,
    })
}
