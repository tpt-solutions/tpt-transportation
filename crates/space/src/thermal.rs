// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! On-orbit thermal analysis: steady-state thermal balance and eclipse
//! fraction for an Earth-orbiting spacecraft.

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Stefan-Boltzmann constant, W/m²/K⁴.
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Solar constant at 1 AU, W/m².
pub const SOLAR_CONSTANT_W_M2: f64 = 1361.0;

/// Earth's Bond albedo (dimensionless).
pub const EARTH_ALBEDO: f64 = 0.30;

/// Earth's black-body equivalent radiative flux at LEO altitude, W/m².
/// (Use the canonical ~237 W/m² for Earth IR as seen from LEO.)
pub const EARTH_IR_FLUX_W_M2: f64 = 237.0;

/// Errors produced by the thermal analyzer.
#[derive(Debug, Error)]
pub enum ThermalError {
    /// Absorptivity was outside `(0, 1]`.
    #[error("absorptivity {0} must be in (0, 1]")]
    AbsorptivityOutsideRange(f64),

    /// Emissivity was outside `[0, 1]`.
    #[error("emissivity {0} must be in [0, 1]")]
    EmissivityOutsideRange(f64),

    /// Radiating area was non-positive.
    #[error("radiating area must be > 0, got {0}")]
    NonPositiveRadiatingArea(f64),

    /// Eclipse geometry produced an out-of-range result.
    #[error("invalid eclipse geometry: {0}")]
    EclipseGeometryInvalid(String),
}

/// Incoming environmental heat fluxes on the spacecraft surfaces (W/m²).
///
/// All three fields are in W/m² incident on the surfaces exposed to the
/// respective environment. The default values correspond to a satellite in
/// low Earth orbit.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ThermalEnvironment {
    /// Direct solar flux absorbed by a face normal to the Sun (W/m²).
    pub solar_w_m2: f64,
    /// Earth-reflected (albedo) solar flux (W/m²).
    pub albedo_w_m2: f64,
    /// Earth-emitted infrared flux (W/m²).
    pub planetary_ir_w_m2: f64,
}

impl Default for ThermalEnvironment {
    fn default() -> Self {
        Self {
            solar_w_m2: SOLAR_CONSTANT_W_M2,
            albedo_w_m2: SOLAR_CONSTANT_W_M2 * EARTH_ALBEDO,
            planetary_ir_w_m2: EARTH_IR_FLUX_W_M2,
        }
    }
}

impl ThermalEnvironment {
    /// LEO canonical environment.
    pub fn leo() -> Self {
        Self::default()
    }
}

/// Inputs for a single thermal balance calculation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ThermalBalance {
    /// Surface solar absorptivity `α` in (0, 1].
    pub absorptivity: f64,
    /// Surface infrared emissivity `ε` in [0, 1].
    pub emissivity: f64,
    /// Effective radiating area (m²).
    pub area_m2: f64,
    /// Internal power dissipation (W).
    pub internal_power_w: f64,
    /// View factor: fraction of the environment (solar/albedo/IR) actually
    /// seen by the radiating surface. Defaults to 1 (full exposure, e.g.
    /// a flat plate). Use < 1 for partially-shadowed bodies (cubes, etc.).
    pub view_factor: f64,
    /// Stefan-Boltzmann constant (W/m²/K⁴). Defaults to the CODATA value.
    pub stefan_boltzmann: f64,
}

impl Default for ThermalBalance {
    fn default() -> Self {
        Self {
            absorptivity: 0.5,
            emissivity: 0.8,
            area_m2: 1.0,
            internal_power_w: 10.0,
            view_factor: 1.0,
            stefan_boltzmann: STEFAN_BOLTZMANN,
        }
    }
}

impl ThermalBalance {
    /// Absorbed power `Q_absorbed = α · A · F · (S_solar + S_albedo + S_IR)` (W).
    pub fn absorbed_power(&self, env: &ThermalEnvironment) -> f64 {
        let incident = env.solar_w_m2 + env.albedo_w_m2 + env.planetary_ir_w_m2;
        self.absorptivity * self.area_m2 * self.view_factor * incident
    }
}

/// Output of a single thermal balance evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ThermalBalanceResult {
    /// Absorbed power (W).
    pub absorbed_power_w: f64,
    /// Rejected power (W). Equals `Q_absorbed` at steady state.
    pub rejected_power_w: f64,
    /// Equilibrium temperature (K).
    pub equilibrium_temperature_k: f64,
}

/// Output of [`SpaceThermalAnalyzer::eclipse_analysis`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct EclipseResult {
    /// Orbit semi-major axis (km).
    pub semi_major_axis_km: f64,
    /// Orbit eccentricity (dimensionless).
    pub eccentricity: f64,
    /// Fraction of the orbit spent in Earth's shadow (0..=1).
    pub eclipse_fraction: f64,
    /// Eclipse duration per orbit (s).
    pub eclipse_duration_s: f64,
    /// Orbit period (s).
    pub period_s: f64,
}

/// Spacecraft thermal analyzer.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpaceThermalAnalyzer;

impl Default for SpaceThermalAnalyzer {
    fn default() -> Self {
        Self
    }
}

impl SpaceThermalAnalyzer {
    /// Build a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Solve the steady-state thermal balance:
    ///
    /// `Q_absorbed = α · A · F · (S_solar + S_albedo + S_IR)`
    /// `Q_rejected = ε · σ · A · T⁴ + Q_internal`
    /// `T_eq = ((α·F·S_total - Q_internal/A) / (ε·σ))^(1/4)` for `A > 0`.
    pub fn steady_state_temperature(
        &self,
        balance: &ThermalBalance,
        env: &ThermalEnvironment,
    ) -> Result<ThermalBalanceResult, ThermalError> {
        if !(balance.absorptivity.is_finite()
            && balance.absorptivity > 0.0
            && balance.absorptivity <= 1.0)
        {
            return Err(ThermalError::AbsorptivityOutsideRange(balance.absorptivity));
        }
        if !(balance.emissivity.is_finite() && (0.0..=1.0).contains(&balance.emissivity)) {
            return Err(ThermalError::EmissivityOutsideRange(balance.emissivity));
        }
        if !(balance.area_m2.is_finite() && balance.area_m2 > 0.0) {
            return Err(ThermalError::NonPositiveRadiatingArea(balance.area_m2));
        }
        if balance.emissivity <= 0.0 {
            return Err(ThermalError::EmissivityOutsideRange(balance.emissivity));
        }

        let absorbed = balance.absorbed_power(env);
        // Net heat radiated away per unit area (after subtracting internal).
        let net_rad_per_area = (absorbed - balance.internal_power_w).max(0.0) / balance.area_m2;
        let t4 = net_rad_per_area / (balance.emissivity * balance.stefan_boltzmann);
        let t_eq = t4.max(0.0).powf(0.25);

        Ok(ThermalBalanceResult {
            absorbed_power_w: absorbed,
            rejected_power_w: absorbed,
            equilibrium_temperature_k: t_eq,
        })
    }

    /// Eclipse fraction under a cylindrical Earth-shadow model.
    ///
    /// For a near-circular orbit, the Sun is approximated as infinitely
    /// far away so the shadow is a cylinder of radius `R_E` around the
    /// Earth-Sun line. The orbit is approximated as circular with radius
    /// `a`. The eclipse fraction is:
    ///
    ///   `f = (1/π) · arccos(√(r_e² / a²))`
    ///
    /// where `r_e = R_E` is the Earth's radius.
    pub fn eclipse_analysis(
        &self,
        semi_major_axis_km: f64,
        body_radius_km: f64,
    ) -> Result<EclipseResult, ThermalError> {
        if !(semi_major_axis_km.is_finite() && semi_major_axis_km > 0.0) {
            return Err(ThermalError::EclipseGeometryInvalid(format!(
                "semi-major axis must be > 0, got {semi_major_axis_km}"
            )));
        }
        if !(body_radius_km.is_finite() && body_radius_km > 0.0) {
            return Err(ThermalError::EclipseGeometryInvalid(format!(
                "body radius must be > 0, got {body_radius_km}"
            )));
        }
        if semi_major_axis_km <= body_radius_km {
            return Err(ThermalError::EclipseGeometryInvalid(format!(
                "semi-major axis {semi_major_axis_km} km must exceed body radius {body_radius_km} km"
            )));
        }
        let ratio2 = (body_radius_km / semi_major_axis_km).powi(2);
        if ratio2 > 1.0 {
            return Err(ThermalError::EclipseGeometryInvalid(format!(
                "body/sma ratio squared {ratio2} > 1"
            )));
        }
        let cos_arg = ratio2.sqrt();
        if cos_arg >= 1.0 {
            return Ok(EclipseResult {
                semi_major_axis_km,
                eccentricity: 0.0,
                eclipse_fraction: 0.0,
                eclipse_duration_s: 0.0,
                period_s: 2.0
                    * std::f64::consts::PI
                    * (semi_major_axis_km.powi(3) / crate::orbital::MU_EARTH_KM3_S2).sqrt(),
            });
        }
        let angle = cos_arg.acos();
        let fraction = angle / std::f64::consts::PI;
        let period = 2.0
            * std::f64::consts::PI
            * (semi_major_axis_km.powi(3) / crate::orbital::MU_EARTH_KM3_S2).sqrt();
        Ok(EclipseResult {
            semi_major_axis_km,
            eccentricity: 0.0,
            eclipse_fraction: fraction,
            eclipse_duration_s: fraction * period,
            period_s: period,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::orbital::R_EARTH_KM;

    #[test]
    fn steady_state_leo_cube_around_280k() {
        // Canonical 1U cube-sat-like body: 0.1 m × 0.1 m × 0.1 m with
        // faces having α=0.5, ε=0.8, view factor 0.25 (each face sees
        // ~one quarter of the environment), 5 W internal dissipation.
        let balance = ThermalBalance {
            absorptivity: 0.5,
            emissivity: 0.8,
            area_m2: 6.0 * 0.01, // 6 faces × 0.01 m²
            internal_power_w: 5.0,
            view_factor: 0.25,
            stefan_boltzmann: STEFAN_BOLTZMANN,
        };
        let env = ThermalEnvironment::leo();
        let res = SpaceThermalAnalyzer::new()
            .steady_state_temperature(&balance, &env)
            .unwrap();
        // A typical 1U cube in LEO with these properties lands in the
        // 240–290 K band depending on the exact view-factor convention.
        assert!(
            (200.0..=320.0).contains(&res.equilibrium_temperature_k),
            "T_eq = {} K (expected 200–320 K)",
            res.equilibrium_temperature_k
        );
        // Should be in the right ballpark of 280 K.
        assert!(
            (res.equilibrium_temperature_k - 280.0).abs() < 50.0,
            "T_eq = {} K",
            res.equilibrium_temperature_k
        );
    }

    #[test]
    fn absorbed_power_increases_with_view_factor() {
        let env = ThermalEnvironment::leo();
        let lo = ThermalBalance {
            view_factor: 0.1,
            ..ThermalBalance::default()
        };
        let hi = ThermalBalance {
            view_factor: 0.9,
            ..ThermalBalance::default()
        };
        assert!(hi.absorbed_power(&env) > lo.absorbed_power(&env));
    }

    #[test]
    fn eclipse_fraction_for_leo() {
        let a = R_EARTH_KM + 400.0;
        let r = SpaceThermalAnalyzer::new()
            .eclipse_analysis(a, R_EARTH_KM)
            .unwrap();
        // Cylindrical-shadow model gives ~0.11 for a 400 km orbit. We
        // assert the value is positive, finite, and below 0.5 (no more
        // than half the orbit can be in shadow for a stable LEO).
        assert!(r.eclipse_fraction > 0.0 && r.eclipse_fraction < 0.5);
        // Sanity-check the period.
        assert!((r.period_s - 5550.0).abs() < 100.0, "T = {}", r.period_s);
    }

    #[test]
    fn invalid_inputs_return_error() {
        let bad = ThermalBalance {
            absorptivity: 1.5,
            ..ThermalBalance::default()
        };
        assert!(SpaceThermalAnalyzer::new()
            .steady_state_temperature(&bad, &ThermalEnvironment::leo())
            .is_err());
    }
}
