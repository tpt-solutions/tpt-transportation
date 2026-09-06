// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Launch-vehicle structural helpers: axial thrust loading, bending
//! from wind, and cylindrical pressure-vessel hoop stress.

use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Errors produced by the structural analyzer.
#[derive(Debug, Error)]
pub enum StructuralError {
    /// An input was non-finite or non-positive where it must be.
    #[error("invalid input: {0}")]
    Invalid(String),
}

/// Inputs for axial thrust loading on a launch vehicle.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BeamLoadInput {
    /// Thrust at the base (N).
    pub thrust_n: f64,
    /// Vehicle gross lift-off weight (N).
    pub weight_n: f64,
    /// Aerodynamic drag at the flight condition (N).
    pub drag_n: f64,
    /// Reference cross-sectional area at the base (m²).
    pub area_m2: f64,
}

impl Default for BeamLoadInput {
    fn default() -> Self {
        Self {
            thrust_n: 0.0,
            weight_n: 0.0,
            drag_n: 0.0,
            area_m2: 1.0,
        }
    }
}

/// Inputs for hoop-stress analysis of a thin-walled cylindrical tank.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HoopStressInput {
    /// Internal gauge pressure (Pa).
    pub pressure_pa: f64,
    /// Tank inner radius (m).
    pub radius_m: f64,
    /// Tank wall thickness (m).
    pub thickness_m: f64,
}

impl Default for HoopStressInput {
    fn default() -> Self {
        Self {
            pressure_pa: 101_325.0,
            radius_m: 1.0,
            thickness_m: 0.005,
        }
    }
}

/// Aggregate result for a launch-vehicle structural evaluation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StructuralResult {
    /// Net axial force at the base (N). Positive = compression.
    pub axial_force_n: f64,
    /// Axial stress at the base cross-section (Pa).
    pub axial_stress_pa: f64,
    /// Bending moment from wind (N·m).
    pub bending_moment_n_m: f64,
    /// Maximum bending stress at the base (Pa).
    pub bending_stress_pa: f64,
    /// Hoop stress in a thin-walled cylindrical pressure vessel (Pa).
    pub hoop_stress_pa: f64,
    /// Longitudinal stress in a thin-walled cylindrical pressure vessel (Pa).
    pub longitudinal_stress_pa: f64,
}

/// Launch-vehicle structural analyzer.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LaunchVehicleStructures;

impl Default for LaunchVehicleStructures {
    fn default() -> Self {
        Self
    }
}

impl LaunchVehicleStructures {
    /// Build a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Net axial force on the base of a vertical launch vehicle:
    /// `F = T - W - D` (thrust minus weight minus drag). Positive numbers
    /// represent compression at the base.
    pub fn axial_force(&self, input: &BeamLoadInput) -> f64 {
        input.thrust_n - input.weight_n - input.drag_n
    }

    /// Axial stress `σ_axial = F / A`.
    pub fn axial_stress(&self, input: &BeamLoadInput) -> Result<f64, StructuralError> {
        if !(input.area_m2.is_finite() && input.area_m2 > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "area must be > 0, got {}",
                input.area_m2
            )));
        }
        Ok(self.axial_force(input) / input.area_m2)
    }

    /// Bending moment from a uniform side wind load (treated as a
    /// uniformly-distributed lateral load) on a vertical cantilever of
    /// length `length_m` and total lateral force `wind_force_n`:
    /// `M = F · L / 2`.
    pub fn bending_moment(&self, wind_force_n: f64, length_m: f64) -> f64 {
        wind_force_n * length_m / 2.0
    }

    /// Maximum bending stress at the base of a hollow circular cross
    /// section: `σ = M · c / I` with `c = R_outer` and
    /// `I = π (R_outer⁴ - R_inner⁴) / 4`.
    pub fn bending_stress(
        &self,
        moment_n_m: f64,
        outer_radius_m: f64,
        inner_radius_m: f64,
    ) -> Result<f64, StructuralError> {
        if !(outer_radius_m.is_finite() && outer_radius_m > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "outer_radius must be > 0, got {outer_radius_m}"
            )));
        }
        if !(inner_radius_m.is_finite() && inner_radius_m >= 0.0 && inner_radius_m < outer_radius_m)
        {
            return Err(StructuralError::Invalid(format!(
                "inner_radius {inner_radius_m} must be in [0, outer_radius)"
            )));
        }
        let i = std::f64::consts::PI * (outer_radius_m.powi(4) - inner_radius_m.powi(4)) / 4.0;
        Ok(moment_n_m * outer_radius_m / i)
    }

    /// Hoop (circumferential) stress in a thin-walled cylindrical
    /// pressure vessel: `σ_h = p · r / t`. Valid for `t << r`.
    pub fn hoop_stress(&self, input: &HoopStressInput) -> Result<f64, StructuralError> {
        if !(input.pressure_pa.is_finite() && input.pressure_pa >= 0.0) {
            return Err(StructuralError::Invalid(format!(
                "pressure must be >= 0, got {}",
                input.pressure_pa
            )));
        }
        if !(input.radius_m.is_finite() && input.radius_m > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "radius must be > 0, got {}",
                input.radius_m
            )));
        }
        if !(input.thickness_m.is_finite() && input.thickness_m > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "thickness must be > 0, got {}",
                input.thickness_m
            )));
        }
        Ok(input.pressure_pa * input.radius_m / input.thickness_m)
    }

    /// Longitudinal (axial) stress in a thin-walled cylindrical pressure
    /// vessel with closed ends: `σ_l = p · r / (2 · t)`.
    pub fn longitudinal_stress(&self, input: &HoopStressInput) -> Result<f64, StructuralError> {
        if !(input.pressure_pa.is_finite() && input.pressure_pa >= 0.0) {
            return Err(StructuralError::Invalid(format!(
                "pressure must be >= 0, got {}",
                input.pressure_pa
            )));
        }
        if !(input.radius_m.is_finite() && input.radius_m > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "radius must be > 0, got {}",
                input.radius_m
            )));
        }
        if !(input.thickness_m.is_finite() && input.thickness_m > 0.0) {
            return Err(StructuralError::Invalid(format!(
                "thickness must be > 0, got {}",
                input.thickness_m
            )));
        }
        Ok(input.pressure_pa * input.radius_m / (2.0 * input.thickness_m))
    }

    /// Combined evaluation: axial stress, bending stress, and hoop /
    /// longitudinal pressure-vessel stresses.
    pub fn evaluate(
        &self,
        beam: &BeamLoadInput,
        wind_force_n: f64,
        length_m: f64,
        outer_radius_m: f64,
        inner_radius_m: f64,
        tank: &HoopStressInput,
    ) -> Result<StructuralResult, StructuralError> {
        let axial_stress = self.axial_stress(beam)?;
        let moment = self.bending_moment(wind_force_n, length_m);
        let bending_stress = self.bending_stress(moment, outer_radius_m, inner_radius_m)?;
        let hoop = self.hoop_stress(tank)?;
        let longitudinal = self.longitudinal_stress(tank)?;
        Ok(StructuralResult {
            axial_force_n: self.axial_force(beam),
            axial_stress_pa: axial_stress,
            bending_moment_n_m: moment,
            bending_stress_pa: bending_stress,
            hoop_stress_pa: hoop,
            longitudinal_stress_pa: longitudinal,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axial_force_subtracts_weight_and_drag() {
        let s = LaunchVehicleStructures::new();
        let b = BeamLoadInput {
            thrust_n: 5_000_000.0,
            weight_n: 1_000_000.0,
            drag_n: 100_000.0,
            area_m2: 1.0,
        };
        assert!((s.axial_force(&b) - 3_900_000.0).abs() < 1.0);
    }

    #[test]
    fn bending_moment_matches_uniform_load() {
        let s = LaunchVehicleStructures::new();
        // 100 kN over 10 m → 500 kN·m.
        assert!((s.bending_moment(100_000.0, 10.0) - 500_000.0).abs() < 1.0);
    }

    #[test]
    fn hoop_stress_matches_thin_wall_formula() {
        let s = LaunchVehicleStructures::new();
        let tank = HoopStressInput {
            pressure_pa: 1.0e6,
            radius_m: 1.0,
            thickness_m: 0.01,
        };
        // σ = p·r/t = 1e6·1/0.01 = 1e8 Pa.
        let hoop = s.hoop_stress(&tank).unwrap();
        assert!((hoop - 1.0e8).abs() < 1.0);
        let long = s.longitudinal_stress(&tank).unwrap();
        assert!((long - 5.0e7).abs() < 1.0);
    }

    #[test]
    fn bending_stress_zero_for_zero_moment() {
        let s = LaunchVehicleStructures::new();
        let sig = s.bending_stress(0.0, 1.0, 0.5).unwrap();
        assert_eq!(sig, 0.0);
    }

    #[test]
    fn invalid_inputs_return_error() {
        let s = LaunchVehicleStructures::new();
        assert!(s
            .hoop_stress(&HoopStressInput {
                pressure_pa: 1.0,
                radius_m: 1.0,
                thickness_m: -0.01,
            })
            .is_err());
        assert!(s.bending_stress(1.0, 0.5, 1.0).is_err());
    }
}
