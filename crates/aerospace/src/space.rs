// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Spacecraft analysis: delta-V budgets (Tsiolkovsky), orbital
//! manoeuvres (Hohmann transfer), and steady-state thermal-vacuum
//! balance for a spacecraft in low Earth orbit.

use serde::{Deserialize, Serialize};

/// Standard gravitational parameter µ = GM of the central body.
/// For Earth: 3.986004418e14 m³/s².
pub const MU_EARTH: f64 = 3.986_004_418e14;
/// Earth's mean radius (m).
pub const R_EARTH: f64 = 6_371_000.0;
/// Sun's radiative flux at 1 AU (W/m²). Solar constant.
pub const SOLAR_CONSTANT: f64 = 1361.0;
/// Earth albedo (visible reflection fraction).
pub const EARTH_ALBEDO: f64 = 0.3;
/// Earth IR emissivity.
pub const EARTH_IR_EMISSIVITY: f64 = 1.0;
/// Stefan-Boltzmann constant (W/m²·K⁴).
pub const STEFAN_BOLTZMANN: f64 = 5.670_374_419e-8;

/// Orbit type classification (used in mission profiles).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum OrbitType {
    /// Low Earth Orbit.
    Leo,
    /// Medium Earth Orbit.
    Meo,
    /// Geostationary / geosynchronous.
    Geo,
    /// Highly elliptical (e.g. Molniya, Tundra).
    Heo,
    /// Custom circular orbit specified by altitude in metres.
    CustomCircular,
}

impl OrbitType {
    /// Orbital radius (m) for a given orbit type.
    pub fn orbital_radius(&self, altitude_m: f64) -> f64 {
        match self {
            Self::Leo => R_EARTH + 400_000.0,
            Self::Meo => R_EARTH + 20_000_000.0,
            Self::Geo => R_EARTH + 35_786_000.0,
            Self::Heo => R_EARTH + 100_000_000.0,
            Self::CustomCircular => R_EARTH + altitude_m.max(0.0),
        }
    }
}

/// Spacecraft thermal, optical and electrical characteristics.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpacecraftModel {
    /// Spacecraft dry mass (kg).
    pub dry_mass: f64,
    /// Maximum power available (W).
    pub max_power_w: f64,
    /// Total exposed surface area (m²).
    pub surface_area: f64,
    /// Solar absorptivity α.
    pub solar_absorptivity: f64,
    /// IR emissivity ε.
    pub ir_emissivity: f64,
    /// Internal heat dissipation (W, average).
    pub internal_heat_w: f64,
}

impl Default for SpacecraftModel {
    fn default() -> Self {
        Self {
            dry_mass: 500.0,
            max_power_w: 1500.0,
            surface_area: 8.0,
            solar_absorptivity: 0.6,
            ir_emissivity: 0.8,
            internal_heat_w: 200.0,
        }
    }
}

/// Inputs for a thermal-vacuum balance analysis.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ThermalVacuumInput {
    /// View factor to the Sun (0–1).
    pub solar_view_factor: f64,
    /// View factor to Earth albedo (0–1).
    pub albedo_view_factor: f64,
    /// View factor to Earth IR (0–1).
    pub earth_ir_view_factor: f64,
    /// Fraction of the orbit in eclipse (0–1).
    pub eclipse_fraction: f64,
}

impl Default for ThermalVacuumInput {
    fn default() -> Self {
        Self {
            solar_view_factor: 1.0,
            albedo_view_factor: 0.3,
            earth_ir_view_factor: 0.5,
            eclipse_fraction: 0.35,
        }
    }
}

/// Result of a thermal-vacuum steady-state balance.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SpacecraftThermalResult {
    /// Orbit-averaged absorbed power (W).
    pub absorbed_power_w: f64,
    /// Orbit-averaged radiated power (W).
    pub radiated_power_w: f64,
    /// Equilibrium temperature (K).
    pub equilibrium_temperature_k: f64,
    /// Hot-case temperature (K), Sunlit, max dissipation.
    pub hot_case_k: f64,
    /// Cold-case temperature (K), eclipse, no dissipation.
    pub cold_case_k: f64,
}

/// Mission profile: orbit + total delta-V budget + propellant mass.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MissionProfile {
    /// Starting orbit.
    pub start: OrbitType,
    /// Target orbit.
    pub target: OrbitType,
    /// Specific impulse of the propulsion system (s).
    pub isp_s: f64,
    /// Initial wet mass (kg).
    pub initial_mass_kg: f64,
    /// Altitude for `CustomCircular` orbits.
    pub custom_altitude_m: f64,
}

/// Delta-V budget result (Tsiolkovsky).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DeltaVBudget {
    /// Total mission delta-V (m/s).
    pub total_delta_v: f64,
    /// Required propellant mass (kg).
    pub propellant_mass_kg: f64,
    /// Final (dry) mass (kg).
    pub final_mass_kg: f64,
    /// Mass fraction propellant / wet.
    pub mass_fraction: f64,
}

/// Hohmann transfer summary.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HohmannTransfer {
    /// Radius of the initial circular orbit (m).
    pub r1: f64,
    /// Radius of the final circular orbit (m).
    pub r2: f64,
    /// Speed on initial orbit (m/s).
    pub v1: f64,
    /// Speed on final orbit (m/s).
    pub v2: f64,
    /// Periapsis speed on transfer ellipse (m/s).
    pub v_peri: f64,
    /// Apoapsis speed on transfer ellipse (m/s).
    pub v_apo: f64,
    /// Total delta-V of the two-burn transfer (m/s).
    pub total_delta_v: f64,
    /// Transfer time (s).
    pub transfer_time_s: f64,
}

/// Compute Tsiolkovsky rocket equation: propellant mass for a
/// given delta-V, initial mass and specific impulse.
pub fn tsiolkovsky_propellant(
    initial_mass_kg: f64,
    delta_v: f64,
    isp_s: f64,
) -> (f64, f64) {
    let g = 9.80665;
    let ve = isp_s * g;
    if ve <= 0.0 || initial_mass_kg <= 0.0 {
        return (0.0, initial_mass_kg);
    }
    let mass_ratio = (delta_v / ve).exp();
    let mf = initial_mass_kg / mass_ratio;
    let mp = initial_mass_kg - mf;
    (mp, mf)
}

/// Compute a Hohmann transfer between two coplanar circular orbits.
pub fn hohmann_transfer(r1: f64, r2: f64, mu: f64) -> HohmannTransfer {
    let v1 = (mu / r1).sqrt();
    let v2 = (mu / r2).sqrt();
    // Semi-major axis of transfer ellipse:
    let a_t = 0.5 * (r1 + r2);
    // Vis-viva on transfer ellipse:
    let v_peri = (mu * (2.0 / r1 - 1.0 / a_t)).sqrt();
    let v_apo = (mu * (2.0 / r2 - 1.0 / a_t)).sqrt();
    let dv1 = (v_peri - v1).abs();
    let dv2 = (v2 - v_apo).abs();
    let total = dv1 + dv2;
    // Half-period of transfer ellipse.
    let transfer_time = std::f64::consts::PI * (a_t.powi(3) / mu).sqrt();
    HohmannTransfer {
        r1,
        r2,
        v1,
        v2,
        v_peri,
        v_apo,
        total_delta_v: total,
        transfer_time_s: transfer_time,
    }
}

/// Compute a delta-V budget for a mission profile.
pub fn delta_v_budget(profile: &MissionProfile) -> DeltaVBudget {
    let r1 = profile.start.orbital_radius(profile.custom_altitude_m);
    let r2 = profile.target.orbital_radius(profile.custom_altitude_m);
    let transfer = hohmann_transfer(r1, r2, MU_EARTH);
    let total_dv = transfer.total_delta_v;
    let (mp, mf) = tsiolkovsky_propellant(profile.initial_mass_kg, total_dv, profile.isp_s);
    DeltaVBudget {
        total_delta_v: total_dv,
        propellant_mass_kg: mp,
        final_mass_kg: mf,
        mass_fraction: if profile.initial_mass_kg > 0.0 {
            mp / profile.initial_mass_kg
        } else {
            0.0
        },
    }
}

/// Compute an orbital manoeuvre: Hohmann transfer between the two
/// orbits of the profile.
pub fn orbital_maneuver(profile: &MissionProfile) -> HohmannTransfer {
    let r1 = profile.start.orbital_radius(profile.custom_altitude_m);
    let r2 = profile.target.orbital_radius(profile.custom_altitude_m);
    hohmann_transfer(r1, r2, MU_EARTH)
}

/// Steady-state thermal-vacuum balance for a spacecraft.
pub fn thermal_vacuum_analysis(
    sc: &SpacecraftModel,
    input: &ThermalVacuumInput,
) -> SpacecraftThermalResult {
    let s = sc.surface_area;
    let alpha = sc.solar_absorptivity;
    let eps = sc.ir_emissivity.max(1e-6);
    let q_sun = SOLAR_CONSTANT;
    // Absorbed: solar + albedo + Earth IR.
    let q_solar = q_sun * alpha * s * input.solar_view_factor;
    let q_albedo = q_sun * EARTH_ALBEDO * alpha * s * input.albedo_view_factor;
    let q_earth_ir = 237.0 * s * input.earth_ir_view_factor * alpha; // ~237 W/m² average
    let q_internal = sc.internal_heat_w;
    let sunlit_abs = q_solar + q_albedo + q_earth_ir + q_internal;
    let eclipse_abs = q_earth_ir * 0.3 + q_internal;
    let orbit_avg_abs = (1.0 - input.eclipse_fraction) * sunlit_abs + input.eclipse_fraction * eclipse_abs;

    // Hot and cold cases for equilibrium temperature.
    let hot_t = (sunlit_abs / (eps * STEFAN_BOLTZMANN * s)).powf(0.25);
    let cold_t = (eclipse_abs / (eps * STEFAN_BOLTZMANN * s)).powf(0.25);
    let eq_t = (orbit_avg_abs / (eps * STEFAN_BOLTZMANN * s)).powf(0.25);

    SpacecraftThermalResult {
        absorbed_power_w: orbit_avg_abs,
        radiated_power_w: orbit_avg_abs,
        equilibrium_temperature_k: eq_t,
        hot_case_k: hot_t,
        cold_case_k: cold_t,
    }
}

/// Spacecraft analyzer — entry point.
#[derive(Debug, Default, Clone, Copy)]
pub struct SpacecraftAnalyzer;

impl SpacecraftAnalyzer {
    /// Construct a new analyzer.
    pub fn new() -> Self {
        Self
    }
    /// Compute a delta-V budget for the mission profile.
    pub fn delta_v_budget(&self, profile: &MissionProfile) -> DeltaVBudget {
        delta_v_budget(profile)
    }
    /// Compute a Hohmann transfer between the orbits in the profile.
    pub fn orbital_maneuver(&self, profile: &MissionProfile) -> HohmannTransfer {
        orbital_maneuver(profile)
    }
    /// Compute a thermal-vacuum balance.
    pub fn thermal_vacuum_analysis(
        &self,
        sc: &SpacecraftModel,
        input: &ThermalVacuumInput,
    ) -> SpacecraftThermalResult {
        thermal_vacuum_analysis(sc, input)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hohmann_leo_to_geo_matches_published() {
        // Hohmann LEO (300 km) to GEO (35 786 km):
        //   Δv1 ≈ 2.45 km/s, Δv2 ≈ 1.48 km/s, total ≈ 3.93 km/s
        // (plane change ignored.)
        let r1 = R_EARTH + 300_000.0;
        let r2 = R_EARTH + 35_786_000.0;
        let t = hohmann_transfer(r1, r2, MU_EARTH);
        let expected_dv = 3.93e3;
        let rel = (t.total_delta_v - expected_dv).abs() / expected_dv;
        assert!(
            rel < 0.02,
            "Hohmann LEO→GEO Δv {:.0} m/s, expected ~{:.0} m/s (rel {:.1}%)",
            t.total_delta_v,
            expected_dv,
            rel * 100.0
        );
    }

    #[test]
    fn tsiolkovsky_propellant_leo_geo() {
        // ~4.24 km/s, Isp=300s, wet=5000 kg.
        let (mp, mf) = tsiolkovsky_propellant(5000.0, 4240.0, 300.0);
        // Ve = 300*9.80665 ≈ 2942 m/s.  exp(4240/2942) ≈ exp(1.441) ≈ 4.225.
        // mf ≈ 5000/4.225 ≈ 1183 kg.  mp ≈ 3817 kg.
        assert!((mp + mf - 5000.0).abs() < 0.1);
        assert!(mp > 3500.0 && mp < 4200.0, "mp = {mp}");
    }

    #[test]
    fn thermal_vacuum_temperatures_finite() {
        let sc = SpacecraftModel::default();
        let r = thermal_vacuum_analysis(&sc, &ThermalVacuumInput::default());
        assert!(r.equilibrium_temperature_k > 200.0 && r.equilibrium_temperature_k < 350.0);
        assert!(r.hot_case_k > r.equilibrium_temperature_k);
        assert!(r.cold_case_k < r.equilibrium_temperature_k);
    }
}
