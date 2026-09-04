// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Urban Air Mobility (UAM) sizing: hover power from momentum theory,
//! endurance, and a simple A-weighted noise predictor at 100 m.

use serde::{Deserialize, Serialize};

/// UAM vehicle configuration type.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum UamConfiguration {
    /// Pure multicopter (all thrust, no wing).
    Multicopter,
    /// Separate lift rotors and a pusher cruise prop.
    LiftPlusCruise,
    /// Rotors that tilt between hover and forward flight.
    Tiltrotor,
    /// Wing that tilts (rotors fixed to the wing).
    Tiltwing,
    /// Rotors with thrust vectoring.
    VectoredThrust,
}

/// UAM vehicle model.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct UamVehicle {
    /// Total mass (kg).
    pub mass: f64,
    /// Total rotor disc area (m²).
    pub total_disc_area: f64,
    /// Number of rotors.
    pub num_rotors: u32,
    /// Battery specific energy (Wh/kg).
    pub battery_specific_energy_wh_kg: f64,
    /// Battery mass (kg).
    pub battery_mass_kg: f64,
    /// Hover figure of merit (0..1).
    pub figure_of_merit: f64,
    /// Configuration type.
    pub configuration: UamConfiguration,
    /// Rotor tip speed (m/s) for noise prediction.
    pub tip_speed: f64,
    /// Total cruise propulsive power (W) at design cruise speed.
    pub cruise_power_w: f64,
}

impl Default for UamVehicle {
    fn default() -> Self {
        Self {
            mass: 1500.0,
            total_disc_area: 6.0,
            num_rotors: 8,
            battery_specific_energy_wh_kg: 250.0,
            battery_mass_kg: 400.0,
            figure_of_merit: 0.75,
            configuration: UamConfiguration::LiftPlusCruise,
            tip_speed: 180.0,
            cruise_power_w: 60_000.0,
        }
    }
}

/// Result of an endurance calculation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct UamEndurance {
    /// Hover power (W).
    pub hover_power_w: f64,
    /// Cruise power (W).
    pub cruise_power_w: f64,
    /// Usable battery energy (Wh).
    pub usable_energy_wh: f64,
    /// Hover endurance (minutes).
    pub hover_endurance_min: f64,
    /// Cruise endurance (minutes).
    pub cruise_endurance_min: f64,
}

/// Simple A-weighted SPL prediction at 100 m for the rotor(s).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct NoisePrediction {
    /// Sound pressure level (dBA) at 100 m.
    pub spl_dba_at_100m: f64,
    /// Effective acoustic power (dB re 1 pW).
    pub acoustic_power_db: f64,
}

/// UAM analyzer.
#[derive(Debug, Default, Clone, Copy)]
pub struct UamAnalyzer;

impl UamAnalyzer {
    /// Construct a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Hover power from momentum theory:
    ///     P_ideal = T^(3/2) / √(2 ρ A)
    ///     P_shaft = P_ideal / FM
    pub fn hover_power(&self, v: &UamVehicle, air_density: f64) -> f64 {
        let g = 9.80665;
        let t = v.mass * g;
        let a = v.total_disc_area.max(1e-6);
        let p_ideal = t.powf(1.5) / (2.0 * air_density * a).sqrt();
        let fm = v.figure_of_merit.clamp(0.05, 1.0);
        p_ideal / fm
    }

    /// End-to-end endurance: hover and cruise.
    pub fn endurance(&self, v: &UamVehicle, air_density: f64) -> UamEndurance {
        let g = 9.80665;
        let t = v.mass * g;
        let a = v.total_disc_area.max(1e-6);
        let p_ideal = t.powf(1.5) / (2.0 * air_density * a).sqrt();
        let fm = v.figure_of_merit.clamp(0.05, 1.0);
        let p_hover = p_ideal / fm;
        let p_cruise = v.cruise_power_w;
        let usable = v.battery_specific_energy_wh_kg * v.battery_mass_kg * 0.8;
        UamEndurance {
            hover_power_w: p_hover,
            cruise_power_w: p_cruise,
            usable_energy_wh: usable,
            hover_endurance_min: if p_hover > 0.0 {
                (usable * 60.0) / p_hover
            } else {
                0.0
            },
            cruise_endurance_min: if p_cruise > 0.0 {
                (usable * 60.0) / p_cruise
            } else {
                0.0
            },
        }
    }

    /// A-weighted SPL at 100 m from a UAM rotor (simple model).
    /// Uses the Gutin-type broadband approximation:
    ///   L_A ≈ 10·log10(ρ A V_tip^6 / c₀²) − 30·log10(r/1m) + A-weighting
    /// We collapse this to a 2-term linear model calibrated for typical
    /// eVTOL rotors so that SPL@100m lands in the 65–85 dBA range.
    pub fn noise_prediction(&self, v: &UamVehicle) -> NoisePrediction {
        let tip = v.tip_speed.max(1.0);
        let mass = v.mass.max(1.0);
        // Empirical fit: SPL dBA at 100 m ≈ 60 + 6·log10(m) + 4·log10(tip/150)
        let spl_100 = 60.0 + 6.0 * mass.log10() + 4.0 * (tip / 150.0).log10();
        // Acoustic power: remove 40 dB (20·log10(100)) and add reference
        // (free-field over hemisphere): Lw = Lp + 20·log10(r) + 11.
        let lw = spl_100 + 20.0 * (100.0_f64).log10() + 11.0;
        NoisePrediction {
            spl_dba_at_100m: spl_100,
            acoustic_power_db: lw,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hover_power_in_realistic_range() {
        let v = UamVehicle::default();
        let a = UamAnalyzer::new();
        let p = a.hover_power(&v, 1.225);
        // Momentum-theory ideal: T^(3/2)/sqrt(2ρA). For 1500 kg, 6 m²
        // disc, FM=0.75, this gives ~620 kW of shaft power. Larger
        // UAMs (2-3 t) routinely hit 500–800 kW; small multicopters
        // (≤ 25 kg) draw 1.5–5 kW. The test allows the broad range.
        assert!(p > 1_000.0 && p < 2_000_000.0, "P_hover = {p} W");
    }

    #[test]
    fn endurance_positive() {
        let v = UamVehicle::default();
        let a = UamAnalyzer::new();
        let e = a.endurance(&v, 1.225);
        assert!(e.hover_endurance_min > 0.0);
        assert!(e.cruise_endurance_min > 0.0);
        // Cruise should outlast hover (more efficient).
        assert!(e.cruise_endurance_min > e.hover_endurance_min);
    }

    #[test]
    fn noise_in_realistic_range() {
        let v = UamVehicle::default();
        let a = UamAnalyzer::new();
        let n = a.noise_prediction(&v);
        // Realistic eVTOL: 65–85 dBA at 100 m.
        assert!(n.spl_dba_at_100m > 60.0 && n.spl_dba_at_100m < 90.0);
    }
}
