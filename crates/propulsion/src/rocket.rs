// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Rocket engine analysis (vacuum / sea-level Isp, thrust, mass flow).

use serde::{Deserialize, Serialize};

use crate::core::{PropellantType, PropulsionPerformance};

/// Inputs for a rocket-engine analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RocketEngineInput {
    /// Propellant combination.
    pub propellant: PropellantType,
    /// Chamber pressure (Pa, absolute).
    pub chamber_pressure: f64,
    /// Nozzle exit pressure (Pa, absolute).
    pub exit_pressure: f64,
    /// Ambient pressure (Pa).
    pub ambient_pressure: f64,
    /// Nozzle expansion ratio A_e/A_t.
    pub expansion_ratio: f64,
    /// Nozzle throat area (m²).
    pub throat_area: f64,
    /// Characteristic velocity efficiency (0..1).
    pub c_star_efficiency: f64,
    /// Nozzle discharge coefficient / Cf efficiency (0..1).
    pub cf_efficiency: f64,
    /// Combustion chamber characteristic velocity c* (m/s).
    pub characteristic_velocity: f64,
    /// Specific heat ratio of combustion gases.
    pub gamma: f64,
    /// Molecular weight of combustion gases (kg/mol).
    pub molecular_weight: f64,
    /// Combustion chamber temperature (K).
    pub chamber_temperature: f64,
}

impl Default for RocketEngineInput {
    fn default() -> Self {
        Self {
            propellant: PropellantType::LiquidHydrogen,
            chamber_pressure: 10_000_000.0,
            exit_pressure: 1_000.0,
            ambient_pressure: 101_325.0,
            expansion_ratio: 100.0,
            throat_area: 0.01,
            c_star_efficiency: 0.97,
            cf_efficiency: 0.98,
            characteristic_velocity: 2300.0,
            gamma: 1.22,
            molecular_weight: 0.016,
            chamber_temperature: 3300.0,
        }
    }
}

/// Vacuum Isp table for representative propellants (seconds).
pub fn nominal_vacuum_isp(propellant: PropellantType) -> f64 {
    match propellant {
        PropellantType::LiquidHydrogen => 451.0,
        PropellantType::Kerosene => 320.0,
        PropellantType::Methane => 363.0,
        PropellantType::SolidApht => 270.0,
        PropellantType::Hydrazine => 220.0,
        PropellantType::N2O4UDMH => 320.0,
    }
}

pub fn nominal_sea_level_isp(propellant: PropellantType) -> f64 {
    nominal_vacuum_isp(propellant) * 0.92
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RocketEngineOutput {
    pub thrust_n: f64,
    pub thrust_coefficient: f64,
    pub isp_s: f64,
    pub mass_flow_kg_s: f64,
    pub exit_velocity_m_s: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RocketEngineAnalyzer;

impl Default for RocketEngineAnalyzer {
    fn default() -> Self {
        Self
    }
}

impl RocketEngineAnalyzer {
    pub fn new() -> Self {
        Self
    }

    /// Analyze a rocket engine:
    ///   CF = ideal 1-D isentropic coefficient (Sutton)
    ///   F  = CF · p_c · A_t  (sea-level, pressure thrust term included)
    ///   m_dot = p_c · A_t / c*
    ///   v_e   = F / m_dot
    ///   Isp   = F / (m_dot · g0)
    pub fn analyze(&self, input: &RocketEngineInput) -> RocketEngineOutput {
        let gamma = input.gamma;
        let pr = (input.exit_pressure / input.chamber_pressure)
            .max(1e-12)
            .min(1.0);
        let expansion_term = (1.0 - pr.powf((gamma - 1.0) / gamma)).max(0.0);
        let gamma_term = (2.0 * gamma * gamma / (gamma - 1.0))
            * (2.0 / (gamma + 1.0)).powf((gamma + 1.0) / (gamma - 1.0));
        let pressure_thrust = ((input.exit_pressure - input.ambient_pressure)
            / input.chamber_pressure)
            * input.expansion_ratio;
        let cf_ideal = (gamma_term * expansion_term).sqrt() + pressure_thrust;
        let cf = cf_ideal * input.cf_efficiency;

        let c_star = input.characteristic_velocity * input.c_star_efficiency;
        let m_dot = input.chamber_pressure * input.throat_area / c_star.max(1.0);
        let thrust = cf * input.chamber_pressure * input.throat_area;
        let isp = if m_dot > 0.0 {
            thrust / (m_dot * 9.806_65)
        } else {
            0.0
        };
        let exit_velocity = if m_dot > 0.0 {
            thrust / m_dot
        } else {
            0.0
        };

        RocketEngineOutput {
            thrust_n: thrust,
            thrust_coefficient: cf,
            isp_s: isp,
            mass_flow_kg_s: m_dot,
            exit_velocity_m_s: exit_velocity,
        }
    }

    pub fn performance(&self, input: &RocketEngineInput) -> PropulsionPerformance {
        let out = self.analyze(input);
        PropulsionPerformance {
            thrust: out.thrust_n,
            specific_impulse: out.isp_s,
            fuel_flow: out.mass_flow_kg_s,
            efficiency: input.cf_efficiency * input.c_star_efficiency,
        }
    }

    /// Parametric Isp using nominal vacuum Isp scaled by chamber pressure
    /// and expansion ratio.
    pub fn isp_from_propellant(
        &self,
        propellant: PropellantType,
        chamber_pressure: f64,
        expansion_ratio: f64,
    ) -> f64 {
        let nominal = nominal_vacuum_isp(propellant);
        let cp_factor = (chamber_pressure / 10_000_000.0).powf(0.05);
        let ar_factor = 1.0 + 0.18 * (expansion_ratio / 100.0).ln().max(0.0);
        nominal * cp_factor * ar_factor
    }
}
