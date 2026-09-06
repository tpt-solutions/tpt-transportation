// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Core propulsion abstractions and shared performance metrics.

use serde::{Deserialize, Serialize};

/// High-level propulsion category.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PropulsionType {
    JetEngine,
    PistonEngine,
    ElectricMotor,
    RocketEngine,
    MarineEngine,
    Hybrid,
}

/// Sub-classification of jet engines.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum JetEngineType {
    Turbojet,
    Turbofan,
    Turboprop,
    Ramjet,
}

/// Sub-classification of electric motors.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ElectricMotorType {
    #[allow(clippy::upper_case_acronyms)]
    PMSM,
    Induction,
    Bldc,
}

/// Common propellant / fuel families.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PropellantType {
    Kerosene,
    LiquidHydrogen,
    Methane,
    SolidApht,
    Hydrazine,
    N2O4UDMH,
}

/// Common performance metrics returned by all propulsion analyzers.
///
/// - `thrust`: net force (N for rockets/jet, N for EV traction motors)
/// - `specific_impulse`: seconds
/// - `fuel_flow`: kg/s (for rockets/jet) or battery equivalent
/// - `efficiency`: dimensionless (0..1)
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PropulsionPerformance {
    pub thrust: f64,
    pub specific_impulse: f64,
    pub fuel_flow: f64,
    pub efficiency: f64,
}

impl Default for PropulsionPerformance {
    fn default() -> Self {
        Self {
            thrust: 0.0,
            specific_impulse: 0.0,
            fuel_flow: 0.0,
            efficiency: 0.0,
        }
    }
}

/// A propulsion system bundles a `PropulsionType` with a generic
/// performance snapshot.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PropulsionSystem {
    pub name: String,
    pub propulsion_type: PropulsionType,
    pub performance: PropulsionPerformance,
}

impl PropulsionSystem {
    pub fn new(
        name: impl Into<String>,
        propulsion_type: PropulsionType,
        performance: PropulsionPerformance,
    ) -> Self {
        Self {
            name: name.into(),
            propulsion_type,
            performance,
        }
    }
}
