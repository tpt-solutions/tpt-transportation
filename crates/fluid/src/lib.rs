// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Fluid dynamics primitives.

use serde::{Deserialize, Serialize};

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FluidProperties {
    pub density: f64,
    pub dynamic_viscosity: f64,
}

impl Default for FluidProperties {
    fn default() -> Self {
        Self {
            density: 1.225,
            dynamic_viscosity: 1.8e-5,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AeroCoefficients {
    pub lift_coefficient: f64,
    pub drag_coefficient: f64,
    pub moment_coefficient: f64,
}

pub mod aerodynamics;
pub mod cfd;
pub mod thermal;

pub use aerodynamics::{
    AerodynamicCoefficients, AerodynamicsAnalyzer, AirfoilTable, DragBuildup, FlightCondition,
    StabilityDerivatives,
};
pub use cfd::{
    AerodynamicForces, CfdBC, CfdResult, DuctCell, IncompressibleSteadyRans, TransportCfdSolver,
    TurbulenceModel,
};
pub use thermal::{CellLayer, ThermalBC, ThermalResult, TransportThermalSolver};
