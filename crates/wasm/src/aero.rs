// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Aerodynamics façade.

use serde::{Deserialize, Serialize};
use tpt_tr_fluid::aerodynamics::{
    AerodynamicsAnalyzer, FlightCondition,
};

use crate::WasmError;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AeroInput {
    pub velocity_ms: f64,
    pub density_kgm3: f64,
    pub alpha_deg: f64,
    pub reference_area_m2: f64,
    pub aspect_ratio: f64,
    pub oswald_efficiency: f64,
    pub cd0: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct AeroOutput {
    pub lift_n: f64,
    pub drag_n: f64,
    pub cl: f64,
    pub cd: f64,
    pub cm: f64,
}

pub struct WasmAerodynamics;

impl WasmAerodynamics {
    pub fn calculate_drag(&self, input: AeroInput) -> Result<AeroOutput, WasmError> {
        let analyzer = AerodynamicsAnalyzer::new(input.aspect_ratio, input.oswald_efficiency);
        let condition = FlightCondition {
            velocity: input.velocity_ms,
            density: input.density_kgm3,
            alpha: input.alpha_deg.to_radians(),
            beta: 0.0,
        };
        let coeffs = analyzer.calculate_coefficients(condition, None, input.cd0);
        let q = 0.5 * input.density_kgm3 * input.velocity_ms.powi(2) * input.reference_area_m2;
        Ok(AeroOutput {
            lift_n: coeffs.cl * q,
            drag_n: coeffs.cd * q,
            cl: coeffs.cl,
            cd: coeffs.cd,
            cm: coeffs.cm,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drag_nonzero() {
        let input = AeroInput {
            velocity_ms: 60.0,
            density_kgm3: 1.225,
            alpha_deg: 5.0,
            reference_area_m2: 20.0,
            aspect_ratio: 8.0,
            oswald_efficiency: 0.85,
            cd0: 0.015,
        };
        let out = WasmAerodynamics.calculate_drag(input).expect("calc");
        assert!(out.drag_n > 0.0);
        assert!(out.lift_n > 0.0);
    }
}