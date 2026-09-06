// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Brayton-cycle jet engine analysis.

use serde::{Deserialize, Serialize};

use crate::core::{JetEngineType, PropulsionPerformance};

/// Inputs for a Brayton cycle analysis of a jet engine.
///
/// Stations (standard gas turbine numbering):
/// - 0: ambient (far upstream)
/// - 1: inlet / face
/// - 2: diffuser exit / compressor inlet
/// - 3: compressor exit / combustor inlet
/// - 4: combustor exit / turbine inlet (TIT)
/// - 5: turbine exit / nozzle inlet
/// - 6: nozzle exit
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JetEngineInput {
    pub ambient_pressure: f64,
    pub ambient_temperature: f64,
    pub mach: f64,
    pub pressure_ratio_compressor: f64,
    pub pressure_ratio_combustor: f64,
    pub turbine_inlet_temperature: f64,
    /// Turbine pressure ratio P5/P4. If 0, derived from work balance.
    pub pressure_ratio_turbine: f64,
    pub pressure_ratio_nozzle: f64,
    pub gamma: f64,
    pub r_specific: f64,
    pub compressor_efficiency: f64,
    pub turbine_efficiency: f64,
    pub mechanical_efficiency: f64,
    pub combustor_efficiency: f64,
    pub nozzle_efficiency: f64,
    pub inlet_pressure_recovery: f64,
    pub fuel_lhv: f64,
}

impl Default for JetEngineInput {
    fn default() -> Self {
        Self {
            ambient_pressure: 101_325.0,
            ambient_temperature: 288.15,
            mach: 0.0,
            pressure_ratio_compressor: 12.0,
            pressure_ratio_combustor: 0.95,
            turbine_inlet_temperature: 1500.0,
            pressure_ratio_turbine: 0.0,
            pressure_ratio_nozzle: 0.98,
            gamma: 1.4,
            r_specific: 287.0,
            compressor_efficiency: 0.88,
            turbine_efficiency: 0.90,
            mechanical_efficiency: 0.98,
            combustor_efficiency: 0.92,
            nozzle_efficiency: 0.95,
            inlet_pressure_recovery: 0.97,
            fuel_lhv: 43_100_000.0,
        }
    }
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BraytonCycleResult {
    pub t0: f64,
    pub p0: f64,
    pub t1: f64,
    pub p1: f64,
    pub t2: f64,
    pub p2: f64,
    pub t3: f64,
    pub p3: f64,
    pub t4: f64,
    pub p4: f64,
    pub t5: f64,
    pub p5: f64,
    pub t6: f64,
    pub p6: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct JetEngineCycleOutput {
    pub cycle: BraytonCycleResult,
    pub performance: PropulsionPerformance,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TsfcResult {
    pub tsfc_gn_ks: f64,
    pub tsfc_kg_ns: f64,
    pub tsfc_mg_ns: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TurbofanParams {
    pub bypass_ratio: f64,
    pub pressure_ratio: f64,
    pub turbine_inlet_temperature: f64,
    pub fan_pressure_ratio: f64,
    pub efficiency_compressor: f64,
    pub efficiency_turbine: f64,
    pub efficiency_combustor: f64,
    pub gamma_cold: f64,
    pub gamma_hot: f64,
    pub u0_over_u9: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct JetEngineAnalyzer {
    pub engine_type: JetEngineType,
}

impl Default for JetEngineAnalyzer {
    fn default() -> Self {
        Self {
            engine_type: JetEngineType::Turbojet,
        }
    }
}

impl JetEngineAnalyzer {
    pub fn new(engine_type: JetEngineType) -> Self {
        Self { engine_type }
    }

    pub fn thermodynamic_cycle(&self, input: &JetEngineInput) -> JetEngineCycleOutput {
        let gamma = input.gamma;
        let gamma_g = (gamma - 1.0) / gamma;
        let cp = gamma * input.r_specific / (gamma - 1.0);

        let t0 = input.ambient_temperature;
        let p0 = input.ambient_pressure;

        // Ram from ambient to inlet face.
        let ram_factor = 1.0 + 0.5 * gamma_g * input.mach * input.mach;
        let t_t0 = t0 * ram_factor;
        let p_t0 = p0 * ram_factor.powf(gamma / (gamma - 1.0));
        let t1 = t_t0;
        let p1 = p_t0 * input.inlet_pressure_recovery;
        let t2 = t1;
        let p2 = p1;

        // Compressor: 2 -> 3.
        let p3 = p2 * input.pressure_ratio_compressor;
        let eta_c = input.compressor_efficiency;
        let n_c = 1.0 - (1.0 - eta_c) * gamma_g;
        let t3 = t2 * (p3 / p2).powf(gamma_g / n_c);

        // Combustor.
        let p4 = p3 * input.pressure_ratio_combustor;
        let t4 = input.turbine_inlet_temperature;

        // Turbine: work balance W_t = W_c / (η_m * η_t).
        let eta_t = input.turbine_efficiency;
        let n_t = 1.0 - (1.0 - eta_t) * gamma_g;
        let t5_target = (t4 - (t3 - t2) / (input.mechanical_efficiency * eta_t)).max(t4 * 0.4);
        let pressure_ratio_turbine_actual = if input.pressure_ratio_turbine > 0.0 {
            input.pressure_ratio_turbine
        } else {
            (t5_target / t4).powf(n_t / gamma_g).clamp(1e-6, 1.0)
        };
        let p5 = p4 * pressure_ratio_turbine_actual;
        let t5 = t4 * (p5 / p4).powf(gamma_g / n_t);

        // Nozzle: isentropic expansion to ambient.
        let p6 = p5 * input.pressure_ratio_nozzle;
        let pr_nozzle = (p0 / p5).clamp(1e-12, 1.0);
        let t6_ambient = t5 * pr_nozzle.powf(gamma_g);
        let t6 = t5 * (p6 / p5).powf(gamma_g);

        let cycle = BraytonCycleResult {
            t0,
            p0,
            t1,
            p1,
            t2,
            p2,
            t3,
            p3,
            t4,
            p4,
            t5,
            p5,
            t6,
            p6,
        };

        // Exhaust velocity with kinetic-energy loss.
        let u6_ideal = (2.0 * cp * (t5 - t6_ambient)).max(0.0).sqrt();
        let u6 = u6_ideal * input.nozzle_efficiency;
        let u0 = if input.mach > 0.0 {
            input.mach * (gamma * input.r_specific * t0).sqrt()
        } else {
            0.0
        };
        let specific_thrust_core = u6 - u0;

        // Fuel-air ratio from combustor energy balance.
        let q_in = cp * (t4 - t3);
        let f = q_in / (input.combustor_efficiency * input.fuel_lhv);

        let denom = (1.0 + f) * 9.80665;
        let specific_impulse = if denom > 0.0 {
            specific_thrust_core / denom
        } else {
            0.0
        };

        let tsfc_kg_ns = if specific_thrust_core > 0.0 {
            f / specific_thrust_core
        } else {
            0.0
        };

        let performance = PropulsionPerformance {
            thrust: specific_thrust_core,
            specific_impulse,
            fuel_flow: tsfc_kg_ns,
            efficiency: input.mechanical_efficiency
                * eta_c
                * eta_t
                * input.combustor_efficiency
                * input.nozzle_efficiency,
        };

        JetEngineCycleOutput { cycle, performance }
    }

    pub fn thrust_specific_fuel_consumption(&self, cycle: &JetEngineCycleOutput) -> TsfcResult {
        let kg_ns = cycle.performance.fuel_flow;
        let gn_ks = kg_ns * 1.0e6;
        TsfcResult {
            tsfc_gn_ks: gn_ks,
            tsfc_kg_ns: kg_ns,
            tsfc_mg_ns: kg_ns * 1.0e6,
        }
    }

    /// Parametric turbofan TSFC (g/(kN·s)).
    pub fn tsfc_turbofan(&self, p: &TurbofanParams) -> TsfcResult {
        let tau_lambda = p.turbine_inlet_temperature / 288.15;
        let g_c = p.gamma_cold;
        let tau_c = p
            .pressure_ratio
            .powf((g_c - 1.0) / g_c / p.efficiency_compressor);
        let tau_f = p
            .fan_pressure_ratio
            .powf((g_c - 1.0) / g_c / p.efficiency_compressor);
        let tau_t = 1.0
            - (tau_lambda / p.efficiency_turbine) * (tau_c - 1.0)
            - p.bypass_ratio * (tau_f - 1.0);
        let u9 = (tau_lambda * tau_t).sqrt();
        let u19 = tau_f.sqrt();
        let specific_thrust = u9 - 1.0 + p.bypass_ratio * (u19 - 1.0);
        let cp = g_c / (g_c - 1.0) * 287.05;
        let f = (cp * (tau_lambda - tau_c)) / (p.efficiency_combustor * 43_100_000.0);
        let tsfc_kg_ns = if specific_thrust > 0.0 {
            f / specific_thrust
        } else {
            0.0
        };
        TsfcResult {
            tsfc_gn_ks: tsfc_kg_ns * 1.0e6,
            tsfc_kg_ns,
            tsfc_mg_ns: tsfc_kg_ns * 1.0e6,
        }
    }
}
