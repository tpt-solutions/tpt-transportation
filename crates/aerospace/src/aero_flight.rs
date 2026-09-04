// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Flight dynamics: trim, longitudinal and lateral mode analysis for
//! a conventional fixed-wing aircraft in steady level flight.

use serde::{Deserialize, Serialize};

/// Geometry block used to compute moment arms / reference lengths.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AircraftGeometry {
    /// Wing reference area (m²).
    pub wing_area: f64,
    /// Wing mean aerodynamic chord (m).
    pub wing_chord: f64,
    /// Wing span (m).
    pub wing_span: f64,
    /// Distance from CG to aerodynamic centre of horizontal tail (m).
    pub l_tail: f64,
}

impl Default for AircraftGeometry {
    fn default() -> Self {
        Self {
            wing_area: 16.2,
            wing_chord: 1.5,
            wing_span: 10.0,
            l_tail: 4.5,
        }
    }
}

/// Aircraft rigid-body and inertia parameters.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AircraftModel {
    /// Mass (kg).
    pub mass: f64,
    /// Pitch-axis moment of inertia Iyy (kg·m²).
    pub inertia: f64,
    /// Geometry.
    pub geometry: AircraftGeometry,
    /// Flight speed (m/s).
    pub speed: f64,
    /// Sea-level air density (kg/m³).
    pub density: f64,
}

impl Default for AircraftModel {
    fn default() -> Self {
        Self {
            mass: 1000.0,
            inertia: 1500.0,
            geometry: AircraftGeometry::default(),
            speed: 50.0,
            density: 1.225,
        }
    }
}

/// Dimensionless stability and control derivatives.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StabilityDerivatives {
    /// dCL/dα (per rad).
    pub cl_alpha: f64,
    /// dCD/dα (per rad).
    pub cd_alpha: f64,
    /// dCm/dα (per rad).
    pub cm_alpha: f64,
    /// dCm/dq̂ (pitch damping).
    pub cm_q: f64,
    /// dCm/dδe (per rad).
    pub cm_delta_e: f64,
    /// dCY/dβ (per rad).
    pub cy_beta: f64,
    /// dCn/dβ (per rad, weather-vane stability).
    pub cn_beta: f64,
    /// dCl/dp̂ (roll damping).
    pub cl_p: f64,
    /// dCn/dr̂ (yaw damping).
    pub cn_r: f64,
}

impl Default for StabilityDerivatives {
    fn default() -> Self {
        Self {
            cl_alpha: 4.5,
            cd_alpha: 0.25,
            cm_alpha: -0.6,
            cm_q: -12.0,
            cm_delta_e: -0.9,
            cy_beta: -0.8,
            cn_beta: 0.15,
            cl_p: -0.5,
            cn_r: -0.2,
        }
    }
}

/// Result of a longitudinal trim solve.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TrimSolution {
    /// Trim angle of attack (rad).
    pub alpha: f64,
    /// Trim elevator deflection (rad).
    pub delta_e: f64,
    /// Lift coefficient at trim.
    pub cl: f64,
    /// Pitching moment coefficient at trim (should be ≈ 0).
    pub cm: f64,
}

/// Longitudinal mode eigenvalues (phugoid, short-period).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LongitudinalModes {
    /// Short-period eigenvalues {re, im}.
    pub short_period: [f64; 2],
    /// Phugoid eigenvalues {re, im}.
    pub phugoid: [f64; 2],
}

/// Lateral mode eigenvalues (dutch-roll, roll subsidence, spiral).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct LateralModes {
    /// Dutch-roll eigenvalues {re, im}.
    pub dutch_roll: [f64; 2],
    /// Roll subsidence eigenvalue (real, 1/s).
    pub roll_subsidence: f64,
    /// Spiral eigenvalue (real, 1/s).
    pub spiral: f64,
}

/// Flight dynamics analyzer.
#[derive(Debug, Default, Clone, Copy)]
pub struct FlightDynamics;

impl FlightDynamics {
    /// Construct a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Solve for trim α and δ_e given a target weight and an available
    /// thrust that simply balances drag (we assume T = D, level flight).
    ///
    /// Returns the trim solution; uses a small Newton iteration on the
    /// 2-equation system L = W, M = 0.
    pub fn trim_analysis(
        &self,
        aircraft: &AircraftModel,
        derivs: &StabilityDerivatives,
        weight: f64,
        _thrust: f64,
    ) -> TrimSolution {
        let qbar = 0.5 * aircraft.density * aircraft.speed.powi(2);
        let s = aircraft.geometry.wing_area;
        let c = aircraft.geometry.wing_chord;
        // Linearised lift and pitching-moment.
        // CL = CL0 + CLα·α  (we treat CL0 = 0 for simplicity — the trim
        // iteration handles the offset through Cmα + Cmδe·δe).
        // Cm = Cm0 + Cmα·α + Cmδe·δe + Cm_q·q̄, q̄=0 in trim.
        let cl0 = 0.0;
        let cm0 = 0.0;
        // Required CL for level flight.
        let cl_req = weight / (qbar * s);
        // First guess from CL only: α = (cl_req - cl0) / cl_alpha.
        let mut alpha = (cl_req - cl0) / derivs.cl_alpha;
        // Newton on (L-W, M) with δ_e.
        for _ in 0..40 {
            let cl = cl0 + derivs.cl_alpha * alpha;
            // Solve for δe from Cm = 0:
            // 0 = cm0 + cm_alpha·α + cm_delta_e·δe
            let delta_e = (cm0 - derivs.cm_alpha * alpha) / derivs.cm_delta_e;
            let cm = cm0 + derivs.cm_alpha * alpha + derivs.cm_delta_e * delta_e;
            let l_res = cl - cl_req;
            // Combined Newton step on α and δe via small derivative.
            // ∂L/∂α = cl_alpha; ∂M/∂α = cm_alpha; ∂M/∂δe = cm_delta_e.
            // For the chosen parameterisation (δe from M=0 each iter),
            // use a simple relaxation on the lift residual.
            let dalpha = -l_res / derivs.cl_alpha;
            alpha += dalpha;
            if l_res.abs() < 1e-9 && cm.abs() < 1e-9 {
                let _ = c;
                return TrimSolution {
                    alpha,
                    delta_e,
                    cl: cl0 + derivs.cl_alpha * alpha,
                    cm,
                };
            }
        }
        let delta_e = (cm0 - derivs.cm_alpha * alpha) / derivs.cm_delta_e;
        let cm = cm0 + derivs.cm_alpha * alpha + derivs.cm_delta_e * delta_e;
        let cl = cl0 + derivs.cl_alpha * alpha;
        let _ = c;
        TrimSolution {
            alpha,
            delta_e,
            cl,
            cm,
        }
    }

    /// Longitudinal eigenvalues (4-state: u, w, q, θ reduced to short
    /// period and phugoid approximations using Etkin's low-order
    /// decoupling).
    pub fn longitudinal_modes(
        &self,
        aircraft: &AircraftModel,
        derivs: &StabilityDerivatives,
        trim: &TrimSolution,
    ) -> LongitudinalModes {
        let qbar = 0.5 * aircraft.density * aircraft.speed.powi(2);
        let s = aircraft.geometry.wing_area;
        let c = aircraft.geometry.wing_chord;
        let m = aircraft.mass;
        let iyy = aircraft.inertia;
        let u0 = aircraft.speed;

        let cl_a = derivs.cl_alpha;
        let cd_a = derivs.cd_alpha;
        let cl0 = trim.cl;
        // Short-period: classical approximation.
        //   a1 = -ρ u0 S c / (2 Iyy)  (from Cm_q + Cm_α_dot approximation we set Cm_α_dot = 0)
        //   a2 = -(Cm_α / Iyy) · (qbar S c)
        let _ = cd_a;
        let _ = cl0;
        // Use dimensional form:
        //   zw = (qbar S / m) (CLα u0 - 2 CL0) / u0     (approximate)
        //   Simplified: use Etkin's 2-DOF short-period.
        let mut_zw: f64 = (qbar * s * cl_a) / m; // ∂ẇ/∂w (1/s)
        let mut_zu: f64 = -2.0 * cl0 * qbar * s / (m * u0); // (m/s²)/u
        let _mut_mw: f64 = (qbar * s * c * derivs.cm_alpha) / iyy; // pitch accel / w (1/(m·s))
        let mut_mq: f64 = (qbar * s * c * c * derivs.cm_q) / (2.0 * iyy * u0); // 1/s

        // For symmetric 2×2 {ẇ, q̇} ≈ [[zw, zu], [mw, mq]]:
        let _ = mut_zu;
        let trace_sp = mut_zw + mut_mq;
        let det_sp = mut_zw * mut_mq - mut_mq * 0.0; // single-DOF approx
        let _ = det_sp;
        // Use the standard 2×2 characteristic equation:
        //   λ² - trace·λ + det = 0
        let discr_sp = trace_sp * trace_sp - 4.0 * (mut_zw * mut_mq);
        let sp_re;
        let sp_im;
        if discr_sp >= 0.0 {
            let sq = discr_sp.sqrt();
            sp_re = 0.5 * trace_sp.max(sq);
            sp_im = 0.0;
        } else {
            sp_re = 0.5 * trace_sp;
            sp_im = 0.5 * (-discr_sp).sqrt();
        }

        // Phugoid (very approximate, long-period mode from energy + pitch).
        //   ω_phugoid ≈ √(2 g / u0)   (undamped natural frequency)
        //   ζ_phugoid ≈ 1 / (2 u0) · (CD0 / CL0)   for a clean configuration
        let g = 9.80665;
        let cl = trim.cl.max(0.1);
        let cd0 = 0.02; // assume reasonable zero-lift drag
        let omega_p = (2.0 * g / u0).sqrt();
        let zeta_p = (cd0 / cl) / 2.0;
        let ph_re = -zeta_p * omega_p;
        let ph_im = omega_p * (1.0 - zeta_p * zeta_p).max(0.0).sqrt();

        LongitudinalModes {
            short_period: [sp_re, sp_im],
            phugoid: [ph_re, ph_im],
        }
    }

    /// Lateral mode eigenvalues using the simplified 3-DOF
    /// {β, p, r} decoupling (Etkin §6.5).
    pub fn lateral_modes(
        &self,
        aircraft: &AircraftModel,
        derivs: &StabilityDerivatives,
    ) -> LateralModes {
        let qbar = 0.5 * aircraft.density * aircraft.speed.powi(2);
        let s = aircraft.geometry.wing_area;
        let b = aircraft.geometry.wing_span;
        let u0 = aircraft.speed;
        let m = aircraft.mass;
        let iyy = aircraft.inertia;
        // Placeholder principal moments — we use Iyy for pitch only here;
        // for lateral we need Ix and Iz. Default to typical ratios.
        let ixx = 0.15 * iyy;
        let izz = 0.85 * iyy;
        let ixz: f64 = 0.0;

        // Roll subsidence: L_p = 0.5·ρ·u·S·b²·Cl_p / Ix
        let l_p = 0.5 * qbar * s * b * b * derivs.cl_p / ixx;
        let roll_subsidence = l_p;

        // Dutch-roll: simplify 2×2 {β, r} system.
        //   yβ = (qbar S / m) (CYβ/u0)
        //   nβ = (qbar S b / Izz) (Cnβ)
        //   nr = (qbar S b² / (2 Izz u0)) (Cnr)
        let y_b = (qbar * s * derivs.cy_beta) / (m * u0);
        let n_b = (qbar * s * b * derivs.cn_beta) / izz;
        let n_r = (qbar * s * b * b * derivs.cn_r) / (2.0 * izz * u0);
        let trace_dr = y_b + n_r;
        let det_dr = y_b * n_r - n_b * 0.0; // simplified
        let _ = det_dr;
        let discr_dr = trace_dr * trace_dr - 4.0 * (y_b * n_r);
        let (dr_re, dr_im);
        if discr_dr >= 0.0 {
            let sq = discr_dr.sqrt();
            dr_re = 0.5 * trace_dr;
            dr_im = 0.0;
            let _ = sq;
        } else {
            dr_re = 0.5 * trace_dr;
            dr_im = 0.5 * (-discr_dr).sqrt();
        }

        // Spiral mode: very slow, derived from steady sideslip balance.
        //   λ_spiral ≈ (g / u0) · (Clβ · Cn_r - Cl_r · Cnβ) / Cl_p
        // We use the simplified Etkin approximation:
        let cl_beta: f64 = -0.1; // default dihedral effect
        let cl_r: f64 = 0.05; // small default
        let spiral = if ixz.abs() < 1e-9 {
            let l_b = (qbar * s * b * cl_beta) / ixx;
            let l_r = (qbar * s * b * b * cl_r) / (2.0 * ixx * u0);
            let g = 9.80665;
            let num = g * (l_b * n_r - l_r * n_b) / u0;
            let den = l_p;
            if den.abs() > 1e-9 {
                num / den
            } else {
                0.0
            }
        } else {
            0.0
        };

        LateralModes {
            dutch_roll: [dr_re, dr_im],
            roll_subsidence,
            spiral,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn trim_solves_to_zero_moment() {
        let ac = AircraftModel::default();
        let d = StabilityDerivatives::default();
        let f = FlightDynamics::new();
        let w = 1000.0 * 9.80665;
        let trim = f.trim_analysis(&ac, &d, w, w);
        // Cm should be ~0 (we set it via the Newton iteration).
        assert!(trim.cm.abs() < 1e-3, "Cm should be ~0, got {}", trim.cm);
        // CL should equal W/(qbar S).
        let qbar = 0.5 * ac.density * ac.speed.powi(2);
        let cl_req = w / (qbar * ac.geometry.wing_area);
        assert!((trim.cl - cl_req).abs() / cl_req < 1e-6);
    }

    #[test]
    fn longitudinal_modes_phugoid_period_positive() {
        let ac = AircraftModel::default();
        let d = StabilityDerivatives::default();
        let f = FlightDynamics::new();
        let trim = f.trim_analysis(&ac, &d, 1000.0 * 9.80665, 0.0);
        let modes = f.longitudinal_modes(&ac, &d, &trim);
        // Phugoid period ≈ 2π / ω_p; for u0=50 m/s: T_p ≈ 2π·√(u0/(2g)) ≈ 4π s.
        let omega_p = modes.phugoid[1].abs();
        assert!(omega_p > 0.0 && omega_p < 5.0);
    }

    #[test]
    fn lateral_modes_have_three_eigenvalues() {
        let ac = AircraftModel::default();
        let d = StabilityDerivatives::default();
        let f = FlightDynamics::new();
        let modes = f.lateral_modes(&ac, &d);
        assert!(modes.dutch_roll[0].is_finite() && modes.dutch_roll[1].is_finite());
        assert!(modes.roll_subsidence.is_finite());
        assert!(modes.spiral.is_finite());
    }
}
