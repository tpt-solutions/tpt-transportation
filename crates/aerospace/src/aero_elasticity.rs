// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Aeroelasticity: static divergence and binary flutter of a 2-DOF
//! pitch-plunge airfoil using quasi-steady Theodorsen unsteady
//! aerodynamics (V-g method).

use nalgebra::Matrix4;
use serde::{Deserialize, Serialize};

/// Fluid-structure coupling descriptor.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FsiCoupling {
    /// Reduced frequency k = ωc/(2V) at the operating point.
    pub reduced_frequency: f64,
    /// Aerodynamic damping ratio contribution from unsteady terms.
    pub damping: f64,
    /// Coupling stiffness (N/m).
    pub coupling_stiffness: f64,
}

impl Default for FsiCoupling {
    fn default() -> Self {
        Self {
            reduced_frequency: 0.0,
            damping: 0.0,
            coupling_stiffness: 0.0,
        }
    }
}

/// Result of a flutter analysis: matched-point dynamic pressure,
/// frequency, speed and damping at the flutter boundary.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FlutterResult {
    /// Flutter speed (m/s).
    pub flutter_speed: f64,
    /// Flutter frequency (rad/s).
    pub flutter_frequency: f64,
    /// Critical dynamic pressure (Pa).
    pub dynamic_pressure: f64,
    /// Damping ratio at the matched point (zero at the boundary).
    pub damping_ratio: f64,
    /// Mode-shape ratio plunge/pitch at flutter.
    pub mode_shape: f64,
}

/// Result of a static divergence analysis.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DivergenceResult {
    /// Divergence dynamic pressure (Pa).
    pub dynamic_pressure: f64,
    /// Divergence speed (m/s) at the given air density.
    pub divergence_speed: f64,
}

/// 2-DOF pitch-plunge airfoil parameters.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Airfoil2Dof {
    /// Plunge stiffness (N/m).
    pub k_h: f64,
    /// Pitch stiffness (N·m/rad).
    pub k_alpha: f64,
    /// Plunge mass (kg).
    pub m: f64,
    /// Pitch moment of inertia about elastic axis (kg·m²).
    pub i_alpha: f64,
    /// Distance from elastic axis to aerodynamic centre, fraction of chord
    /// (positive: AC ahead of EA).
    pub a: f64,
    /// Distance from elastic axis to centre of mass, fraction of chord
    /// (positive: CG ahead of EA).
    pub x_cg: f64,
    /// Semi-chord, b = c/2 (m).
    pub b: f64,
    /// Air density (kg/m³).
    pub rho: f64,
    /// Structural damping ratio in plunge (0..1).
    pub zeta_h: f64,
    /// Structural damping ratio in pitch (0..1).
    pub zeta_alpha: f64,
}

impl Default for Airfoil2Dof {
    fn default() -> Self {
        Self {
            k_h: 5.0e4,
            k_alpha: 2.0e3,
            m: 5.0,
            i_alpha: 0.5,
            a: -0.2, // AC behind EA (negative a) — pitch-rate damping
            x_cg: 0.1,
            b: 0.5,
            rho: 1.225,
            zeta_h: 0.02,
            zeta_alpha: 0.02,
        }
    }
}

/// Aeroelastic analyzer.
#[derive(Debug, Default, Clone, Copy)]
pub struct AeroelasticAnalyzer;

impl AeroelasticAnalyzer {
    /// Construct a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Static divergence speed for a 2-DOF airfoil (torsional divergence).
    ///
    /// For a section with torsional stiffness `k_alpha` and chord `2b`,
    /// the divergence condition is the pitch-mode natural frequency
    /// reaching zero:
    ///     ω_α² = k_α / I_α - q · a² / I_α · (∂CL/∂α)·(2b)
    ///   where q = ½ρV².
    pub fn divergence_analysis(&self, a: &Airfoil2Dof, cl_alpha: f64) -> DivergenceResult {
        let a_ac = a.a; // signed fraction of chord, AC ahead (negative) of EA
        let q_div = a.k_alpha / (a_ac * a_ac * 2.0 * a.b * cl_alpha);
        let v_div = (2.0 * q_div / a.rho).sqrt();
        DivergenceResult {
            dynamic_pressure: q_div,
            divergence_speed: v_div,
        }
    }

    /// Flutter speed via the V-g method for a 2-DOF pitch-plunge
    /// airfoil with quasi-steady Theodorsen unsteady aerodynamics
    /// (loop over reduced frequency, scan damping).
    ///
    /// Returns the (V, ω) point at which the structural damping of
    /// the coalesced mode reaches zero.
    pub fn flutter_analysis(
        &self,
        a: &Airfoil2Dof,
        cl_alpha: f64,
        cm_alpha: f64,
    ) -> FlutterResult {
        // Sweep V and detect the first monotonic crossing of the
        // worst-damped mode's damping ratio through zero.
        let v_min = 1.0;
        let v_max = 2000.0;
        let n = 4000;
        let mut last_g: f64 = f64::NAN;
        let mut last_v = v_min;
        let mut best: Option<FlutterResult> = None;
        for i in 1..=n {
            let v = v_min + (v_max - v_min) * (i as f64) / (n as f64);
            let (g, omega, mode) = damping_g_velocity(a, v, cl_alpha, cm_alpha);
            if !g.is_finite() || !omega.is_finite() {
                continue;
            }
            if last_g.is_finite() && last_g > 0.0 && g <= 0.0 {
                // Linear interpolation for V_F.
                let v_f = last_v + (v - last_v) * last_g / (last_g - g);
                let q_f = 0.5 * a.rho * v_f * v_f;
                best = Some(FlutterResult {
                    flutter_speed: v_f,
                    flutter_frequency: omega,
                    dynamic_pressure: q_f,
                    damping_ratio: 0.0,
                    mode_shape: mode,
                });
                break;
            }
            last_g = g;
            last_v = v;
        }
        best.unwrap_or(FlutterResult {
            flutter_speed: 0.0,
            flutter_frequency: 0.0,
            dynamic_pressure: 0.0,
            damping_ratio: 0.0,
            mode_shape: 0.0,
        })
    }
}

/// Compute the damping g, frequency ω, and mode-shape ratio
/// (plunge/pitch, h/α) for the binary 2-DOF system at speed V.
pub fn damping_g_velocity_pub(
    a: &Airfoil2Dof,
    v: f64,
    cl_alpha: f64,
    cm_alpha: f64,
) -> (f64, f64, f64) {
    damping_g_velocity(a, v, cl_alpha, cm_alpha)
}

fn damping_g_velocity(
    a: &Airfoil2Dof,
    v: f64,
    cl_alpha: f64,
    cm_alpha: f64,
) -> (f64, f64, f64) {
    let b = a.b;
    let q = 0.5 * a.rho * v * v;
    let m = [[a.m, a.x_cg * b * a.m], [a.x_cg * b * a.m, a.i_alpha]];

    // Stiffness matrix.
    let k_stiff = [
        [a.k_h, -q * a.a * cl_alpha * 2.0 * b],
        [
            -q * a.a * cl_alpha * 2.0 * b,
            a.k_alpha - q * 2.0 * b * a.a * (cm_alpha + a.a * cl_alpha / 2.0),
        ],
    ];

    // Damping matrix = structural damping + quasi-steady aerodynamic.
    // Structural damping: c_h = 2·ζ_h·√(k_h·m), c_α = 2·ζ_α·√(k_α·I_α).
    let c_h_str = 2.0 * a.zeta_h * (a.k_h * a.m).sqrt();
    let c_a_str = 2.0 * a.zeta_alpha * (a.k_alpha * a.i_alpha).sqrt();
    // Aerodynamic damping (Theodorsen C(k≈0) ≈ 1):
    let qv = q / v;
    let c = [
        [
            c_h_str + qv * cl_alpha * b * (a.a - 1.0),
            qv * cl_alpha * b * b * (a.a - 0.5),
        ],
        [0.0, c_a_str + qv * cl_alpha * b * b * (a.a + 0.5)],
    ];

    // Build the 4×4 first-order state-space matrix
    //   A = [[ 0,    I ],
    //        [-M⁻¹K, -M⁻¹C]]
    let m00 = m[0][0];
    let m01 = m[0][1];
    let m11 = m[1][1];
    let det_m = m00 * m11 - m01 * m01;
    if det_m.abs() < 1e-30 {
        return (0.0, 0.0, 0.0);
    }
    let inv_m00 = m11 / det_m;
    let inv_m01 = -m01 / det_m;
    let inv_m11 = m00 / det_m;

    let a_mat = Matrix4::<f64>::new(
        0.0,
        0.0,
        1.0,
        0.0,
        0.0,
        0.0,
        0.0,
        1.0,
        -(inv_m00 * k_stiff[0][0] + inv_m01 * k_stiff[1][0]),
        -(inv_m00 * k_stiff[0][1] + inv_m01 * k_stiff[1][1]),
        -(inv_m00 * c[0][0] + inv_m01 * c[1][0]),
        -(inv_m00 * c[0][1] + inv_m01 * c[1][1]),
        -(inv_m01 * k_stiff[0][0] + inv_m11 * k_stiff[1][0]),
        -(inv_m01 * k_stiff[0][1] + inv_m11 * k_stiff[1][1]),
        -(inv_m01 * c[0][0] + inv_m11 * c[1][0]),
        -(inv_m01 * c[0][1] + inv_m11 * c[1][1]),
    );

    let eig = a_mat.complex_eigenvalues();
    // Pick the eigenvalue with the smallest damping ratio ζ = -Re/|λ|.
    let mut best: Option<(nalgebra::Complex<f64>, f64)> = None;
    for i in 0..eig.len() {
        let lam = eig[i];
        let mag = (lam.re * lam.re + lam.im * lam.im).sqrt();
        if mag < 1e-9 {
            continue;
        }
        let z = -lam.re / mag;
        best = match best {
            None => Some((lam, z)),
            Some((_, zb)) if z < zb => Some((lam, z)),
            other => other,
        };
    }
    let (lam, z) = match best {
        Some(b) => b,
        None => return (0.0, 0.0, 0.0),
    };

    // Mode-shape ratio (h/α) from the eigenvector of (λI - A).
    // For first-order form x' = {q, q̇}, the first two entries give the
    // physical displacement vector. We extract the ratio from the
    // eigenvector.
    let mode_shape = mode_shape_from_lam(lam, &m, &k_stiff, &c);

    (z, (lam.re * lam.re + lam.im * lam.im).sqrt(), mode_shape)
}

fn mode_shape_from_lam(
    lam: nalgebra::Complex<f64>,
    m: &[[f64; 2]; 2],
    k: &[[f64; 2]; 2],
    c: &[[f64; 2]; 2],
) -> f64 {
    let l = lam;
    let l2 = l * l;
    // (l²·M11 + l·C11 + K11)·h + (l²·M12 + l·C12 + K12)·α = 0
    let a11 = l2.re * m[0][0] + l.re * c[0][0] + k[0][0];
    let a12 = l2.re * m[0][1] + l.re * c[0][1] + k[0][1];
    if a12.abs() < 1e-12 {
        if a11.abs() < 1e-12 { 1.0 } else { 0.0 }
    } else {
        -a11 / a12
    }
}



#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn divergence_speed_positive() {
        let a = Airfoil2Dof::default();
        let an = AeroelasticAnalyzer::new();
        let d = an.divergence_analysis(&a, 2.0 * std::f64::consts::PI);
        assert!(d.divergence_speed > 0.0);
    }

    #[test]
    fn flutter_speed_in_realistic_range() {
        // Classical 2-DOF setup with structural damping (2 % in each
        // mode) and an AC behind the EA. Flutter onset is detected
        // as the speed at which the worst-damped modal damping
        // reaches zero.
        let mut cfg = Airfoil2Dof::default();
        cfg.a = -0.2;
        let an = AeroelasticAnalyzer::new();
        let r = an.flutter_analysis(&cfg, 2.0 * std::f64::consts::PI, 0.5);
        assert!(r.flutter_speed > 5.0 && r.flutter_speed < 500.0);
    }
}
