// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Steady-state aerodynamic coefficient utilities operating on a
//! supplied airfoil table (cl / cd / cm vs α) or on analytic
//! thin-airfoil theory.  Stability derivatives are obtained by
//! central finite differences and drag buildup separates parasitic
//! from induced drag.

use serde::{Deserialize, Serialize};

use crate::AeroCoefficients;

/// Tabulated polar for a 2D airfoil section: angle of attack in
/// radians paired with section lift, drag, and pitching moment
/// coefficients.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AirfoilTable {
    pub alpha: Vec<f64>,
    pub cl: Vec<f64>,
    pub cd: Vec<f64>,
    pub cm: Vec<f64>,
}

impl AirfoilTable {
    pub fn new(alpha: Vec<f64>, cl: Vec<f64>, cd: Vec<f64>, cm: Vec<f64>) -> Self {
        Self { alpha, cl, cd, cm }
    }

    pub fn len(&self) -> usize {
        self.alpha.len()
    }

    pub fn is_empty(&self) -> bool {
        self.alpha.is_empty()
    }

    /// Linearly interpolate a column at the requested α.  Out-of-range
    /// queries clamp to the table endpoints.
    fn interp(column: &[f64], alpha: &[f64], query: f64) -> f64 {
        if column.is_empty() || alpha.is_empty() {
            return 0.0;
        }
        if query <= alpha[0] {
            return column[0];
        }
        if query >= alpha[alpha.len() - 1] {
            return column[column.len() - 1];
        }
        // Binary search.
        let mut lo = 0_usize;
        let mut hi = alpha.len() - 1;
        while hi - lo > 1 {
            let mid = (lo + hi) / 2;
            if alpha[mid] <= query {
                lo = mid;
            } else {
                hi = mid;
            }
        }
        let t = (query - alpha[lo]) / (alpha[hi] - alpha[lo]);
        column[lo] * (1.0 - t) + column[hi] * t
    }

    pub fn cl_at(&self, alpha: f64) -> f64 {
        Self::interp(&self.cl, &self.alpha, alpha)
    }
    pub fn cd_at(&self, alpha: f64) -> f64 {
        Self::interp(&self.cd, &self.alpha, alpha)
    }
    pub fn cm_at(&self, alpha: f64) -> f64 {
        Self::interp(&self.cm, &self.alpha, alpha)
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FlightCondition {
    pub velocity: f64,
    pub density: f64,
    pub alpha: f64,
    pub beta: f64,
}

impl FlightCondition {
    pub fn dynamic_pressure(&self) -> f64 {
        0.5 * self.density * self.velocity * self.velocity
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AerodynamicCoefficients {
    pub cl: f64,
    pub cd: f64,
    pub cm: f64,
}

impl From<AerodynamicCoefficients> for AeroCoefficients {
    fn from(c: AerodynamicCoefficients) -> Self {
        Self {
            lift_coefficient: c.cl,
            drag_coefficient: c.cd,
            moment_coefficient: c.cm,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StabilityDerivatives {
    /// ∂CL/∂α   (1/rad)
    pub cl_alpha: f64,
    /// ∂CD/∂α   (1/rad)
    pub cd_alpha: f64,
    /// ∂Cm/∂α   (1/rad)
    pub cm_alpha: f64,
    /// ∂CL/∂β   (1/rad)
    pub cl_beta: f64,
    /// ∂CD/∂β   (1/rad)
    pub cd_beta: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DragBuildup {
    /// Zero-lift parasite drag (skin friction + form) coefficient.
    pub cd0: f64,
    /// Span-efficiency-adjusted induced drag coefficient
    /// `cl^2 / (π · AR · e)`.
    pub cd_induced: f64,
    pub cd_total: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AerodynamicsAnalyzer {
    pub aspect_ratio: f64,
    pub oswald_efficiency: f64,
}

impl Default for AerodynamicsAnalyzer {
    fn default() -> Self {
        Self {
            aspect_ratio: 8.0,
            oswald_efficiency: 0.85,
        }
    }
}

impl AerodynamicsAnalyzer {
    pub fn new(aspect_ratio: f64, oswald_efficiency: f64) -> Self {
        Self {
            aspect_ratio,
            oswald_efficiency,
        }
    }

    /// Return the section (2D) aerodynamic coefficients at the
    /// supplied angle of attack.  If a table is supplied, the values
    /// are interpolated; otherwise the analytic thin-airfoil theory
    /// (cl = 2π·α, cd ≈ cd0, cm ≈ 0) is used with a small induced
    /// contribution to `cd` proportional to α².
    pub fn calculate_coefficients(
        &self,
        condition: FlightCondition,
        table: Option<&AirfoilTable>,
        cd0: f64,
    ) -> AerodynamicCoefficients {
        let alpha = condition.alpha;
        let (cl, cd, cm) = if let Some(t) = table {
            (t.cl_at(alpha), t.cd_at(alpha), t.cm_at(alpha))
        } else {
            let cl = 2.0 * std::f64::consts::PI * alpha;
            let cm = 0.0;
            let cd = cd0 + 0.05 * alpha * alpha;
            (cl, cd, cm)
        };

        AerodynamicCoefficients { cl, cd, cm }
    }

    /// Central finite-difference stability derivatives.
    /// Uses a 1° step (in radians) for both α and β sweeps.
    pub fn stability_derivatives(
        &self,
        condition: FlightCondition,
        table: Option<&AirfoilTable>,
        cd0: f64,
    ) -> StabilityDerivatives {
        let eps = 1.0_f64.to_radians();

        let c_p = self.calculate_coefficients(
            FlightCondition {
                alpha: condition.alpha + eps,
                ..condition
            },
            table,
            cd0,
        );
        let c_m = self.calculate_coefficients(
            FlightCondition {
                alpha: condition.alpha - eps,
                ..condition
            },
            table,
            cd0,
        );
        let cl_alpha = (c_p.cl - c_m.cl) / (2.0 * eps);
        let cd_alpha = (c_p.cd - c_m.cd) / (2.0 * eps);
        let cm_alpha = (c_p.cm - c_m.cm) / (2.0 * eps);

        let c_bp = self.calculate_coefficients(
            FlightCondition {
                beta: condition.beta + eps,
                ..condition
            },
            table,
            cd0,
        );
        let c_bm = self.calculate_coefficients(
            FlightCondition {
                beta: condition.beta - eps,
                ..condition
            },
            table,
            cd0,
        );
        let cl_beta = (c_bp.cl - c_bm.cl) / (2.0 * eps);
        let cd_beta = (c_bp.cd - c_bm.cd) / (2.0 * eps);

        StabilityDerivatives {
            cl_alpha,
            cd_alpha,
            cm_alpha,
            cl_beta,
            cd_beta,
        }
    }

    /// Parasitic + induced drag buildup for a given lift
    /// coefficient, aspect ratio, and Oswald efficiency.
    pub fn drag_buildup(&self, cl: f64, cd0: f64) -> DragBuildup {
        let denom = std::f64::consts::PI * self.aspect_ratio * self.oswald_efficiency;
        let cd_i = if denom > 0.0 { cl * cl / denom } else { 0.0 };
        DragBuildup {
            cd0,
            cd_induced: cd_i,
            cd_total: cd0 + cd_i,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn airfoil_table_interpolation() {
        let alpha: Vec<f64> = (-5..=15).map(|d| (d as f64).to_radians()).collect();
        let cl: Vec<f64> = alpha
            .iter()
            .map(|a| 2.0 * std::f64::consts::PI * a)
            .collect();
        let cd: Vec<f64> = alpha.iter().map(|_| 0.01).collect();
        let cm: Vec<f64> = alpha.iter().map(|_| 0.0).collect();
        let table = AirfoilTable::new(alpha, cl, cd, cm);

        let q = 5.0_f64.to_radians();
        let expected = 2.0 * std::f64::consts::PI * q;
        assert!(approx_eq(table.cl_at(q), expected, 1e-9));
    }

    #[test]
    fn thin_airfoil_cl_at_alpha5() {
        let analyzer = AerodynamicsAnalyzer::default();
        let cond = FlightCondition {
            velocity: 30.0,
            density: 1.225,
            alpha: 5.0_f64.to_radians(),
            beta: 0.0,
        };
        let c = analyzer.calculate_coefficients(cond, None, 0.01);
        let expected = 2.0 * std::f64::consts::PI * 5.0_f64.to_radians();
        assert!(approx_eq(c.cl, expected, 1e-9));
        assert!(approx_eq(c.cm, 0.0, 1e-9));
        assert!(c.cd > 0.01);
    }

    #[test]
    fn stability_derivatives_match_analytic_cl_alpha() {
        let analyzer = AerodynamicsAnalyzer::default();
        let cond = FlightCondition {
            velocity: 30.0,
            density: 1.225,
            alpha: 3.0_f64.to_radians(),
            beta: 0.0,
        };
        let d = analyzer.stability_derivatives(cond, None, 0.01);
        assert!(approx_eq(d.cl_alpha, 2.0 * std::f64::consts::PI, 1e-2));
        assert!(approx_eq(d.cm_alpha, 0.0, 1e-6));
        // dCD/dα from thin-airfoil analytic form is 0.1·α.
        let expected_cd_alpha = 0.1 * cond.alpha;
        assert!(approx_eq(d.cd_alpha, expected_cd_alpha, 1e-3));
    }

    #[test]
    fn drag_buildup_sums_parasite_and_induced() {
        let analyzer = AerodynamicsAnalyzer::new(10.0, 0.9);
        let b = analyzer.drag_buildup(0.5, 0.02);
        let expected_i = 0.5 * 0.5 / (std::f64::consts::PI * 10.0 * 0.9);
        assert!(approx_eq(b.cd_induced, expected_i, 1e-12));
        assert!(approx_eq(b.cd_total, b.cd0 + b.cd_induced, 1e-12));
    }

    #[test]
    fn flight_condition_dynamic_pressure() {
        let cond = FlightCondition {
            velocity: 50.0,
            density: 1.225,
            alpha: 0.0,
            beta: 0.0,
        };
        assert!(approx_eq(
            cond.dynamic_pressure(),
            0.5 * 1.225 * 2500.0,
            1e-12
        ));
    }
}
