// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Lightweight 1D incompressible steady RANS solver used as a
//! duct/pipe-network momentum balance primitive.  It is intentionally
//! simple: a linear pressure drop across cells with viscous loss
//! coefficients and an optional thin-airfoil post-processing step used
//! to derive aerodynamic forces from a stream-wise velocity field.

use serde::{Deserialize, Serialize};

use crate::FluidProperties;

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum TurbulenceModel {
    Laminar,
    SpalartAllmaras,
    KOmegaSST,
    KEpsilon,
    LES,
}

/// Boundary condition applied at the inlet / outlet / wall of the
/// 1D duct array.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum CfdBC {
    InletVelocity { velocity: f64 },
    InletMassFlow { mass_flow: f64 },
    OutletPressure { pressure: f64 },
    Wall,
    Symmetry,
    FarField,
}

/// A single cell in the 1D duct array.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DuctCell {
    pub area: f64,
    pub velocity: f64,
    pub pressure: f64,
    /// Total loss coefficient (viscous + form) used to evaluate
    /// the viscous drop contribution for this cell.
    pub loss_coefficient: f64,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CfdResult {
    pub velocity_field: Vec<f64>,
    pub pressure_field: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AerodynamicForces {
    pub lift: f64,
    pub drag: f64,
    /// Pitching moment about the quarter-chord (positive nose-up).
    pub moment: f64,
}

/// 1D incompressible steady momentum balance across a duct array.
///
/// For every cell `i` the pressure drop is given by
///   Δp_i = K_i * 0.5 * ρ * V_i^2
/// where `K_i = loss_coefficient_i`.  The solver enforces
/// continuity by propagating the inlet velocity through every cell
/// (constant mass flow) and accumulates the pressure drop.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct IncompressibleSteadyRans {
    pub fluid: FluidProperties,
}

impl Default for IncompressibleSteadyRans {
    fn default() -> Self {
        Self {
            fluid: FluidProperties::default(),
        }
    }
}

impl IncompressibleSteadyRans {
    pub fn new(fluid: FluidProperties) -> Self {
        Self { fluid }
    }

    /// Run the 1D momentum balance.
    ///
    /// `cells` describes the discretised duct (areas / velocities /
    /// loss coefficients).  The inlet cell velocity is taken from
    /// the boundary condition and propagated downstream; outlet
    /// pressure is applied at the last cell.  Returns per-cell
    /// velocity and pressure.
    pub fn solve(&self, cells: &[DuctCell], bc_inlet: CfdBC, bc_outlet: CfdBC) -> CfdResult {
        if cells.is_empty() {
            return CfdResult {
                velocity_field: Vec::new(),
                pressure_field: Vec::new(),
            };
        }

        let mut v = vec![0.0_f64; cells.len()];
        let mut p = vec![0.0_f64; cells.len()];

        // Resolve inlet velocity.
        let v_in = match bc_inlet {
            CfdBC::InletVelocity { velocity } => velocity,
            CfdBC::InletMassFlow { mass_flow } => {
                let area = cells[0].area.max(f64::MIN_POSITIVE);
                mass_flow / (self.fluid.density * area)
            }
            _ => cells[0].velocity,
        };
        v[0] = v_in;

        // Continuity (constant mass flow, incompressible) → velocity
        // scales with 1/area.
        for (i, cell) in cells.iter().enumerate().skip(1) {
            let a_prev = cells[i - 1].area.max(f64::MIN_POSITIVE);
            let a_cur = cell.area.max(f64::MIN_POSITIVE);
            v[i] = v[i - 1] * a_prev / a_cur;
        }

        // Pressure: walk downstream from the outlet pressure,
        // adding viscous drops.
        let p_out = match bc_outlet {
            CfdBC::OutletPressure { pressure } => pressure,
            _ => 0.0,
        };
        p[cells.len() - 1] = p_out;
        for i in (0..cells.len() - 1).rev() {
            let rho = self.fluid.density;
            let dp = 0.5 * rho * v[i].powi(2) * cells[i].loss_coefficient;
            p[i] = p[i + 1] + dp;
        }

        CfdResult {
            velocity_field: v,
            pressure_field: p,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TransportCfdSolver {
    pub model: TurbulenceModel,
    pub rans: IncompressibleSteadyRans,
}

impl Default for TransportCfdSolver {
    fn default() -> Self {
        Self {
            model: TurbulenceModel::Laminar,
            rans: IncompressibleSteadyRans::default(),
        }
    }
}

impl TransportCfdSolver {
    pub fn new(model: TurbulenceModel, fluid: FluidProperties) -> Self {
        Self {
            model,
            rans: IncompressibleSteadyRans::new(fluid),
        }
    }

    /// Run a 1D RANS pass over the duct cells.
    pub fn solve_duct(
        &self,
        cells: &[DuctCell],
        bc_inlet: CfdBC,
        bc_outlet: CfdBC,
    ) -> CfdResult {
        self.rans.solve(cells, bc_inlet, bc_outlet)
    }

    /// Thin-airfoil strip approximation over a chordwise distribution
    /// of local section `cl_section` and `cd_section` values
    /// (already non-dimensionalised).  The lift / drag are
    /// computed by trapezoidal integration across the span, and the
    /// pitching moment uses the section moment about the leading edge.
    pub fn aerodynamic_forces(
        &self,
        cl_sections: &[f64],
        cd_sections: &[f64],
        cm_sections: &[f64],
        dynamic_pressure: f64,
        reference_area: f64,
        reference_chord: f64,
    ) -> AerodynamicForces {
        let n = cl_sections.len().min(cd_sections.len()).min(cm_sections.len());
        if n < 2 {
            return AerodynamicForces {
                lift: 0.0,
                drag: 0.0,
                moment: 0.0,
            };
        }

        // Equal span-wise spacing in [0, 1] mapped onto reference
        // area; trapezoidal rule with `n` strips.
        let q = dynamic_pressure;
        let s = reference_area / (n as f64 - 1.0);
        let c = reference_chord;

        let mut lift = 0.0;
        let mut drag = 0.0;
        let mut moment = 0.0;
        for i in 0..(n - 1) {
            let cl_avg = 0.5 * (cl_sections[i] + cl_sections[i + 1]);
            let cd_avg = 0.5 * (cd_sections[i] + cd_sections[i + 1]);
            let cm_avg = 0.5 * (cm_sections[i] + cm_sections[i + 1]);
            lift += cl_avg * s;
            drag += cd_avg * s;
            moment += cm_avg * s * c;
        }

        AerodynamicForces {
            lift: lift * q,
            drag: drag * q,
            moment: moment * q,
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
    fn duct_solver_constant_area_pressure_rises_upstream() {
        let solver = TransportCfdSolver::default();
        let cells: Vec<DuctCell> = (0..5)
            .map(|_| DuctCell {
                area: 1.0,
                velocity: 0.0,
                pressure: 0.0,
                loss_coefficient: 0.1,
            })
            .collect();
        let r = solver.solve_duct(
            &cells,
            CfdBC::InletVelocity { velocity: 10.0 },
            CfdBC::OutletPressure { pressure: 0.0 },
        );
        assert_eq!(r.velocity_field.len(), 5);
        for &v in &r.velocity_field {
            assert!(approx_eq(v, 10.0, 1e-12));
        }
        // Pressure monotonically rises upstream (drops downstream) due
        // to viscous loss.
        for i in 1..r.pressure_field.len() {
            assert!(r.pressure_field[i - 1] >= r.pressure_field[i] - 1e-9);
        }
    }

    #[test]
    fn duct_solver_mass_flow_inlet_matches_velocity_inlet() {
        let rho = 1.225_f64;
        let area = 2.0_f64;
        let v = 5.0_f64;
        let mdot = rho * area * v;

        let solver = TransportCfdSolver::default();
        let cells: Vec<DuctCell> = (0..3)
            .map(|_| DuctCell {
                area,
                velocity: 0.0,
                pressure: 0.0,
                loss_coefficient: 0.0,
            })
            .collect();

        let r_vel = solver.solve_duct(
            &cells,
            CfdBC::InletVelocity { velocity: v },
            CfdBC::OutletPressure { pressure: 0.0 },
        );
        let r_mdot = solver.solve_duct(
            &cells,
            CfdBC::InletMassFlow { mass_flow: mdot },
            CfdBC::OutletPressure { pressure: 0.0 },
        );
        for i in 0..cells.len() {
            assert!(approx_eq(r_vel.velocity_field[i], r_mdot.velocity_field[i], 1e-12));
        }
    }

    #[test]
    fn aerodynamic_forces_alpha_zero_naca0012() {
        // Synthetic NACA 0012 thin-airfoil: at α = 0 cl is 0
        // (symmetric airfoil), section drag matches the documented
        // polar (~0.008).
        let n = 21;
        let alpha = 0.0_f64;
        let a0 = 2.0 * std::f64::consts::PI;
        // Section lift coefficient with zero camber-line offset for
        // the symmetric NACA 0012.
        let cl_section: Vec<f64> = (0..n).map(|_| a0 * alpha).collect();
        let cd0 = 0.008_f64;
        let cd_section: Vec<f64> = (0..n).map(|_| cd0).collect();
        let cm_section: Vec<f64> = (0..n).map(|_| 0.0).collect();

        let q = 0.5 * 1.225 * 30.0 * 30.0;
        let s = 1.0;
        let c = 1.0;
        let solver = TransportCfdSolver::default();
        let f = solver.aerodynamic_forces(&cl_section, &cd_section, &cm_section, q, s, c);

        // CL_global = CL_section (no sweep, 1g loading).
        let cl = f.lift / (q * s);
        let cd = f.drag / (q * s);
        let cm = f.moment / (q * s * c);

        assert!(cl.abs() < 1e-3, "CL = {cl}");
        assert!(approx_eq(cd, cd0, 1e-3), "CD = {cd}");
        assert!(cm.abs() < 1e-3, "Cm = {cm}");
    }
}
