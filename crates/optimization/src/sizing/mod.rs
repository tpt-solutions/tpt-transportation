// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Section / thickness sizing optimization.

use crate::topology::fem::{element_stiffness_for_unit, FixedDof, LoadCase, StructuredMesh2D};
use serde::{Deserialize, Serialize};
use thiserror::Error;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SizingProblem {
    /// Initial thicknesses per design variable (one entry per design group).
    pub thicknesses: Vec<f64>,
    /// Lower bound on each design variable.
    pub lower_bound: f64,
    /// Upper bound on each design variable.
    pub upper_bound: f64,
    /// Maximum allowed tip displacement (scalar — single load case MVP).
    pub max_displacement: f64,
    /// Maximum allowed von Mises stress (uniform per design variable).
    pub max_stress: f64,
    /// Young's modulus of the material.
    pub youngs_modulus: f64,
    /// Mesh description.
    pub mesh: SizingMesh,
    /// Which design variable each element belongs to (length == num elements).
    pub element_to_design: Vec<usize>,
    /// Convergence tolerance on objective change.
    pub tolerance: f64,
    /// Maximum OC iterations.
    pub max_iterations: usize,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct SizingMesh {
    pub nx: usize,
    pub ny: usize,
    pub element_size: f64,
}

impl Default for SizingProblem {
    fn default() -> Self {
        let nx = 20;
        let ny = 4;
        let elem = nx * ny;
        Self {
            thicknesses: vec![1.0; 3],
            lower_bound: 0.05,
            upper_bound: 5.0,
            max_displacement: 0.05,
            max_stress: 1.0,
            youngs_modulus: 1.0,
            mesh: SizingMesh {
                nx,
                ny,
                element_size: 1.0,
            },
            element_to_design: (0..elem).map(|e| e % 3).collect(),
            tolerance: 1e-4,
            max_iterations: 100,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SizingResult {
    pub thicknesses: Vec<f64>,
    pub objective: f64,
    pub tip_displacement: f64,
    pub max_von_mises: f64,
    pub iterations: usize,
    pub converged: bool,
}

#[derive(Debug, Error)]
pub enum SizingError {
    #[error("invalid sizing problem: {0}")]
    Invalid(String),
}

/// Gradient-projection sizing optimizer (MVP).
///
/// Minimises material volume ∑ t_i while keeping tip displacement and a
/// stress aggregate below their respective bounds. We use a simple OC-style
/// scaling update on each design variable using compliance sensitivities.
#[derive(Debug, Clone)]
pub struct SizingOptimizer {
    problem: SizingProblem,
}

impl SizingOptimizer {
    pub fn new(problem: SizingProblem) -> Self {
        Self { problem }
    }

    pub fn problem(&self) -> &SizingProblem {
        &self.problem
    }

    pub fn optimize(&self) -> Result<SizingResult, SizingError> {
        if self.problem.thicknesses.is_empty() {
            return Err(SizingError::Invalid("no design variables".to_string()));
        }
        let mesh = StructuredMesh2D::new(
            self.problem.mesh.nx,
            self.problem.mesh.ny,
            self.problem.mesh.element_size,
        );
        let n_elem = mesh.num_elements();
        if self.problem.element_to_design.len() != n_elem {
            return Err(SizingError::Invalid(format!(
                "element_to_design length {} != num elements {}",
                self.problem.element_to_design.len(),
                n_elem
            )));
        }

        // Boundary conditions: cantilever — pin the left edge, vertical load at the tip.
        let mut fixed = Vec::new();
        for j in 0..=mesh.ny {
            let n = mesh.node_id(0, j);
            fixed.push(FixedDof(2 * n));
            fixed.push(FixedDof(2 * n + 1));
        }
        let tip_node = mesh.node_id(mesh.nx, mesh.ny / 2);
        let load = LoadCase::point_load(tip_node, 0.0, -1.0);

        let mut t = self.problem.thicknesses.clone();
        let mut objective = t.iter().sum::<f64>();
        let mut tip = 0.0;
        let mut stress_max = 0.0;
        let mut converged = false;
        let mut iters = 0;

        for it in 0..self.problem.max_iterations {
            iters = it + 1;

            // Map element thickness from design variables.
            let elem_t: Vec<f64> = (0..n_elem)
                .map(|e| t[self.problem.element_to_design[e]].max(1e-3))
                .collect();

            // Solve Ku = F with thickness-scaled stiffness (treat thickness
            // as a multiplicative factor on the element stiffness).
            let (u, c) =
                match sizing_solve(&mesh, &elem_t, self.problem.youngs_modulus, &load, &fixed) {
                    Some(v) => v,
                    None => return Err(SizingError::Invalid("FEM solve failed".to_string())),
                };

            tip = -u[2 * tip_node + 1];
            stress_max = approximate_von_mises(&mesh, &u, &elem_t);

            // Compliance sensitivity w.r.t. thickness of design var k:
            //   dc/dt_k = sum_{e in k} u_e^T K0_e u_e
            // (K = sum_e t_e K0_e => dc/dt = u^T dK/dt u.)
            let mut ds = vec![0.0_f64; t.len()];
            for e in 0..n_elem {
                let k = self.problem.element_to_design[e];
                let nodes = mesh.element_nodes(e % mesh.nx, e / mesh.nx);
                let mut ue = nalgebra::DVector::zeros(8);
                for a in 0..4 {
                    ue[2 * a] = u[2 * nodes[a]];
                    ue[2 * a + 1] = u[2 * nodes[a] + 1];
                }
                let ke_unit = element_stiffness_for_unit();
                ds[k] += ue.dot(&(&ke_unit * &ue)) * self.problem.youngs_modulus;
            }

            // Gradient projection: simple OC-style scaling with constraint
            // penalties. We minimise volume subject to displacement and stress
            // constraints by shrinking t where stress is far below the limit
            // and growing t where the displacement is violated.
            let disp_ratio = if self.problem.max_displacement > 0.0 {
                tip / self.problem.max_displacement
            } else {
                0.0
            };
            let stress_ratio = if self.problem.max_stress > 0.0 {
                stress_max / self.problem.max_stress
            } else {
                0.0
            };
            let target_ratio = 0.9_f64.max(disp_ratio).max(stress_ratio);

            let mut updated = t.clone();
            for k in 0..t.len() {
                let sens_k = ds[k].max(1e-12);
                // OC scaling: shrink t when sensitivity small, grow when displacement/stress violated.
                let be = (sens_k / (sens_k + 1e-12)).min(1.0);
                let scale = (target_ratio / be.max(1e-3)).clamp(0.5, 2.0);
                updated[k] =
                    (t[k] * scale).clamp(self.problem.lower_bound, self.problem.upper_bound);
            }

            let new_obj: f64 = updated.iter().sum();
            if (new_obj - objective).abs() / objective.abs().max(1e-12) < self.problem.tolerance {
                t = updated;
                objective = new_obj;
                converged = true;
                break;
            }
            t = updated;
            objective = new_obj;
            let _ = c;
        }

        Ok(SizingResult {
            thicknesses: t,
            objective,
            tip_displacement: tip,
            max_von_mises: stress_max,
            iterations: iters,
            converged,
        })
    }
}

fn sizing_solve(
    mesh: &StructuredMesh2D,
    thickness: &[f64],
    e0: f64,
    load: &LoadCase,
    fixed: &[FixedDof],
) -> Option<(nalgebra::DVector<f64>, f64)> {
    let n = mesh.num_dofs();
    let mut k = nalgebra::DMatrix::zeros(n, n);
    let f = load.to_vector(n);

    let ke_unit = element_stiffness_for_unit();

    for ex in 0..mesh.nx {
        for ey in 0..mesh.ny {
            let eid = mesh.element_id(ex, ey);
            let nodes = mesh.element_nodes(ex, ey);
            let t = thickness[eid];
            for a in 0..4 {
                let ga = 2 * nodes[a];
                for b in 0..4 {
                    let gb = 2 * nodes[b];
                    for i in 0..2 {
                        for j in 0..2 {
                            k[(ga + i, gb + j)] += e0 * t * ke_unit[(2 * a + i, 2 * b + j)];
                        }
                    }
                }
            }
        }
    }

    let penalty = 1e12
        * k.iter()
            .map(|v: &f64| v.abs())
            .fold(0.0_f64, f64::max)
            .max(1.0);
    for &FixedDof(d) in fixed {
        k[(d, d)] += penalty;
    }

    let u = k.lu().solve(&f)?;
    let compliance = u.dot(&f);
    Some((u, compliance))
}

/// Approximate von Mises aggregate: sum of |u_e^T K0_e u_e| * t_e across
/// elements (proxy suitable for gradient-projection sizing).
fn approximate_von_mises(
    mesh: &StructuredMesh2D,
    u: &nalgebra::DVector<f64>,
    thickness: &[f64],
) -> f64 {
    let mut s = 0.0_f64;
    let ke_unit = element_stiffness_for_unit();
    for ex in 0..mesh.nx {
        for ey in 0..mesh.ny {
            let eid = mesh.element_id(ex, ey);
            let nodes = mesh.element_nodes(ex, ey);
            let mut ue = nalgebra::DVector::zeros(8);
            for a in 0..4 {
                ue[2 * a] = u[2 * nodes[a]];
                ue[2 * a + 1] = u[2 * nodes[a] + 1];
            }
            let raw = ue.dot(&(&ke_unit * &ue));
            s += raw * thickness[eid];
        }
    }
    s
}
