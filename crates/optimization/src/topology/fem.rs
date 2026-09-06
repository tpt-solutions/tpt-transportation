// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Minimal 2D structured-mesh plane-stress FEM compliance solver for SIMP.
//!
//! Bilinear quadrilateral (Q4) elements with 2 DOFs per node (ux, uy).
//! Designed to be small, allocation-light, and free of external FEM deps.

use nalgebra::{DMatrix, DVector};

/// Structured Cartesian mesh used by the SIMP topology optimizer.
#[derive(Debug, Clone)]
pub struct StructuredMesh2D {
    pub nx: usize,
    pub ny: usize,
    pub element_size: f64,
}

impl StructuredMesh2D {
    pub fn new(nx: usize, ny: usize, element_size: f64) -> Self {
        Self {
            nx,
            ny,
            element_size,
        }
    }

    #[inline]
    pub fn num_nodes(&self) -> usize {
        (self.nx + 1) * (self.ny + 1)
    }

    #[inline]
    pub fn num_elements(&self) -> usize {
        self.nx * self.ny
    }

    #[inline]
    pub fn num_dofs(&self) -> usize {
        self.num_nodes() * 2
    }

    /// Node id at (i, j) — i in 0..=nx, j in 0..=ny.
    #[inline]
    pub fn node_id(&self, i: usize, j: usize) -> usize {
        j * (self.nx + 1) + i
    }

    /// Element id at (ex, ey).
    #[inline]
    pub fn element_id(&self, ex: usize, ey: usize) -> usize {
        ey * self.nx + ex
    }

    /// Corner nodes (counter-clockwise) of element (ex, ey).
    #[inline]
    pub fn element_nodes(&self, ex: usize, ey: usize) -> [usize; 4] {
        let n0 = self.node_id(ex, ey);
        let n1 = self.node_id(ex + 1, ey);
        let n2 = self.node_id(ex + 1, ey + 1);
        let n3 = self.node_id(ex, ey + 1);
        [n0, n1, n2, n3]
    }
}

/// Fixed-DOF specification (e.g. clamped node).
#[derive(Debug, Clone, Copy)]
pub struct FixedDof(pub usize);

/// External nodal force vector in DOF order.
#[derive(Debug, Clone)]
pub struct LoadCase {
    pub forces: Vec<(usize, f64)>,
}

impl LoadCase {
    pub fn point_load(node: usize, fx: f64, fy: f64) -> Self {
        Self {
            forces: vec![(2 * node, fx), (2 * node + 1, fy)],
        }
    }

    pub fn to_vector(&self, n: usize) -> DVector<f64> {
        let mut f = DVector::zeros(n);
        for &(dof, val) in &self.forces {
            f[dof] += val;
        }
        f
    }
}

/// Element stiffness for a unit-square bilinear quad under plane stress,
/// using 2x2 Gauss integration. E_factor absorbs Young's modulus.
fn element_stiffness(e_factor: f64, nu: f64, h: f64) -> DMatrix<f64> {
    // Constitutive (plane stress) matrix.
    let c11 = e_factor / (1.0 - nu * nu);
    let c12 = c11 * nu;
    let c66 = e_factor / (2.0 * (1.0 + nu));

    let gauss = [(-1.0 / 3.0_f64.sqrt()), (1.0 / 3.0_f64.sqrt())];
    let mut ke = DMatrix::zeros(8, 8);
    let det_scale = h * h / 4.0; // Jacobian det for square of side h
    let half_h = h / 2.0;

    for &xi in &gauss {
        for &eta in &gauss {
            // Shape function derivatives w.r.t. (xi, eta) for a square element.
            // N_i = 1/4 (1 +- xi)(1 +- eta), mapped to physical via scale = h/2.
            let dndxi = [
                -(1.0 - eta) / 4.0,
                (1.0 - eta) / 4.0,
                (1.0 + eta) / 4.0,
                -(1.0 + eta) / 4.0,
            ];
            let dndeta = [
                -(1.0 - xi) / 4.0,
                -(1.0 + xi) / 4.0,
                (1.0 + xi) / 4.0,
                (1.0 - xi) / 4.0,
            ];

            // Jacobian = diag(half_h, half_h) -> Jinv = diag(2/h, 2/h).
            let mut b = DMatrix::zeros(3, 8);
            for i in 0..4 {
                let dx_dxi = dndxi[i] * 2.0 / h * half_h;
                let dx_deta = dndeta[i] * 2.0 / h * half_h;
                // For a square element the mapping is isotropic so this collapses
                // to the same numerical form, but keep general expression:
                let _ = (dx_dxi, dx_deta);
                let dnx = dndxi[i] * 2.0 / h;
                let dny = dndeta[i] * 2.0 / h;
                b[(0, 2 * i)] = dnx;
                b[(1, 2 * i + 1)] = dny;
                b[(2, 2 * i)] = dny;
                b[(2, 2 * i + 1)] = dnx;
            }
            // D matrix
            let d = DMatrix::from_row_slice(3, 3, &[c11, c12, 0.0, c12, c11, 0.0, 0.0, 0.0, c66]);
            ke += &(b.transpose() * d * b) * det_scale;
        }
    }
    ke
}

/// Assemble global stiffness matrix, apply density-dependent Young's modulus.
pub fn assemble_stiffness(
    mesh: &StructuredMesh2D,
    densities: &[f64],
    e0: f64,
    penal: f64,
) -> DMatrix<f64> {
    let n = mesh.num_dofs();
    let mut k = DMatrix::zeros(n, n);
    let nu = 0.3_f64;
    let h = mesh.element_size;
    // Pre-compute unit-stiffness for E = 1 reference.
    let ke_unit = element_stiffness(1.0, nu, h);

    for ex in 0..mesh.nx {
        for ey in 0..mesh.ny {
            let eid = mesh.element_id(ex, ey);
            let rho = densities[eid].clamp(1e-3, 1.0);
            let e = e0 * rho.powf(penal);
            let nodes = mesh.element_nodes(ex, ey);
            // Scatter 8x8 element matrix into global.
            for a in 0..4 {
                let ga = 2 * nodes[a];
                for b in 0..4 {
                    let gb = 2 * nodes[b];
                    for i in 0..2 {
                        for j in 0..2 {
                            let gi = ga + i;
                            let gj = gb + j;
                            k[(gi, gj)] += e * ke_unit[(2 * a + i, 2 * b + j)];
                        }
                    }
                }
            }
        }
    }
    k
}

/// Cached unit-stiffness element (E = 1) for sensitivity evaluation.
pub fn element_stiffness_for_unit() -> DMatrix<f64> {
    element_stiffness(1.0, 0.3, 1.0)
}

/// Solve Ku = F with simple penalty-regularised fixed DOFs.
pub fn solve(
    mesh: &StructuredMesh2D,
    densities: &[f64],
    e0: f64,
    penal: f64,
    load: &LoadCase,
    fixed: &[FixedDof],
) -> Option<(DVector<f64>, f64)> {
    let mut k = assemble_stiffness(mesh, densities, e0, penal);
    let f = load.to_vector(mesh.num_dofs());

    // Apply penalty on fixed DOFs.
    let penalty = 1e12 * k.iter().map(|v| v.abs()).fold(0.0_f64, f64::max).max(1.0);
    for &FixedDof(d) in fixed {
        k[(d, d)] += penalty;
    }

    let u = k.lu().solve(&f)?;
    let compliance = u.dot(&f);
    Some((u, compliance))
}
