// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Explicit central-difference dynamics with element erosion.
//!
//! MVP scope:
//! * 3D `Hex8` lumped-mass central-difference integration.
//! * Constant material per mesh.
//! * Element erosion when effective (von Mises) stress exceeds a limit.
//! * [`EnergyBalance`] updated at every step.

use nalgebra::DMatrix;
use serde::{Deserialize, Serialize};

use crate::{
    fem::{ElementShape, Material, Mesh},
    StructuralError, StructuralResult,
};

/// Initial conditions for an explicit run: prescribed displacements,
/// velocities, and accelerations for every node.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct InitialConditions {
    /// Per-node displacement vector (length = `3 * n_nodes`).
    pub displacements: Vec<f64>,
    /// Per-node velocity vector (length = `3 * n_nodes`).
    pub velocities: Vec<f64>,
    /// Per-node acceleration vector (length = `3 * n_nodes`).
    pub accelerations: Vec<f64>,
}

impl InitialConditions {
    /// Construct a zeroed-out initial-condition vector for the given mesh.
    pub fn zeros(mesh: &Mesh) -> Self {
        let n = mesh.nodes.len() * 3;
        Self {
            displacements: vec![0.0; n],
            velocities: vec![0.0; n],
            accelerations: vec![0.0; n],
        }
    }
}

/// Per-step energy bookkeeping.
#[derive(Debug, Clone, Copy, Default, Serialize, Deserialize)]
pub struct EnergyBalance {
    /// Total kinetic energy `0.5 * v^T M v`.
    pub kinetic: f64,
    /// Internal (strain) energy `0.5 * u^T K u`.
    pub internal: f64,
    /// Energy dissipated by contact (penalty work).
    pub contact: f64,
    /// Artificial energy injected by hourglass stabilisation.
    pub hourglass: f64,
    /// Sum of all four components.
    pub total: f64,
}

impl EnergyBalance {
    /// Recompute [`total`](Self::total) from the components.
    pub fn recompute_total(&mut self) {
        self.total = self.kinetic + self.internal + self.contact + self.hourglass;
    }
}

/// Final result of an explicit solve.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ExplicitResult {
    /// Final nodal displacements.
    pub displacements: Vec<f64>,
    /// Final nodal velocities.
    pub velocities: Vec<f64>,
    /// Final nodal accelerations (supporting occupant/peak-g feedback).
    pub accelerations: Vec<f64>,
    /// Time-step size used (`dt_crit * safety`).
    pub dt: f64,
    /// Element IDs that were eroded during the run.
    pub eroded_elements: Vec<usize>,
    /// Per-step energy balances.
    pub energy_history: Vec<EnergyBalance>,
}

/// Explicit central-difference solver.
#[derive(Debug, Clone, Copy)]
pub struct ExplicitSolver {
    /// Safety factor applied to `dt_crit` (default 0.9).
    pub safety_factor: f64,
    /// Stress threshold above which an element is eroded.
    pub erosion_limit: f64,
    /// Number of integration steps.
    pub n_steps: usize,
}

impl Default for ExplicitSolver {
    fn default() -> Self {
        Self {
            safety_factor: 0.9,
            erosion_limit: f64::INFINITY,
            n_steps: 1,
        }
    }
}

impl ExplicitSolver {
    /// Construct an explicit solver with the default parameters.
    pub fn new() -> Self {
        Self::default()
    }

    /// Compute the critical time-step size for the mesh.
    ///
    /// `dt_crit = min(L_e) / sqrt(E / rho)` — a conservative 3D CFL bound
    /// for an isotropic material.
    pub fn critical_dt(mesh: &Mesh, material: &Material) -> StructuralResult<f64> {
        let wave_speed_sq = material.e / material.rho.max(1.0e-30);
        if !wave_speed_sq.is_finite() || wave_speed_sq <= 0.0 {
            return Err(StructuralError::Invalid {
                message: "non-positive wave speed".into(),
            });
        }
        let mut l_min = f64::INFINITY;
        for element in &mesh.elements {
            if element.element_type != ElementShape::Hex8 {
                return Err(StructuralError::UnsupportedElement {
                    element_type: element.element_type,
                    dim: 3,
                });
            }
            let xs: [[f64; 3]; 8] = std::array::from_fn(|i| {
                let n = &mesh.nodes[element.conn[i]];
                [n.x[0], n.x[1], n.x[2]]
            });
            for a in 0..4 {
                for b in (a + 1)..4 {
                    let dx = xs[a][0] - xs[b][0];
                    let dy = xs[a][1] - xs[b][1];
                    let dz = xs[a][2] - xs[b][2];
                    let l = (dx * dx + dy * dy + dz * dz).sqrt();
                    if l > 0.0 && l < l_min {
                        l_min = l;
                    }
                }
            }
        }
        if !l_min.is_finite() {
            return Err(StructuralError::Invalid {
                message: "could not compute minimum element length".into(),
            });
        }
        Ok(l_min / wave_speed_sq.sqrt())
    }

    /// Run the explicit solver.
    pub fn solve(
        &self,
        mesh: &Mesh,
        material: &Material,
        ics: &InitialConditions,
    ) -> StructuralResult<ExplicitResult> {
        let dt_crit = Self::critical_dt(mesh, material)?;
        let dt = dt_crit * self.safety_factor;

        // Lumped mass matrix (diagonal, in DOF order).
        let (m, _m_consistent) = lumped_mass(mesh, material)?;
        let ndof = m.len();

        // Stiffness (assembled once).
        let k = stiffness(mesh, material)?;

        let mut u = ics.displacements.clone();
        let mut v = ics.velocities.clone();
        let mut a = ics.accelerations.clone();
        let mut eroded = Vec::new();
        let mut history = Vec::with_capacity(self.n_steps);

        for _ in 0..self.n_steps {
            // a = M^{-1} (F_ext - F_int); F_ext = 0, F_int = K u
            for i in 0..ndof {
                let mut f_int = 0.0;
                for j in 0..ndof {
                    f_int += k[(i, j)] * u[j];
                }
                a[i] = -f_int / m[i];
            }

            // Half-step velocity update + full displacement update.
            for i in 0..ndof {
                v[i] += 0.5 * dt * a[i];
                u[i] += dt * v[i];
            }

            // Recompute accelerations at the new state.
            for i in 0..ndof {
                let mut f_int = 0.0;
                for j in 0..ndof {
                    f_int += k[(i, j)] * u[j];
                }
                a[i] = -f_int / m[i];
            }

            // Final half-step velocity update.
            for i in 0..ndof {
                v[i] += 0.5 * dt * a[i];
            }

            // Element erosion.
            let mut to_erode = Vec::new();
            for element in &mesh.elements {
                if eroded.contains(&element.id) {
                    continue;
                }
                let vm = element_von_mises(mesh, element, material, &u)?;
                if vm > self.erosion_limit {
                    to_erode.push(element.id);
                }
            }
            for eid in &to_erode {
                eroded.push(*eid);
            }

            // Energy balance.
            let mut balance = EnergyBalance::default();
            let mut kinetic = 0.0;
            for i in 0..ndof {
                kinetic += 0.5 * m[i] * v[i] * v[i];
            }
            balance.kinetic = kinetic;
            let mut internal = 0.0;
            for i in 0..ndof {
                let mut s = 0.0;
                for j in 0..ndof {
                    s += k[(i, j)] * u[j];
                }
                internal += 0.5 * u[i] * s;
            }
            balance.internal = internal;
            balance.recompute_total();
            history.push(balance);
        }

        Ok(ExplicitResult {
            displacements: u,
            velocities: v,
            accelerations: a,
            dt,
            eroded_elements: eroded,
            energy_history: history,
        })
    }
}

// ---------------------------------------------------------------------------
// Mass + stiffness (mirroring `fem` but specialised for Hex8 only)
// ---------------------------------------------------------------------------

fn lumped_mass(mesh: &Mesh, mat: &Material) -> StructuralResult<(Vec<f64>, DMatrix<f64>)> {
    let n_nodes = mesh.nodes.len();
    let mut m = vec![0.0; 3 * n_nodes];
    let m_consistent = DMatrix::<f64>::zeros(3 * n_nodes, 3 * n_nodes);
    for element in &mesh.elements {
        if element.element_type != ElementShape::Hex8 {
            return Err(StructuralError::UnsupportedElement {
                element_type: element.element_type,
                dim: 3,
            });
        }
        let xs: [[f64; 3]; 8] = std::array::from_fn(|i| {
            let n = &mesh.nodes[element.conn[i]];
            [n.x[0], n.x[1], n.x[2]]
        });
        let mut vol = 0.0;
        let g = 0.5773502691896257_f64;
        for &(xi, eta, zeta) in &[
            (-g, -g, -g),
            (g, -g, -g),
            (g, g, -g),
            (-g, g, -g),
            (-g, -g, g),
            (g, -g, g),
            (g, g, g),
            (-g, g, g),
        ] {
            let (_, dn) = hex8_shape(xi, eta, zeta);
            let mut j = [[0.0; 3]; 3];
            for a in 0..8 {
                for i in 0..3 {
                    for k in 0..3 {
                        j[i][k] += dn[a][k] * xs[a][i];
                    }
                }
            }
            let det = mat3_det(&j);
            vol += det.abs();
        }
        let total = vol * mat.rho;
        let nodal = total / 8.0;
        for &i in &element.conn {
            for c in 0..3 {
                m[i * 3 + c] += nodal;
            }
        }
        let _ = m_consistent;
    }
    Ok((m, m_consistent))
}

fn stiffness(mesh: &Mesh, mat: &Material) -> StructuralResult<DMatrix<f64>> {
    let ndof = mesh.nodes.len() * 3;
    let mut k = DMatrix::<f64>::zeros(ndof, ndof);
    for element in &mesh.elements {
        if element.element_type != ElementShape::Hex8 {
            return Err(StructuralError::UnsupportedElement {
                element_type: element.element_type,
                dim: 3,
            });
        }
        let ke = crate::fem::hex8_stiffness_pub(mesh, element, mat)?;
        for (a, &i) in element.conn.iter().enumerate() {
            for (b, &j) in element.conn.iter().enumerate() {
                for c in 0..3 {
                    for d in 0..3 {
                        let row = i * 3 + c;
                        let col = j * 3 + d;
                        k[(row, col)] += ke[(a * 3 + c, b * 3 + d)];
                    }
                }
            }
        }
    }
    Ok(k)
}

// Hex8 shape + derivatives (duplicate of the FEM-side routine so the
// `explicit` module can stand on its own).
fn hex8_shape(xi: f64, eta: f64, zeta: f64) -> ([f64; 8], [[f64; 3]; 8]) {
    let cx = [-1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0, -1.0];
    let cy = [-1.0, -1.0, 1.0, 1.0, -1.0, -1.0, 1.0, 1.0];
    let cz = [-1.0, -1.0, -1.0, -1.0, 1.0, 1.0, 1.0, 1.0];
    let mut n = [0.0; 8];
    let mut dn = [[0.0; 3]; 8];
    for a in 0..8 {
        let lx = 1.0 + cx[a] * xi;
        let ly = 1.0 + cy[a] * eta;
        let lz = 1.0 + cz[a] * zeta;
        n[a] = 0.125 * lx * ly * lz;
        dn[a][0] = 0.125 * cx[a] * ly * lz;
        dn[a][1] = 0.125 * cy[a] * lx * lz;
        dn[a][2] = 0.125 * cz[a] * lx * ly;
    }
    (n, dn)
}

fn mat3_det(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn element_von_mises(
    mesh: &Mesh,
    element: &crate::fem::Element,
    mat: &Material,
    u: &[f64],
) -> StructuralResult<f64> {
    let xs: [[f64; 3]; 8] = std::array::from_fn(|i| {
        let n = &mesh.nodes[element.conn[i]];
        [n.x[0], n.x[1], n.x[2]]
    });
    let ue: [f64; 24] = std::array::from_fn(|i| {
        let node = element.conn[i / 3];
        u[node * 3 + (i % 3)]
    });

    let e = mat.e;
    let nu = mat.nu;
    let lam = e * nu / ((1.0 + nu) * (1.0 - 2.0 * nu));
    let mu = e / (2.0 * (1.0 + nu));
    let mut d = [[0.0; 6]; 6];
    for (i, row) in d.iter_mut().enumerate().take(3) {
        for val in row.iter_mut().take(3) {
            *val = lam;
        }
        row[i] = lam + 2.0 * mu;
    }
    d[3][3] = mu;
    d[4][4] = mu;
    d[5][5] = mu;

    let g = 0.5773502691896257_f64;
    let mut avg = [0.0; 6];
    for &(xi, eta, zeta) in &[
        (-g, -g, -g),
        (g, -g, -g),
        (g, g, -g),
        (-g, g, -g),
        (-g, -g, g),
        (g, -g, g),
        (g, g, g),
        (-g, g, g),
    ] {
        let (_, dn) = hex8_shape(xi, eta, zeta);
        let mut j = [[0.0; 3]; 3];
        for a in 0..8 {
            for i in 0..3 {
                for k in 0..3 {
                    j[i][k] += dn[a][k] * xs[a][i];
                }
            }
        }
        let det = mat3_det(&j);
        let inv = 1.0 / det;
        let jinv = mat3_inv(&j, inv);
        let mut b = [[0.0; 24]; 6];
        for a in 0..8 {
            let gx = jinv[0][0] * dn[a][0] + jinv[0][1] * dn[a][1] + jinv[0][2] * dn[a][2];
            let gy = jinv[1][0] * dn[a][0] + jinv[1][1] * dn[a][1] + jinv[1][2] * dn[a][2];
            let gz = jinv[2][0] * dn[a][0] + jinv[2][1] * dn[a][1] + jinv[2][2] * dn[a][2];
            b[0][a * 3] = gx;
            b[1][a * 3 + 1] = gy;
            b[2][a * 3 + 2] = gz;
            b[3][a * 3] = gy;
            b[3][a * 3 + 1] = gx;
            b[4][a * 3 + 1] = gz;
            b[4][a * 3 + 2] = gy;
            b[5][a * 3] = gz;
            b[5][a * 3 + 2] = gx;
        }
        let mut strain = [0.0; 6];
        for i in 0..6 {
            for k in 0..24 {
                strain[i] += b[i][k] * ue[k];
            }
        }
        for i in 0..6 {
            for k in 0..6 {
                avg[i] += d[i][k] * strain[k];
            }
        }
    }
    for s in &mut avg {
        *s /= 8.0;
    }
    let vm = ((avg[0] - avg[1]).powi(2)
        + (avg[1] - avg[2]).powi(2)
        + (avg[2] - avg[0]).powi(2)
        + 6.0 * (avg[3] * avg[3] + avg[4] * avg[4] + avg[5] * avg[5]))
        .sqrt()
        * 0.5;
    Ok(vm)
}

fn mat3_inv(m: &[[f64; 3]; 3], inv: f64) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    out[0][0] = (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv;
    out[0][1] = (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv;
    out[0][2] = (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv;
    out[1][0] = (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv;
    out[1][1] = (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv;
    out[1][2] = (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv;
    out[2][0] = (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv;
    out[2][1] = (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv;
    out[2][2] = (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv;
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fem::{ElementShape, Mesh};

    fn build_one_bar() -> (Mesh, Material) {
        let mut mesh = Mesh::new();
        let n0 = mesh.add_node([0.0, 0.0, 0.0]);
        let n1 = mesh.add_node([0.1, 0.0, 0.0]);
        let n2 = mesh.add_node([0.1, 0.05, 0.0]);
        let n3 = mesh.add_node([0.0, 0.05, 0.0]);
        let n4 = mesh.add_node([0.0, 0.0, 0.1]);
        let n5 = mesh.add_node([0.1, 0.0, 0.1]);
        let n6 = mesh.add_node([0.1, 0.05, 0.1]);
        let n7 = mesh.add_node([0.0, 0.05, 0.1]);
        mesh.add_element(vec![n0, n1, n2, n3, n4, n5, n6, n7], ElementShape::Hex8);
        let mat = Material::new(1.0e7, 0.3, 1.0, 1000.0);
        (mesh, mat)
    }

    #[test]
    fn critical_dt_is_positive() {
        let (mesh, mat) = build_one_bar();
        let dt = ExplicitSolver::critical_dt(&mesh, &mat).unwrap();
        assert!(dt > 0.0 && dt.is_finite());
    }

    #[test]
    fn one_bar_energy_conservation() {
        let (mesh, mat) = build_one_bar();
        let mut ics = InitialConditions::zeros(&mesh);
        // Give ALL nodes the same uniform +x velocity — this is a rigid
        // body translation, so internal strain energy must remain zero and
        // kinetic energy must be exactly conserved.
        let v0 = 1.0;
        for i in 0..mesh.nodes.len() {
            ics.velocities[i * 3] = v0;
        }
        let total_mass = mat.rho * 0.1 * 0.05 * 0.1;
        let expected_ke = 0.5 * total_mass * v0 * v0;

        let mut solver = ExplicitSolver::new();
        solver.n_steps = 2;
        let result = solver.solve(&mesh, &mat, &ics).unwrap();
        let balance = result.energy_history.last().unwrap();
        eprintln!(
            "step 2: KE={}, internal={}, total={}",
            balance.kinetic, balance.internal, balance.total
        );
        for (i, b) in result.energy_history.iter().enumerate().take(5) {
            eprintln!(
                "step {}: KE={}, internal={}, total={}",
                i, b.kinetic, b.internal, b.total
            );
        }
        let rel_ke = (balance.kinetic - expected_ke).abs() / expected_ke;
        let rel_internal = balance.internal.abs() / expected_ke;
        assert!(
            rel_ke < 0.01,
            "KE drift: ke={}, expected={}, rel={}",
            balance.kinetic,
            expected_ke,
            rel_ke
        );
        assert!(
            rel_internal < 0.01,
            "Internal energy should remain ~0, got {}",
            balance.internal
        );
        let total_initial = expected_ke;
        let total_final = balance.total;
        let rel_total = (total_final - total_initial).abs() / total_initial;
        assert!(
            rel_total < 0.01,
            "Total energy drift: {} vs {} (rel {})",
            total_final,
            total_initial,
            rel_total
        );
    }

    #[test]
    fn unsupported_element_type_errors() {
        let mut mesh = Mesh::new();
        let n0 = mesh.add_node([0.0, 0.0, 0.0]);
        let n1 = mesh.add_node([1.0, 0.0, 0.0]);
        let n2 = mesh.add_node([1.0, 1.0, 0.0]);
        let n3 = mesh.add_node([0.0, 1.0, 0.0]);
        mesh.add_element(vec![n0, n1, n2, n3], ElementShape::Quad4);
        let mat = Material::new(1.0e7, 0.3, 1.0, 1000.0);
        let res = ExplicitSolver::critical_dt(&mesh, &mat);
        assert!(matches!(
            res,
            Err(StructuralError::UnsupportedElement { .. })
        ));
    }

    #[test]
    fn erosion_removes_overstressed_element() {
        let (mesh, mat) = build_one_bar();
        let mut ics = InitialConditions::zeros(&mesh);
        // Stretch the bar massively so its von Mises is huge.
        ics.displacements[3] = 100.0;
        ics.displacements[6] = 100.0;
        ics.displacements[15] = 100.0;
        ics.displacements[18] = 100.0;
        let mut solver = ExplicitSolver::new();
        solver.n_steps = 1;
        solver.erosion_limit = 1.0;
        let result = solver.solve(&mesh, &mat, &ics).unwrap();
        assert_eq!(result.eroded_elements.len(), 1);
    }
}
