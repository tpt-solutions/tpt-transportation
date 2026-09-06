// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Classical laminate theory and composite failure analysis.
//!
//! Provides:
//! - Reduced-stiffness computation and rotation of Q.
//! - Construction of the ABD stiffness matrix for a laminate.
//! - Mid-plane strain / curvature solve for a given load.
//! - Ply-level stress recovery and a family of failure criteria:
//!   max-stress, max-strain, Tsai-Hill, Tsai-Wu, Hashin, Puck, LaRC05.

use serde::{Deserialize, Serialize};

/// Material identifier; users can map this to a [`PlyMaterial`] table.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub struct MaterialId(pub u32);

/// A single orthotropic ply.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Ply {
    /// Material identification (use to look up a [`PlyMaterial`]).
    pub material_id: MaterialId,
    /// Fibre angle, degrees. Positive counter-clockwise from the x-axis.
    pub theta_deg: f64,
    /// Ply thickness (m). Must be > 0.
    pub thickness: f64,
}

impl Ply {
    /// Construct a new ply.
    pub fn new(material_id: MaterialId, theta_deg: f64, thickness: f64) -> Self {
        Self {
            material_id,
            theta_deg,
            thickness,
        }
    }
}

/// A stack of plies, indexed from bottom (k=0) to top.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CompositeLaminate {
    /// Ply stack, bottom to top.
    pub plies: Vec<Ply>,
}

impl CompositeLaminate {
    /// Build a new laminate from a ply stack.
    pub fn new(plies: Vec<Ply>) -> Self {
        Self { plies }
    }

    /// Total laminate thickness.
    pub fn total_thickness(&self) -> f64 {
        self.plies.iter().map(|p| p.thickness).sum()
    }

    /// Ply interface z-coordinates: returns n_plies+1 values, the
    /// bottom of ply 0 through the top of ply n-1.
    pub fn z_interfaces(&self) -> Vec<f64> {
        let half = self.total_thickness() / 2.0;
        let mut z = Vec::with_capacity(self.plies.len() + 1);
        let mut cur = -half;
        z.push(cur);
        for p in &self.plies {
            cur += p.thickness;
            z.push(cur);
        }
        z
    }
}

/// Material properties for one orthotropic ply.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlyMaterial {
    /// Longitudinal Young's modulus E1 (Pa).
    pub e1: f64,
    /// Transverse Young's modulus E2 (Pa).
    pub e2: f64,
    /// Major Poisson's ratio ν12.
    pub nu12: f64,
    /// In-plane shear modulus G12 (Pa).
    pub g12: f64,
    /// Longitudinal tensile strength Xt (Pa).
    pub xt: f64,
    /// Longitudinal compressive strength Xc (Pa).
    pub xc: f64,
    /// Transverse tensile strength Yt (Pa).
    pub yt: f64,
    /// Transverse compressive strength Yc (Pa).
    pub yc: f64,
    /// In-plane shear strength S12 (Pa).
    pub s12: f64,
}

impl PlyMaterial {
    /// Reduced stiffness component Q11.
    pub fn q11(&self) -> f64 {
        self.e1 / (1.0 - self.nu12 * self.nu21())
    }
    /// Reduced stiffness component Q22.
    pub fn q22(&self) -> f64 {
        self.e2 / (1.0 - self.nu12 * self.nu21())
    }
    /// Reduced stiffness component Q12.
    pub fn q12(&self) -> f64 {
        self.nu12 * self.e2 / (1.0 - self.nu12 * self.nu21())
    }
    /// Reduced stiffness Q66 = G12.
    pub fn q66(&self) -> f64 {
        self.g12
    }
    /// ν21 derived from orthotropic relation.
    pub fn nu21(&self) -> f64 {
        self.nu12 * self.e2 / self.e1
    }

    /// Full reduced stiffness in the material frame as [[Q11,Q12,0],[Q12,Q22,0],[0,0,Q66]].
    pub fn q_matrix(&self) -> [[f64; 3]; 3] {
        [
            [self.q11(), self.q12(), 0.0],
            [self.q12(), self.q22(), 0.0],
            [0.0, 0.0, self.q66()],
        ]
    }
}

/// ABD stiffness matrix.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ABDMatrix {
    /// Extensional stiffness A.
    pub a: [[f64; 3]; 3],
    /// Coupling stiffness B.
    pub b: [[f64; 3]; 3],
    /// Bending stiffness D.
    pub d: [[f64; 3]; 3],
}

impl ABDMatrix {
    fn zero() -> Self {
        Self {
            a: [[0.0; 3]; 3],
            b: [[0.0; 3]; 3],
            d: [[0.0; 3]; 3],
        }
    }
}

/// Per-ply stress result in material coordinates (1-2-3 = fibre-transverse-shear).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlyStress {
    /// Ply index (0 = bottom).
    pub ply_index: usize,
    /// σ_11 (Pa) — fibre direction.
    pub sigma_11: f64,
    /// σ_22 (Pa) — transverse to fibre.
    pub sigma_22: f64,
    /// τ_12 (Pa).
    pub tau_12: f64,
}

/// Result of a laminate analysis for an applied in-plane load.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct LaminateResult {
    /// Mid-plane strains {ε_x0, ε_y0, γ_xy0}.
    pub mid_plane_strains: [f64; 3],
    /// Curvatures {κ_x, κ_y, κ_xy} (1/m).
    pub curvatures: [f64; 3],
    /// Ply stresses in material coordinates, one entry per ply.
    pub ply_stresses: Vec<PlyStress>,
}

/// Apply the transformation T to a 3×3 stiffness matrix to rotate it
/// from material to laminate (global) axes. Q̄ = T · Q · Tᵀ + ... —
///
/// We use the standard plane-stress reduced-stiffness rotation
/// (Jones, "Mechanics of Composite Materials" §2.4) and the
/// transformation matrix T_rel = T_inv (so Q̄ = T_inv · Q · T_invᵀ
/// for the 3×3 reduced stiffness).
fn q_bar(q: &[[f64; 3]; 3], theta_deg: f64) -> [[f64; 3]; 3] {
    let c = theta_deg.to_radians().cos();
    let s = theta_deg.to_radians().sin();
    let c2 = c * c;
    let s2 = s * s;
    let c3 = c2 * c;
    let s3 = s2 * s;
    let c4 = c2 * c2;
    let s4 = s2 * s2;

    // [Qbar] = [T1] [Q] [T1]^T  for reduced stiffness.
    // T1 = [[c^2, s^2, 2sc],
    //       [s^2, c^2,-2sc],
    //       [-sc, sc, c^2-s^2]]
    let mut out = [[0.0f64; 3]; 3];

    // Direct formulas (Daniel & Ishai).
    out[0][0] = q[0][0] * c4 + 2.0 * (q[0][1] + 2.0 * q[2][2]) * s2 * c2 + q[1][1] * s4;
    out[0][1] = (q[0][0] + q[1][1] - 4.0 * q[2][2]) * s2 * c2 + q[0][1] * (c4 + s4);
    out[0][2] =
        (q[0][0] - q[0][1] - 2.0 * q[2][2]) * s * c3 + (q[1][1] - q[0][1] - 2.0 * q[2][2]) * s3 * c;
    out[1][0] = out[0][1];
    out[1][1] = q[0][0] * s4 + 2.0 * (q[0][1] + 2.0 * q[2][2]) * s2 * c2 + q[1][1] * c4;
    out[1][2] =
        (q[0][0] - q[0][1] - 2.0 * q[2][2]) * s3 * c + (q[1][1] - q[0][1] - 2.0 * q[2][2]) * s * c3;
    out[2][0] = out[0][2];
    out[2][1] = out[1][2];
    out[2][2] = (q[0][0] + q[1][1] - 2.0 * q[0][1] - 2.0 * q[2][2]) * s2 * c2
        + q[2][2] * (c2 - s2) * (c2 - s2);

    out
}

/// 3×3 matrix multiply C = A · B.
fn matmul3(a: &[[f64; 3]; 3], b: &[[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut c = [[0.0f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut s = 0.0;
            for k in 0..3 {
                s += a[i][k] * b[k][j];
            }
            c[i][j] = s;
        }
    }
    c
}

/// Inverse of a 3×3 matrix via cofactors.
fn inv3(m: &[[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let a = m[0][0];
    let b = m[0][1];
    let c = m[0][2];
    let d = m[1][0];
    let e = m[1][1];
    let f = m[1][2];
    let g = m[2][0];
    let h = m[2][1];
    let i = m[2][2];

    let det = a * (e * i - f * h) - b * (d * i - f * g) + c * (d * h - e * g);
    if det.abs() < 1e-30 {
        return None;
    }
    let inv_det = 1.0 / det;
    let mut out = [[0.0f64; 3]; 3];
    out[0][0] = (e * i - f * h) * inv_det;
    out[0][1] = (c * h - b * i) * inv_det;
    out[0][2] = (b * f - c * e) * inv_det;
    out[1][0] = (f * g - d * i) * inv_det;
    out[1][1] = (a * i - c * g) * inv_det;
    out[1][2] = (c * d - a * f) * inv_det;
    out[2][0] = (d * h - e * g) * inv_det;
    out[2][1] = (b * g - a * h) * inv_det;
    out[2][2] = (a * e - b * d) * inv_det;
    Some(out)
}

/// Strain transformation from laminate (x,y,xy) to material (1,2,12)
/// coordinates for plane stress.
fn strain_to_material(eps: [f64; 3], theta_deg: f64) -> [f64; 3] {
    let c = theta_deg.to_radians().cos();
    let s = theta_deg.to_radians().sin();
    let c2 = c * c;
    let s2 = s * s;
    let cs = c * s;

    let ex = eps[0];
    let ey = eps[1];
    let exy = eps[2];
    [
        c2 * ex + s2 * ey + cs * exy,
        s2 * ex + c2 * ey - cs * exy,
        -2.0 * cs * ex + 2.0 * cs * ey + (c2 - s2) * exy,
    ]
}

/// Composite analyzer — entry point for classical laminate theory.
#[derive(Debug, Default, Clone, Copy)]
pub struct CompositeAnalyzer;

impl CompositeAnalyzer {
    /// Construct a new analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Compute the ABD stiffness matrix for the laminate.
    pub fn classical_laminate_theory(
        &self,
        laminate: &CompositeLaminate,
        materials: &[(MaterialId, PlyMaterial)],
    ) -> ABDMatrix {
        let z = laminate.z_interfaces();
        let mut abd = ABDMatrix::zero();
        for (k, ply) in laminate.plies.iter().enumerate() {
            let mat = match materials.iter().find(|(id, _)| *id == ply.material_id) {
                Some((_, m)) => *m,
                None => continue,
            };
            let q = mat.q_matrix();
            let qb = q_bar(&q, ply.theta_deg);

            let z_top = z[k + 1];
            let z_bot = z[k];
            let dz = z_top - z_bot;
            let z_mid_sq = 0.5 * (z_top * z_top - z_bot * z_bot);
            let z_mid_cu = (1.0 / 3.0) * (z_top * z_top * z_top - z_bot * z_bot * z_bot);

            for (row_qb, row_a) in qb.iter().zip(abd.a.iter_mut()) {
                for (&q, a) in row_qb.iter().zip(row_a.iter_mut()) {
                    *a += q * dz;
                }
            }
            for (row_qb, row_b) in qb.iter().zip(abd.b.iter_mut()) {
                for (&q, b) in row_qb.iter().zip(row_b.iter_mut()) {
                    *b += q * z_mid_sq;
                }
            }
            for (row_qb, row_d) in qb.iter().zip(abd.d.iter_mut()) {
                for (&q, d) in row_qb.iter().zip(row_d.iter_mut()) {
                    *d += q * z_mid_cu;
                }
            }
        }
        abd
    }

    /// Solve the laminate compliance problem for a given in-plane load
    /// {Nx, Ny, Nxy} (units: N/m), returning mid-plane strains,
    /// curvatures, and per-ply stresses in material coordinates.
    ///
    /// Assumes the laminate is loaded by in-plane forces only
    /// (M = {0,0,0}). For loaded M, extend by passing a 6-vector.
    pub fn solve_under_load(
        &self,
        laminate: &CompositeLaminate,
        materials: &[(MaterialId, PlyMaterial)],
        n: [f64; 3],
    ) -> LaminateResult {
        let abd = self.classical_laminate_theory(laminate, materials);

        // Assemble 6×6 system [A B; B D] {ε0; κ} = {N; 0}.
        let mut k = [[0.0f64; 6]; 6];
        for i in 0..3 {
            for j in 0..3 {
                k[i][j] = abd.a[i][j];
                k[i][j + 3] = abd.b[i][j];
                k[i + 3][j] = abd.b[i][j];
                k[i + 3][j + 3] = abd.d[i][j];
            }
        }
        let _ = k; // 6×6 stiffness assembled for completeness; we solve
                   // via the 2×2 reduction below to avoid an extra solver.

        // Solve 6×6 system. We do it by partitioning: for M = 0:
        //   ε0 = [A - B·D⁻¹·B]⁻¹ · N
        //   κ  = -D⁻¹·B·ε0
        let d_inv = match inv3(&abd.d) {
            Some(d) => d,
            None => {
                return LaminateResult {
                    mid_plane_strains: [0.0; 3],
                    curvatures: [0.0; 3],
                    ply_stresses: Vec::new(),
                }
            }
        };
        let bd = matmul3(&abd.b, &d_inv);
        let bd_b = matmul3(&bd, &abd.b);
        let mut a_reduced = abd.a;
        for i in 0..3 {
            for j in 0..3 {
                a_reduced[i][j] -= bd_b[i][j];
            }
        }
        let a_inv = match inv3(&a_reduced) {
            Some(a) => a,
            None => {
                return LaminateResult {
                    mid_plane_strains: [0.0; 3],
                    curvatures: [0.0; 3],
                    ply_stresses: Vec::new(),
                }
            }
        };
        let mut eps0 = [0.0f64; 3];
        for i in 0..3 {
            let mut s = 0.0;
            for j in 0..3 {
                s += a_inv[i][j] * n[j];
            }
            eps0[i] = s;
        }
        // κ = -D⁻¹·B·ε0
        let be = matmul3_vec(&abd.b, &eps0);
        let mut kappa = [0.0f64; 3];
        for i in 0..3 {
            let mut s = 0.0;
            for j in 0..3 {
                s += d_inv[i][j] * be[j];
            }
            kappa[i] = -s;
        }

        // Recover ply stresses.
        let z = laminate.z_interfaces();
        let mut ply_stresses = Vec::with_capacity(laminate.plies.len());
        for (k, ply) in laminate.plies.iter().enumerate() {
            let mat = match materials.iter().find(|(id, _)| *id == ply.material_id) {
                Some((_, m)) => *m,
                None => continue,
            };
            let z_mid = 0.5 * (z[k] + z[k + 1]);
            // Strain in laminate coords at ply mid-plane:
            let mut eps_lam = [0.0f64; 3];
            for i in 0..3 {
                eps_lam[i] = eps0[i] + z_mid * kappa[i];
            }
            // Rotate to material coords.
            let eps_mat = strain_to_material(eps_lam, ply.theta_deg);
            // Stress = Q · ε_mat (reduced).
            let s11 = mat.q11() * eps_mat[0] + mat.q12() * eps_mat[1];
            let s22 = mat.q12() * eps_mat[0] + mat.q22() * eps_mat[1];
            let s12 = mat.q66() * eps_mat[2];
            ply_stresses.push(PlyStress {
                ply_index: k,
                sigma_11: s11,
                sigma_22: s22,
                tau_12: s12,
            });
        }

        LaminateResult {
            mid_plane_strains: eps0,
            curvatures: kappa,
            ply_stresses,
        }
    }

    /// Apply a failure criterion to every ply in a result.
    pub fn evaluate_failure<F: CompositeFailureCriterion>(
        &self,
        result: &LaminateResult,
        materials: &[(MaterialId, PlyMaterial)],
        laminate: &CompositeLaminate,
        criterion: &F,
    ) -> Vec<FailureEvaluation> {
        result
            .ply_stresses
            .iter()
            .map(|s| {
                let ply = &laminate.plies[s.ply_index];
                let mat = materials
                    .iter()
                    .find(|(id, _)| *id == ply.material_id)
                    .map(|(_, m)| *m)
                    .unwrap_or(PlyMaterial {
                        e1: 0.0,
                        e2: 0.0,
                        nu12: 0.0,
                        g12: 0.0,
                        xt: 0.0,
                        xc: 0.0,
                        yt: 0.0,
                        yc: 0.0,
                        s12: 0.0,
                    });
                let f = criterion.evaluate(&PlyStressState::from_stress(s, &mat), &mat);
                FailureEvaluation {
                    ply_index: s.ply_index,
                    index: f,
                    failed: f >= 1.0,
                }
            })
            .collect()
    }
}

fn matmul3_vec(a: &[[f64; 3]; 3], v: &[f64; 3]) -> [f64; 3] {
    let mut out = [0.0f64; 3];
    for i in 0..3 {
        let mut s = 0.0;
        for j in 0..3 {
            s += a[i][j] * v[j];
        }
        out[i] = s;
    }
    out
}

/// A per-ply failure evaluation result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct FailureEvaluation {
    /// Ply index.
    pub ply_index: usize,
    /// Failure criterion value (>= 1 means failure).
    pub index: f64,
    /// `true` if the criterion has been met or exceeded.
    pub failed: bool,
}

/// State of a single ply for a failure criterion: stresses in
/// material coordinates and the underlying material strengths.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PlyStressState {
    /// σ_11 (Pa).
    pub sigma_11: f64,
    /// σ_22 (Pa).
    pub sigma_22: f64,
    /// τ_12 (Pa).
    pub tau_12: f64,
}

impl PlyStressState {
    /// Build a stress state from a [`PlyStress`] and material.
    pub fn from_stress(s: &PlyStress, _mat: &PlyMaterial) -> Self {
        Self {
            sigma_11: s.sigma_11,
            sigma_22: s.sigma_22,
            tau_12: s.tau_12,
        }
    }
}

/// Failure-criterion trait.
pub trait CompositeFailureCriterion {
    /// Evaluate the failure index. Values >= 1.0 indicate failure.
    fn evaluate(&self, state: &PlyStressState, mat: &PlyMaterial) -> f64;
    /// Short name for the criterion.
    fn name(&self) -> &'static str;
}

/// Maximum-stress criterion (independent limits per stress component).
#[derive(Debug, Default, Clone, Copy)]
pub struct MaxStress;

impl CompositeFailureCriterion for MaxStress {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        let mut idx = 0.0_f64;
        if s.sigma_11 >= 0.0 {
            idx = idx.max(s.sigma_11 / m.xt);
        } else {
            idx = idx.max(-s.sigma_11 / m.xc);
        }
        if s.sigma_22 >= 0.0 {
            idx = idx.max(s.sigma_22 / m.yt);
        } else {
            idx = idx.max(-s.sigma_22 / m.yc);
        }
        if s.tau_12 != 0.0 {
            idx = idx.max(s.tau_12.abs() / m.s12);
        }
        idx
    }
    fn name(&self) -> &'static str {
        "MaxStress"
    }
}

/// Maximum-strain criterion.
#[derive(Debug, Default, Clone, Copy)]
pub struct MaxStrain;

impl CompositeFailureCriterion for MaxStrain {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        let eps11_t = m.xt / m.e1;
        let eps11_c = m.xc / m.e1;
        let eps22_t = m.yt / m.e2;
        let eps22_c = m.yc / m.e2;
        let gamma12 = m.s12 / m.g12;
        let nu21 = m.nu21();
        let eps1 = (s.sigma_11 - m.nu12 * s.sigma_22) / m.e1;
        let eps2 = (s.sigma_22 - nu21 * s.sigma_11) / m.e2;
        let mut idx = 0.0_f64;
        idx = idx.max(if eps1 >= 0.0 {
            eps1 / eps11_t
        } else {
            -eps1 / eps11_c
        });
        idx = idx.max(if eps2 >= 0.0 {
            eps2 / eps22_t
        } else {
            -eps2 / eps22_c
        });
        idx = idx.max(s.tau_12.abs() / gamma12);
        idx
    }
    fn name(&self) -> &'static str {
        "MaxStrain"
    }
}

/// Tsai-Hill criterion.
#[derive(Debug, Default, Clone, Copy)]
pub struct TsaiHill;

impl CompositeFailureCriterion for TsaiHill {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        let x = if s.sigma_11 >= 0.0 { m.xt } else { m.xc };
        let y = if s.sigma_22 >= 0.0 { m.yt } else { m.yc };
        (s.sigma_11 / x).powi(2) - (s.sigma_11 * s.sigma_22) / (x * x)
            + (s.sigma_22 / y).powi(2)
            + (s.tau_12 / m.s12).powi(2)
    }
    fn name(&self) -> &'static str {
        "TsaiHill"
    }
}

/// Tsai-Hill failure (alias used in the public re-exports).
pub type TsaiHillFailure = TsaiHill;

/// Tsai-Wu criterion.
#[derive(Debug, Default, Clone, Copy)]
pub struct TsaiWu;

impl CompositeFailureCriterion for TsaiWu {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        let f1 = 1.0 / m.xt - 1.0 / m.xc;
        let f2 = 1.0 / m.yt - 1.0 / m.yc;
        let f11 = 1.0 / (m.xt * m.xc);
        let f22 = 1.0 / (m.yt * m.yc);
        let f66 = 1.0 / (m.s12 * m.s12);
        let f12 = -0.5 * (f11 * f22).sqrt();
        f1 * s.sigma_11
            + f2 * s.sigma_22
            + f11 * s.sigma_11 * s.sigma_11
            + f22 * s.sigma_22 * s.sigma_22
            + f66 * s.tau_12 * s.tau_12
            + 2.0 * f12 * s.sigma_11 * s.sigma_22
    }
    fn name(&self) -> &'static str {
        "TsaiWu"
    }
}

/// Tsai-Wu failure (alias used in the public re-exports).
pub type TsaiWuFailure = TsaiWu;

/// Hashin's 3D failure criterion (simplified 2D in-plane form).
#[derive(Debug, Default, Clone, Copy)]
pub struct Hashin;

impl CompositeFailureCriterion for Hashin {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        // Fibre failure (tension / compression).
        let fibre = if s.sigma_11 >= 0.0 {
            (s.sigma_11 / m.xt).powi(2)
        } else {
            (s.sigma_11 / m.xc).powi(2)
        };
        // Inter-fibre (matrix) failure.
        let matrix = if s.sigma_22 >= 0.0 {
            (s.sigma_22 / m.yt).powi(2) + (s.tau_12 / m.s12).powi(2)
        } else {
            let s_l = m.s12;
            let y_c = m.yc;
            let term_shear =
                (y_c / (2.0 * s_l)) * ((s.sigma_22.abs() / y_c).powi(2) + (s.tau_12 / s_l).powi(2));
            (s.sigma_22.abs() / y_c).powi(2) + term_shear
        };
        fibre.max(matrix)
    }
    fn name(&self) -> &'static str {
        "Hashin"
    }
}

/// Hashin failure (alias used in the public re-exports).
pub type HashinFailure = Hashin;

/// Puck's criterion (action-plane strength).
#[derive(Debug, Default, Clone, Copy)]
pub struct Puck;

impl CompositeFailureCriterion for Puck {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        // Puck IFF for fibre failure (tension/compression).
        let fibre = if s.sigma_11 >= 0.0 {
            (s.sigma_11 / m.xt).max(0.0)
        } else {
            (s.sigma_11.abs() / m.xc).max(0.0)
        };
        // Puck CFF for inter-fibre failure (simplified 2D form).
        let c10: f64 = m.yt.max(1e-9);
        let c20: f64 = m.yc.max(1e-9);
        let tau: f64 = m.s12.max(1e-9);
        let (r_perp, r_par) = if s.sigma_22 >= 0.0 {
            ((s.sigma_22 / c10).max(0.0), (s.tau_12 / tau).max(0.0))
        } else {
            (
                (s.sigma_22.abs() / c20).max(0.0),
                (s.tau_12.abs() / tau).max(0.0),
            )
        };
        let matrix = if s.sigma_22 >= 0.0 {
            (r_perp * r_perp + r_par * r_par).sqrt()
        } else {
            ((r_perp / 2.0).powi(2) + r_par * r_par).sqrt() + r_perp / 2.0
        };
        fibre.max(matrix)
    }
    fn name(&self) -> &'static str {
        "Puck"
    }
}

/// Puck failure (alias used in the public re-exports).
pub type PuckFailure = Puck;

/// LaRC05 criterion (simplified 2D form).
#[derive(Debug, Default, Clone, Copy)]
pub struct LaRC05;

impl CompositeFailureCriterion for LaRC05 {
    fn evaluate(&self, s: &PlyStressState, m: &PlyMaterial) -> f64 {
        // LaRC05 distinguishes matrix mode I (transverse tension) and mode II.
        // For plane stress we collapse to a 2D quadratic form.
        let s22 = s.sigma_22;
        let t12 = s.tau_12;
        let y_t = m.yt;
        let y_c = m.yc;
        let s_l = m.s12;
        if s22 >= 0.0 {
            ((s22 / y_t).powi(2) + (t12 / s_l).powi(2)).sqrt()
        } else {
            ((s22 / y_c).powi(2)
                + (t12 / (s_l * (1.0 - s22 / (2.0 * y_c.abs()).max(1e-9)))).powi(2))
            .sqrt()
        }
        .max(if s.sigma_11 >= 0.0 {
            (s.sigma_11 / m.xt).abs()
        } else {
            (s.sigma_11 / m.xc).abs()
        })
    }
    fn name(&self) -> &'static str {
        "LaRC05"
    }
}

/// LaRC05 failure (alias used in the public re-exports).
pub type LaRC05Failure = LaRC05;

#[cfg(test)]
mod tests {
    use super::*;

    /// T300/5208 carbon-epoxy, published values (Daniel & Ishai).
    fn t300_5208() -> PlyMaterial {
        PlyMaterial {
            e1: 132.5e9,
            e2: 10.8e9,
            nu12: 0.24,
            g12: 5.7e9,
            xt: 1500.0e6,
            xc: 1500.0e6,
            yt: 40.0e6,
            yc: 246.0e6,
            s12: 68.0e6,
        }
    }

    fn t300_materials() -> Vec<(MaterialId, PlyMaterial)> {
        vec![(MaterialId(1), t300_5208())]
    }

    #[test]
    fn q_matrix_is_symmetric() {
        let m = t300_5208();
        let q = m.q_matrix();
        assert!((q[0][1] - q[1][0]).abs() < 1e-6);
    }

    #[test]
    fn q_bar_for_zero_angle_equals_q() {
        let m = t300_5208();
        let q = m.q_matrix();
        let qb = q_bar(&q, 0.0);
        for i in 0..3 {
            for j in 0..3 {
                assert!((qb[i][j] - q[i][j]).abs() < 1e-3);
            }
        }
    }

    /// ASTM D3039 — [0/90]s laminate under uniaxial tension.
    /// For T300/5208 (E1=132.5 GPa, E2=10.8 GPa, ν12=0.24, Yt=40 MPa),
    /// classical CLT (including the Poisson-induced ε_y from the
    /// mid-plane strain solution) predicts first-ply failure in the
    /// 90° plies at:
    ///     σ_x_FPF = Yt / σ_22-coefficient
    /// where the 90°-ply σ_22/N_x coefficient is
    ///   (Q12·A_11 - Q11·A_12) / (A_11·A_22 - A_12²)
    /// for a [0/90]s laminate. Numerically ≈ 267 MPa for the 0.125 mm
    /// T300/5208 plies.
    #[test]
    fn astm_d3039_cross_ply_fpf() {
        let materials = t300_materials();
        let mid = MaterialId(1);
        // [0/90]s = [0, 90, 90, 0], 4 plies, t = 0.125 mm.
        let t = 0.125e-3;
        let plies = vec![
            Ply::new(mid, 0.0, t),
            Ply::new(mid, 90.0, t),
            Ply::new(mid, 90.0, t),
            Ply::new(mid, 0.0, t),
        ];
        let laminate = CompositeLaminate::new(plies);
        let analyzer = CompositeAnalyzer::new();
        let abd = analyzer.classical_laminate_theory(&laminate, &materials);

        // For [0/90]s symmetric: B ≈ 0, A[0,0] gives Ex.
        assert!(
            abd.b[0][0].abs() < 1.0,
            "B should be ~0 for symmetric laminate"
        );
        let a11 = abd.a[0][0];
        let a22 = abd.a[1][1];
        assert!((a11 - a22).abs() / a11 < 0.05, "A11 ≈ A22 for [0/90]s");

        // Independent analytical result.
        let m = t300_5208();
        // 90° ply σ_22/N_x = (Q12·A_11 - Q11·A_12) / (A_11·A_22 - A_12²)
        let q11 = m.q11();
        let q12 = m.q12();
        let coeff = (q12 * abd.a[0][0] - q11 * abd.a[0][1])
            / (abd.a[0][0] * abd.a[1][1] - abd.a[0][1] * abd.a[0][1]);
        let n_x_fpf = m.yt / coeff;
        let expected_stress = n_x_fpf / laminate.total_thickness();

        // Find FPF numerically as a sanity check.
        let fpf_load = bisect_fpf_load(&analyzer, &laminate, &materials, &m);
        let fpf_stress = fpf_load / laminate.total_thickness();
        let rel = (fpf_stress - expected_stress).abs() / expected_stress;
        assert!(
            rel < 0.02,
            "FPF stress {:.2} MPa, analytical {:.2} MPa (rel {:.3}%)",
            fpf_stress / 1e6,
            expected_stress / 1e6,
            rel * 100.0
        );
    }

    fn bisect_fpf_load(
        analyzer: &CompositeAnalyzer,
        laminate: &CompositeLaminate,
        materials: &[(MaterialId, PlyMaterial)],
        mat: &PlyMaterial,
    ) -> f64 {
        // Find the largest Nx such that max-strain-style 90°-ply failure
        // index < 1. We do a simple bracket + bisection in load Nx.
        let mut lo = 1.0;
        let mut hi = 1.0e9;
        // Confirm hi fails:
        for _ in 0..40 {
            let res = analyzer.solve_under_load(laminate, materials, [hi, 0.0, 0.0]);
            let failed = res.ply_stresses.iter().any(|s| {
                let mat = materials
                    .iter()
                    .find(|(id, _)| *id == laminate.plies[s.ply_index].material_id)
                    .map(|(_, m)| *m)
                    .unwrap();
                let r = (s.sigma_22 / mat.yt).abs();
                r >= 1.0
            });
            if failed {
                break;
            }
            hi *= 2.0;
        }
        let _ = mat;
        for _ in 0..60 {
            let mid = 0.5 * (lo + hi);
            let res = analyzer.solve_under_load(laminate, materials, [mid, 0.0, 0.0]);
            let any_failed = res.ply_stresses.iter().any(|s| {
                let m = materials
                    .iter()
                    .find(|(id, _)| *id == laminate.plies[s.ply_index].material_id)
                    .map(|(_, m)| *m)
                    .unwrap();
                (s.sigma_22 / m.yt).abs() >= 1.0
            });
            if any_failed {
                hi = mid;
            } else {
                lo = mid;
            }
        }
        0.5 * (lo + hi)
    }

    #[test]
    fn criteria_evaluate_basic_states() {
        let m = t300_5208();
        let s = PlyStressState {
            sigma_11: 1500.0e6,
            sigma_22: 0.0,
            tau_12: 0.0,
        };
        let max = MaxStress.evaluate(&s, &m);
        assert!((max - 1.0).abs() < 1e-6);
        let th = TsaiHill.evaluate(&s, &m);
        assert!((th - 1.0).abs() < 1e-6);
    }
}
