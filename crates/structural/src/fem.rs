// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Implicit linear-static finite element solver.

use nalgebra::{DMatrix, DVector};
use serde::{Deserialize, Serialize};

use crate::StructuralError;

type SResult<T> = crate::StructuralResult<T>;

pub type NodeId = usize;
pub type ElementId = usize;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Node {
    pub id: NodeId,
    pub x: [f64; 3],
}

impl Node {
    pub fn new(id: NodeId, x: [f64; 3]) -> Self {
        Self { id, x }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum ElementShape {
    Tri3,
    Tri6,
    Quad4,
    Quad8,
    Tet4,
    Tet10,
    Hex8,
    Hex20,
    Wedge6,
    Pyramid5,
    Beam2,
    Beam3,
    Shell3,
    Shell4,
}

impl ElementShape {
    pub fn node_count(&self) -> usize {
        match self {
            Self::Tri3 => 3,
            Self::Tri6 => 6,
            Self::Quad4 => 4,
            Self::Quad8 => 8,
            Self::Tet4 => 4,
            Self::Tet10 => 10,
            Self::Hex8 => 8,
            Self::Hex20 => 20,
            Self::Wedge6 => 6,
            Self::Pyramid5 => 5,
            Self::Beam2 => 2,
            Self::Beam3 => 3,
            Self::Shell3 => 3,
            Self::Shell4 => 4,
        }
    }

    pub fn dimensionality(&self) -> Option<usize> {
        match self {
            Self::Tri3 | Self::Tri6 | Self::Quad4 | Self::Quad8 => Some(2),
            Self::Tet4 | Self::Tet10 | Self::Hex8 | Self::Hex20 | Self::Wedge6 | Self::Pyramid5 => {
                Some(3)
            }
            Self::Beam2 | Self::Beam3 | Self::Shell3 | Self::Shell4 => None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Element {
    pub id: ElementId,
    pub conn: Vec<usize>,
    pub element_type: ElementShape,
}

impl Element {
    pub fn new(id: ElementId, conn: Vec<usize>, element_type: ElementShape) -> Self {
        Self {
            id,
            conn,
            element_type,
        }
    }
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Mesh {
    pub nodes: Vec<Node>,
    pub elements: Vec<Element>,
}

impl Mesh {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn add_node(&mut self, x: [f64; 3]) -> usize {
        let id = self.nodes.len();
        self.nodes.push(Node::new(id, x));
        id
    }

    pub fn add_element(&mut self, conn: Vec<usize>, element_type: ElementShape) -> usize {
        let id = self.elements.len();
        self.elements.push(Element::new(id, conn, element_type));
        id
    }

    pub fn dof_count(&self) -> usize {
        let dim = self
            .elements
            .iter()
            .filter_map(|e| e.element_type.dimensionality())
            .next()
            .unwrap_or(0);
        dim * self.nodes.len()
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Material {
    pub e: f64,
    pub nu: f64,
    pub t: f64,
    pub rho: f64,
}

impl Material {
    pub fn new(e: f64, nu: f64, t: f64, rho: f64) -> Self {
        Self { e, nu, t, rho }
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct DirichletBC {
    pub node: NodeId,
    pub component: usize,
    pub value: f64,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct BoundaryConditions {
    pub dirichlet: Vec<DirichletBC>,
}

impl BoundaryConditions {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn pin(&mut self, node: NodeId, component: usize, value: f64) {
        self.dirichlet.push(DirichletBC {
            node,
            component,
            value,
        });
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct NodalLoad {
    pub node: NodeId,
    pub component: usize,
    pub value: f64,
}

#[derive(Debug, Clone, Default, Serialize, Deserialize)]
pub struct Loads {
    pub nodal: Vec<NodalLoad>,
}

impl Loads {
    pub fn new() -> Self {
        Self::default()
    }

    pub fn push(&mut self, node: NodeId, component: usize, value: f64) {
        self.nodal.push(NodalLoad {
            node,
            component,
            value,
        });
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StaticAnalysisResult {
    pub displacements: Vec<f64>,
    pub von_mises: Vec<f64>,
    pub principal_stresses: Vec<[f64; 3]>,
    pub reactions: Vec<f64>,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct LinearStaticSolver;

impl LinearStaticSolver {
    pub fn new() -> Self {
        Self
    }

    pub fn solve(
        &self,
        mesh: &Mesh,
        material: &Material,
        bcs: &BoundaryConditions,
        loads: &Loads,
    ) -> SResult<StaticAnalysisResult> {
        let dim = mesh
            .elements
            .iter()
            .filter_map(|e| e.element_type.dimensionality())
            .next()
            .ok_or_else(|| StructuralError::Invalid {
                message: "mesh contains no spatial elements".into(),
            })?;
        let ndof = dim * mesh.nodes.len();
        let mut k = DMatrix::<f64>::zeros(ndof, ndof);
        let mut f_ext = DVector::<f64>::zeros(ndof);

        for load in &loads.nodal {
            if load.node >= mesh.nodes.len() || load.component >= dim {
                return Err(StructuralError::UnknownNode(load.node));
            }
            f_ext[load.node * dim + load.component] += load.value;
        }

        for element in &mesh.elements {
            match (dim, element.element_type) {
                (2, ElementShape::Quad4) => {
                    let ke = quad4_stiffness(mesh, element, material)?;
                    scatter(&mut k, &element.conn, dim, &ke);
                }
                (3, ElementShape::Hex8) => {
                    let ke = hex8_stiffness_pub(mesh, element, material)?;
                    scatter(&mut k, &element.conn, dim, &ke);
                }
                (_, _) => {
                    return Err(StructuralError::UnsupportedElement {
                        element_type: element.element_type,
                        dim,
                    });
                }
            }
        }

        let penalty = (material.e.abs().max(1.0)) * 1.0e6;
        let k_orig = k.clone();
        let mut f = f_ext.clone();
        for bc in &bcs.dirichlet {
            if bc.node >= mesh.nodes.len() || bc.component >= dim {
                return Err(StructuralError::UnknownNode(bc.node));
            }
            let dof = bc.node * dim + bc.component;
            for j in 0..ndof {
                k[(dof, j)] = 0.0;
                k[(j, dof)] = 0.0;
            }
            k[(dof, dof)] = penalty;
            f[dof] = penalty * bc.value;
        }

        let lu = k.lu();
        let u = lu.solve(&f).ok_or(StructuralError::SingularMatrix)?;

        let displacements = u.iter().copied().collect();

        // Reactions = K_orig * u - f_ext, evaluated at the pinned DOFs.
        let mut reactions = Vec::new();
        for bc in &bcs.dirichlet {
            let dof = bc.node * dim + bc.component;
            let ku = (0..ndof).map(|j| k_orig[(dof, j)] * u[j]).sum::<f64>();
            reactions.push(ku - f_ext[dof]);
        }

        let mut von_mises = Vec::with_capacity(mesh.elements.len());
        let mut principal = Vec::with_capacity(mesh.elements.len());
        for element in &mesh.elements {
            let (vm, pr) = match (dim, element.element_type) {
                (2, ElementShape::Quad4) => quad4_stress(mesh, element, material, &u)?,
                (3, ElementShape::Hex8) => hex8_stress(mesh, element, material, &u)?,
                (_, _) => unreachable!("checked at assembly"),
            };
            von_mises.push(vm);
            principal.push(pr);
        }

        Ok(StaticAnalysisResult {
            displacements,
            von_mises,
            principal_stresses: principal,
            reactions,
        })
    }
}

fn scatter(k: &mut DMatrix<f64>, conn: &[usize], dim: usize, ke: &DMatrix<f64>) {
    for (a, &i) in conn.iter().enumerate() {
        for (b, &j) in conn.iter().enumerate() {
            for c in 0..dim {
                for d in 0..dim {
                    let row = i * dim + c;
                    let col = j * dim + d;
                    k[(row, col)] += ke[(a * dim + c, b * dim + d)];
                }
            }
        }
    }
}

const QUAD4_G: f64 = 0.5773502691896257;
const QUAD4_GAUSS: [(f64, f64); 4] = [
    (-QUAD4_G, -QUAD4_G),
    (QUAD4_G, -QUAD4_G),
    (QUAD4_G, QUAD4_G),
    (-QUAD4_G, QUAD4_G),
];
const QUAD4_W: f64 = 1.0;

fn quad4_shape(xi: f64, eta: f64) -> ([f64; 4], [[f64; 2]; 4]) {
    let n = [
        0.25 * (1.0 - xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 - eta),
        0.25 * (1.0 + xi) * (1.0 + eta),
        0.25 * (1.0 - xi) * (1.0 + eta),
    ];
    let dn = [
        [-0.25 * (1.0 - eta), -0.25 * (1.0 - xi)],
        [0.25 * (1.0 - eta), -0.25 * (1.0 + xi)],
        [0.25 * (1.0 + eta), 0.25 * (1.0 + xi)],
        [-0.25 * (1.0 + eta), 0.25 * (1.0 - xi)],
    ];
    (n, dn)
}

fn quad4_stiffness(mesh: &Mesh, element: &Element, mat: &Material) -> SResult<DMatrix<f64>> {
    let xs: [[f64; 2]; 4] = [
        [
            mesh.nodes[element.conn[0]].x[0],
            mesh.nodes[element.conn[0]].x[1],
        ],
        [
            mesh.nodes[element.conn[1]].x[0],
            mesh.nodes[element.conn[1]].x[1],
        ],
        [
            mesh.nodes[element.conn[2]].x[0],
            mesh.nodes[element.conn[2]].x[1],
        ],
        [
            mesh.nodes[element.conn[3]].x[0],
            mesh.nodes[element.conn[3]].x[1],
        ],
    ];

    let e = mat.e;
    let nu = mat.nu;
    let factor = e / (1.0 - nu * nu);
    let d = [
        [factor, factor * nu, 0.0],
        [factor * nu, factor, 0.0],
        [0.0, 0.0, factor * 0.5 * (1.0 - nu)],
    ];

    let mut ke = DMatrix::<f64>::zeros(8, 8);

    // Assumed Natural Strain (ANS) sample points for shear locking
    // relief: the shear strain γ_xy is sampled at the four edge
    // midpoints (ξ,η) = (0,±1), (±1,0) instead of the 2×2 Gauss
    // points.
    let ans_points: [(f64, f64); 4] = [(0.0, 1.0), (0.0, -1.0), (1.0, 0.0), (-1.0, 0.0)];

    for &(xi, eta) in &QUAD4_GAUSS {
        let (_n, dn) = quad4_shape(xi, eta);
        let mut j = [[0.0; 2]; 2];
        for a in 0..4 {
            for i in 0..2 {
                for k in 0..2 {
                    j[i][k] += dn[a][k] * xs[a][i];
                }
            }
        }
        let det = j[0][0] * j[1][1] - j[0][1] * j[1][0];
        if det.abs() < 1.0e-30 {
            return Err(StructuralError::Invalid {
                message: "degenerate Quad4 element".into(),
            });
        }
        let inv_det = 1.0 / det;
        let jinv = [
            [j[1][1] * inv_det, -j[0][1] * inv_det],
            [-j[1][0] * inv_det, j[0][0] * inv_det],
        ];

        // Standard B-matrix at the Gauss point (in-plane strains ε_xx, ε_yy).
        let mut grad_x = [0.0; 4];
        let mut grad_y = [0.0; 4];
        for a in 0..4 {
            grad_x[a] = jinv[0][0] * dn[a][0] + jinv[0][1] * dn[a][1];
            grad_y[a] = jinv[1][0] * dn[a][0] + jinv[1][1] * dn[a][1];
        }

        // Sample ANS shear strains at the four edge midpoints, average
        // them weighted by Jacobian at those points, and use that as the
        // shear contribution for this Gauss-point stiffness.
        let mut ans_gx = [0.0; 4];
        let mut ans_gy = [0.0; 4];
        let mut ans_w = 0.0;
        for &(xi2, eta2) in &ans_points {
            let (_n2, dn2) = quad4_shape(xi2, eta2);
            let mut j2 = [[0.0; 2]; 2];
            for a in 0..4 {
                for i in 0..2 {
                    for k in 0..2 {
                        j2[i][k] += dn2[a][k] * xs[a][i];
                    }
                }
            }
            let det2 = (j2[0][0] * j2[1][1] - j2[0][1] * j2[1][0]).abs();
            let inv2 = 1.0 / det2.max(1.0e-30);
            let jinv2 = [
                [j2[1][1] * inv2, -j2[0][1] * inv2],
                [-j2[1][0] * inv2, j2[0][0] * inv2],
            ];
            for a in 0..4 {
                ans_gx[a] += (jinv2[0][0] * dn2[a][0] + jinv2[0][1] * dn2[a][1]) * det2;
                ans_gy[a] += (jinv2[1][0] * dn2[a][0] + jinv2[1][1] * dn2[a][1]) * det2;
            }
            ans_w += det2;
        }
        for a in 0..4 {
            ans_gx[a] /= ans_w;
            ans_gy[a] /= ans_w;
        }

        let mut b = [[0.0; 8]; 3];
        for a in 0..4 {
            b[0][a * 2] = grad_x[a];
            b[1][a * 2 + 1] = grad_y[a];
            // ANS shear strain
            b[2][a * 2] = ans_gy[a];
            b[2][a * 2 + 1] = ans_gx[a];
        }
        let mut db = [[0.0; 8]; 3];
        for i in 0..3 {
            for j in 0..8 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += d[i][k] * b[k][j];
                }
                db[i][j] = s;
            }
        }
        let mut btdb = [[0.0; 8]; 8];
        for i in 0..8 {
            for j in 0..8 {
                let mut s = 0.0;
                for k in 0..3 {
                    s += b[k][i] * db[k][j];
                }
                btdb[i][j] = s;
            }
        }
        for i in 0..8 {
            for j_ in 0..8 {
                ke[(i, j_)] += btdb[i][j_] * det.abs() * mat.t * QUAD4_W;
            }
        }
    }
    Ok(ke)
}

fn quad4_stress(
    mesh: &Mesh,
    element: &Element,
    mat: &Material,
    u: &DVector<f64>,
) -> SResult<(f64, [f64; 3])> {
    let xs: [[f64; 2]; 4] = [
        [
            mesh.nodes[element.conn[0]].x[0],
            mesh.nodes[element.conn[0]].x[1],
        ],
        [
            mesh.nodes[element.conn[1]].x[0],
            mesh.nodes[element.conn[1]].x[1],
        ],
        [
            mesh.nodes[element.conn[2]].x[0],
            mesh.nodes[element.conn[2]].x[1],
        ],
        [
            mesh.nodes[element.conn[3]].x[0],
            mesh.nodes[element.conn[3]].x[1],
        ],
    ];
    let ue: [f64; 8] = std::array::from_fn(|i| {
        let node = element.conn[i / 2];
        u[node * 2 + (i % 2)]
    });

    let e = mat.e;
    let nu = mat.nu;
    let factor = e / (1.0 - nu * nu);
    let d = [
        [factor, factor * nu, 0.0],
        [factor * nu, factor, 0.0],
        [0.0, 0.0, factor * 0.5 * (1.0 - nu)],
    ];

    let mut avg = [0.0; 3];
    for &(xi, eta) in &QUAD4_GAUSS {
        let (_n, dn) = quad4_shape(xi, eta);
        let mut j = [[0.0; 2]; 2];
        for a in 0..4 {
            for i in 0..2 {
                for k in 0..2 {
                    j[i][k] += dn[a][k] * xs[a][i];
                }
            }
        }
        let inv_det = 1.0 / (j[0][0] * j[1][1] - j[0][1] * j[1][0]);
        let jinv = [
            [j[1][1] * inv_det, -j[0][1] * inv_det],
            [-j[1][0] * inv_det, j[0][0] * inv_det],
        ];
        let mut b = [[0.0; 8]; 3];
        for a in 0..4 {
            let gx = jinv[0][0] * dn[a][0] + jinv[0][1] * dn[a][1];
            let gy = jinv[1][0] * dn[a][0] + jinv[1][1] * dn[a][1];
            b[0][a * 2] = gx;
            b[1][a * 2 + 1] = gy;
            b[2][a * 2] = gy;
            b[2][a * 2 + 1] = gx;
        }
        let mut strain = [0.0; 3];
        for i in 0..3 {
            for k in 0..8 {
                strain[i] += b[i][k] * ue[k];
            }
        }
        for i in 0..3 {
            for k in 0..3 {
                avg[i] += d[i][k] * strain[k] * QUAD4_W;
            }
        }
    }
    let inv_n = 1.0 / (QUAD4_GAUSS.len() as f64);
    for s in &mut avg {
        *s *= inv_n;
    }
    let (vm, pr) = plane_stress_invariants(&avg);
    Ok((vm, pr))
}

fn plane_stress_invariants(s: &[f64; 3]) -> (f64, [f64; 3]) {
    let sx = s[0];
    let sy = s[1];
    let txy = s[2];
    let center = 0.5 * (sx + sy);
    let radius = ((0.5 * (sx - sy)).powi(2) + txy * txy).sqrt();
    let s1 = center + radius;
    let s2 = center - radius;
    let s3 = 0.0;
    let vm = (sx * sx + sy * sy - sx * sy + 3.0 * txy * txy).sqrt();
    (vm, [s1, s2, s3])
}

const HEX8_G: f64 = 0.5773502691896257;
const HEX8_W: f64 = 1.0;
const HEX8_GAUSS: [(f64, f64, f64); 8] = [
    (-HEX8_G, -HEX8_G, -HEX8_G),
    (HEX8_G, -HEX8_G, -HEX8_G),
    (HEX8_G, HEX8_G, -HEX8_G),
    (-HEX8_G, HEX8_G, -HEX8_G),
    (-HEX8_G, -HEX8_G, HEX8_G),
    (HEX8_G, -HEX8_G, HEX8_G),
    (HEX8_G, HEX8_G, HEX8_G),
    (-HEX8_G, HEX8_G, HEX8_G),
];

fn hex8_shape(xi: f64, eta: f64, zeta: f64) -> ([f64; 8], [[f64; 3]; 8]) {
    // Node-corner coordinates (ξ_a, η_a, ζ_a):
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
        dn[a][0] = 0.125 * cx[a] * ly * lz; // dN/dξ
        dn[a][1] = 0.125 * cy[a] * lx * lz; // dN/dη
        dn[a][2] = 0.125 * cz[a] * lx * ly; // dN/dζ
    }
    (n, dn)
}

pub fn hex8_stiffness_pub(mesh: &Mesh, element: &Element, mat: &Material) -> SResult<DMatrix<f64>> {
    let xs: [[f64; 3]; 8] = std::array::from_fn(|i| {
        let n = &mesh.nodes[element.conn[i]];
        [n.x[0], n.x[1], n.x[2]]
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

    let mut ke = DMatrix::<f64>::zeros(24, 24);

    for &(xi, eta, zeta) in &HEX8_GAUSS {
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
        if det.abs() < 1.0e-30 {
            return Err(StructuralError::Invalid {
                message: "degenerate Hex8 element".into(),
            });
        }
        let jinv = mat3_inv(&j, det);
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
        let mut db = [[0.0; 24]; 6];
        for i in 0..6 {
            for j in 0..24 {
                let mut s = 0.0;
                for k in 0..6 {
                    s += d[i][k] * b[k][j];
                }
                db[i][j] = s;
            }
        }
        let mut btdb = [[0.0; 24]; 24];
        for i in 0..24 {
            for j in 0..24 {
                let mut s = 0.0;
                for k in 0..6 {
                    s += b[k][i] * db[k][j];
                }
                btdb[i][j] = s;
            }
        }
        for i in 0..24 {
            for j_ in 0..24 {
                ke[(i, j_)] += btdb[i][j_] * det.abs() * HEX8_W;
            }
        }
    }
    Ok(ke)
}

fn hex8_stress(
    mesh: &Mesh,
    element: &Element,
    mat: &Material,
    u: &DVector<f64>,
) -> SResult<(f64, [f64; 3])> {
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

    let mut avg = [0.0; 6];
    for &(xi, eta, zeta) in &HEX8_GAUSS {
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
        let jinv = mat3_inv(&j, det);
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
    let inv_n = 1.0 / (HEX8_GAUSS.len() as f64);
    for s in &mut avg {
        *s *= inv_n;
    }
    let pr = principal3d(&avg);
    let vm = ((avg[0] - avg[1]).powi(2)
        + (avg[1] - avg[2]).powi(2)
        + (avg[2] - avg[0]).powi(2)
        + 6.0 * (avg[3] * avg[3] + avg[4] * avg[4] + avg[5] * avg[5]))
        .sqrt()
        * 0.5;
    Ok((vm, pr))
}

fn principal3d(s: &[f64; 6]) -> [f64; 3] {
    let mut a = [[s[0], s[3], s[5]], [s[3], s[1], s[4]], [s[5], s[4], s[2]]];
    for _ in 0..50 {
        let mut off = 0.0;
        for (p, row) in a.iter().enumerate() {
            for &val in row.iter().skip(p + 1) {
                off += val * val;
            }
        }
        if off < 1.0e-30 {
            break;
        }
        for p in 0..3 {
            for q in (p + 1)..3 {
                let theta = if (a[p][p] - a[q][q]).abs() < 1.0e-30 {
                    std::f64::consts::FRAC_PI_4 * a[p][q].signum()
                } else {
                    0.5 * (2.0 * a[p][q]).atan2(a[p][p] - a[q][q])
                };
                let c = theta.cos();
                let sn = theta.sin();
                let mut ap = [0.0; 3];
                let mut aq = [0.0; 3];
                for k in 0..3 {
                    ap[k] = c * a[p][k] - sn * a[q][k];
                    aq[k] = sn * a[p][k] + c * a[q][k];
                }
                a[p].copy_from_slice(&ap);
                a[q].copy_from_slice(&aq);
                let mut apk = [0.0; 3];
                let mut aqk = [0.0; 3];
                for k in 0..3 {
                    apk[k] = c * a[k][p] - sn * a[k][q];
                    aqk[k] = sn * a[k][p] + c * a[k][q];
                }
                for k in 0..3 {
                    a[k][p] = apk[k];
                    a[k][q] = aqk[k];
                }
            }
        }
    }
    let mut eig = [a[0][0], a[1][1], a[2][2]];
    eig.sort_by(|x, y| y.partial_cmp(x).unwrap_or(std::cmp::Ordering::Equal));
    eig
}

fn mat3_det(m: &[[f64; 3]; 3]) -> f64 {
    m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0])
}

fn mat3_inv(m: &[[f64; 3]; 3], det: f64) -> [[f64; 3]; 3] {
    let inv = 1.0 / det;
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

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() <= tol
    }

    fn cantilever_quad4(
        length: f64,
        height: f64,
        nx: usize,
        ny: usize,
        p: f64,
    ) -> (Mesh, BoundaryConditions, Loads) {
        let mut mesh = Mesh::new();
        let dx = length / nx as f64;
        let dy = height / ny as f64;
        let mut idx = vec![vec![0usize; ny + 1]; nx + 1];
        for j in 0..=ny {
            for (i, col) in idx.iter_mut().enumerate() {
                let x = [i as f64 * dx, j as f64 * dy - 0.5 * height, 0.0];
                let id = mesh.add_node(x);
                col[j] = id;
            }
        }
        for j in 0..ny {
            for i in 0..nx {
                let conn = vec![idx[i][j], idx[i + 1][j], idx[i + 1][j + 1], idx[i][j + 1]];
                mesh.add_element(conn, ElementShape::Quad4);
            }
        }
        let mut bcs = BoundaryConditions::new();
        for &node in idx[0].iter() {
            bcs.pin(node, 0, 0.0);
            bcs.pin(node, 1, 0.0);
        }
        let mut loads = Loads::new();
        let per = p / ((ny + 1) as f64);
        for &node in idx[nx].iter() {
            loads.push(node, 1, per);
        }
        (mesh, bcs, loads)
    }

    #[test]
    fn element_shape_node_counts() {
        assert_eq!(ElementShape::Tri3.node_count(), 3);
        assert_eq!(ElementShape::Quad4.node_count(), 4);
        assert_eq!(ElementShape::Hex8.node_count(), 8);
        assert_eq!(ElementShape::Hex20.node_count(), 20);
        assert_eq!(ElementShape::Beam2.node_count(), 2);
        assert_eq!(ElementShape::Shell4.node_count(), 4);
    }

    #[test]
    fn mesh_dof_count() {
        let mut mesh = Mesh::new();
        mesh.add_node([0.0, 0.0, 0.0]);
        mesh.add_node([1.0, 0.0, 0.0]);
        mesh.add_node([0.0, 1.0, 0.0]);
        mesh.add_node([1.0, 1.0, 0.0]);
        mesh.add_element(vec![0, 1, 2, 3], ElementShape::Quad4);
        assert_eq!(mesh.dof_count(), 8);
    }

    #[test]
    fn cantilever_quad4_matches_beam_theory() {
        let l = 1.0;
        let h = 0.05;
        let p = 1000.0;
        let e = 70.0e9;
        // Use nu = 0 to match Euler-Bernoulli beam theory (plane stress
        // with Poisson contraction stiffens the beam laterally).
        let nu = 0.0;
        let t = 0.01;
        let i = t * h * h * h / 12.0;
        let expected = p * l * l * l / (3.0 * e * i);

        let (mesh, bcs, loads) = cantilever_quad4(l, h, 40, 20, p);
        let mat = Material::new(e, nu, t, 2700.0);
        let result = LinearStaticSolver::new()
            .solve(&mesh, &mat, &bcs, &loads)
            .unwrap();
        let nx = 40usize;
        let ny = 20usize;
        let row = ny / 2;
        let tip_node = row * (nx + 1) + nx;
        let tip_y = result.displacements[tip_node * 2 + 1];

        let rel_err = (tip_y - expected).abs() / expected;
        assert!(
            rel_err < 0.01,
            "tip_y={tip_y}, expected={expected}, rel_err={rel_err}"
        );
    }

    #[test]
    fn cantilever_quad4_reactions_match_applied_load() {
        let (mesh, bcs, loads) = cantilever_quad4(2.0, 0.1, 30, 10, 500.0);
        let mat = Material::new(70.0e9, 0.0, 0.01, 2700.0);
        let result = LinearStaticSolver::new()
            .solve(&mesh, &mat, &bcs, &loads)
            .unwrap();
        let mut ry_sum = 0.0;
        let mut rx_sum = 0.0;
        for (i, bc) in bcs.dirichlet.iter().enumerate() {
            let r = result.reactions[i];
            match bc.component {
                0 => rx_sum += r,
                1 => ry_sum += r,
                _ => {}
            }
        }
        assert!(approx_eq(rx_sum, 0.0, 1.0e-3));
        assert!(approx_eq(ry_sum, -500.0, 5.0));
    }

    #[test]
    fn unsupported_element_returns_error() {
        let mut mesh = Mesh::new();
        mesh.add_node([0.0, 0.0, 0.0]);
        mesh.add_node([1.0, 0.0, 0.0]);
        mesh.add_node([0.0, 1.0, 0.0]);
        mesh.add_node([0.0, 0.0, 1.0]);
        mesh.add_node([1.0, 0.0, 1.0]);
        mesh.add_node([0.0, 1.0, 1.0]);
        mesh.add_element(vec![0, 1, 2, 4, 5, 3], ElementShape::Wedge6);
        let mat = Material::new(70.0e9, 0.3, 0.01, 2700.0);
        let bcs = BoundaryConditions::new();
        let loads = Loads::new();
        let res = LinearStaticSolver::new().solve(&mesh, &mat, &bcs, &loads);
        assert!(matches!(
            res,
            Err(StructuralError::UnsupportedElement { .. })
        ));
    }

    #[test]
    fn quad4_pure_tension_recovers_stress() {
        let mut mesh = Mesh::new();
        let n0 = mesh.add_node([0.0, 0.0, 0.0]);
        let n1 = mesh.add_node([1.0, 0.0, 0.0]);
        let n2 = mesh.add_node([1.0, 1.0, 0.0]);
        let n3 = mesh.add_node([0.0, 1.0, 0.0]);
        mesh.add_element(vec![n0, n1, n2, n3], ElementShape::Quad4);
        let mat = Material::new(100.0, 0.3, 1.0, 1.0);
        let strain = 0.01;
        let mut bcs = BoundaryConditions::new();
        bcs.pin(n0, 0, 0.0);
        bcs.pin(n0, 1, 0.0);
        bcs.pin(n3, 0, 0.0);
        bcs.pin(n3, 1, 0.0);
        bcs.pin(n1, 0, 1.0 * strain);
        bcs.pin(n2, 0, 1.0 * strain);
        let loads = Loads::new();
        let result = LinearStaticSolver::new()
            .solve(&mesh, &mat, &bcs, &loads)
            .unwrap();
        let vm = result.von_mises[0];
        assert!(approx_eq(vm, 1.0, 0.05));
    }

    #[test]
    fn hex8_stiffness_has_zero_rigid_body_modes() {
        let mut mesh = Mesh::new();
        let n0 = mesh.add_node([0.0, 0.0, 0.0]);
        let n1 = mesh.add_node([1.0, 0.0, 0.0]);
        let n2 = mesh.add_node([1.0, 1.0, 0.0]);
        let n3 = mesh.add_node([0.0, 1.0, 0.0]);
        let n4 = mesh.add_node([0.0, 0.0, 1.0]);
        let n5 = mesh.add_node([1.0, 0.0, 1.0]);
        let n6 = mesh.add_node([1.0, 1.0, 1.0]);
        let n7 = mesh.add_node([0.0, 1.0, 1.0]);
        let eid = mesh.add_element(vec![n0, n1, n2, n3, n4, n5, n6, n7], ElementShape::Hex8);
        let mat = Material::new(1.0, 0.3, 1.0, 1.0);
        let ke = hex8_stiffness_pub(&mesh, &mesh.elements[eid], &mat).unwrap();
        // Rigid body translation in x: u = [δ, 0, 0, δ, 0, 0, ...] of length 24.
        let mut u = [0.0; 24];
        for a in 0..8 {
            u[a * 3] = 1.0;
        }
        let mut ku = [0.0; 24];
        for i in 0..24 {
            for j in 0..24 {
                ku[i] += ke[(i, j)] * u[j];
            }
        }
        for (i, &v) in ku.iter().enumerate() {
            assert!(v.abs() < 1.0e-10, "K*u[{i}] = {v} (should be ~0)");
        }
    }
}
