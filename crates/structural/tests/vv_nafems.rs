// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Verification & Validation tests against NAFEMS benchmarks.
//!
//! References are loaded from `test-data/golden/nafems/*.toml` via the
//! shared loader in `tpt_tr_core::vv_loader`.

use tpt_tr_core::{assert_close, GoldenCase};
use tpt_tr_structural::fem::{
    BoundaryConditions, Element, ElementShape, LinearStaticSolver, Loads, Material, Mesh, Node,
};

fn build_cantilever_quad4(length: f64, height: f64, nx: usize, ny: usize) -> Mesh {
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push(Node {
                id: j * (nx + 1) + i,
                x: [
                    i as f64 * length / nx as f64,
                    j as f64 * height / ny as f64,
                    0.0,
                ],
            });
        }
    }
    let mut elements = Vec::new();
    for j in 0..ny {
        for i in 0..nx {
            let n0 = j * (nx + 1) + i;
            let n1 = n0 + 1;
            let n2 = n0 + (nx + 1) + 1;
            let n3 = n0 + (nx + 1);
            elements.push(Element {
                id: j * nx + i,
                element_type: ElementShape::Quad4,
                conn: vec![n0, n1, n2, n3],
            });
        }
    }
    Mesh { nodes, elements }
}

fn tip_deflection(u: &[f64], mesh: &Mesh) -> f64 {
    let max_x = mesh.nodes.iter().map(|n| n.x[0]).fold(f64::MIN, f64::max);
    let mut best = 0.0_f64;
    for n in &mesh.nodes {
        if (n.x[0] - max_x).abs() < 1e-9 {
            best = best.max(u.get(n.id * 2 + 1).copied().unwrap_or(0.0).abs());
        }
    }
    best
}

#[test]
fn nafems_le1_cantilever_tip_deflection() {
    let case = GoldenCase::load("nafems", "le1-cantilever");
    let e_pa = case.input_f64("E_pa");
    let nu = case.input_f64("nu");
    let l = case.input_f64("length_m");
    let h = case.input_f64("height_m");
    let w = case.input_f64("width_m");
    let p = case.input_f64("load_n");

    let nx = 40;
    let ny = 8;
    let mesh = build_cantilever_quad4(l, h, nx, ny);
    let mat = Material::new(e_pa, nu, w, 7850.0);

    let mut bcs = BoundaryConditions::new();
    for j in 0..=ny {
        let id = j * (nx + 1);
        bcs.pin(id, 0, 0.0);
        bcs.pin(id, 1, 0.0);
    }

    let mut loads = Loads::new();
    for j in 0..=ny {
        let id = j * (nx + 1) + nx;
        loads.push(id, 1, -p / w / (ny + 1) as f64);
    }

    let result = LinearStaticSolver::new()
        .solve(&mesh, &mat, &bcs, &loads)
        .expect("solve");

    let tip = tip_deflection(&result.displacements, &mesh);
    let reference_mag = case.ref_f64("displacement_tip_y_m").abs();
    assert_close(reference_mag, tip, case.meta.tolerance, "tip_y");
}
