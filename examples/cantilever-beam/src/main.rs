// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Cantilever beam stress analysis example.
//!
//! Builds a 2-D Quad4 mesh of a cantilever beam, applies an end load,
//! solves the linear static problem, and compares the tip deflection
//! against the Euler-Bernoulli analytical solution:
//!
//!     δ_tip = P·L³ / (3·E·I)
//!
//! Run with: `cargo run -p cantilever-beam`.

use tpt_tr_structural::fem::{
    BoundaryConditions, Element, ElementShape, LinearStaticSolver, Loads, Material, Mesh, Node,
};

const L: f64 = 10.0;
const H: f64 = 1.0;
const NX: usize = 20;
const NY: usize = 4;
const E: f64 = 200e9;
const NU: f64 = 0.3;
const T: f64 = 0.01;
const P: f64 = 1000.0;

fn build_mesh() -> (Mesh, usize, usize) {
    let mut nodes = Vec::new();
    for j in 0..=NY {
        for i in 0..=NX {
            nodes.push(Node {
                id: j * (NX + 1) + i,
                x: [i as f64 * L / NX as f64, j as f64 * H / NY as f64, 0.0],
            });
        }
    }
    let mut elements = Vec::new();
    for j in 0..NY {
        for i in 0..NX {
            let n0 = j * (NX + 1) + i;
            let n1 = n0 + 1;
            let n2 = n0 + (NX + 1) + 1;
            let n3 = n0 + (NX + 1);
            elements.push(Element {
                id: j * NX + i,
                element_type: ElementShape::Quad4,
                conn: vec![n0, n1, n2, n3],
            });
        }
    }
    (Mesh { nodes, elements }, NX + 1, NY + 1)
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

fn main() {
    let (mesh, nx1, ny1) = build_mesh();
    let mat = Material::new(E, NU, T, 7850.0);

    let mut bcs = BoundaryConditions::new();
    for j in 0..ny1 {
        let id = j * nx1;
        bcs.pin(id, 0, 0.0);
        bcs.pin(id, 1, 0.0);
    }

    let mut loads = Loads::new();
    for j in 0..ny1 {
        let id = j * nx1 + NX;
        loads.push(id, 1, -P / ny1 as f64);
    }

    let solver = LinearStaticSolver::new();
    let result = solver.solve(&mesh, &mat, &bcs, &loads).expect("solve");

    let tip = tip_deflection(&result.displacements, &mesh);
    let vm = result.von_mises.iter().copied().fold(0.0_f64, f64::max);

    let i = T * H.powi(3) / 12.0;
    let analytical = P * L.powi(3) / (3.0 * E * i);

    println!(
        "Mesh: {} nodes, {} quad4 elements",
        mesh.nodes.len(),
        mesh.elements.len()
    );
    println!("Tip deflection (FEM):    {:.6e} m", tip);
    println!("Tip deflection (analyt): {:.6e} m", analytical);
    println!("Max von Mises stress:    {:.3e} Pa", vm);
    let rel = ((tip - analytical) / analytical).abs();
    println!("Relative error:          {:.2}%", rel * 100.0);

    assert!(
        rel < 0.05,
        "FEM tip deflection diverges from Euler-Bernoulli by > 5%"
    );
    println!("OK: within 5% of analytical Euler-Bernoulli.");
}
