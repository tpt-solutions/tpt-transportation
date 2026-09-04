// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Minimal benchmark placeholder for the cantilever-beam solver path.
//!
//! This intentionally avoids pulling in the `criterion` dependency so it
//! compiles inside the `cargo test --workspace` green path. Real benchmarks
//! can be added by enabling `criterion` as an optional dep in a follow-up.

use std::time::Instant;
use tpt_tr_structural::fem::{
    BoundaryConditions, Element, ElementShape, LinearStaticSolver, Loads, Material, Mesh, Node,
};

fn build_mesh(l: f64, h: f64, nx: usize, ny: usize) -> Mesh {
    let mut nodes = Vec::new();
    for j in 0..=ny {
        for i in 0..=nx {
            nodes.push(Node {
                id: j * (nx + 1) + i,
                x: [i as f64 * l / nx as f64, j as f64 * h / ny as f64, 0.0],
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

fn run_once(nx: usize, ny: usize) -> std::time::Duration {
    let mesh = build_mesh(10.0, 1.0, nx, ny);
    let mat = Material::new(200e9, 0.3, 0.01, 7850.0);
    let mut bcs = BoundaryConditions::new();
    for j in 0..=ny {
        let id = j * (nx + 1);
        bcs.pin(id, 0, 0.0);
        bcs.pin(id, 1, 0.0);
    }
    let mut loads = Loads::new();
    for j in 0..=ny {
        let id = j * (nx + 1) + nx;
        loads.push(id, 1, -100.0);
    }
    let solver = LinearStaticSolver::new();
    let start = Instant::now();
    let _ = solver.solve(&mesh, &mat, &bcs, &loads).expect("solve");
    start.elapsed()
}

fn main() {
    println!("Cantilever FEM timing");
    for (nx, ny) in [(20usize, 4usize), (40, 8), (80, 16)] {
        let mesh = build_mesh(10.0, 1.0, nx, ny);
        let n_dof = mesh.nodes.len() * 2;
        let mut total = std::time::Duration::ZERO;
        const N: usize = 5;
        for _ in 0..N {
            total += run_once(nx, ny);
        }
        let avg = total / N as u32;
        println!(
            "  {nx}x{ny}  (nodes={}, dofs={n_dof}): avg {} ms over {N} runs",
            mesh.nodes.len(),
            avg.as_secs_f64() * 1000.0
        );
    }
}