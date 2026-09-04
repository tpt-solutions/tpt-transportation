// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Browser-callable solver façade.

use serde::{Deserialize, Serialize};
use tpt_tr_structural::fem::{
    BoundaryConditions, Element, ElementShape, LinearStaticSolver, Loads, Material, Mesh, Node,
};
use tpt_tr_optimization::topology::{TopologyOptimizer, TopologyProblem};

use crate::WasmError;

/// Which physics kernel to invoke.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolverKind {
    /// Linear static structural solve.
    Static,
    /// Crash-style explicit integration (placeholder: see Phase 8 tracker).
    Crash,
    /// Topology optimisation.
    Topology,
}

impl SolverKind {
    pub fn from_str(s: &str) -> Option<Self> {
        match s {
            "static" => Some(Self::Static),
            "crash" => Some(Self::Crash),
            "topology" => Some(Self::Topology),
            _ => None,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct StaticInput {
    pub nodes: Vec<[f64; 3]>,
    pub quad4_elements: Vec<[usize; 4]>,
    pub e: f64,
    pub nu: f64,
    pub t: f64,
    pub fixed: Vec<(usize, usize)>,
    pub loads: Vec<(usize, usize, f64)>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopologyInput {
    pub nx: usize,
    pub ny: usize,
    pub element_size: f64,
    pub volume_fraction: f64,
    pub youngs_modulus: f64,
    pub iterations: usize,
}

/// Generic JSON-friendly solver input.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SolverInput {
    Static(StaticInput),
    Crash(StaticInput),
    Topology(TopologyInput),
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SolverOutput {
    pub kind: SolverKind,
    pub message: String,
    pub tip_displacement: Option<f64>,
    pub max_von_mises: Option<f64>,
    pub final_compliance: Option<f64>,
    pub final_volume_fraction: Option<f64>,
    pub iterations: Option<usize>,
}

pub struct WasmTransportSolver {
    kind: SolverKind,
}

impl WasmTransportSolver {
    pub fn new(kind: SolverKind) -> Self {
        Self { kind }
    }

    pub fn run(&self, input: SolverInput) -> Result<SolverOutput, WasmError> {
        match (self.kind, input) {
            (SolverKind::Static, SolverInput::Static(s)) | (SolverKind::Crash, SolverInput::Crash(s)) => {
                let mesh = build_quad4_mesh(s.nodes, s.quad4_elements);
                let mat = Material::new(s.e, s.nu, s.t, 7850.0);
                let mut bcs = BoundaryConditions::new();
                for (node, comp) in s.fixed {
                    bcs.pin(node, comp, 0.0);
                }
                let mut loads = Loads::new();
                for (node, comp, val) in s.loads {
                    loads.push(node, comp, val);
                }
                let result = LinearStaticSolver::new()
                    .solve(&mesh, &mat, &bcs, &loads)
                    .map_err(|e| WasmError::Solver(format!("{e:?}")))?;
                let tip = tip_deflection(&mesh, &result.displacements);
                let vm = result.von_mises.iter().copied().fold(0.0_f64, f64::max);
                let kind = if matches!(self.kind, SolverKind::Crash) { "explicit deferred" } else { "static" };
                Ok(SolverOutput {
                    kind: self.kind,
                    message: format!("{kind} solve complete"),
                    tip_displacement: Some(tip),
                    max_von_mises: Some(vm),
                    final_compliance: None,
                    final_volume_fraction: None,
                    iterations: None,
                })
            }
            (SolverKind::Topology, SolverInput::Topology(s)) => {
                let problem = TopologyProblem {
                    nx: s.nx,
                    ny: s.ny,
                    element_size: s.element_size,
                    volume_fraction: s.volume_fraction,
                    youngs_modulus: s.youngs_modulus,
                    ..Default::default()
                };
                let optimizer = TopologyOptimizer::new(problem);
                let result = optimizer
                    .optimize()
                    .map_err(|e| WasmError::Solver(format!("{e:?}")))?;
                Ok(SolverOutput {
                    kind: SolverKind::Topology,
                    message: "topology optimisation complete".into(),
                    tip_displacement: None,
                    max_von_mises: None,
                    final_compliance: Some(result.final_compliance),
                    final_volume_fraction: Some(s.volume_fraction),
                    iterations: Some(result.iterations),
                })
            }
            _ => Err(WasmError::Solver("input kind does not match solver kind".into())),
        }
    }
}

fn build_quad4_mesh(nodes: Vec<[f64; 3]>, elements: Vec<[usize; 4]>) -> Mesh {
    let nodes = nodes.into_iter().enumerate().map(|(id, x)| Node { id, x }).collect();
    let elements = elements
        .into_iter()
        .enumerate()
        .map(|(id, conn)| Element { id, element_type: ElementShape::Quad4, conn: conn.to_vec() })
        .collect();
    Mesh { nodes, elements }
}

fn tip_deflection(mesh: &Mesh, u: &[f64]) -> f64 {
    let max_x = mesh.nodes.iter().map(|n| n.x[0]).fold(f64::MIN, f64::max);
    let mut best = 0.0_f64;
    for n in &mesh.nodes {
        if (n.x[0] - max_x).abs() < 1e-9 {
            best = best.max(u.get(n.id * 2 + 1).copied().unwrap_or(0.0).abs());
        }
    }
    best
}

#[cfg(test)]
mod tests {
    use super::*;

    fn beam() -> (Vec<[f64; 3]>, Vec<[usize; 4]>) {
        let nx = 8;
        let ny = 2;
        let mut nodes = Vec::new();
        for j in 0..=ny {
            for i in 0..=nx {
                nodes.push([i as f64, j as f64 * 0.1, 0.0]);
            }
        }
        let mut elements = Vec::new();
        for j in 0..ny {
            for i in 0..nx {
                let n0 = j * (nx + 1) + i;
                let n1 = n0 + 1;
                let n2 = n0 + (nx + 1) + 1;
                let n3 = n0 + (nx + 1);
                elements.push([n0, n1, n2, n3]);
            }
        }
        (nodes, elements)
    }

    #[test]
    fn round_trip_static() {
        let (nodes, els) = beam();
        let input = SolverInput::Static(StaticInput {
            nodes,
            quad4_elements: els,
            e: 200e9,
            nu: 0.3,
            t: 0.01,
            fixed: vec![(0, 0), (0, 1), (3, 0), (3, 1), (6, 0), (6, 1)],
            loads: vec![(8, 1, -100.0), (8 + 9, 1, -100.0)],
        });
        let solver = WasmTransportSolver::new(SolverKind::Static);
        let out = solver.run(input).expect("solve");
        assert!(out.max_von_mises.unwrap_or(0.0) > 0.0);
    }

    #[test]
    fn round_trip_topology() {
        let input = SolverInput::Topology(TopologyInput {
            nx: 20,
            ny: 8,
            element_size: 1.0,
            volume_fraction: 0.4,
            youngs_modulus: 1.0,
            iterations: 10,
        });
        let solver = WasmTransportSolver::new(SolverKind::Topology);
        let out = solver.run(input).expect("solve");
        assert!(out.final_compliance.unwrap() > 0.0);
    }

    #[test]
    fn from_json_static() {
        let json = r#"{
            "kind": "static",
            "nodes": [[0,0,0],[1,0,0],[1,1,0],[0,1,0]],
            "quad4_elements": [[0,1,2,3]],
            "e": 200e9, "nu": 0.3, "t": 0.01,
            "fixed": [[0,0],[0,1],[3,0],[3,1]],
            "loads": [[1,1,-100.0],[2,1,-100.0]]
        }"#;
        let out = crate::from_json("static", json).expect("from_json");
        assert!(out.contains("static solve complete"));
    }
}