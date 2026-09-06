// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Browser-callable solver façade.

use serde::{Deserialize, Serialize};
use tpt_tr_optimization::topology::{TopologyOptimizer, TopologyProblem};
use tpt_tr_structural::{
    explicit::{ExplicitSolver, InitialConditions},
    fem::{
        BoundaryConditions, Element, ElementShape, LinearStaticSolver, Loads, Material, Mesh, Node,
    },
};

use crate::WasmError;

/// Which physics kernel to invoke.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum SolverKind {
    /// Linear static structural solve.
    Static,
    /// Crash-style explicit central-difference integration.
    Crash,
    /// Topology optimisation.
    Topology,
}

impl std::str::FromStr for SolverKind {
    type Err = ();

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "static" => Ok(Self::Static),
            "crash" => Ok(Self::Crash),
            "topology" => Ok(Self::Topology),
            _ => Err(()),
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

/// Input for the explicit crash solve: a Hex8 mesh, a constant
/// material, and per-node initial velocities (length `3 * nodes.len()`).
/// Element erosion is active when `erosion_limit > 0`.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CrashInput {
    pub nodes: Vec<[f64; 3]>,
    pub hex8_elements: Vec<[usize; 8]>,
    pub e: f64,
    pub nu: f64,
    pub rho: f64,
    pub initial_velocities: Vec<f64>,
    pub n_steps: usize,
    pub erosion_limit: f64,
}

/// Generic JSON-friendly solver input.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case")]
pub enum SolverInput {
    Static(StaticInput),
    Crash(CrashInput),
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

    // Crash-path outputs (None/empty for static & topology).
    pub max_resultant_displacement: Option<f64>,
    pub max_resultant_velocity: Option<f64>,
    pub max_resultant_acceleration: Option<f64>,
    pub eroded_elements: Vec<usize>,
    pub final_kinetic_energy: Option<f64>,
    pub final_internal_energy: Option<f64>,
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
            (SolverKind::Static, SolverInput::Static(s)) => {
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
                Ok(SolverOutput {
                    kind: SolverKind::Static,
                    message: "static solve complete".into(),
                    tip_displacement: Some(tip),
                    max_von_mises: Some(vm),
                    final_compliance: None,
                    final_volume_fraction: None,
                    iterations: None,
                    max_resultant_displacement: Some(tip),
                    max_resultant_velocity: None,
                    max_resultant_acceleration: None,
                    eroded_elements: Vec::new(),
                    final_kinetic_energy: None,
                    final_internal_energy: None,
                })
            }
            (SolverKind::Crash, SolverInput::Crash(s)) => crash_solve(s),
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
                    max_resultant_displacement: None,
                    max_resultant_velocity: None,
                    max_resultant_acceleration: None,
                    eroded_elements: Vec::new(),
                    final_kinetic_energy: None,
                    final_internal_energy: None,
                })
            }
            _ => Err(WasmError::Solver(
                "input kind does not match solver kind".into(),
            )),
        }
    }
}

fn crash_solve(input: CrashInput) -> Result<SolverOutput, WasmError> {
    if input.hex8_elements.is_empty() {
        return Err(WasmError::Solver(
            "crash solve requires at least one hex8 element".into(),
        ));
    }
    let n_nodes = input.nodes.len();
    if n_nodes == 0 {
        return Err(WasmError::Solver(
            "crash solve requires at least one node".into(),
        ));
    }
    if input.initial_velocities.len() != 3 * n_nodes {
        return Err(WasmError::Solver(format!(
            "initial_velocities length {} != 3 * nodes {}",
            input.initial_velocities.len(),
            n_nodes
        )));
    }
    let mesh = build_hex8_mesh(input.nodes, input.hex8_elements);
    let material = Material::new(input.e, input.nu, 0.0, input.rho);
    let ics = InitialConditions {
        displacements: vec![0.0; 3 * n_nodes],
        velocities: input.initial_velocities,
        accelerations: vec![0.0; 3 * n_nodes],
    };
    let mut solver = ExplicitSolver::new();
    solver.n_steps = input.n_steps.max(1);
    if input.erosion_limit > 0.0 {
        solver.erosion_limit = input.erosion_limit;
    }
    let result = solver
        .solve(&mesh, &material, &ics)
        .map_err(|e| WasmError::Solver(format!("{e:?}")))?;
    let max_disp = max_node_magnitude(n_nodes, &result.displacements);
    let max_vel = max_node_magnitude(n_nodes, &result.velocities);
    let max_acc = max_node_magnitude(n_nodes, &result.accelerations);
    let last = result.energy_history.last().copied().unwrap_or_default();
    Ok(SolverOutput {
        kind: SolverKind::Crash,
        message: "explicit crash solve complete".into(),
        tip_displacement: Some(max_disp),
        max_von_mises: None,
        final_compliance: None,
        final_volume_fraction: None,
        iterations: Some(result.energy_history.len()),
        max_resultant_displacement: Some(max_disp),
        max_resultant_velocity: Some(max_vel),
        max_resultant_acceleration: Some(max_acc),
        eroded_elements: result.eroded_elements,
        final_kinetic_energy: Some(last.kinetic),
        final_internal_energy: Some(last.internal),
    })
}

fn max_node_magnitude(n_nodes: usize, v: &[f64]) -> f64 {
    let mut m = 0.0_f64;
    for i in 0..n_nodes {
        let mag = (v[i * 3].powi(2) + v[i * 3 + 1].powi(2) + v[i * 3 + 2].powi(2)).sqrt();
        m = m.max(mag);
    }
    m
}

fn build_quad4_mesh(nodes: Vec<[f64; 3]>, elements: Vec<[usize; 4]>) -> Mesh {
    let nodes = nodes
        .into_iter()
        .enumerate()
        .map(|(id, x)| Node { id, x })
        .collect();
    let elements = elements
        .into_iter()
        .enumerate()
        .map(|(id, conn)| Element {
            id,
            element_type: ElementShape::Quad4,
            conn: conn.to_vec(),
        })
        .collect();
    Mesh { nodes, elements }
}

fn build_hex8_mesh(nodes: Vec<[f64; 3]>, elements: Vec<[usize; 8]>) -> Mesh {
    let nodes = nodes
        .into_iter()
        .enumerate()
        .map(|(id, x)| Node { id, x })
        .collect();
    let elements = elements
        .into_iter()
        .enumerate()
        .map(|(id, conn)| Element {
            id,
            element_type: ElementShape::Hex8,
            conn: conn.to_vec(),
        })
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

    /// Two stacked Hex8 bricks forming a 2x1x1 bar.
    fn hex_bar() -> (Vec<[f64; 3]>, Vec<[usize; 8]>) {
        let mut nodes = Vec::new();
        for z in 0..2 {
            for y in 0..2 {
                for x in 0..3 {
                    nodes.push([x as f64, y as f64, z as f64]);
                }
            }
        }
        // 12 nodes: x fast, then y, then z.
        // Brick 1 spans x0-x1 at both y/z corners.
        let corner = |x: usize, y: usize, z: usize| z * 6 + y * 3 + x;
        let e0 = [
            corner(0, 0, 0),
            corner(1, 0, 0),
            corner(1, 1, 0),
            corner(0, 1, 0),
            corner(0, 0, 1),
            corner(1, 0, 1),
            corner(1, 1, 1),
            corner(0, 1, 1),
        ];
        let e1 = [
            corner(1, 0, 0),
            corner(2, 0, 0),
            corner(2, 1, 0),
            corner(1, 1, 0),
            corner(1, 0, 1),
            corner(2, 0, 1),
            corner(2, 1, 1),
            corner(1, 1, 1),
        ];
        (nodes, vec![e0, e1])
    }

    #[test]
    fn round_trip_crash() {
        let (nodes, els) = hex_bar();
        let n = nodes.len();
        let mut velocities = vec![0.0; 3 * n];
        // Left column nodes at rest, right column nodes moving left:
        // a longitudinal impulse that deforms the bar.
        for (i, _) in nodes.iter().enumerate() {
            let x = nodes[i][0];
            if x > 1.9 {
                velocities[3 * i] = -20.0;
            }
        }
        let input = SolverInput::Crash(CrashInput {
            nodes,
            hex8_elements: els,
            e: 70e9,
            nu: 0.33,
            rho: 2700.0,
            initial_velocities: velocities,
            n_steps: 40,
            erosion_limit: 0.0,
        });
        let solver = WasmTransportSolver::new(SolverKind::Crash);
        let out = solver.run(input).expect("solve");
        assert!(out.message.contains("crash"), "{}", out.message);
        assert!(out.max_resultant_acceleration.unwrap() > 0.0);
        assert!(out.max_resultant_displacement.unwrap() > 0.0);
        assert!(out.final_kinetic_energy.unwrap() > 0.0);
    }

    #[test]
    fn from_json_crash() {
        // Single unit brick, uniform +x velocity: rigid-body motion, so
        // total energy must be conserved and nothing erodes.
        let json = r#"{
            "kind": "crash",
            "nodes": [[0,0,0],[1,0,0],[1,1,0],[0,1,0],[0,0,1],[1,0,1],[1,1,1],[0,1,1]],
            "hex8_elements": [[0,1,2,3,4,5,6,7]],
            "e": 70e9, "nu": 0.33, "rho": 2700.0,
            "initial_velocities": [5,0,0, 5,0,0, 5,0,0, 5,0,0, 5,0,0, 5,0,0, 5,0,0, 5,0,0],
            "n_steps": 10,
            "erosion_limit": 0.0
        }"#;
        let out = crate::from_json("crash", json).expect("from_json");
        assert!(out.contains("explicit crash solve complete"));
        assert!(out.contains("eroded_elements"));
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
