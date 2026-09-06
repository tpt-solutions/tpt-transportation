// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! SIMP topology optimization for a drone wing (MBB-style 60x20 mesh).
//!
//! The optimization domain is a rectangular 60 x 20 structured
//! element mesh with the standard MBB half-model boundary conditions
//! (symmetry on the left edge, pin at the bottom-right corner, unit
//! downward load at the top-left corner). The optimizer uses SIMP
//! density update with a 1.5-element density filter and aims at a
//! 0.4 volume fraction. 30 OC iterations are performed.
//!
//! Run with: `cargo run -p drone-wing-topology --release`.

use tpt_tr_optimization::topology::{
    TopologyConstraint, TopologyMethod, TopologyObjective, TopologyOptimizer, TopologyProblem,
};

const NX: usize = 60;
const NY: usize = 20;
const ELEMENT_SIZE: f64 = 1.0;
const VOLUME_FRACTION: f64 = 0.4;
const MAX_ITERATIONS: usize = 30;
const PENALIZATION: f64 = 3.0;
const FILTER_RADIUS: f64 = 1.5;
const YOUNGS_MODULUS: f64 = 1.0;

fn main() {
    let problem = TopologyProblem {
        method: TopologyMethod::Simp,
        objective: TopologyObjective::MinCompliance,
        constraints: vec![TopologyConstraint::VolumeFraction],
        volume_fraction: VOLUME_FRACTION,
        penalization: PENALIZATION,
        filter_radius: FILTER_RADIUS,
        max_iterations: MAX_ITERATIONS,
        tolerance: 1.0e-3,
        nx: NX,
        ny: NY,
        element_size: ELEMENT_SIZE,
        youngs_modulus: YOUNGS_MODULUS,
    };

    let optimizer = TopologyOptimizer::new(problem);
    let result = optimizer.optimize().expect("topology optimization");

    let n_elem = (NX * NY) as f64;
    let vf_actual: f64 = result.densities.iter().sum::<f64>() / n_elem;
    let n_full = result.densities.iter().filter(|&&x| x > 0.95).count();
    let n_void = result.densities.iter().filter(|&&x| x < 0.05).count();

    println!("SIMP topology optimization: MBB-style drone wing");
    println!("  Mesh:               {NX} x {NY} = {} elements", NX * NY);
    println!("  Target volume frac: {VOLUME_FRACTION:.2}");
    println!("  Iterations run:     {}", result.iterations);
    println!("  Converged:          {}", result.converged);
    println!(
        "  Initial compliance: {:.6e}",
        result.compliance_history.first().copied().unwrap_or(0.0)
    );
    println!("  Final compliance:   {:.6e}", result.final_compliance);
    println!("  Achieved volume:    {:.3}", vf_actual);
    println!("  Full elements (>0.95):  {}", n_full);
    println!("  Void elements (<0.05):  {}", n_void);

    let c0 = result.compliance_history.first().copied().unwrap_or(1.0);
    let reduction = (c0 - result.final_compliance) / c0 * 100.0;
    println!("  Compliance drop:    {reduction:.1}%");

    assert!(result.final_compliance > 0.0);
    assert!(result.final_compliance.is_finite());
    assert!(
        (vf_actual - VOLUME_FRACTION).abs() < 0.05,
        "achieved volume fraction {vf_actual} too far from target"
    );
    println!("OK: SIMP topology optimization complete.");
}
