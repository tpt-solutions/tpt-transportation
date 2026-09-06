// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Integration tests for the sizing optimizer.

use tpt_tr_optimization::{SizingMesh, SizingOptimizer, SizingProblem};

#[test]
fn sizing_runs_and_returns_result() {
    let problem = SizingProblem {
        thicknesses: vec![1.0, 1.0, 1.0],
        lower_bound: 0.05,
        upper_bound: 5.0,
        max_displacement: 0.05,
        max_stress: 1.0,
        youngs_modulus: 1.0,
        mesh: SizingMesh {
            nx: 20,
            ny: 4,
            element_size: 1.0,
        },
        element_to_design: (0..(20 * 4)).map(|e| e % 3).collect(),
        tolerance: 1e-4,
        max_iterations: 25,
    };
    let optimizer = SizingOptimizer::new(problem);
    let result = optimizer.optimize().expect("sizing should run");

    assert_eq!(result.thicknesses.len(), 3);
    assert!(result.objective > 0.0);
    assert!(result.iterations > 0);
}
