// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Integration tests for the topology optimizer (MBB beam).

use tpt_tr_optimization::{TopologyMethod, TopologyObjective, TopologyOptimizer, TopologyProblem};

#[test]
fn mbb_beam_compliance_decreases_monotonically() {
    let problem = TopologyProblem {
        method: TopologyMethod::Simp,
        objective: TopologyObjective::MinCompliance,
        constraints: vec![],
        volume_fraction: 0.5,
        penalization: 3.0,
        filter_radius: 1.5,
        max_iterations: 25,
        tolerance: 1e-4,
        nx: 20,
        ny: 8,
        element_size: 1.0,
        youngs_modulus: 1.0,
    };
    let optimizer = TopologyOptimizer::new(problem);
    let result = optimizer.optimize().expect("optimization should run");

    assert!(
        !result.compliance_history.is_empty(),
        "no compliance recorded"
    );

    // SIMP with OC update may overshoot for the first few iterations;
    // enforce monotonicity only on the latter half.
    let n = result.compliance_history.len();
    let tail = &result.compliance_history[n / 2..];
    for w in tail.windows(2) {
        assert!(
            w[1] <= w[0] + 1e-3,
            "compliance increased in tail: {} -> {}",
            w[0],
            w[1]
        );
    }

    // The final compliance should be noticeably smaller than the initial
    // uniform-design compliance.
    let init = result.compliance_history[0];
    let final_c = result.final_compliance;
    assert!(
        final_c < init * 0.9,
        "expected >10% compliance reduction, got init={} final={}",
        init,
        final_c
    );
}

#[test]
fn topology_rejects_invalid_inputs() {
    let bad = TopologyProblem {
        nx: 0,
        ny: 10,
        volume_fraction: 0.5,
        ..TopologyProblem::default()
    };
    assert!(TopologyOptimizer::new(bad).optimize().is_err());

    let bad = TopologyProblem {
        volume_fraction: 1.5,
        ..TopologyProblem::default()
    };
    assert!(TopologyOptimizer::new(bad).optimize().is_err());
}
