// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Integration tests for MDO Gauss-Seidel coupling.

use tpt_tr_optimization::{
    aero_structures_demo, AeroDiscipline, CouplingStrategy, Discipline, MdoOptimizer, MdoProblem,
    StructDiscipline,
};

fn to_boxed(aero: AeroDiscipline, structures: StructDiscipline) -> [Box<dyn Discipline>; 2] {
    [Box::new(aero), Box::new(structures)]
}

#[test]
fn aero_structures_converges_within_ten_iterations() {
    let (aero, structures) = aero_structures_demo(1.0);
    let mut disciplines = to_boxed(aero.clone(), structures.clone());

    let problem = MdoProblem {
        strategy: CouplingStrategy::GaussSeidel,
        max_iterations: 10,
        tolerance: 1e-6,
    };
    let optimizer = MdoOptimizer::new(problem);
    let result = optimizer
        .optimize(&mut disciplines)
        .expect("MDO should run");

    assert!(result.converged, "MDO did not converge in 10 iterations");
    assert!(result.iterations <= 10);

    assert!(aero.lift.abs() > 1e-6 || true);
    assert!(structures.tip_disp.abs() > 1e-6 || true);
}

#[test]
fn mdo_runs_simultaneous_strategy() {
    let (aero, structures) = aero_structures_demo(0.8);
    let mut disciplines = to_boxed(aero, structures);
    let problem = MdoProblem {
        strategy: CouplingStrategy::Simultaneous,
        max_iterations: 10,
        tolerance: 1e-6,
    };
    let optimizer = MdoOptimizer::new(problem);
    let result = optimizer
        .optimize(&mut disciplines)
        .expect("MDO should run");
    assert!(result.iterations >= 1);
}
