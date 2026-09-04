// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Multidisciplinary Design Optimization (MDO).

use serde::{Deserialize, Serialize};
use thiserror::Error;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CouplingStrategy {
    Sequential,
    Simultaneous,
    GaussSeidel,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MdoProblem {
    pub strategy: CouplingStrategy,
    pub max_iterations: usize,
    pub tolerance: f64,
}

impl Default for MdoProblem {
    fn default() -> Self {
        Self {
            strategy: CouplingStrategy::GaussSeidel,
            max_iterations: 50,
            tolerance: 1e-6,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MdoResult {
    pub iterations: usize,
    pub converged: bool,
    pub residual_history: Vec<f64>,
}

/// A single discipline in the coupled analysis.
pub trait Discipline: Send {
    /// Stable identifier for diagnostics.
    fn name(&self) -> &str;

    /// Set the discipline-local design variables.
    fn set_design(&mut self, x: &[f64]);

    /// Set the coupled inputs coming from other disciplines.
    fn set_coupling(&mut self, inputs: &[f64]);

    /// Evaluate the discipline, populating its outputs (accessible via
    /// `outputs`).
    fn evaluate(&mut self) -> Result<(), MdoError>;

    /// Read-only view of this discipline's coupling outputs.
    fn outputs(&self) -> Vec<f64>;

    /// Local design variable count.
    fn num_design(&self) -> usize;
}

#[derive(Debug, Error)]
pub enum MdoError {
    #[error("discipline {0} failed: {1}")]
    Discipline(String, String),
    #[error("coupling size mismatch: expected {expected}, got {actual}")]
    CouplingSize { expected: usize, actual: usize },
}

#[derive(Debug, Clone)]
pub struct MdoOptimizer {
    problem: MdoProblem,
}

impl MdoOptimizer {
    pub fn new(problem: MdoProblem) -> Self {
        Self { problem }
    }

    pub fn optimize(
        &self,
        disciplines: &mut [Box<dyn Discipline>],
    ) -> Result<MdoResult, MdoError> {
        match self.problem.strategy {
            CouplingStrategy::Sequential => self.sequential(disciplines),
            CouplingStrategy::Simultaneous => self.simultaneous(disciplines),
            CouplingStrategy::GaussSeidel => self.gauss_seidel(disciplines),
        }
    }

    /// Single forward sweep; no iteration. Used as a baseline.
    fn sequential(
        &self,
        disciplines: &mut [Box<dyn Discipline>],
    ) -> Result<MdoResult, MdoError> {
        for d in disciplines.iter_mut() {
            d.evaluate()?;
        }
        Ok(MdoResult {
            iterations: 1,
            converged: true,
            residual_history: vec![0.0],
        })
    }

    /// Gauss-Seidel fixed-point iteration: each discipline sees the most
    /// recent outputs of its predecessors. Convergence when the maximum
    /// change in any discipline's outputs falls below tolerance.
    fn gauss_seidel(
        &self,
        disciplines: &mut [Box<dyn Discipline>],
    ) -> Result<MdoResult, MdoError> {
        let mut history = Vec::with_capacity(self.problem.max_iterations + 1);

        // Initial forward pass.
        for d in disciplines.iter_mut() {
            d.evaluate()?;
        }
        let mut prev: Vec<Vec<f64>> = disciplines.iter().map(|d| d.outputs()).collect();
        history.push(0.0);

        let mut converged = false;
        let mut iter = 0;

        for it in 0..self.problem.max_iterations {
            iter = it + 1;

            let mut new_outputs: Vec<Vec<f64>> = Vec::with_capacity(disciplines.len());
            for (i, d) in disciplines.iter_mut().enumerate() {
                // Build coupling from the most recent outputs of every OTHER
                // discipline (Gauss-Seidel: predecessors use the latest
                // values from this same iteration, successors keep last
                // iterate's outputs).
                let mut coupling = Vec::new();
                for (j, out) in new_outputs.iter().enumerate() {
                    if j != i {
                        coupling.extend(out.iter().copied());
                    }
                }
                if coupling.is_empty() {
                    // No other discipline yet; build from `prev` minus self.
                    for (j, out) in prev.iter().enumerate() {
                        if j != i {
                            coupling.extend(out.iter().copied());
                        }
                    }
                }
                d.set_coupling(&coupling);
                d.evaluate()?;
                new_outputs.push(d.outputs());
            }

            let mut max_change = 0.0_f64;
            for (i, out) in new_outputs.iter().enumerate() {
                for (a, b) in out.iter().zip(prev[i].iter()) {
                    max_change = max_change.max((a - b).abs());
                }
            }
            history.push(max_change);

            prev = new_outputs;

            if max_change < self.problem.tolerance {
                converged = true;
                break;
            }
        }

        Ok(MdoResult {
            iterations: iter,
            converged,
            residual_history: history,
        })
    }

    /// Simultaneous (Jacobi) fixed-point iteration: each discipline is
    /// evaluated using the previous iterate's coupling values.
    fn simultaneous(
        &self,
        disciplines: &mut [Box<dyn Discipline>],
    ) -> Result<MdoResult, MdoError> {
        let mut history = Vec::with_capacity(self.problem.max_iterations + 1);

        for d in disciplines.iter_mut() {
            d.evaluate()?;
        }
        let mut prev: Vec<Vec<f64>> = disciplines.iter().map(|d| d.outputs()).collect();
        history.push(0.0);

        let mut converged = false;
        let mut iter = 0;

        for it in 0..self.problem.max_iterations {
            iter = it + 1;
            for (i, d) in disciplines.iter_mut().enumerate() {
                let coupling: Vec<f64> = prev
                    .iter()
                    .take(i)
                    .flat_map(|v| v.iter().copied())
                    .collect();
                d.set_coupling(&coupling);
                d.evaluate()?;
            }
            let new_outputs: Vec<Vec<f64>> = disciplines.iter().map(|d| d.outputs()).collect();

            let mut max_change = 0.0_f64;
            for (i, out) in new_outputs.iter().enumerate() {
                for (a, b) in out.iter().zip(prev[i].iter()) {
                    max_change = max_change.max((a - b).abs());
                }
            }
            history.push(max_change);
            prev = new_outputs;

            if max_change < self.problem.tolerance {
                converged = true;
                break;
            }
        }

        Ok(MdoResult {
            iterations: iter,
            converged,
            residual_history: history,
        })
    }
}

// -- Demo disciplines (Aerodynamics -> Structures -> Aerodynamics) -------

/// Simplified aerodynamics discipline: lift coefficient is a linear
/// function of the wing's effective shape parameter, modified by the
/// structural tip deflection (coupled input).
#[derive(Debug, Clone)]
pub struct AeroDiscipline {
    pub design: Vec<f64>,
    pub tip_disp: f64,
    pub lift: f64,
    pub drag: f64,
}

impl AeroDiscipline {
    pub fn new(design: Vec<f64>) -> Self {
        Self {
            design,
            tip_disp: 0.0,
            lift: 0.0,
            drag: 0.0,
        }
    }
}

impl Discipline for AeroDiscipline {
    fn name(&self) -> &str {
        "Aerodynamics"
    }

    fn set_design(&mut self, x: &[f64]) {
        self.design = x.to_vec();
    }

    fn set_coupling(&mut self, inputs: &[f64]) {
        // Coupling input = structural tip displacement.
        self.tip_disp = inputs.first().copied().unwrap_or(0.0);
    }

    fn evaluate(&mut self) -> Result<(), MdoError> {
        // Toy model: CL ~ design parameter - coupling penalty.
        let shape = self.design.first().copied().unwrap_or(1.0);
        self.lift = 0.5 * shape - 0.3 * self.tip_disp.abs();
        self.drag = 0.02 + 0.05 * shape * shape;
        Ok(())
    }

    fn outputs(&self) -> Vec<f64> {
        vec![self.lift, self.drag]
    }

    fn num_design(&self) -> usize {
        self.design.len()
    }
}

/// Simplified structures discipline: tip deflection is a function of the
/// aerodynamic load (lift) minus a stiffness contribution from the design
/// parameter.
#[derive(Debug, Clone)]
pub struct StructDiscipline {
    pub design: Vec<f64>,
    pub lift: f64,
    pub drag: f64,
    pub tip_disp: f64,
}

impl StructDiscipline {
    pub fn new(design: Vec<f64>) -> Self {
        Self {
            design,
            lift: 0.0,
            drag: 0.0,
            tip_disp: 0.0,
        }
    }
}

impl Discipline for StructDiscipline {
    fn name(&self) -> &str {
        "Structures"
    }

    fn set_design(&mut self, x: &[f64]) {
        self.design = x.to_vec();
    }

    fn set_coupling(&mut self, inputs: &[f64]) {
        self.lift = inputs.first().copied().unwrap_or(0.0);
        self.drag = inputs.get(1).copied().unwrap_or(0.0);
    }

    fn evaluate(&mut self) -> Result<(), MdoError> {
        let stiff = self.design.first().copied().unwrap_or(1.0).max(0.1);
        // Coupled equilibrium: tip_disp = lift / (stiff * K0), with K0 chosen
        // so the fixed point lies in a reasonable range.
        self.tip_disp = self.lift / (4.0 * stiff);
        Ok(())
    }

    fn outputs(&self) -> Vec<f64> {
        vec![self.tip_disp]
    }

    fn num_design(&self) -> usize {
        self.design.len()
    }
}

/// Build the canonical aero-structures demo pair.
pub fn aero_structures_demo(design: f64) -> (AeroDiscipline, StructDiscipline) {
    (
        AeroDiscipline::new(vec![design]),
        StructDiscipline::new(vec![design]),
    )
}
