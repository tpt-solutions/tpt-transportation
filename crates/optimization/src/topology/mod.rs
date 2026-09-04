// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Topology optimization primitives.

use serde::{Deserialize, Serialize};
use thiserror::Error;

pub mod fem;
pub mod simp;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum TopologyMethod {
    Simp,
    LevelSet,
    Eso,
    Beso,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum TopologyObjective {
    MinCompliance,
    MaxStiffness,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum TopologyConstraint {
    VolumeFraction,
    Displacement,
    Stress,
    Frequency,
    Manufacturing,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopologyProblem {
    pub method: TopologyMethod,
    pub objective: TopologyObjective,
    pub constraints: Vec<TopologyConstraint>,
    pub volume_fraction: f64,
    pub penalization: f64,
    pub filter_radius: f64,
    pub max_iterations: usize,
    pub tolerance: f64,
    /// Number of elements along x and y.
    pub nx: usize,
    pub ny: usize,
    /// Element edge length.
    pub element_size: f64,
    /// Young's modulus of the solid material.
    pub youngs_modulus: f64,
}

impl Default for TopologyProblem {
    fn default() -> Self {
        Self {
            method: TopologyMethod::Simp,
            objective: TopologyObjective::MinCompliance,
            constraints: vec![TopologyConstraint::VolumeFraction],
            volume_fraction: 0.5,
            penalization: 3.0,
            filter_radius: 1.5,
            max_iterations: 50,
            tolerance: 1e-3,
            nx: 60,
            ny: 20,
            element_size: 1.0,
            youngs_modulus: 1.0,
        }
    }
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct TopologyResult {
    pub densities: Vec<f64>,
    pub compliance_history: Vec<f64>,
    pub iterations: usize,
    pub converged: bool,
    pub final_compliance: f64,
}

#[derive(Debug, Error)]
pub enum TopologyError {
    #[error("invalid input: {0}")]
    InvalidInput(String),
}

pub use simp::TopologyOptimizer;
