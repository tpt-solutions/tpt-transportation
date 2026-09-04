// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Transport optimization primitives: topology, sizing, and MDO.

pub mod mdo;
pub mod sizing;
pub mod topology;

pub use mdo::{
    aero_structures_demo, AeroDiscipline, CouplingStrategy, Discipline, MdoOptimizer, MdoProblem,
    MdoResult, StructDiscipline,
};
pub use sizing::{SizingMesh, SizingOptimizer, SizingProblem, SizingResult};
pub use topology::{
    TopologyConstraint, TopologyMethod, TopologyObjective, TopologyOptimizer, TopologyProblem,
    TopologyResult,
};
