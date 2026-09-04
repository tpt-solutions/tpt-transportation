// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! `tpt-tr-structural`
//!
//! Structural-mechanics crate for the TPT Transportation workspace. It
//! provides:
//!
//! * [`fem`] — implicit linear static FEM (Quad4 plane-stress, Hex8 3D).
//! * [`explicit`] — explicit central-difference dynamics with element
//!   erosion and an energy balance.
//! * [`contact`] — penalty-method contact definitions.
//! * [`fatigue`] — Miner's rule, mean-stress corrections, and Paris-law
//!   crack growth integration.
//!
//! Everything is intentionally simple and verification-driven. The
//! [`fem::LinearStaticSolver`] is validated against the analytical tip
//! deflection of a cantilever beam and the [`explicit::ExplicitSolver`]
//! against a 1-bar energy-conservation test.

#![forbid(unsafe_code)]
#![allow(missing_docs)]

pub mod contact;
pub mod explicit;
pub mod fatigue;
pub mod fem;

pub use contact::{ContactDefinition, ContactType};
pub use explicit::{EnergyBalance, ExplicitResult, ExplicitSolver, InitialConditions};
pub use fatigue::{
    CrackGrowthResult, FatigueAnalyzer, FatigueLoading, FatigueMethod, MeanStressCorrection,
};
pub use fem::{
    BoundaryConditions, DirichletBC, Element, ElementShape, LinearStaticSolver, Loads, Material,
    Mesh, NodalLoad, Node, StaticAnalysisResult,
};

/// Crate-wide error type for the structural-mechanics modules.
#[derive(Debug, thiserror::Error)]
pub enum StructuralError {
    /// A mesh, BC, or load set referenced an unknown node id.
    #[error("unknown node id {0}")]
    UnknownNode(usize),

    /// A mesh, BC, or load set referenced an unknown element id.
    #[error("unknown element id {0}")]
    UnknownElement(usize),

    /// An element type / dimensionality combination is not supported by
    /// the MVP solver.
    #[error("unsupported element type {element_type:?} for dimensionality {dim}D")]
    UnsupportedElement {
        /// Which element shape was requested.
        element_type: ElementShape,
        /// 2 or 3.
        dim: usize,
    },

    /// The global stiffness matrix was singular even after applying
    /// Dirichlet boundary conditions.
    #[error("singular stiffness matrix after BC application")]
    SingularMatrix,

    /// A material / load / BC parameter was non-finite or otherwise
    /// invalid.
    #[error("invalid value: {message}")]
    Invalid {
        /// Description of the validation failure.
        message: String,
    },
}

/// Convenience [`Result`] alias used throughout the crate.
pub type StructuralResult<T> = Result<T, StructuralError>;

#[cfg(test)]
mod tests {
    #[test]
    fn crate_compiles_with_tests() {
        assert_eq!(2 + 2, 4);
    }
}
