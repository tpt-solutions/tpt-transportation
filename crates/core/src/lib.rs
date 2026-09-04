// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! `tpt-tr-core`
//!
//! Foundation crate for the TPT Transportation workspace. Provides the
//! shared domain types — vehicles, coordinate frames, mass properties,
//! component tree, and unit conventions — used by every other crate and
//! example in the workspace.
//!
//! This crate is intentionally `serde` + `thiserror` only; it depends on
//! no other workspace crates so it can sit at the bottom of the
//! dependency graph.
//!
//! # Example
//!
//! ```
//! use tpt_tr_core::{Vehicle, VehicleType, AerospaceCategory, MassProperties, CoordinateFrame};
//!
//! let mass = MassProperties {
//!     mass: 1200.0,
//!     com: [0.0, 0.0, 0.0],
//!     inertia_tensor: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
//! };
//!
//! let veh = Vehicle {
//!     id: "N123AB".into(),
//!     name: "Cessna 172".into(),
//!     kind: VehicleType::Aerospace(AerospaceCategory::FixedWing),
//!     frame: CoordinateFrame::Body,
//!     mass,
//! };
//! assert_eq!(veh.mass.mass, 1200.0);
//! ```

#![forbid(unsafe_code)]
#![warn(missing_docs)]

pub mod component;
pub mod coordinate;
pub mod units;
pub mod vehicle;
pub mod vv_loader;

pub use component::{Component, ComponentId, ComponentKind, ComponentTree};
pub use coordinate::{CoordinateFrame, Point3, Vector3};
pub use units::*;
pub use vehicle::{
    AerospaceCategory, AutomotiveCategory, MaritimeCategory, MassProperties, RailCategory,
    SpaceCategory, Vehicle, VehicleType,
};
pub use vv_loader::{assert_close, golden_path, GoldenCase, GoldenMeta};

/// Crate-wide error type.
#[derive(Debug, thiserror::Error)]
pub enum CoreError {
    /// A numeric computation produced a non-finite value (NaN or ±∞).
    #[error("non-finite value encountered in {context}")]
    NonFinite {
        /// Human-readable description of where the value came from.
        context: &'static str,
    },

    /// A vector or tensor failed a validation check.
    #[error("invalid value: {message}")]
    Invalid {
        /// Description of the validation failure.
        message: String,
    },
}

/// Convenience `Result` alias used throughout the crate.
pub type CoreResult<T> = Result<T, CoreError>;

#[cfg(test)]
mod tests {
    use crate::coordinate::{Point3, Vector3};

    #[test]
    fn re_exports_are_usable() {
        let v = Vector3::new([1.0, 2.0, 3.0]);
        let p = Point3::new([0.0, 0.0, 0.0]);
        assert_eq!((p + v - v).into_inner(), [0.0, 0.0, 0.0]);
    }
}
