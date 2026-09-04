// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! `tpt-tr-rail`
//!
//! Rail-vehicle dynamics, wheel/rail contact, track irregularity, and
//! train aerodynamics. The four modules are intentionally kept
//! independent of one another (no cross-module calls) so callers can
//! mix and match what they need.
//!
//! - [`dynamics`] — hunting stability, steady-state curving, ride
//!   quality (Sperling, ISO 2631 VDV).
//! - [`contact`] — Hertzian/Kalker/Non-Hertzian wheel-rail contact
//!   patch geometry, creep forces, Archard wear.
//! - [`track`] — vertical / alignment irregularity PSD and ballast
//!   spring-damper.
//! - [`aero`] — tunnel-entry pressure pulse, crosswind stability,
//!   slipstream velocity decay.

#![allow(missing_docs)]

pub mod aero;
pub mod contact;
pub mod dynamics;
pub mod track;

pub use aero::{
    CrosswindStability, SlipstreamDecay, TrainAerodynamics, TunnelPressurePulse,
};
pub use contact::{
    ContactModel, ContactPatchGeometry, CreepForces, Wheel, WheelRailContact, WheelWear,
};
pub use dynamics::{
    CurvingResult, HuntingStability, RailVehicle, RailVehicleDynamics, RideQualityResult,
};
pub use track::{
    Ballast, IrregularitySpectrum, TrackGeometryModel, VerticalIrregularity,
    AlignmentIrregularity,
};

/// Crate-wide error type.
#[derive(Debug, thiserror::Error)]
pub enum RailError {
    /// A numeric value was non-finite.
    #[error("non-finite value in {context}")]
    NonFinite {
        /// Where the bad value originated.
        context: &'static str,
    },

    /// A model parameter was outside its physically valid range.
    #[error("invalid parameter: {message}")]
    Invalid {
        /// Description of the invalid value.
        message: String,
    },
}

/// Convenience [`Result`] alias.
pub type RailResult<T> = Result<T, RailError>;
