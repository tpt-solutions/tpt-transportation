// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! `tpt-tr-space`
//!
//! Space-transportation analysis: orbital mechanics, on-orbit thermal
//! balance, and launch-vehicle structural loading.

#![allow(missing_docs)]

pub mod orbital;
pub mod structures;
pub mod thermal;

pub use orbital::{
    BiEllipticResult, HohmannResult, OrbitalElements, OrbitalMechanics, PlaneChangeResult,
};
pub use structures::{
    BeamLoadInput, HoopStressInput, LaunchVehicleStructures, StructuralResult,
};
pub use thermal::{EclipseResult, SpaceThermalAnalyzer, ThermalBalance, ThermalEnvironment};
