// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! `tpt-tr-aerospace`
//!
//! Aerospace engineering analysis: classical laminate theory for composite
//! laminates, flight dynamics (longitudinal/lateral modes), static and
//! dynamic aeroelasticity (flutter / divergence via V-g and Theodorsen),
//! on-orbit spacecraft analysis (delta-V budgets, Hohmann transfer, thermal
//! vacuum balance) and urban air mobility sizing (hover power, endurance,
//! noise).

#![allow(missing_docs)]

pub mod aero_elasticity;
pub mod aero_flight;
pub mod composites;
pub mod propulsion_jet;
pub mod space;
pub mod uam;

pub use aero_elasticity::{AeroelasticAnalyzer, DivergenceResult, FlutterResult, FsiCoupling};
pub use aero_flight::{
    FlightDynamics, LateralModes, LongitudinalModes, StabilityDerivatives, TrimSolution,
    AircraftGeometry, AircraftModel,
};
pub use composites::{
    ABDMatrix, CompositeAnalyzer, CompositeFailureCriterion, CompositeLaminate, HashinFailure,
    LaRC05Failure, LaminateResult, MaxStrain, MaxStress, Ply, PuckFailure, TsaiHillFailure,
    TsaiWuFailure,
};
pub use propulsion_jet::JetEngineAnalyzer as JetEngineReexport;
pub use space::{
    HohmannTransfer, MissionProfile, OrbitType, SpacecraftAnalyzer, SpacecraftModel,
    SpacecraftThermalResult, ThermalVacuumInput, DeltaVBudget,
};
pub use uam::{NoisePrediction, UamAnalyzer, UamConfiguration, UamVehicle};
