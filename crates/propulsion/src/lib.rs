// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Propulsion analysis: jet (Brayton), electric traction, rocket engines.

pub mod core;
pub mod electric;
pub mod jet;
pub mod rocket;

pub use core::{
    ElectricMotorType, JetEngineType, PropellantType, PropulsionPerformance, PropulsionSystem,
    PropulsionType,
};
