// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Automotive vehicle engineering analysis.
//!
//! Provides analyzers for vehicle crashworthiness, EV battery thermal
//! management, vehicle dynamics (handling & ride), powertrain sizing,
//! NVH (noise/vibration/harshness), and ADAS sensor/perception modelling.

#![allow(missing_docs)]

pub mod adas;
pub mod battery;
pub mod crash;
pub mod dynamics;
pub mod nvh;
pub mod powertrain;

pub use adas::{AdasModel, PerceptionUncertainty, SensorModel};
pub use battery::{
    BatteryThermalAnalyzer, BatteryThermalResult, CoolingDesignResult, CoolingSystem,
    ThermalRunawayResult,
};
pub use crash::{BarrierType, CrashAnalyzer, CrashConfiguration, CrashResult};
pub use dynamics::{
    CorneringResult, RideComfortResult, TireModel, TransientResponseResult, VehicleDynamics,
};
pub use nvh::{NoisePathBreakdown, NvhAnalyzer, SoundPowerSpectrum};
pub use powertrain::{OperatingPoint, Powertrain, PowertrainType, ShiftSchedule};

/// Re-exports of [`tpt-tr-propulsion::electric`] for convenience.
pub mod electric {
    pub use tpt_tr_propulsion::electric::*;
}
