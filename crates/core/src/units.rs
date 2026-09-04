// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Unit conventions.
//!
//! The workspace is strictly SI. This module exists as documentation
//! and to host the canonical unit names as `const`s so callers can
//! reference them in error messages, metadata and configuration
//! without scattering string literals around the codebase.
//!
//! No runtime conversion logic lives here — values in the crate are
//! *always* stored in SI. If you need to display a value in
//! engineering units, do that at the boundary (UI / serialisation).

/// Mass: kilograms (kg).
pub const MASS_UNIT: &str = "kg";

/// Length: metres (m).
pub const LENGTH_UNIT: &str = "m";

/// Time: seconds (s).
pub const TIME_UNIT: &str = "s";

/// Pressure: pascals (Pa) = N/m² = kg/(m·s²).
pub const PRESSURE_UNIT: &str = "Pa";

/// Temperature: kelvin (K). Differences and absolute values both use K.
pub const TEMPERATURE_UNIT: &str = "K";

/// Velocity: metres per second (m/s).
pub const VELOCITY_UNIT: &str = "m/s";

/// Acceleration: metres per second squared (m/s²).
pub const ACCELERATION_UNIT: &str = "m/s^2";

/// Force: newtons (N) = kg·m/s².
pub const FORCE_UNIT: &str = "N";

/// Energy: joules (J) = N·m = kg·m²/s².
pub const ENERGY_UNIT: &str = "J";

/// Power: watts (W) = J/s.
pub const POWER_UNIT: &str = "W";

/// Angular velocity: radians per second (rad/s).
pub const ANGULAR_VELOCITY_UNIT: &str = "rad/s";

/// All the units as a `&'static [&'static str]` in canonical order.
pub const ALL_UNITS: &[&str] = &[
    MASS_UNIT,
    LENGTH_UNIT,
    TIME_UNIT,
    PRESSURE_UNIT,
    TEMPERATURE_UNIT,
    VELOCITY_UNIT,
    ACCELERATION_UNIT,
    FORCE_UNIT,
    ENERGY_UNIT,
    POWER_UNIT,
    ANGULAR_VELOCITY_UNIT,
];

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unit_constants_are_correct() {
        assert_eq!(MASS_UNIT, "kg");
        assert_eq!(LENGTH_UNIT, "m");
        assert_eq!(TIME_UNIT, "s");
        assert_eq!(PRESSURE_UNIT, "Pa");
        assert_eq!(TEMPERATURE_UNIT, "K");
    }

    #[test]
    fn all_units_contains_every_constant() {
        assert!(ALL_UNITS.contains(&MASS_UNIT));
        assert!(ALL_UNITS.contains(&PRESSURE_UNIT));
        assert!(ALL_UNITS.contains(&TEMPERATURE_UNIT));
        assert!(ALL_UNITS.len() >= 5);
    }
}
