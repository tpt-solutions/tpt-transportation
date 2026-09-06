// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Powertrain modelling for ICE, hybrid, and EV drivetrains.

use serde::{Deserialize, Serialize};

/// Powertrain architecture.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum PowertrainType {
    /// Internal combustion engine.
    Ice,
    /// Hybrid (parallel / series).
    Hybrid,
    /// Battery electric.
    Electric,
}

/// A single gear ratio entry.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct GearRatio {
    /// Gear name (e.g. "1", "2", "D").
    pub name: String,
    /// Transmission ratio (output / input). Multiply by final drive to get overall.
    pub ratio: f64,
}

impl GearRatio {
    pub fn new(name: impl Into<String>, ratio: f64) -> Self {
        Self {
            name: name.into(),
            ratio,
        }
    }
}

/// Powertrain definition.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Powertrain {
    pub kind: PowertrainType,
    /// Engine / motor peak power (W).
    pub peak_power_w: f64,
    /// Engine / motor peak torque (N·m).
    pub peak_torque_nm: f64,
    /// Available gear ratios.
    pub gears: Vec<GearRatio>,
    /// Final drive ratio (axle).
    pub final_drive_ratio: f64,
    /// Peak efficiency of the drivetrain (0..1).
    pub peak_efficiency: f64,
    /// Speed at which peak efficiency is reached (rad/s).
    pub peak_efficiency_speed: f64,
    /// Torque at which peak efficiency is reached (N·m).
    pub peak_efficiency_torque: f64,
    /// Idle / accessory power draw (W).
    pub accessory_power_w: f64,
}

impl Powertrain {
    pub fn new(kind: PowertrainType) -> Self {
        let (peaks, gears, fd) = match kind {
            PowertrainType::Ice => (
                (150_000.0, 350.0),
                vec![
                    GearRatio::new("1", 3.5),
                    GearRatio::new("2", 2.1),
                    GearRatio::new("3", 1.4),
                    GearRatio::new("4", 1.0),
                    GearRatio::new("5", 0.8),
                ],
                3.7,
            ),
            PowertrainType::Hybrid => (
                (140_000.0, 320.0),
                vec![
                    GearRatio::new("1", 3.2),
                    GearRatio::new("2", 1.9),
                    GearRatio::new("3", 1.3),
                    GearRatio::new("4", 1.0),
                ],
                3.5,
            ),
            PowertrainType::Electric => (
                (200_000.0, 400.0),
                vec![GearRatio::new("D", 8.0), GearRatio::new("L", 12.0)],
                1.0,
            ),
        };
        let (power_w, torque_nm) = peaks;
        Self {
            kind,
            peak_power_w: power_w,
            peak_torque_nm: torque_nm,
            gears,
            final_drive_ratio: fd,
            peak_efficiency: 0.92,
            peak_efficiency_speed: 4000.0 * std::f64::consts::PI / 30.0,
            peak_efficiency_torque: 150.0,
            accessory_power_w: 800.0,
        }
    }

    /// Drivetrain efficiency at a given operating point.
    ///
    /// Uses a quadratic penalty in (ω, τ) distance from the sweet spot:
    ///   η = η_peak − k_ω(ω−ω_*)² − k_τ(τ−τ_*)²
    pub fn efficiency_at_operating_point(
        &self,
        speed_rad_s: f64,
        torque_nm: f64,
    ) -> OperatingPoint {
        let eta_max = self.peak_efficiency.clamp(0.05, 1.0);
        let dw = speed_rad_s - self.peak_efficiency_speed;
        let dt = torque_nm - self.peak_efficiency_torque;
        let k_w = if self.peak_efficiency_speed.abs() > 1.0 {
            0.10 / self.peak_efficiency_speed
        } else {
            0.0
        };
        let k_t = if self.peak_efficiency_torque.abs() > 1.0 {
            0.20 / self.peak_efficiency_torque
        } else {
            0.0
        };
        let penalty = k_w * dw * dw + k_t * dt * dt;
        let eta = (eta_max - penalty).clamp(0.05, 1.0);

        let power_out = (torque_nm * speed_rad_s).max(0.0);
        let power_in = power_out / eta + self.accessory_power_w;

        OperatingPoint {
            speed_rad_s,
            torque_nm,
            efficiency: eta,
            power_out_w: power_out,
            power_in_w: power_in,
        }
    }

    /// Optimal shift schedule: for each integer gear index, return the
    /// speed band where that gear maximises efficiency at the supplied
    /// torque demand.
    ///
    /// The output is a list of `(low_rpm, high_rpm, gear_name)` triples.
    pub fn shift_schedule(&self, torque_demand_nm: f64) -> ShiftSchedule {
        let tau = torque_demand_nm.clamp(0.0, self.peak_torque_nm);
        // Pre-compute efficiency curves for each gear at a sweep of speeds.
        let mut bands: Vec<(f64, f64, String)> = Vec::new();
        let speed_sweep: Vec<f64> = (5..=120)
            .map(|i| i as f64 * 100.0 * std::f64::consts::PI / 30.0)
            .collect();

        // For each speed, choose the best gear.
        let mut current_gear_idx: Option<usize> = None;
        let mut band_start_speed = speed_sweep[0];
        for (i, &omega) in speed_sweep.iter().enumerate() {
            let mut best_idx = 0_usize;
            let mut best_eta = f64::NEG_INFINITY;
            for (gi, g) in self.gears.iter().enumerate() {
                let op = self.efficiency_at_operating_point(omega, tau / g.ratio);
                if op.efficiency > best_eta {
                    best_eta = op.efficiency;
                    best_idx = gi;
                }
            }
            if current_gear_idx.is_none() {
                current_gear_idx = Some(best_idx);
                band_start_speed = omega;
            } else if Some(best_idx) != current_gear_idx {
                // End the current band at the midpoint between the last
                // and the current sweep step to keep bands contiguous.
                let end_speed = if i > 0 {
                    0.5 * (speed_sweep[i - 1] + omega)
                } else {
                    omega
                };
                let gname = self.gears[current_gear_idx.unwrap()].name.clone();
                bands.push((band_start_speed, end_speed, gname));
                current_gear_idx = Some(best_idx);
                band_start_speed = end_speed;
            }
        }
        // Close final band.
        if let Some(idx) = current_gear_idx {
            let last_speed = *speed_sweep.last().unwrap();
            let gname = self.gears[idx].name.clone();
            bands.push((band_start_speed, last_speed, gname));
        }

        // Convert speed in rad/s -> rpm for output.
        let bands_rpm: Vec<(f64, f64, String)> = bands
            .into_iter()
            .map(|(lo, hi, name)| {
                let lo_rpm = lo * 30.0 / std::f64::consts::PI;
                let hi_rpm = hi * 30.0 / std::f64::consts::PI;
                (lo_rpm, hi_rpm, name)
            })
            .collect();

        ShiftSchedule { bands: bands_rpm }
    }
}

/// Operating point performance snapshot.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct OperatingPoint {
    pub speed_rad_s: f64,
    pub torque_nm: f64,
    pub efficiency: f64,
    pub power_out_w: f64,
    pub power_in_w: f64,
}

/// Optimal shift schedule expressed as (low_rpm, high_rpm, gear_name).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ShiftSchedule {
    pub bands: Vec<(f64, f64, String)>,
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn efficiency_is_max_at_sweet_spot() {
        let pt = Powertrain::new(PowertrainType::Ice);
        let at_sweet =
            pt.efficiency_at_operating_point(pt.peak_efficiency_speed, pt.peak_efficiency_torque);
        let away = pt.efficiency_at_operating_point(
            pt.peak_efficiency_speed * 0.5,
            pt.peak_efficiency_torque,
        );
        assert!(at_sweet.efficiency >= away.efficiency);
    }

    #[test]
    fn shift_schedule_covers_speed_range() {
        let pt = Powertrain::new(PowertrainType::Ice);
        let sched = pt.shift_schedule(150.0);
        assert!(!sched.bands.is_empty());
        // Bands should be contiguous.
        for w in sched.bands.windows(2) {
            assert!((w[1].0 - w[0].1).abs() < 1.0);
        }
    }
}
