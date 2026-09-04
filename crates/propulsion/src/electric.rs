// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Electric propulsion (EV traction motor + battery pack) analysis.

use serde::{Deserialize, Serialize};

use crate::core::{ElectricMotorType, PropulsionPerformance};

/// Electric motor characterization.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElectricMotor {
    pub motor_type: ElectricMotorType,
    /// Continuous rated power (W).
    pub rated_power: f64,
    /// Peak power (W).
    pub peak_power: f64,
    /// Rated speed (rad/s).
    pub rated_speed: f64,
    /// Base speed (rad/s) — below which constant torque applies.
    pub base_speed: f64,
    /// Peak torque (N·m).
    pub peak_torque: f64,
    /// Inverter efficiency (0..1).
    pub inverter_efficiency: f64,
    /// Maximum efficiency achievable (0..1).
    pub max_efficiency: f64,
    /// Speed at which max efficiency occurs (rad/s).
    pub max_efficiency_speed: f64,
    /// Torque at which max efficiency occurs (N·m).
    pub max_efficiency_torque: f64,
}

impl ElectricMotor {
    pub fn pmsm(rated_power: f64) -> Self {
        Self {
            motor_type: ElectricMotorType::PMSM,
            rated_power,
            peak_power: rated_power * 1.5,
            rated_speed: 10_000.0 * std::f64::consts::PI / 30.0,
            base_speed: 3_000.0 * std::f64::consts::PI / 30.0,
            peak_torque: 300.0,
            inverter_efficiency: 0.97,
            max_efficiency: 0.96,
            max_efficiency_speed: 4_000.0 * std::f64::consts::PI / 30.0,
            max_efficiency_torque: 150.0,
        }
    }
}

/// Battery pack state.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatteryPack {
    /// Total pack energy capacity (Wh).
    pub energy_capacity_wh: f64,
    /// Usable state-of-charge window (0..1, e.g. 0.1..0.9 -> 0.8).
    pub usable_soc_fraction: f64,
    /// Internal resistance (ohm).
    pub internal_resistance: f64,
    /// Nominal voltage (V).
    pub nominal_voltage: f64,
    /// Auxiliary / HVAC / electronics constant power draw (W).
    pub auxiliary_power_w: f64,
    /// Round-trip coulombic efficiency (0..1).
    pub coulombic_efficiency: f64,
}

impl BatteryPack {
    pub fn usable_energy_joules(&self) -> f64 {
        self.energy_capacity_wh * self.usable_soc_fraction * 3600.0
    }
}

/// One sample from a drive cycle.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct DriveCyclePoint {
    /// Time (s).
    pub time: f64,
    /// Vehicle speed (m/s).
    pub speed: f64,
}

/// Result of a range estimation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RangeEstimate {
    /// Distance traveled over the cycle (m).
    pub distance_m: f64,
    /// Total electrical energy consumed (J).
    pub energy_consumed_j: f64,
    /// Average power at the wheels (W).
    pub avg_wheel_power_w: f64,
    /// Average motor efficiency (0..1).
    pub avg_motor_efficiency: f64,
    /// Predicted range scaled to full usable battery energy (m).
    pub predicted_range_m: f64,
}

/// EV / electric propulsion analyzer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ElectricPropulsionAnalyzer {
    pub motor: ElectricMotor,
    pub battery: BatteryPack,
}

impl ElectricPropulsionAnalyzer {
    pub fn new(motor: ElectricMotor, battery: BatteryPack) -> Self {
        Self { motor, battery }
    }

    /// Quadratic motor efficiency map η(speed, torque).
    ///
    /// η = η_max - k_ω*(ω-ω_*)² - k_tau*(τ-τ_*)²
    ///
    /// with default coefficients chosen so the map peaks at the
    /// motor's sweet-spot and falls off in both directions.
    pub fn motor_efficiency_at_operating_point(
        &self,
        speed_rad_s: f64,
        torque_nm: f64,
    ) -> f64 {
        let eta_max = self.motor.max_efficiency.clamp(0.0, 1.0);
        let dw = (speed_rad_s - self.motor.max_efficiency_speed).abs();
        let dt = (torque_nm - self.motor.max_efficiency_torque).abs();
        let k_w = if self.motor.max_efficiency_speed.abs() > 1.0 {
            0.05 / self.motor.max_efficiency_speed
        } else {
            0.0
        };
        let k_t = if self.motor.max_efficiency_torque.abs() > 1.0 {
            0.10 / self.motor.max_efficiency_torque
        } else {
            0.0
        };
        let penalty = k_w * dw * dw + k_t * dt * dt;
        (eta_max - penalty).clamp(0.05, 1.0)
    }

    /// Estimate range over a drive cycle.
    ///
    /// Returns a `RangeEstimate` whose `predicted_range_m` is the cycle
    /// distance scaled to the full usable battery energy.
    pub fn range_estimation(&self, cycle: &[DriveCyclePoint]) -> RangeEstimate {
        if cycle.len() < 2 {
            return RangeEstimate {
                distance_m: 0.0,
                energy_consumed_j: 0.0,
                avg_wheel_power_w: 0.0,
                avg_motor_efficiency: 0.0,
                predicted_range_m: 0.0,
            };
        }

        let mut total_distance = 0.0;
        let mut energy_j = 0.0;
        let mut weighted_wheel_power = 0.0;
        let mut weighted_efficiency = 0.0;
        let mut total_dt = 0.0;

        for w in cycle.windows(2) {
            let a = &w[0];
            let b = &w[1];
            let dt = (b.time - a.time).max(0.0);
            if dt <= 0.0 {
                continue;
            }
            let v_avg = 0.5 * (a.speed + b.speed);
            let distance = v_avg * dt;
            total_distance += distance;

            // Assume some nominal rolling + aerodynamic resistance.
            // For a representative midsize EV at ~1500 kg:
            //   F = m*g*Cr + 0.5*ρ*Cd*A*v²  -> use simplified coefficients.
            let f_drive_v = 4.5 + 0.35 * v_avg + 0.012 * v_avg * v_avg; // N per (m/s)
            let f_brake_v = 0.6 + 0.02 * v_avg; // regenerative portion scales with v.
            let v = v_avg;

            // Acceleration (deceleration can be regenerative).
            let accel = (b.speed - a.speed) / dt;
            let tau = accel.signum() * accel.abs();

            // Net force required (positive = traction).
            let traction_force = f_drive_v * v + 1500.0 * tau;
            let regen_force = if accel < 0.0 {
                (f_drive_v * v).min(-1500.0 * accel * 0.7)
            } else {
                0.0
            };
            let wheel_power = (traction_force.max(0.0) - regen_force) * v;
            let _ = f_brake_v;

            // Pick a torque/speed point for the efficiency map.
            // Assume a fixed gear ratio that maps vehicle speed to motor speed.
            let gear_ratio = 8.0;
            let motor_speed = v * gear_ratio;
            let motor_torque = if motor_speed.abs() > 1.0 {
                wheel_power / motor_speed.abs()
            } else {
                self.motor.max_efficiency_torque
            };
            let eta = self.motor_efficiency_at_operating_point(motor_speed, motor_torque);
            let electrical_power = wheel_power.max(0.0) / eta.max(0.05)
                + self.battery.auxiliary_power_w;

            energy_j += electrical_power * dt;
            weighted_wheel_power += wheel_power.max(0.0) * dt;
            weighted_efficiency += eta * dt;
            total_dt += dt;
        }

        let avg_wheel_power = if total_dt > 0.0 {
            weighted_wheel_power / total_dt
        } else {
            0.0
        };
        let avg_eta = if total_dt > 0.0 {
            weighted_efficiency / total_dt
        } else {
            0.0
        };

        let usable_j = self.battery.usable_energy_joules();
        let predicted_range = if energy_j > 0.0 {
            total_distance * usable_j / energy_j
        } else {
            0.0
        };

        RangeEstimate {
            distance_m: total_distance,
            energy_consumed_j: energy_j,
            avg_wheel_power_w: avg_wheel_power,
            avg_motor_efficiency: avg_eta,
            predicted_range_m: predicted_range,
        }
    }

    /// Convenience wrapper that produces a `PropulsionPerformance` snapshot
    /// at a single operating point.
    pub fn performance_at(
        &self,
        speed_rad_s: f64,
        torque_nm: f64,
    ) -> PropulsionPerformance {
        let eta = self.motor_efficiency_at_operating_point(speed_rad_s, torque_nm);
        let power_out = torque_nm.abs() * speed_rad_s.abs();
        let power_in = power_out / eta.max(0.05);
        let fuel_flow = power_in / 43_100_000.0; // equivalent "fuel flow" per Wh of battery energy
        PropulsionPerformance {
            thrust: torque_nm,
            specific_impulse: eta * 1000.0,
            fuel_flow,
            efficiency: eta * self.battery.coulombic_efficiency,
        }
    }
}
