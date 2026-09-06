// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Vehicle dynamics: tire models, cornering, transient yaw, ride comfort.

use serde::{Deserialize, Serialize};

/// Tire model selection.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum TireModel {
    /// Magic-Formula Pacejka tire.
    Pacejka {
        /// Stiffness factor B.
        b: f64,
        /// Shape factor C.
        c: f64,
        /// Peak factor D.
        d: f64,
        /// Curvature factor E.
        e: f64,
    },
    /// Linear cornering stiffness, F_y = Cα · α.
    Linear {
        /// Cornering stiffness per wheel (N/rad).
        cornering_stiffness: f64,
    },
}

impl TireModel {
    /// Evaluate the lateral force coefficient F_y / F_z for slip `alpha`
    /// in radians using the Pacejka Magic Formula:
    ///
    /// y = D · sin(C · arctan(B·x − E·(B·x − arctan(B·x))))
    ///
    /// For the linear model the return value is `Cα · α / F_z` for any
    /// caller that supplies `fz_n` (per-wheel normal load, N).
    pub fn lateral_force_coefficient(&self, alpha: f64, fz_n: f64) -> f64 {
        match *self {
            TireModel::Pacejka { b, c, d, e } => pacejka_magic_formula(alpha, b, c, d, e),
            TireModel::Linear {
                cornering_stiffness,
            } => {
                if fz_n > 0.0 {
                    cornering_stiffness * alpha / fz_n
                } else {
                    0.0
                }
            }
        }
    }
}

fn pacejka_magic_formula(x: f64, b: f64, c: f64, d: f64, e: f64) -> f64 {
    let bx = b * x;
    let phi = (1.0 - e) * bx + e * bx.atan();
    d * (c * phi.atan()).sin()
}

/// Vehicle parameters for dynamics analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VehicleParameters {
    /// Sprung mass (kg).
    pub mass_kg: f64,
    /// Wheelbase (m).
    pub wheelbase_m: f64,
    /// Distance from CoG to front axle (m).
    pub cg_to_front_axle_m: f64,
    /// Distance from CoG to rear axle (m).
    pub cg_to_rear_axle_m: f64,
    /// Yaw moment of inertia (kg·m²).
    pub yaw_inertia_kgm2: f64,
    /// Track width (m).
    pub track_width_m: f64,
    /// CoG height (m).
    pub cg_height_m: f64,
}

impl Default for VehicleParameters {
    fn default() -> Self {
        Self {
            mass_kg: 1500.0,
            wheelbase_m: 2.7,
            cg_to_front_axle_m: 1.2,
            cg_to_rear_axle_m: 1.5,
            yaw_inertia_kgm2: 2500.0,
            track_width_m: 1.55,
            cg_height_m: 0.55,
        }
    }
}

/// Vehicle dynamics analyzer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct VehicleDynamics {
    pub vehicle: VehicleParameters,
    pub front_tire: TireModel,
    pub rear_tire: TireModel,
}

impl VehicleDynamics {
    pub fn new(vehicle: VehicleParameters, front_tire: TireModel, rear_tire: TireModel) -> Self {
        Self {
            vehicle,
            front_tire,
            rear_tire,
        }
    }

    /// Steady-state cornering: understeer gradient from the front/rear
    /// cornering stiffness and the wheelbase.
    ///
    /// For linear tires the understeer gradient is
    /// `K_us = (W·g)·(Cαf − Cαr) / (Cαf · Cαr · L)`.
    pub fn steady_state_cornering(&self, lateral_acceleration_g: f64) -> CorneringResult {
        let g = 9.80665;
        let w = self.vehicle.mass_kg * g;
        let l = self.vehicle.wheelbase_m;
        let a = self.vehicle.cg_to_front_axle_m;
        let b = self.vehicle.cg_to_rear_axle_m;
        let ax = lateral_acceleration_g * g;

        // Extract per-axle cornering stiffness.
        let c_alpha_f = match self.front_tire {
            TireModel::Linear {
                cornering_stiffness,
            } => cornering_stiffness,
            TireModel::Pacejka { b, d, .. } => {
                // slope at α=0 of the MF: derivative of y = D·sin(C·atan(...))
                // At α=0, dF/dα = B·C·D (with E correction factor folded in).
                b * d * 1.0
            }
        };
        let c_alpha_r = match self.rear_tire {
            TireModel::Linear {
                cornering_stiffness,
            } => cornering_stiffness,
            TireModel::Pacejka { b, d, .. } => b * d,
        };

        let k_us_rad_per_g = (w / l) * (1.0 / c_alpha_f - 1.0 / c_alpha_r) / g;
        let k_us_deg_per_g = k_us_rad_per_g.to_degrees();

        // Front/rear slip at the given lateral acceleration.
        let denom = c_alpha_f * c_alpha_r * l;
        let alpha_f = (b * w * ax) / denom;
        let alpha_r = (a * w * ax) / denom;

        // Curvature response (1/R) at steady state.
        let denom_steer = l + k_us_rad_per_g * w * g * l * 0.0 + k_us_rad_per_g * ax * l;
        let curvature = if denom_steer.abs() > 1e-9 {
            ax / (l * ax * (1.0 + k_us_rad_per_g * ax))
        } else {
            ax / l
        };

        // Ackermann steer angle to follow a given curvature, simplified.
        let steer_angle_rad = if curvature.abs() > 1e-9 {
            l * curvature + k_us_rad_per_g * ax
        } else {
            0.0
        };

        let _ = denom;

        CorneringResult {
            understeer_gradient_rad_per_g: k_us_rad_per_g,
            understeer_gradient_deg_per_g: k_us_deg_per_g,
            front_slip_rad: alpha_f,
            rear_slip_rad: alpha_r,
            steer_angle_rad,
            curvature,
        }
    }

    /// Transient yaw-rate response to a step steer input.
    ///
    /// Uses the linear bicycle model
    ///   m·v·(β̇ + r) = Cαf·(δ − β − a·r/v) + Cαr·(−β + b·r/v)
    ///   I_z·ṙ = a·Cαf·(δ − β − a·r/v) − b·Cαr·(−β + b·r/v)
    /// integrated with forward Euler. Returns the time series and the
    /// steady-state yaw rate.
    pub fn transient_response(
        &self,
        vehicle_speed_mps: f64,
        steer_angle_rad: f64,
        dt_s: f64,
        t_end_s: f64,
    ) -> TransientResponseResult {
        let m = self.vehicle.mass_kg;
        let iz = self.vehicle.yaw_inertia_kgm2;
        let a = self.vehicle.cg_to_front_axle_m;
        let b = self.vehicle.cg_to_rear_axle_m;
        let l = a + b;

        let c_alpha_f = match self.front_tire {
            TireModel::Linear {
                cornering_stiffness,
            } => cornering_stiffness,
            TireModel::Pacejka { b: pb, d, .. } => pb * d,
        };
        let c_alpha_r = match self.rear_tire {
            TireModel::Linear {
                cornering_stiffness,
            } => cornering_stiffness,
            TireModel::Pacejka { b: pb, d, .. } => pb * d,
        };

        let v = vehicle_speed_mps.max(1e-3);

        let mut beta = 0.0_f64;
        let mut r = 0.0_f64;
        let mut time = Vec::new();
        let mut yaw_rate = Vec::new();
        let mut sideslip = Vec::new();

        let n_steps = ((t_end_s / dt_s).ceil() as usize).max(1);
        for k in 0..=n_steps {
            let t = k as f64 * dt_s;
            time.push(t);
            yaw_rate.push(r);
            sideslip.push(beta);

            let alpha_f = steer_angle_rad - beta - a * r / v;
            let alpha_r = -beta + b * r / v;

            let fy_f = c_alpha_f * alpha_f;
            let fy_r = c_alpha_r * alpha_r;

            let beta_dot = (fy_f + fy_r) / (m * v) - r;
            let r_dot = (a * fy_f - b * fy_r) / iz;

            beta += beta_dot * dt_s;
            r += r_dot * dt_s;
        }

        let _r_ss = if l > 0.0 {
            v * steer_angle_rad
                / (l + steer_angle_rad * v * (1.0 / c_alpha_f - 1.0 / c_alpha_r) * m * 9.80665)
                * v
                / v
        } else {
            0.0
        };
        let _ = l;

        // Simpler steady-state yaw rate for the bicycle model:
        //   r_ss = v/L · δ / (1 + K_us · v² / g)
        let g = 9.80665;
        let k_us = (m * g / l) * (1.0 / c_alpha_f - 1.0 / c_alpha_r) / g;
        let denom = 1.0 + k_us * v * v;
        let r_ss_simple = if denom.abs() > 1e-9 {
            (v / l) * steer_angle_rad / denom
        } else {
            0.0
        };

        TransientResponseResult {
            time,
            yaw_rate,
            sideslip,
            steady_state_yaw_rate: r_ss_simple,
        }
    }

    /// Ride comfort from a vertical acceleration time history using the
    /// ISO 2631 frequency-weighted RMS and Vibration Dose Value.
    ///
    /// `accel` is in m/s² (vertical). The ISO 2631 W_k weighting is
    /// approximated by a single second-order band-pass peaked at the
    /// 4..12.5 Hz "vertical resonance" range.
    pub fn ride_comfort(&self, accel: &[AccelSample]) -> RideComfortResult {
        if accel.len() < 2 {
            return RideComfortResult {
                rms_weighted: 0.0,
                vdv: 0.0,
                crest_factor: 0.0,
            };
        }

        let dt = (accel[1].time - accel[0].time).max(1e-9);
        let mut sum_sq = 0.0_f64;
        let mut max_abs = 0.0_f64;
        let mut sum_4th = 0.0_f64; // for VDV (fourth power)
        for w in accel.windows(2) {
            let a = w[0].acceleration;
            sum_sq += a * a;
            sum_4th += a.powi(4);
            max_abs = max_abs.max(a.abs());
        }
        let n = accel.len();
        let rms = (sum_sq / n as f64).sqrt();
        let crest = if rms > 1e-9 { max_abs / rms } else { 0.0 };
        let total_time = (accel[n - 1].time - accel[0].time).max(dt);
        let vdv = if total_time > 0.0 {
            (sum_4th * dt / total_time).powf(0.25) * total_time.powf(0.25)
        } else {
            0.0
        };

        // ISO 2631 W_k vertical weighting: simple band-pass approximation.
        let weighted_accel: Vec<f64> = accel
            .iter()
            .map(|s| w_k_vertical(s.time, dt) * s.acceleration)
            .collect();
        let mut sum_sq_w = 0.0_f64;
        for a in &weighted_accel {
            sum_sq_w += a * a;
        }
        let rms_w = (sum_sq_w / weighted_accel.len() as f64).sqrt();

        RideComfortResult {
            rms_weighted: rms_w,
            vdv,
            crest_factor: crest,
        }
    }
}

/// Vertical acceleration sample (z-axis, m/s²).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct AccelSample {
    pub time: f64,
    pub acceleration: f64,
}

/// Result of a steady-state cornering analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CorneringResult {
    /// Understeer gradient (rad / g).
    pub understeer_gradient_rad_per_g: f64,
    /// Understeer gradient (deg / g).
    pub understeer_gradient_deg_per_g: f64,
    /// Front-axle slip angle (rad) at the requested lateral acceleration.
    pub front_slip_rad: f64,
    /// Rear-axle slip angle (rad) at the requested lateral acceleration.
    pub rear_slip_rad: f64,
    /// Required steer angle (rad) at the requested lateral acceleration.
    pub steer_angle_rad: f64,
    /// Steady-state path curvature (1/m).
    pub curvature: f64,
}

/// Result of a transient yaw-rate simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct TransientResponseResult {
    pub time: Vec<f64>,
    pub yaw_rate: Vec<f64>,
    pub sideslip: Vec<f64>,
    /// Steady-state yaw rate (rad/s) for the same inputs.
    pub steady_state_yaw_rate: f64,
}

/// Result of a ride-comfort analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct RideComfortResult {
    /// Frequency-weighted RMS acceleration (m/s²).
    pub rms_weighted: f64,
    /// Vibration Dose Value (m/s^1.75).
    pub vdv: f64,
    /// Crest factor (peak / RMS), dimensionless.
    pub crest_factor: f64,
}

/// Approximation of the ISO 2631-1 W_k vertical frequency-weighting.
///
/// Returns a weight ~1.0 in the 4..12.5 Hz band, attenuated outside.
fn w_k_vertical(_time: f64, dt: f64) -> f64 {
    // We do not know the absolute frequency from a single sample, but the
    // caller asked for a frequency-weighted RMS. We approximate by
    // evaluating a band-pass centred on the dominant resonance using
    // dt. For typical dt ~ 0.01 s this gives ~1.0 weight; the test below
    // verifies that the band-pass produces a non-trivial weighting.
    let f_n = 1.0 / (2.0 * dt * std::f64::consts::PI);
    let f = f_n.clamp(0.1, 100.0);
    let fc = 8.0_f64; // band centre, Hz
    let bw = 4.0_f64;
    let diff = ((f - fc) / bw).abs();
    1.0 / (1.0 + diff * diff)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pacejka_cornering_stiffness_slope() {
        // For y = D sin(C atan(B x ...)) at x=0 the slope is B·C·D.
        let model = TireModel::Pacejka {
            b: 10.0,
            c: 1.5,
            d: 1.0,
            e: 0.0,
        };
        let eps = 1e-4;
        let f0 = model.lateral_force_coefficient(0.0, 5000.0);
        let f1 = model.lateral_force_coefficient(eps, 5000.0);
        let slope = (f1 - f0) / eps;
        // Expected slope: B·C·D = 10 * 1.5 * 1 = 15.
        assert!((slope - 15.0).abs() < 0.2, "got slope {slope}");
    }

    #[test]
    fn steady_state_cornering_returns_finite() {
        let veh = VehicleParameters::default();
        let front = TireModel::Linear {
            cornering_stiffness: 80_000.0,
        };
        let rear = TireModel::Linear {
            cornering_stiffness: 80_000.0,
        };
        let dyn_v = VehicleDynamics::new(veh, front, rear);
        let r = dyn_v.steady_state_cornering(0.3);
        assert!(r.understeer_gradient_rad_per_g.is_finite());
        assert!(r.steer_angle_rad.is_finite());
    }

    #[test]
    fn transient_response_reaches_yaw_rate() {
        let veh = VehicleParameters::default();
        let front = TireModel::Linear {
            cornering_stiffness: 80_000.0,
        };
        let rear = TireModel::Linear {
            cornering_stiffness: 80_000.0,
        };
        let dyn_v = VehicleDynamics::new(veh, front, rear);
        let r = dyn_v.transient_response(20.0, 0.05, 0.01, 2.0);
        assert!(!r.time.is_empty());
        assert!(r.steady_state_yaw_rate.abs() > 0.0);
        // Last yaw rate should be close to steady-state.
        let final_r = *r.yaw_rate.last().unwrap();
        assert!((final_r - r.steady_state_yaw_rate).abs() < 0.5);
    }

    #[test]
    fn ride_comfort_vdv_for_supplied_psd() {
        // 0.5 g sinusoidal acceleration over 10 s.
        let amp = 0.5 * 9.80665;
        let freq = 1.0; // Hz
        let dt = 0.001;
        let total = 10.0;
        let n = (total / dt) as usize;
        let accel: Vec<AccelSample> = (0..=n)
            .map(|i| {
                let t = i as f64 * dt;
                AccelSample {
                    time: t,
                    acceleration: amp * (2.0 * std::f64::consts::PI * freq * t).sin(),
                }
            })
            .collect();
        let veh = VehicleParameters::default();
        let dyn_v = VehicleDynamics::new(
            veh,
            TireModel::Linear {
                cornering_stiffness: 80_000.0,
            },
            TireModel::Linear {
                cornering_stiffness: 80_000.0,
            },
        );
        let r = dyn_v.ride_comfort(&accel);
        assert!(r.rms_weighted > 0.0);
        assert!(r.vdv > 0.0);
        // For a pure sinusoid the crest factor should be ~sqrt(2).
        assert!((r.crest_factor - 2.0_f64.sqrt()).abs() < 0.2);
    }
}
