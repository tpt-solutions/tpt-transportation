// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Advanced Driver Assistance Systems (ADAS) sensor and perception model.

use serde::{Deserialize, Serialize};

/// Sensor model classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum SensorModel {
    /// Automotive-grade mmWave radar (e.g. 76–81 GHz).
    Radar,
    /// Lidar (mechanical or solid-state).
    Lidar,
    /// Mono / stereo / surround camera.
    Camera,
    /// Ultrasonic park-assist.
    Ultrasonic,
}

/// Sensor characteristics used by the perception model.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct Sensor {
    pub model: SensorModel,
    /// Measurement range (m). Beyond this range the sensor cannot return
    /// valid measurements.
    pub range_m: f64,
    /// Angular resolution (rad) — minimum resolvable azimuth delta.
    pub angular_resolution_rad: f64,
    /// Range resolution (m) — minimum resolvable radial delta.
    pub range_resolution_m: f64,
    /// Standard deviation of additive range noise (m).
    pub range_noise_std_m: f64,
    /// Standard deviation of additive bearing noise (rad).
    pub bearing_noise_std_rad: f64,
    /// Update rate (Hz).
    pub update_rate_hz: f64,
}

impl Sensor {
    pub fn radar() -> Self {
        Self {
            model: SensorModel::Radar,
            range_m: 200.0,
            angular_resolution_rad: 0.01,
            range_resolution_m: 0.5,
            range_noise_std_m: 0.3,
            bearing_noise_std_rad: 0.005,
            update_rate_hz: 20.0,
        }
    }

    pub fn lidar() -> Self {
        Self {
            model: SensorModel::Lidar,
            range_m: 120.0,
            angular_resolution_rad: 0.0025,
            range_resolution_m: 0.03,
            range_noise_std_m: 0.02,
            bearing_noise_std_rad: 0.001,
            update_rate_hz: 10.0,
        }
    }

    pub fn camera() -> Self {
        Self {
            model: SensorModel::Camera,
            range_m: 80.0,
            angular_resolution_rad: 0.001,
            range_resolution_m: 0.1,
            range_noise_std_m: 0.5,
            bearing_noise_std_rad: 0.002,
            update_rate_hz: 30.0,
        }
    }
}

/// 2×2 position covariance in polar frame (range, bearing).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PerceptionUncertainty {
    /// σ²_range (m²).
    pub range_variance_m2: f64,
    /// σ²_bearing (rad²).
    pub bearing_variance_rad2: f64,
    /// Cross-covariance range·bearing (m·rad).
    pub cross_covariance: f64,
    /// Effective measurement update latency (s).
    pub latency_s: f64,
}

/// ADAS perception analyzer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct AdasModel {
    pub sensors: Vec<Sensor>,
}

impl AdasModel {
    pub fn new(sensors: Vec<Sensor>) -> Self {
        Self { sensors }
    }

    /// Return the noise covariance (range, bearing) for a sensor of the
    /// requested `model`. If multiple sensors of the same model are
    /// configured, their variances are fused as the harmonic mean.
    pub fn perception_uncertainty(&self, model: SensorModel) -> Option<PerceptionUncertainty> {
        let matching: Vec<&Sensor> = self.sensors.iter().filter(|s| s.model == model).collect();
        if matching.is_empty() {
            return None;
        }
        let mut inv_range_var = 0.0_f64;
        let mut inv_bearing_var = 0.0_f64;
        let mut latency = 0.0_f64;
        for s in &matching {
            let r_var = (s.range_noise_std_m * s.range_noise_std_m).max(1e-9);
            let b_var = (s.bearing_noise_std_rad * s.bearing_noise_std_rad).max(1e-9);
            inv_range_var += 1.0 / r_var;
            inv_bearing_var += 1.0 / b_var;
            latency = latency.max(1.0 / s.update_rate_hz);
        }
        let range_var = 1.0 / inv_range_var;
        let bearing_var = 1.0 / inv_bearing_var;
        Some(PerceptionUncertainty {
            range_variance_m2: range_var,
            bearing_variance_rad2: bearing_var,
            cross_covariance: 0.0,
            latency_s: latency,
        })
    }

    /// Effective range (m) — minimum of all sensor ranges.
    pub fn effective_range(&self) -> f64 {
        self.sensors
            .iter()
            .map(|s| s.range_m)
            .fold(f64::INFINITY, f64::min)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn perception_uncertainty_for_radar_is_finite() {
        let adas = AdasModel::new(vec![Sensor::radar()]);
        let u = adas.perception_uncertainty(SensorModel::Radar).unwrap();
        assert!(u.range_variance_m2 > 0.0);
        assert!(u.bearing_variance_rad2 > 0.0);
        assert!(u.latency_s > 0.0);
    }

    #[test]
    fn perception_uncertainty_for_unknown_sensor_is_none() {
        let adas = AdasModel::new(vec![Sensor::radar()]);
        assert!(adas.perception_uncertainty(SensorModel::Lidar).is_none());
    }

    #[test]
    fn sensor_fusion_reduces_variance() {
        let single = AdasModel::new(vec![Sensor::lidar()]);
        let fused = AdasModel::new(vec![Sensor::lidar(), Sensor::lidar()]);
        let u_s = single.perception_uncertainty(SensorModel::Lidar).unwrap();
        let u_f = fused.perception_uncertainty(SensorModel::Lidar).unwrap();
        assert!(u_f.range_variance_m2 < u_s.range_variance_m2);
        assert!(u_f.bearing_variance_rad2 < u_s.bearing_variance_rad2);
    }

    #[test]
    fn effective_range_is_minimum() {
        let adas = AdasModel::new(vec![Sensor::radar(), Sensor::camera()]);
        let r = adas.effective_range();
        assert!((r - 80.0).abs() < 1e-9);
    }
}
