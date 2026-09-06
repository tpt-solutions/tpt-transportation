// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Engine / propeller matching: effective, delivered and shaft power
//! curves vs. ship speed.

use serde::{Deserialize, Serialize};

use crate::MaritimeError;
use crate::MaritimeResult;

/// One sample of a propulsion match.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PropulsionPoint {
    /// Ship speed \[m/s\].
    pub speed_ms: f64,
    /// Effective power \[W\] = R_total * V.
    pub effective_power_w: f64,
    /// Delivered power \[W\] = P_E / eta_h.
    pub delivered_power_w: f64,
    /// Shaft power \[W\] = P_D / eta_gb.
    pub shaft_power_w: f64,
    /// Brake (engine output) power \[W\] = P_S / eta_s.
    pub brake_power_w: f64,
    /// Total propulsive coefficient (eta_D * eta_H).
    pub propulsive_coefficient: f64,
}

/// Output of a propulsion-match analysis across a speed range.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct PropulsionMatch {
    /// Sampled points.
    pub points: Vec<PropulsionPoint>,
    /// Design (rated) shaft power \[W\].
    pub rated_shaft_power_w: f64,
    /// Design (service) speed \[m/s\].
    pub design_speed_ms: f64,
}

/// Hull-resistance / propulsion coefficients.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PropulsionMatching {
    /// Hull efficiency `eta_H` (0 < eta_H < 1.1, typically 1.0–1.05).
    pub eta_h: f64,
    /// Gearbox / shaft efficiency (0 < eta_gb < 1).
    pub eta_gb: f64,
    /// Shaft efficiency (0 < eta_s < 1).
    pub eta_s: f64,
    /// Quasi-propulsive coefficient at the design point.
    pub eta_d: f64,
}

impl Default for PropulsionMatching {
    fn default() -> Self {
        Self {
            eta_h: 1.05,
            eta_gb: 0.98,
            eta_s: 0.99,
            eta_d: 0.65,
        }
    }
}

impl PropulsionMatching {
    /// Build a new matching with the given efficiencies.
    pub fn new(eta_h: f64, eta_gb: f64, eta_s: f64, eta_d: f64) -> MaritimeResult<Self> {
        for (name, val) in [("eta_h", eta_h), ("eta_gb", eta_gb), ("eta_s", eta_s)] {
            if !(val > 0.0 && val <= 1.1) {
                return Err(MaritimeError::Invalid {
                    message: format!("{name} must be in (0, 1.1]"),
                });
            }
        }
        if !(eta_d > 0.0 && eta_d <= 0.9) {
            return Err(MaritimeError::Invalid {
                message: "eta_d must be in (0, 0.9]".into(),
            });
        }
        Ok(Self {
            eta_h,
            eta_gb,
            eta_s,
            eta_d,
        })
    }

    /// Effective power from total resistance `r_total_n` and ship
    /// speed `v_ms`.
    pub fn effective_power(&self, r_total_n: f64, v_ms: f64) -> MaritimeResult<f64> {
        if r_total_n < 0.0 || !r_total_n.is_finite() {
            return Err(MaritimeError::Invalid {
                message: "r_total_n must be >= 0 and finite".into(),
            });
        }
        if v_ms <= 0.0 || v_ms.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "v_ms must be > 0".into(),
            });
        }
        Ok(r_total_n * v_ms)
    }

    /// Compute a single [`PropulsionPoint`].
    pub fn point(&self, r_total_n: f64, v_ms: f64) -> MaritimeResult<PropulsionPoint> {
        let pe = self.effective_power(r_total_n, v_ms)?;
        let pd = pe / self.eta_h.max(1e-9);
        let ps = pd / self.eta_gb.max(1e-9);
        let pb = ps / self.eta_s.max(1e-9);
        Ok(PropulsionPoint {
            speed_ms: v_ms,
            effective_power_w: pe,
            delivered_power_w: pd,
            shaft_power_w: ps,
            brake_power_w: pb,
            propulsive_coefficient: self.eta_d * self.eta_h,
        })
    }

    /// Sample a speed range given a closure that returns total
    /// resistance as a function of speed.
    pub fn match_curve<F: Fn(f64) -> f64>(
        &self,
        speeds_ms: &[f64],
        resistance_fn: F,
    ) -> MaritimeResult<PropulsionMatch> {
        if speeds_ms.len() < 2 {
            return Err(MaritimeError::Invalid {
                message: "speeds_ms must have at least 2 points".into(),
            });
        }
        let mut points = Vec::with_capacity(speeds_ms.len());
        let mut last_ps = 0.0;
        let mut design_speed = speeds_ms[0];
        for &v in speeds_ms {
            if v <= 0.0 || v.is_nan() {
                return Err(MaritimeError::Invalid {
                    message: "all speeds must be > 0".into(),
                });
            }
            let r = resistance_fn(v);
            if r < 0.0 || !r.is_finite() {
                return Err(MaritimeError::Invalid {
                    message: "resistance function returned invalid value".into(),
                });
            }
            let p = self.point(r, v)?;
            if p.shaft_power_w > last_ps {
                last_ps = p.shaft_power_w;
                design_speed = v;
            }
            points.push(p);
        }
        Ok(PropulsionMatch {
            points,
            rated_shaft_power_w: last_ps,
            design_speed_ms: design_speed,
        })
    }
}
