// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Train aerodynamics: tunnel-entry pressure pulse, crosswind
//! stability index, and slipstream velocity decay.

use serde::{Deserialize, Serialize};

use crate::RailResult;

/// Tunnel-entry pressure-pulse prediction.
///
/// For a train entering a tunnel at speed `v` (m/s), the compression
/// wave amplitude is approximately
///
/// ```text
///   Δp ≈ ρ · c · v · K
/// ```
///
/// where `c` is the speed of sound and `K` is a blockage coefficient
/// (≈0.5..0.8 for typical high-speed-train blockage ratios).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TunnelPressurePulse {
    /// Air density in kg/m³.
    pub air_density: f64,
    /// Speed of sound in m/s.
    pub speed_of_sound: f64,
    /// Blockage coefficient (0..1).
    pub blockage_factor: f64,
}

impl TunnelPressurePulse {
    pub fn new(air_density: f64, speed_of_sound: f64, blockage_factor: f64) -> RailResult<Self> {
        if !(air_density.is_finite() && air_density > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("air_density must be finite and positive, got {air_density}"),
            });
        }
        if !(speed_of_sound.is_finite() && speed_of_sound > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!(
                    "speed_of_sound must be finite and positive, got {speed_of_sound}"
                ),
            });
        }
        if !(blockage_factor.is_finite() && blockage_factor > 0.0 && blockage_factor <= 1.0) {
            return Err(crate::RailError::Invalid {
                message: format!("blockage_factor must be in (0, 1], got {blockage_factor}"),
            });
        }
        Ok(Self {
            air_density,
            speed_of_sound,
            blockage_factor,
        })
    }

    /// Default sea-level air, 340 m/s sound speed, 0.6 blockage.
    pub fn default_high_speed() -> RailResult<Self> {
        Self::new(1.225, 340.0, 0.6)
    }

    /// Pressure pulse in pascals for entry speed `v`.
    pub fn pressure_pulse_pa(&self, speed: f64) -> RailResult<f64> {
        if !(speed.is_finite() && speed >= 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("speed must be finite and non-negative, got {speed}"),
            });
        }
        Ok(self.air_density * self.speed_of_sound * speed * self.blockage_factor)
    }
}

/// Crosswind stability index.
///
/// Simplified as the ratio of overturning aerodynamic moment to
/// gravitational restoring moment, both per unit vehicle length.
///
/// ```text
///   CSI = (ρ · v_x² · A · h) / (m · g · w/2)
/// ```
///
/// `CSI > 1` ⇒ risk of overturn; `CSI < 0.5` ⇒ safe.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CrosswindStability {
    /// Sidewind speed in m/s.
    pub crosswind_speed: f64,
    /// Train speed in m/s.
    pub train_speed: f64,
    /// Side area in m² (per unit length, × vehicle length → force).
    pub side_area_per_m: f64,
    /// Centre-of-pressure height above rail in metres.
    pub cop_height_m: f64,
    /// Vehicle mass per unit length in kg/m.
    pub mass_per_m: f64,
    /// Track gauge in metres (lever-arm length is half the gauge).
    pub gauge: f64,
}

impl CrosswindStability {
    /// Crosswind stability index (dimensionless).
    pub fn index(&self) -> RailResult<f64> {
        for (name, val) in [
            ("crosswind_speed", self.crosswind_speed),
            ("train_speed", self.train_speed),
            ("side_area_per_m", self.side_area_per_m),
            ("cop_height_m", self.cop_height_m),
            ("mass_per_m", self.mass_per_m),
            ("gauge", self.gauge),
        ] {
            if !(val.is_finite() && val > 0.0) {
                return Err(crate::RailError::Invalid {
                    message: format!("{name} must be finite and positive, got {val}"),
                });
            }
        }
        let rho = 1.225_f64;
        let g = 9.80665_f64;
        let v_x = self.crosswind_speed;
        let v_t = self.train_speed;
        let v_rel_sq = v_x * v_x + v_t * v_t;
        let moment_aero = rho * v_rel_sq * self.side_area_per_m * self.cop_height_m;
        let moment_grav = self.mass_per_m * g * (0.5 * self.gauge);
        Ok(moment_aero / moment_grav)
    }
}

/// Slipstream velocity decay behind a train.
///
/// Empirical law (Stanton–Pott): the slipstream velocity at distance
/// `x` behind the tail is
///
/// ```text
///   v_s(x) = v_0 · (x_0 / (x + x_0))^0.5
/// ```
///
/// where `v_0` is the train speed and `x_0` is a characteristic decay
/// length (typically 5–10 m).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SlipstreamDecay {
    /// Train speed in m/s.
    pub train_speed: f64,
    /// Characteristic decay length in metres.
    pub decay_length_m: f64,
}

impl SlipstreamDecay {
    pub fn new(train_speed: f64, decay_length_m: f64) -> RailResult<Self> {
        if !(train_speed.is_finite() && train_speed >= 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("train_speed must be finite and non-negative, got {train_speed}"),
            });
        }
        if !(decay_length_m.is_finite() && decay_length_m > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!(
                    "decay_length_m must be finite and positive, got {decay_length_m}"
                ),
            });
        }
        Ok(Self {
            train_speed,
            decay_length_m,
        })
    }

    /// Slipstream velocity in m/s at distance `x` metres behind the
    /// train tail.
    pub fn velocity_at(&self, x_m: f64) -> RailResult<f64> {
        if !(x_m.is_finite() && x_m >= 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("x_m must be finite and non-negative, got {x_m}"),
            });
        }
        Ok(self.train_speed * (self.decay_length_m / (x_m + self.decay_length_m)).sqrt())
    }
}

/// Train aerodynamics top-level analyser.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TrainAerodynamics {
    pub tunnel: TunnelPressurePulse,
    pub crosswind: CrosswindStability,
    pub slipstream: SlipstreamDecay,
}

impl TrainAerodynamics {
    /// Build a default high-speed train aerodynamic model.
    pub fn default_high_speed() -> RailResult<Self> {
        Ok(Self {
            tunnel: TunnelPressurePulse::default_high_speed()?,
            crosswind: CrosswindStability {
                crosswind_speed: 20.0,
                train_speed: 80.0,
                side_area_per_m: 3.5,
                cop_height_m: 1.8,
                mass_per_m: 1500.0,
                gauge: 1.435,
            },
            slipstream: SlipstreamDecay::new(80.0, 7.0)?,
        })
    }

    /// Convenience: pressure pulse for the configured tunnel model.
    pub fn tunnel_pressure(&self, speed: f64) -> RailResult<f64> {
        self.tunnel.pressure_pulse_pa(speed)
    }

    /// Convenience: crosswind index.
    pub fn crosswind_index(&self) -> RailResult<f64> {
        self.crosswind.index()
    }

    /// Convenience: slipstream velocity.
    pub fn slipstream_at(&self, x_m: f64) -> RailResult<f64> {
        self.slipstream.velocity_at(x_m)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn tunnel_pressure_scales_with_speed() {
        let t = TunnelPressurePulse::default_high_speed().unwrap();
        let p1 = t.pressure_pulse_pa(30.0).unwrap();
        let p2 = t.pressure_pulse_pa(60.0).unwrap();
        assert!(approx_eq(p2 / p1, 2.0, 1e-9));
    }

    #[test]
    fn crosswind_index_positive() {
        let cw = CrosswindStability {
            crosswind_speed: 20.0,
            train_speed: 80.0,
            side_area_per_m: 3.5,
            cop_height_m: 1.8,
            mass_per_m: 1500.0,
            gauge: 1.435,
        };
        let i = cw.index().unwrap();
        assert!(i > 0.0 && i.is_finite());
    }

    #[test]
    fn slipstream_velocity_decays_with_distance() {
        let s = SlipstreamDecay::new(80.0, 7.0).unwrap();
        let v_near = s.velocity_at(1.0).unwrap();
        let v_far = s.velocity_at(50.0).unwrap();
        assert!(v_near > v_far);
        // At x → 0: v ≈ v_0 · 1 = v_0.
        let v_zero = s.velocity_at(0.0).unwrap();
        assert!(approx_eq(v_zero, 80.0, 1e-9));
        // At x → ∞: v → 0.
        let v_inf = s.velocity_at(1.0e6).unwrap();
        assert!(v_inf < 80.0 * 5e-3);
    }

    #[test]
    fn train_aerodynamics_default_is_valid() {
        let a = TrainAerodynamics::default_high_speed().unwrap();
        assert!(a.tunnel_pressure(80.0).unwrap() > 0.0);
        assert!(a.crosswind_index().unwrap().is_finite());
        assert!(a.slipstream_at(10.0).unwrap() > 0.0);
    }

    #[test]
    fn invalid_inputs_are_caught() {
        assert!(TunnelPressurePulse::new(0.0, 340.0, 0.6).is_err());
        assert!(TunnelPressurePulse::new(1.225, 0.0, 0.6).is_err());
        assert!(TunnelPressurePulse::new(1.225, 340.0, 1.5).is_err());
        assert!(SlipstreamDecay::new(-1.0, 5.0).is_err());
        assert!(SlipstreamDecay::new(10.0, 0.0).is_err());
    }
}
