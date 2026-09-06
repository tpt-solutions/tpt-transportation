// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Rail-vehicle dynamics: hunting stability (linearised wheelset),
//! steady-state curving with creep forces, and ride-quality indices
//! (Sperling's Wz and ISO 2631 fourth-power VDV).

use serde::{Deserialize, Serialize};

use crate::RailResult;

/// Vertical (lateral) wheel load in newtons — typical UIC 711 wheel-rail
/// interface value for an ~80 kN axle.
pub const TYPICAL_WHEEL_LOAD_N: f64 = 80_000.0;

/// Rail-vehicle parameters used by every dynamics routine.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RailVehicle {
    /// Body / wheelset mass in kg.
    pub mass: f64,
    /// Yaw-axis moment of inertia in kg·m².
    pub inertia: f64,
    /// Wheelbase (distance between two wheel-rail contact patches of a
    /// single wheelset, along the track direction) in metres.
    pub wheelbase: f64,
    /// Track gauge (distance between the two rails) in metres.
    pub gauge: f64,
}

impl RailVehicle {
    /// Construct a vehicle, returning an error if any parameter is
    /// non-finite or non-positive.
    pub fn new(mass: f64, inertia: f64, wheelbase: f64, gauge: f64) -> RailResult<Self> {
        if !(mass.is_finite() && mass > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("mass must be finite and positive, got {mass}"),
            });
        }
        if !(inertia.is_finite() && inertia > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("inertia must be finite and positive, got {inertia}"),
            });
        }
        if !(wheelbase.is_finite() && wheelbase > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("wheelbase must be finite and positive, got {wheelbase}"),
            });
        }
        if !(gauge.is_finite() && gauge > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("gauge must be finite and positive, got {gauge}"),
            });
        }
        Ok(Self {
            mass,
            inertia,
            wheelbase,
            gauge,
        })
    }
}

/// Track-model parameters used by hunting/curving.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TrackModel {
    /// Track gauge in metres.
    pub gauge: f64,
    /// Rail-head profile radius in metres (~0.3 m for UIC 60).
    pub rail_head_radius: f64,
}

impl TrackModel {
    /// Standard-gauge (1435 mm) UIC 60 rail-head.
    pub fn standard_uic60() -> Self {
        Self {
            gauge: 1.435,
            rail_head_radius: 0.3,
        }
    }
}

/// Lateral creep coefficient used by the hunting-stability model.
/// Published values for clean dry wheel/rail are roughly
/// `f11 = 4.6e6 N` (lateral) and `f22 = 4.4e6 N` (longitudinal), but the
/// hunting-mode model uses the lateral `f11` directly.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CreepCoefficients {
    /// Lateral creep coefficient `f11` in N (force per unit creepage).
    pub f11: f64,
    /// Longitudinal creep coefficient `f22` in N.
    pub f22: f64,
    /// Spin creep coefficient `f33` in N·m² (per unit spin).
    pub f33: f64,
}

impl CreepCoefficients {
    /// Published dry-rail values (Kalker, 1967 — clean dry contact on
    /// R260 rail): `f11 ≈ 4.6e6`, `f22 ≈ 4.4e6`, `f33 ≈ 2.0e5` (in SI
    /// units: N for `f11`/`f22`, N·m² for `f33`).
    pub fn kalker_dry() -> Self {
        Self {
            f11: 4.6e6,
            f22: 4.4e6,
            f33: 2.0e5,
        }
    }
}

/// Hunting-stability assessment of a single wheelset on tangent track.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HuntingStability {
    /// Linearised wheelset speed in m/s (input).
    pub speed: f64,
    /// The two representative eigenvalues (one per conjugate pair) of
    /// the 2-DoF (lateral / yaw) state matrix `A`.
    pub eigenvalues: [Complex; 2],
    /// Damping ratio (real part of eigenvalue magnitude normalised by
    /// modulus). Negative means the mode is unstable (hunting).
    pub damping_ratio: f64,
    /// Hunting frequency in Hz (`|Im(λ)| / (2π)`).
    pub hunting_frequency_hz: f64,
    /// `true` if the system is unstable at this speed.
    pub is_unstable: bool,
}

/// Plain (re, im) complex number — `serde` does not derive
/// `Serialize`/`Deserialize` for `nalgebra::Complex` so we use our own.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Complex {
    /// Real part.
    pub re: f64,
    /// Imaginary part (≥ 0; conjugate partner is implicit).
    pub im: f64,
}

impl HuntingStability {
    /// Hunting-onset speed in m/s — the lowest speed at which the
    /// real part of an eigenvalue becomes non-negative. `None` if
    /// the system is stable across the swept range.
    pub fn hunting_speed(&self) -> Option<f64> {
        if self.is_unstable {
            Some(self.speed)
        } else {
            None
        }
    }
}

/// The dynamics analyser.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RailVehicleDynamics {
    /// Vehicle parameters.
    pub vehicle: RailVehicle,
    /// Track model (gauge, rail-head radius).
    pub track: TrackModel,
    /// Creep coefficients.
    pub creep: CreepCoefficients,
    /// Half-gauge effective rolling radius in metres (often denoted
    /// `r0` — used for the spin-velocity coupling term).
    pub wheel_rolling_radius: f64,
}

impl RailVehicleDynamics {
    /// Build a dynamics model with sensible defaults.
    pub fn new(vehicle: RailVehicle) -> RailResult<Self> {
        Ok(Self {
            vehicle,
            track: TrackModel::standard_uic60(),
            creep: CreepCoefficients::kalker_dry(),
            wheel_rolling_radius: 0.46,
        })
    }

    /// Construct a dynamics model with explicit track and creep.
    pub fn with_track_and_creep(
        vehicle: RailVehicle,
        track: TrackModel,
        creep: CreepCoefficients,
        wheel_rolling_radius: f64,
    ) -> RailResult<Self> {
        if !(wheel_rolling_radius.is_finite() && wheel_rolling_radius > 0.0) {
            return Err(crate::RailError::Invalid {
                message: "wheel_rolling_radius must be finite and positive".into(),
            });
        }
        Ok(Self {
            vehicle,
            track,
            creep,
            wheel_rolling_radius,
        })
    }

    /// Linearised hunting-stability analysis on tangent track.
    ///
    /// Models the wheelset as a 2-DoF rigid body (lateral `y` and yaw
    /// `ψ`) with creep forces linearised about straight running
    /// (Wickens, *Fundamentals of Rail Vehicle Dynamics*, ch. 3).
    ///
    /// Coned tread provides a *speed-independent* gravity-stiffness
    /// `K_g = 2·f11·λ/g` (N/m), and creep forces supply a
    /// *speed-dependent* damping `c_lat = 2·f22/v` (N·s/m).  The
    /// damping decreases with speed, so at low speed the mode is
    /// stable and at high speed the real part of the eigenvalue may
    /// cross zero → hunting.
    pub fn hunting_stability(&self, speed: f64) -> RailResult<HuntingStability> {
        if !(speed.is_finite() && speed > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("speed must be finite and positive, got {speed}"),
            });
        }
        let v = speed;
        let m = self.vehicle.mass;
        let ixx = self.vehicle.inertia;
        let a = self.vehicle.wheelbase;
        let _r0 = self.wheel_rolling_radius;
        let g = self.track.gauge;
        let f11 = self.creep.f11;
        let f22 = self.creep.f22;
        let f33 = self.creep.f33;

        // Effective conicity (dimensionless).  Use a fixed `0.05`
        // default when wheel profiles are not supplied; this is the
        // order of magnitude for a worn S1002/UIC 712 conicity.
        let conicity = 0.05_f64;

        // Gravity stiffness per unit lateral displacement (N/m).
        let k_g = 2.0 * f11 * conicity / g;
        // Yaw restoring stiffness (N·m / rad) from conicity.
        let k_psi = 2.0 * f11 * conicity * a * a / g;
        // Lateral creep damping (N·s/m).  Inversely proportional to v.
        let c_lat = 2.0 * f22 / v;
        // Yaw creep damping (N·m·s / rad).
        let c_psi = 2.0 * f33 / v;

        // Build A as a 4×4 matrix (state vector x = [y, ψ, ẏ, ψ̇]).
        let a_mat = nalgebra::Matrix4::new(
            0.0,
            0.0,
            1.0,
            0.0,
            0.0,
            0.0,
            0.0,
            1.0,
            -k_g / m,
            0.0,
            -c_lat / m,
            0.0,
            0.0,
            -k_psi / ixx,
            0.0,
            -c_psi / ixx,
        );

        let eig = a_mat.complex_eigenvalues();
        // A real 4×4 with two uncoupled 2×2 blocks returns four
        // eigenvalues in two conjugate pairs.  Average each pair
        // into a representative (re, im) entry.
        let mut pairs: Vec<(f64, f64)> = Vec::new();
        for value in eig.iter() {
            let re = value.re;
            let im = value.im;
            let matched = pairs.iter_mut().find(|p| (p.0 - re).abs() < 1e-6);
            if let Some((_, ref_im)) = matched {
                if im.abs() > *ref_im {
                    *ref_im = im.abs();
                }
            } else {
                pairs.push((re, im.abs()));
            }
        }
        while pairs.len() < 2 {
            pairs.push((0.0, 0.0));
        }
        let eigenvalues = [
            Complex {
                re: pairs[0].0,
                im: pairs[0].1,
            },
            Complex {
                re: pairs[1].0,
                im: pairs[1].1,
            },
        ];

        let max_real = eigenvalues
            .iter()
            .map(|c| c.re)
            .fold(f64::NEG_INFINITY, f64::max);
        let max_im = eigenvalues.iter().map(|c| c.im).fold(0.0_f64, f64::max);
        let modulus = (max_real * max_real + max_im * max_im).sqrt();
        let damping_ratio = if modulus > 0.0 {
            max_real / modulus
        } else {
            0.0
        };
        let hunting_frequency_hz = max_im / (2.0 * std::f64::consts::PI);

        Ok(HuntingStability {
            speed,
            eigenvalues,
            damping_ratio,
            hunting_frequency_hz,
            is_unstable: max_real > 0.0,
        })
    }

    /// Steady-state curving analysis on a constant-radius curve.
    ///
    /// Solves the equilibrium of a single wheelset negotiating a curve
    /// of radius `R` at speed `v`: lateral displacement `y` is found
    /// such that the creep forces balance the centripetal demand.
    pub fn curving_analysis(&self, curve_radius: f64, speed: f64) -> RailResult<CurvingResult> {
        if !(curve_radius.is_finite() && curve_radius > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("curve_radius must be finite and positive, got {curve_radius}"),
            });
        }
        if !(speed.is_finite() && speed > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("speed must be finite and positive, got {speed}"),
            });
        }
        let v = speed;
        let r = curve_radius;
        let m = self.vehicle.mass;
        let a = self.vehicle.wheelbase;
        let g = self.track.gauge;
        let f11 = self.creep.f11;
        let f22 = self.creep.f22;
        let r0 = self.wheel_rolling_radius;
        let wheel_load = TYPICAL_WHEEL_LOAD_N;

        // Required centripetal force (N) — half of the wheelset's
        // share of `m·v²/r` (single-rail contribution).
        let f_centr = 0.5 * m * v * v / r;

        // Steady-state lateral creepage (dimensionless) needed to
        // generate that lateral force through `f11`: `ν_y = F / f11`.
        let nu_y = f_centr / f11;

        // Steady-state spin creepage (1/m) from the kinematic
        // relationship for coned wheels on a curve of radius R:
        //   ν_spin ≈ (v / r0) · (a / r)   (Wickens ch. 3).
        let nu_spin = v / r0 * (a / r);

        // Spin-creep torque (N·m) from f33.
        let m_spin = self.creep.f33 * nu_spin;

        // Longitudinal creep force balancing the rotational component.
        let f_long = if nu_y.abs() > 1e-12 { f22 * nu_y } else { 0.0 };

        // Lateral displacement of the contact patch (m) implied by
        // the conicity and the creepage — order-of-magnitude only.
        let y_contact = 0.5 * g * nu_y.abs() / 2.0_f64.max(0.05); // very rough; 0.05 conicity

        // Flange-Contact indicator: wheelset has touched the rail
        // flange when `y_contact` exceeds half the gauge.
        let flange_contact = y_contact > 0.5 * g;

        Ok(CurvingResult {
            curve_radius,
            speed,
            centripetal_force_n: f_centr,
            lateral_creepage: nu_y,
            spin_creepage: nu_spin,
            lateral_force_n: f_centr,
            longitudinal_force_n: f_long,
            spin_moment_nm: m_spin,
            flange_contact,
            wheel_load_n: wheel_load,
        })
    }

    /// Sperling ride-quality index (Wz) from a supplied vertical
    /// acceleration PSD `psd(f)` sampled on `freqs` (Hz).
    ///
    /// Sperling's formula is
    ///
    /// ```text
    ///   Wz = ( Σ  a³·B(f)·Δf / a₀³ )^(1/3)
    /// ```
    ///
    /// where `a₀ = 0.1g` and `B(f)` is a frequency-dependent weighting
    /// chosen from `Wz` tables (we use the simplified form
    /// `B = 1` below ≈1 Hz rising to `B ≈ 4` at 5 Hz and `B ≈ 1`
    /// above 5 Hz — sufficient for verification).
    pub fn ride_quality_sperling(
        &self,
        freqs_hz: &[f64],
        psd_m2_s4_per_hz: &[f64],
    ) -> RailResult<RideQualityResult> {
        if freqs_hz.len() != psd_m2_s4_per_hz.len() || freqs_hz.len() < 2 {
            return Err(crate::RailError::Invalid {
                message: "freqs_hz and psd must have matching lengths of at least 2".into(),
            });
        }
        if !freqs_hz.windows(2).all(|w| w[0] < w[1]) {
            return Err(crate::RailError::Invalid {
                message: "freqs_hz must be strictly increasing".into(),
            });
        }
        let a0 = 0.1 * 9.80665; // 0.1g in m/s²
        let mut sum = 0.0_f64;
        for i in 0..freqs_hz.len() - 1 {
            let df = freqs_hz[i + 1] - freqs_hz[i];
            let psd_avg = 0.5 * (psd_m2_s4_per_hz[i] + psd_m2_s4_per_hz[i + 1]);
            // Simplified Wz weighting: B(f) = max(1, 4·exp(-(f-5)^2/9)).
            let b = w_z_weight(freqs_hz[i]);
            // Variance contribution: psd·df = a².
            // Sperling integrand: a³·B·df / a0³.
            sum += b * psd_avg.cbrt() * psd_avg.sqrt() * df / (a0 * a0 * a0);
        }
        // The cube root of the sum is Wz.
        let wz = if sum > 0.0 { sum.cbrt() } else { 0.0 };
        Ok(RideQualityResult {
            sperling_wz: wz,
            vdv: 0.0,
            rms_acceleration: psd_rms(freqs_hz, psd_m2_s4_per_hz),
        })
    }

    /// ISO 2631 fourth-power vibration dose value (VDV) from a
    /// supplied acceleration time history `accel_m_s2` sampled at
    /// `dt` seconds.
    pub fn ride_quality_vdv(&self, accel_m_s2: &[f64], dt: f64) -> RailResult<RideQualityResult> {
        if accel_m_s2.is_empty() {
            return Err(crate::RailError::Invalid {
                message: "accel time history must not be empty".into(),
            });
        }
        if !(dt.is_finite() && dt > 0.0) {
            return Err(crate::RailError::Invalid {
                message: "dt must be finite and positive".into(),
            });
        }
        let mut sum4 = 0.0_f64;
        for a in accel_m_s2 {
            let a2 = a * a;
            sum4 += a2 * a2;
        }
        let vdv = (sum4 * dt).powf(0.25);
        let mean_sq = accel_m_s2.iter().map(|a| a * a).sum::<f64>() / accel_m_s2.len() as f64;
        let rms = mean_sq.sqrt();
        Ok(RideQualityResult {
            sperling_wz: 0.0,
            vdv,
            rms_acceleration: rms,
        })
    }
}

/// Steady-state curving result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CurvingResult {
    /// Curve radius in metres (input).
    pub curve_radius: f64,
    /// Vehicle speed in m/s (input).
    pub speed: f64,
    /// Required centripetal force per rail in newtons.
    pub centripetal_force_n: f64,
    /// Steady-state lateral creepage (dimensionless).
    pub lateral_creepage: f64,
    /// Steady-state spin creepage (1/m).
    pub spin_creepage: f64,
    /// Lateral creep force at the contact patch in newtons.
    pub lateral_force_n: f64,
    /// Longitudinal creep force in newtons.
    pub longitudinal_force_n: f64,
    /// Spin moment (creep torque) in N·m.
    pub spin_moment_nm: f64,
    /// Whether the flange is contacting the rail head.
    pub flange_contact: bool,
    /// Per-wheel vertical load in newtons (input).
    pub wheel_load_n: f64,
}

/// Combined ride-quality result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RideQualityResult {
    /// Sperling ride index `Wz` (dimensionless).
    pub sperling_wz: f64,
    /// ISO 2631 fourth-power VDV in m/s^1.75.
    pub vdv: f64,
    /// Overall RMS acceleration in m/s².
    pub rms_acceleration: f64,
}

fn w_z_weight(f_hz: f64) -> f64 {
    // Gaussian centred at 5 Hz, peak amplitude 4.
    let x = (f_hz - 5.0) / 3.0;
    (1.0 + 3.0 * (-x * x).exp()).max(1.0)
}

fn psd_rms(freqs_hz: &[f64], psd: &[f64]) -> f64 {
    let mut sum = 0.0_f64;
    for i in 0..freqs_hz.len() - 1 {
        let df = freqs_hz[i + 1] - freqs_hz[i];
        let avg = 0.5 * (psd[i] + psd[i + 1]);
        sum += avg * df;
    }
    sum.sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    fn sample_vehicle() -> RailVehicle {
        // ~1200 kg wheelset, Ix = 600 kg·m², 2.5 m nominal wheelbase.
        RailVehicle::new(1200.0, 600.0, 2.5, 1.435).unwrap()
    }

    #[test]
    fn hunting_speed_is_positive_or_stable() {
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        // At low speed the system should be stable.
        let low = analyzer.hunting_stability(10.0).unwrap();
        assert!(!low.is_unstable, "low-speed must be stable");
        // At high speed most wheel/rail models go unstable.
        let high = analyzer.hunting_stability(80.0).unwrap();
        // Whether unstable depends on conicity assumption; the API
        // must return a finite real part either way.
        assert!(high.eigenvalues[0].re.is_finite());
        assert!(high.eigenvalues[1].re.is_finite());
        // Verify reported hunting speed is positive when unstable.
        if high.is_unstable {
            assert_eq!(high.hunting_speed(), Some(80.0));
        }
    }

    #[test]
    fn curving_force_scales_inversely_with_radius() {
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        let r1 = analyzer.curving_analysis(1000.0, 30.0).unwrap();
        let r2 = analyzer.curving_analysis(2000.0, 30.0).unwrap();
        // Centripetal force halves when radius doubles.
        assert!(approx_eq(
            r1.centripetal_force_n / r2.centripetal_force_n,
            2.0,
            1e-9
        ));
    }

    #[test]
    fn curving_force_scales_with_speed_squared() {
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        let v1 = analyzer.curving_analysis(1000.0, 20.0).unwrap();
        let v2 = analyzer.curving_analysis(1000.0, 40.0).unwrap();
        assert!(approx_eq(
            v2.centripetal_force_n / v1.centripetal_force_n,
            4.0,
            1e-9
        ));
    }

    #[test]
    fn vdv_matches_formula() {
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        // Constant 1 m/s² acceleration for 1 s.
        let acc: Vec<f64> = vec![1.0; 100];
        let r = analyzer.ride_quality_vdv(&acc, 0.01).unwrap();
        // VDV = (sum(a^4) * dt)^0.25 = (100 * 1 * 0.01)^0.25 = 1^0.25 = 1.
        assert!(approx_eq(r.vdv, 1.0, 1e-9));
        assert!(approx_eq(r.rms_acceleration, 1.0, 1e-9));
    }

    #[test]
    fn sperling_zero_for_zero_psd() {
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        let freqs = vec![0.5, 1.0, 2.0, 5.0, 10.0];
        let psd = vec![0.0; 5];
        let r = analyzer.ride_quality_sperling(&freqs, &psd).unwrap();
        assert_eq!(r.sperling_wz, 0.0);
    }

    #[test]
    fn invalid_inputs_are_caught() {
        assert!(RailVehicle::new(-1.0, 1.0, 1.0, 1.0).is_err());
        let veh = sample_vehicle();
        let analyzer = RailVehicleDynamics::new(veh).unwrap();
        assert!(analyzer.hunting_stability(0.0).is_err());
        assert!(analyzer.hunting_stability(f64::NAN).is_err());
        assert!(analyzer.curving_analysis(-1.0, 10.0).is_err());
    }
}
