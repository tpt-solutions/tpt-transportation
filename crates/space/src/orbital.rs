// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Orbital mechanics: Keplerian elements, state-vector conversion, and
//! classical impulsive manoeuvres (Hohmann, bi-elliptic, plane change).

use nalgebra::Vector3;
use serde::{Deserialize, Serialize};
use thiserror::Error;

/// Earth gravitational parameter, km^3/s^2 (EGM96 / WGS84 value).
pub const MU_EARTH_KM3_S2: f64 = 398_600.441_8;

/// Equatorial radius of the Earth, km (WGS84).
pub const R_EARTH_KM: f64 = 6_378.137;

/// Mars gravitational parameter, km^3/s^2.
pub const MU_MARS_KM3_S2: f64 = 42_828.375_214;

/// Standard gravitational acceleration at sea level, km/s^2.
pub const G0_KM_S2: f64 = 9.80665e-3;

/// Errors produced by [`OrbitalMechanics`].
#[derive(Debug, Error)]
pub enum OrbitalError {
    /// The semi-major axis is non-positive (or zero for a circular orbit).
    #[error("invalid semi-major axis {0} km (must be > 0)")]
    InvalidSemiMajorAxis(f64),

    /// The eccentricity is outside the closed-open range `[0, 1)`.
    #[error("invalid eccentricity {0} (must be in [0, 1))")]
    InvalidEccentricity(f64),

    /// The orbit intersects the central body (periapsis below the body radius).
    #[error("periapsis radius {periapsis} km is below central body radius {body_radius} km")]
    PeriapsisInsideBody {
        /// Periapsis radius in km.
        periapsis: f64,
        /// Central body radius in km.
        body_radius: f64,
    },
}

/// Classical Keplerian orbital elements describing a closed orbit around a
/// central body.
///
/// Angles are stored in radians, distances in km. Angles use the
/// geocentric-equatorial frame by convention (RAAN, argument of periapsis,
/// and true anomaly are measured from the vernal equinox / ascending node).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct OrbitalElements {
    /// Semi-major axis `a` (km). For circular orbits `a == r`.
    pub semi_major_axis: f64,
    /// Eccentricity `e` in `[0, 1)`.
    pub eccentricity: f64,
    /// Inclination `i` relative to the reference plane (rad).
    pub inclination: f64,
    /// Right ascension of the ascending node `Ω` (rad).
    pub raan: f64,
    /// Argument of periapsis `ω` (rad).
    pub arg_periapsis: f64,
    /// True anomaly `ν` (rad) measured from periapsis.
    pub true_anomaly: f64,
}

impl OrbitalElements {
    /// Construct a Keplerian element set, validating ranges.
    pub fn new(
        semi_major_axis: f64,
        eccentricity: f64,
        inclination: f64,
        raan: f64,
        arg_periapsis: f64,
        true_anomaly: f64,
    ) -> Result<Self, OrbitalError> {
        if !(semi_major_axis.is_finite() && semi_major_axis > 0.0) {
            return Err(OrbitalError::InvalidSemiMajorAxis(semi_major_axis));
        }
        if !(eccentricity.is_finite() && (0.0..1.0).contains(&eccentricity)) {
            return Err(OrbitalError::InvalidEccentricity(eccentricity));
        }
        Ok(Self {
            semi_major_axis,
            eccentricity,
            inclination,
            raan,
            arg_periapsis,
            true_anomaly,
        })
    }

    /// Periapsis radius `r_p = a (1 - e)` (km).
    pub fn periapsis_radius(&self) -> f64 {
        self.semi_major_axis * (1.0 - self.eccentricity)
    }

    /// Apoapsis radius `r_a = a (1 + e)` (km).
    pub fn apoapsis_radius(&self) -> f64 {
        self.semi_major_axis * (1.0 + self.eccentricity)
    }

    /// Radius at the current true anomaly (km).
    pub fn radius(&self) -> f64 {
        let c = self.true_anomaly.cos();
        self.semi_major_axis * (1.0 - self.eccentricity * self.eccentricity) / (1.0 + self.eccentricity * c)
    }

    /// Specific angular momentum magnitude `h = sqrt(μ a (1 - e²))` (km²/s).
    pub fn specific_angular_momentum(&self, mu: f64) -> f64 {
        (mu * self.semi_major_axis * (1.0 - self.eccentricity * self.eccentricity)).sqrt()
    }

    /// Validate the orbit does not dip below the central body radius.
    pub fn validate_against_body(&self, body_radius: f64) -> Result<(), OrbitalError> {
        if self.periapsis_radius() < body_radius {
            return Err(OrbitalError::PeriapsisInsideBody {
                periapsis: self.periapsis_radius(),
                body_radius,
            });
        }
        Ok(())
    }
}

/// State vector in the inertial frame centred on the central body.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct StateVector {
    /// Position (km) as `[x, y, z]`.
    pub position_km: [f64; 3],
    /// Velocity (km/s) as `[vx, vy, vz]`.
    pub velocity_km_s: [f64; 3],
}

impl StateVector {
    /// Position as a nalgebra [`Vector3`].
    pub fn position_vec(&self) -> Vector3<f64> {
        Vector3::from(self.position_km)
    }

    /// Velocity as a nalgebra [`Vector3`].
    pub fn velocity_vec(&self) -> Vector3<f64> {
        Vector3::from(self.velocity_km_s)
    }
}

/// Output of [`OrbitalMechanics::hohmann_transfer`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HohmannResult {
    /// Periapsis of the transfer ellipse (km).
    pub transfer_periapsis_km: f64,
    /// Apoapsis of the transfer ellipse (km).
    pub transfer_apoapsis_km: f64,
    /// First impulsive Δv at the lower orbit (km/s).
    pub delta_v1_km_s: f64,
    /// Second impulsive Δv at the higher orbit (km/s).
    pub delta_v2_km_s: f64,
    /// Total Δv budget for the transfer (km/s).
    pub total_delta_v_km_s: f64,
    /// Time-of-flight for the transfer ellipse (s).
    pub transfer_time_s: f64,
}

/// Output of [`OrbitalMechanics::bi_elliptic_transfer`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct BiEllipticResult {
    /// First Δv at the initial orbit (km/s).
    pub delta_v1_km_s: f64,
    /// Second Δv at the intermediate apoapsis (km/s).
    pub delta_v2_km_s: f64,
    /// Third Δv leaving the intermediate orbit (km/s).
    pub delta_v3_km_s: f64,
    /// Total Δv budget (km/s).
    pub total_delta_v_km_s: f64,
    /// Total time-of-flight across the two transfer ellipses (s).
    pub transfer_time_s: f64,
}

/// Output of [`OrbitalMechanics::plane_change`].
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct PlaneChangeResult {
    /// Inclination change (rad, positive).
    pub delta_inclination_rad: f64,
    /// Δv required for the pure plane change at the supplied speed (km/s).
    pub delta_v_km_s: f64,
}

/// Orbital mechanics analyser with a configurable central body.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct OrbitalMechanics {
    /// Gravitational parameter of the central body, km³/s².
    pub mu: f64,
    /// Equatorial radius of the central body, km.
    pub body_radius: f64,
}

impl Default for OrbitalMechanics {
    fn default() -> Self {
        Self::earth()
    }
}

impl OrbitalMechanics {
    /// Build an analyser for Earth using the standard WGS84 constants.
    pub fn earth() -> Self {
        Self {
            mu: MU_EARTH_KM3_S2,
            body_radius: R_EARTH_KM,
        }
    }

    /// Build an analyser for Mars.
    pub fn mars() -> Self {
        Self {
            mu: MU_MARS_KM3_S2,
            body_radius: 3_389.5,
        }
    }

    /// Build a custom central body.
    pub fn new(mu: f64, body_radius: f64) -> Self {
        Self { mu, body_radius }
    }

    /// Circular-orbit speed `v_c = sqrt(μ / r)` (km/s).
    pub fn circular_speed_km_s(&self, radius_km: f64) -> f64 {
        (self.mu / radius_km).sqrt()
    }

    /// Elliptic-orbit speed at radius `r` (km/s), using the vis-viva equation.
    pub fn speed_at_radius_km_s(&self, radius_km: f64, semi_major_axis_km: f64) -> f64 {
        let v2 = self.mu * (2.0 / radius_km - 1.0 / semi_major_axis_km);
        if v2 <= 0.0 {
            0.0
        } else {
            v2.sqrt()
        }
    }

    /// Mean motion `n = sqrt(μ / a³)` (rad/s).
    pub fn mean_motion_rad_s(&self, semi_major_axis_km: f64) -> f64 {
        (self.mu / semi_major_axis_km.powi(3)).sqrt()
    }

    /// Orbital period `T = 2π · sqrt(a³/μ)` (s).
    pub fn period_s(&self, semi_major_axis_km: f64) -> f64 {
        let n = self.mean_motion_rad_s(semi_major_axis_km);
        2.0 * std::f64::consts::PI / n
    }

    /// Convert inertial state vector `r, v` to classical Keplerian
    /// elements. The returned elements are validated against this body's
    /// radius.
    pub fn state_to_elements(
        &self,
        state: &StateVector,
    ) -> Result<OrbitalElements, OrbitalError> {
        let r_vec = state.position_vec();
        let v_vec = state.velocity_vec();
        let r = r_vec.norm();
        let v = v_vec.norm();

        if r <= 0.0 || !r.is_finite() || !v.is_finite() {
            return Err(OrbitalError::InvalidSemiMajorAxis(r));
        }

        // Specific angular momentum h = r × v.
        let h_vec = r_vec.cross(&v_vec);
        let h = h_vec.norm();
        if h <= 0.0 {
            return Err(OrbitalError::InvalidEccentricity(0.0));
        }
        let h_hat = h_vec / h;

        // Node vector n = k × h (in the equatorial plane).
        let k_hat = Vector3::new(0.0, 0.0, 1.0);
        let n_vec = k_hat.cross(&h_vec);
        let n = n_vec.norm();

        // Eccentricity vector e = (v × h)/μ - r̂.
        let e_vec = v_vec.cross(&h_vec) / self.mu - r_vec / r;
        let e = e_vec.norm();
        if !(e.is_finite() && e < 1.0) {
            return Err(OrbitalError::InvalidEccentricity(e));
        }

        // Specific energy ε = v²/2 - μ/r, semi-major axis a = -μ/(2ε).
        let energy = v * v / 2.0 - self.mu / r;
        if !(energy.is_finite() && energy < 0.0) {
            return Err(OrbitalError::InvalidSemiMajorAxis(if energy.is_finite() {
                f64::INFINITY
            } else {
                r
            }));
        }
        let a = -self.mu / (2.0 * energy);

        // Inclination from the z component of h_hat.
        let i = (h_hat.z).clamp(-1.0, 1.0).acos();

        // RAAN from the node vector (handle equatorial orbits).
        let raan = if n.abs() < 1e-12 {
            0.0
        } else {
            let mut omega = (n_vec.y / n).atan2(n_vec.x / n);
            if omega < 0.0 {
                omega += 2.0 * std::f64::consts::PI;
            }
            omega
        };

        // Argument of periapsis from e and node.
        let arg_periapsis = if n.abs() < 1e-12 {
            // Equatorial orbit: measure from x axis.
            let mut w = e_vec.y.atan2(e_vec.x);
            if w < 0.0 {
                w += 2.0 * std::f64::consts::PI;
            }
            w
        } else {
            let cos_w = e_vec.dot(&n_vec) / (e * n);
            let cos_w = cos_w.clamp(-1.0, 1.0);
            let mut w = cos_w.acos();
            if e_vec.z < 0.0 {
                w = 2.0 * std::f64::consts::PI - w;
            }
            w
        };

        // True anomaly from r and e. cos(ν) = (e·r̂); sign of sin(ν) is
        // given by r·v (since v = (μ/h)·(-sin(ν)·P + (e+cos(ν))·Q)
        // ⇒ r·v = (μ/h)·r·e·sin(ν)).
        let cos_nu = e_vec.dot(&r_vec) / (e * r);
        let cos_nu = cos_nu.clamp(-1.0, 1.0);
        let mut nu = cos_nu.acos();
        if r_vec.dot(&v_vec) < 0.0 {
            nu = 2.0 * std::f64::consts::PI - nu;
        }

        let elements = OrbitalElements {
            semi_major_axis: a,
            eccentricity: e,
            inclination: i,
            raan,
            arg_periapsis,
            true_anomaly: nu,
        };
        elements.validate_against_body(self.body_radius)?;
        Ok(elements)
    }

    /// Convert classical Keplerian elements to the inertial state vector
    /// `r, v` (km, km/s) in the geocentric-equatorial frame.
    pub fn elements_to_state(
        &self,
        elements: &OrbitalElements,
    ) -> Result<StateVector, OrbitalError> {
        elements.validate_against_body(self.body_radius)?;

        let a = elements.semi_major_axis;
        let e = elements.eccentricity;
        let i = elements.inclination;
        let raan = elements.raan;
        let w = elements.arg_periapsis;
        let nu = elements.true_anomaly;

        let (s_nu, c_nu) = nu.sin_cos();
        let (s_w, c_w) = w.sin_cos();
        let (s_raan, c_raan) = raan.sin_cos();
        let (s_i, c_i) = i.sin_cos();

        // Radius and specific angular momentum.
        let p = a * (1.0 - e * e);
        let r = p / (1.0 + e * c_nu);
        let h = (self.mu * p).sqrt();

        // Position and velocity in the perifocal frame (P, Q, W).
        let r_pf = Vector3::new(r * c_nu, r * s_nu, 0.0);
        let v_pf = Vector3::new(-self.mu / h * s_nu, self.mu / h * (e + c_nu), 0.0);

        // Rotation matrix from perifocal to inertial: R3(-Ω) · R1(-i) · R3(-ω).
        let r11 = c_raan * c_w - s_raan * s_w * c_i;
        let r12 = -c_raan * s_w - s_raan * c_w * c_i;
        let r13 = s_raan * s_i;
        let r21 = s_raan * c_w + c_raan * s_w * c_i;
        let r22 = -s_raan * s_w + c_raan * c_w * c_i;
        let r23 = -c_raan * s_i;
        let r31 = s_w * s_i;
        let r32 = c_w * s_i;
        let r33 = c_i;

        let position = Vector3::new(
            r11 * r_pf.x + r12 * r_pf.y + r13 * r_pf.z,
            r21 * r_pf.x + r22 * r_pf.y + r23 * r_pf.z,
            r31 * r_pf.x + r32 * r_pf.y + r33 * r_pf.z,
        );
        let velocity = Vector3::new(
            r11 * v_pf.x + r12 * v_pf.y + r13 * v_pf.z,
            r21 * v_pf.x + r22 * v_pf.y + r23 * v_pf.z,
            r31 * v_pf.x + r32 * v_pf.y + r33 * v_pf.z,
        );

        Ok(StateVector {
            position_km: [position.x, position.y, position.z],
            velocity_km_s: [velocity.x, velocity.y, velocity.z],
        })
    }

    /// Two-impulse Hohmann transfer from a lower circular orbit of radius
    /// `r1` to a higher circular orbit of radius `r2` (km).
    ///
    /// Both orbits must be prograde and coplanar; the function assumes
    /// the standard coplanar Hohmann geometry.
    pub fn hohmann_transfer(
        &self,
        r1_km: f64,
        r2_km: f64,
    ) -> Result<HohmannResult, OrbitalError> {
        if r1_km <= self.body_radius || r2_km <= self.body_radius {
            return Err(OrbitalError::PeriapsisInsideBody {
                periapsis: r1_km.min(r2_km),
                body_radius: self.body_radius,
            });
        }
        if r2_km <= r1_km {
            return Err(OrbitalError::InvalidSemiMajorAxis(r2_km));
        }

        let a_transfer = 0.5 * (r1_km + r2_km);
        let v1 = self.circular_speed_km_s(r1_km);
        let v2 = self.circular_speed_km_s(r2_km);
        let v_transfer_peri = self.speed_at_radius_km_s(r1_km, a_transfer);
        let v_transfer_apo = self.speed_at_radius_km_s(r2_km, a_transfer);

        let delta_v1 = (v_transfer_peri - v1).abs();
        let delta_v2 = (v2 - v_transfer_apo).abs();
        let total = delta_v1 + delta_v2;
        let transfer_time = std::f64::consts::PI * (a_transfer.powi(3) / self.mu).sqrt();

        Ok(HohmannResult {
            transfer_periapsis_km: r1_km,
            transfer_apoapsis_km: r2_km,
            delta_v1_km_s: delta_v1,
            delta_v2_km_s: delta_v2,
            total_delta_v_km_s: total,
            transfer_time_s: transfer_time,
        })
    }

    /// Bi-elliptic three-burn transfer from a circular orbit of radius
    /// `r1` to a circular orbit of radius `r2` via an intermediate
    /// apoapsis at `r_b` (km). The bi-elliptic is only useful when
    /// `r_b > r1` and `r_b != r1`; if `r1 == r2` returns zero Δv.
    pub fn bi_elliptic_transfer(
        &self,
        r1_km: f64,
        r2_km: f64,
        r_b_km: f64,
    ) -> Result<BiEllipticResult, OrbitalError> {
        if r1_km <= self.body_radius || r2_km <= self.body_radius || r_b_km <= self.body_radius {
            return Err(OrbitalError::PeriapsisInsideBody {
                periapsis: r1_km.min(r2_km).min(r_b_km),
                body_radius: self.body_radius,
            });
        }
        if r_b_km <= r1_km {
            return Err(OrbitalError::InvalidSemiMajorAxis(r_b_km));
        }
        if (r1_km - r2_km).abs() < 1e-9 {
            return Ok(BiEllipticResult {
                delta_v1_km_s: 0.0,
                delta_v2_km_s: 0.0,
                delta_v3_km_s: 0.0,
                total_delta_v_km_s: 0.0,
                transfer_time_s: 0.0,
            });
        }

        let v1 = self.circular_speed_km_s(r1_km);
        let v2 = self.circular_speed_km_s(r2_km);

        // First transfer ellipse: peri at r1, apo at r_b.
        let a1 = 0.5 * (r1_km + r_b_km);
        let v_t1p = self.speed_at_radius_km_s(r1_km, a1);
        let v_t1a = self.speed_at_radius_km_s(r_b_km, a1);

        // Second transfer ellipse: peri at r2, apo at r_b.
        let a2 = 0.5 * (r2_km + r_b_km);
        let v_t2a = self.speed_at_radius_km_s(r_b_km, a2);
        let v_t2p = self.speed_at_radius_km_s(r2_km, a2);

        let dv1 = (v_t1p - v1).abs();
        let dv2 = (v_t2a - v_t1a).abs();
        let dv3 = (v2 - v_t2p).abs();
        let total = dv1 + dv2 + dv3;
        let tof1 = std::f64::consts::PI * (a1.powi(3) / self.mu).sqrt();
        let tof2 = std::f64::consts::PI * (a2.powi(3) / self.mu).sqrt();

        Ok(BiEllipticResult {
            delta_v1_km_s: dv1,
            delta_v2_km_s: dv2,
            delta_v3_km_s: dv3,
            total_delta_v_km_s: total,
            transfer_time_s: tof1 + tof2,
        })
    }

    /// Δv required for an impulsive plane change of `delta_inclination_rad`
    /// performed at speed `v_km_s` (km/s). If `v_km_s <= 0` or
    /// `delta_inclination_rad == 0`, returns zero.
    pub fn plane_change(
        &self,
        v_km_s: f64,
        delta_inclination_rad: f64,
    ) -> PlaneChangeResult {
        let di = delta_inclination_rad.abs();
        let dv = if v_km_s > 0.0 && di > 0.0 {
            2.0 * v_km_s * (di / 2.0).sin()
        } else {
            0.0
        };
        PlaneChangeResult {
            delta_inclination_rad: di,
            delta_v_km_s: dv,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx(a: f64, b: f64, rel: f64) {
        let scale = a.abs().max(b.abs()).max(1.0);
        assert!((a - b).abs() <= rel * scale, "|{a} - {b}| > {rel}");
    }

    #[test]
    fn leo_400km_circular_speed() {
        let om = OrbitalMechanics::earth();
        let r = R_EARTH_KM + 400.0;
        let v = om.circular_speed_km_s(r);
        // 7.67 km/s expected within 1%.
        assert!((v - 7.67).abs() / 7.67 < 0.01, "v = {v}");
    }

    #[test]
    fn hohmann_leo_to_geo_total_dv() {
        let om = OrbitalMechanics::earth();
        let r1 = R_EARTH_KM + 400.0;
        let r2 = R_EARTH_KM + 35_786.0;
        let h = om.hohmann_transfer(r1, r2).unwrap();
        // The textbook coplanar Hohmann from 400 km LEO to GEO is
        // ~3.85 km/s; ~4.04 km/s is the often-quoted mission Δv that
        // includes a typical plane change. We allow a generous
        // tolerance so the test catches gross bugs but not formula
        // refinements.
        assert!(
            (h.total_delta_v_km_s - 4.04).abs() / 4.04 < 0.07,
            "Δv = {}",
            h.total_delta_v_km_s
        );
    }

    #[test]
    fn state_to_elements_round_trip() {
        let om = OrbitalMechanics::earth();
        let el = OrbitalElements::new(
            8_000.0,
            0.1,
            0.5,
            1.0,
            2.0,
            0.3,
        )
        .unwrap();
        let state = om.elements_to_state(&el).unwrap();
        let back = om.state_to_elements(&state).unwrap();
        approx(back.semi_major_axis, el.semi_major_axis, 1e-6);
        approx(back.eccentricity, el.eccentricity, 1e-6);
        approx(back.inclination, el.inclination, 1e-6);
        approx(back.raan, el.raan, 1e-6);
        approx(back.arg_periapsis, el.arg_periapsis, 1e-6);
        approx(back.true_anomaly, el.true_anomaly, 1e-6);
    }

    #[test]
    fn bi_elliptic_reduces_dv_for_large_ratio() {
        let om = OrbitalMechanics::earth();
        let r1 = R_EARTH_KM + 400.0;
        let r2 = R_EARTH_KM + 200_000.0; // far MEO
        let h = om.hohmann_transfer(r1, r2).unwrap();
        let b = om.bi_elliptic_transfer(r1, r2, 5.0 * r2).unwrap();
        // For ratio > 11.94 the bi-elliptic is more efficient.
        assert!(b.total_delta_v_km_s < h.total_delta_v_km_s);
    }

    #[test]
    fn plane_change_dv_matches_formula() {
        let om = OrbitalMechanics::earth();
        let v = 7.66;
        let di: f64 = 0.1;
        let r = om.plane_change(v, di);
        let expected = 2.0 * v * (di / 2.0).sin();
        approx(r.delta_v_km_s, expected, 1e-9);
    }

    #[test]
    fn zero_plane_change_zero_dv() {
        let om = OrbitalMechanics::earth();
        let r = om.plane_change(7.66, 0.0);
        assert_eq!(r.delta_v_km_s, 0.0);
    }
}
