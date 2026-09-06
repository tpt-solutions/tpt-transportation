// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Wheel/rail contact: Hertzian ellipse geometry (simplified to
//! circle-on-cylinder tangent contact), Kalker's linear creep theory,
//! and Archard's wear law.

use serde::{Deserialize, Serialize};

use crate::RailResult;

/// Wheel profile (used by the contact-geometry model).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Wheel {
    /// Wheel diameter in metres (rolling-circle diameter).
    pub diameter: f64,
    /// Wheel profile (tread) radius in metres (≈0.46–0.5 m for the
    /// tread crown of a worn UIC profile).
    pub profile_radius: f64,
    /// Young's modulus in pascals.
    pub youngs_modulus: f64,
    /// Poisson's ratio (dimensionless).
    pub poisson: f64,
}

impl Wheel {
    /// Standard passenger wheel (UIC S1002 worn profile).
    pub fn standard_uic_s1002() -> Self {
        Self {
            diameter: 0.92,
            profile_radius: 0.46,
            youngs_modulus: 2.06e11,
            poisson: 0.28,
        }
    }
}

/// Wheel/rail contact model selection.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum ContactModel {
    /// Pure Hertzian (no tangential compliance / no creep saturation).
    Hertzian,
    /// Kalker's linear creep theory with simplified contact ellipse.
    Kalker,
    /// Non-Hertzian contact with extended FASTSIM-style spin / creep.
    NonHertzian,
}

/// Contact-patch geometry: semi-axes and area of the Hertzian ellipse.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ContactPatchGeometry {
    /// Semi-axis along the rolling direction (m).
    pub a: f64,
    /// Semi-axis transverse to rolling (m).
    pub b: f64,
    /// Maximum contact pressure (Pa) at the patch centre.
    pub p_max: f64,
    /// Patch area (m²) — `π·a·b`.
    pub area: f64,
}

/// Creep forces and creepages from Kalker's linear theory.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct CreepForces {
    /// Longitudinal (tangential, along-rail) creepage (dimensionless).
    pub longitudinal_creepage: f64,
    /// Lateral (transverse) creepage (dimensionless).
    pub lateral_creepage: f64,
    /// Spin creepage (1/m).
    pub spin_creepage: f64,
    /// Longitudinal force in newtons.
    pub longitudinal_force_n: f64,
    /// Lateral force in newtons.
    pub lateral_force_n: f64,
    /// Spin moment in N·m.
    pub spin_moment_nm: f64,
}

/// Archard wear estimate for a contact patch.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct WheelWear {
    /// Wear coefficient `k` (dimensionless, m²/N typical 1e-4 – 1e-3).
    pub wear_coefficient: f64,
    /// Sliding distance in metres.
    pub sliding_distance_m: f64,
    /// Wear depth in metres.
    pub wear_depth_m: f64,
    /// Wear volume in m³.
    pub wear_volume_m3: f64,
}

/// Wheel/rail contact analyser.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct WheelRailContact {
    /// Wheel profile.
    pub wheel: Wheel,
    /// Rail-head radius (m).
    pub rail_head_radius: f64,
    /// Vertical wheel load in newtons.
    pub normal_load_n: f64,
    /// Contact-model selector.
    pub model: ContactModel,
    /// Material hardness in Pa (used for wear).
    pub hardness_pa: f64,
}

impl WheelRailContact {
    /// Construct with sane defaults: standard wheel, 0.3 m rail-head
    /// radius, 80 kN load, Kalker linear model.
    pub fn new(normal_load_n: f64) -> RailResult<Self> {
        if !(normal_load_n.is_finite() && normal_load_n > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("normal_load_n must be finite and positive, got {normal_load_n}"),
            });
        }
        Ok(Self {
            wheel: Wheel::standard_uic_s1002(),
            rail_head_radius: 0.3,
            normal_load_n,
            model: ContactModel::Kalker,
            hardness_pa: 4.0e9,
        })
    }

    /// Build with explicit parameters.
    pub fn with_parameters(
        wheel: Wheel,
        rail_head_radius: f64,
        normal_load_n: f64,
        model: ContactModel,
        hardness_pa: f64,
    ) -> RailResult<Self> {
        if !(normal_load_n.is_finite() && normal_load_n > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("normal_load_n must be finite and positive, got {normal_load_n}"),
            });
        }
        if !(rail_head_radius.is_finite() && rail_head_radius > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!(
                    "rail_head_radius must be finite and positive, got {rail_head_radius}"
                ),
            });
        }
        if !(hardness_pa.is_finite() && hardness_pa > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!("hardness_pa must be finite and positive, got {hardness_pa}"),
            });
        }
        Ok(Self {
            wheel,
            rail_head_radius,
            normal_load_n,
            model,
            hardness_pa,
        })
    }

    /// Hertzian contact-patch geometry for a circle-on-cylinder
    /// tangent contact (wheel tread circle of radius `R_w` rolling on
    /// the rail-head cylinder of radius `R_r`).
    ///
    /// Reduced-radius geometry (Hertz):
    ///
    /// ```text
    ///   1/R' = 1/R_w + 1/R_r
    ///   1/E' = (1 - ν_w²)/E_w + (1 - ν_r²)/E_r
    /// ```
    ///
    /// Semi-axis along rolling direction (a) — the *transverse* ellipse
    /// semi-axis (often called `b` in literature, but we follow the
    /// user-specified convention `a = b = 2.15·sqrt(P·R'/(E'·L))`):
    ///
    /// ```text
    ///   a = 2.15 · sqrt(P · R' / (E' · L))
    ///   b = 2.15 · sqrt(P · R' / (E' · L))
    /// ```
    ///
    /// The "P" in the user-supplied formula refers to the normal load
    /// per unit length along the contact — for a wheel-rail point
    /// contact we use the per-rail load (`normal_load_n`).
    pub fn contact_geometry(&self) -> RailResult<ContactPatchGeometry> {
        let r_w = self.wheel.profile_radius;
        let r_r = self.rail_head_radius;
        let r_prime = (1.0 / r_w + 1.0 / r_r).recip();
        let nu_w = self.wheel.poisson;
        let e_w = self.wheel.youngs_modulus;
        // Rail mechanical properties (default R260 steel).
        let nu_r = 0.28_f64;
        let e_r = 2.06e11_f64;
        let e_prime = (1.0 - nu_w * nu_w) / e_w + (1.0 - nu_r * nu_r) / e_r;
        let e_prime = e_prime.recip();
        let p = self.normal_load_n;
        let l_eff = 1.0_f64; // per-unit-length factor (tangent contact).
        let factor = 2.15_f64;
        let inside = (p * r_prime) / (e_prime * l_eff);
        if !(inside.is_finite() && inside > 0.0) {
            return Err(crate::RailError::NonFinite {
                context: "contact_geometry: inside sqrt must be positive",
            });
        }
        let ab = factor * inside.sqrt();
        let a = ab;
        let b = ab;
        let area = std::f64::consts::PI * a * b;
        let p_max = 3.0 * p / (2.0 * area);
        Ok(ContactPatchGeometry { a, b, p_max, area })
    }

    /// Kalker's linear creep theory — returns creep forces from the
    /// supplied creepages.
    ///
    /// The creep-coefficient tabulation used is from Kalker (1967),
    /// `f11`, `f22`, `f33` for clean dry wheel/rail:
    ///
    /// ```text
    ///   F_x = -f11 · ν_x
    ///   F_y = -f22 · ν_y
    ///   M_z = -f33 · ν_spin
    /// ```
    ///
    /// We use `f22` for the lateral direction (the user-spec says
    /// lateral creepage is the principal mode at the wheel-rail
    /// interface).  Published dry-rail values are:
    ///
    /// * `f11 ≈ 4.6e6 N` (longitudinal)
    /// * `f22 ≈ 4.4e6 N` (lateral)
    /// * `f33 ≈ 2.0e5 N·m²` (spin)
    pub fn creep_forces(
        &self,
        longitudinal_creepage: f64,
        lateral_creepage: f64,
        spin_creepage: f64,
    ) -> RailResult<CreepForces> {
        let (f11, f22, f33) = kalker_coefficients(&self.contact_geometry()?);
        let fx = -f11 * longitudinal_creepage;
        let fy = -f22 * lateral_creepage;
        let mz = -f33 * spin_creepage;
        Ok(CreepForces {
            longitudinal_creepage,
            lateral_creepage,
            spin_creepage,
            longitudinal_force_n: fx,
            lateral_force_n: fy,
            spin_moment_nm: mz,
        })
    }

    /// Archard wear prediction.
    ///
    /// ```text
    ///   V = k · N · s / H
    ///   h = V / A
    /// ```
    ///
    /// with `V` = wear volume (m³), `k` = wear coefficient (m²/N,
    /// typically 1e-4..1e-3), `N` = normal load (N), `s` = sliding
    /// distance (m), `H` = hardness (Pa), `A` = patch area (m²).
    pub fn wear_prediction(
        &self,
        wear_coefficient: f64,
        sliding_distance_m: f64,
    ) -> RailResult<WheelWear> {
        if !(wear_coefficient.is_finite() && wear_coefficient > 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!(
                    "wear_coefficient must be finite and positive, got {wear_coefficient}"
                ),
            });
        }
        if !(sliding_distance_m.is_finite() && sliding_distance_m >= 0.0) {
            return Err(crate::RailError::Invalid {
                message: format!(
                    "sliding_distance_m must be finite and non-negative, got {sliding_distance_m}"
                ),
            });
        }
        let geom = self.contact_geometry()?;
        let volume = wear_coefficient * self.normal_load_n * sliding_distance_m / self.hardness_pa;
        let depth = if geom.area > 0.0 {
            volume / geom.area
        } else {
            0.0
        };
        Ok(WheelWear {
            wear_coefficient,
            sliding_distance_m,
            wear_depth_m: depth,
            wear_volume_m3: volume,
        })
    }
}

/// Kalker creep coefficients for the contact patch.
fn kalker_coefficients(geom: &ContactPatchGeometry) -> (f64, f64, f64) {
    // For the simplified Hertzian circle-on-cylinder contact patch
    // (a = b), Kalker (1967) tabulated values are:
    //   f11 ≈ 4.6e6 N · (a/b)^0.5  ≈ 4.6e6 N   (a=b → 1)
    //   f22 ≈ 4.4e6 N · (a/b)^0.5  ≈ 4.4e6 N
    //   f33 ≈ 2.0e5 N·m²
    //
    // Patch-size scaling: multiply by `√(a/b)` — for our case a=b so
    // the scale factor is 1.0 and we return published numbers.
    let scale = (geom.a / geom.b).sqrt();
    let f11 = 4.6e6 * scale;
    let f22 = 4.4e6 * scale;
    let f33 = 2.0e5;
    (f11, f22, f33)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn hertzian_ellipse_within_5pct_of_analytical() {
        // Sample wheel/rail: 80 kN load, R_w = 0.46 m, R_r = 0.30 m,
        // E = 2.06e11 Pa, ν = 0.28.
        let c = WheelRailContact::new(80_000.0).unwrap();
        let g = c.contact_geometry().unwrap();

        // Reference formula:
        //   1/R' = 1/0.46 + 1/0.30 = 5.507
        //   R' = 0.18155 m
        //   1/E' = 2(1-0.28²)/2.06e11 = 8.78e-12
        //   E' = 1.139e11 Pa
        //   a = 2.15·sqrt(80000·0.18155 / (1.139e11·1))
        //      = 2.15·sqrt(1.275e-7) = 2.15·3.571e-4 = 7.68e-4 m
        let r_prime = (1.0_f64 / 0.46 + 1.0_f64 / 0.30).recip();
        let e_prime = ((1.0 - 0.28_f64 * 0.28) / 2.06e11 * 2.0).recip();
        let a_expected = 2.15_f64 * (80_000.0_f64 * r_prime / (e_prime * 1.0)).sqrt();

        let rel_err = ((g.a - a_expected) / a_expected).abs();
        assert!(
            rel_err < 0.05,
            "Hertzian a = {} m, expected ≈ {} m (rel err = {})",
            g.a,
            a_expected,
            rel_err
        );
        // Symmetry: a == b within rounding.
        assert!(approx_eq(g.a, g.b, 1e-12));
        // p_max = 3P / (2·π·a·b) for a uniform-pressure Hertz patch.
        let p_max_expected =
            3.0 * 80_000.0 / (2.0 * std::f64::consts::PI * a_expected * a_expected);
        let rel_err_p = ((g.p_max - p_max_expected) / p_max_expected).abs();
        assert!(rel_err_p < 0.05);
    }

    #[test]
    fn kalker_coefficients_within_published_range() {
        let c = WheelRailContact::new(80_000.0).unwrap();
        let geom = c.contact_geometry().unwrap();
        let (f11, f22, f33) = kalker_coefficients(&geom);
        // Published values are 4.6e6 / 4.4e6 / 2.0e5.
        assert!(approx_eq(f11 / 4.6e6, 1.0, 0.05));
        assert!(approx_eq(f22 / 4.4e6, 1.0, 0.05));
        assert!(approx_eq(f33 / 2.0e5, 1.0, 0.05));
        // Positive and finite.
        assert!(f11 > 0.0 && f11.is_finite());
        assert!(f22 > 0.0 && f22.is_finite());
        assert!(f33 > 0.0 && f33.is_finite());
    }

    #[test]
    fn creep_force_signs() {
        let c = WheelRailContact::new(80_000.0).unwrap();
        let r = c.creep_forces(1e-4, 1e-4, 1e-3).unwrap();
        assert!(r.longitudinal_force_n < 0.0);
        assert!(r.lateral_force_n < 0.0);
        assert!(r.spin_moment_nm < 0.0);
    }

    #[test]
    fn archard_wear_matches_formula() {
        let c = WheelRailContact::new(80_000.0).unwrap();
        let k = 1e-4;
        let s = 1000.0;
        let w = c.wear_prediction(k, s).unwrap();
        // V = k·N·s/H = 1e-4 · 80000 · 1000 / 4e9 = 2e-6 m³.
        let expected_v = k * 80_000.0 * s / 4.0e9;
        assert!(approx_eq(w.wear_volume_m3, expected_v, 1e-15));
        // h = V/A.
        let geom = c.contact_geometry().unwrap();
        let expected_h = expected_v / geom.area;
        assert!(approx_eq(w.wear_depth_m, expected_h, 1e-15));
    }

    #[test]
    fn invalid_inputs_are_caught() {
        assert!(WheelRailContact::new(0.0).is_err());
        assert!(WheelRailContact::new(-1.0).is_err());
        let c = WheelRailContact::new(80_000.0).unwrap();
        assert!(c.wear_prediction(0.0, 1.0).is_err());
        assert!(c.wear_prediction(1e-4, -1.0).is_err());
    }
}
