// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Maritime engineering analyses: hydrodynamics, stability, structural
//! (hull girder), propulsion matching, and offshore systems.

#![allow(missing_docs)]

pub mod hydro;
pub mod offshore;
pub mod propulsion;
pub mod stability;
pub mod structural;

pub use hydro::{
    HydrodynamicResult, MaritimeHydrodynamics, MorisonLoad, ResistanceResult, SeaState,
    SeakeepingRao, WaveSpectrum,
};
pub use offshore::{MooringLine, MooringResult, OffshoreAnalyzer, RiserVivResult};
pub use propulsion::{PropulsionMatch, PropulsionMatching, PropulsionPoint};
pub use stability::{
    DamageStabilityResult, GzCurvePoint, IntactStabilityResult, ShipStability, TrimHeelResult,
};
pub use structural::{BendingMomentResult, HullGirderSection, HullGirderSolver, WeightCurve};

/// Crate-wide error type for the maritime crate.
#[derive(Debug, thiserror::Error)]
pub enum MaritimeError {
    /// A numeric input was non-finite (NaN or ±∞).
    #[error("non-finite value in {context}")]
    NonFinite {
        /// Description of where the offending value came from.
        context: &'static str,
    },
    /// A required input was zero or negative where a strictly positive
    /// value is required.
    #[error("invalid input: {message}")]
    Invalid {
        /// Description of the validation failure.
        message: String,
    },
    /// An iterative solver failed to converge.
    #[error("solver did not converge: {message}")]
    NotConverged {
        /// Description of what failed to converge.
        message: String,
    },
}

/// Convenience `Result` alias for the maritime crate.
pub type MaritimeResult<T> = Result<T, MaritimeError>;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::hydro::{HoltropInput, MaritimeHydrodynamics, WaveSpectrum};
    use crate::offshore::{MooringLine, OffshoreAnalyzer};
    use crate::propulsion::PropulsionMatching;
    use crate::stability::{LoadingCondition, ShipStability};
    use crate::structural::{HullGirderSolver, WeightCurve};
    use std::f64::consts::PI;

    fn approx_eq(a: f64, b: f64, tol: f64) -> bool {
        (a - b).abs() < tol
    }

    #[test]
    fn jonswap_peak_at_peak_frequency() {
        let sea = SeaState {
            hs: 4.0,
            tp: 8.0,
            gamma: 3.3,
        };
        let wp = sea.omega_p();
        let s_peak = WaveSpectrum::Jonswap
            .evaluate(&sea, wp)
            .expect("evaluate Jonswap at peak");
        let s_off = WaveSpectrum::Jonswap
            .evaluate(&sea, wp * 1.5)
            .expect("evaluate Jonswap off-peak");
        assert!(
            s_peak > s_off,
            "S(wp)={s_peak} must exceed S(1.5*wp)={s_off}"
        );
    }

    #[test]
    fn pm_and_bretschneider_positive() {
        let sea = SeaState {
            hs: 3.0,
            tp: 7.0,
            gamma: 3.3,
        };
        for w in [0.4, 0.6, 0.8, 1.0] {
            let s_pm = WaveSpectrum::PiersonMoskowitz
                .evaluate(&sea, w * sea.omega_p())
                .unwrap();
            let s_br = WaveSpectrum::Bretschneider
                .evaluate(&sea, w * sea.omega_p())
                .unwrap();
            assert!(s_pm > 0.0);
            assert!(s_br > 0.0);
        }
    }

    #[test]
    fn holtrop_mennen_resistance_positive() {
        let ship = HoltropInput {
            lpp: 150.0,
            breadth: 22.0,
            draft: 9.0,
            volume: 18000.0,
            wetted_surface: 4500.0,
            c_p: 0.7,
            c_b: 0.65,
            c_m: 0.95,
            i_e: 0.3,
            s_app: 60.0,
            c_stern: 0.98,
            k: 1.3,
            eta: 0.7,
            rho: 1025.0,
        };
        let analyzer = MaritimeHydrodynamics::new();
        let r = analyzer
            .calm_water_resistance(&ship, 7.0)
            .expect("resistance");
        assert!(r.total_n > 0.0, "total resistance must be > 0");
        assert!(r.frictional_n > 0.0);
    }

    #[test]
    fn intact_stability_imo_weather_criterion() {
        let loading = LoadingCondition {
            displacement: 30_000.0,
            kg: 8.0,
            gm: 0.6,
        };
        let heels: Vec<f64> = (0..=60).map(|i| (i as f64) * PI / 60.0).collect();
        // Sample KN cross-curve: simple sin-weighted curve that exceeds
        // KG*sin(phi) for moderate angles.
        let kn: Vec<f64> = heels
            .iter()
            .map(|phi| 0.7 * phi.sin() + 0.05 * phi)
            .collect();
        let analyzer = ShipStability::new();
        let res = analyzer
            .intact_gz(&loading, &heels, &kn)
            .expect("intact gz");
        assert!(res.imo_weather_ok, "GM=0.6 must satisfy IMO weather");
        assert!(res.max_gz_m > 0.0);
        assert!(res.range_positive_rad > 0.0);
    }

    #[test]
    fn damage_stability_reduces_gm() {
        let loading = LoadingCondition {
            displacement: 20_000.0,
            kg: 7.0,
            gm: 1.0,
        };
        let analyzer = ShipStability::new();
        let res = analyzer.damage_gm(&loading, 0.6, 0.9).expect("damage");
        assert!(approx_eq(res.gm_loss, 0.6 * 0.9, 1e-9));
        assert!(approx_eq(res.residual_gm, 1.0 - 0.6 * 0.9, 1e-9));
    }

    #[test]
    fn trim_and_heel_basic() {
        let loading = LoadingCondition {
            displacement: 10_000.0,
            kg: 6.0,
            gm: 0.8,
        };
        let analyzer = ShipStability::new();
        // BM must exceed KG for a positive metacentric margin.
        let res = analyzer
            .trim_and_heel(&loading, 100.0, 8.0, 0.5, 200.0, 100.0)
            .expect("trim");
        // MCT should be > 0 for a positive (BM - KG).
        assert!(res.mct_ton_m_per_cm > 0.0);
        // Trim should be by stern for positive moment.
        assert!(res.trim_m > 0.0);
        // Heel should be small (M_z / (W * GM) in rad).
        assert!(res.heel_rad > 0.0);
    }

    #[test]
    fn structural_beam_mesh_and_solve() {
        let mesh = HullGirderSolver::new()
            .generate_beam_mesh(150.0, 10)
            .expect("mesh");
        assert_eq!(mesh.nodes.len(), 11);
        assert_eq!(mesh.elements.len(), 10);

        let stations: Vec<f64> = (0..=10).map(|i| i as f64 * 15.0).collect();
        // Uniform weight, uniform buoyancy (in equilibrium).
        let weight = vec![20.0; stations.len()];
        let buoyancy = vec![20.0; stations.len()];
        let curve = WeightCurve {
            stations_m: stations,
            weight_t_per_m: weight,
            buoyancy_t_per_m: buoyancy,
        };
        let res = HullGirderSolver::new()
            .solve(&curve, 150.0, 51, 0.0)
            .expect("solve");
        // No wave, no net load -> zero shear and moment everywhere.
        for v in &res.shear_t {
            assert!(v.abs() < 1e-9, "shear must be ~0 in equilibrium, got {v}");
        }
        for m in &res.bending_moment_t_m {
            assert!(m.abs() < 1e-9, "moment must be ~0 in equilibrium, got {m}");
        }

        // Add a wave-induced shear and verify non-zero moment.
        let res2 = HullGirderSolver::new()
            .solve(&curve, 150.0, 51, 50.0)
            .expect("solve with wave");
        let max_abs = res2
            .bending_moment_t_m
            .iter()
            .map(|m| m.abs())
            .fold(0.0_f64, f64::max);
        assert!(
            max_abs > 0.0,
            "wave-induced bending moment must be non-zero"
        );
    }

    #[test]
    fn propulsion_match_curves_positive() {
        let pm = PropulsionMatching::default();
        let speeds: Vec<f64> = (1..=10).map(|i| i as f64 * 1.0).collect();
        let r_fn = |v: f64| 1000.0 * v * v; // R = k * V^2
        let m = pm.match_curve(&speeds, r_fn).expect("match");
        assert_eq!(m.points.len(), speeds.len());
        for p in &m.points {
            assert!(p.effective_power_w > 0.0);
            // Brake power absorbs the gearbox and shaft losses so it
            // must be greater than the shaft power.
            assert!(p.brake_power_w > p.shaft_power_w);
            assert!(p.shaft_power_w > 0.0);
            assert!(p.delivered_power_w > 0.0);
        }
        assert!(m.rated_shaft_power_w > 0.0);
    }

    #[test]
    fn mooring_catenary_lay_on_seabed() {
        let analyzer = OffshoreAnalyzer::new();
        let line = MooringLine {
            length: 500.0,
            weight_per_length: 80.0,
            horizontal_pretension: 200_000.0,
            depth: 200.0,
        };
        let r = analyzer.mooring_tension(&line).expect("mooring");
        assert!(r.horizontal_tension_n > 0.0);
        assert!(r.vertical_tension_n > 0.0);
        assert!(r.suspended_length_m + r.seabed_length_m <= line.length + 1e-6);
    }

    #[test]
    fn riser_viv_lock_in_band() {
        let analyzer = OffshoreAnalyzer::new();
        // Choose current so that Vr = 6.0 (inside 4.5-8.0).
        let d = 0.5;
        let f_n = 2.0;
        let v = 6.0 * f_n * d;
        let r = analyzer.riser_viv_lock_in(d, v, f_n, 0.01).expect("viv");
        assert!(
            r.lock_in,
            "Vr={} should be in lock-in band",
            r.reduced_velocity
        );
    }
}
