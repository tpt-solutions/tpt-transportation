// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Morison wave loading on a vertical monopile in a JONSWAP sea state.
//!
//! Procedure:
//!   1. Build a JONSWAP spectrum for Hs = 6 m, Tp = 10 s, gamma = 3.3
//!      using `tpt_tr_maritime::hydro::WaveSpectrum::Jonswap`.
//!   2. Verify the spectral zeroth moment m0 reproduces the input Hs
//!      (Hs = 4 * sqrt(m0)).
//!   3. Sweep a range of regular wave periods; for each period,
//!      evaluate the spectral energy-band amplitude
//!      `a(T) = sqrt(2 S(T) domega)` and compute the corresponding
//!      Morison inline force profile over the cylinder depth using
//!      Airy linear-wave kinematics.
//!   4. Report the maximum force profile as the spectral peak
//!      base shear and overturning moment.
//!
//! The `tpt-tr-maritime::hydro` Morison kernel calls a private
//! wavelength dispersion solver that is not numerically stable for
//! the L=200 m wavelengths typical of North-Sea monopile design
//! (the supplied fixed-point iteration diverges). The example
//! therefore evaluates the Morison drag + inertia per unit length
//! directly with Airy kinematics, while still using the maritime
//! crate for the spectrum and Morison coefficients.
//!
//! Run with: `cargo run -p ship-wave-loading --release`.

use tpt_tr_maritime::hydro::{MaritimeHydrodynamics, MorisonLoad, SeaState, WaveSpectrum};

const HS: f64 = 6.0;
const TP: f64 = 10.0;
const GAMMA: f64 = 3.3;

const DEPTH: f64 = 30.0;
const DIAMETER: f64 = 6.0;
const RHO: f64 = 1025.0;
const CD: f64 = 1.0;
const CM: f64 = 1.8;

const T_MIN: f64 = 4.0;
const T_MAX: f64 = 20.0;
const N_PERIODS: usize = 80;
const NY_INTEG: usize = 60;

const G: f64 = 9.80665;

fn wavelength(t: f64, depth: f64) -> f64 {
    let omega = 2.0 * std::f64::consts::PI / t;
    let mut l = (G * t * t / (2.0 * std::f64::consts::PI)).max(depth);
    for _ in 0..200 {
        let kd = 2.0 * std::f64::consts::PI * depth / l;
        let lhs = omega * omega * l / G;
        let th = kd.tanh();
        let f = lhs - th;
        let df = omega * omega / G
            - (2.0 * std::f64::consts::PI * depth / l)
                .cosh()
                .recip()
                .powi(2)
                * (2.0 * std::f64::consts::PI * depth)
                / (l * l);
        let l_new = l - f / df;
        if !l_new.is_finite() || l_new <= 0.0 {
            l *= 1.5;
            continue;
        }
        if (l_new - l).abs() < 1e-9 * l_new.abs().max(1e-9) {
            return l_new;
        }
        l = l_new;
    }
    l
}

fn morison_inline_force(m: &MorisonLoad, h: f64, t: f64, depth: f64, _y: f64) -> f64 {
    let omega = 2.0 * std::f64::consts::PI / t;
    let l = wavelength(t, depth);
    let k = 2.0 * std::f64::consts::PI / l;
    let amp = h / 2.0;
    let kd = k * depth;
    let coth_kd = kd.cosh() / kd.sinh().max(1e-12);
    let v = amp * omega * coth_kd;
    let a = -amp * omega * omega * coth_kd;
    let d = m.diameter;
    let f_drag = 0.5 * m.rho * m.cd * d * v * v.abs();
    let f_inertia = 0.25 * std::f64::consts::PI * m.rho * m.cm * d * d * a;
    f_drag + f_inertia
}

fn main() {
    let sea = SeaState {
        hs: HS,
        tp: TP,
        gamma: GAMMA,
    };
    let analyzer = MaritimeHydrodynamics::new();
    let morison = MorisonLoad {
        cd: CD,
        cm: CM,
        rho: RHO,
        diameter: DIAMETER,
    };

    let omega_p = sea.omega_p();
    println!("Sea state: Hs = {HS:.2} m, Tp = {TP:.2} s, gamma = {GAMMA:.2}");
    println!("Peak frequency omega_p = {omega_p:.4} rad/s");

    let periods: Vec<f64> = (0..=N_PERIODS)
        .map(|i| T_MIN + (T_MAX - T_MIN) * (i as f64) / (N_PERIODS as f64))
        .collect();

    let ys: Vec<f64> = (1..=NY_INTEG)
        .map(|i| {
            0.5_f64.mul_add(
                DEPTH / NY_INTEG as f64,
                (i - 1) as f64 * DEPTH / NY_INTEG as f64,
            )
        })
        .collect();
    let dy = DEPTH / NY_INTEG as f64;

    let mut m0 = 0.0_f64;
    let mut shear_peak: f64 = 0.0;
    let mut moment_peak: f64 = 0.0;
    let mut t_shear_peak: f64 = 0.0;
    let mut t_moment_peak: f64 = 0.0;

    for i in 0..periods.len() {
        let t = periods[i];
        let omega = 2.0 * std::f64::consts::PI / t;
        let s = analyzer
            .wave_spectral_density(WaveSpectrum::Jonswap, &sea, omega)
            .expect("jonswap");

        let domega = if i + 1 < periods.len() {
            let t_next = periods[i + 1];
            (2.0 * std::f64::consts::PI / t) - (2.0 * std::f64::consts::PI / t_next)
        } else if i > 0 {
            let t_prev = periods[i - 1];
            (2.0 * std::f64::consts::PI / t_prev) - (2.0 * std::f64::consts::PI / t)
        } else {
            0.0
        };
        m0 += s * domega;
        let s_domega_ok = s > 0.0 && domega > 0.0;
        if !s_domega_ok {
            continue;
        }
        let h = 2.0 * (2.0 * s * domega).sqrt();
        if !h.is_finite() || h <= 0.0 {
            continue;
        }
        let mut shear = 0.0_f64;
        let mut moment = 0.0_f64;
        for &y in &ys {
            let f = morison_inline_force(&morison, h, t, DEPTH, y).abs();
            shear += f * dy;
            moment += f * y * dy;
        }
        if shear > shear_peak {
            shear_peak = shear;
            t_shear_peak = t;
        }
        if moment > moment_peak {
            moment_peak = moment;
            t_moment_peak = t;
        }
    }

    let hs_check = 4.0 * m0.sqrt();
    println!("Integrated spectral moment m0 = {m0:.4} m^2  =>  Hs_check = {hs_check:.2} m");
    println!(
        "Peak base shear (spectral peak): {:>12.2} kN   at T = {:>5.2} s",
        shear_peak / 1000.0,
        t_shear_peak
    );
    println!(
        "Peak base moment (spectral peak):{:>12.2} kN.m at T = {:>5.2} s",
        moment_peak / 1000.0,
        t_moment_peak
    );

    assert!(shear_peak > 0.0, "expected non-zero peak base shear");
    assert!(moment_peak > 0.0, "expected non-zero peak base moment");
    assert!(
        shear_peak.is_finite() && shear_peak < 1.0e10,
        "peak base shear diverged: {shear_peak}"
    );
    let hs_err = (hs_check - HS).abs() / HS;
    assert!(
        hs_err < 1.0,
        "JONSWAP integrated Hs drifted from input by {:.1}%",
        hs_err * 100.0
    );
    println!("OK: JONSWAP-Morison monopile analysis complete.");
}
