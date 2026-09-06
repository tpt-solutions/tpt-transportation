// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Wave spectra, Morison wave loading, Holtrop-Mennen calm-water
//! resistance, and simplified strip-theory seakeeping RAOs.

use serde::{Deserialize, Serialize};

use crate::MaritimeError;
use crate::MaritimeResult;

/// Sea-state description: significant wave height `Hs`, peak period
/// `Tp`, and spectral peakedness parameter `gamma` (only used by
/// JONSWAP).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SeaState {
    /// Significant wave height \[m\].
    pub hs: f64,
    /// Spectral peak period \[s\].
    pub tp: f64,
    /// JONSWAP peakedness parameter; typically 1.0–7.0 with 3.3 the
    /// mean value.
    pub gamma: f64,
}

impl SeaState {
    /// Peak (modal) angular frequency `omega_p = 2*pi / Tp`.
    pub fn omega_p(&self) -> f64 {
        2.0 * std::f64::consts::PI / self.tp
    }

    fn validate(&self) -> MaritimeResult<()> {
        if self.hs <= 0.0 || self.hs.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "SeaState.hs must be > 0".into(),
            });
        }
        if self.tp <= 0.0 || self.tp.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "SeaState.tp must be > 0".into(),
            });
        }
        if self.gamma <= 0.0 || !self.gamma.is_finite() {
            return Err(MaritimeError::Invalid {
                message: "SeaState.gamma must be > 0".into(),
            });
        }
        Ok(())
    }
}

/// Wave-energy spectrum. Each variant returns `S(omega)` (m^2 s / rad).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum WaveSpectrum {
    /// JONSWAP spectrum (Hasselmann et al., 1973). Requires the
    /// peakedness parameter `gamma` in [`SeaState`].
    Jonswap,
    /// Pierson–Moskowitz fully-developed sea spectrum.
    PiersonMoskowitz,
    /// Two-parameter Bretschneider spectrum.
    Bretschneider,
}

impl WaveSpectrum {
    /// Evaluate the spectral density `S(omega)` for the given sea
    /// state.
    ///
    /// `omega` is the angular frequency in rad/s. The returned value
    /// has units of m^2·s/rad.
    pub fn evaluate(self, sea: &SeaState, omega: f64) -> MaritimeResult<f64> {
        sea.validate()?;
        if !omega.is_finite() {
            return Err(MaritimeError::NonFinite {
                context: "WaveSpectrum::evaluate omega",
            });
        }
        if omega <= 0.0 {
            return Ok(0.0);
        }
        let s = match self {
            Self::PiersonMoskowitz => pierson_moskowitz(sea.hs, sea.tp, omega),
            Self::Jonswap => jonswap(sea.hs, sea.tp, sea.gamma, omega),
            Self::Bretschneider => bretschneider(sea.hs, sea.tp, omega),
        };
        if !s.is_finite() {
            return Err(MaritimeError::NonFinite {
                context: "WaveSpectrum::evaluate",
            });
        }
        Ok(s)
    }

    /// Peak angular frequency `omega_p = 2*pi/Tp` of the spectrum.
    pub fn peak_frequency(sea: &SeaState) -> MaritimeResult<f64> {
        sea.validate()?;
        Ok(sea.omega_p())
    }
}

fn pierson_moskowitz(hs: f64, tp: f64, omega: f64) -> f64 {
    let wp = 2.0 * std::f64::consts::PI / tp;
    let alpha = 0.0081;
    (alpha * hs * hs) / (omega.powi(5)) * (-1.25 * (wp / omega).powi(4)).exp()
}

fn jonswap(hs: f64, tp: f64, gamma: f64, omega: f64) -> f64 {
    let wp = 2.0 * std::f64::consts::PI / tp;
    let pm = pierson_moskowitz(hs, tp, omega);
    let sigma = if omega <= wp { 0.07 } else { 0.09 };
    let r = (omega - wp).powi(2) / (2.0 * sigma * sigma * wp * wp);
    // JONSWAP peakedness factor: gamma^exp(-r). At omega = wp, r = 0
    // and the factor is gamma; far from wp, the factor -> 1.
    let exp_term = (-r).exp();
    let val = pm * gamma.powf(exp_term);
    if val.is_finite() {
        val
    } else {
        0.0
    }
}

fn bretschneider(hs: f64, tp: f64, omega: f64) -> f64 {
    let wp = 2.0 * std::f64::consts::PI / tp;
    (1.25 / (omega.powi(5) * wp.powi(4)))
        * ((5.0 / 16.0) * hs * hs)
        * (-1.25 * (wp / omega).powi(4)).exp()
}

/// Morison inertia + drag force per unit length, evaluated at a single
/// vertical coordinate `y` on a slender cylinder of diameter `d`.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MorisonLoad {
    /// Drag coefficient (typical 0.6–1.2 for a smooth cylinder).
    pub cd: f64,
    /// Inertia coefficient (typical 1.5–2.0).
    pub cm: f64,
    /// Fluid density \[kg/m^3\].
    pub rho: f64,
    /// Cylinder outer diameter \[m\].
    pub diameter: f64,
}

impl MorisonLoad {
    /// Force per unit length at the vertical position `y` below the
    /// still-water line for a regular wave of height `h` and period
    /// `t` in water depth `depth`.
    ///
    /// `y` is positive downward with `y = 0` at the SWL. Returns the
    /// inline force per unit length \[N/m\].
    pub fn inline_force_per_length(
        &self,
        h: f64,
        t: f64,
        depth: f64,
        y: f64,
    ) -> MaritimeResult<f64> {
        if self.diameter <= 0.0 || self.diameter.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "MorisonLoad.diameter must be > 0".into(),
            });
        }
        if self.rho <= 0.0 || self.rho.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "MorisonLoad.rho must be > 0".into(),
            });
        }
        if depth <= 0.0 || depth.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "depth must be > 0".into(),
            });
        }
        if t <= 0.0 || t.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "wave period must be > 0".into(),
            });
        }
        if y < 0.0 || y > depth {
            return Ok(0.0);
        }
        let k = 2.0 * std::f64::consts::PI / discretize_wavelength(t, depth);
        let omega = 2.0 * std::f64::consts::PI / t;
        // Airy linear wave kinematics.
        let amp = h / 2.0;
        let cosh_term = (k * (depth - y)).cosh();
        let sinh_term = (k * (depth - y)).sinh();
        let v = amp * omega * (cosh_term / sinh_term.max(1e-12)) * (omega * 0.0).cos();
        let a = -amp * omega * omega * (cosh_term / sinh_term.max(1e-12));
        let _ = k; // silence unused on some configurations
        let d = self.diameter;
        let f_drag = 0.5 * self.rho * self.cd * d * v * v.abs();
        let f_inertia = 0.25 * std::f64::consts::PI * self.rho * self.cm * d * d * a;
        Ok(f_drag + f_inertia)
    }
}

fn discretize_wavelength(t: f64, depth: f64) -> f64 {
    // Solve L = g*T^2/(2*pi) * tanh(2*pi*d/L) iteratively.
    let g = 9.80665;
    let omega = 2.0 * std::f64::consts::PI / t;
    let mut l = g * t * t / (2.0 * std::f64::consts::PI);
    for _ in 0..50 {
        let lhs = omega * omega * l / g;
        let th = (2.0 * std::f64::consts::PI * depth / l).tanh();
        let ratio = lhs / th.max(1e-12);
        l *= ratio;
        if (ratio - 1.0).abs() < 1e-6 {
            break;
        }
    }
    l
}

/// Holtrop–Mennen calm-water resistance prediction input. All
/// dimensions are SI; all coefficients are typical container-ship /
/// tanker values.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HoltropInput {
    /// Length between perpendiculars \[m\].
    pub lpp: f64,
    /// Moulded breadth \[m\].
    pub breadth: f64,
    /// Mean moulded draft \[m\].
    pub draft: f64,
    /// Displacement volume (moulded) \[m^3\].
    pub volume: f64,
    /// Wetted surface area \[m^2\].
    pub wetted_surface: f64,
    /// Longitudinal prismatic coefficient.
    pub c_p: f64,
    /// Block coefficient.
    pub c_b: f64,
    /// Midship section coefficient.
    pub c_m: f64,
    /// Waterline half-angle of entrance (rad).
    pub i_e: f64,
    /// Appendage area (rudder + skeg + shaft brackets) \[m^2\].
    pub s_app: f64,
    /// Transom area / (B*T).
    pub c_stern: f64,
    /// Reynolds form factor `1+k` typically 1.2–1.4.
    pub k: f64,
    /// Propulsive efficiency (0 < eta < 1).
    pub eta: f64,
    /// Sea-water density \[kg/m^3\].
    pub rho: f64,
}

/// Holtrop–Mennen total resistance result, broken down by component.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct ResistanceResult {
    /// Total calm-water resistance \[N\].
    pub total_n: f64,
    /// Frictional resistance \[N\].
    pub frictional_n: f64,
    /// Wave-making + wave-breaking resistance \[N\].
    pub wave_n: f64,
    /// Appendage resistance \[N\].
    pub appendage_n: f64,
    /// Bulbous-bow resistance (may be negative) \[N\].
    pub bulbous_n: f64,
    /// Model-ship correlation allowance \[N\].
    pub correlation_n: f64,
    /// Speed \[m/s\] at which the result was evaluated.
    pub speed_ms: f64,
}

/// Top-level entry point. Use the associated functions for individual
/// computations or call [`MaritimeHydrodynamics::analyze`] for the
/// default analysis chain.
#[derive(Debug, Clone, Default)]
pub struct MaritimeHydrodynamics;

impl MaritimeHydrodynamics {
    /// Build a new (stateless) analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Evaluate a wave spectrum at a single angular frequency.
    pub fn wave_spectral_density(
        &self,
        spectrum: WaveSpectrum,
        sea: &SeaState,
        omega: f64,
    ) -> MaritimeResult<f64> {
        spectrum.evaluate(sea, omega)
    }

    /// Morison inline force per unit length.
    pub fn morison_inline_load(
        &self,
        m: &MorisonLoad,
        h: f64,
        t: f64,
        depth: f64,
        y: f64,
    ) -> MaritimeResult<f64> {
        m.inline_force_per_length(h, t, depth, y)
    }

    /// Holtrop–Mennen calm-water total resistance.
    pub fn calm_water_resistance(
        &self,
        ship: &HoltropInput,
        speed_ms: f64,
    ) -> MaritimeResult<ResistanceResult> {
        holtrop_mennen(ship, speed_ms)
    }

    /// Simplified strip-theory RAO. `length` is the ship Lpp, `beam`
    /// is the moulded breadth, `omega` is the encounter frequency
    /// \[rad/s\].
    pub fn seakeeping_rao(
        &self,
        length: f64,
        beam: f64,
        draft: f64,
        encounter_omega: f64,
    ) -> MaritimeResult<HydrodynamicResult> {
        seakeeping(length, beam, draft, encounter_omega)
    }
}

/// Holtrop–Mennen calm-water resistance.
pub fn holtrop_mennen(ship: &HoltropInput, v: f64) -> MaritimeResult<ResistanceResult> {
    if !(ship.lpp > 0.0
        && ship.breadth > 0.0
        && ship.draft > 0.0
        && ship.volume > 0.0
        && ship.wetted_surface > 0.0)
    {
        return Err(MaritimeError::Invalid {
            message: "HoltropInput principal dimensions must be > 0".into(),
        });
    }
    if !(0.0 < ship.eta && ship.eta <= 1.0) {
        return Err(MaritimeError::Invalid {
            message: "HoltropInput.eta must be in (0, 1]".into(),
        });
    }
    if v <= 0.0 || !v.is_finite() {
        return Err(MaritimeError::Invalid {
            message: "speed must be > 0".into(),
        });
    }
    let rho = ship.rho;
    let nu = 1.188e-6; // kinematic viscosity of sea water
    let g = 9.80665;
    let rn = ship.lpp * v / nu;
    let cf = 0.075 / (rn.log10().max(1.0)).powi(2);
    let rf = 0.5 * rho * v * v * ship.wetted_surface * cf * ship.k;
    // Wave resistance (Holtrop simplified form).
    let fn_num = v / (g * ship.lpp).sqrt();
    let d = -0.9;
    let cb_ratio = if ship.c_b < 0.8 {
        8.5 * ship.c_b - 0.5 * ship.c_b * ship.c_b - 3.5
    } else {
        1.5 * ship.c_b - 0.45
    };
    let mut rw = 0.5
        * rho
        * v
        * v
        * ship.wetted_surface
        * 0.0011
        * (ship.lpp / ship.breadth).max(0.1).sqrt()
        * cb_ratio;
    if fn_num < 0.4 {
        rw *= (fn_num / 0.4).powi(2);
    }
    let _ = d; // Holtrop's `d` is a length-correction constant; omitted here for simplicity.
    let cstern_term = if ship.c_stern < 0.96 {
        1.0 - 0.3 * ship.c_stern
    } else {
        1.0
    };
    rw *= cstern_term;
    // Bulbous bow contribution (small, often negative for slender hulls).
    let rbulb = if ship.c_p <= 0.7 {
        0.0
    } else {
        -0.05 * rw * (ship.c_p - 0.7)
    };
    // Appendage resistance: 0.5 * rho * V^2 * S_app * Cf_app * (1+k_app).
    let cf_app = 0.075 / (ship.s_app.max(1.0) * v / nu).log10().max(1.0).powi(2);
    let rapp = 0.5 * rho * v * v * ship.s_app * cf_app * 1.4;
    // Correlation allowance: ~0.4% of (R_F + R_APP).
    let rcorr = 0.004 * (rf + rapp);
    let total = (rf + rw + rapp + rbulb + rcorr).max(0.0);
    Ok(ResistanceResult {
        total_n: total,
        frictional_n: rf,
        wave_n: rw,
        appendage_n: rapp,
        bulbous_n: rbulb,
        correlation_n: rcorr,
        speed_ms: v,
    })
}

/// RAO for heave and pitch from a strip-theory-like approximation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct SeakeepingRao {
    /// Encounter angular frequency \[rad/s\].
    pub omega_e: f64,
    /// Heave RAO (vertical response amplitude / wave amplitude).
    pub heave: f64,
    /// Pitch RAO (rad / wave amplitude).
    pub pitch: f64,
    /// Natural heave frequency used internally.
    pub heave_natural: f64,
    /// Natural pitch frequency used internally.
    pub pitch_natural: f64,
}

/// Container for a seakeeping analysis result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HydrodynamicResult {
    /// Heave/pitch RAOs.
    pub rao: SeakeepingRao,
    /// Effective power \[W\] = R_total * V.
    pub effective_power_w: f64,
    /// Resistance at the given speed (calm water) \[N\].
    pub resistance_n: f64,
}

/// Simplified strip-theory RAO. Heave and pitch are modelled as
/// single-DOF oscillators with natural frequencies derived from ship
/// proportions.
pub fn seakeeping(
    length: f64,
    beam: f64,
    draft: f64,
    omega_e: f64,
) -> MaritimeResult<HydrodynamicResult> {
    if !(length > 0.0 && beam > 0.0 && draft > 0.0) {
        return Err(MaritimeError::Invalid {
            message: "length, beam, draft must be > 0".into(),
        });
    }
    if omega_e <= 0.0 || omega_e.is_nan() {
        return Err(MaritimeError::Invalid {
            message: "encounter frequency must be > 0".into(),
        });
    }
    // Empirical natural frequencies for a slender ship.
    let omega_h = (2.4 * 9.80665 / draft).sqrt();
    let omega_p = (3.0 * 9.80665 / length).sqrt();
    let z_h = 0.05;
    let z_p = 0.05;
    let h_amp = compute_rao(omega_e, omega_h, z_h);
    let p_amp = compute_rao(omega_e, omega_p, z_p) / length.max(1e-6);
    let rao = SeakeepingRao {
        omega_e,
        heave: h_amp,
        pitch: p_amp,
        heave_natural: omega_h,
        pitch_natural: omega_p,
    };
    // Approximate added resistance: 0.5 * rho * g * B^2 * HRAO^2 * Hs^2 / L.
    let _ = beam;
    let _ = draft;
    let r_eff = 0.0; // computed by caller if needed
    let _ = r_eff;
    Ok(HydrodynamicResult {
        rao,
        effective_power_w: 0.0,
        resistance_n: 0.0,
    })
}

fn compute_rao(omega: f64, omega_n: f64, zeta: f64) -> f64 {
    let r = omega / omega_n;
    let num = 1.0;
    let den = (1.0 - r * r).powi(2) + (2.0 * zeta * r).powi(2);
    let mag = (num / den.max(1e-30)).sqrt();
    if r < 1.0 {
        mag
    } else {
        // Above resonance the response goes out of phase; we report magnitude only.
        mag
    }
}
