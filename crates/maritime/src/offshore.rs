// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Offshore systems: simple catenary mooring-line tension and a
//! reduced-velocity VIV lock-in check for a marine riser.

use serde::{Deserialize, Serialize};

use crate::{MaritimeError, MaritimeResult};

/// A single mooring line.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MooringLine {
    /// Line length \[m\].
    pub length: f64,
    /// Line weight per unit length in water \[N/m\].
    pub weight_per_length: f64,
    /// Horizontal pretension at the fairlead \[N\].
    pub horizontal_pretension: f64,
    /// Water depth at the anchor \[m\].
    pub depth: f64,
}

impl MooringLine {
    fn validate(&self) -> MaritimeResult<()> {
        if self.length <= 0.0 || self.length.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "MooringLine.length must be > 0".into(),
            });
        }
        if self.weight_per_length <= 0.0 || self.weight_per_length.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "MooringLine.weight_per_length must be > 0".into(),
            });
        }
        if self.depth <= 0.0 || self.depth.is_nan() {
            return Err(MaritimeError::Invalid {
                message: "MooringLine.depth must be > 0".into(),
            });
        }
        if self.horizontal_pretension < 0.0 {
            return Err(MaritimeError::Invalid {
                message: "MooringLine.horizontal_pretension must be >= 0".into(),
            });
        }
        Ok(())
    }
}

/// Mooring line catenary result.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct MooringResult {
    /// Horizontal tension at the fairlead \[N\].
    pub horizontal_tension_n: f64,
    /// Vertical reaction at the fairlead \[N\].
    pub vertical_tension_n: f64,
    /// Resultant tension at the fairlead \[N\].
    pub resultant_tension_n: f64,
    /// Suspended line length on the seabed \[m\].
    pub suspended_length_m: f64,
    /// Line length lying on the seabed \[m\].
    pub seabed_length_m: f64,
}

/// Offshore-systems entry point.
#[derive(Debug, Clone, Default)]
pub struct OffshoreAnalyzer;

impl OffshoreAnalyzer {
    /// Build a new (stateless) analyzer.
    pub fn new() -> Self {
        Self
    }

    /// Catenary tension and lift-off analysis for a mooring line.
    pub fn mooring_tension(&self, line: &MooringLine) -> MaritimeResult<MooringResult> {
        catenary(line)
    }

    /// VIV lock-in check for a marine riser.
    pub fn riser_viv_lock_in(
        &self,
        diameter: f64,
        current_speed: f64,
        shedding_frequency_hz: f64,
        structural_damping: f64,
    ) -> MaritimeResult<RiserVivResult> {
        riser_viv(
            diameter,
            current_speed,
            shedding_frequency_hz,
            structural_damping,
        )
    }
}

/// Catenary tension and lift-off analysis.
///
/// The line is modelled as a classical catenary `y = (H/w) * (cosh(w*x/H) - 1)`.
/// Given the horizontal pretension, the vertical reaction at the
/// fairlead and the suspended length are derived; the remainder lies
/// on the seabed.
pub fn catenary(line: &MooringLine) -> MaritimeResult<MooringResult> {
    line.validate()?;
    let w = line.weight_per_length;
    let h = line.horizontal_pretension;
    let d = line.depth;
    let l = line.length;
    // Suspended length L_s = (H/w) * sinh(w * s / H), where s is the
    // horizontal scope. We approximate s as a function of L and d:
    //    d = (H/w) * (cosh(w*s/H) - 1)
    // Iteratively solve for s.
    let a = h / w;
    let arg = 1.0 + (w * d / h);
    if arg <= 1.0 {
        return Err(MaritimeError::Invalid {
            message: "mooring line too short for given depth and pretension".into(),
        });
    }
    let s = (a / d.max(1e-9)) * arg.acosh();
    let ls = a * (w * s / h).sinh();
    if ls > l {
        return Err(MaritimeError::Invalid {
            message: "computed suspended length exceeds line length".into(),
        });
    }
    let v = w * ls;
    let resultant = (h * h + v * v).sqrt();
    Ok(MooringResult {
        horizontal_tension_n: h,
        vertical_tension_n: v,
        resultant_tension_n: resultant,
        suspended_length_m: ls,
        seabed_length_m: l - ls,
    })
}

/// Result of a VIV lock-in check.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct RiserVivResult {
    /// Reduced velocity `Vr = V / (f_n * D)`.
    pub reduced_velocity: f64,
    /// True if the reduced velocity falls in the empirical lock-in
    /// range of 4.5–8.0 (Blevins, "Fluid-Structure Interaction").
    pub lock_in: bool,
    /// Critical (lock-in onset) current speed \[m/s\].
    pub critical_speed_ms: f64,
    /// Strouhal number used.
    pub strouhal: f64,
}

/// VIV lock-in check for a marine riser using the reduced-velocity
/// criterion.
pub fn riser_viv(
    diameter: f64,
    current_speed: f64,
    shedding_frequency_hz: f64,
    structural_damping: f64,
) -> MaritimeResult<RiserVivResult> {
    if diameter <= 0.0 || diameter.is_nan() {
        return Err(MaritimeError::Invalid {
            message: "diameter must be > 0".into(),
        });
    }
    if current_speed < 0.0 || !current_speed.is_finite() {
        return Err(MaritimeError::Invalid {
            message: "current_speed must be >= 0 and finite".into(),
        });
    }
    if shedding_frequency_hz <= 0.0 || shedding_frequency_hz.is_nan() {
        return Err(MaritimeError::Invalid {
            message: "shedding_frequency_hz must be > 0".into(),
        });
    }
    // Damping-aware lock-in: with zero structural damping this reduces to
    // the classic 4.5-8.0 reduced-velocity band (Blevins, "Fluid-Structure
    // Interaction"). Structural damping suppresses and shifts the
    // excitation, so we widen the band edges linearly with the (non-
    // dimensional) damping ratio and evaluate lock-in against the shifted
    // range.
    let damp = structural_damping.max(0.0);
    let lo = 4.5 + 4.5 * damp;
    let hi = 8.0 + 8.0 * damp;
    let strouhal = 0.2;
    let vr = current_speed / (shedding_frequency_hz * diameter);
    let lock_in = (lo..=hi).contains(&vr);
    Ok(RiserVivResult {
        reduced_velocity: vr,
        lock_in,
        critical_speed_ms: lo * shedding_frequency_hz * diameter,
        strouhal,
    })
}
