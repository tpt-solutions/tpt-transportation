// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Hull-girder bending analysis using a simple Euler–Bernoulli beam
//! model. The beam mesh is generated programmatically across the
//! length, then integrated against a user-supplied weight and
//! buoyancy curve plus a wave-induced shear distribution.

use serde::{Deserialize, Serialize};

use tpt_tr_structural::fem::{Element, ElementShape, Mesh, Node};

use crate::MaritimeError;
use crate::MaritimeResult;

/// Hull-girder section properties at a single station.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct HullGirderSection {
    /// Distance from the aft perpendicular \[m\].
    pub station_m: f64,
    /// Vertical moment of inertia of the hull girder about its
    /// neutral axis \[m^4\].
    pub i_v_m4: f64,
    /// Section modulus (deck) \[m^3\].
    pub z_deck_m3: f64,
    /// Section modulus (bottom) \[m^3\].
    pub z_bottom_m3: f64,
}

/// Weight (and buoyancy) curve. Values are in tonnes per metre; the
/// same curve is used for the still-water weight and a separate
/// buoyancy curve is supplied.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct WeightCurve {
    /// Station positions (x from AP) \[m\].
    pub stations_m: Vec<f64>,
    /// Weight per unit length \[t/m\].
    pub weight_t_per_m: Vec<f64>,
    /// Buoyancy per unit length \[t/m\] (should integrate to total
    /// displacement when in equilibrium).
    pub buoyancy_t_per_m: Vec<f64>,
}

impl WeightCurve {
    fn validate(&self) -> MaritimeResult<()> {
        if self.stations_m.len() != self.weight_t_per_m.len()
            || self.stations_m.len() != self.buoyancy_t_per_m.len()
        {
            return Err(MaritimeError::Invalid {
                message: "WeightCurve arrays must be equal length".into(),
            });
        }
        if self.stations_m.len() < 2 {
            return Err(MaritimeError::Invalid {
                message: "WeightCurve must have at least 2 stations".into(),
            });
        }
        Ok(())
    }

    fn sample(&self, x: f64) -> (f64, f64) {
        // Linear interpolation (clamp to ends).
        let x0 = *self.stations_m.first().unwrap();
        let x1 = *self.stations_m.last().unwrap();
        let xc = x.clamp(x0, x1);
        let n = self.stations_m.len();
        // Find bracketing index.
        let mut idx = 0;
        for i in 0..(n - 1) {
            if self.stations_m[i] <= xc && self.stations_m[i + 1] >= xc {
                idx = i;
                break;
            }
        }
        let xa = self.stations_m[idx];
        let xb = self.stations_m[idx + 1];
        let t = if (xb - xa).abs() < 1e-12 {
            0.0
        } else {
            (xc - xa) / (xb - xa)
        };
        let w = self.weight_t_per_m[idx] * (1.0 - t) + self.weight_t_per_m[idx + 1] * t;
        let b = self.buoyancy_t_per_m[idx] * (1.0 - t) + self.buoyancy_t_per_m[idx + 1] * t;
        (w, b)
    }
}

/// Result of a hull-girder bending analysis.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BendingMomentResult {
    /// Stations \[m\].
    pub stations_m: Vec<f64>,
    /// Net load per unit length (buoyancy - weight) at each station
    /// \[t/m\].
    pub net_load_t_per_m: Vec<f64>,
    /// Shear force at each station \[t\].
    pub shear_t: Vec<f64>,
    /// Bending moment at each station \[t·m\].
    pub bending_moment_t_m: Vec<f64>,
    /// Maximum sagging moment (positive convention) \[t·m\].
    pub max_sag_t_m: f64,
    /// Maximum hogging moment \[t·m\].
    pub max_hog_t_m: f64,
}

/// Hull-girder solver.
#[derive(Debug, Clone, Default)]
pub struct HullGirderSolver;

impl HullGirderSolver {
    /// Build a new solver.
    pub fn new() -> Self {
        Self
    }

    /// Generate a [`Mesh`] of Euler–Bernoulli beam elements across the
    /// ship length. `n_elements` is the number of beam elements; nodes
    /// are placed uniformly.
    pub fn generate_beam_mesh(&self, length: f64, n_elements: usize) -> MaritimeResult<Mesh> {
        if !(length > 0.0) {
            return Err(MaritimeError::Invalid {
                message: "length must be > 0".into(),
            });
        }
        if n_elements < 1 {
            return Err(MaritimeError::Invalid {
                message: "n_elements must be >= 1".into(),
            });
        }
        let n_nodes = n_elements + 1;
        let dx = length / n_elements as f64;
        let mut nodes = Vec::with_capacity(n_nodes);
        for i in 0..n_nodes {
            nodes.push(Node::new(i, [i as f64 * dx, 0.0, 0.0]));
        }
        let mut elements = Vec::with_capacity(n_elements);
        for i in 0..n_elements {
            elements.push(Element::new(i, vec![i, i + 1], ElementShape::Beam2));
        }
        Ok(Mesh { nodes, elements })
    }

    /// Integrate a [`WeightCurve`] and an additional wave-induced shear
    /// (assumed sinusoidal: `q_wave(x) = q_amp * sin(pi * x / L)`) to
    /// produce the bending-moment distribution.
    pub fn solve(
        &self,
        curve: &WeightCurve,
        length: f64,
        n_stations: usize,
        wave_shear_amp_t: f64,
    ) -> MaritimeResult<BendingMomentResult> {
        curve.validate()?;
        if !(length > 0.0) {
            return Err(MaritimeError::Invalid {
                message: "length must be > 0".into(),
            });
        }
        if n_stations < 3 {
            return Err(MaritimeError::Invalid {
                message: "n_stations must be >= 3".into(),
            });
        }
        let g = 9.80665;
        let dx = length / (n_stations - 1) as f64;
        let mut xs = Vec::with_capacity(n_stations);
        let mut net = Vec::with_capacity(n_stations);
        for i in 0..n_stations {
            let x = i as f64 * dx;
            xs.push(x);
            let (w, b) = curve.sample(x);
            // Wave-induced distributed shear equivalent load (sine half-wave).
            let q_w = wave_shear_amp_t * (std::f64::consts::PI * x / length).sin();
            // Net: positive upward (buoyancy - weight) in t/m, then convert to N/m later.
            let net_load = (b - w) + q_w / length.max(1e-6);
            net.push(net_load);
        }
        // Shear by trapezoidal integration with V(0) = 0 boundary.
        let mut shear = vec![0.0_f64; n_stations];
        for i in 1..n_stations {
            let avg = 0.5 * (net[i - 1] + net[i]);
            shear[i] = shear[i - 1] + avg * dx;
        }
        // Bending moment by trapezoidal integration with M(0) = 0.
        let mut bm = vec![0.0_f64; n_stations];
        for i in 1..n_stations {
            let avg = 0.5 * (shear[i - 1] + shear[i]);
            bm[i] = bm[i - 1] + avg * dx;
        }
        let max_sag = bm.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let max_hog = bm.iter().copied().fold(f64::INFINITY, f64::min);
        let _ = g; // g is reserved for future N-based reporting
        Ok(BendingMomentResult {
            stations_m: xs,
            net_load_t_per_m: net,
            shear_t: shear,
            bending_moment_t_m: bm,
            max_sag_t_m: max_sag,
            max_hog_t_m: max_hog,
        })
    }
}
