// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Shared loader for golden V&V benchmark data.
//!
//! All verification tests across the workspace read TOML files from
//! `test-data/golden/<standard>/<case>.toml` via these helpers.

use std::path::{Path, PathBuf};

use serde::Deserialize;

/// Provenance and tolerance metadata for a golden V&V case.
#[derive(Debug, Deserialize)]
pub struct GoldenMeta {
    /// Human-readable name of the benchmark case.
    pub name: String,
    /// Citation of the originating standard body or paper.
    pub source: String,
    /// Optional URL or DOI of the reference document.
    #[serde(default)]
    pub reference: Option<String>,
    /// Relative tolerance (fraction, e.g. 0.02 for 2 %) for the V&V check.
    pub tolerance: f64,
    /// Free-form notes about the benchmark setup.
    #[serde(default)]
    pub notes: Option<String>,
}

/// One loaded golden V&V benchmark case.
#[derive(Debug, Deserialize)]
pub struct GoldenCase {
    /// Provenance and tolerance metadata.
    pub meta: GoldenMeta,
    /// Problem inputs (free-form numeric TOML table).
    #[serde(default)]
    pub inputs: toml::Table,
    /// Reference solution values (free-form numeric TOML table).
    #[serde(default)]
    pub reference_solution: toml::Table,
}

impl GoldenCase {
    /// Load a golden case by standard group name and case filename stem.
    pub fn load(standard: &str, case: &str) -> Self {
        let path = golden_path(standard, case);
        let text = std::fs::read_to_string(&path)
            .unwrap_or_else(|e| panic!("failed to read golden file {}: {e}", path.display()));
        toml::from_str(&text)
            .unwrap_or_else(|e| panic!("failed to parse golden file {}: {e}", path.display()))
    }

    /// Read a scalar numeric input value.
    pub fn input_f64(&self, key: &str) -> f64 {
        let v = self
            .inputs
            .get(key)
            .unwrap_or_else(|| panic!("missing input key `{key}`"));
        match v {
            toml::Value::Float(f) => *f,
            toml::Value::Integer(i) => *i as f64,
            other => panic!("input `{key}` is not numeric: {other:?}"),
        }
    }

    /// Read a numeric array input value.
    pub fn input_array_f64(&self, key: &str) -> Vec<f64> {
        let v = self
            .inputs
            .get(key)
            .unwrap_or_else(|| panic!("missing input key `{key}`"));
        match v {
            toml::Value::Array(arr) => arr
                .iter()
                .map(|x| match x {
                    toml::Value::Float(f) => *f,
                    toml::Value::Integer(i) => *i as f64,
                    other => panic!("array element for `{key}` is not numeric: {other:?}"),
                })
                .collect(),
            other => panic!("input `{key}` is not an array: {other:?}"),
        }
    }

    /// Read a scalar numeric reference value.
    pub fn ref_f64(&self, key: &str) -> f64 {
        let v = self
            .reference_solution
            .get(key)
            .unwrap_or_else(|| panic!("missing reference key `{key}` in golden case"));
        match v {
            toml::Value::Float(f) => *f,
            toml::Value::Integer(i) => *i as f64,
            other => panic!("reference `{key}` is not numeric: {other:?}"),
        }
    }
}

/// Resolve the absolute path of a golden V&V file.
pub fn golden_path(standard: &str, case: &str) -> PathBuf {
    let manifest_dir = Path::new(env!("CARGO_MANIFEST_DIR"));
    let mut p = manifest_dir.to_path_buf();
    for _ in 0..3 {
        if p.join("test-data").exists() {
            break;
        }
        if !p.pop() {
            break;
        }
    }
    p.push("test-data");
    p.push("golden");
    p.push(standard);
    p.push(format!("{case}.toml"));
    p
}

/// Assert that `actual` is within `tol` (relative) of `reference`.
pub fn assert_close(reference: f64, actual: f64, tol: f64, label: &str) {
    let rel = ((actual - reference) / reference).abs();
    assert!(
        rel <= tol,
        "{label}: relative error {rel:.3e} exceeds tolerance {tol:.3e} \
         (reference={reference}, actual={actual})"
    );
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_nafems_le1() {
        let c = GoldenCase::load("nafems", "le1-cantilever");
        assert_eq!(
            c.meta.source,
            "NAFEMS Background to Benchmarks (T1 Solid Mechanics)"
        );
        assert!((c.meta.tolerance - 0.02).abs() < 1e-12);
        let d = c.ref_f64("displacement_tip_y_m");
        assert!((d - -0.020).abs() < 1e-9);
    }

    #[test]
    fn loads_astm_d3039() {
        let c = GoldenCase::load("astm", "d3039-quasi-isotropic");
        let ex = c.ref_f64("effective_modulus_x_pa");
        assert!((ex - 23.78e9).abs() < 1.0e6);
    }

    #[test]
    fn missing_case_panics() {
        let result = std::panic::catch_unwind(|| {
            GoldenCase::load("nafems", "does-not-exist");
        });
        assert!(result.is_err());
    }

    #[test]
    fn assert_close_reports_relative_error() {
        let result = std::panic::catch_unwind(|| {
            assert_close(1.0, 1.05, 0.01, "x");
        });
        assert!(result.is_err());
    }
}
