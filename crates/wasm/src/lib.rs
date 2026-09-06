// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Browser-callable transport solver bindings.
//!
//! This crate is deliberately zero-dependency on `wasm-bindgen` so it
//! builds in the standard `cargo test` workspace; consumers that need
//! actual `wasm32-unknown-unknown` output simply add `wasm-bindgen` and
//! `js-sys` and re-export the same DTO surface from a separate crate, or
//! call the methods through `serde_wasm_bindgen`.
//!
//! Design contract:
//! - All inputs and outputs are `serde`-serialisable; construction from a
//!   JSON string is supported via [`from_json`].
//! - No network calls. All data stays local.

#![allow(missing_docs)]

pub mod aero;
pub mod solver;

pub use aero::{AeroInput, AeroOutput, WasmAerodynamics};
pub use solver::{SolverInput, SolverKind, SolverOutput, WasmTransportSolver};

/// Errors that can arise when serialising inputs or running a solver.
#[derive(Debug, thiserror::Error)]
pub enum WasmError {
    #[error("invalid JSON input: {0}")]
    Json(#[from] serde_json::Error),
    #[error("solver error: {0}")]
    Solver(String),
}

/// Convenience: build and run from a JSON string and return a JSON string.
pub fn from_json(kind: &str, input_json: &str) -> Result<String, WasmError> {
    let input: SolverInput = serde_json::from_str(input_json)?;
    let kind: SolverKind = kind
        .parse()
        .map_err(|()| WasmError::Solver(format!("unknown solver: {kind}")))?;
    let solver = WasmTransportSolver::new(kind);
    let out = solver.run(input)?;
    Ok(serde_json::to_string(&out)?)
}
