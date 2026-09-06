// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Minimal, criterion-free benchmark for the cantilever-beam solve path.
//!
//! Reports wall-clock timing across three mesh densities. It deliberately
//! avoids pulling in the `criterion` dependency so it compiles inside the
//! `cargo test --workspace` green path.
//!
//! Run it with `cargo run --release -p cantilever-bench`, or through the
//! bench harness with `cargo bench -p cantilever-bench`.

fn main() {
    cantilever_bench::run_sweep();
}
