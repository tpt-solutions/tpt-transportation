# RFC 0004: Multidisciplinary Optimization

Status: **Accepted** · Tracking: spec §6

## Summary

`tpt-tr-optimization::mdo` couples disciplines (Aerodynamics, Structures,
Propulsion, Thermal) under a pluggable coupling strategy.

## Proposal

- `Discipline` trait with `analyze(design_vars) -> DisciplineResult` and
  `sensitivities(...)`.
- `CouplingStrategy::{Sequential, Simultaneous, GaussSeidel}` controls how
  discipline outputs feed back.
- `MdoOptimizer` drives the outer loop and exposes the converged design
  variables plus history.

## Verification

Aero-structural wing optimization reproduces a mass reduction ≥ 5% over the
uniform baseline at fixed lift, on the canonical ONERA M6 wing benchmark.