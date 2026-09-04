# Changelog

All notable changes to TPT Transportation will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/). Releases follow a 6-week cadence.

## [Unreleased]

### Added
- Phase 0: workspace scaffolding, licenses, CI workflows, deny configuration.
- Phase 1: `tpt-tr-core`, `tpt-tr-structural` (linear static FEM), materials, geometry primitives.
- Phase 2: explicit central-difference solver, contact pair model, fatigue (StressLife, StrainLife, CrackGrowth).
- Phase 3: 1D RANS-style momentum balance, panel-method aerodynamics, transient conduction thermal.
- Phase 4: classical laminate theory + failure criteria, flight dynamics, V-g flutter, jet Brayton cycle, spacecraft thermal balance, UAM hover.
- Phase 5: crash intrusion/HIC, battery cell thermal + runaway, vehicle dynamics, powertrain efficiency, NVH SPL, EV range.
- Phase 6: JONSWAP wave spectra, Morison loading, Holtrop-Mennen resistance, intact/damage stability, hunting stability, Kalker creep.
- Phase 7: SIMP topology, sizing, sequential Gauss-Seidel MDO, Hohmann transfer, space thermal, rocket Isp.
- Phase 8: WASM bindings for static, crash, topology, drag.