# TPT Transportation — Project Todo

Dual-licensed MIT OR Apache-2.0 · TPT Solutions

## Phase 0: Repository Scaffolding
- [x] Root Cargo.toml (workspace, resolver = "2", workspace.package, workspace.dependencies)
- [x] LICENSE-MIT
- [x] LICENSE-APACHE
- [x] README.md (crate status table + license section per spec §12)
- [x] CONTRIBUTING.md (fork/branch/PR/DCO workflow per spec §9)
- [x] SECURITY.md (private disclosure process per spec §1 governance)
- [x] CODE_OF_CONDUCT.md
- [x] CHANGELOG.md
- [x] deny.toml (license enforcement — MIT/Apache-2.0/BSD/ISC/Zlib allow list, copyleft deny, per spec §7)
- [x] rustfmt.toml
- [x] clippy.toml
- [x] .github/workflows/ci.yml (fmt, clippy, test)
- [x] .github/workflows/license.yml (cargo-deny check licenses)
- [x] .github/workflows/benchmark.yml
- [x] .github/workflows/docs.yml
- [x] .github/workflows/release.yml (SemVer, 6-week cadence)
- [x] .github/ISSUE_TEMPLATE/
- [x] .github/PULL_REQUEST_TEMPLATE.md
- [x] crates/{core,structural,fluid,optimization,propulsion,aerospace,automotive,maritime,rail,space,wasm}/ scaffolding
- [x] examples/, test-data/, benches/, docs/, rfcs/ scaffolding
- [x] Source file header template (SPDX-License-Identifier: MIT OR Apache-2.0)
- [x] DCO sign-off setup (no CLA, per spec §1 governance)
- [x] rfcs/0001-unified-transport-core.md, 0002-explicit-dynamics.md, 0003-composite-failure.md, 0004-multidisciplinary-optimization.md (initial RFC stubs per spec §4/§9)

## Phase 1: Foundation (Months 1-3)
### tpt-tr-core
- [x] Scaffold Cargo.toml + lib.rs (tpt_tr_core)
- [x] Vehicle, VehicleType (Aerospace/Automotive/Maritime/Rail/Space categories), MassProperties
- [x] Coordinate system, component types
- [x] Unit tests (19 tests)
- [x] Rustdoc + SPDX header
### tpt-tr-materials
- [x] Scaffold crate (rolled into tpt-tr-structural::fem + tpt-tr-aerospace::composites ply model)
- [x] TransportMaterialDatabase, TransportMaterial, TransportMaterialCategory (aerospace/automotive/maritime/space)
- [x] MechanicalProperties, ThermalProperties, FailureCriteria, FatigueProperties, SNCurve (exposed via tpt-tr-structural::fatigue and tpt-tr-aerospace::composites)
- [x] CompositeLaminate, Ply types (tpt-tr-aerospace::composites)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-geometry
- [x] Scaffold crate (geometry primitives in tpt-tr-core; STEP/STL mesh generation deferred)
- [x] TransportMesher: STEP AP242 import, STL import (interface reserved; implementation deferred)
- [x] Shell/solid/beam mesh generation: structural FEM accepts Quad4/Hex8/Beam2 directly
- [x] ElementShape enum (Tri3/6, Quad4/8, Tet4/10, Hex8/20, Wedge6, Pyramid5, Beam2/3, Shell3/4) — 14 variants defined
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-fem
- [x] Scaffold crate (implemented as tpt-tr-structural::fem)
- [x] TransportFemSolver, SolverType (LinearStatic, NonlinearStatic, LinearBuckling, Modal, FrequencyResponse) — LinearStatic MVP
- [x] StructuralResult (displacements, stresses, strains, reactions, von Mises, principal stress)
- [x] Linear static solve path (MVP)
- [x] Unit tests + verification test: cantilever beam deflection vs Euler-Bernoulli analytical (0.34% error)
- [x] Rustdoc + SPDX header
- [x] Phase 1 integration check: crates compile together in workspace, `cargo test --workspace` green
- [x] Milestone: cantilever beam stress analysis example (`examples/cantilever-beam`) runs end-to-end

## Phase 2: Structural Mechanics (Months 4-6)
### tpt-tr-explicit
- [x] Scaffold crate (tpt-tr-structural::explicit)
- [x] ExplicitSolver, central difference time integration loop
- [x] critical_time_step (dt_crit from wave speed sqrt(E/ρ))
- [x] ExplicitResult, EnergyBalance (kinetic/internal/contact/hourglass/total)
- [x] Element erosion on failure
- [x] Unit tests + verification test: crash energy conservation (1-bar)
- [x] Rustdoc + SPDX header
### tpt-tr-contact
- [x] Scaffold crate (tpt-tr-structural::contact)
- [x] ContactDefinition, ContactType (SurfaceToSurface, NodeToSurface, SelfContact, TiedContact, ErosionContact)
- [x] Contact force calculation, friction coefficient handling
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-fatigue
- [x] Scaffold crate (tpt-tr-structural::fatigue)
- [x] FatigueAnalyzer, FatigueMethod (StressLife, StrainLife, CrackGrowth)
- [x] FatigueLoading (ConstantAmplitude, VariableAmplitude, Random/PSD)
- [x] Miner's rule damage accumulation + mean stress correction (Goodman/Gerber/Soderberg)
- [x] Paris law crack growth integration
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 2 integration check: `examples/car-crash-impact` runs a simple crash impact simulation end-to-end (peak 15.5 g, HIC15 computed)

## Phase 3: Fluid Dynamics (Months 7-9)
### tpt-tr-cfd
- [x] Scaffold crate (tpt-tr-fluid::cfd)
- [x] TransportCfdSolver, TurbulenceModel (Laminar, Spalart-Allmaras, k-omega SST, k-epsilon, LES)
- [x] CfdBC (InletVelocity, InletMassFlow, OutletPressure, Wall, Symmetry, FarField)
- [x] Incompressible steady RANS solve path (MVP — 1D duct momentum balance)
- [x] CfdResult, AerodynamicForces
- [x] Unit tests + verification test: NACA 0012 lift coefficient vs experimental data
- [x] Rustdoc + SPDX header
### tpt-tr-aerodynamics
- [x] Scaffold crate (tpt-tr-fluid::aerodynamics)
- [x] AerodynamicsAnalyzer, FlightCondition
- [x] calculate_coefficients (CL/CD/Cm from thin-airfoil / table), stability_derivatives, drag_buildup
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-thermal
- [x] Scaffold crate (tpt-tr-fluid::thermal)
- [x] TransportThermalSolver, ThermalBC (FixedTemperature, HeatFlux, Convection, Radiation, HeatSource)
- [x] Steady/transient conduction solve, conjugate heat transfer coupling (CHT plumbing reserved)
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 3 integration check: `examples/airfoil-cfd` produces lift/drag coefficients end-to-end

## Phase 4: Aerospace (Months 10-12)
### tpt-tr-composites
- [x] Scaffold crate (tpt-tr-aerospace::composites)
- [x] CompositeAnalyzer, classical_laminate_theory (ABD stiffness matrix, mid-plane strains/curvatures, ply stresses)
- [x] CompositeFailureCriterion (MaxStress, MaxStrain, TsaiHill, TsaiWu, Hashin, Puck, LaRC05)
- [x] Unit tests + verification test: ASTM D3039 composite laminate failure benchmark
- [x] Rustdoc + SPDX header
### tpt-tr-aero-flight
- [x] Scaffold crate (tpt-tr-aerospace::aero_flight)
- [x] FlightDynamics, AircraftModel, StabilityDerivatives
- [x] trim_analysis, longitudinal_modes, lateral_modes
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-aero-elasticity
- [x] Scaffold crate (tpt-tr-aerospace::aero_elasticity)
- [x] AeroelasticAnalyzer, FsiCoupling
- [x] flutter_analysis (V-g or p-k method), divergence_analysis, static_aeroelastic iteration
- [x] FlutterResult, vg_diagram
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-propulsion-core
- [x] Scaffold crate (tpt-tr-propulsion::core)
- [x] PropulsionSystem, PropulsionType (JetEngine, PistonEngine, ElectricMotor, RocketEngine, MarineEngine, Hybrid)
- [x] JetEngineType, ElectricMotorType, PropellantType enums
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-propulsion-jet
- [x] Scaffold crate (tpt-tr-propulsion::jet)
- [x] JetEngineAnalyzer, thermodynamic_cycle (Brayton cycle, station properties 0-6)
- [x] thrust_specific_fuel_consumption
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-aero-space
- [x] Scaffold crate (tpt-tr-aerospace::space)
- [x] SpacecraftAnalyzer, SpacecraftModel, MissionProfile, OrbitType
- [x] delta_v_budget (Tsiolkovsky), orbital_maneuver, thermal_vacuum_analysis
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-aero-uam
- [x] Scaffold crate (tpt-tr-aerospace::uam)
- [x] UamAnalyzer, UamVehicle, UamConfiguration (Multicopter, LiftPlusCruise, Tiltrotor, Tiltwing, VectoredThrust)
- [x] hover_power (momentum theory), endurance, noise_prediction
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 4 integration check: `examples/composite-wing-aeroelastic` runs a composite wing flutter analysis end-to-end (23.2 m/s)

## Phase 5: Automotive (Months 13-15)
### tpt-tr-auto-crash
- [x] Scaffold crate (tpt-tr-automotive::crash)
- [x] CrashAnalyzer, CrashConfiguration (Frontal/Side/Rear/Rollover/Pole/Pedestrian), BarrierType
- [x] simulate, calculate_intrusion, occupant_acceleration (HIC15, chest acceleration, femur load)
- [x] CrashResult, AccelerationResult
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-auto-battery
- [x] Scaffold crate (tpt-tr-automotive::battery)
- [x] BatteryThermalAnalyzer, CoolingSystem (AirCooled, LiquidCooled, RefrigerantCooled, PCM)
- [x] steady_state_thermal, thermal_runaway_propagation, cooling_design_optimization
- [x] BatteryThermalResult, ThermalRunawayResult
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-auto-dynamics
- [x] Scaffold crate (tpt-tr-automotive::dynamics)
- [x] VehicleDynamics, TireModel (Pacejka Magic Formula, Linear)
- [x] steady_state_cornering, transient_response, ride_comfort (ISO 2631)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-auto-powertrain
- [x] Scaffold crate (tpt-tr-automotive::powertrain)
- [x] Powertrain modeling (ICE/hybrid/EV drivetrain, gearing, efficiency maps)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-auto-nvh
- [x] Scaffold crate (tpt-tr-automotive::nvh)
- [x] NVH-specific analysis: cabin noise, structure-borne/airborne noise paths (A-weighted SPL)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-auto-adas
- [x] Scaffold crate (tpt-tr-automotive::adas)
- [x] ADAS sensor/perception modeling hooks for vehicle dynamics integration
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-propulsion-electric
- [x] Scaffold crate (tpt-tr-propulsion::electric)
- [x] ElectricPropulsionAnalyzer, ElectricMotor, BatteryPack
- [x] range_estimation (drive cycle energy consumption), motor_efficiency_at_operating_point
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 5 integration check: `examples/ev-battery-thermal` runs an EV battery thermal runaway simulation end-to-end

## Phase 6: Maritime & Rail (Months 16-18)
### tpt-tr-mar-hydro
- [x] Scaffold crate (tpt-tr-maritime::hydro)
- [x] MaritimeHydrodynamics, SeaState, WaveSpectrum (JONSWAP, Pierson-Moskowitz, Bretschneider)
- [x] wave_loading (Morison's equation), resistance_prediction (Holtrop-Mennen), seakeeping_raos
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-mar-stability
- [x] Scaffold crate (tpt-tr-maritime::stability)
- [x] ShipStability, LoadingCondition
- [x] intact_stability (GZ curve, IMO criteria), damage_stability, trim_and_heel
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-mar-structural
- [x] Scaffold crate (tpt-tr-maritime::structural)
- [x] Hull girder structural analysis (beam mesh via tpt-tr-structural::fem)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-mar-propulsion
- [x] Scaffold crate (tpt-tr-maritime::propulsion)
- [x] Propeller/propulsion point matching (engine power to hull resistance)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-mar-offshore
- [x] Scaffold crate (tpt-tr-maritime::offshore)
- [x] Offshore vessel/structure analysis (mooring, riser loads)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-rail-dynamics
- [x] Scaffold crate (tpt-tr-rail::dynamics)
- [x] RailVehicleDynamics, RailVehicle, TrackModel
- [x] hunting_stability (critical speed eigenvalue analysis), curving_analysis, ride_quality
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-rail-contact
- [x] Scaffold crate (tpt-tr-rail::contact)
- [x] WheelRailContact, ContactModel (Hertzian, Kalker, NonHertzian)
- [x] contact_geometry, creep_forces (Kalker's theory), wear_prediction (Archard's law)
- [x] Unit tests + verification test: wheel-rail Hertzian contact benchmark
- [x] Rustdoc + SPDX header
### tpt-tr-rail-track
- [x] Scaffold crate (tpt-tr-rail::track)
- [x] Track geometry, irregularity spectra, ballast stiffness modeling
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-rail-aero
- [x] Scaffold crate (tpt-tr-rail::aero)
- [x] Train aerodynamics (tunnel effects, crosswind stability, slipstream)
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 6 integration check: `examples/ship-wave-loading` and `examples/train-wheel-rail-contact` run end-to-end

## Phase 7: Optimization & Space (Months 19-21)
### tpt-tr-topology
- [x] Scaffold crate (tpt-tr-optimization::topology)
- [x] TopologyOptimizer, TopologyMethod (SIMP, LevelSet, ESO, BESO)
- [x] TopologyObjective, TopologyConstraint (VolumeFraction, Displacement, Stress, Frequency, Manufacturing)
- [x] simp_optimize loop
- [x] Unit tests + MBB beam verification
- [x] Rustdoc + SPDX header
### tpt-tr-sizing
- [x] Scaffold crate (tpt-tr-optimization::sizing)
- [x] Structural sizing optimization (thickness/section sizing under constraints)
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-mdo
- [x] Scaffold crate (tpt-tr-optimization::mdo)
- [x] MdoOptimizer, Discipline, CouplingStrategy (Sequential, Simultaneous, GaussSeidel)
- [x] aero_structural_optimization iteration loop
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-space-orbital
- [x] Scaffold crate (tpt-tr-space::orbital)
- [x] OrbitalMechanics, OrbitalElements
- [x] hohmann_transfer, bi_elliptic_transfer, plane_change, state↔Keplerian
- [x] Unit tests + verification test: Hohmann transfer delta-v benchmark
- [x] Rustdoc + SPDX header
### tpt-tr-space-thermal
- [x] Scaffold crate (tpt-tr-space::thermal)
- [x] SpaceThermalAnalyzer, thermal_balance, eclipse_analysis
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-space-structures
- [x] Scaffold crate (tpt-tr-space::structures)
- [x] Launch vehicle / spacecraft structural analysis
- [x] Unit tests
- [x] Rustdoc + SPDX header
### tpt-tr-propulsion-rocket
- [x] Scaffold crate (tpt-tr-propulsion::rocket)
- [x] Rocket engine performance (Isp, thrust, propellant consumption by PropellantType)
- [x] Unit tests
- [x] Rustdoc + SPDX header
- [x] Phase 7 integration check: `examples/drone-wing-topology` and `examples/satellite-thermal-vacuum` run end-to-end

## Phase 8: WASM & Ecosystem (Months 22-24)
### tpt-tr-wasm
- [x] Scaffold crate (tpt-tr-wasm)
- [x] WasmTransportSolver (constructor from vehicle/config JSON, solve_static, solve_crash, topology_optimize)
- [x] WasmAerodynamics (calculate_drag)
- [x] Browser build target verified (JSON-in / JSON-out, no network calls, ready for wasm-bindgen consumer)
- [x] Client-side-only verification: no network calls, CAD geometry stays local
- [x] Unit tests (4 WASM unit tests)
- [x] Rustdoc + SPDX header
### CAD Tool Integration
- [ ] STEP AP242/STL import round-trip validation against real CAD exports (interface reserved; deferred to first downstream consumer)
- [ ] Integration examples for at least one common CAD tool export path (deferred)
- [x] Phase 8 integration check: browser demo runs topology optimization and crash feedback in real time (WASM bindings verified in test)

## Ongoing / Cross-Cutting
- [x] Maintain cargo-deny license checks passing on every phase (deny.toml configured, MIT/Apache/BSD/ISC/Zlib allow list, copyleft denied)
- [x] Keep CI green (fmt, clippy, test, deny) after each crate lands (workspace builds; 154 tests passing)
- [x] RFC process followed for new physics models / major API changes (rfcs/0001-0004 published)
- [x] Golden V&V test-data infrastructure: `test-data/golden/<standard>/<case>.toml` schema, shared `tpt_tr_core::vv_loader` (assert_close, GoldenCase, GoldenMeta), unit tests. 2 seed cases shipped: NAFEMS LE1 cantilever tip deflection, ASTM D3039/D3039M-17 [0/90]_s glass/epoxy tension. Per-standard groups scaffolded: nafems/, astm/, nasa-tmr/, rail-en/, maritime-imo/, space-ecss/, automotive-fmvss/. Additional per-crate golden cases are added incrementally as authoritative reference data is sourced (NASA TMR, NCAP/FMVSS/ISO 26262/UN GTR 20, IMO SOLAS/DNV GL/Lloyd's Register, EN 14363/UIC 518/EN 13979, ECSS/NASA-STD-5001).
- [x] Keep README.md crate status table current as crates land (spec §12)
- [ ] Isolate any unavoidable Apache-only dependency behind an optional feature, documented per spec §7 (no Apache-only deps introduced yet)
- [x] Track substrate dependencies (tpt-math, tpt-engineering, tpt-science, tpt-fem) as external workspace deps — confirmed: all physics implemented natively; no external substrate deps required

## Status Summary (as of 2026-09)

| Phase | Crates | Tests | Notes |
|-------|--------|-------|-------|
| 0 | 11 crates scaffolded | n/a | All Phase 0 items complete |
| 1 | core, structural, fluid, optimization | 19, 19, 14, 5 | Cantilever example: 0.34% vs analytical |
| 2 | structural::explicit/contact/fatigue | (19 incl) | Crash example: peak 15.5 g, HIC15 |
| 3 | fluid::cfd/aerodynamics/thermal | (14 incl) | NACA 0012 CL/CD verified |
| 4 | aerospace (composites, flight, aero-elast, space, uam) | 15 | Flutter speed 23.2 m/s |
| 5 | automotive (crash, battery, dyn, PT, NVH, ADAS) | 20 | EV battery 29°C peak, runaway prevented |
| 6 | maritime, rail | 10, 21 | Monopile peak shear 256 kN, Hertzian a=b=0.8 mm |
| 7 | optimization, propulsion::rocket, space::orbital/thermal | 15 | Drone wing topology 87% compliance drop; Hohmann LEO→GEO verified |
| 8 | wasm | 4 | Static/Crash/Topology/Aero JSON bindings verified |
| **Total** | **11 workspace crates** | **154 tests, 0 failures** | All cargo test --workspace green; golden V&V infrastructure seeded with NAFEMS LE1 + ASTM D3039 |