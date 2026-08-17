# TPT Transportation — Project Todo

Dual-licensed MIT OR Apache-2.0 · TPT Solutions

## Phase 0: Repository Scaffolding
- [ ] Root Cargo.toml (workspace, resolver = "2", workspace.package, workspace.dependencies)
- [ ] LICENSE-MIT
- [ ] LICENSE-APACHE
- [ ] README.md (crate status table + license section per spec §12)
- [ ] CONTRIBUTING.md (fork/branch/PR/DCO workflow per spec §9)
- [ ] SECURITY.md (private disclosure process per spec §1 governance)
- [ ] CODE_OF_CONDUCT.md
- [ ] CHANGELOG.md
- [ ] deny.toml (license enforcement — MIT/Apache-2.0/BSD/ISC/Zlib allow list, copyleft deny, per spec §7)
- [ ] rustfmt.toml
- [ ] clippy.toml
- [ ] .github/workflows/ci.yml (fmt, clippy, test)
- [ ] .github/workflows/license.yml (cargo-deny check licenses)
- [ ] .github/workflows/benchmark.yml
- [ ] .github/workflows/docs.yml
- [ ] .github/workflows/release.yml (SemVer, 6-week cadence)
- [ ] .github/ISSUE_TEMPLATE/
- [ ] .github/PULL_REQUEST_TEMPLATE.md
- [ ] crates/{core,structural,fluid,optimization,propulsion,aerospace,automotive,maritime,rail,space}/ scaffolding
- [ ] examples/, test-data/{aerospace,automotive,maritime,rail,space,golden}/, benches/, docs/{book,rfc,api}/, rfcs/ scaffolding
- [ ] Source file header template (SPDX-License-Identifier: MIT OR Apache-2.0)
- [ ] DCO sign-off setup (no CLA, per spec §1 governance)
- [ ] rfcs/0001-unified-transport-core.md, 0002-explicit-dynamics.md, 0003-composite-failure.md, 0004-multidisciplinary-optimization.md (initial RFC stubs per spec §4/§9)

## Phase 1: Foundation (Months 1-3)
### tpt-tr-core
- [ ] Scaffold Cargo.toml + lib.rs (tpt_tr_core)
- [ ] Vehicle, VehicleType (Aerospace/Automotive/Maritime/Rail/Space categories), MassProperties
- [ ] Coordinate system, component types
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-materials
- [ ] Scaffold crate
- [ ] TransportMaterialDatabase, TransportMaterial, TransportMaterialCategory (aerospace/automotive/maritime/space)
- [ ] MechanicalProperties, ThermalProperties, FailureCriteria, FatigueProperties, SNCurve
- [ ] CompositeLaminate, Ply types
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-geometry
- [ ] Scaffold crate (depends on tpt-math, tpt-engineering)
- [ ] TransportMesher: STEP AP242 import, STL import
- [ ] Shell mesh generation (quad-dominant), solid mesh generation (hex/tet), beam mesh generation
- [ ] ElementShape enum (Tri3/6, Quad4/8, Tet4/10, Hex8/20, Wedge6, Pyramid5, Beam2/3, Shell3/4)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-fem
- [ ] Scaffold crate (depends on tpt-fem, tpt-math-linalg-fixed)
- [ ] TransportFemSolver, SolverType (LinearStatic, NonlinearStatic, LinearBuckling, Modal, FrequencyResponse)
- [ ] StructuralResult (displacements, stresses, strains, reactions, von Mises, principal stress)
- [ ] Linear static solve path (MVP)
- [ ] Unit tests + verification test: cantilever beam deflection vs Euler-Bernoulli analytical
- [ ] Rustdoc + SPDX header
- [ ] Phase 1 integration check: crates compile together in workspace, `cargo test --workspace` green
- [ ] Milestone: cantilever beam stress analysis example (`examples/`) runs end-to-end

## Phase 2: Structural Mechanics (Months 4-6)
### tpt-tr-explicit
- [ ] Scaffold crate
- [ ] ExplicitSolver, central difference time integration loop
- [ ] critical_time_step (dt_crit from wave speed sqrt(E/ρ))
- [ ] ExplicitResult, EnergyBalance (kinetic/internal/contact/hourglass/total)
- [ ] Element erosion on failure
- [ ] Unit tests + verification test: crash energy conservation
- [ ] Rustdoc + SPDX header
### tpt-tr-contact
- [ ] Scaffold crate
- [ ] ContactDefinition, ContactType (SurfaceToSurface, NodeToSurface, SelfContact, TiedContact, ErosionContact)
- [ ] Contact force calculation, friction coefficient handling
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-fatigue
- [ ] Scaffold crate
- [ ] FatigueAnalyzer, FatigueMethod (StressLife, StrainLife, CrackGrowth)
- [ ] FatigueLoading (ConstantAmplitude, VariableAmplitude, Random/PSD)
- [ ] Miner's rule damage accumulation + mean stress correction (Goodman/Gerber/Soderberg)
- [ ] Paris law crack growth integration
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 2 integration check: `examples/car-crash-impact` runs a simple crash impact simulation end-to-end

## Phase 3: Fluid Dynamics (Months 7-9)
### tpt-tr-cfd
- [ ] Scaffold crate (depends on tpt-science)
- [ ] TransportCfdSolver, TurbulenceModel (Laminar, Spalart-Allmaras, k-omega SST, k-epsilon, LES)
- [ ] CfdBC (InletVelocity, InletMassFlow, OutletPressure, Wall, Symmetry, FarField)
- [ ] Incompressible steady RANS solve path (MVP)
- [ ] CfdResult, AerodynamicForces
- [ ] Unit tests + verification test: NACA 0012 lift coefficient vs experimental data
- [ ] Rustdoc + SPDX header
### tpt-tr-aerodynamics
- [ ] Scaffold crate
- [ ] AerodynamicsAnalyzer, FlightCondition
- [ ] calculate_coefficients (CL/CD/Cm from surface pressure integration), stability_derivatives, drag_buildup
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-thermal
- [ ] Scaffold crate
- [ ] TransportThermalSolver, ThermalBC (FixedTemperature, HeatFlux, Convection, Radiation, HeatSource)
- [ ] Steady/transient conduction solve, conjugate heat transfer coupling with tpt-tr-cfd
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 3 integration check: `examples/airfoil-cfd` produces lift/drag coefficients end-to-end

## Phase 4: Aerospace (Months 10-12)
### tpt-tr-composites
- [ ] Scaffold crate
- [ ] CompositeAnalyzer, classical_laminate_theory (ABD stiffness matrix, mid-plane strains/curvatures, ply stresses)
- [ ] CompositeFailureCriterion (MaxStress, MaxStrain, TsaiHill, TsaiWu, Hashin, Puck, LaRC05)
- [ ] Unit tests + verification test: ASTM D3039 composite laminate failure benchmark
- [ ] Rustdoc + SPDX header
### tpt-tr-aero-flight
- [ ] Scaffold crate
- [ ] FlightDynamics, AircraftModel, StabilityDerivatives (Cl_alpha, Cd_alpha, Cm_alpha, Cm_q, Cm_delta_e, Cy_beta, Cn_beta, Cl_p, Cn_r)
- [ ] trim_analysis, longitudinal_modes (phugoid/short-period), lateral_modes (dutch roll/roll subsidence/spiral)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-aero-elasticity
- [ ] Scaffold crate
- [ ] AeroelasticAnalyzer, FsiCoupling
- [ ] flutter_analysis (V-g or p-k method), divergence_analysis, static_aeroelastic iteration
- [ ] FlutterResult, vg_diagram
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-propulsion-core
- [ ] Scaffold crate
- [ ] PropulsionSystem, PropulsionType (JetEngine, PistonEngine, ElectricMotor, RocketEngine, MarineEngine, Hybrid)
- [ ] JetEngineType, ElectricMotorType, PropellantType enums
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-propulsion-jet
- [ ] Scaffold crate
- [ ] JetEngineAnalyzer, thermodynamic_cycle (Brayton cycle, station properties 0-6)
- [ ] thrust_specific_fuel_consumption
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-aero-space
- [ ] Scaffold crate
- [ ] SpacecraftAnalyzer, SpacecraftModel, MissionProfile, OrbitType
- [ ] delta_v_budget (Tsiolkovsky rocket equation), orbital_maneuver, thermal_vacuum_analysis
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-aero-uam
- [ ] Scaffold crate
- [ ] UamAnalyzer, UamVehicle, UamConfiguration (Multicopter, LiftPlusCruise, Tiltrotor, Tiltwing, VectoredThrust)
- [ ] hover_power (momentum theory), endurance, noise_prediction
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 4 integration check: `examples/composite-wing-aeroelastic` runs a composite wing flutter analysis end-to-end

## Phase 5: Automotive (Months 13-15)
### tpt-tr-auto-crash
- [ ] Scaffold crate
- [ ] CrashAnalyzer, CrashConfiguration (Frontal/Side/Rear/Rollover/Pole/Pedestrian impact), BarrierType
- [ ] simulate, calculate_intrusion, occupant_acceleration (HIC15, chest acceleration, femur load)
- [ ] CrashResult, AccelerationResult
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-auto-battery
- [ ] Scaffold crate
- [ ] BatteryThermalAnalyzer, CoolingSystem (AirCooled, LiquidCooled, RefrigerantCooled, PCM)
- [ ] steady_state_thermal, thermal_runaway_propagation, cooling_design_optimization
- [ ] BatteryThermalResult, ThermalRunawayResult
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-auto-dynamics
- [ ] Scaffold crate
- [ ] VehicleDynamics, TireModel (Pacejka Magic Formula, Linear)
- [ ] steady_state_cornering, transient_response, ride_comfort (ISO 2631)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-auto-powertrain
- [ ] Scaffold crate
- [ ] Powertrain modeling (ICE/hybrid/EV drivetrain, gearing, efficiency maps)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-auto-nvh
- [ ] Scaffold crate (depends on tpt-tr-vibration, tpt-math-signal-filter)
- [ ] NVH-specific analysis: cabin noise, structure-borne/airborne noise paths
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-auto-adas
- [ ] Scaffold crate
- [ ] ADAS sensor/perception modeling hooks for vehicle dynamics integration
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-propulsion-electric
- [ ] Scaffold crate
- [ ] ElectricPropulsionAnalyzer, ElectricMotor, BatteryPack
- [ ] range_estimation (drive cycle energy consumption), motor_efficiency_at_operating_point
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 5 integration check: `examples/ev-battery-thermal` runs an EV battery thermal runaway simulation end-to-end

## Phase 6: Maritime & Rail (Months 16-18)
### tpt-tr-mar-hydro
- [ ] Scaffold crate
- [ ] MaritimeHydrodynamics / HydrodynamicsAnalyzer, SeaState, WaveSpectrum (JONSWAP, Pierson-Moskowitz, Bretschneider)
- [ ] wave_loading (Morison's equation), resistance_prediction (Holtrop-Mennen), seakeeping/seakeeping_raos
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-mar-stability
- [ ] Scaffold crate
- [ ] ShipStability, LoadingCondition
- [ ] intact_stability (GZ curve, IMO criteria), damage_stability, trim_and_heel
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-mar-structural
- [ ] Scaffold crate
- [ ] Hull girder structural analysis (beam mesh via tpt-tr-geometry)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-mar-propulsion
- [ ] Scaffold crate
- [ ] Propeller/propulsion_point matching (engine power to hull resistance)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-mar-offshore
- [ ] Scaffold crate
- [ ] Offshore vessel/structure analysis (mooring, riser loads)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-rail-dynamics
- [ ] Scaffold crate
- [ ] RailVehicleDynamics, RailVehicle, TrackModel
- [ ] hunting_stability (critical speed eigenvalue analysis), curving_analysis, ride_quality (Sperling index, ISO 2631)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-rail-contact
- [ ] Scaffold crate
- [ ] WheelRailContact, ContactModel (Hertzian, Kalker, NonHertzian)
- [ ] contact_geometry, creep_forces (Kalker's theory), wear_prediction (Archard's law)
- [ ] Unit tests + verification test: wheel-rail Hertzian contact benchmark
- [ ] Rustdoc + SPDX header
### tpt-tr-rail-track
- [ ] Scaffold crate
- [ ] Track geometry, irregularity spectra, ballast stiffness modeling
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-rail-aero
- [ ] Scaffold crate
- [ ] Train aerodynamics (tunnel effects, crosswind stability, slipstream)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 6 integration check: `examples/ship-wave-loading` and `examples/train-wheel-rail-contact` run end-to-end

## Phase 7: Optimization & Space (Months 19-21)
### tpt-tr-topology
- [ ] Scaffold crate (depends on tpt-math-optimize-general)
- [ ] TopologyOptimizer, TopologyMethod (SIMP, LevelSet, ESO, BESO)
- [ ] TopologyObjective, TopologyConstraint (VolumeFraction, Displacement, Stress, Frequency, Manufacturing)
- [ ] simp_optimize loop (density init → FEM solve → sensitivity → OC update → filtering → convergence)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-sizing
- [ ] Scaffold crate
- [ ] Structural sizing optimization (thickness/section sizing under constraints)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-mdo
- [ ] Scaffold crate
- [ ] MdoOptimizer, Discipline (Aerodynamics/Structures/Propulsion/Thermal), CouplingStrategy (Sequential, Simultaneous, GaussSeidel)
- [ ] aero_structural_optimization iteration loop
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-space-orbital
- [ ] Scaffold crate
- [ ] OrbitalMechanics, OrbitalElements
- [ ] hohmann_transfer, bi_elliptic_transfer, plane_change, orbital_elements (state vector → Keplerian)
- [ ] Unit tests + verification test: Hohmann transfer delta-v benchmark
- [ ] Rustdoc + SPDX header
### tpt-tr-space-thermal
- [ ] Scaffold crate
- [ ] SpaceThermalAnalyzer, thermal_balance (solar/albedo/planetary IR/internal vs radiator rejection), eclipse_analysis
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-space-structures
- [ ] Scaffold crate
- [ ] Launch vehicle / spacecraft structural analysis (depends on tpt-tr-fem)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### tpt-tr-propulsion-rocket
- [ ] Scaffold crate
- [ ] Rocket engine performance (Isp, thrust, propellant consumption by PropellantType)
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
- [ ] Phase 7 integration check: `examples/drone-wing-topology` and `examples/satellite-thermal-vacuum` run end-to-end

## Phase 8: WASM & Ecosystem (Months 22-24)
### tpt-tr-wasm
- [ ] Scaffold crate
- [ ] WasmTransportSolver (constructor from vehicle/config JSON, solve_static, solve_crash, topology_optimize)
- [ ] WasmAerodynamics (calculate_drag)
- [ ] Browser build target verified (wasm-pack or similar)
- [ ] Client-side-only verification: no network calls, CAD geometry stays local
- [ ] Unit tests
- [ ] Rustdoc + SPDX header
### CAD Tool Integration
- [ ] STEP AP242/STL import round-trip validation against real CAD exports
- [ ] Integration examples for at least one common CAD tool export path
- [ ] Phase 8 integration check: browser demo runs topology optimization and crash feedback in real time

## Ongoing / Cross-Cutting
- [ ] Maintain cargo-deny license checks passing on every phase (spec §7)
- [ ] Keep CI green (fmt, clippy, test, deny) after each crate lands
- [ ] RFC process followed for new physics models / major API changes (rfcs/000X-*.md, per spec §9)
- [ ] Golden test-data validation (test-data/golden) against V&V standards: NAFEMS/NASA TMR/ASTM D3039 (aerospace), NCAP/FMVSS/ISO 26262/UN GTR 20 (automotive), IMO SOLAS/DNV GL/Lloyd's Register (maritime), EN 14363/UIC 518/EN 13979 (rail), ECSS/NASA-STD-5001 (space) — per spec §8
- [ ] Keep README.md crate status table current as crates land (spec §12)
- [ ] Isolate any unavoidable Apache-only dependency behind an optional feature, documented per spec §7
- [ ] Track substrate dependencies (tpt-math, tpt-engineering, tpt-science, tpt-fem) as external workspace deps — confirm version compatibility each phase
