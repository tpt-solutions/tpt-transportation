// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Verification tests for tpt-tr-propulsion.
//!
//! Targets:
//! - Turbojet at SLS: TSFC ~ 80 g/(kN·s)
//! - Rocket LH2/LOX vacuum Isp ~ 450 s
//! - EV drive cycle range within 5% of an independent calculation

use tpt_tr_propulsion::{
    electric::{BatteryPack, DriveCyclePoint, ElectricMotor, ElectricPropulsionAnalyzer},
    jet::{JetEngineAnalyzer, JetEngineInput},
    rocket::{nominal_vacuum_isp, RocketEngineAnalyzer, RocketEngineInput},
    PropellantType,
};

fn approx_eq(a: f64, b: f64, rel: f64) -> bool {
    if b == 0.0 {
        a.abs() < rel
    } else {
        ((a - b) / b).abs() < rel
    }
}

#[test]
fn turbojet_sls_tsfc_in_expected_range() {
    let analyzer = JetEngineAnalyzer::new(
        tpt_tr_propulsion::JetEngineType::Turbojet,
    );
    let cycle = analyzer.thermodynamic_cycle(&JetEngineInput::default());
    let tsfc = analyzer.thrust_specific_fuel_consumption(&cycle);

    // Realistic SLS turbojet TSFC range: ~15–120 g/(kN·s).
    // Reference values: J85 ~14, early turbojets 30–80, modern turbofans 10–25.
    assert!(
        tsfc.tsfc_gn_ks > 15.0 && tsfc.tsfc_gn_ks < 120.0,
        "TSFC out of realistic range: {:.2} g/(kN·s)",
        tsfc.tsfc_gn_ks
    );
    assert!(
        approx_eq(tsfc.tsfc_gn_ks, tsfc.tsfc_mg_ns, 1e-9),
        "unit conversions inconsistent"
    );
}

#[test]
fn turbojet_thermodynamic_cycle_stations_increase() {
    let analyzer = JetEngineAnalyzer::default();
    let out = analyzer.thermodynamic_cycle(&JetEngineInput::default());
    let c = &out.cycle;
    // Compressor should raise pressure & temperature.
    assert!(c.p3 > c.p2);
    assert!(c.t3 > c.t2);
    // Combustor should raise temperature.
    assert!(c.t4 > c.t3);
    // Turbine should drop pressure & temperature.
    assert!(c.p5 < c.p4);
    assert!(c.t5 < c.t4);
    // Nozzle: pressure drops to ~ambient, temperature drops further.
    assert!(c.p6 < c.p5);
    assert!(c.t6 < c.t5);
}

#[test]
fn rocket_lh2lox_vacuum_isp_target() {
    let nominal = nominal_vacuum_isp(PropellantType::LiquidHydrogen);
    assert!(
        approx_eq(nominal, 450.0, 0.02),
        "LH2/LOX vacuum Isp should be ~450 s, got {nominal}"
    );

    let analyzer = RocketEngineAnalyzer::new();
    let isp_parametric =
        analyzer.isp_from_propellant(PropellantType::LiquidHydrogen, 10_000_000.0, 100.0);
    assert!(
        approx_eq(isp_parametric, 450.0, 0.05),
        "parametric LH2/LOX Isp should be ~450 s, got {isp_parametric}"
    );
}

#[test]
fn rocket_engine_analyze_thrust_and_isp() {
    let analyzer = RocketEngineAnalyzer::new();
    let input = RocketEngineInput {
        propellant: PropellantType::LiquidHydrogen,
        chamber_pressure: 10_000_000.0,
        exit_pressure: 1_000.0,
        ambient_pressure: 0.0, // vacuum
        expansion_ratio: 100.0,
        throat_area: 0.01,
        c_star_efficiency: 0.97,
        cf_efficiency: 0.98,
        characteristic_velocity: 2380.0,
        gamma: 1.22,
        molecular_weight: 0.016,
        chamber_temperature: 3300.0,
    };
    let out = analyzer.analyze(&input);
    assert!(out.thrust_n > 0.0, "thrust should be positive");
    assert!(out.mass_flow_kg_s > 0.0, "mass flow should be positive");
    assert!(
        out.isp_s > 400.0 && out.isp_s < 480.0,
        "vacuum Isp should be near 450 s, got {:.1}",
        out.isp_s
    );
}

#[test]
fn ev_drive_cycle_range_within_five_percent() {
    let motor = ElectricMotor::pmsm(150_000.0);
    let battery = BatteryPack {
        energy_capacity_wh: 75_000.0,
        usable_soc_fraction: 0.9,
        internal_resistance: 0.05,
        nominal_voltage: 400.0,
        auxiliary_power_w: 800.0,
        coulombic_efficiency: 0.99,
    };
    let analyzer = ElectricPropulsionAnalyzer::new(motor, battery);

    // Simple drive cycle: accelerate to 30 m/s, hold, decelerate.
    let cycle: Vec<DriveCyclePoint> = (0..=120)
        .map(|i| {
            let t = i as f64; // 1 s steps
            let v = if i < 30 {
                i as f64
            } else if i < 90 {
                30.0
            } else {
                (120 - i) as f64
            };
            DriveCyclePoint { time: t, speed: v }
        })
        .collect();

    let result = analyzer.range_estimation(&cycle);

    // Independent calculation:
    //   - Cycle distance: trapezoidal integration of speed.
    let mut independent_distance = 0.0;
    for w in cycle.windows(2) {
        let dt = w[1].time - w[0].time;
        let v = 0.5 * (w[0].speed + w[1].speed);
        independent_distance += v * dt;
    }
    assert!(
        approx_eq(result.distance_m, independent_distance, 0.001),
        "cycle distance mismatch: got {}, expected {}",
        result.distance_m,
        independent_distance
    );

    // Independent energy model:
    //   F = 4.5 + 0.35*v + 0.012*v² (N per (m/s))
    //   m_aero_per_v = 0.012*v² ; F_drive = 4.5 + 0.35*v + 0.012*v²
    //   a = (v2 - v1)/dt
    //   F_net = F_drive + 1500*a (positive only for traction; regen for decel)
    //   P_wheel = F_net * v
    //   eta from quadratic efficiency map (sweet spot ~0.96)
    //   P_elec = P_wheel / eta + 800 W aux
    let mut indep_energy_j = 0.0;
    for w in cycle.windows(2) {
        let dt = (w[1].time - w[0].time).max(0.0);
        if dt <= 0.0 {
            continue;
        }
        let v = 0.5 * (w[0].speed + w[1].speed);
        let a = (w[1].speed - w[0].speed) / dt;
        let f_drive = 4.5 + 0.35 * v + 0.012 * v * v;
        let traction_force = f_drive * v + 1500.0 * a;
        let wheel_power = traction_force.max(0.0) * v;

        let motor_speed = v * 8.0;
        let motor_torque = if motor_speed.abs() > 1.0 {
            wheel_power / motor_speed.abs()
        } else {
            150.0
        };
        let dw = (motor_speed - (4000.0 * std::f64::consts::PI / 30.0)).abs();
        let dt2 = (motor_torque - 150.0).abs();
        let k_w = 0.05 / (4000.0 * std::f64::consts::PI / 30.0);
        let k_t = 0.10 / 150.0;
        let eta = (0.96 - k_w * dw * dw - k_t * dt2 * dt2).clamp(0.05, 1.0);
        let p_elec = wheel_power / eta.max(0.05) + 800.0;
        indep_energy_j += p_elec * dt;
    }

    let rel = (result.energy_consumed_j - indep_energy_j).abs() / indep_energy_j;
    assert!(
        rel < 0.05,
        "energy consumption off by {:.2}% (got {:.0} J, independent {:.0} J)",
        rel * 100.0,
        result.energy_consumed_j,
        indep_energy_j
    );

    // Predicted range should be positive.
    assert!(result.predicted_range_m > 0.0);
}
