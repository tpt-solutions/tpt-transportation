// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Steady-state thermal balance for a 1U CubeSat in LEO.
//!
//! Body: 0.1 m × 0.1 m × 0.1 m cube, surface solar absorptivity
//! α = 0.3, IR emissivity ε = 0.8, internal dissipation 1 W. The
//! effective radiating area is the total cube surface (6 × 0.01 m²)
//! and the view factor is 1.0 for the hot (sunlit) case and the
//! eclipse case only retains albedo + Earth IR.
//!
//! The LEO eclipse fraction is computed for a 400 km circular orbit
//! (semi-major axis = R_Earth + 400 km) using a cylindrical Earth
//! shadow model.
//!
//! Run with: `cargo run -p satellite-thermal-vacuum --release`.

use tpt_tr_space::orbital::R_EARTH_KM;
use tpt_tr_space::thermal::{
    SpaceThermalAnalyzer, ThermalBalance, ThermalEnvironment, EARTH_ALBEDO, EARTH_IR_FLUX_W_M2,
    SOLAR_CONSTANT_W_M2,
};

const EDGE_M: f64 = 0.1;
const ALPHA: f64 = 0.3;
const EPSILON: f64 = 0.8;
const Q_INTERNAL_W: f64 = 1.0;
const ORBIT_ALT_KM: f64 = 400.0;
const VIEW_FACTOR: f64 = 1.0;

fn total_area_m2() -> f64 {
    6.0 * EDGE_M * EDGE_M
}

fn env_sunlit() -> ThermalEnvironment {
    ThermalEnvironment::leo()
}

fn env_eclipse() -> ThermalEnvironment {
    ThermalEnvironment {
        solar_w_m2: 0.0,
        albedo_w_m2: SOLAR_CONSTANT_W_M2 * EARTH_ALBEDO,
        planetary_ir_w_m2: EARTH_IR_FLUX_W_M2,
    }
}

fn main() {
    let analyzer = SpaceThermalAnalyzer::new();
    let a = ORBIT_ALT_KM;
    let sma_km = R_EARTH_KM + a;
    let eclipse = analyzer
        .eclipse_analysis(sma_km, R_EARTH_KM)
        .expect("eclipse");

    let balance = ThermalBalance {
        absorptivity: ALPHA,
        emissivity: EPSILON,
        area_m2: total_area_m2(),
        internal_power_w: Q_INTERNAL_W,
        view_factor: VIEW_FACTOR,
        stefan_boltzmann: tpt_tr_space::thermal::STEFAN_BOLTZMANN,
    };

    let hot = analyzer
        .steady_state_temperature(&balance, &env_sunlit())
        .expect("hot");
    let cold = analyzer
        .steady_state_temperature(&balance, &env_eclipse())
        .expect("cold");

    println!("1U CubeSat thermal analysis (LEO, {} km orbit)", a);
    println!(
        "  Body:    {EDGE_M:.2} m cube, A_rad = {:.4} m^2",
        total_area_m2()
    );
    println!("  Alpha:   {ALPHA:.2}");
    println!("  Epsilon: {EPSILON:.2}");
    println!("  Q_int:   {Q_INTERNAL_W:.2} W");
    println!();
    println!("Orbit (R_Earth = {:.1} km):", R_EARTH_KM);
    println!("  semi-major axis:   {:.1} km", sma_km);
    println!(
        "  period:            {:.1} s = {:.2} min",
        eclipse.period_s,
        eclipse.period_s / 60.0
    );
    println!(
        "  eclipse fraction:  {:.4} ({:.2}%)",
        eclipse.eclipse_fraction,
        eclipse.eclipse_fraction * 100.0
    );
    println!("  eclipse duration:  {:.1} s", eclipse.eclipse_duration_s);
    println!();
    println!("Steady-state equilibrium temperatures:");
    println!(
        "  T_hot   (sunlit,  full env):  {:>7.2} K = {:>6.2} °C",
        hot.equilibrium_temperature_k,
        hot.equilibrium_temperature_k - 273.15
    );
    println!(
        "  T_cold  (eclipse, no direct): {:>7.2} K = {:>6.2} °C",
        cold.equilibrium_temperature_k,
        cold.equilibrium_temperature_k - 273.15
    );
    println!(
        "  Delta T:                       {:>7.2} K",
        (hot.equilibrium_temperature_k - cold.equilibrium_temperature_k).abs()
    );
    println!();
    println!("Power balance (sunlit):");
    println!("  Q_absorbed = {:>7.4} W", hot.absorbed_power_w);
    println!("  Q_rejected = {:>7.4} W", hot.rejected_power_w);
    println!("Power balance (eclipse):");
    println!("  Q_absorbed = {:>7.4} W", cold.absorbed_power_w);
    println!("  Q_rejected = {:>7.4} W", cold.rejected_power_w);

    assert!(hot.equilibrium_temperature_k > cold.equilibrium_temperature_k);
    assert!(hot.equilibrium_temperature_k > 0.0 && hot.equilibrium_temperature_k.is_finite());
    assert!(cold.equilibrium_temperature_k > 0.0 && cold.equilibrium_temperature_k.is_finite());
    assert!(eclipse.eclipse_fraction > 0.0 && eclipse.eclipse_fraction < 0.5);
    println!("OK: 1U CubeSat thermal-vacuum analysis complete.");
}
