// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Hertzian wheel/rail contact patch and Kalker's linear creep forces.
//!
//! Representative freight wheelset:
//!   * axle load 170 kN (85 kN per wheel)
//!   * wheel tread radius 0.46 m
//!   * rail head radius 0.30 m
//!   * standard R260 / UIC S1002 steel (E = 2.06e11 Pa, nu = 0.28)
//!
//! Computes the Hertzian contact-patch semi-axes, peak pressure, and
//! the Kalker creep forces for representative small but non-zero
//! creepages (free-rolling wheelset on a tangent track, with a
//! moderate lateral creep from hunting motion and a small spin from
//! the wheel conicity at a yaw).
//!
//! Run with: `cargo run -p train-wheel-rail-contact --release`.

use tpt_tr_rail::contact::{ContactModel, Wheel, WheelRailContact};

const AXLE_LOAD_N: f64 = 170_000.0;
const WHEEL_RADIUS_M: f64 = 0.46;
const RAIL_HEAD_RADIUS_M: f64 = 0.30;
const HARDNESS_PA: f64 = 4.0e9;

const NU_X: f64 = 1.0e-4;
const NU_Y: f64 = 5.0e-4;
const NU_SPIN: f64 = 1.0e-3;

fn main() {
    let wheel_load_n = AXLE_LOAD_N / 2.0;
    let wheel = Wheel {
        diameter: 2.0 * WHEEL_RADIUS_M,
        profile_radius: WHEEL_RADIUS_M,
        youngs_modulus: 2.06e11,
        poisson: 0.28,
    };
    let contact = WheelRailContact::with_parameters(
        wheel,
        RAIL_HEAD_RADIUS_M,
        wheel_load_n,
        ContactModel::Kalker,
        HARDNESS_PA,
    )
    .expect("contact");

    let geom = contact.contact_geometry().expect("geometry");
    let creep = contact.creep_forces(NU_X, NU_Y, NU_SPIN).expect("creep");

    println!("Wheel/rail contact analysis (freight wheelset)");
    println!(
        "  Axle load:        {:>7.1} kN  (per wheel: {:>6.1} kN)",
        AXLE_LOAD_N / 1000.0,
        wheel_load_n / 1000.0
    );
    println!("  Wheel radius:     {:>7.3} m", WHEEL_RADIUS_M);
    println!("  Rail-head radius: {:>7.3} m", RAIL_HEAD_RADIUS_M);
    println!();
    println!("Hertzian contact patch:");
    println!("  semi-axis a:  {:>10.4} mm", geom.a * 1.0e3);
    println!("  semi-axis b:  {:>10.4} mm", geom.b * 1.0e3);
    println!("  area:         {:>10.4} mm^2", geom.area * 1.0e6);
    println!("  peak pressure {:>10.2} MPa", geom.p_max / 1.0e6);
    println!();
    println!("Kalker creep forces (nu_x={NU_X:.0e}, nu_y={NU_Y:.0e}, nu_spin={NU_SPIN:.0e}):");
    println!(
        "  F_x (longitudinal): {:>9.3} kN",
        creep.longitudinal_force_n / 1000.0
    );
    println!(
        "  F_y (lateral):      {:>9.3} kN",
        creep.lateral_force_n / 1000.0
    );
    println!(
        "  M_z (spin moment):  {:>9.3} kN.m",
        creep.spin_moment_nm / 1000.0
    );

    assert!(geom.a > 0.0 && geom.b > 0.0, "non-zero contact patch");
    assert!(geom.p_max > 0.0, "non-zero peak pressure");
    assert!(geom.p_max.is_finite(), "finite peak pressure");
    assert!(creep.longitudinal_force_n.is_finite());
    assert!(creep.lateral_force_n.is_finite());
    println!("OK: wheel/rail contact analysis complete.");
}
