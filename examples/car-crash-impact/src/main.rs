// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! Car crash impact example.
//!
//! Simulates a deformable vehicle impacting a rigid barrier at `x = 0`. The
//! vehicle is modelled as a 1-D lumped-mass train (a chain of `N` masses
//! connected by linear springs) with a penalty contact against the
//! barrier. A simple central-difference integrator produces an
//! acceleration-vs-time pulse at the occupant compartment (the rear-most
//! mass), which is then fed to
//! [`tpt_tr_automotive::crash::CrashAnalyzer`] for occupant-injury metric
//! computation (peak acceleration, HIC15, intrusion, chest g, femur
//! load).
//!
//! Run with: `cargo run -p car-crash-impact --release`.

use tpt_tr_automotive::crash::{AccelPoint, BarrierType, CrashAnalyzer, CrashConfiguration};

/// Vehicle curb mass (kg). A typical mid-size sedan.
const VEHICLE_MASS: f64 = 1500.0;
/// Number of lumped masses in the deformable train.
const N_MASSES: usize = 12;
/// Effective occupant mass used for injury metrics (kg).
const OCCUPANT_MASS: f64 = 75.0;
/// Characteristic crush stiffness `k_c` (N/m) for the front crumple zone.
const CRUSH_STIFFNESS: f64 = 4.0e6;
/// Axial stiffness of each spring segment along the train (N/m).
const SEGMENT_STIFFNESS: f64 = 5.0e7;
/// Penalty stiffness against the rigid barrier (N/m). Tuned so the front
/// mass decelerates over ~50 ms (realistic crumple zone) without
/// triggering numerical instability at `dt = 1e-5 s`.
const BARRIER_PENALTY: f64 = 2.0e5;
/// Viscous damping at the barrier contact (Ns/m). Prevents endless
/// high-frequency bouncing of the front mass.
const BARRIER_DAMPING: f64 = 5.0e3;
/// Initial impact speed in the `-x` direction (m/s).  ~56 km/h. Stored
/// as a positive magnitude; the integrator negates it so the chain
/// travels toward the rigid barrier at `x = 0`.
const IMPACT_SPEED: f64 = 15.5;
/// Initial undeformed length of the vehicle (m).
const VEHICLE_LENGTH: f64 = 4.5;
/// Rest length of each spring segment (m).
const REST_SEGMENT_LENGTH: f64 = VEHICLE_LENGTH / (N_MASSES as f64);
/// Bulk density used to derive per-mass mass distribution (kg/m^3).
const DENSITY: f64 = 1500.0;
/// Time-step size (s).  CFL-ish: `dt < 2*sqrt(m/k)`.
const DT: f64 = 1.0e-5;
/// Total simulated impact duration (s).
const T_END: f64 = 0.15;

fn main() {
    let analyzer = CrashAnalyzer {
        barrier: BarrierType::Rigid,
        configuration: CrashConfiguration::Frontal,
        vehicle_mass_kg: VEHICLE_MASS,
        occupant_mass_kg: OCCUPANT_MASS,
        crush_stiffness: CRUSH_STIFFNESS,
    };

    let (accel_trace, intrusion) = simulate_train();

    let result = analyzer.simulate(&accel_trace);

    println!("=== Car Crash Impact ===");
    println!(
        "Vehicle model:    {} lumped masses, m_total = {:.1} kg",
        N_MASSES, VEHICLE_MASS
    );
    println!(
        "Impact speed:     {:.2} m/s ({} km/h)",
        IMPACT_SPEED,
        IMPACT_SPEED * 3.6
    );
    println!(
        "Sim duration:     {:.3} s ({} steps, dt = {:.2e} s)",
        T_END,
        accel_trace.len(),
        DT
    );
    println!();
    println!("--- Structural response ---");
    println!(
        "Peak acceleration:    {:>10.2} m/s^2  ({:>5.1} g)",
        result.peak_acceleration, result.chest_g
    );
    println!("Front intrusion:      {:>10.4} m", intrusion);
    println!();
    println!("--- Occupant injury metrics ---");
    println!("HIC15:                {:>10.2}", result.hic15);
    println!(
        "Chest deflection:     {:>10.2} g  (limit ~60 g)",
        result.chest_g
    );
    println!(
        "Femur load:           {:>10.2} kN (FMVSS 208 limit ~10 kN)",
        result.femur_load_kN
    );
    println!("Intrusion estimate:   {:>10.4} m", result.intrusion);
}

/// Run the 1-D lumped-mass crash simulation and return an acceleration
/// trace sampled at the occupant compartment, together with the maximum
/// front-barrier intrusion.
fn simulate_train() -> (Vec<AccelPoint>, f64) {
    let mass_per_node = VEHICLE_MASS / N_MASSES as f64;
    let _ = DENSITY;

    // Initial positions of the N masses. Mass 0 is at the front (x = 0);
    // the chain extends in the +x direction. All masses move in -x at the
    // impact speed.
    let mut x: [f64; N_MASSES] = std::array::from_fn(|i| i as f64 * REST_SEGMENT_LENGTH);
    let mut v = [-IMPACT_SPEED; N_MASSES];
    let mut a = [0.0_f64; N_MASSES];

    // Crash-pulse sampling: record occupant (last mass) acceleration
    // every step.
    let n_steps = (T_END / DT) as usize;
    let mut accel_trace = Vec::with_capacity(n_steps);
    let mut intrusion_max = 0.0_f64;

    for step in 0..n_steps {
        // ----- Compute spring + contact forces at current x -------------
        let mut f = [0.0_f64; N_MASSES];
        // Internal linear springs between adjacent masses.
        for i in 0..(N_MASSES - 1) {
            let current_len = x[i + 1] - x[i];
            let stretch = current_len - REST_SEGMENT_LENGTH;
            let fmag = SEGMENT_STIFFNESS * stretch;
            // Stretched spring pulls the two masses together: force on
            // mass i is +fmag in +x, on mass i+1 is -fmag in +x.
            f[i] += fmag;
            f[i + 1] -= fmag;
        }
        // Rigid barrier contact at x = 0: penalty when penetrating.
        if x[0] < 0.0 {
            let penetration = -x[0];
            f[0] += BARRIER_PENALTY * penetration;
            if v[0] < 0.0 {
                f[0] -= BARRIER_DAMPING * v[0];
            }
        }

        // ----- Acceleration --------------------------------------------
        for i in 0..N_MASSES {
            a[i] = f[i] / mass_per_node;
        }

        // ----- Semi-implicit (symplectic) Euler update ------------------
        // Stable for spring systems when `dt < 2*sqrt(m/k)`.
        for i in 0..N_MASSES {
            v[i] += DT * a[i];
            x[i] += DT * v[i];
        }

        // ----- Sampling -------------------------------------------------
        // Crash pulse = vehicle CG acceleration = (sum m_i a_i) / M.
        // Equivalent to total external force (contact) / M for this
        // closed chain.
        let t = step as f64 * DT;
        let cg_accel: f64 = f.iter().sum::<f64>() / VEHICLE_MASS;
        accel_trace.push(AccelPoint {
            time: t,
            acceleration: cg_accel,
        });

        // Track front-segment crush depth: how much the leading spring has
        // compressed relative to its rest length.
        let front_crush = (REST_SEGMENT_LENGTH - (x[1] - x[0])).max(0.0);
        if front_crush > intrusion_max {
            intrusion_max = front_crush;
        }
    }

    // Intrusion is reported as the maximum front-segment crush depth (how
    // much the leading spring has compressed relative to its rest length).
    (accel_trace, intrusion_max)
}
