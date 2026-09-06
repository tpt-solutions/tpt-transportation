// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//
// 1D EV battery cell thermal stack under a 4C discharge with liquid cooling.
//
// We model a 96s2p pouch-cell pack (96 series cells x 2 parallel strings).
// At 4C the per-string current is 4 * 50 Ah = 200 A. With 2 parallel
// strings the per-cell current is 100 A, so I^2*R heating in each cell
// is I_cell^2 * R_cell = 100^2 * 0.002 = 20 W.
//
// The battery crate's `steady_state_thermal` lumped-cell model returns
// the cell temperature given the effective heat-transfer coefficient of
// the cooling system. We then run a thermal-runaway propagation
// simulation from the worst-case (hottest) cell to confirm that with
// adequate coolant flow no cell crosses the runaway trigger
// temperature.

use tpt_tr_automotive::battery::{
    BatteryCell, BatteryPackLayout, BatteryThermalAnalyzer, CoolingSystem,
};

fn main() {
    let cell = BatteryCell {
        capacity_ah: 50.0,
        internal_resistance: 0.002,
        mass: 1.0,
        specific_heat: 1000.0,
        surface_area: 0.05,
        heat_transfer_coefficient: 200.0,
    };

    let layout = BatteryPackLayout {
        series_cells: 96,
        parallel_strings: 2,
        initial_temperature_c: 25.0,
        ambient_temperature_c: 25.0,
        coolant_temperature_c: 25.0,
    };

    let analyzer =
        BatteryThermalAnalyzer::new(cell.clone(), layout.clone(), CoolingSystem::LiquidCooled);

    // 4C discharge: per-string current.
    let c_rate = 4.0_f64;
    let pack_current_a = c_rate * cell.capacity_ah;
    println!("=== EV battery 1D thermal stack ===");
    println!("Discharge rate:        {c_rate:.1}C");
    println!("Pack current:          {pack_current_a:.1} A ({pack_current_a:.1} A per string)");
    println!("Cooling system:        {:?}", analyzer.cooling);
    println!(
        "Pack:                  {}s{}p ({} cells total)",
        layout.series_cells,
        layout.parallel_strings,
        layout.series_cells * layout.parallel_strings
    );

    // Steady-state peak cell temperature.
    let ss = analyzer.steady_state_thermal(pack_current_a);
    println!("\n--- Steady-state thermal ---");
    println!(
        "Per-cell heat gen:     {:.2} W",
        pack_current_a.powi(2) * cell.internal_resistance / layout.parallel_strings.max(1) as f64
    );
    println!("Peak cell temperature: {:.2} °C", ss.max_temperature);
    println!("Mean cell temperature: {:.2} °C", ss.mean_temperature);

    // Thermal-runaway propagation: trigger the hottest cell. With proper
    // liquid cooling, the cell stack should stay well below the trigger
    // temperature so no neighbour should runaway.
    let t_trigger_c = 150.0_f64;
    let t_max_s = 60.0_f64;
    let runaway = analyzer.thermal_runaway_propagation(0, t_trigger_c, t_max_s);

    let n_triggered = runaway
        .initiation_times
        .iter()
        .filter(|&&t| t.is_finite())
        .count();

    println!("\n--- Runaway propagation from cell 0 ---");
    println!("Trigger temperature:   {t_trigger_c:.1} °C");
    println!("Simulation window:     {t_max_s:.1} s");
    println!(
        "Cells that runaway:    {n_triggered} / {}",
        runaway.initiation_times.len()
    );
    println!("Propagation time:      {:.3} s", runaway.propagation_time);

    let propagation_occurred = n_triggered > 1;
    if propagation_occurred {
        println!("\nOutcome: THERMAL RUNAWAY PROPAGATED across the stack.");
    } else {
        println!("\nOutcome: NO thermal runaway propagation -- coolant is adequate.");
    }

    println!("\nPeak cell temperature: {:.2} °C", ss.max_temperature);
    println!(
        "Runaway propagation:   {}",
        if propagation_occurred {
            "OCCURRED"
        } else {
            "PREVENTED"
        }
    );
}
