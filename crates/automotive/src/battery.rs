// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//! EV battery thermal analysis.

use serde::{Deserialize, Serialize};

/// Cell thermal / electrical description.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatteryCell {
    /// Cell capacity (Ah).
    pub capacity_ah: f64,
    /// Internal resistance (Ω).
    pub internal_resistance: f64,
    /// Mass (kg).
    pub mass: f64,
    /// Specific heat capacity (J/(kg·K)).
    pub specific_heat: f64,
    /// Surface area available for cooling (m²).
    pub surface_area: f64,
    /// Heat transfer coefficient to coolant (W/(m²·K)).
    pub heat_transfer_coefficient: f64,
}

impl Default for BatteryCell {
    fn default() -> Self {
        Self {
            capacity_ah: 50.0,
            internal_resistance: 0.002,
            mass: 1.0,
            specific_heat: 1000.0,
            surface_area: 0.05,
            heat_transfer_coefficient: 200.0,
        }
    }
}

/// Battery pack geometry.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatteryPackLayout {
    /// Number of cells in series.
    pub series_cells: usize,
    /// Number of parallel strings.
    pub parallel_strings: usize,
    /// Initial (uniform) cell temperature (°C).
    pub initial_temperature_c: f64,
    /// Ambient temperature (°C).
    pub ambient_temperature_c: f64,
    /// Coolant inlet temperature (°C).
    pub coolant_temperature_c: f64,
}

impl Default for BatteryPackLayout {
    fn default() -> Self {
        Self {
            series_cells: 96,
            parallel_strings: 2,
            initial_temperature_c: 25.0,
            ambient_temperature_c: 25.0,
            coolant_temperature_c: 25.0,
        }
    }
}

/// Cooling system classification.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum CoolingSystem {
    /// Passive / forced air convection.
    AirCooled,
    /// Liquid glycol coolant jacket.
    LiquidCooled,
    /// Refrigerant direct evaporation.
    RefrigerantCooled,
    /// Phase-change material sandwich around cells.
    Pcm,
}

/// Result of a steady-state thermal simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatteryThermalResult {
    /// Per-cell steady-state temperatures (°C).
    pub cell_temperatures: Vec<f64>,
    /// Maximum cell temperature (°C).
    pub max_temperature: f64,
    /// Minimum cell temperature (°C).
    pub min_temperature: f64,
    /// Mean cell temperature (°C).
    pub mean_temperature: f64,
}

/// Result of a cell-to-cell thermal-runaway propagation simulation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct ThermalRunawayResult {
    /// Index of the cell that triggered runaway.
    pub trigger_cell: usize,
    /// Time to propagate to the farthest cell in the pack (s).
    pub propagation_time: f64,
    /// Per-cell runaway initiation times (s). `f64::INFINITY` if not triggered.
    pub initiation_times: Vec<f64>,
}

/// Result of a cooling-design optimisation.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct CoolingDesignResult {
    /// Recommended coolant inlet temperature (°C).
    pub coolant_temperature_c: f64,
    /// Maximum cell temperature at that coolant temperature (°C).
    pub max_cell_temperature_c: f64,
    /// Whether the design satisfies the supplied `t_max_limit_c`.
    pub feasible: bool,
}

/// Battery thermal analyzer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct BatteryThermalAnalyzer {
    pub cell: BatteryCell,
    pub layout: BatteryPackLayout,
    pub cooling: CoolingSystem,
}

impl BatteryThermalAnalyzer {
    pub fn new(cell: BatteryCell, layout: BatteryPackLayout, cooling: CoolingSystem) -> Self {
        Self {
            cell,
            layout,
            cooling,
        }
    }

    /// Steady-state 1D lumped-cell thermal model.
    ///
    /// `pack_current_a` is the per-string current. Total heat generation
    /// per cell is Q = I²·R (W). The steady-state balance for each cell
    /// is
    ///
    /// ```text
    /// T_cell - T_coolant = Q / (h * A)
    /// ```
    ///
    /// with `h` adjusted by the cooling system and ambient losses added
    /// for air-cooled packs.
    pub fn steady_state_thermal(&self, pack_current_a: f64) -> BatteryThermalResult {
        let total_cells = self.layout.series_cells * self.layout.parallel_strings.max(1);
        let h_eff = self.cooling_effective_htc();
        let q_per_cell_w = pack_current_a * pack_current_a * self.cell.internal_resistance
            / self.layout.parallel_strings.max(1) as f64;

        let delta_t_coolant = q_per_cell_w / (h_eff * self.cell.surface_area);
        let ambient_loss_factor: f64 = match self.cooling {
            CoolingSystem::AirCooled => 0.10, // additional ambient coupling
            _ => 0.0,
        };
        let amb_corr = ambient_loss_factor
            * (self.layout.ambient_temperature_c - self.layout.coolant_temperature_c);

        let t_cell = self.layout.coolant_temperature_c + delta_t_coolant + amb_corr;

        let cell_temperatures = vec![t_cell; total_cells];

        let max_t = t_cell;
        let min_t = t_cell;
        let mean_t = t_cell;

        BatteryThermalResult {
            cell_temperatures,
            max_temperature: max_t,
            min_temperature: min_t,
            mean_temperature: mean_t,
        }
    }

    /// Simulate cell-to-cell thermal runaway propagation.
    ///
    /// Each cell transitions from its current temperature to runaway when
    /// an Arrhenius-style heat release term pushes it past `t_trigger_c`.
    /// Once a cell runs away it dumps `q_runaway_w` into its neighbours,
    /// each of which absorbs heat proportional to a coupling coefficient
    /// `k_ij`. We integrate forward in time using a simple forward-Euler
    /// step until either every cell has triggered or `t_max_s` elapses.
    pub fn thermal_runaway_propagation(
        &self,
        trigger_cell: usize,
        t_trigger_c: f64,
        t_max_s: f64,
    ) -> ThermalRunawayResult {
        let total_cells = self.layout.series_cells * self.layout.parallel_strings.max(1);
        if trigger_cell >= total_cells {
            return ThermalRunawayResult {
                trigger_cell,
                propagation_time: 0.0,
                initiation_times: vec![f64::INFINITY; total_cells],
            };
        }

        let mut temps = vec![self.layout.initial_temperature_c; total_cells];
        let mut triggered = vec![false; total_cells];
        let mut initiation = vec![f64::INFINITY; total_cells];

        // Arrhenius heat release rate. Self-heating scales exponentially
        // once a cell crosses the trigger temperature.
        let r = 8.314_f64;
        let ea = 1.0e5; // J/mol
        let a_arr = 1.0e8; // 1/s
        let q_runaway_w = 800.0; // peak runaway power per cell.
        let k_couple = 0.6; // coupling factor from runaway neighbour.

        let dt = 0.05; // s
        let mut t = 0.0;
        let mut last_trigger = 0.0;

        triggered[trigger_cell] = true;
        initiation[trigger_cell] = 0.0;

        while t < t_max_s {
            let mut runaway_power = vec![0.0_f64; total_cells];

            for i in 0..total_cells {
                if !triggered[i] {
                    // Arrhenius self-heating once above trigger temperature.
                    let t_k = temps[i] + 273.15;
                    let rate = a_arr * (-ea / (r * t_k)).exp();
                    let self_heat = rate * 0.01; // tiny background heat (W).
                    let mut dq = self_heat;
                    for (j, &j_trig) in triggered.iter().enumerate() {
                        if j_trig && j != i {
                            let dist = (i as f64 - j as f64).abs();
                            dq += q_runaway_w * k_couple / (1.0 + dist);
                        }
                    }
                    let mut cell_t =
                        temps[i] + dq * dt / (self.cell.mass * self.cell.specific_heat);
                    // Also inject convective cooling from the loop (small).
                    let h_eff = self.cooling_effective_htc();
                    let q_cool = h_eff
                        * self.cell.surface_area
                        * (self.layout.coolant_temperature_c - temps[i]);
                    cell_t += q_cool * dt / (self.cell.mass * self.cell.specific_heat);
                    temps[i] = cell_t;

                    if cell_t >= t_trigger_c {
                        triggered[i] = true;
                        initiation[i] = t + dt;
                        last_trigger = t + dt;
                        runaway_power[i] = q_runaway_w;
                    }
                } else {
                    runaway_power[i] = q_runaway_w;
                }
            }
            t += dt;
            if triggered.iter().all(|&x| x) {
                break;
            }
        }

        ThermalRunawayResult {
            trigger_cell,
            propagation_time: last_trigger,
            initiation_times: initiation,
        }
    }

    /// Find a coolant inlet temperature that keeps `T_max` below
    /// `t_max_limit_c`, returning the coldest coolant that still meets
    /// the constraint (and the resulting cell temperature).
    ///
    /// Performs a bounded search on `T_coolant` between 0 °C and the
    /// supplied ambient temperature.
    pub fn cooling_design_optimization(
        &self,
        pack_current_a: f64,
        t_max_limit_c: f64,
    ) -> CoolingDesignResult {
        let mut lo = 0.0_f64;
        let mut hi = self.layout.ambient_temperature_c;
        let mut best_t = hi;
        let mut best_feasible = false;

        for _ in 0..40 {
            let mid = 0.5 * (lo + hi);
            let mut probe = self.layout.clone();
            probe.coolant_temperature_c = mid;
            let analyzer = BatteryThermalAnalyzer {
                cell: self.cell.clone(),
                layout: probe,
                cooling: self.cooling,
            };
            let r = analyzer.steady_state_thermal(pack_current_a);
            if r.max_temperature <= t_max_limit_c {
                best_t = mid;
                best_feasible = true;
                hi = mid;
            } else {
                lo = mid;
            }
        }

        let mut probe = self.layout.clone();
        probe.coolant_temperature_c = best_t;
        let analyzer = BatteryThermalAnalyzer {
            cell: self.cell.clone(),
            layout: probe,
            cooling: self.cooling,
        };
        let r = analyzer.steady_state_thermal(pack_current_a);

        CoolingDesignResult {
            coolant_temperature_c: best_t,
            max_cell_temperature_c: r.max_temperature,
            feasible: best_feasible,
        }
    }

    fn cooling_effective_htc(&self) -> f64 {
        let h_base = self.cell.heat_transfer_coefficient;
        match self.cooling {
            CoolingSystem::AirCooled => h_base * 0.3,
            CoolingSystem::LiquidCooled => h_base * 1.0,
            CoolingSystem::RefrigerantCooled => h_base * 2.5,
            CoolingSystem::Pcm => h_base * 0.8,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn steady_state_with_zero_current_matches_coolant() {
        let analyzer = BatteryThermalAnalyzer::new(
            BatteryCell::default(),
            BatteryPackLayout::default(),
            CoolingSystem::LiquidCooled,
        );
        let r = analyzer.steady_state_thermal(0.0);
        assert!((r.max_temperature - 25.0).abs() < 1e-9);
    }

    #[test]
    fn steady_state_increases_with_current() {
        let analyzer = BatteryThermalAnalyzer::new(
            BatteryCell::default(),
            BatteryPackLayout::default(),
            CoolingSystem::LiquidCooled,
        );
        let r_low = analyzer.steady_state_thermal(50.0);
        let r_high = analyzer.steady_state_thermal(200.0);
        assert!(r_high.max_temperature > r_low.max_temperature);
    }

    #[test]
    fn optimization_keeps_max_below_limit() {
        let analyzer = BatteryThermalAnalyzer::new(
            BatteryCell::default(),
            BatteryPackLayout::default(),
            CoolingSystem::LiquidCooled,
        );
        let r = analyzer.cooling_design_optimization(200.0, 40.0);
        assert!(r.feasible);
        assert!(r.max_cell_temperature_c <= 40.0 + 1e-6);
    }

    #[test]
    fn propagation_runs_to_completion_or_timeout() {
        let analyzer = BatteryThermalAnalyzer::new(
            BatteryCell::default(),
            BatteryPackLayout {
                series_cells: 4,
                parallel_strings: 1,
                initial_temperature_c: 25.0,
                ambient_temperature_c: 25.0,
                coolant_temperature_c: 25.0,
            },
            CoolingSystem::LiquidCooled,
        );
        let r = analyzer.thermal_runaway_propagation(0, 200.0, 60.0);
        // propagation_time should be finite and within the simulation window.
        assert!(r.propagation_time.is_finite());
        assert!(r.propagation_time <= 60.0);
    }
}
