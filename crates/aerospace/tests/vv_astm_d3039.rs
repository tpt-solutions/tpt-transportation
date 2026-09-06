// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions

//! Verification & Validation tests for the composites CLT solver.
//!
//! Reference: ASTM D3039/D3039M-17 uniaxial tension of a [0/90]_s
//! E-glass/epoxy laminate. Data loaded from
//! `test-data/golden/astm/d3039-quasi-isotropic.toml`.

use tpt_tr_aerospace::composites::{
    CompositeAnalyzer, CompositeLaminate, MaterialId, Ply, PlyMaterial,
};
use tpt_tr_core::{assert_close, GoldenCase};

#[test]
fn astm_d3039_quasi_isotropic_tension() {
    let case = GoldenCase::load("astm", "d3039-quasi-isotropic");
    let e1 = case.input_f64("E1_pa");
    let nu12 = case.input_f64("nu12");
    let ply_t = case.input_f64("ply_thickness_m");
    let plies_deg = case.input_array_f64("plies");

    let mat_id = MaterialId(0);
    let mat = PlyMaterial {
        e1,
        e2: case.input_f64("E2_pa"),
        nu12,
        g12: case.input_f64("G12_pa"),
        xt: 1.0e9,
        xc: 1.0e9,
        yt: 1.0e9,
        yc: 1.0e9,
        s12: 1.0e8,
    };
    let materials = vec![(mat_id, mat)];

    let plies: Vec<Ply> = plies_deg
        .iter()
        .map(|&theta| Ply::new(mat_id, theta, ply_t))
        .collect();
    let laminate = CompositeLaminate::new(plies);
    let total_t = laminate.total_thickness();

    let abd = CompositeAnalyzer::new().classical_laminate_theory(&laminate, &materials);
    let a11 = abd.a[0][0];

    let target_stress_x_pa = 1.0e8;
    let n_required = [target_stress_x_pa * total_t, 0.0, 0.0];
    let result = CompositeAnalyzer::new().solve_under_load(&laminate, &materials, n_required);

    let actual_ex = target_stress_x_pa / result.mid_plane_strains[0];
    let ref_ex = case.ref_f64("effective_modulus_x_pa");
    assert_close(
        ref_ex,
        actual_ex,
        case.meta.tolerance,
        "effective_modulus_x",
    );

    assert!((a11 - ref_ex * total_t).abs() / (ref_ex * total_t) <= case.meta.tolerance);

    let sigma_0 = result
        .ply_stresses
        .iter()
        .find(|s| s.ply_index == 0)
        .map(|s| s.sigma_11)
        .unwrap_or(0.0);
    let ref_sigma_0 = case.ref_f64("sigma_x_0deg_ply_pa");
    assert_close(
        ref_sigma_0,
        sigma_0,
        case.meta.tolerance,
        "sigma_x_0deg_ply",
    );
}
