// SPDX-License-Identifier: MIT OR Apache-2.0
// Copyright (c) 2026 TPT Solutions
//
// Composite wing panel aeroelastic flutter analysis.
//
// 1. Build a [0/45/-45/90]s carbon/epoxy laminate and compute its ABD
//    stiffness matrix via classical laminate theory.
// 2. Map the laminate stiffnesses onto a representative thin-walled
//    wing-box section to obtain equivalent 2-DOF pitch-plunge
//    stiffnesses (k_h, k_alpha).
// 3. Run a V-g flutter analysis and report the flutter speed.

use tpt_tr_aerospace::aero_elasticity::{AeroelasticAnalyzer, Airfoil2Dof};
use tpt_tr_aerospace::composites::{
    CompositeAnalyzer, CompositeLaminate, MaterialId, Ply, PlyMaterial,
};

/// Number of plies in each repeated sub-stack of the laminate.
/// 4 sub-stacks of [0/45/-45/90] gives 16 plies total — a realistic
/// thin-skinned wing cover thickness.
const SUB_STACKS: usize = 4;
const PLY_THICKNESS: f64 = 0.125e-3;

/// Wing-box geometry (m).
const CHORD: f64 = 1.0; // chord length c
const SPAN: f64 = 5.0; // semi-span (used to derive per-span values)

fn main() {
    // T300/5208 carbon-epoxy (Daniel & Ishai).
    let materials = vec![(
        MaterialId(1),
        PlyMaterial {
            e1: 132.5e9,
            e2: 10.8e9,
            nu12: 0.24,
            g12: 5.7e9,
            xt: 1500.0e6,
            xc: 1500.0e6,
            yt: 40.0e6,
            yc: 246.0e6,
            s12: 68.0e6,
        },
    )];

    // [0/45/-45/90]s laminate, stacked SUB_STACKS times for a
    // representative wing-cover thickness.
    let sub = [0.0_f64, 45.0, -45.0, 90.0];
    let mut plies = Vec::new();
    for _ in 0..SUB_STACKS {
        for &theta in &sub {
            plies.push(Ply::new(MaterialId(1), theta, PLY_THICKNESS));
        }
        for &theta in sub.iter().rev() {
            plies.push(Ply::new(MaterialId(1), theta, PLY_THICKNESS));
        }
    }
    let laminate = CompositeLaminate::new(plies);
    let total_t = laminate.total_thickness();

    let abd = CompositeAnalyzer::new().classical_laminate_theory(&laminate, &materials);
    let a11 = abd.a[0][0];
    let d11 = abd.d[0][0];
    let d22 = abd.d[1][1];
    let d12 = abd.d[0][1];
    let d66 = abd.d[2][2];

    // Effective chordwise Young's modulus Ex = A11 / t (Pa).
    let ex = a11 / total_t;
    // Effective bending modulus about the EA (vertical bending axis):
    //   E_flex ≈ 12 * D11 / t^3
    let e_flex = 12.0 * d11 / (total_t * total_t * total_t);
    // Effective in-plane shear modulus G = A66 / t (Pa).
    let g_eff = abd.a[2][2] / total_t;

    // Torsional stiffness of the thin-walled box: using the
    // Bredt-Batho formula for a single-cell rectangular section,
    //     GJ = 4 A^2 G t / s      (closed thin wall)
    // where A = c * h (enclosed area), s = 2(c + h) (perimeter).
    let h_box = 0.15; // box height (m)
    let enclosed_area = CHORD * h_box;
    let perimeter = 2.0 * (CHORD + h_box);
    // Effective shear modulus of the laminate skin is the laminate
    // G12 scaled by the skin thickness.
    let gj_box = 4.0 * enclosed_area * enclosed_area * g_eff * total_t / perimeter;

    // Vertical-bending second moment of area for the thin-walled
    // wing box (per unit span): dominated by the two webs,
    //     I_vertical ≈ 2 · (h_box/2)^2 · t_web
    // We lump both skins into the same thickness and approximate
    //     I_vertical ≈ h_box^2 · t / 2
    let i_vertical = h_box * h_box * total_t / 2.0;

    // For the 2-DOF pitch-plunge section model we map the
    // laminate-derived section stiffnesses onto a cantilever wing of
    // length SPAN, giving tip-effective spring constants:
    //     k_h     = 3·EI / L^3     (plunge spring at tip, N/m)
    //     k_alpha = GJ / L          (torsional spring at tip, N·m/rad)
    // This is the standard "section model" idealisation used in
    // binary aeroelastic analysis (Bisplinghoff, Ashley & Halfman).
    let k_h = 3.0 * e_flex * i_vertical / (SPAN * SPAN * SPAN);
    let k_alpha = gj_box / SPAN;

    // Mass per unit span: skin areal density (carbon/epoxy ~1.6 g/cc
    // × 4 mm thick ≈ 6.4 kg/m^2 per skin) plus a representative
    // interior mass (fuel, structure) lumped at the elastic axis.
    let rho_material: f64 = 1600.0;
    let skin_areal_density = rho_material * total_t;
    let interior_loading: f64 = 15.0; // kg/m extra (ribs, fuel, etc.)
    let m_per_span = 2.0 * skin_areal_density * CHORD + interior_loading;

    // Pitch inertia per unit span about the elastic axis (assumed
    // halfway between the skins, at mid-chord).
    let i_alpha_per_span =
        (1.0 / 12.0) * (skin_areal_density * CHORD) * (CHORD * CHORD + h_box * h_box) * 2.0
            + interior_loading * (CHORD * CHORD) / 12.0;

    // The 2-DOF section model uses total section values per span
    // (so the dynamic-pressure scaling matches a single strip of
    // semi-span length). With b = c/2 (semi-chord) and V the
    // freestream, k_h/k_alpha are already in the right units.
    let cfg = Airfoil2Dof {
        k_h,
        k_alpha,
        m: m_per_span,
        i_alpha: i_alpha_per_span,
        a: -0.2, // AC behind EA -> pitch-rate damping
        x_cg: 0.05,
        b: CHORD / 2.0, // semi-chord 0.5 m
        rho: 1.225,
        zeta_h: 0.02,
        zeta_alpha: 0.02,
    };

    let analyzer = AeroelasticAnalyzer::new();
    let cl_alpha = 2.0 * std::f64::consts::PI;
    let cm_alpha = 0.5;

    let flutter = analyzer.flutter_analysis(&cfg, cl_alpha, cm_alpha);

    println!(
        "[0/45/-45/90]s x{SUB_STACKS} laminate (T300/5208, ply t = {:.3} mm, total t = {:.3} mm):",
        PLY_THICKNESS * 1e3,
        total_t * 1e3
    );
    println!("  A11 = {a11:.4e} N/m");
    println!("  D11 = {d11:.4e} N·m");
    println!("  D22 = {d22:.4e} N·m");
    println!("  D12 = {d12:.4e} N·m");
    println!("  D66 = {d66:.4e} N·m");
    println!("  Ex      = {ex:.4e} Pa (chordwise)");
    println!("  E_flex  = {e_flex:.4e} Pa (bending)");
    println!("  G_eff   = {g_eff:.4e} Pa");
    println!(
        "Wing box (chord = {CHORD:.2} m, box height = {h_box:.2} m, total skin t = {tskin:.3} mm)",
        tskin = total_t * 1e3
    );
    println!("  k_h     = {k_h:.4e} N/m");
    println!("  k_alpha = {k_alpha:.4e} N·m/rad");
    println!("  m       = {m_per_span:.4e} kg/m");
    println!("  I_alpha = {i_alpha_per_span:.4e} kg·m");
    println!("Flutter analysis (V-g, 2-DOF pitch-plunge, quasi-steady Theodorsen):");
    println!("  flutter speed       = {:.3} m/s", flutter.flutter_speed);
    println!(
        "  flutter frequency   = {:.3} rad/s",
        flutter.flutter_frequency
    );
    println!("  dynamic pressure    = {:.3} Pa", flutter.dynamic_pressure);
    println!("  mode shape (h/a)    = {:.4}", flutter.mode_shape);
}
