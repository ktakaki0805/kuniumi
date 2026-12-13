//! Tests of the sea ice's thickness in the two layers (ticket M4-70; the
//! sea surface's module documentation, "The ice's thickness").
//!
//! Reference values are closed forms worked out in the tests: the 2 × 2
//! backward-Euler system of a cell and its air with the conduction through
//! the ice (Wagner & Eisenman 2015, eq. 8), a melting surface held at
//! `T_fz` and its melt (their eq. 9), the advected heat into a frozen cell,
//! and the enthalpy of the consistent state; Wagner & Eisenman's Table 1
//! for the constants.
#![allow(clippy::disallowed_methods)]

use kuniumi_world::PlanetParams;

use super::super::ice::Ice;
use super::super::{SeaSurfaceModel, SeaSurfaceParams};
use super::tests::{
    check_frozen_substep, entries, mixed, no_upwelling, sea_of, small_planet_with, world_of,
};
use crate::stages::climate::energy_balance::{
    self, EnergyBalanceParams, MAX_YEARS, PERIODIC_TOLERANCE_K, SUBSTEPS_PER_MONTH, Seasons,
};
use crate::stages::climate::insolation::MONTHS;

/// The sea surface's parameters `sea` with the ice's thickness of Wagner &
/// Eisenman (2015), `k_i` = 2 W m⁻¹ K⁻¹.
fn thick(sea: SeaSurfaceParams) -> SeaSurfaceParams {
    SeaSurfaceParams {
        sea_ice_conductivity_w_m_k: SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K,
        ..sea
    }
}

/// `C_ml` of the energy balance's parameters `p` (J m⁻² K⁻¹).
fn mixed_capacity(p: &EnergyBalanceParams) -> f64 {
    p.ocean_heat_capacity_j_m2_k - p.land_heat_capacity_j_m2_k
}

/// `H_o(T)` by hand (J/m²): the surface node's enthalpy of `p`.
fn surface_enthalpy(p: &EnergyBalanceParams, t: f64) -> f64 {
    let (t_m, t_fz) = (p.melting_temperature_k, p.sea_water_freezing_temperature_k);
    let l = p.sea_ice_latent_heat_j_m2;
    if t >= t_m {
        mixed_capacity(p) * (t - t_m)
    } else if t >= t_fz {
        -l * (t_m - t) / (t_m - t_fz)
    } else {
        -l
    }
}

/// The ice node of cell `i` of `model`.
fn ice_node(model: &SeaSurfaceModel, i: usize) -> usize {
    model
        .two()
        .ice_of(i)
        .expect("an ocean cell with the ice's thickness")
}

#[test]
fn the_ice_s_thickness_is_an_option_of_the_two_layers() {
    // Off in the Climate stage's parameters until ticket M4-72 and in the
    // single layer; Wagner & Eisenman's (2015) Table 1: "sea ice thermal
    // conductivity" 2 W m⁻¹ K⁻¹, "sea ice latent heat of fusion"
    // 9.5 W yr m⁻³ = 2.998 × 10⁸ J/m³ (a year of 365.25 days), here
    // 917 kg/m³ × 3.34 × 10⁵ J/kg = 3.063 × 10⁸ (2.2 % more), of which the
    // ramp's L_ice = 3.79 × 10⁸ J/m² is 1.237 m.
    let earth = SeaSurfaceParams::earth();
    assert_eq!(
        earth.sea_ice_conductivity_w_m_k.to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        SeaSurfaceParams::single_layer()
            .sea_ice_conductivity_w_m_k
            .to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(
        SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K.to_bits(),
        2.0_f64.to_bits()
    );
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    assert!((rho_l - 917.0 * 3.34e5).abs() < 1e-3, "{rho_l}");
    let we15 = 9.5 * 365.25 * 86_400.0;
    assert!((rho_l / we15 - 1.0).abs() < 0.025, "{}", rho_l / we15);
    let ramp_m = EnergyBalanceParams::SEA_ICE_LATENT_HEAT_J_M2 / rho_l;
    assert!((ramp_m - 1.2374).abs() < 1e-3, "{ramp_m}");
    // The state: n + m values without, n + 2m with the ice nodes, each 0 in
    // a state made of the cells' temperatures.
    let p = EnergyBalanceParams::earth();
    let land = [0, 1, 2];
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    let (_, off) = small_planet_with(&p, &land, no_upwelling(2_000), (&mixed(), &transport));
    let (_, on) = small_planet_with(
        &p,
        &land,
        no_upwelling(2_000),
        (&thick(mixed()), &transport),
    );
    let (n, m) = (2_000, 2_000 - land.len());
    assert_eq!(off.state_len(), n + m);
    assert_eq!(on.state_len(), n + 2 * m);
    let state = on.state_of(&vec![260.0; n]);
    assert!(
        state[n + m..]
            .iter()
            .all(|&x| x.to_bits() == 0.0_f64.to_bits())
    );
    assert_eq!(ice_node(&on, 3), n + m);
    assert!(on.two().ice_of(0).is_none() && off.two().ice_of(3).is_none());
    // The nodes whose year's end a run requires to settle (ticket M4-70,
    // review): the ice nodes with the thickness, none without.
    assert_eq!(on.ice_nodes(), n + m..n + 2 * m);
    assert_eq!(off.ice_nodes(), 0..0);
    // Out of range: negative, infinite, NaN, or on the single layer.
    for bad in [-1.0, f64::INFINITY, f64::NAN] {
        assert!(
            !SeaSurfaceParams {
                sea_ice_conductivity_w_m_k: bad,
                ..mixed()
            }
            .is_valid(),
            "{bad}"
        );
    }
    assert!(!thick(SeaSurfaceParams::single_layer()).is_valid());
    assert!(thick(SeaSurfaceParams::earth()).is_valid());
    // The cap of ticket M4-71: 5 m in both, positive and not NaN, infinite
    // for none.
    for sea in [SeaSurfaceParams::earth(), SeaSurfaceParams::single_layer()] {
        assert_eq!(sea.sea_ice_max_thickness_m.to_bits(), 5.0_f64.to_bits());
    }
    assert_eq!(
        SeaSurfaceParams::SEA_ICE_MAX_THICKNESS_M.to_bits(),
        5.0_f64.to_bits()
    );
    for bad in [0.0, -1.0, f64::NAN] {
        assert!(
            !SeaSurfaceParams {
                sea_ice_max_thickness_m: bad,
                ..thick(mixed())
            }
            .is_valid(),
            "{bad}"
        );
    }
    assert!(
        SeaSurfaceParams {
            sea_ice_max_thickness_m: f64::INFINITY,
            ..thick(mixed())
        }
        .is_valid()
    );
}

#[test]
#[should_panic(expected = "the sea ice's cap needs a thickness above the ramp's ice")]
fn the_ice_s_cap_is_above_the_ramp_s_ice() {
    // Ticket M4-71: a cap at or below the ramp's ice (1.237 m) would leave no
    // ice beyond the ramp's to bound, which `is_valid` cannot see (it does
    // not know `L_ice`).
    let p = EnergyBalanceParams::earth();
    let sea = SeaSurfaceParams {
        sea_ice_max_thickness_m: 1.0,
        ..thick(mixed())
    };
    assert!(sea.is_valid());
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    small_planet_with(&p, &[0, 1, 2], no_upwelling(2_000), (&sea, &transport));
}

#[test]
#[should_panic(expected = "the sea ice's thickness needs a positive latent heat")]
fn the_ice_s_thickness_needs_the_latent_heat_of_the_sea_s_ice() {
    // Ticket M4-70 (review): the energy balance accepts L_ice = 0, with
    // which the ramp's ice would be 0 m thick and its conduction
    // κ = k_i / h infinite.
    let p = EnergyBalanceParams {
        sea_ice_latent_heat_j_m2: 0.0,
        ..EnergyBalanceParams::earth()
    };
    assert!(p.is_valid());
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    small_planet_with(
        &p,
        &[0, 1, 2],
        no_upwelling(2_000),
        (&thick(mixed()), &transport),
    );
}

#[test]
fn a_year_settles_only_when_its_ice_does() {
    // Ticket M4-70 (review): the change of a year is the larger of its
    // monthly means' and its ice nodes' largest change from the year
    // before's end to its own, and the means' own, bit for bit, before the
    // second year or without ice nodes.
    let means = 3.0e-5;
    let last = [0.0_f64, 1.0, 2.5];
    let end = [0.0, 1.0 + 9.0e-5, 2.5 - 2.0e-5];
    let moved = end[1] - last[1];
    assert!(moved > 8.9e-5 && moved > (end[2] - last[2]).abs());
    let year = energy_balance::ice_change_k(means, Some(&last), &end);
    assert_eq!(year.to_bits(), moved.to_bits());
    let still = [0.0, 1.0 + 1.0e-5, 2.5];
    let year = energy_balance::ice_change_k(means, Some(&last), &still);
    assert_eq!(year.to_bits(), means.to_bits());
    for (change, last) in [(means, None), (means, Some(&[][..])), (f64::INFINITY, None)] {
        let year = energy_balance::ice_change_k(change, last, &[]);
        assert_eq!(year.to_bits(), change.to_bits());
    }
    let first = energy_balance::ice_change_k(f64::INFINITY, None, &end);
    assert_eq!(first.to_bits(), f64::INFINITY.to_bits());
}

#[test]
fn the_ice_s_state_is_made_consistent_by_its_enthalpy() {
    // A consistent state (no ice beyond the ramp's, or some under a surface
    // at most T_fz) is kept bit for bit; any other is the consistent state
    // of the same enthalpy E = H_o(T) − C_ml x, by hand: x < 0 under full
    // ice into the ramp and into open water, x > 0 on the ramp back under
    // full ice with less ice and into the ramp, x > 0 in open water into
    // open water.
    let p = EnergyBalanceParams::earth();
    assert!(Ice::new(&p, &mixed()).is_none());
    let ice = Ice::new(&p, &thick(mixed())).expect("the ice's thickness");
    let (t_m, t_fz) = (p.melting_temperature_k, p.sea_water_freezing_temperature_k);
    let l = p.sea_ice_latent_heat_j_m2;
    let c = mixed_capacity(&p);
    for (t, x) in [
        (260.0, 0.5),
        (t_fz, 0.5),
        (290.0, 0.0),
        (272.0, 0.0),
        (250.0, 0.0),
    ] {
        let (u, y) = ice.consistent(t, x);
        assert_eq!((u.to_bits(), y.to_bits()), (t.to_bits(), x.to_bits()));
    }
    // (T, x) → expected (T, x), each by hand from E.
    let ramp = |e: f64| t_m + e * (t_m - t_fz) / l;
    let open = |e: f64| t_m + e / c;
    let e = |t: f64, x: f64| surface_enthalpy(&p, t) - c * x;
    let cases = [
        ((260.0, -0.5), (ramp(-l + 0.5 * c), 0.0)),
        ((260.0, -2.0), (open(-l + 2.0 * c), 0.0)),
        ((272.0, 0.5), (t_fz, (-l - e(272.0, 0.5)) / c)),
        ((272.9, 0.1), (ramp(e(272.9, 0.1)), 0.0)),
        ((280.0, 0.1), (279.9, 0.0)),
    ];
    for ((t, x), (u, y)) in cases {
        let (got_t, got_x) = ice.consistent(t, x);
        println!("({t}, {x}) → ({got_t:.6}, {got_x:.6}), by hand ({u:.6}, {y:.6})");
        assert!((got_t - u).abs() < 1e-9 && (got_x - y).abs() < 1e-9);
        assert!(got_x >= 0.0 && (got_x == 0.0 || got_t <= t_fz));
        let kept = surface_enthalpy(&p, got_t) - c * got_x - e(t, x);
        assert!(kept.abs() <= 1e-6 * l, "{kept}");
    }
    // The thickness and the conduction: 1.237 m and 1.616 W m⁻² K⁻¹ without
    // ice beyond the ramp's, 1 K more is C_ml / ρ_i L_f = 1.002 m more.
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    assert!((ice.thickness_m(0.0) - l / rho_l).abs() < 1e-12);
    assert!((ice.thickness_m(1.0) - (l + c) / rho_l).abs() < 1e-12);
    assert!((ice.conductance_w_m2_k(1.0) - 2.0 * rho_l / (l + c)).abs() < 1e-12);
}

#[test]
fn a_frozen_cell_conducts_through_its_ice_by_hand() {
    // A water world of 2,000 cells without diffusion (D = 0), currents or
    // upwelling, the ice's thickness on: each ocean cell and its air are a
    // 2 × 2 backward-Euler system of their own (as
    // `a_cell_and_its_air_exchange_heat_by_hand`). Four kinds of cell, by
    // index modulo 4, at (T_o, T_a, x, Q):
    //
    // 0. (255, 250, 0, 0): under full ice in the dark, 1.237 m thick;
    // 1. (250, 245, 1, 0): 2.239 m thick;
    //    each `(B + γ + κ) T_o' − γ T_a' = −A + B T₀ + κ T_fz`,
    //    `−γ T_o' + (C_air/Δt + γ) T_a' = C_air T_a/Δt`, its ice growing by
    //    `Δt κ (T_fz − T_o') / C_ml` (WE15 eq. 8, κ = k_i/h);
    // 2. (T_fz, 271, 1, 600 W/m²): held at T_fz, `T_a' = (C_air T_a/Δt + γ
    //    T_fz)/(C_air/Δt + γ)`, melting `Δt N / C_ml` with `N = S − A − B
    //    (T_fz − T₀) − γ (T_fz − T_a')` (WE15 eq. 9);
    // 3. (T_fz, 271, 0.01, 600 W/m²): the same, melted through: the rest of
    //    its melt on the ramp, `T = T_m + E (T_m − T_fz)/L_ice` with
    //    `E = −L_ice − C_ml x'`.
    //
    // Within 10⁻⁵ K (the solves' precision at the air nodes, as the
    // two-layer test by hand), the ice nodes within 10⁻⁹ K, the budget
    // closed within 10⁻⁵ W/m².
    let p = EnergyBalanceParams {
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let sea = thick(mixed());
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    let (grid, model) = small_planet_with(&p, &[], no_upwelling(2_000), (&sea, &transport));
    let n = grid.len();
    let (t_m, t_fz) = (p.melting_temperature_k, p.sea_water_freezing_temperature_k);
    let kinds = [
        (255.0, 250.0, 0.0, 0.0),
        (250.0, 245.0, 1.0, 0.0),
        (t_fz, 271.0, 1.0, 600.0),
        (t_fz, 271.0, 0.01, 600.0),
    ];
    let cells: Vec<f64> = (0..n).map(|i| kinds[i % 4].0).collect();
    let mut state = model.state_of(&cells);
    for i in 0..n {
        state[model.air_node(i).expect("an ocean cell")] = kinds[i % 4].1;
        state[ice_node(&model, i)] = kinds[i % 4].2;
    }
    let q: Vec<f64> = (0..n).map(|i| kinds[i % 4].3).collect();
    let albedos = model.balance().albedos(0, &cells);
    let budget = model.substep(0, &mut state, &q);
    assert!(budget.settled && budget.solve.converged(), "{budget:?}");
    let dt = model.balance().substep_s();
    let gamma = model.params().air_sea_coupling_w_m2_k;
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let c_air = p.land_heat_capacity_j_m2_k;
    let c = mixed_capacity(&p);
    let l = p.sea_ice_latent_heat_j_m2;
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    let (mut worst, mut worst_ice) = (0.0_f64, 0.0_f64);
    let mut seen = [0; 4];
    for i in 0..n {
        let (_, t_a, x, insolation) = kinds[i % 4];
        let s = insolation * (1.0 - albedos[i]);
        let mu = c_air / dt + gamma;
        let (o, air, ice) = if i % 4 < 2 {
            let kappa = 2.0 * rho_l / (l + c * x);
            let m_o = b + gamma + kappa;
            let r_o = s - a + b * 273.15 + kappa * t_fz;
            let r_a = c_air * t_a / dt;
            let det = m_o * mu - gamma * gamma;
            let o = (r_o * mu + gamma * r_a) / det;
            let air = (m_o * r_a + gamma * r_o) / det;
            assert!(o < t_fz, "cell {i} stays under full ice");
            (o, air, x + dt * kappa * (t_fz - o) / c)
        } else {
            let air = (c_air * t_a / dt + gamma * t_fz) / mu;
            let net = s - a - b * (t_fz - 273.15) - gamma * (t_fz - air);
            assert!(net > 0.0, "cell {i} melts");
            let after = x - dt * net / c;
            if after >= 0.0 {
                (t_fz, air, after)
            } else {
                (t_m + (-l - c * after) * (t_m - t_fz) / l, air, 0.0)
            }
        };
        let (k, x_node) = (
            model.air_node(i).expect("an ocean cell"),
            ice_node(&model, i),
        );
        worst = worst.max((state[i] - o).abs()).max((state[k] - air).abs());
        worst_ice = worst_ice.max((state[x_node] - ice).abs());
        if i < 4 {
            println!(
                "kind {}: T_o {:.6} (hand {o:.6}), T_a {:.6} ({air:.6}), x {:.9} ({ice:.9})",
                i % 4,
                state[i],
                state[k],
                state[x_node]
            );
        }
        seen[i % 4] += 1;
    }
    let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
    println!("largest differences {worst:e} K and {worst_ice:e} K of ice; imbalance {imbalance:e}");
    assert!(seen.iter().all(|&k| k > 400));
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(worst_ice <= 1e-9, "{worst_ice:e}");
    assert!(imbalance.abs() <= 1e-5, "{imbalance:e}");
    // The melted-through cells lie on the ramp, the others as they were.
    assert!(state[3] > t_fz && state[3] < t_m && state[ice_node(&model, 3)] == 0.0);
    assert!(state[2].to_bits() == t_fz.to_bits() && state[ice_node(&model, 2)] > 0.9);
}

#[test]
fn the_ice_stops_thickening_at_its_cap() {
    // Ticket M4-71: the continuous cap of the ice at h_max = 5 m, by hand on
    // the water world of `a_frozen_cell_conducts_through_its_ice_by_hand`
    // (D = 0, no currents, each cell and its air a 2 × 2 system), every cell
    // under full ice in the dark at T_o = 250 K, T_a = 245 K. The cap's ice
    // node is x_max = (ρ_i L_f h_max − L_ice)/C_ml = 3.757 K. A cell's
    // conduction over the sub-step is κ' = min(k_i/h, C_ml (x_max − x) /
    // (Δt (T_fz − T_o))), 0 at and beyond the cap. Four kinds of cell, by
    // index modulo 4, with x:
    //
    // 0. x_max − 0.01: κ' the cap's limit, below k_i/h (0.40 W m⁻² K⁻¹);
    // 1. x_max: at the cap, insulated, `(B + γ) T_o' − γ T_a' = −A + B T₀`;
    // 2. 1: far below the cap, κ' = k_i/h, as without the cap bit for bit;
    // 3. x_max + 1 (a state that the extrapolation moved beyond the cap):
    //    insulated as at the cap;
    //
    // each ice node ending at `x + Δt κ' (T_fz − T_o') / C_ml`. Within
    // 10⁻⁵ K, the ice nodes within 10⁻⁹ K, the budget within 10⁻⁵ W/m².
    let p = EnergyBalanceParams {
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let sea = thick(mixed());
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    let (grid, model) = small_planet_with(&p, &[], no_upwelling(2_000), (&sea, &transport));
    let n = grid.len();
    let t_fz = p.sea_water_freezing_temperature_k;
    let c = mixed_capacity(&p);
    let l = p.sea_ice_latent_heat_j_m2;
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    let x_max = (rho_l * 5.0 - l) / c;
    assert!((x_max - 3.757).abs() < 1e-3, "{x_max}");
    let kinds = [x_max - 0.01, x_max, 1.0, x_max + 1.0];
    let cells = vec![250.0; n];
    let start = |model: &SeaSurfaceModel| {
        let mut state = model.state_of(&cells);
        for i in 0..n {
            state[model.air_node(i).expect("an ocean cell")] = 245.0;
            state[ice_node(model, i)] = kinds[i % 4];
        }
        state
    };
    let mut state = start(&model);
    let q = vec![0.0; n];
    let budget = model.substep(0, &mut state, &q);
    assert!(budget.settled && budget.solve.converged(), "{budget:?}");
    let dt = model.balance().substep_s();
    // Far below the cap, or without one, or at T_fz: k_i/h bit for bit.
    let ice = Ice::new(&p, &sea).expect("the ice's thickness");
    let free = Ice::new(
        &p,
        &SeaSurfaceParams {
            sea_ice_max_thickness_m: f64::INFINITY,
            ..sea
        },
    )
    .expect("the ice's thickness");
    for (x, t) in [(1.0, 250.0), (0.0, 200.0), (x_max - 0.01, t_fz)] {
        let k = ice.conductance_w_m2_k(x).to_bits();
        assert_eq!(ice.substep_conductance_w_m2_k(x, t, dt).to_bits(), k);
        assert_eq!(free.substep_conductance_w_m2_k(x, t, dt).to_bits(), k);
    }
    for x in [x_max, x_max + 1.0, 1.0e6] {
        assert_eq!(
            free.substep_conductance_w_m2_k(x, 250.0, dt).to_bits(),
            free.conductance_w_m2_k(x).to_bits()
        );
    }
    let gamma = model.params().air_sea_coupling_w_m2_k;
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let c_air = p.land_heat_capacity_j_m2_k;
    let (mut worst, mut worst_ice) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let x = kinds[i % 4];
        let full = 2.0 * rho_l / (l + c * x);
        let kappa = if x >= x_max {
            0.0
        } else {
            full.min(c * (x_max - x) / (dt * (t_fz - 250.0)))
        };
        if i % 4 == 0 {
            assert!(kappa < full && kappa > 0.0, "{kappa} against {full}");
        }
        let mu = c_air / dt + gamma;
        let m_o = b + gamma + kappa;
        let r_o = -a + b * 273.15 + kappa * t_fz;
        let r_a = c_air * 245.0 / dt;
        let det = m_o * mu - gamma * gamma;
        let o = (r_o * mu + gamma * r_a) / det;
        let air = (m_o * r_a + gamma * r_o) / det;
        let ice = x + dt * kappa * (t_fz - o) / c;
        let (k, x_node) = (
            model.air_node(i).expect("an ocean cell"),
            ice_node(&model, i),
        );
        worst = worst.max((state[i] - o).abs()).max((state[k] - air).abs());
        worst_ice = worst_ice.max((state[x_node] - ice).abs());
        if i < 4 {
            println!(
                "kind {}: κ' {kappa:.4} (k_i/h {full:.4}), T_o {:.6} (hand {o:.6}), x {:.9} \
                 ({ice:.9})",
                i % 4,
                state[i],
                state[x_node]
            );
        }
        match i % 4 {
            // Up to the cap, or beyond it by as much as the surface's cooling
            // over the sub-step raised the conduction (here to 3.765 K): the
            // next sub-step takes no conduction.
            0 => assert!(state[x_node] > x_max && state[x_node] < x_max + 0.01),
            1 | 3 => assert_eq!(state[x_node].to_bits(), x.to_bits()),
            _ => assert_eq!(kappa.to_bits(), full.to_bits()),
        }
    }
    let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
    println!("largest differences {worst:e} K and {worst_ice:e} K of ice; imbalance {imbalance:e}");
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(worst_ice <= 1e-9, "{worst_ice:e}");
    assert!(imbalance.abs() <= 1e-5, "{imbalance:e}");
}

/// Three ocean cells of the 2,000-cell grid of seed 1 that are each
/// other's neighbours, and the CSR entry of each edge out of each.
fn triangle(grid: &kuniumi_sphere::SphereGrid) -> ([usize; 3], [[usize; 3]; 3]) {
    let entry = |i: usize, j: usize| -> Option<usize> {
        let start: usize = (0..i).map(|k| grid.neighbors(k as u32).len()).sum();
        grid.neighbors(i as u32)
            .iter()
            .position(|&x| x as usize == j)
            .map(|p| start + p)
    };
    for i in 0..grid.len() {
        for &j in grid.neighbors(i as u32) {
            for &l in grid.neighbors(i as u32) {
                let (j, l) = (j as usize, l as usize);
                if j < l && entry(j, l).is_some() {
                    let cells = [i, j, l];
                    let mut out = [[usize::MAX; 3]; 3];
                    for (a, &x) in cells.iter().enumerate() {
                        for (b, &y) in cells.iter().enumerate() {
                            if a != b {
                                out[a][b] = entry(x, y).expect("an edge");
                            }
                        }
                    }
                    return (cells, out);
                }
            }
        }
    }
    panic!("no triangle");
}

#[test]
fn the_ocean_s_heat_melts_the_ice_from_below() {
    // A water world of 2,000 cells without diffusion and upwelling, with a
    // current of 1 Sv round a triangle of cells j → i → l → j: j open at
    // 290 K, i under 2.24 m of ice at 250 K (x = 1), l open at 285 K. The
    // heat that the current brings into i's water, `q (T_j − T_fz)` with
    // `q = ρ_w c_w Q / R²` (per unit-sphere area and kelvin; its water leaves
    // at T_fz), goes to its ice's base (WE15: the ocean's heat "goes
    // directly into the bottom of the ice") as the sub-step's start gives it,
    // `B = q (T_j − T_fz)`, below the ice's `a C_ml x / Δt`; its surface is
    // the 2 × 2 system of `a_frozen_cell_conducts_through_its_ice_by_hand`
    // with only the change of that heat over the sub-step, `q (T_j' −
    // T_j) / a`, and its ice changes by `Δt [κ (T_fz − T_o') − B / a] /
    // C_ml`, with T_j' the solved end of j. Within 10⁻⁵ K, the ice within
    // 10⁻⁹ K, the budget closed within 10⁻⁵ W/m²; the ice melts.
    let p = EnergyBalanceParams {
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let sea = thick(mixed());
    let grid = kuniumi_sphere::SphereGrid::fibonacci(2_000, 1).expect("grid");
    let ([i, j, l], out) = triangle(&grid);
    let flow = 1e6;
    let mut transport = vec![0.0; entries(&grid)];
    // j → i, i → l, l → j (index 0 is i, 1 is j, 2 is l).
    for (from, to) in [(1, 0), (0, 2), (2, 1)] {
        transport[out[from][to]] = flow;
        transport[out[to][from]] = -flow;
    }
    let (grid, model) = small_planet_with(&p, &[], no_upwelling(2_000), (&sea, &transport));
    let n = grid.len();
    let t_fz = p.sea_water_freezing_temperature_k;
    let mut cells = vec![290.0; n];
    cells[i] = 250.0;
    cells[l] = 285.0;
    let mut state = model.state_of(&cells);
    let air_i = model.air_node(i).expect("ocean");
    state[air_i] = 245.0;
    state[ice_node(&model, i)] = 1.0;
    let q = vec![0.0; n];
    let budget = model.substep(0, &mut state, &q);
    assert!(budget.settled && budget.solve.converged(), "{budget:?}");
    let dt = model.balance().substep_s();
    let gamma = model.params().air_sea_coupling_w_m2_k;
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let c_air = p.land_heat_capacity_j_m2_k;
    let c = mixed_capacity(&p);
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    let kappa = 2.0 * rho_l / (p.sea_ice_latent_heat_j_m2 + c);
    let advected = model.params().volumetric_heat_capacity_j_m3_k * flow
        / (PlanetParams::earth().radius_m * PlanetParams::earth().radius_m);
    let a_i = grid.area_sr(i as u32);
    let heat = advected * (290.0 - t_fz) / a_i;
    assert!(
        heat < c / dt,
        "below the ice's latent heat over the sub-step"
    );
    let mu = c_air / dt + gamma;
    let m_o = b + gamma + kappa;
    let r_o = -a + b * 273.15 + kappa * t_fz + advected * (state[j] - 290.0) / a_i;
    let r_a = c_air * 245.0 / dt;
    let det = m_o * mu - gamma * gamma;
    let o = (r_o * mu + gamma * r_a) / det;
    let ice = 1.0 + dt * (kappa * (t_fz - o) - heat) / c;
    let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
    println!(
        "T_o {:.6} (hand {o:.6}), the current brings {heat:.2} W/m² from j at {:.3} K, x {:.9} \
         (hand {ice:.9}); imbalance {imbalance:e}",
        state[i],
        state[j],
        state[ice_node(&model, i)]
    );
    assert!((state[i] - o).abs() <= 1e-5);
    assert!((state[ice_node(&model, i)] - ice).abs() <= 1e-9);
    assert!(ice < 1.0 && heat > 100.0);
    assert!(imbalance.abs() <= 1e-5, "{imbalance:e}");
}

/// Earth's world of seed 1 on 2,000 cells with the Climate stage's sea
/// surface and the ice's thickness, and its insolation.
fn earth_thick_2k() -> (kuniumi_world::World, SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let (model, insolation) = sea_of(&params, &world, &thick(SeaSurfaceParams::earth()));
    (world, model, insolation)
}

/// The warm start of `model` with `x` K of ice beyond the ramp's (about
/// `x` m) under every ocean cell below `T_fz`.
fn with_thick_ice(model: &SeaSurfaceModel, insolation: &[Vec<f64>; MONTHS], x: f64) -> Vec<f64> {
    let mut state = model.warm_start(insolation);
    let t_fz = model.params().freezing_temperature_k;
    for i in 0..model.len() {
        if let Some(k) = model.two().ice_of(i) {
            if state[i] < t_fz {
                state[k] = x;
            }
        }
    }
    state
}

#[test]
fn the_two_layers_close_their_budget_with_thick_ice() {
    // Earth's world on 2,000 cells with the Climate stage's sea surface
    // (the overturning, the thermocline, the mixing and the stable column),
    // 1 K of ice beyond the ramp's under every sea below T_fz at the warm
    // start, a year of sub-steps: each settled, its budget closed within
    // 10⁻⁵ W/m², while the ice grows under conduction, holds melting
    // surfaces and melts through to the ramp.
    let (_, model, insolation) = earth_thick_2k();
    let mut state = with_thick_ice(&model, &insolation, 1.0);
    let n = model.len();
    let t_fz = model.params().freezing_temperature_k;
    let (mut worst, mut held, mut through, mut grew) = (0.0_f64, 0, 0, 0);
    for (month, q) in insolation.iter().enumerate() {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let start = state.clone();
            let b = model.substep(month, &mut state, q);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
            for i in 0..n {
                if let Some(k) = model.two().ice_of(i) {
                    held += usize::from(state[k] > 0.0 && state[i].to_bits() == t_fz.to_bits());
                    through += usize::from(start[k] > 0.0 && state[k] == 0.0);
                    grew += usize::from(state[k] > start[k]);
                    assert!(state[k] >= 0.0 && (state[k] == 0.0 || state[i] <= t_fz));
                }
            }
        }
    }
    println!(
        "largest imbalance {worst:e} W/m²; held {held}, melted through {through}, grew {grew} \
         (cell sub-steps)"
    );
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(held > 0 && through > 0 && grew > 0);
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_thick_ice_is_its_whole_sub_step() {
    // As `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step` with the
    // Climate stage's sea surface and the ice's thickness: the ice nodes are
    // frozen nodes, and the frozen sub-step's rows (the conduction, the held
    // surfaces, the ocean's heat to the base) and its ice update are the
    // whole sub-step's. From the warm start with 1 K of ice beyond the
    // ramp's under the seas below T_fz, in January (growing ice) and in
    // June (held surfaces) of that year; the seas under or next to ice or
    // with ice beyond the ramp's.
    let (world, model, insolation) = earth_thick_2k();
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let t_m = model.balance().params().melting_temperature_k;
    let t_fz = model.params().freezing_temperature_k;
    let mut state = with_thick_ice(&model, &insolation, 1.0);
    for (month, q) in insolation.iter().enumerate().take(6) {
        if month == 0 || month == 5 {
            let mut whole = state.clone();
            let budget = model.substep(month, &mut whole, q);
            assert!(budget.settled && budget.solve.converged());
            let thick = |i: usize| model.two().ice_of(i).is_some_and(|k| state[k] > 0.0);
            let cold: Vec<bool> = (0..n)
                .map(|i| ocean[i] && (state[i] < t_m || thick(i)))
                .collect();
            let around: Vec<bool> = (0..n)
                .map(|i| {
                    ocean[i]
                        && (cold[i]
                            || world
                                .grid
                                .neighbors(i as u32)
                                .iter()
                                .any(|&j| cold[j as usize]))
                })
                .collect();
            let held = (0..n)
                .filter(|&i| around[i] && thick(i) && whole[i].to_bits() == t_fz.to_bits())
                .count();
            let growing = (0..n)
                .filter(|&i| {
                    model
                        .two()
                        .ice_of(i)
                        .is_some_and(|k| around[i] && whole[k] > state[k])
                })
                .count();
            println!("month {month}: {held} held, {growing} growing");
            let [seas, iced, ..] =
                check_frozen_substep(&model, &insolation, month, (&state, &whole), &around);
            assert!(seas > 10 && iced > 10);
            if month == 0 {
                assert!(growing > 10);
            } else {
                assert!(held > 0);
            }
        }
        model.month(month, &mut state, q);
    }
}

#[test]
fn a_frozen_sub_step_with_ice_at_its_cap_is_its_whole_sub_step() {
    // Ticket M4-71 (review): as the test above with the ice at the cap
    // (5 m, x_max = 3.757 K), where the frozen sub-step must take the cap's
    // limit of the conduction as the whole sub-step does: from the warm
    // start of Earth's 2,000-cell world with the ice beyond the ramp's of
    // the seas below T_fz at x_max − 0.01, x_max and x_max + 0.5 K by
    // index modulo 3, in January; the seas under or next to ice.
    let (world, model, insolation) = earth_thick_2k();
    let n = model.len();
    let p = *model.balance().params();
    let ocean = model.balance().ocean().to_vec();
    let t_fz = model.params().freezing_temperature_k;
    let rho_l = SeaSurfaceParams::SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3;
    let x_max = (rho_l * SeaSurfaceParams::SEA_ICE_MAX_THICKNESS_M - p.sea_ice_latent_heat_j_m2)
        / mixed_capacity(&p);
    let mut state = model.warm_start(&insolation);
    for i in 0..n {
        if let Some(k) = model.two().ice_of(i) {
            if state[i] < t_fz {
                state[k] = x_max + [-0.01, 0.0, 0.5][i % 3];
            }
        }
    }
    let mut whole = state.clone();
    let budget = model.substep(0, &mut whole, &insolation[0]);
    assert!(budget.settled && budget.solve.converged());
    let thick = |i: usize| model.two().ice_of(i).is_some_and(|k| state[k] > 0.0);
    let around: Vec<bool> = (0..n)
        .map(|i| {
            ocean[i]
                && (thick(i)
                    || world
                        .grid
                        .neighbors(i as u32)
                        .iter()
                        .any(|&j| thick(j as usize)))
        })
        .collect();
    // The seas whose growth the cap limited (to the cap or a little beyond)
    // and those whose ice it kept.
    let ice_of = |i: usize| model.two().ice_of(i).expect("an ocean cell");
    let limited = (0..n)
        .filter(|&i| thick(i) && i % 3 == 0 && whole[ice_of(i)] >= x_max)
        .count();
    let kept = (0..n)
        .filter(|&i| {
            thick(i) && i % 3 != 0 && whole[ice_of(i)].to_bits() == state[ice_of(i)].to_bits()
        })
        .count();
    println!("{limited} seas grown to the cap, {kept} kept at or beyond it");
    assert!(limited > 10 && kept > 20);
    let [seas, iced, ..] = check_frozen_substep(&model, &insolation, 0, (&state, &whole), &around);
    assert!(seas > 10 && iced > 10);
}

#[test]
fn thick_ice_reaches_a_periodic_state() {
    // Earth's world on 2,000 cells with the Climate stage's sea surface and
    // the ice's thickness, from its warm start (no ice beyond the ramp's):
    // the periodic state settles, the ice nodes too (a run requires the
    // ice's change of the year's end within the tolerance), ice beyond the
    // ramp's survives the polar summer, and the year from the state's start
    // ends where it started.
    let (_, model, insolation) = earth_thick_2k();
    let (state, start) = energy_balance::periodic_run(
        &model,
        &insolation,
        None,
        true,
        PERIODIC_TOLERANCE_K,
        MAX_YEARS,
    );
    let n = model.len();
    let ice: Vec<usize> = (0..n).filter_map(|i| model.two().ice_of(i)).collect();
    let mut t = start.clone();
    let mut summer = 0;
    let mut deepest = 0.0_f64;
    for (month, q) in insolation.iter().enumerate() {
        model.month(month, &mut t, q);
        if month == 7 {
            summer = ice.iter().filter(|&&k| t[k] > 0.0).count();
        }
        for &k in &ice {
            deepest = deepest.max(t[k]);
        }
    }
    let moved = ice
        .iter()
        .map(|&k| (t[k] - start[k]).abs())
        .fold(0.0_f64, f64::max);
    println!(
        "{} years (converged {}), change {:.2e} K; {summer} seas with ice beyond the ramp's at the \
         end of August, the most {deepest:.3} K; the year from the start moves the ice by {moved:.2e} K",
        state.years, state.converged, state.change_k
    );
    assert!(state.converged);
    assert!(summer > 0);
    assert!(moved <= 10.0 * PERIODIC_TOLERANCE_K, "{moved:e}");
}
