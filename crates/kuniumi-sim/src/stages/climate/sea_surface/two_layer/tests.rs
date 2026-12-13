//! Tests of the mixed layer under the air (ticket M4-12).
//!
//! Reference values are closed forms worked out in the tests (the 2 × 2
//! backward-Euler system of a cell and its air, the upwelling of one cell
//! and the return of its heat), the single layer of tickets M4-05 to M4-34
//! (the limit `γ → ∞`) and North & Coakley's observed sea-level
//! temperature (NCC81 Table 1). The criteria of the ticket:
//!
//! - criterion 1: `earth_fronts_with_a_mixed_layer` (since ticket M4-37,
//!   which made the mixed layer the Climate stage's sea surface, merged
//!   into the sea surface's
//!   `earth_west_coasts_are_colder_and_eastern_high_latitudes_warmer`);
//! - criterion 2: `earth_with_a_mixed_layer_stays_calibrated`,
//!   `earth_with_a_mixed_layer_converges` and
//!   `extreme_planets_stay_finite_with_a_mixed_layer` (since ticket M4-37
//!   the sea surface's `earth_stays_calibrated`,
//!   `earth_converges_to_a_periodic_state` and
//!   `extreme_planets_stay_finite`),
//!   `earth_with_a_mixed_layer_swings_with_the_seasons`;
//! - criterion 3: `a_cell_and_its_air_exchange_heat_by_hand`,
//!   `upwelling_cools_the_mixed_layer_and_returns_the_heat_by_area`,
//!   `the_advection_of_the_mixed_layer_conserves_heat_in_a_closed_basin`,
//!   `the_two_layers_close_their_budget_in_every_substep`,
//!   `a_strong_coupling_is_the_single_layer`;
//! - criterion 4: `golden_fingerprint_of_earth_two_layer_sea_surface`
//!   (since ticket M4-37 the sea surface's
//!   `golden_fingerprint_of_earth_sea_surface`);
//!   besides, the periodic state's machinery:
//!   `the_balance_step_shifts_each_air_node_with_its_cell`,
//!   `the_two_layers_run_no_partial_years` (since ticket M4-38
//!   `the_two_layers_run_partial_years`).
//!
//! Ticket M4-37 (the winter inversion on land only):
//! `the_winter_inversion_separates_only_the_land_from_its_air`.
//!
//! Ticket M4-38 (the partial years of the two layers):
//! `a_frozen_sub_step_of_two_layers_is_its_whole_sub_step`,
//! `the_other_cells_answer_the_change_of_the_frozen_seas_air`,
//! `the_two_layers_run_partial_years`,
//! `partial_years_keep_the_two_layers_periodic_state`; the sea surface's
//! `slow_sea_surfaces_reach_a_stable_periodic_state` on the two layers.
//!
//! The Earth tests share the runs of `test_worlds` (the Earth-parameter
//! world of seed 1 with the temperatures of its energy balance alone,
//! ticket M4-02, its winds, M4-03, and currents, M4-04, the setup of ticket
//! M4-05): 40,000 cells in release builds and 10,000 in debug builds.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use kuniumi_math::Rng;
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::{PlanetParams, Settings, World};

use super::super::{SeaSurfaceModel, SeaSurfaceParams, coastal_upwelling_m3_s};
use super::land_shares;
use crate::stages::climate::energy_balance::{
    self, EnergyBalance, EnergyBalanceParams, FrozenSeas, FrozenSeasons, FrozenStep,
    PartialYearsHistory, Seasons, Temperature, largest_difference_k, monthly_temperature,
};
use crate::stages::climate::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use crate::stages::climate::ocean::{OceanModel, OceanParams, WindStress};
use crate::stages::climate::test_worlds::{
    coastal, earth_10k, earth_reference, earth_sea_10k, earth_sea_reference,
    earth_single_sea_reference, sea_model_deep, sea_model_of, sea_model_waters, sea_model_with,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// The sea surface's parameters with the mixed layer and the coastal
/// upwelling of ticket M4-05 (`test_worlds::coastal`): the Climate stage's
/// from ticket M4-37 to ticket M4-49, which added the Ekman overturning; the
/// machinery of the two layers, which [`SeaSurfaceModel::new`] builds
/// without the overturning, and the comparisons with the single layer,
/// which has none either.
pub(super) fn mixed() -> SeaSurfaceParams {
    coastal()
}

/// Heights of a mask: −1,000 m in the ocean, +1,000 m on land (sea level 0).
pub(super) fn heights_of(ocean: &[bool]) -> Vec<f64> {
    ocean
        .iter()
        .map(|&o| if o { -1_000.0 } else { 1_000.0 })
        .collect()
}

/// No upwelling in any month.
pub(super) fn no_upwelling(n: usize) -> [Vec<f64>; MONTHS] {
    core::array::from_fn(|_| vec![0.0; n])
}

/// The number of CSR entries of a grid.
pub(super) fn entries(grid: &SphereGrid) -> usize {
    (0..grid.len())
        .map(|i| grid.neighbors(i as u32).len())
        .sum()
}

/// Latitude of cell `i` in degrees.
fn latitude_deg(grid: &SphereGrid, i: usize) -> f64 {
    coords::lat_lon(grid.position(i as u32)).0 / DEG
}

/// The world of `params` on `cells` cells (seed 1) through the Crust stage.
pub(super) fn world_of(params: &PlanetParams, cells: u32) -> World {
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    crate::generate_through_crust(params, &settings, 1).expect("a partial world")
}

/// The sea surface of the world `world` of `params` with the sea surface's
/// parameters `sea`, with the winds and currents of its energy balance
/// alone (as `test_worlds::sea_model`), and its insolation.
pub(super) fn sea_of(
    params: &PlanetParams,
    world: &World,
    sea: &SeaSurfaceParams,
) -> (SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(params, &world.grid, heights, world.sea_level_m);
    let model = sea_model_with(
        params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        sea,
    );
    (model, monthly_insolation(params, &world.grid))
}

/// A year of sub-steps from the warm start of `model` (two layers): the
/// largest imbalance of a sub-step's budget, `|storage − (absorbed −
/// emitted)|` (W/m²), the largest upwelling and the largest air–sea
/// exchange (W/m², global), after checking that every sub-step settled.
fn year_budget(model: &SeaSurfaceModel, insolation: &[Vec<f64>; MONTHS]) -> (f64, f64, f64) {
    let mut t = model.warm_start(insolation);
    assert_eq!(t.len(), model.state_len());
    let (mut worst, mut upwelled, mut exchanged): (f64, f64, f64) = (0.0, 0.0, 0.0);
    let mut most = 0;
    for (month, q) in insolation.iter().enumerate() {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let b = model.substep(month, &mut t, q);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
            upwelled = upwelled.max(b.upwelling_w_m2);
            exchanged = exchanged.max(b.exchanged_w_m2.abs());
            most = most.max(b.iterations);
        }
    }
    println!("at most {most} Newton iterations a sub-step");
    (worst, upwelled, exchanged)
}

// ---------------------------------------------------------------------------
// Parameters.

#[test]
fn the_parameters_of_the_mixed_layer() {
    // γ = λ_so of Barsugli & Battisti (1998, Table 1): their λ = 20
    // W m⁻² K⁻¹ and the longwave exchange 4 ε_a σ T̄_a³ with ε_a = 0.76 and
    // T̄_a = 270 K, 3.39 W m⁻² K⁻¹, so 23.4 to their three figures, the
    // value of tickets M4-37 to M4-60; tuned on Earth's relief to 27.4
    // within 15–35 W m⁻² K⁻¹ (ticket M4-60), the default since ticket M4-61.
    let longwave = 4.0 * 0.76 * 5.670_374_419e-8 * 270.0_f64.powi(3);
    assert!((20.0 + longwave - 23.4).abs() < 0.05, "{longwave}");
    assert_eq!(
        SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K.to_bits(),
        27.4_f64.to_bits()
    );
    // The Climate stage's sea surface has the two layers (ticket M4-37), the
    // Ekman overturning (ticket M4-49) and the thermocline (ticket M4-52);
    // the single layer is the limit γ = ∞ of the same parameters with the
    // coastal upwelling of ticket M4-05, the stage's sea surface before
    // ticket M4-49, without the overturning and so without the thermocline,
    // and without the lateral mixing of ticket M4-54 and the stable column of
    // ticket M4-58.
    let earth = SeaSurfaceParams::earth();
    assert_eq!(earth.air_sea_coupling_w_m2_k.to_bits(), 27.4_f64.to_bits());
    assert!(earth.has_mixed_layer() && earth.ekman_overturning && earth.thermocline);
    let single = SeaSurfaceParams::single_layer();
    assert!(single.air_sea_coupling_w_m2_k.is_infinite() && !single.has_mixed_layer());
    assert_eq!(
        SeaSurfaceParams {
            air_sea_coupling_w_m2_k: f64::INFINITY,
            ekman_overturning: false,
            thermocline: false,
            lateral_mixing_m2_s: 0.0,
            stable_column: false,
            ..earth
        },
        single
    );
}

/// A water world (or land at `land`) on 2,000 cells with the energy
/// balance's parameters `balance_params`, no currents and the upwelling
/// `upwelling`, with the mixed layer.
fn small_planet(
    balance_params: &EnergyBalanceParams,
    land: &[usize],
    upwelling: [Vec<f64>; MONTHS],
) -> (SphereGrid, SeaSurfaceModel) {
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let transport = vec![0.0; entries(&grid)];
    small_planet_with(balance_params, land, upwelling, (&mixed(), &transport))
}

/// [`small_planet`] with the sea surface's parameters `sea` (with the
/// coastal upwelling) and the currents' transports `transport` (m³/s per
/// CSR entry of the 2,000-cell grid of seed 1).
pub(super) fn small_planet_with(
    balance_params: &EnergyBalanceParams,
    land: &[usize],
    upwelling: [Vec<f64>; MONTHS],
    (sea, transport): (&SeaSurfaceParams, &[f64]),
) -> (SphereGrid, SeaSurfaceModel) {
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let ocean: Vec<bool> = (0..n).map(|i| !land.contains(&i)).collect();
    let earth = PlanetParams::earth();
    let balance = EnergyBalance::new(
        balance_params,
        &grid,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &grid),
    );
    let model = SeaSurfaceModel::new(balance, sea, &grid, earth.radius_m, transport, upwelling);
    (grid, model)
}

#[test]
#[should_panic(expected = "a positive γ")]
fn the_model_needs_a_positive_coupling() {
    let grid = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let n = grid.len();
    let earth = PlanetParams::earth();
    let balance = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &grid,
        &vec![-1_000.0; n],
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &grid),
    );
    SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams {
            air_sea_coupling_w_m2_k: 0.0,
            ..mixed()
        },
        &grid,
        earth.radius_m,
        &vec![0.0; entries(&grid)],
        no_upwelling(n),
    );
}

#[test]
#[should_panic(expected = "a positive γ")]
fn the_model_needs_a_coupling_that_is_a_number() {
    let stress = WindStress {
        east_pa: vec![0.0; 1_000],
        north_pa: vec![0.0; 1_000],
    };
    let grid = SphereGrid::fibonacci(1_000, 1).expect("grid");
    coastal_upwelling_m3_s(
        &SeaSurfaceParams {
            air_sea_coupling_w_m2_k: f64::NAN,
            ..mixed()
        },
        &OceanParams::earth(),
        &grid,
        &vec![true; grid.len()],
        &stress,
    );
}

// ---------------------------------------------------------------------------
// The exchange, the upwelling and the advection by hand.

#[test]
fn a_cell_and_its_air_exchange_heat_by_hand() {
    // Criterion 3. A water world of 2,000 cells without diffusion (D = 0),
    // currents or upwelling, under a uniform 300 W/m² in month 1: each
    // ocean cell and its air are a 2 × 2 backward-Euler system of their own,
    //
    //   (c_o/Δt + B + γ) T_o' − γ T_a'        = c_o T_o/Δt + S − A + B T₀
    //   −γ T_o'        + (C_air/Δt + γ) T_a' = C_air T_a/Δt
    //
    // (per unit area), with S = Q (1 − α) at the cell's albedo of the start
    // and c_o the slope of the surface node's enthalpy, the cell's less the
    // column of air: C_ocean − C_air in open water, L_ice/(T_m − T_fz) on the
    // sea's ramp, 0 under full ice. Three kinds of cells, each staying in its
    // piece (checked on the hand values): open (290 and 285 K), on the ramp
    // (272.5 and 272 K) and under full ice (260 and 255 K). Every node within
    // 10⁻⁵ K of Cramer's rule: BiCGSTAB stops at a residual of 10⁻¹⁰ of the
    // right-hand side's norm, about C T/Δt ≈ 10⁵ W/m² a row over 4,000
    // rows, which leaves an air node (whose row's diagonal is only
    // C_air/Δt + γ ≈ 39 W m⁻² K⁻¹) up to about 10⁻⁵ K off (measured
    // 2.9 × 10⁻⁷ K). The air–sea exchange of the budget is Σ a γ (T_o' −
    // T_a') / Σ a by hand within 10⁻⁵ of itself, and the storage the
    // sunlight less the emission (the exchange moves heat between the
    // layers).
    let p = EnergyBalanceParams {
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let (grid, model) = small_planet(&p, &[], no_upwelling(2_000));
    let n = grid.len();
    let starts = [(290.0, 285.0), (272.5, 272.0), (260.0, 255.0)];
    let cells: Vec<f64> = (0..n).map(|i| starts[i % 3].0).collect();
    let mut state = model.state_of(&cells);
    for i in 0..n {
        state[model.air_node(i).expect("an ocean cell")] = starts[i % 3].1;
    }
    let q = vec![300.0; n];
    let albedos = model.balance().albedos(0, &cells);
    let budget = model.substep(0, &mut state, &q);
    assert!(budget.settled && budget.solve.converged(), "{budget:?}");
    let dt = model.balance().substep_s();
    let gamma = 23.4;
    let c_air = p.land_heat_capacity_j_m2_k;
    let slopes = [
        p.ocean_heat_capacity_j_m2_k - c_air,
        p.sea_ice_latent_heat_j_m2 / (p.melting_temperature_k - p.sea_water_freezing_temperature_k),
        0.0,
    ];
    let (mut worst, mut exchanged, mut area) = (0.0_f64, 0.0, 0.0);
    for i in 0..n {
        let (t_o, t_a) = starts[i % 3];
        let c_o = slopes[i % 3];
        let s = q[i] * (1.0 - albedos[i]);
        let m_o = c_o / dt + p.olr_slope_w_m2_k + gamma;
        let mu = c_air / dt + gamma;
        let r_o = c_o * t_o / dt + s - p.olr_at_freezing_w_m2 + p.olr_slope_w_m2_k * 273.15;
        let r_a = c_air * t_a / dt;
        let det = m_o * mu - gamma * gamma;
        let (o, a) = (
            (r_o * mu + gamma * r_a) / det,
            (m_o * r_a + gamma * r_o) / det,
        );
        assert_eq!(
            p.ocean_piece(o),
            p.ocean_piece(t_o),
            "cell {i} leaves its piece"
        );
        let k = model.air_node(i).expect("an ocean cell");
        worst = worst.max((state[i] - o).abs()).max((state[k] - a).abs());
        let s_i = grid.area_sr(i as u32);
        exchanged += s_i * gamma * (o - a);
        area += s_i;
    }
    exchanged /= area;
    println!(
        "largest difference {worst:e} K; exchange {:.6} W/m² against {exchanged:.6} by hand; \
         budget {budget:?}",
        budget.exchanged_w_m2
    );
    assert!(worst <= 1e-5, "{worst:e}");
    assert!((budget.exchanged_w_m2 - exchanged).abs() <= 1e-5 * exchanged.abs());
    let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
    assert!(imbalance.abs() <= 1e-5, "{imbalance:e}");
}

#[test]
fn the_winter_inversion_separates_only_the_land_from_its_air() {
    // Ticket M4-37 (the owner's option (c)): over the sea the surface of the
    // ice is separated from the atmosphere's transport by the air–sea
    // coupling `1/γ`, so the two layers' diffusion takes the winter
    // inversion's shares of ticket M4-28 on land only, 1 at the ocean cells.
    // A planet of 2,000 cells in the dark (no sunlight, month 1) at 250 K,
    // under full ice at sea and snow on land, whose shares are then
    // `1 − (1 − g) f w` = 1 − 0.5 × 1 × 1 = 0.5 at every cell
    // (`EnergyBalanceParams::inversion_factor`: full cover, `w` = 1 where
    // the sun supplies none of the emission `A + B (T − T₀)` > 0):
    // - the shares the two layers take are 1 at every ocean cell and 0.5 on
    //   its three land cells, and none for a water world;
    // - a sub-step of the water world is that of the same planet without
    //   the winter inversion (its factor `g` = 1), bit for bit;
    // - with the land, the conductance of the two layers' operator is
    //   `D w_ij` between two ocean cells' air nodes and
    //   `D w_ij 2 × 0.5 × 1 / (0.5 + 1)` = 2/3 `D w_ij` between a land cell
    //   and an ocean neighbour's air node, and the land's shares change the
    //   sub-step.
    let p = EnergyBalanceParams::earth();
    let none = EnergyBalanceParams {
        inversion_transport_factor: 1.0,
        ..p
    };
    let dark = vec![0.0; 2_000];
    let substep = |model: &SeaSurfaceModel| {
        let mut state = model.state_of(&vec![250.0; model.len()]);
        let budget = model.substep(0, &mut state, &dark);
        assert!(budget.settled && budget.solve.converged(), "{budget:?}");
        state
    };
    // The water world.
    let (grid, water) = small_planet(&p, &[], no_upwelling(2_000));
    let n = grid.len();
    let cells = vec![250.0; n];
    let shares = water.balance().inversion_factors(&cells, &dark);
    let half = 0.5_f64.to_bits();
    assert!(
        shares
            .as_ref()
            .is_some_and(|g| g.iter().all(|g| g.to_bits() == half))
    );
    assert_eq!(land_shares(shares, water.balance().ocean()), None);
    let (_, without) = small_planet(&none, &[], no_upwelling(2_000));
    let (a, b) = (substep(&water), substep(&without));
    assert!(a.iter().zip(&b).all(|(x, y)| x.to_bits() == y.to_bits()));
    // Three land cells about the north pole.
    let land = [0, 1, 2];
    let (_, model) = small_planet(&p, &land, no_upwelling(2_000));
    let ocean = model.balance().ocean();
    let shares = land_shares(model.balance().inversion_factors(&cells, &dark), ocean)
        .expect("shares on land");
    for (i, &g) in shares.iter().enumerate() {
        let expected: f64 = if ocean[i] { 1.0 } else { 0.5 };
        assert_eq!(g.to_bits(), expected.to_bits(), "cell {i}");
    }
    let two = model.two();
    let operator = two.layout.operator_with(
        &model,
        &vec![false; n],
        Some(&shares),
        (false, &model.advection),
        None,
    );
    let d = p.diffusion_w_m2_k;
    let weights = model.balance().laplacian();
    let (mut coasts, mut seas) = (0, 0);
    for i in 0..n {
        let row = two.layout.diffusing(i);
        let (columns, values) = operator.row(row);
        let w = weights.weights(i as u32);
        for (s, &j) in grid.neighbors(i as u32).iter().enumerate() {
            let (i_sea, j_sea) = (ocean[i], ocean[j as usize]);
            let expected = match (i_sea, j_sea) {
                (true, true) => d * w[s],
                (false, false) => d * w[s] * 0.5,
                _ => d * w[s] * (2.0 * 0.5 / 1.5),
            };
            let column = two.layout.diffusing(j as usize) as u32;
            let k = columns.iter().position(|&c| c == column).expect("an entry");
            let relative = (-values[k] - expected).abs() / expected;
            assert!(
                relative <= 1e-14,
                "{i} to {j}: {} against {expected}",
                -values[k]
            );
            coasts += usize::from(i_sea != j_sea);
            seas += usize::from(i_sea && j_sea);
        }
    }
    assert!(coasts >= 6 && seas > 10_000, "{coasts} and {seas} edges");
    let (_, bare) = small_planet(&none, &land, no_upwelling(2_000));
    let (a, b) = (substep(&model), substep(&bare));
    let moved = largest_difference_k(&a, &b);
    println!("{coasts} coastal edges; the land's shares move the sub-step by {moved:e} K");
    assert!(moved > 1e-6);
}

#[test]
fn upwelling_cools_the_mixed_layer_and_returns_the_heat_by_area() {
    // Criterion 3, as the single layer's
    // `upwelling_cools_its_cell_and_returns_the_heat_by_area` with two
    // layers: no sunlight, radiation, diffusion or currents (A = B = D = 0),
    // 2,000 cells, land only at cell 0, every node at 290 K, 1 Sv of
    // upwelling in a neighbour `c` of cell 0, u_c = κ ρ_w c_w W / R². The
    // upwelling and its return act on the surface nodes; each air node
    // follows its surface through γ. With m_i = a_i (C_ocean − C_air)/Δt,
    // μ_i = a_i C_air/Δt, g_i = a_i γ and the share s_i = a_i / Σ_ocean a,
    // cell c solves
    //
    //   (m_c + g_c + (1 − s_c) u_c) T_c' − g_c T_a' = m_c 290 + (1 − s_c) u_c T_fz
    //   −g_c T_c' + (μ_c + g_c) T_a'                 = μ_c 290
    //
    // and the heat X = u_c (T_c' − T_fz) returns to every other ocean cell,
    // (m_i + g_i) T' − g_i T_a' = m_i 290 + s_i X, −g_i T' + (μ_i + g_i) T_a'
    // = μ_i 290, so T' − 290 = s_i X (μ_i + g_i) / det_i and T_a' − 290 =
    // g_i (T' − 290)/(μ_i + g_i); land keeps 290 K and the planet's heat does
    // not change. Every node within 10⁻⁵ K (the bound of the solver's
    // tolerance, as in `a_cell_and_its_air_exchange_heat_by_hand`; measured
    // 1.2 × 10⁻⁶ K at the air of cell c), cell c at least 0.1 K colder; the
    // planet's heat within 10⁻³ of the heat moved, the bound that the same
    // tolerance sets on Σ a C δT over the 2,000 cells (measured 6.8 × 10⁻⁵;
    // `the_advection_of_the_mixed_layer_conserves_heat_in_a_closed_basin`
    // checks the conservation itself, against the basin's whole heat).
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let c = grid.neighbors(0)[0] as usize;
    let mut upwelling = no_upwelling(n);
    upwelling[0][c] = 1e6;
    let (_, model) = small_planet(&silent, &[0], upwelling);
    let earth = PlanetParams::earth();
    let r2 = earth.radius_m * earth.radius_m;
    let u_c = 0.3 * (1025.0 * 3990.0) * 1e6 / r2;
    let t_fz = 273.15 - 1.8;
    let dt = earth.orbital_period_s / 48.0;
    let c_air = silent.land_heat_capacity_j_m2_k;
    let c_ml = silent.ocean_heat_capacity_j_m2_k - c_air;
    let gamma = 23.4;
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let ocean_area: f64 = areas[1..].iter().sum();
    let m = |i: usize| areas[i] * c_ml / dt;
    let mu = |i: usize| areas[i] * c_air / dt;
    let g = |i: usize| areas[i] * gamma;
    let share = |i: usize| areas[i] / ocean_area;
    let mut state = model.state_of(&vec![290.0; n]);
    let before = state.clone();
    let budget = model.substep(0, &mut state, &vec![0.0; n]);
    assert!(budget.settled && budget.solve.converged());
    let (a11, a12) = (m(c) + g(c) + (1.0 - share(c)) * u_c, -g(c));
    let (a21, a22) = (-g(c), mu(c) + g(c));
    let (b1, b2) = (m(c) * 290.0 + (1.0 - share(c)) * u_c * t_fz, mu(c) * 290.0);
    let det = a11 * a22 - a12 * a21;
    let expected_c = (b1 * a22 - a12 * b2) / det;
    let expected_air_c = (a11 * b2 - a21 * b1) / det;
    let x = u_c * (expected_c - t_fz);
    let air_c = model.air_node(c).expect("ocean");
    println!(
        "cell {c}: {:.9} K against {expected_c:.9} K, its air {:.9} against {expected_air_c:.9}",
        state[c], state[air_c]
    );
    assert!((state[c] - expected_c).abs() <= 1e-5);
    assert!((state[air_c] - expected_air_c).abs() <= 1e-5);
    assert!(state[c] < 290.0 - 0.1 && state[air_c] < 290.0);
    let mut heat = 0.0;
    for i in 0..n {
        match model.air_node(i) {
            None => {
                assert_eq!(i, 0);
                assert!((state[i] - 290.0).abs() <= 1e-5);
                heat += areas[i] * silent.land_heat_capacity_j_m2_k * (state[i] - before[i]);
            }
            Some(k) => {
                heat += areas[i] * (c_ml * (state[i] - 290.0) + c_air * (state[k] - 290.0));
                if i != c {
                    let det_i = (m(i) + g(i)) * (mu(i) + g(i)) - g(i) * g(i);
                    let rise = share(i) * x * (mu(i) + g(i)) / det_i;
                    let air_rise = g(i) * rise / (mu(i) + g(i));
                    assert!((state[i] - 290.0 - rise).abs() <= 1e-5, "cell {i}");
                    assert!((state[k] - 290.0 - air_rise).abs() <= 1e-5, "air of {i}");
                }
            }
        }
    }
    let moved = (1.0 - share(c)) * x * dt;
    println!(
        "the planet's change of heat {:e} of the heat moved",
        heat / moved
    );
    assert!(heat.abs() <= 1e-3 * moved);
    let taken = x / areas.iter().sum::<f64>();
    assert!((budget.upwelling_w_m2 - taken).abs() <= 1e-6 * taken);
    assert!(budget.storage_w_m2.abs() <= 1e-3 * taken);
}

#[test]
fn the_advection_of_the_mixed_layer_conserves_heat_in_a_closed_basin() {
    // Criterion 3. The closed basin of ticket M4-04 (10–50° N, 40° W to
    // 40° E, 10,000 cells) with its currents under the zonal stress
    // −0.1 cos(π (φ − 10°)/40°) Pa, on a planet without radiation or
    // diffusion: a year of sub-steps of the advection of the surface nodes
    // and their exchange with the air keeps the basin's heat
    // Σ a ((C_ocean − C_air) T_o + C_air T_a) within 10⁻¹⁰ (the solver's
    // tolerance) while moving temperatures by kelvins, every node within the
    // start's range (both the upwind advection and the exchange are
    // monotone), land at its 280 K.
    let g = SphereGrid::fibonacci(10_000, 1).expect("grid");
    let n = g.len();
    let ocean: Vec<bool> = (0..n)
        .map(|i| {
            let (lat, lon) = coords::lat_lon(g.position(i as u32));
            lat > 10.0 * DEG && lat < 50.0 * DEG && lon > -40.0 * DEG && lon < 40.0 * DEG
        })
        .collect();
    let stress = WindStress {
        east_pa: g
            .positions()
            .iter()
            .map(|p| -0.1 * (PI * (p.z.asin() - 10.0 * DEG) / (40.0 * DEG)).cos())
            .collect(),
        north_pa: vec![0.0; n],
    };
    let currents = OceanModel::new(&OceanParams::earth(), &g, &ocean).currents(&stress);
    let earth = PlanetParams::earth();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &silent,
        &g,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &g),
    );
    let model = SeaSurfaceModel::new(
        balance,
        &mixed(),
        &g,
        earth.radius_m,
        &currents.transport_m3_s,
        no_upwelling(n),
    );
    let mut rng = Rng::for_stream(1, "test/sea_surface/two_layer/basin");
    let cells: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(275.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    let mut state = model.state_of(&cells);
    for i in 0..n {
        if let Some(k) = model.air_node(i) {
            state[k] = rng.range_f64(275.0, 300.0);
        }
    }
    let c_air = silent.land_heat_capacity_j_m2_k;
    let c_ml = silent.ocean_heat_capacity_j_m2_k - c_air;
    let areas: Vec<f64> = (0..n).map(|i| g.area_sr(i as u32)).collect();
    let heat = |t: &[f64]| -> f64 {
        let mut h = 0.0;
        for i in 0..n {
            if let Some(k) = model.air_node(i) {
                h += areas[i] * (c_ml * t[i] + c_air * t[k]);
            }
        }
        h
    };
    let (lo, hi) = state
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
    let start = heat(&state);
    let first = state.clone();
    let dark = vec![0.0; n];
    let mut drift: f64 = 0.0;
    for month in 0..MONTHS {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let budget = model.substep(month, &mut state, &dark);
            assert!(budget.solve.converged());
            drift = drift.max((heat(&state) - start).abs() / start);
            for (k, &t) in state.iter().enumerate() {
                assert!(t >= lo - 1e-9 && t <= hi + 1e-9, "node {k}: {t}");
            }
            for i in (0..n).filter(|&i| !ocean[i]) {
                assert!((state[i] - 280.0).abs() <= 1e-9);
            }
        }
    }
    let moved = largest_difference_k(&first, &state);
    println!("a year of advection: heat drift {drift:e}, largest change {moved:.2} K");
    assert!(moved > 1.0);
    assert!(drift <= 1e-10, "{drift:e}");
}

// ---------------------------------------------------------------------------
// Earth's world on 2,000 cells.

#[test]
fn a_strong_coupling_is_the_single_layer() {
    // Criterion 3. As γ → ∞ the two nodes of an ocean cell hold its heat
    // capacity of today and share its temperature: Earth's world on 2,000
    // cells with γ = 10⁵ W m⁻² K⁻¹ reaches the single layer's periodic
    // state within 0.02 K (the prototype: 0.01 K on 10,000 cells), each
    // run from its own warm start to 10⁻³ K. Since the two layers take the
    // winter inversion's shares on land only (ticket M4-37) their limit is
    // the single layer without the inversion at sea, so both run without
    // the winter inversion (its factor `g` = 1; with it 8.1 K apart, at the
    // frozen seas).
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let balance = EnergyBalanceParams {
        inversion_transport_factor: 1.0,
        ..SeaSurfaceParams::energy_balance(&params)
    };
    let model = |sea: &SeaSurfaceParams| {
        sea_model_of(
            &params,
            &world.grid,
            (heights, world.sea_level_m),
            &temperature,
            (sea, &balance),
        )
    };
    let insolation = monthly_insolation(&params, &world.grid);
    let single = model(&SeaSurfaceParams::single_layer());
    let strong = SeaSurfaceParams {
        air_sea_coupling_w_m2_k: 1e5,
        ..mixed()
    };
    let two = model(&strong);
    let a = single.periodic_state(&insolation);
    let b = two.periodic_state(&insolation);
    let mut largest: f64 = 0.0;
    for (x, y) in a.sea_level_k.iter().zip(&b.sea_level_k) {
        largest = largest.max(largest_difference_k(x, y));
    }
    println!(
        "{} and {} years, largest difference {largest:.2e} K",
        a.years, b.years
    );
    assert!(a.converged && b.converged);
    assert!(largest <= 0.02, "{largest}");
}

/// Earth's world of seed 1 on 2,000 cells with the mixed layer: the model
/// and its insolation.
fn earth_two_2k() -> (World, SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let (model, insolation) = sea_of(&params, &world, &mixed());
    (world, model, insolation)
}

/// The year from the warm start of `model`: the starts of its sub-steps,
/// its start and its end.
pub(super) fn first_year(
    model: &SeaSurfaceModel,
    insolation: &[Vec<f64>; MONTHS],
) -> (Vec<Vec<f64>>, Vec<f64>, Vec<f64>) {
    let mut t = model.warm_start(insolation);
    let start = t.clone();
    let mut substeps = energy_balance::year_substeps(true);
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            q,
            energy_balance::month_substeps(&mut substeps, k),
        );
    }
    (substeps, start, t)
}

/// The values of the frozen nodes `frozen` of `values`, in their order.
pub(super) fn gather(frozen: &FrozenSeas, values: &[f64]) -> Vec<f64> {
    frozen.cells().iter().map(|&k| values[k]).collect()
}

/// The bound of `check_frozen_substep` (K): 10⁻⁵, the precision of the
/// solves at the air nodes (each to 10⁻¹⁰ of right-hand sides of about
/// `C T/Δt` ≈ 10⁵ W/m² a row, which leaves an air node, of diagonal
/// `C_air/Δt + γ`, up to about 10⁻⁵ K off), the bound of the by-hand tests
/// of ticket M4-12; measured 5.7 × 10⁻⁷ and 1.1 × 10⁻⁶ K (ticket M4-38).
pub(super) const FROZEN_STEP_BOUND_K: f64 = 1e-5;

/// The frozen sub-step of the two layers for the seas `mask` (one flag per
/// cell) from `state` in month `month`, the other nodes at `state` and at
/// the whole sub-step's end `whole`, against the whole sub-step: within
/// [`FROZEN_STEP_BOUND_K`] and in the same pieces and states of the water,
/// from the start's pieces, from the exact end and from a guess 3 K low.
/// Returns the frozen seas and how many of them were under full ice, open,
/// upwelling, in another piece at the end than at the start, next to land
/// whose share of the transport is below 1, and fed by a current from a
/// cell that is not frozen.
pub(super) fn check_frozen_substep(
    model: &SeaSurfaceModel,
    insolation: &[Vec<f64>; MONTHS],
    month: usize,
    (state, whole): (&[f64], &[f64]),
    mask: &[bool],
) -> [usize; 7] {
    let p = *model.balance().params();
    let t_fz = model.params().freezing_temperature_k;
    let n = model.len();
    let ocean = model.balance().ocean();
    let u = &model.upwelling_coupling[month];
    let nodes = <SeaSurfaceModel as FrozenSeasons>::frozen_nodes(model, mask);
    let frozen = FrozenSeas::new(&nodes);
    let seas: Vec<usize> = (0..n).filter(|&i| mask[i]).collect();
    // Each sea, its air node and, with the ice's thickness, its ice node
    // (ticket M4-70).
    let parts = if model.two().ice.is_some() { 3 } else { 2 };
    assert_eq!(frozen.len(), parts * seas.len(), "each sea and its nodes");
    let count = |f: &dyn Fn(usize) -> bool| seas.iter().filter(|&&i| f(i)).count();
    let neighbours = |i: usize| {
        (model.offsets[i] as usize..model.offsets[i + 1] as usize)
            .map(|k| (model.neighbors[k] as usize, model.advection[k]))
    };
    let counts = [
        seas.len(),
        count(&|i| whole[i] < t_fz),
        count(&|i| whole[i] >= p.melting_temperature_k),
        count(&|i| u[i] > 0.0 && whole[i] >= t_fz),
        count(&|i| p.ocean_piece(state[i]) != p.ocean_piece(whole[i])),
        count(&|i| {
            neighbours(i).any(|(j, _)| {
                !ocean[j]
                    && model
                        .balance()
                        .cell_share(month, j, state[j], insolation[month][j])
                        < 1.0
            })
        }),
        count(&|i| neighbours(i).any(|(j, q)| q < 0.0 && !mask[j])),
    ];
    println!(
        "{} seas: {} under full ice, {} open, {} upwelling, {} crossing a piece, {} next to \
         decoupled land, {} fed from other cells",
        counts[0], counts[1], counts[2], counts[3], counts[4], counts[5], counts[6]
    );
    let hierarchy = SeaSurfaceModel::frozen_hierarchy(model, &frozen);
    let expected = gather(&frozen, whole);
    let wrong_guess: Vec<f64> = gather(&frozen, state).iter().map(|t| t - 3.0).collect();
    for guess in [
        None,
        Some(expected.as_slice()),
        Some(wrong_guess.as_slice()),
    ] {
        let mut values = gather(&frozen, state);
        let (iterations, settled) = model.frozen_substep(
            &frozen,
            (&hierarchy, &mut None),
            FrozenStep {
                month,
                insolation_w_m2: &insolation[month],
                around_k: (state, whole),
                guess,
            },
            &mut values,
        );
        let difference = largest_difference_k(&values, &expected);
        println!(
            "guess {}: {iterations} Newton iterations, settled {settled}, {difference:.2e} K from \
             the whole sub-step",
            guess.is_some()
        );
        assert!(settled);
        assert!(difference <= FROZEN_STEP_BOUND_K, "{difference:e}");
        for (l, &i) in seas.iter().enumerate() {
            assert_eq!(p.ocean_piece(values[l]), p.ocean_piece(whole[i]), "sea {i}");
            assert_eq!(values[l] < t_fz, whole[i] < t_fz, "sea {i}");
        }
    }
    counts
}

#[test]
fn a_frozen_sub_step_of_two_layers_is_its_whole_sub_step() {
    // Ticket M4-38, as the single layer's
    // `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step`: with the
    // other nodes at the start and the end that the whole sub-step gives
    // them, the frozen sub-step of the two layers is the whole sub-step's
    // block system restricted to the rows of the frozen seas' surface and
    // air nodes, so its solution is the whole sub-step's there. Earth's
    // world on 2,000 cells with the mixed layer, three months from the warm
    // start, then the first sub-step of the next. Two sets of seas: every
    // ocean cell below T_m at the start and their ocean neighbours, so that
    // water under full ice, in the ramp and open flows between them and from
    // other cells, some of them upwell and the return of their heat is the
    // rank-one term, and their air diffuses towards land whose share of the
    // transport is below 1; and the ocean cells at or above T_fz next to a
    // sea below it, so that water flows in from other cells under full ice.
    // Each within 10⁻⁵ K (`FROZEN_STEP_BOUND_K`), from the start's
    // pieces, from the exact end and from a guess 3 K low, the same pieces
    // and states of the water settled; the reference is the model's own
    // sub-step.
    let (world, model, insolation) = earth_two_2k();
    let p = *model.balance().params();
    let t_fz = model.params().freezing_temperature_k;
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let mut state = model.warm_start(&insolation);
    let month = 3;
    for (k, q) in insolation.iter().enumerate().take(month) {
        model.month(k, &mut state, q);
    }
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let next_to = |i: usize, set: &[bool]| {
        world
            .grid
            .neighbors(i as u32)
            .iter()
            .any(|&j| set[j as usize])
    };
    let cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
        .collect();
    let around_the_cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && (cold[i] || next_to(i, &cold)))
        .collect();
    let [_, iced, open, upwelling, crossed, decoupled, fed] = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(iced > 10 && open > 10 && upwelling > 0 && crossed > 0);
    assert!(decoupled > 0 && fed > 0);
    let below: Vec<bool> = (0..n).map(|i| ocean[i] && state[i] < t_fz).collect();
    let the_edge: Vec<bool> = (0..n)
        .map(|i| ocean[i] && !below[i] && next_to(i, &below))
        .collect();
    let [seas, ..] = check_frozen_substep(&model, &insolation, month, (&state, &whole), &the_edge);
    assert!(seas > 10);
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_the_mixing_is_its_whole_sub_step() {
    // Ticket M4-54: as `a_frozen_sub_step_of_two_layers_is_its_whole_sub_
    // step` with the lateral mixing of the mixed layer (the Climate stage's
    // `K_h`, 3,000 m²/s), whose exchange between the surface nodes the
    // frozen sub-step takes with the masks of the upwind advection. Every
    // ocean cell below T_m at the start and its ocean neighbours, and the
    // open cells next to a sea under full ice; each within
    // `FROZEN_STEP_BOUND_K` of the whole sub-step.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let sea = SeaSurfaceParams {
        lateral_mixing_m2_s: SeaSurfaceParams::LATERAL_MIXING_M2_S,
        ..mixed()
    };
    let (model, insolation) = sea_of(&params, &world, &sea);
    assert!(model.exchange.iter().any(|&e| e > 0.0));
    let p = *model.balance().params();
    let t_fz = model.params().freezing_temperature_k;
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let mut state = model.warm_start(&insolation);
    let month = 3;
    for (k, q) in insolation.iter().enumerate().take(month) {
        model.month(k, &mut state, q);
    }
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let next_to = |i: usize, set: &[bool]| {
        world
            .grid
            .neighbors(i as u32)
            .iter()
            .any(|&j| set[j as usize])
    };
    let cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
        .collect();
    let around_the_cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && (cold[i] || next_to(i, &cold)))
        .collect();
    let [_, iced, open, ..] = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(iced > 10 && open > 10);
    let below: Vec<bool> = (0..n).map(|i| ocean[i] && state[i] < t_fz).collect();
    let the_edge: Vec<bool> = (0..n)
        .map(|i| ocean[i] && !below[i] && next_to(i, &below))
        .collect();
    let [seas, ..] = check_frozen_substep(&model, &insolation, month, (&state, &whole), &the_edge);
    assert!(seas > 10);
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_the_overturning_is_its_whole_sub_step() {
    // Ticket M4-36 (review): as `a_frozen_sub_step_of_two_layers_is_its_
    // whole_sub_step` with the Ekman overturning, whose month's transports,
    // `δ T_fz` in the surface rows and deep constant in the return the
    // frozen sub-step takes: Earth's world on 2,000 cells with the mixed
    // layer, months 3 and 7 from the warm start, two sets of seas: every
    // ocean cell below T_m and its ocean neighbours, and every ocean cell
    // within 10° of the equator, where the divergence is largest; each
    // within `FROZEN_STEP_BOUND_K`.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        ..mixed()
    };
    let (model, insolation) = sea_of(&params, &world, &sea);
    let p = *model.balance().params();
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let tropics = (10.0 * DEG).sin();
    for month in [3, 7] {
        let mut state = model.warm_start(&insolation);
        for (k, q) in insolation.iter().enumerate().take(month) {
            model.month(k, &mut state, q);
        }
        let mut whole = state.clone();
        let budget = model.substep(month, &mut whole, &insolation[month]);
        assert!(budget.settled && budget.solve.converged());
        let cold: Vec<bool> = (0..n)
            .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
            .collect();
        let around_the_cold: Vec<bool> = (0..n)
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
        let equatorial: Vec<bool> = (0..n)
            .map(|i| ocean[i] && world.grid.position(i as u32).z.abs() < tropics)
            .collect();
        for mask in [&around_the_cold, &equatorial] {
            let [seas, .., fed] =
                check_frozen_substep(&model, &insolation, month, (&state, &whole), mask);
            assert!(seas > 10 && fed > 0);
        }
    }
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_a_warm_deep_water_is_its_whole_sub_step() {
    // Ticket M4-44: `a_frozen_sub_step_of_two_layers_with_the_overturning_
    // is_its_whole_sub_step` with the deep water at 285 K, above `T_fz`:
    // the surfaces under full ice take the heat `c_i (T_d − T_fz)` of the
    // upwelled water in their rows and the return, the other cells' upwelled
    // heat comes back at `θ − T_d`. Month 3 from the warm start, every ocean
    // cell below T_m and its ocean neighbours, within `FROZEN_STEP_BOUND_K`.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        ..mixed()
    };
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let model = sea_model_deep(
        &params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        &sea,
        285.0,
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let p = *model.balance().params();
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let month = 3;
    let mut state = model.warm_start(&insolation);
    for (k, q) in insolation.iter().enumerate().take(month) {
        model.month(k, &mut state, q);
    }
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
        .collect();
    let around_the_cold: Vec<bool> = (0..n)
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
    let [seas, iced, ..] = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(seas > 10 && iced > 10);
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_the_stable_column_is_its_whole_sub_step() {
    // Ticket M4-58: `a_frozen_sub_step_of_two_layers_with_a_warm_deep_water_
    // is_its_whole_sub_step` with the stable column: the deep water at 285 K
    // is warmer than the seas under full ice and than many open polar seas,
    // whose water then rises at their own temperature in the frozen
    // sub-step's Newton iteration as in the whole sub-step's (the frozen
    // seas' own states, and the other cells' at their ends in the return).
    // Month 3 from the warm start, every ocean cell below T_m and its ocean
    // neighbours, within `FROZEN_STEP_BOUND_K`, with at least ten seas under
    // full ice and some open upwelling seas colder than the deep water.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        stable_column: true,
        ..mixed()
    };
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let t_d = 285.0;
    let model = sea_model_deep(
        &params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        &sea,
        t_d,
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let p = *model.balance().params();
    let t_fz = sea.freezing_temperature_k;
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let month = 3;
    let mut state = model.warm_start(&insolation);
    for (k, q) in insolation.iter().enumerate().take(month) {
        model.month(k, &mut state, q);
    }
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
        .collect();
    let around_the_cold: Vec<bool> = (0..n)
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
    let divergence = &model
        .overturning
        .as_ref()
        .expect("the overturning")
        .divergence[month];
    let capped_open = (0..n)
        .filter(|&i| {
            around_the_cold[i] && divergence[i] > 0.0 && whole[i] >= t_fz && whole[i] < t_d
        })
        .count();
    let [seas, iced, ..] = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    println!("{capped_open} open upwelling seas colder than the deep water");
    assert!(seas > 10 && iced > 10 && capped_open > 0);
}

#[test]
fn a_frozen_sub_step_of_two_layers_with_capped_thermocline_water_is_its_whole_sub_step() {
    // Ticket M4-58 (review): the stage's sea surface (the thermocline and the
    // stable column) with the thermocline's water at 330 K, warmer than every
    // equatorial sea, so that the equatorial upwelling cells rise at their
    // own temperature and their reference heat `r_i > 0` leaves their rows
    // and the deep ocean's constant: Earth's world on 2,000 cells, month 3
    // from the warm start, the frozen sub-step within `FROZEN_STEP_BOUND_K`
    // of the whole sub-step, first with every ocean cell below T_m and its
    // ocean neighbours as the frozen seas (the capped cells among the other
    // cells, whose dropped heat the return takes at their ends), then with
    // the capped cells among the frozen seas too (their own masks in the
    // iteration): 28 capped cells outside the frozen seas, measured within
    // 3.7 × 10⁻⁷ K. A mutant that keeps the other cells' dropped heat in the
    // deep ocean's constant is 0.25 K off in the first, one that keeps the
    // frozen seas' own in their rows 2.35 K off in the second.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let sea = SeaSurfaceParams::earth();
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let t_fz = sea.freezing_temperature_k;
    let model = sea_model_waters(
        &params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        &sea,
        (t_fz, 330.0),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let p = *model.balance().params();
    let n = model.len();
    let ocean = model.balance().ocean().to_vec();
    let month = 3;
    let mut state = model.warm_start(&insolation);
    for (k, q) in insolation.iter().enumerate().take(month) {
        model.month(k, &mut state, q);
    }
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let cold: Vec<bool> = (0..n)
        .map(|i| ocean[i] && state[i] < p.melting_temperature_k)
        .collect();
    let around_the_cold: Vec<bool> = (0..n)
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
    let overturning = model.overturning.as_ref().expect("the overturning");
    let reference = overturning.reference.as_ref().expect("the thermocline");
    let capped: Vec<bool> = (0..n)
        .map(|i| {
            ocean[i]
                && overturning.divergence[month][i] > 0.0
                && whole[i] >= t_fz
                && whole[i] < model.deep_water_k() + reference.excess_k[i]
                && reference.months[month][i] > 0.0
        })
        .collect();
    let outside = (0..n).filter(|&i| capped[i] && !around_the_cold[i]).count();
    println!("{outside} capped cells with a reference heat among the other cells");
    let [seas, iced, ..] = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(seas > 10 && iced > 10 && outside > 10);
    let with_capped: Vec<bool> = (0..n).map(|i| around_the_cold[i] || capped[i]).collect();
    let [more, ..] =
        check_frozen_substep(&model, &insolation, month, (&state, &whole), &with_capped);
    assert_eq!(more, seas + outside);
    // Review round 2 of the ticket, as the single layer's test: a guess
    // that lifts the capped frozen seas' surfaces 1 K above `T_ref,i`, and a
    // start at which the capped other cells away from the frozen seas lie
    // 1 K above `T_ref,i` (their surfaces), each within
    // `FROZEN_STEP_BOUND_K` of the whole sub-step, the first in at least two
    // iterations.
    let next_to = |i: usize, set: &[bool]| {
        world
            .grid
            .neighbors(i as u32)
            .iter()
            .any(|&j| set[j as usize])
    };
    let lifted = |i: usize| model.deep_water_k() + reference.excess_k[i] + 1.0;
    let far: Vec<bool> = (0..n)
        .map(|i| capped[i] && !around_the_cold[i] && !next_to(i, &around_the_cold))
        .collect();
    let mut lifted_start = state.clone();
    for i in (0..n).filter(|&i| far[i]) {
        lifted_start[i] = lifted(i);
    }
    let far = far.iter().filter(|&&f| f).count();
    for (mask, around_start, lift_guess) in [
        (&with_capped, &state, true),
        (&around_the_cold, &lifted_start, false),
    ] {
        let nodes = <SeaSurfaceModel as FrozenSeasons>::frozen_nodes(&model, mask);
        let frozen = FrozenSeas::new(&nodes);
        let hierarchy = SeaSurfaceModel::frozen_hierarchy(&model, &frozen);
        let expected = gather(&frozen, &whole);
        let guess: Vec<f64> = frozen
            .cells()
            .iter()
            .map(|&k| {
                if k < n && capped[k] {
                    lifted(k)
                } else {
                    whole[k]
                }
            })
            .collect();
        let mut values = gather(&frozen, &state);
        let (iterations, settled) = model.frozen_substep(
            &frozen,
            (&hierarchy, &mut None),
            FrozenStep {
                month,
                insolation_w_m2: &insolation[month],
                around_k: (around_start, &whole),
                guess: lift_guess.then_some(guess.as_slice()),
            },
            &mut values,
        );
        let difference = largest_difference_k(&values, &expected);
        println!(
            "{}: {iterations} Newton iterations, settled {settled}, {difference:.2e} K from the \
             whole sub-step",
            if lift_guess {
                "the capped frozen seas guessed above T_ref".to_string()
            } else {
                format!("{far} capped other cells above T_ref at the start")
            }
        );
        assert!(settled && (!lift_guess || iterations >= 2));
        assert!(difference <= FROZEN_STEP_BOUND_K, "{difference:e}");
    }
    assert!(far > 10, "{far}");
}

#[test]
fn the_other_cells_answer_the_change_of_the_frozen_seas_air() {
    // Ticket M4-38 (module documentation, "The mixed layer"): after the
    // frozen seas' annual means change, the other cells answer the change of
    // their air nodes through the single layer's annual operator, as the
    // single layer's `frozen_answer` answers a change of its cells, and each
    // air node is shifted with its cell. Earth's world on 2,000 cells with
    // the mixed layer, the seas under full ice in a year from its warm
    // start: a change of 1 K at their air nodes and of 0.5 K at their
    // surfaces gives every cell the single layer's answer to 1 K at the
    // frozen seas, bit for bit, every air node its cell's, and 0 at the
    // frozen nodes; a change of the surfaces alone moves no node.
    let (_, model, insolation) = earth_two_2k();
    let n = model.len();
    let (substeps, _, end) = first_year(&model, &insolation);
    let mask = model.balance().frozen_seas(&end, &substeps);
    let count = mask.iter().filter(|&&f| f).count();
    assert!(count > 20, "{count} frozen seas");
    let nodes = <SeaSurfaceModel as FrozenSeasons>::frozen_nodes(&model, &mask);
    let annual = model.annual_multigrid();
    let others = energy_balance::without_held(annual.matrix(), &mask);
    let change: Vec<f64> = (0..model.state_len())
        .map(|k| match (nodes[k], k < n) {
            (true, true) => 0.5,
            (true, false) => 1.0,
            (false, _) => 0.0,
        })
        .collect();
    let answer =
        <SeaSurfaceModel as FrozenSeasons>::answer(&model, (&others, &annual), &mask, &change);
    let ones: Vec<f64> = mask.iter().map(|&f| if f { 1.0 } else { 0.0 }).collect();
    let cells = energy_balance::frozen_answer(&model, (&others, &annual), &mask, &ones);
    assert_eq!(answer.len(), model.state_len());
    let mut largest = 0.0_f64;
    for i in 0..n {
        assert_eq!(answer[i].to_bits(), cells[i].to_bits(), "cell {i}");
        if let Some(k) = model.air_node(i) {
            assert_eq!(answer[k].to_bits(), cells[i].to_bits(), "air of {i}");
        }
        if mask[i] {
            assert_eq!(answer[i].to_bits(), 0.0_f64.to_bits(), "cell {i}");
        }
        largest = largest.max(answer[i]);
    }
    println!("{count} frozen seas; the others' answer up to {largest:.3} K");
    assert!(largest > 0.1);
    let surfaces: Vec<f64> = (0..model.state_len())
        .map(|k| if nodes[k] && k < n { 1.0 } else { 0.0 })
        .collect();
    let none =
        <SeaSurfaceModel as FrozenSeasons>::answer(&model, (&others, &annual), &mask, &surfaces);
    assert!(none.iter().all(|&a| a == 0.0));
}

#[test]
fn the_two_layers_run_partial_years() {
    // Ticket M4-38 (module documentation, "The mixed layer"; until then the
    // two layers ran none, `the_two_layers_run_no_partial_years`): after a
    // year from the warm start of Earth's world on 2,000 cells and its
    // balance step, the seas under full ice run partial years with their air
    // nodes; every other node keeps the shift of its step and its answer,
    // each air node of an open sea moved as its cell (within 10⁻⁹ K: the
    // same shifts added to other ends), and the frozen nodes start from the
    // end of their last partial year.
    let (_, model, insolation) = earth_two_2k();
    let n = model.len();
    let annual = model.annual_multigrid();
    let (substeps, start, end) = first_year(&model, &insolation);
    let mut t = end.clone();
    <SeaSurfaceModel as Seasons>::balance_year(
        &model,
        &annual,
        &start,
        &mut t,
        &substeps,
        &insolation,
    );
    let mask = model.balance().frozen_seas(&end, &substeps);
    let frozen = mask.iter().filter(|&&f| f).count();
    let stepped = t.clone();
    let years = <SeaSurfaceModel as Seasons>::partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
        &mut PartialYearsHistory::new(),
    );
    let (mut moved_seas, mut moved_air, mut answered, mut largest) = (0, 0, 0, 0.0_f64);
    for i in 0..n {
        let k = model.air_node(i);
        let shift = t[i] - stepped[i];
        if mask[i] {
            let k = k.expect("a sea");
            moved_seas += usize::from(t[i].to_bits() != stepped[i].to_bits());
            moved_air += usize::from(t[k].to_bits() != stepped[k].to_bits());
        } else {
            answered += usize::from(shift != 0.0);
            largest = largest.max(shift.abs());
            if let Some(k) = k {
                let air = t[k] - stepped[k];
                assert!(
                    (air - shift).abs() <= 1e-9,
                    "air of {i}: {air} against {shift}"
                );
            }
        }
    }
    println!(
        "{frozen} frozen seas, {years} partial years: {moved_seas} seas and {moved_air} of their \
         air nodes moved; {answered} other cells answered, by up to {largest:.3} K"
    );
    assert!(frozen > 20);
    assert!(years > 1);
    assert!(moved_seas > frozen / 2 && moved_air > frozen / 2);
    assert!(answered > 0 && largest > 0.01);
}

#[test]
fn partial_years_keep_the_two_layers_periodic_state() {
    // Ticket M4-38, as the single layer's
    // `partial_years_keep_the_sea_surface_s_periodic_state`: at a periodic
    // state the frozen nodes' partial year is their year and the other
    // nodes' answer 0, so the partial years stop after one and leave the
    // next start where the year ends. Earth's world on 2,000 cells with the
    // mixed layer run to 10⁻⁵ K (the years' changes of the two layers stop
    // falling at about 10⁻⁶ K, the precision of the solves at the air nodes;
    // ticket M4-12), its last year again from its start, its balance step,
    // then the partial years: one, every node within 10⁻⁵ K of the year's
    // end (measured 1.0 × 10⁻⁶ K, 243 frozen seas).
    let (_, model, insolation) = earth_two_2k();
    let (state, start) = energy_balance::periodic_run(&model, &insolation, None, true, 1e-5, 1_000);
    assert!(state.converged);
    let annual = model.annual_multigrid();
    let mut t = start.clone();
    let mut substeps = energy_balance::year_substeps(true);
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            q,
            energy_balance::month_substeps(&mut substeps, k),
        );
    }
    let end = t.clone();
    <SeaSurfaceModel as Seasons>::balance_year(
        &model,
        &annual,
        &start,
        &mut t,
        &substeps,
        &insolation,
    );
    let frozen = model
        .balance()
        .frozen_seas(&end, &substeps)
        .iter()
        .filter(|&&f| f)
        .count();
    let years = <SeaSurfaceModel as Seasons>::partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
        &mut PartialYearsHistory::new(),
    );
    let moved = largest_difference_k(&end, &t);
    println!(
        "{} years to 10⁻⁵ K; {frozen} frozen seas, {years} partial years, the next start within \
         {moved:.2e} K of the year's end",
        state.years
    );
    assert!(frozen > 20);
    assert_eq!(years, 1);
    assert!(moved <= 1e-5, "{moved:e}");
}

#[test]
fn the_balance_step_shifts_each_air_node_with_its_cell() {
    // The balance step of the two layers (module documentation, "The mixed
    // layer") is the single layer's step on the cells, whose annual
    // operator is the limit γ → ∞ of the two layers', on the drift of each
    // ocean cell's column (ticket M4-35), and each air node is shifted by
    // its cell's shift: after a year from the warm start of Earth's world on
    // 2,000 cells, the cells moved as the single layer's step moves the same
    // record of the cells on the columns' drift, bit for bit, and every air
    // node by its cell's shift. The drift itself is checked by hand in
    // `the_two_layers_step_on_the_column_s_energy`.
    let (_, model, insolation) = earth_two_2k();
    let n = model.len();
    let annual = model.annual_multigrid();
    let mut t = model.warm_start(&insolation);
    let start = t.clone();
    let mut substeps = energy_balance::year_substeps(true);
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            q,
            energy_balance::month_substeps(&mut substeps, k),
        );
    }
    let end = t.clone();
    model.balance_two_layer(&annual, &start, &mut t, &substeps, &insolation);
    let cells: Vec<Vec<f64>> = substeps.iter().map(|s| s[..n].to_vec()).collect();
    let mut expected = end[..n].to_vec();
    energy_balance::balance_step_from_drift(
        model.balance(),
        (&annual, false),
        model.column_drift(&start, &end),
        &mut expected,
        &cells,
        &insolation,
    );
    let (mut shifted, mut largest) = (0, 0.0_f64);
    for i in 0..n {
        assert_eq!(t[i].to_bits(), expected[i].to_bits(), "cell {i}");
        if let Some(k) = model.air_node(i) {
            let shifted_air = end[k] + (expected[i] - end[i]);
            assert_eq!(t[k].to_bits(), shifted_air.to_bits(), "air of {i}");
        }
        shifted += usize::from(expected[i].to_bits() != end[i].to_bits());
        largest = largest.max((expected[i] - end[i]).abs());
    }
    println!("{shifted} cells shifted, by up to {largest:.3} K");
    assert!(shifted > n / 2 && largest > 0.1);
}

#[test]
fn the_two_layers_step_on_the_column_s_energy() {
    // Ticket M4-35, criterion 1. A planet of 2,000 cells (three of them land
    // 1,000 m above the sea) without diffusion (D = 0), currents or
    // upwelling, warm enough to hold no snow or ice: its annual operator is
    // `B a`, the sunlight does not change with a shift, and the balance step
    // of a year from `x` to `y` shifts each cell by its drift over `B a`.
    // The drift of an ocean cell is that of its column's energy,
    //
    //   a φ(z) [(C − C_air)(y_o − x_o) + C_air (y_a − x_a)] / P,
    //   φ(z) = z / (e^z − 1),  z = B P / C,
    //
    // (C the cell's heat capacity, C − C_air its surface node's and C_air
    // its air node's, P the year), so the shift is
    // [(C − C_air) Δ_o + C_air Δ_a] / (C (e^z − 1)), by hand with std's exp;
    // a land cell's is the single layer's, Δ / (e^z − 1) with C = C_air.
    // The surfaces warm by 1 K over the year, their air by 0.2 K (even
    // cells) or with them by 1 K (odd cells, whose column drifts as the
    // single layer's cell: the two drifts within 10⁻¹² of each other), the
    // land by 1 K. Every node shifted within 10⁻⁹ K of the hand values, the
    // air node by its cell's shift. M4-12's step took the surface's drift
    // for the whole cell's, which overshoots where the air holds much of
    // the column and lags its sea (finding 1 of the ticket; corner 112).
    let p = EnergyBalanceParams {
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let land = [0, 1, 2];
    let (grid, model) = small_planet(&p, &land, no_upwelling(2_000));
    let n = grid.len();
    let mut start = model.state_of(&vec![290.0; n]);
    let mut end = model.state_of(&vec![291.0; n]);
    for i in 0..n {
        if let Some(k) = model.air_node(i) {
            start[k] = 289.0;
            end[k] = if i % 2 == 0 { 289.2 } else { 290.0 };
        }
    }
    let year = PlanetParams::earth().orbital_period_s;
    let b = p.olr_slope_w_m2_k;
    let c_air = p.land_heat_capacity_j_m2_k;
    let c_ocean = p.ocean_heat_capacity_j_m2_k;
    let lag = |c: f64| (b * year / c).exp() - 1.0;
    let drift = model.column_drift(&start, &end);
    let single = model.balance().drift(&start[..n], &end[..n]);
    for i in (0..n).filter(|&i| i % 2 == 1 && model.air_node(i).is_some()) {
        assert!(
            (drift[i] - single[i]).abs() <= 1e-12 * single[i].abs(),
            "cell {i}"
        );
    }
    let insolation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![300.0; n]);
    let record = vec![end.clone(); energy_balance::YEAR_SUBSTEPS];
    let annual = model.annual_multigrid();
    let mut stepped = end.clone();
    model.balance_two_layer(&annual, &start, &mut stepped, &record, &insolation);
    let mut worst = 0.0_f64;
    for i in 0..n {
        let expected = match model.air_node(i) {
            Some(k) => {
                let heat = (c_ocean - c_air) * (end[i] - start[i]) + c_air * (end[k] - start[k]);
                heat / (c_ocean * lag(c_ocean))
            }
            None => (end[i] - start[i]) / lag(c_air),
        };
        worst = worst.max((stepped[i] - end[i] - expected).abs());
        if let Some(k) = model.air_node(i) {
            worst = worst.max((stepped[k] - end[k] - expected).abs());
        }
    }
    println!(
        "largest difference from the hand values {worst:e} K; shifts {:.6} K (air with 0.2 K), \
         {:.6} K (air with its sea), land {:.6} K",
        stepped[4] - end[4],
        stepped[3] - end[3],
        stepped[0] - end[0]
    );
    assert!(worst <= 1e-9, "{worst:e}");
}

#[test]
fn the_months_give_the_air_temperature() {
    // Ticket M4-35: a month of the two layers gives each cell's sea-level
    // air temperature, the trapezoidal mean of the ends of the month's
    // sub-steps of its diffusing node (the air node over the ocean, the
    // cell itself on land), the same mean as the cells', and the cells'
    // means of `month_recording`, bit for bit; with a single layer none, and
    // the same means. A warm planet of 2,000 cells (three of them land)
    // under a uniform 300 W/m², its air 1 K under its sea at the start; the
    // reference is four sub-steps of `substep` from the same state.
    let p = EnergyBalanceParams::earth();
    let land = [0, 1, 2];
    let (grid, model) = small_planet(&p, &land, no_upwelling(2_000));
    let n = grid.len();
    let mut state = model.state_of(&vec![290.0; n]);
    for i in 0..n {
        if let Some(k) = model.air_node(i) {
            state[k] = 289.0;
        }
    }
    let q = vec![300.0; n];
    let mut by_month = state.clone();
    let (cells, air) = model.month_with_air(0, &mut by_month, &q, &mut []);
    let air = air.expect("the air of the two layers");
    let mut by_steps = state.clone();
    let nodes: Vec<usize> = (0..n).map(|i| model.air_node(i).unwrap_or(i)).collect();
    let mut sum: Vec<f64> = (0..n).map(|i| 0.5 * by_steps[i]).collect();
    let mut sum_air: Vec<f64> = nodes.iter().map(|&k| 0.5 * by_steps[k]).collect();
    for step in 0..energy_balance::SUBSTEPS_PER_MONTH {
        model.substep(0, &mut by_steps, &q);
        let weight = if step + 1 == energy_balance::SUBSTEPS_PER_MONTH {
            0.5
        } else {
            1.0
        };
        for i in 0..n {
            sum[i] += weight * by_steps[i];
            sum_air[i] += weight * by_steps[nodes[i]];
        }
    }
    let steps = energy_balance::SUBSTEPS_PER_MONTH as f64;
    assert_eq!(by_month, by_steps);
    let mut recorded = state.clone();
    assert_eq!(cells, model.month_recording(0, &mut recorded, &q, &mut []));
    let mut warmer = 0;
    for i in 0..n {
        assert_eq!(cells[i].to_bits(), (sum[i] / steps).to_bits(), "cell {i}");
        assert_eq!(air[i].to_bits(), (sum_air[i] / steps).to_bits(), "air {i}");
        if land.contains(&i) {
            assert_eq!(air[i].to_bits(), cells[i].to_bits(), "land {i}");
        } else {
            warmer += usize::from(cells[i] > air[i]);
        }
    }
    println!("{warmer} of {} seas warmer than their air", n - land.len());
    assert_eq!(warmer, n - land.len());
    // A single layer gives no air, and the same months.
    let balance = model.balance().clone();
    let single = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        &grid,
        PlanetParams::earth().radius_m,
        &vec![0.0; entries(&grid)],
        no_upwelling(n),
    );
    let mut a = vec![290.0; n];
    let mut b = a.clone();
    let (means, none) = single.month_with_air(0, &mut a, &q, &mut []);
    assert!(none.is_none());
    assert_eq!(means, single.month(0, &mut b, &q));
    assert_eq!(a, b);
}

// ---------------------------------------------------------------------------
// Earth.

#[test]
fn earth_with_a_mixed_layer_swings_with_the_seasons() {
    // Criterion 2, ticket M4-02's criterion 2 on the sea surface with the
    // mixed layer: in every 10° band between 30° and 60° of either
    // hemisphere with 20 cells of each, the seasonal range (warmest less
    // coldest month, surface) of land at least 1,000 km from the sea at
    // least twice that of ocean at least 1,000 km from land; at least two
    // bands qualify on 40,000 cells (measured: ratios 4.13 to 5.41 in five
    // bands; 4.93 and 5.41 in two on 10,000). Printed besides: the seasonal
    // range of the frozen ocean north of 70° N, which the two layers widened
    // with the winter inversion's shares at sea (measured 37.1 K against
    // 33.5 K with one layer, 33.8 against 28.9 K on 10,000 cells; observed
    // about 33–34 K) until ticket M4-37 took them on land only: 32.85 K
    // against 33.22 K with one layer, and 29.33 against 28.57 K on 10,000
    // cells. Measured since ticket M4-37: ratios 4.06, 4.05, 5.32, 5.10 and
    // 4.34 on 40,000 cells, 5.38 and 4.89 on 10,000. Since the Ekman
    // overturning of ticket M4-49, with `A` and `D` fitted again: 4.65, 5.17,
    // 6.53, 6.19 and 3.63 on 40,000 cells, 6.90 and 6.38 on 10,000; the
    // frozen ocean 39.28 K (the single layer 46.19 K), 35.61 K on 10,000.
    // Since the equatorial easterly and the thermocline of ticket M4-52, with
    // `A` and `D` fitted again: 4.60, 4.67, 6.01, 5.72 and 3.92 on 40,000
    // cells, 6.19 and 5.76 on 10,000; the frozen ocean 36.42 K (the single
    // layer 41.08 K), 32.52 K (37.67 K) on 10,000. Since the lateral mixing
    // of the mixed layer of ticket M4-54: 4.72, 4.65, 5.99, 5.75 and 4.41 on
    // 40,000 cells, 6.15 and 5.73 on 10,000; the frozen ocean 35.90 K, 31.70 K on
    // 10,000.
    // Since ticket M4-37 the shared run of the sea surface
    // (`test_worlds::earth_sea_reference`) has the mixed layer, and the
    // single layer is `earth_single_sea_reference`.
    let run = earth_reference();
    let two = earth_sea_reference();
    let grid = &run.world.grid;
    let ocean = two.model.balance().ocean();
    let reach = (1.0e6 / PlanetParams::earth().radius_m).cos();
    let positions = grid.positions();
    let range = |t: &Temperature, i: usize| {
        let (lo, hi) = t
            .surface_k
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), m| {
                (lo.min(m[i]), hi.max(m[i]))
            });
        hi - lo
    };
    let far = |i: usize| {
        let p = positions[i];
        (0..grid.len()).all(|j| ocean[j] == ocean[i] || p.dot(positions[j]) < reach)
    };
    let mut qualifying = 0;
    for lo in [-60.0, -50.0, -40.0, 30.0, 40.0, 50.0] {
        let (mut land, mut sea) = (Vec::new(), Vec::new());
        for (i, &sea_cell) in ocean.iter().enumerate() {
            let lat = latitude_deg(grid, i);
            if lat >= lo && lat < lo + 10.0 && far(i) {
                if sea_cell {
                    sea.push(range(&two.temperature, i));
                } else {
                    land.push(range(&two.temperature, i));
                }
            }
        }
        if land.len() < 20 || sea.len() < 20 {
            continue;
        }
        qualifying += 1;
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        let (l, s) = (mean(&land), mean(&sea));
        println!(
            "{lo}° to {}°: interior {l:.2} K, open ocean {s:.2} K, ratio {:.2}",
            lo + 10.0,
            l / s
        );
        assert!(l >= 2.0 * s, "{lo}°: {l} against {s}");
    }
    if !cfg!(debug_assertions) {
        assert!(qualifying >= 2);
    }
    let single = &earth_single_sea_reference().temperature;
    let (mut sum, mut sum1, mut area) = (0.0, 0.0, 0.0);
    for i in (0..grid.len()).filter(|&i| ocean[i] && latitude_deg(grid, i) >= 70.0) {
        let a = grid.area_sr(i as u32);
        sum += a * range(&two.temperature, i);
        sum1 += a * range(single, i);
        area += a;
    }
    println!(
        "the frozen ocean north of 70° N swings by {:.2} K (single layer {:.2} K)",
        sum / area,
        sum1 / area
    );
}

#[test]
fn the_two_layers_close_their_budget_in_every_substep() {
    // Criterion 3: Earth on 10,000 cells, a year from the warm start; the
    // advection, the upwelling with its return and the air–sea exchange
    // create no heat, so the storage of both layers equals the sunlight
    // absorbed less the radiation emitted in every sub-step within 10⁻⁵
    // W/m² (prototype 6 × 10⁻⁷), while upwelling takes and returns more than
    // 1 W/m² and the sea gives the air its heat.
    let run = earth_10k();
    let two = earth_sea_10k();
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let (worst, upwelled, exchanged) = year_budget(&two.model, &insolation);
    println!(
        "largest imbalance {worst:e} W/m², upwelling up to {upwelled:.3} W/m², exchange up to \
         {exchanged:.3} W/m²"
    );
    assert!(worst <= 1e-5);
    assert!(upwelled > 1.0);
    assert!(exchanged > 0.1);
}
