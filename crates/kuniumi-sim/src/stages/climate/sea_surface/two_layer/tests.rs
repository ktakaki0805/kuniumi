//! Tests of the mixed layer under the air (ticket M4-12).
//!
//! Reference values are closed forms worked out in the tests (the 2 × 2
//! backward-Euler system of a cell and its air, the upwelling of one cell
//! and the return of its heat), the single layer of tickets M4-05 to M4-34
//! (the limit `γ → ∞`) and North & Coakley's observed sea-level
//! temperature (NCC81 Table 1). The criteria of the ticket:
//!
//! - criterion 1: `earth_fronts_with_a_mixed_layer`;
//! - criterion 2: `earth_with_a_mixed_layer_stays_calibrated`,
//!   `earth_with_a_mixed_layer_swings_with_the_seasons`,
//!   `earth_with_a_mixed_layer_converges`,
//!   `extreme_planets_stay_finite_with_a_mixed_layer`;
//! - criterion 3: `a_cell_and_its_air_exchange_heat_by_hand`,
//!   `upwelling_cools_the_mixed_layer_and_returns_the_heat_by_area`,
//!   `the_advection_of_the_mixed_layer_conserves_heat_in_a_closed_basin`,
//!   `the_two_layers_close_their_budget_in_every_substep`,
//!   `a_strong_coupling_is_the_single_layer`;
//! - criterion 4: `golden_fingerprint_of_earth_two_layer_sea_surface`;
//!   besides, the periodic state's machinery:
//!   `the_balance_step_shifts_each_air_node_with_its_cell`,
//!   `the_two_layers_run_no_partial_years`.
//!
//! The Earth tests share one run of the Earth-parameter world of seed 1
//! with the temperatures of its energy balance alone (ticket M4-02), its
//! winds (M4-03) and currents (M4-04), the setup of ticket M4-05: 40,000
//! cells in release builds and 10,000 in debug builds.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_math::rng::fnv1a64;
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::{PlanetParams, Settings, World};

use super::super::{SeaSurfaceModel, SeaSurfaceParams, coastal_upwelling_m3_s};
use crate::stages::climate::energy_balance::{
    self, EnergyBalance, EnergyBalanceParams, MAX_YEARS, PERIODIC_TOLERANCE_K, Seasons,
    Temperature, largest_difference_k, monthly_temperature,
};
use crate::stages::climate::insolation::{MONTHS, monthly_insolation, monthly_zenith_cosine};
use crate::stages::climate::ocean::{OceanModel, OceanParams, WindStress};
use crate::stages::climate::test_worlds::{
    Run, coast_means, earth_10k, earth_reference, earth_sea_reference, sea_model_with, water,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// The sea surface's parameters with the mixed layer.
fn mixed() -> SeaSurfaceParams {
    SeaSurfaceParams::with_mixed_layer()
}

/// Heights of a mask: −1,000 m in the ocean, +1,000 m on land (sea level 0).
fn heights_of(ocean: &[bool]) -> Vec<f64> {
    ocean
        .iter()
        .map(|&o| if o { -1_000.0 } else { 1_000.0 })
        .collect()
}

/// No upwelling in any month.
fn no_upwelling(n: usize) -> [Vec<f64>; MONTHS] {
    core::array::from_fn(|_| vec![0.0; n])
}

/// The number of CSR entries of a grid.
fn entries(grid: &SphereGrid) -> usize {
    (0..grid.len())
        .map(|i| grid.neighbors(i as u32).len())
        .sum()
}

/// Latitude of cell `i` in degrees.
fn latitude_deg(grid: &SphereGrid, i: usize) -> f64 {
    coords::lat_lon(grid.position(i as u32)).0 / DEG
}

/// The annual mean of twelve monthly fields.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// The world of `params` on `cells` cells (seed 1) through the Crust stage.
fn world_of(params: &PlanetParams, cells: u32) -> World {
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
fn sea_of(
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
    // T̄_a = 270 K, 3.39 W m⁻² K⁻¹, so 23.4 to their three figures.
    let longwave = 4.0 * 0.76 * 5.670_374_419e-8 * 270.0_f64.powi(3);
    assert!((20.0 + longwave - 23.4).abs() < 0.05, "{longwave}");
    assert_eq!(
        SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K.to_bits(),
        23.4_f64.to_bits()
    );
    let earth = SeaSurfaceParams::earth();
    assert!(earth.air_sea_coupling_w_m2_k.is_infinite() && !earth.has_mixed_layer());
    let two = SeaSurfaceParams::with_mixed_layer();
    assert_eq!(two.air_sea_coupling_w_m2_k.to_bits(), 23.4_f64.to_bits());
    assert!(two.has_mixed_layer());
    assert_eq!(
        SeaSurfaceParams {
            air_sea_coupling_w_m2_k: f64::INFINITY,
            ..two
        },
        earth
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
    let transport = vec![0.0; entries(&grid)];
    let model = SeaSurfaceModel::new(
        balance,
        &mixed(),
        &grid,
        earth.radius_m,
        &transport,
        upwelling,
    );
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
    // run from its own warm start to 10⁻³ K.
    let params = PlanetParams::earth();
    let world = world_of(&params, 2_000);
    let (single, insolation) = sea_of(&params, &world, &SeaSurfaceParams::earth());
    let strong = SeaSurfaceParams {
        air_sea_coupling_w_m2_k: 1e5,
        ..mixed()
    };
    let (two, _) = sea_of(&params, &world, &strong);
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

#[test]
fn the_two_layers_run_no_partial_years() {
    // The partial years of the frozen seas (tickets M4-32 to M4-34) are not
    // run with the mixed layer (module documentation, "The mixed layer"):
    // after a year from the warm start of Earth's world on 2,000 cells and
    // its balance step, with seas under full ice, the next start is left as
    // it is; the single layer of the same world runs them.
    let (_, model, insolation) = earth_two_2k();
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
    let stepped = t.clone();
    let years = <SeaSurfaceModel as Seasons>::partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
    );
    println!("{frozen} frozen seas, {years} partial years");
    assert!(frozen > 20);
    assert_eq!(years, 0);
    assert_eq!(t, stepped);
    // The single layer of the same world runs them.
    let params = PlanetParams::earth();
    let (single, _) = sea_of(
        &params,
        &world_of(&params, 2_000),
        &SeaSurfaceParams::earth(),
    );
    let annual = single.annual_multigrid();
    let mut t = single.warm_start(&insolation);
    let mut substeps = energy_balance::year_substeps(true);
    for (k, q) in insolation.iter().enumerate() {
        single.month_recording(
            k,
            &mut t,
            q,
            energy_balance::month_substeps(&mut substeps, k),
        );
    }
    let end = t.clone();
    let years = <SeaSurfaceModel as Seasons>::partial_years(
        &single,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
    );
    assert!(years > 0);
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
        &SeaSurfaceParams::earth(),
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

/// Earth's sea surface with the mixed layer on a run: the model and its
/// periodic state.
struct EarthTwo {
    model: SeaSurfaceModel,
    temperature: Temperature,
}

/// The sea surface with the mixed layer of the run `run`, with the winds
/// and currents of its energy balance alone.
fn earth_two(run: &Run) -> EarthTwo {
    let params = PlanetParams::earth();
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = sea_model_with(
        &params,
        &run.world.grid,
        (heights, run.world.sea_level_m),
        &run.temperature,
        &mixed(),
    );
    let temperature = model.periodic_state(&monthly_insolation(&params, &run.world.grid));
    EarthTwo { model, temperature }
}

/// The sea surface with the mixed layer of the 10,000-cell run, once.
fn earth_two_10k() -> &'static EarthTwo {
    static TWO: OnceLock<EarthTwo> = OnceLock::new();
    TWO.get_or_init(|| earth_two(earth_10k()))
}

/// The sea surface with the mixed layer of the run of the criteria: 40,000
/// cells in release builds, the 10,000 cells of [`earth_two_10k`] in debug
/// builds.
fn earth_two_reference() -> &'static EarthTwo {
    static TWO: OnceLock<EarthTwo> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_two_10k()
    } else {
        TWO.get_or_init(|| earth_two(earth_reference()))
    }
}

#[test]
fn earth_fronts_with_a_mixed_layer() {
    // Criterion 1, ticket M4-05's measure: the annual-mean sea-surface
    // temperature (the water's, max(T, T_fz)) of the eastern-boundary cells
    // (the west coasts of continents) less that of the western-boundary
    // cells (the east coasts). With the mixed layer (γ = 23.4 W m⁻² K⁻¹) the
    // subtropical west coasts are colder by at least 1.5 K in 15–30° N and
    // 2.5 K in 15–30° S, and in 45–65° N and 45–65° S the eastern sides of
    // the oceans warmer by at least 1 K, on 40,000 and on 10,000 cells,
    // and every contrast stronger than the single layer's (measured:
    // −2.20, −3.36, +2.50, +5.10 K on 40,000 cells and −2.08, −3.47, +2.97,
    // +6.97 K on 10,000, as in the prototype; the single layer −0.76,
    // −1.33, +0.69, +2.58 K and −0.56, −1.80, +2.38, +4.15 K; observed:
    // 4–8 K in the subtropics, which no γ reaches with these currents).
    let run = earth_reference();
    let two = earth_two_reference();
    let single = earth_sea_reference();
    let grid = &run.world.grid;
    let ocean = two.model.balance().ocean();
    let t_fz = two.model.params().freezing_temperature_k;
    let with = water(&two.temperature.sea_level_k, t_fz);
    let without = water(&single.temperature.sea_level_k, t_fz);
    for (lo, hi, sign, least) in [
        (15.0, 30.0, -1.0, 1.5),
        (-30.0, -15.0, -1.0, 2.5),
        (45.0, 65.0, 1.0, 1.0),
        (-65.0, -45.0, 1.0, 1.0),
    ] {
        let (west, east) = coast_means(grid, ocean, &with, lo, hi);
        let (w0, e0) = coast_means(grid, ocean, &without, lo, hi);
        println!(
            "{lo}..{hi}: west coasts {west:.2} K, east coasts {east:.2} K (difference {:+.2} K; \
             the single layer {:+.2} K)",
            west - east,
            w0 - e0
        );
        assert!(sign * (west - east) >= least);
        assert!(sign * (west - east) > sign * (w0 - e0));
    }
}

/// The global mean of the annual-mean surface temperature, the `P₂`
/// coefficient `5 ⟨T P₂⟩` of the annual-mean sea-level temperature, and the
/// largest departure of a 10° band's zonal mean from North & Coakley's fit
/// `14.9 − 28.0 P₂(sin φ)` °C (NCC81 Table 1).
fn climate_summary(grid: &SphereGrid, t: &Temperature) -> (f64, f64, f64) {
    let sea_level = annual(&t.sea_level_k);
    let surface = annual(&t.surface_k);
    let p2 = |z: f64| 0.5 * (3.0 * z * z - 1.0);
    let (mut area, mut mean, mut coefficient) = (0.0, 0.0, 0.0);
    let mut bands = [[0.0; 3]; 18];
    for i in 0..grid.len() {
        let a = grid.area_sr(i as u32);
        let z = grid.position(i as u32).z;
        area += a;
        mean += a * surface[i];
        coefficient += a * sea_level[i] * p2(z);
        let b = (((latitude_deg(grid, i) + 90.0) / 10.0) as usize).min(17);
        bands[b][0] += a;
        bands[b][1] += a * sea_level[i];
        bands[b][2] += a * (273.15 + 14.9 - 28.0 * p2(z));
    }
    let worst = bands
        .iter()
        .fold(0.0_f64, |w, b| w.max(((b[1] - b[2]) / b[0]).abs()));
    (mean / area, 5.0 * coefficient / area, worst)
}

#[test]
fn earth_with_a_mixed_layer_stays_calibrated() {
    // Criterion 2, ticket M4-05's bounds with the single layer's A and D:
    // on the 40,000-cell world of the calibration the `P₂` coefficient within
    // 1 K of −28.0 K, the mean surface temperature within 1 K of 288.0 K and
    // every 10° band within 5 K of North & Coakley's fit (measured:
    // −28.81 K, 288.27 K, 4.54 K; the single layer −28.37 K, 287.90 K,
    // 4.14 K); on the 10,000-cell world of debug builds (another world)
    // within 2 K and 0.5 K of the energy balance alone (measured: −26.45 K
    // and 288.43 K against −26.18 K and 288.33 K).
    let run = earth_reference();
    let two = earth_two_reference();
    let grid = &run.world.grid;
    let (mean, p2, worst) = climate_summary(grid, &two.temperature);
    let (mean0, p20, worst0) = climate_summary(grid, &run.temperature);
    let (mean1, p21, worst1) = climate_summary(grid, &earth_sea_reference().temperature);
    println!(
        "mixed layer: mean surface {mean:.3} K, P₂ {p2:.3} K, worst band {worst:.2} K; single \
         layer {mean1:.3} K, {p21:.3} K, {worst1:.2} K; energy balance alone {mean0:.3} K, \
         {p20:.3} K, {worst0:.2} K"
    );
    if cfg!(debug_assertions) {
        assert!((p2 - p20).abs() <= 2.0);
        assert!((mean - mean0).abs() <= 0.5);
    } else {
        assert!((p2 + 28.0).abs() <= 1.0);
        assert!((mean - 288.0).abs() <= 1.0);
        assert!(worst <= 5.0);
    }
}

#[test]
fn earth_with_a_mixed_layer_swings_with_the_seasons() {
    // Criterion 2, ticket M4-02's criterion 2 on the sea surface with the
    // mixed layer: in every 10° band between 30° and 60° of either
    // hemisphere with 20 cells of each, the seasonal range (warmest less
    // coldest month, surface) of land at least 1,000 km from the sea at
    // least twice that of ocean at least 1,000 km from land; at least two
    // bands qualify on 40,000 cells (measured: ratios 4.13 to 5.41 in five
    // bands; 4.93 and 5.41 in two on 10,000). Printed besides: the seasonal
    // range of the frozen ocean north of 70° N, which the two layers widen
    // (measured 37.1 K against 33.5 K with one layer, 33.8 against 28.9 K on
    // 10,000 cells; observed about 33–34 K; ticket M4-37).
    let run = earth_reference();
    let two = earth_two_reference();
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
    let single = &earth_sea_reference().temperature;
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
fn earth_with_a_mixed_layer_converges() {
    // Criterion 2: periodic within 40 years with the balance step, without
    // the partial years (module documentation, "The mixed layer"; measured
    // 18 years on 40,000 and on 10,000 cells; the prototype's plain years
    // from the single layer's state took 35), every temperature finite and
    // positive.
    let two = earth_two_reference();
    let t = &two.temperature;
    println!("{} years, last change {:e} K", t.years, t.change_k);
    assert!(t.converged);
    assert!(t.years <= 40);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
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
    let two = earth_two_10k();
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

#[test]
fn extreme_planets_stay_finite_with_a_mixed_layer() {
    // Criterion 2: the planets at the corners of the v1 range of the single
    // layer's `extreme_planets_stay_finite` with the mixed layer (2,000
    // cells): 8 h at 0.1 bar, 240 h at 10 bar, a water world, a world
    // without ocean; every temperature finite and positive, the run periodic
    // or reported unconverged, and a year of sub-steps closing its budget
    // within 10⁻⁵ W/m².
    let earth = PlanetParams::earth();
    let planets = [
        (
            "8 h, 0.1 bar",
            PlanetParams {
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                ..earth.clone()
            },
            None,
        ),
        (
            "240 h, 10 bar",
            PlanetParams {
                rotation_period_s: 864_000.0,
                surface_pressure_pa: 1e6,
                ..earth.clone()
            },
            None,
        ),
        ("water world", earth.clone(), Some(true)),
        ("no ocean", earth.clone(), Some(false)),
    ];
    for (name, params, all) in planets {
        let world = world_of(&params, 2_000);
        let grid = &world.grid;
        let mut heights = world.field(SURFACE_HEIGHT).expect("heights").values.clone();
        if let Some(ocean) = all {
            heights = heights_of(&vec![ocean; grid.len()]);
        }
        let sea_level = if all.is_some() {
            0.0
        } else {
            world.sea_level_m
        };
        let temperature = monthly_temperature(&params, grid, &heights, sea_level);
        let model = sea_model_with(&params, grid, (&heights, sea_level), &temperature, &mixed());
        let insolation = monthly_insolation(&params, grid);
        let t = model.periodic_state(&insolation);
        let (lo, hi) = t
            .surface_k
            .iter()
            .flatten()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        println!(
            "{name}: {} years (converged {}), surface {lo:.1} to {hi:.1} K, {} nodes",
            t.years,
            t.converged,
            model.state_len()
        );
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert_eq!(month.len(), grid.len(), "{name}");
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
        assert_eq!(t.converged, t.change_k <= PERIODIC_TOLERANCE_K, "{name}");
        assert!(t.converged || t.years == MAX_YEARS, "{name}");
        let (worst, upwelling, _) = year_budget(&model, &insolation);
        println!("  largest imbalance {worst:e} W/m², upwelling up to {upwelling:.3} W/m²");
        assert!(worst <= 1e-5, "{name}");
    }
}

#[test]
fn golden_fingerprint_of_earth_two_layer_sea_surface() {
    // Criterion 4. Earth's world of seed 1 on 10,000 cells through the Crust
    // stage, the periodic state of its energy balance, its winds and
    // currents, and the periodic state of the sea surface with the mixed
    // layer: FNV-1a over the bits of the twelve monthly sea-level
    // temperatures and the twelve surface temperatures (f64, little-endian,
    // cells in index order); a second run gives the same bits. A change
    // means that the same world has a different sea surface with the mixed
    // layer. Recorded after the other tests passed and the images of
    // out/M4-12 were viewed.
    let run = earth_10k();
    let two = earth_two_10k();
    let t = &two.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    let again = two
        .model
        .periodic_state(&monthly_insolation(&PlanetParams::earth(), &run.world.grid));
    assert_eq!(&again, t);
    assert_eq!(fingerprint, GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_earth_two_layer_sea_surface`,
/// recorded in ticket M4-12 after the other tests passed and the images of
/// out/M4-12 were viewed (18 years).
/// Recorded again in ticket M4-35 (the balance step on the drift of each
/// column's energy: the periodic state within its tolerance, 18 years; no
/// world has the two layers yet; was 0xB189_DAF5_FD7F_022F) after the other
/// tests passed and the maps of out/M4-35 were viewed.
const GOLDEN_FINGERPRINT: u64 = 0x5B95_BF81_9CD4_D872;
