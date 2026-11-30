//! Tests of the Ekman overturning of the surface layer (ticket M4-36).
//!
//! Reference values are closed forms worked out in the tests (the Ekman
//! transport across a latitude under a zonal stress, the implicit step of
//! two cells joined by one Ekman flux, a hand-made heat convergence),
//! M4-05's coastal upwelling, and conservation identities. The criteria of
//! the ticket:
//!
//! - criterion 1: `earth_s_ocean_carries_heat_through_the_tropics`;
//! - criterion 2: `earth_s_equator_is_cold_in_the_coupled_loop`;
//! - criterion 3: `upwelling_and_subduction_by_hand`,
//!   `the_mixed_layer_conserves_the_overturning_s_heat`,
//!   `the_overturning_closes_its_budget_in_every_substep`,
//!   `the_heat_convergence_sums_to_zero`;
//! - criterion 4: `earth_with_the_overturning_converges`,
//!   `extreme_planets_stay_finite_with_the_overturning`,
//!   `without_the_option_the_model_is_m4_05_s`, and every golden value of
//!   the other tests unchanged;
//! - `golden_fingerprint_of_earth_overturning_sea_surface`.
//!
//! The deep water of ticket M4-44 (its criterion 4):
//! `the_deep_water_is_the_coldest_annual_mean_bounded`,
//! `upwelling_and_subduction_by_hand_with_a_deep_water`,
//! `a_frozen_cell_takes_the_heat_of_a_warm_deep_water`,
//! `the_mixed_layer_conserves_a_warm_deep_water_s_heat`,
//! `a_warm_deep_water_closes_every_budget`,
//! `with_the_freezing_point_as_its_deep_water_the_model_is_bit_for_bit` and
//! `the_heat_convergence_follows_the_deep_water`; the frozen sub-steps with
//! it in the sea surface's and the two layers' tests.
//!
//! The friction of the grid of ticket M4-45:
//! `the_overturning_friction_resolves_the_equatorial_layer`,
//! `a_fast_planet_s_equator_upwells_through_the_friction_of_the_grid` and
//! `the_coastal_upwelling_keeps_its_friction`.
//!
//! The Earth tests share the runs of
//! [`crate::stages::climate::test_worlds`] with the overturning: 40,000
//! cells in release builds, 10,000 (another world) in debug builds, where
//! the bounds stated in the tests apply.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_math::rng::fnv1a64;
use kuniumi_world::{PlanetParams, Settings};

use super::super::*;
use crate::stages::climate::coupling::Coupled;
use crate::stages::climate::energy_balance::{self, monthly_temperature};
use crate::stages::climate::insolation::monthly_zenith_cosine;
use crate::stages::climate::test_worlds::{
    earth_10k, earth_coupled_reference, earth_overturning_coupled_reference,
    earth_overturning_sea_10k, earth_overturning_sea_reference, earth_reference, earth_sea_10k,
    earth_sea_reference, overturning, sea_model_deep, sea_model_with, water,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// The 10,000-cell grid of seed 1, built once.
fn grid_10k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(10_000, 1).expect("grid"))
}

/// Latitude and longitude of cell `i` in degrees.
fn lat_lon_deg(grid: &SphereGrid, i: usize) -> (f64, f64) {
    let (lat, lon) = coords::lat_lon(grid.position(i as u32));
    (lat / DEG, lon / DEG)
}

/// The CSR offsets of a grid.
fn offsets(grid: &SphereGrid) -> Vec<usize> {
    let mut out = vec![0];
    for i in 0..grid.len() {
        out.push(out[i] + grid.neighbors(i as u32).len());
    }
    out
}

/// The CSR entry of cell `j` that points back to `i`.
fn reverse_entry(grid: &SphereGrid, offsets: &[usize], i: usize, j: usize) -> usize {
    let s = grid
        .neighbors(j as u32)
        .iter()
        .position(|&b| b as usize == i)
        .expect("symmetric neighbours");
    offsets[j] + s
}

/// Heights of a mask: −1,000 m in the ocean, +1,000 m on land (sea level 0).
fn heights_of(ocean: &[bool]) -> Vec<f64> {
    ocean
        .iter()
        .map(|&o| if o { -1_000.0 } else { 1_000.0 })
        .collect()
}

/// A uniform stress (Pa, east and north).
fn uniform_stress(grid: &SphereGrid, east: f64, north: f64) -> WindStress {
    WindStress {
        east_pa: vec![east; grid.len()],
        north_pa: vec![north; grid.len()],
    }
}

/// The ocean west of a continent between 0° and 60° E from 60° S to 60° N
/// (as the tests of ticket M4-05).
fn continent(grid: &SphereGrid) -> Vec<bool> {
    (0..grid.len())
        .map(|i| {
            let (lat, lon) = lat_lon_deg(grid, i);
            !(lon > 0.0 && lon < 60.0 && lat.abs() < 60.0)
        })
        .collect()
}

/// The single layer's parameters with the overturning.
fn single_overturning() -> SeaSurfaceParams {
    SeaSurfaceParams {
        ekman_overturning: true,
        ..SeaSurfaceParams::single_layer()
    }
}

/// The energy balance of Earth's parameters over the mask `ocean` of
/// `grid`, with the parameters `params`.
fn balance_of(grid: &SphereGrid, ocean: &[bool], params: &EnergyBalanceParams) -> EnergyBalance {
    let earth = PlanetParams::earth();
    EnergyBalance::new(
        params,
        grid,
        &heights_of(ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, grid),
    )
}

/// The same Ekman fluxes in every month.
fn every_month(fluxes: Vec<f64>) -> [Vec<f64>; MONTHS] {
    core::array::from_fn(|_| fluxes.clone())
}

/// The annual mean of twelve monthly fields.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

// ---------------------------------------------------------------------------
// The Ekman flux.

#[test]
fn the_ekman_fluxes_are_antisymmetric_and_stop_at_coasts() {
    // A varied stress over the ocean west of a continent: the flux of every
    // edge between two ocean cells is the other side's negated, bit for bit,
    // and every edge of a land cell carries exactly 0.
    let g = grid_10k();
    let ocean = continent(g);
    let stress = WindStress {
        east_pa: g.positions().iter().map(|p| 0.1 * (1.0 + p.x)).collect(),
        north_pa: g.positions().iter().map(|p| 0.05 * p.y).collect(),
    };
    let flux = ekman_flux_m3_s(
        &SeaSurfaceParams::earth(),
        &OceanParams::earth(),
        g,
        &ocean,
        &stress,
    );
    let off = offsets(g);
    assert_eq!(flux.len(), off[g.len()]);
    let (mut ocean_edges, mut land_edges) = (0, 0);
    for i in 0..g.len() {
        for (s, &j) in g.neighbors(i as u32).iter().enumerate() {
            let (k, back) = (off[i] + s, reverse_entry(g, &off, i, j as usize));
            if ocean[i] && ocean[j as usize] {
                assert_eq!(flux[k].to_bits(), (-flux[back]).to_bits(), "{i} to {j}");
                ocean_edges += 1;
            } else {
                assert_eq!(flux[k].to_bits(), 0.0_f64.to_bits(), "{i} to {j}");
                land_edges += 1;
            }
        }
    }
    println!("{ocean_edges} ocean and {land_edges} land entries");
    assert!(ocean_edges > 0 && land_edges > 0);
}

#[test]
fn equatorial_easterlies_upwell_at_the_equator() {
    // A water world under a uniform easterly stress τ_x = −0.05 Pa: the
    // Ekman transport is poleward on both sides of the equator,
    // M_y = −f T_x / (r_E² + f²) with T_x = τ_x/ρ₀ and f = 2Ω sin φ, and
    // zonally uniform, so the water that rises in the band |φ| < φ₀ is what
    // crosses its two edges, 2 · 2πR cos φ₀ · M_y(φ₀). Each cell takes its
    // own area, so the band's edge is the jagged outline of its cells around
    // φ₀; within 2 % at φ₀ = 10°, 20° and 30° on 10,000 cells (5° is about
    // two cells wide there and inside the friction's band). The model's
    // upwelling is the positive part of the divergence of its transports.
    let g = grid_10k();
    let ocean = vec![true; g.len()];
    let params = single_overturning();
    let ocean_params = OceanParams::earth();
    let stress = uniform_stress(g, -0.05, 0.0);
    let flux = ekman_flux_m3_s(&params, &ocean_params, g, &ocean, &stress);
    let off = offsets(g);
    let net: Vec<f64> = (0..g.len())
        .map(|i| flux[off[i]..off[i + 1]].iter().sum::<f64>())
        .collect();
    let r = params.ekman_friction_rate_per_s;
    let t = 0.05 / ocean_params.seawater_density_kg_m3;
    let across = |phi: f64| {
        let f = 2.0 * ocean_params.rotation_rate_rad_s * phi.sin();
        2.0 * 2.0 * PI * ocean_params.radius_m * phi.cos() * f * t / (r * r + f * f)
    };
    for lat in [10.0, 20.0, 30.0] {
        let risen: f64 = (0..g.len())
            .filter(|&i| lat_lon_deg(g, i).0.abs() < lat)
            .map(|i| net[i])
            .sum();
        let exact = across(lat * DEG);
        println!(
            "within {lat}°: {:.3} Sv against {:.3} Sv",
            risen / 1e6,
            exact / 1e6
        );
        assert!((risen - exact).abs() <= 0.02 * exact);
    }
    // The cells near the equator rise; poleward of the friction's band
    // (`|f| = r_E` at 2.3°) the poleward transport falls with latitude, so
    // the water sinks there: at 15–60° the cells that rise carry at most
    // 10⁻³ of what the others sink.
    let rising: f64 = (0..g.len())
        .filter(|&i| lat_lon_deg(g, i).0.abs() < 1.5)
        .map(|i| net[i])
        .sum();
    assert!(rising > 0.0);
    let (mut up, mut down, mut cells) = (0.0, 0.0, 0);
    for (i, &x) in net.iter().enumerate() {
        if (15.0..=60.0).contains(&lat_lon_deg(g, i).0.abs()) {
            if x > 0.0 {
                up += x;
                cells += 1;
            } else {
                down -= x;
            }
        }
    }
    println!(
        "15–60°: {cells} cells rise, {:.4} Sv; the others sink {:.3} Sv",
        up / 1e6,
        down / 1e6
    );
    assert!(down > 0.0 && up <= 1e-3 * down);
    let balance = balance_of(g, &ocean, &EnergyBalanceParams::earth());
    let model = SeaSurfaceModel::with_overturning(
        balance,
        &params,
        g,
        ocean_params.radius_m,
        &vec![0.0; flux.len()],
        every_month(flux),
    );
    let largest = net.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    for month in model.upwelling_m3_s() {
        for (w, x) in month.iter().zip(&net) {
            let expected = if *x > 0.0 { *x } else { 0.0 };
            assert!((w - expected).abs() <= 1e-12 * largest);
        }
    }
}

/// The ocean's parameters of Earth with the shortest day of the v1 range,
/// 8 hours (`PlanetParams::MIN_ROTATION_PERIOD_S`).
fn eight_hour_ocean() -> OceanParams {
    OceanParams::for_planet(&PlanetParams {
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        ..PlanetParams::earth()
    })
}

#[test]
fn the_overturning_friction_resolves_the_equatorial_layer() {
    // Ticket M4-45: the overturning's Ekman transport takes the friction
    // `r = max(r_E, 2Ω sin(s Δ))`, `Δ = √(4π/n)` the mean spacing of the
    // grid's `n` cells, so that the equatorial frictional layer `|f| < r` is
    // at least `s` = 1 spacing wide on each side of the equator. Hand values
    // (Python, `math.sin`; `r_E` = 1/172,800 s⁻¹ = 5.787 × 10⁻⁶ s⁻¹, Earth's
    // `2Ω` = 4π/86,164.0905 s, the 8-hour day's 4π/28,800 s): Earth on 1,000
    // cells 1.6314678588702387 × 10⁻⁵ s⁻¹ (2.8 `r_E`); on 10,000 and 40,000
    // cells `2Ω sin Δ` = 5.17 and 2.58 × 10⁻⁶ s⁻¹, below `r_E`, so `r_E`
    // itself, bit for bit (the layer is resolved from 7,977 cells); with
    // `s` = 2 on 10,000 cells 1.033129086657281 × 10⁻⁵; with `s` = 0 `r_E` on
    // every grid. On 8-hour days 1.5464338450603518 × 10⁻⁵ on 10,000 cells
    // and 7.733383950610157 × 10⁻⁶ on 40,000 (resolved from 71,435).
    let earth = OceanParams::earth();
    let fast = eight_hour_ocean();
    let params = SeaSurfaceParams::earth();
    let r_e = params.ekman_friction_rate_per_s;
    let g1k = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let g40k = SphereGrid::fibonacci(40_000, 1).expect("grid");
    let close = |a: f64, b: f64| (a - b).abs() <= 1e-12 * b;
    let r = overturning_friction_rate_per_s(&params, &earth, &g1k);
    println!("Earth, 1,000 cells: {r:e} 1/s, {} r_E", r / r_e);
    assert!(close(r, 1.631_467_858_870_238_7e-5), "{r}");
    for g in [grid_10k(), &g40k] {
        let r = overturning_friction_rate_per_s(&params, &earth, g);
        assert_eq!(r.to_bits(), r_e.to_bits(), "{} cells", g.len());
    }
    let none = SeaSurfaceParams {
        ekman_layer_spacings: 0.0,
        ..params
    };
    for g in [&g1k, grid_10k()] {
        let r = overturning_friction_rate_per_s(&none, &fast, g);
        assert_eq!(r.to_bits(), r_e.to_bits(), "{} cells", g.len());
    }
    let two = SeaSurfaceParams {
        ekman_layer_spacings: 2.0,
        ..params
    };
    let r = overturning_friction_rate_per_s(&two, &earth, grid_10k());
    assert!(close(r, 1.033_129_086_657_281e-5), "{r}");
    let r = overturning_friction_rate_per_s(&params, &fast, grid_10k());
    assert!(close(r, 1.546_433_845_060_351_8e-5), "{r}");
    let r = overturning_friction_rate_per_s(&params, &fast, &g40k);
    assert!(close(r, 7.733_383_950_610_157e-6), "{r}");
    // A layer wider than a quarter turn (`s Δ` > π/2: `s` = 20 on 1,000
    // cells, 2.24 rad) covers the sphere: `2Ω` itself, not the falling sine.
    let wide = SeaSurfaceParams {
        ekman_layer_spacings: 20.0,
        ..params
    };
    let r = overturning_friction_rate_per_s(&wide, &earth, &g1k);
    assert_eq!(r.to_bits(), (2.0 * earth.rotation_rate_rad_s).to_bits());
}

#[test]
fn a_fast_planet_s_equator_upwells_through_the_friction_of_the_grid() {
    // Ticket M4-45: a water world of 8-hour days on 10,000 cells under a
    // uniform easterly stress τ_x = −0.05 Pa. Its frictional layer, 0.76°
    // with `r_E`, is narrower than the cells (2.0° apart), so the
    // overturning's transport takes `r` = 1.546 × 10⁻⁵ s⁻¹ (the test above):
    // the water that rises in the band |φ| < φ₀ is what crosses its edges,
    // 2 · 2πR cos φ₀ · M_y(φ₀) with M_y = −f T_x / (r² + f²): within 2 % at
    // 5°, 7.5°, 10° and 20° (+1.7, +1.8, +1.5 and +0.5 %), where the closed
    // form with `r_E` is 12, 5.9, 3.4 and 0.9 % larger (the transport with
    // `r_E` 10.7 and 4.2 % above the one measured at 5° and 7.5°).
    let g = grid_10k();
    let ocean = vec![true; g.len()];
    let params = single_overturning();
    let ocean_params = eight_hour_ocean();
    let r = overturning_friction_rate_per_s(&params, &ocean_params, g);
    let stress = uniform_stress(g, -0.05, 0.0);
    let flux = ekman_flux_m3_s(&params, &ocean_params, g, &ocean, &stress);
    let off = offsets(g);
    let net: Vec<f64> = (0..g.len())
        .map(|i| flux[off[i]..off[i + 1]].iter().sum::<f64>())
        .collect();
    let t = 0.05 / ocean_params.seawater_density_kg_m3;
    let across = |phi: f64, r: f64| {
        let f = 2.0 * ocean_params.rotation_rate_rad_s * phi.sin();
        2.0 * 2.0 * PI * ocean_params.radius_m * phi.cos() * f * t / (r * r + f * f)
    };
    let r_e = params.ekman_friction_rate_per_s;
    for lat in [5.0, 7.5, 10.0, 20.0] {
        let risen: f64 = (0..g.len())
            .filter(|&i| lat_lon_deg(g, i).0.abs() < lat)
            .map(|i| net[i])
            .sum();
        let (exact, with_r_e) = (across(lat * DEG, r), across(lat * DEG, r_e));
        println!(
            "within {lat}°: {:.3} Sv against {:.3} Sv ({:+.2} %; with r_E {:.3} Sv, {:+.2} %)",
            risen / 1e6,
            exact / 1e6,
            100.0 * (risen / exact - 1.0),
            with_r_e / 1e6,
            100.0 * (risen / with_r_e - 1.0)
        );
        assert!((risen - exact).abs() <= 0.02 * exact, "{lat}°");
        if lat < 10.0 {
            assert!(with_r_e > 1.04 * risen, "{lat}°");
        }
    }
}

#[test]
fn the_coastal_upwelling_keeps_its_friction() {
    // Ticket M4-45: the friction of the grid is the overturning's; M4-05's
    // coastal upwelling (the Climate stage's sea surface) keeps `r_E` on
    // every grid. On 1,000 cells of an 8-hour day, where the overturning's
    // friction is 8.4 `r_E`, the coastal upwelling of M4-05's straight
    // coast is the same bit for bit whatever `s`.
    let g = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let ocean = continent(&g);
    let ocean_params = eight_hour_ocean();
    let stress = uniform_stress(&g, 0.0, -0.1);
    let params = SeaSurfaceParams::earth();
    let none = SeaSurfaceParams {
        ekman_layer_spacings: 0.0,
        ..params
    };
    let r = overturning_friction_rate_per_s(&params, &ocean_params, &g);
    println!("{} r_E", r / params.ekman_friction_rate_per_s);
    assert!(r > 8.0 * params.ekman_friction_rate_per_s);
    let with = coastal_upwelling_m3_s(&params, &ocean_params, &g, &ocean, &stress);
    let without = coastal_upwelling_m3_s(&none, &ocean_params, &g, &ocean, &stress);
    assert!(with.iter().any(|&w| w > 0.0));
    assert!(
        with.iter()
            .zip(&without)
            .all(|(a, b)| a.to_bits() == b.to_bits())
    );
}

#[test]
fn a_straight_coast_upwells_as_the_coastal_upwelling() {
    // M4-05's straight coast: a southward stress of 0.1 Pa along the west
    // coast of a continent (0° E). Its Ekman transport is westward,
    // offshore, in the north, and nearly uniform along the coast (its
    // divergence away from the coast is small), so the overturning's
    // upwelling of the coastal cells from 15° to 45° N adds up to M4-05's
    // coastal upwelling there (which `a_straight_coast_upwells_its_offshore_
    // transport` checks against the closed form), within 5 %; the cells away
    // from the coast at 20–60° (where the friction's share of the Ekman
    // transport, which varies with latitude, is small) rise by less than a
    // tenth of a coastal cell's mean.
    let g = grid_10k();
    let ocean = continent(g);
    let params = single_overturning();
    let ocean_params = OceanParams::earth();
    let stress = uniform_stress(g, 0.0, -0.1);
    let coastal = coastal_upwelling_m3_s(&params, &ocean_params, g, &ocean, &stress);
    let model = SeaSurfaceModel::from_stress(
        balance_of(g, &ocean, &EnergyBalanceParams::earth()),
        &params,
        &ocean_params,
        g,
        &vec![0.0; offsets(g)[g.len()]],
        &core::array::from_fn(|_| stress.clone()),
    );
    let upwelling = &model.upwelling_m3_s()[0];
    let on_coast = |i: usize| ocean[i] && g.neighbors(i as u32).iter().any(|&j| !ocean[j as usize]);
    let (mut theirs, mut ours, mut cells, mut inland) = (0.0, 0.0, 0, 0.0_f64);
    for i in 0..g.len() {
        let (lat, lon) = lat_lon_deg(g, i);
        if on_coast(i) && (15.0..=45.0).contains(&lat) && (-10.0..=1.0).contains(&lon) {
            theirs += coastal[i];
            ours += upwelling[i];
            cells += 1;
        } else if !on_coast(i) && (20.0..=60.0).contains(&lat.abs()) {
            inland = inland.max(upwelling[i]);
        }
    }
    let mean = theirs / f64::from(cells);
    println!(
        "15–45° N: {:.4} Sv against {:.4} Sv ({cells} cells); away from the coast at 20–60° at \
         most {:.4} Sv",
        ours / 1e6,
        theirs / 1e6,
        inland / 1e6
    );
    assert!((ours - theirs).abs() <= 0.05 * theirs);
    assert!(inland <= 0.1 * mean);
}

// ---------------------------------------------------------------------------
// The sub-step by hand and the budget.

/// A planet without sunlight, radiation, diffusion or currents (A = B =
/// D = 0) on 2,000 cells, land only at cell 0, and one Ekman flux of 1 Sv
/// in every month from cell `a` to cell `b` (two ocean cells apart from
/// land), with the parameters `params`; and `a`, `b`.
fn one_flux(params: &SeaSurfaceParams) -> (SeaSurfaceModel, usize, usize) {
    one_flux_from(params, params.freezing_temperature_k)
}

/// [`one_flux`] with the deep water at `deep_water_k` (K; ticket M4-44).
fn one_flux_from(params: &SeaSurfaceParams, deep_water_k: f64) -> (SeaSurfaceModel, usize, usize) {
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let ocean: Vec<bool> = (0..n).map(|i| i != 0).collect();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = balance_of(&grid, &ocean, &silent);
    let a = 1_000;
    let b = grid.neighbors(a as u32)[0] as usize;
    assert!(ocean[a] && ocean[b] && a != 0 && b != 0);
    let off = offsets(&grid);
    let mut flux = vec![0.0; off[n]];
    let k = off[a]
        + grid
            .neighbors(a as u32)
            .iter()
            .position(|&j| j as usize == b)
            .expect("b");
    flux[k] = 1e6;
    flux[reverse_entry(&grid, &off, a, b)] = -1e6;
    let radius = PlanetParams::earth().radius_m;
    let model = SeaSurfaceModel::with_overturning_and_deep_water(
        balance,
        params,
        &grid,
        radius,
        &vec![0.0; off[n]],
        every_month(flux),
        deep_water_k,
    );
    (model, a, b)
}

#[test]
fn upwelling_and_subduction_by_hand() {
    // One sub-step of `one_flux` from a uniform 290 K, the single layer.
    // With q = ρ_w c_w F / R² (F = 1 Sv), m_i = a_i C_i / Δt, the share
    // s_i = a_i / Σ_ocean a and κ = 0.3: cell a loses q of water at T'_a
    // through its edge and gains it from below at T_sub = T'_a − κ (T'_a −
    // T_fz); cell b gains q at T'_a and sends q at T'_b down; the deep
    // ocean's heat H = q (T'_b − T_sub) returns by area:
    //
    //   m_a (T'_a − T₀) = −κ q (T'_a − T_fz) + s_a H
    //   m_b (T'_b − T₀) = q (T'_a − T'_b) + s_b H
    //   m_i (T'_i − T₀) = s_i H              (the other ocean cells)
    //
    // solved here by Cramer's rule after substituting H; land keeps 290 K
    // and the planet's heat does not change.
    let (model, a, b) = one_flux(&single_overturning());
    let n = model.len();
    let earth = PlanetParams::earth();
    let r2 = earth.radius_m * earth.radius_m;
    let q = 1025.0 * 3990.0 * 1e6 / r2;
    let kappa = 0.3;
    let t_fz = 273.15 - 1.8;
    let t0 = 290.0;
    let dt = earth.orbital_period_s / 48.0;
    let c_ocean = EnergyBalanceParams::earth().ocean_heat_capacity_j_m2_k;
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let ocean_area: f64 = areas[1..].iter().sum();
    let m = |i: usize| areas[i] * c_ocean / dt;
    let s = |i: usize| areas[i] / ocean_area;
    // Rows of T'_a and T'_b with H = q (T'_b − (1 − κ) T'_a − κ T_fz).
    let (a11, a12) = (m(a) + kappa * q + s(a) * q * (1.0 - kappa), -s(a) * q);
    let (a21, a22) = (-q + s(b) * q * (1.0 - kappa), m(b) + q - s(b) * q);
    let b1 = m(a) * t0 + kappa * q * t_fz - s(a) * q * kappa * t_fz;
    let b2 = m(b) * t0 - s(b) * q * kappa * t_fz;
    let det = a11 * a22 - a12 * a21;
    let ta = (b1 * a22 - a12 * b2) / det;
    let tb = (a11 * b2 - a21 * b1) / det;
    let h = q * (tb - (1.0 - kappa) * ta - kappa * t_fz);
    let mut t = vec![t0; n];
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    println!(
        "a {:.9} against {ta:.9} K, b {:.9} against {tb:.9} K, H {:e}; {budget:?}",
        t[a], t[b], h
    );
    assert!((t[a] - ta).abs() <= 1e-9 && (t[b] - tb).abs() <= 1e-9);
    assert!(t[a] < t0 - 0.1 && h > 0.0);
    let mut heat = 0.0;
    for i in 0..n {
        heat += areas[i] * model.balance().heat_capacity_j_m2_k()[i] * (t[i] - t0);
        if i == 0 {
            assert!((t[i] - t0).abs() <= 1e-9);
        } else if i != a && i != b {
            let expected = t0 + s(i) * h / m(i);
            assert!((t[i] - expected).abs() <= 1e-9, "cell {i}");
        }
    }
    // The deep ocean's heat, the budget's upwelling term, and none created.
    let moved = h * dt;
    println!(
        "the planet's heat changed by {:e} of the heat moved",
        heat / moved
    );
    assert!(heat.abs() <= 1e-9 * moved);
    let total: f64 = areas.iter().sum();
    assert!((budget.upwelling_w_m2 - h / total).abs() <= 1e-9 * h / total);
    assert!(budget.storage_w_m2.abs() <= 1e-9 * h / total);
}

#[test]
fn the_mixed_layer_conserves_the_overturning_s_heat() {
    // The same planet with the mixed layer: the overturning acts on the
    // surface nodes and the air above them follows by γ. As with the single
    // layer cell a cools, and cell b, which takes a's upwelled water, cools
    // less; each change within 10 % of the single layer's (the surface node
    // holds the cell's capacity less the column of air). The planet's heat
    // (the surface nodes with that capacity, the air nodes with the column)
    // changes by at most 10⁻⁵ W/m² over the step, the budget's tolerance of
    // the two layers, whose solves stop at 10⁻¹⁰ of right-hand sides of
    // about `C T / Δt` (M4-12), while the deep ocean moves 0.046 W/m²:
    // without the return or the `δ T_fz` of the rows it would be off by
    // watts per square metre.
    let (model, a, b) = one_flux(&SeaSurfaceParams {
        ekman_overturning: true,
        ..SeaSurfaceParams::earth()
    });
    let n = model.len();
    let t0 = 290.0;
    let mut t = vec![t0; model.state_len()];
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let c_air = model.balance().params().land_heat_capacity_j_m2_k;
    let capacities = model.balance().heat_capacity_j_m2_k();
    let mut heat = 0.0;
    for i in 0..n {
        let area = grid.area_sr(i as u32);
        match model.air_node(i) {
            Some(k) => {
                heat += area * ((capacities[i] - c_air) * (t[i] - t0) + c_air * (t[k] - t0));
            }
            None => heat += area * capacities[i] * (t[i] - t0),
        }
    }
    let (single, _, _) = one_flux(&single_overturning());
    let mut one = vec![t0; n];
    single.substep(0, &mut one, &vec![0.0; n]);
    println!(
        "a {:.6} K (one layer {:.6} K), b {:.6} K ({:.6} K); heat {heat:e} J/sr; {budget:?}",
        t[a], one[a], t[b], one[b]
    );
    assert!(t[a] < t[b] && t[b] < t0 && one[a] < one[b] && one[b] < t0);
    for i in [a, b] {
        assert!((t[i] - t0) / (one[i] - t0) > 0.9 && (t[i] - t0) / (one[i] - t0) < 1.1);
    }
    let dt = PlanetParams::earth().orbital_period_s / 48.0;
    let total: f64 = (0..n).map(|i| grid.area_sr(i as u32)).sum();
    assert!(budget.upwelling_w_m2 > 0.04);
    assert!(budget.storage_w_m2.abs() <= 1e-5);
    assert!((heat / (total * dt)).abs() <= 1e-5, "{heat:e}");
}

/// The largest imbalance `|storage − (absorbed − emitted)|` (W/m²) of a
/// year of sub-steps of `model` from its warm start, and the largest heat
/// of the deep ocean (W/m²).
fn year_budget(model: &SeaSurfaceModel, insolation: &[Vec<f64>; MONTHS]) -> (f64, f64) {
    let mut t = model.warm_start(insolation);
    let (mut worst, mut deep): (f64, f64) = (0.0, 0.0);
    for (month, ins) in insolation.iter().enumerate() {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let b = model.substep(month, &mut t, ins);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
            deep = deep.max(b.upwelling_w_m2);
        }
    }
    (worst, deep)
}

#[test]
fn the_overturning_closes_its_budget_in_every_substep() {
    // Criterion 3: Earth on 10,000 cells with the winds and currents of its
    // energy balance, both layers, a year from the warm start: the storage
    // equals the sunlight absorbed less the radiation emitted in every
    // sub-step within 10⁻⁵ W/m², while the deep ocean takes (and returns)
    // several W/m².
    let run = earth_10k();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let insolation = monthly_insolation(&params, grid);
    for sea in [single_overturning(), overturning()] {
        let model = sea_model_with(
            &params,
            grid,
            (heights, run.world.sea_level_m),
            &run.temperature,
            &sea,
        );
        let (worst, deep) = year_budget(&model, &insolation);
        println!(
            "{} nodes: largest imbalance {worst:e} W/m², the deep ocean's heat up to {deep:.3} W/m²",
            model.state_len()
        );
        assert!(worst <= 1e-5);
        assert!(deep > 1.0);
    }
}

#[test]
fn the_heat_convergence_sums_to_zero() {
    // Criterion 3: the ocean heat convergence of Earth's periodic state with
    // the overturning (10,000 cells) is 0 on land and sums to 0 over the
    // planet within 10⁻¹² of the heat it moves; so does that of the model
    // without the overturning (the gyres and the coastal upwelling).
    let sea = earth_overturning_sea_10k();
    let ocean = sea.model.balance().ocean();
    for (name, model, months) in [
        ("overturning", &sea.model, &sea.temperature.sea_level_k),
        (
            "gyres and coastal upwelling",
            &earth_sea_10k().model,
            &earth_sea_10k().temperature.sea_level_k,
        ),
    ] {
        let c = model.ocean_heat_convergence_w(months);
        let total: f64 = c.iter().sum();
        let moved: f64 = c.iter().map(|x| x.abs()).sum();
        println!("{name}: sum {total:e} W of {moved:e} W");
        assert!(moved > 1e14);
        assert!(total.abs() <= 1e-12 * moved);
        for (x, &o) in c.iter().zip(ocean) {
            assert!(o || *x == 0.0);
        }
    }
}

#[test]
fn the_northward_transport_of_a_hand_convergence() {
    // +1 W converging at the cell nearest 30° N and −1 W at the cell nearest
    // 30° S: 1 W crosses every latitude between them northwards, none
    // poleward of them.
    let g = grid_10k();
    let near = |lat: f64| {
        (0..g.len())
            .min_by(|&x, &y| {
                (lat_lon_deg(g, x).0 - lat)
                    .abs()
                    .total_cmp(&(lat_lon_deg(g, y).0 - lat).abs())
            })
            .expect("a cell")
    };
    let mut c = vec![0.0; g.len()];
    c[near(30.0)] = 1.0;
    c[near(-30.0)] = -1.0;
    let lats: Vec<f64> = [-60.0, -20.0, 0.0, 20.0, 60.0, 90.0, -90.0]
        .iter()
        .map(|d| d * DEG)
        .collect();
    let f = northward_heat_transport_w(g, &c, &lats);
    assert_eq!(f, vec![0.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0]);
}

#[test]
fn without_the_option_the_model_is_m4_05_s() {
    // `from_stress` without the overturning builds M4-05's model with the
    // coastal upwelling of the stresses: the same sub-step, bit for bit; the
    // option is off in `earth()` and `single_layer()`.
    assert!(!SeaSurfaceParams::earth().ekman_overturning);
    assert!(!SeaSurfaceParams::single_layer().ekman_overturning);
    let g = grid_10k();
    let ocean = continent(g);
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let stress: [WindStress; MONTHS] =
        core::array::from_fn(|k| uniform_stress(g, 0.01 * k as f64, -0.1));
    let entries = offsets(g)[g.len()];
    let balance = balance_of(
        g,
        &ocean,
        &SeaSurfaceParams::energy_balance(&PlanetParams::earth()),
    );
    let built = SeaSurfaceModel::from_stress(
        balance.clone(),
        &params,
        &ocean_params,
        g,
        &vec![0.0; entries],
        &stress,
    );
    let upwelling: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
        coastal_upwelling_m3_s(&params, &ocean_params, g, &ocean, &stress[k])
    });
    let direct = SeaSurfaceModel::new(
        balance,
        &params,
        g,
        ocean_params.radius_m,
        &vec![0.0; entries],
        upwelling.clone(),
    );
    assert_eq!(built.upwelling_m3_s(), &upwelling);
    let insolation = monthly_insolation(&PlanetParams::earth(), g);
    let mut x = built.warm_start(&insolation);
    let mut y = direct.warm_start(&insolation);
    built.substep(3, &mut x, &insolation[3]);
    direct.substep(3, &mut y, &insolation[3]);
    assert!(x.iter().zip(&y).all(|(p, q)| p.to_bits() == q.to_bits()));
}

// ---------------------------------------------------------------------------
// Earth.

/// The large ocean of `grid` along the equator: the longest stretch of 5°
/// bins of longitude (degrees, from −180°) whose cells within 3° of the
/// equator are all ocean, as its first and last bin's western edges.
fn large_ocean(grid: &SphereGrid, ocean: &[bool]) -> (f64, f64) {
    let mut wet = [true; 72];
    let mut seen = [false; 72];
    for (i, &sea) in ocean.iter().enumerate() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if lat.abs() < 3.0 {
            let b = (((lon + 180.0) / 5.0) as usize).min(71);
            seen[b] = true;
            wet[b] &= sea;
        }
    }
    let wet: Vec<bool> = wet.iter().zip(&seen).map(|(w, s)| *w && *s).collect();
    // The longest circular run.
    let (mut best, mut best_start) = (0, 0);
    for start in 0..72 {
        if wet[start] && !wet[(start + 71) % 72] {
            let mut len = 0;
            while len < 72 && wet[(start + len) % 72] {
                len += 1;
            }
            if len > best {
                best = len;
                best_start = start;
            }
        }
    }
    assert!(best > 0 && best < 72, "an ocean between coasts");
    let lo = best_start as f64 * 5.0 - 180.0;
    (lo, lo + (best - 1) as f64 * 5.0)
}

/// Whether longitude `lon` (degrees) lies in the bins from `lo` to `hi`
/// (their western edges), going east, across 180° if need be.
fn within(lon: f64, (lo, hi): (f64, f64)) -> bool {
    let east = |x: f64| (x - lo).rem_euclid(360.0);
    east(lon) < east(hi) + 5.0
}

/// The area-weighted annual-mean water temperature (K) of the ocean cells
/// between the latitudes `lat0` and `lat1` (degrees) within the longitudes
/// `stretch` (as [`within`]).
fn band_mean(
    grid: &SphereGrid,
    ocean: &[bool],
    water_k: &[f64],
    (lat0, lat1): (f64, f64),
    stretch: (f64, f64),
) -> f64 {
    let (mut area, mut sum) = (0.0, 0.0);
    for i in 0..grid.len() {
        let (lat, lon) = lat_lon_deg(grid, i);
        if ocean[i] && lat >= lat0 && lat < lat1 && within(lon, stretch) {
            let a = grid.area_sr(i as u32);
            area += a;
            sum += a * water_k[i];
        }
    }
    sum / area
}

/// The ocean heat convergence (W per cell) of a coupled state: the
/// sea surface with the parameters `sea` of its last circulation and
/// currents, the stress of that circulation over the state's air
/// temperatures, at its monthly sea-level temperatures.
fn coupled_convergence(coupled: &Coupled, sea: &SeaSurfaceParams) -> Vec<f64> {
    let run = earth_reference();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let balance = EnergyBalance::new(
        &SeaSurfaceParams::energy_balance(&params),
        grid,
        heights,
        run.world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, grid),
    );
    let ocean_params = OceanParams::for_planet(&params);
    let stress = monthly_wind_stress(
        &ocean_params,
        &coupled.circulation,
        &coupled.air_temperature_k,
    );
    let model = SeaSurfaceModel::from_stress(
        balance,
        sea,
        &ocean_params,
        grid,
        &coupled.currents.transport_m3_s,
        &stress,
    );
    model.ocean_heat_convergence_w(&coupled.sea_surface.temperature.sea_level_k)
}

/// The northward transport (PW) at 30° S to 30° N every 5°.
fn transports_pw(grid: &SphereGrid, convergence: &[f64]) -> Vec<(f64, f64)> {
    let lats: Vec<f64> = (-6..=6).map(|k| 5.0 * k as f64).collect();
    let radians: Vec<f64> = lats.iter().map(|d| d * DEG).collect();
    let f = northward_heat_transport_w(grid, convergence, &radians);
    lats.into_iter()
        .zip(f.into_iter().map(|w| w / 1e15))
        .collect()
}

/// The transport (PW) at latitude `lat` of `transports`.
fn at(transports: &[(f64, f64)], lat: f64) -> f64 {
    transports
        .iter()
        .find(|(l, _)| (l - lat).abs() < 1e-9)
        .expect("a latitude")
        .1
}

#[test]
fn earth_s_ocean_carries_heat_through_the_tropics() {
    // Criterion 1. The ocean's northward heat transport (the convergence of
    // the cells poleward of a latitude at the monthly means) at 10°, 15° and
    // 20° N and S. Release, 40,000 cells: with the winds and currents of the
    // energy balance alone at least 0.8 PW (0.97, 1.18, 1.09 PW and −1.00,
    // −1.27, −1.22; without the overturning 0.15, 0.24, 0.30), in the coupled
    // loop at least 1.3 PW (1.74, 1.72, 1.58 and −1.95, −1.96, −1.84; without
    // 0.16, 0.25, 0.31; observed about 1.5–2 PW at 10–25° N, Trenberth &
    // Caron 2001, Ganachaud & Wunsch 2003). Debug builds, 10,000 cells
    // (another world): at least 0.6 PW (0.84, 1.04, 0.99 and −1.07, −1.29,
    // −1.27) and 1.0 PW (1.33, 1.37, 1.28 and −1.67, −1.70, −1.65; without
    // 0.19, 0.27, 0.31).
    let run = earth_reference();
    let grid = &run.world.grid;
    let sea = earth_overturning_sea_reference();
    let alone = transports_pw(
        grid,
        &sea.model
            .ocean_heat_convergence_w(&sea.temperature.sea_level_k),
    );
    let base_sea = earth_sea_reference();
    let base = transports_pw(
        grid,
        &base_sea
            .model
            .ocean_heat_convergence_w(&base_sea.temperature.sea_level_k),
    );
    let coupled = transports_pw(
        grid,
        &coupled_convergence(earth_overturning_coupled_reference(), &overturning()),
    );
    let coupled_base = transports_pw(
        grid,
        &coupled_convergence(earth_coupled_reference(), &SeaSurfaceParams::earth()),
    );
    let line = |t: &[(f64, f64)]| {
        t.iter()
            .map(|(l, f)| format!("{l:+.0}: {f:+.2}"))
            .collect::<Vec<_>>()
            .join(", ")
    };
    println!("energy balance's winds, overturning (PW): {}", line(&alone));
    println!("energy balance's winds, without: {}", line(&base));
    println!("coupled loop, overturning: {}", line(&coupled));
    println!("coupled loop, without: {}", line(&coupled_base));
    let (bound_alone, bound_coupled) = if cfg!(debug_assertions) {
        (0.6, 1.0)
    } else {
        (0.8, 1.3)
    };
    for lat in [10.0, 15.0, 20.0] {
        assert!(at(&alone, lat) >= bound_alone, "{lat}");
        assert!(at(&alone, -lat) <= -bound_alone, "{lat}");
        assert!(at(&coupled, lat) >= bound_coupled, "{lat}");
        assert!(at(&coupled, -lat) <= -bound_coupled, "{lat}");
        // Several times the gyres' and the coastal upwelling's.
        assert!(at(&coupled, lat) >= 2.0 * at(&coupled_base, lat), "{lat}");
    }
}

#[test]
fn earth_s_equator_is_cold_in_the_coupled_loop() {
    // Criterion 2. In the coupled loop with the overturning the equator of
    // the large ocean (|φ| < 3°; the longest stretch of longitudes whose
    // equatorial cells are all ocean) is at least 2 K colder in the annual
    // mean than its 5–10° N and its 5–10° S, as observed in the eastern
    // Pacific. Release, 40,000 cells: the large ocean 55–165° E, the equator
    // at 24.13 °C, 4.27 K and 5.02 K colder (without the overturning 33.11 °C,
    // 0.70 K warmer than both); debug, 10,000 cells (another world): 165° E to
    // 130° W, 19.65 °C, 3.93 K and 6.65 K colder (31.54 °C, 0.97 K and 0.51 K
    // warmer). Its profile along the equator and
    // the annual zonal wind there are printed (no equatorial easterlies, so
    // no warm pool in the west: ticket M4-41).
    let run = earth_reference();
    let grid = &run.world.grid;
    let coupled = earth_overturning_coupled_reference();
    let ocean = &coupled.sea_surface.ocean;
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let w = water(&coupled.sea_surface.temperature.sea_level_k, t_fz);
    let stretch = large_ocean(grid, ocean);
    let equator = band_mean(grid, ocean, &w, (-3.0, 3.0), stretch);
    let north = band_mean(grid, ocean, &w, (5.0, 10.0), stretch);
    let south = band_mean(grid, ocean, &w, (-10.0, -5.0), stretch);
    let base = earth_coupled_reference();
    let wb = water(&base.sea_surface.temperature.sea_level_k, t_fz);
    let (e0, n0, s0) = (
        band_mean(grid, ocean, &wb, (-3.0, 3.0), stretch),
        band_mean(grid, ocean, &wb, (5.0, 10.0), stretch),
        band_mean(grid, ocean, &wb, (-10.0, -5.0), stretch),
    );
    println!(
        "the large ocean {stretch:?}: equator {:.2} °C, 5–10° N {:.2} °C, 5–10° S {:.2} °C \
         (without the overturning {:.2}, {:.2}, {:.2} °C); {} years",
        equator - 273.15,
        north - 273.15,
        south - 273.15,
        e0 - 273.15,
        n0 - 273.15,
        s0 - 273.15,
        coupled.sea_surface.temperature.years
    );
    let wind = annual(&coupled.circulation.wind_east_m_s);
    let mut profile = Vec::new();
    let mut lon = stretch.0;
    while lon <= stretch.1 + 1e-9 {
        let west = (lon + 180.0).rem_euclid(360.0) - 180.0;
        let bin = (west, west + 5.0);
        let (mut area, mut sum, mut u) = (0.0, 0.0, 0.0);
        for i in 0..grid.len() {
            let (lat, l) = lat_lon_deg(grid, i);
            if ocean[i] && lat.abs() < 3.0 && l >= bin.0 && l < bin.1 {
                let a = grid.area_sr(i as u32);
                area += a;
                sum += a * w[i];
                u += a * wind[i];
            }
        }
        if area > 0.0 {
            profile.push(format!(
                "{west:.0}: {:.1} °C {:+.2} m/s",
                sum / area - 273.15,
                u / area
            ));
        }
        lon += 5.0;
    }
    println!("along the equator: {}", profile.join(", "));
    assert!(north - equator >= 2.0, "{}", north - equator);
    assert!(south - equator >= 2.0, "{}", south - equator);
    assert!(e0 > n0 - 2.0 && e0 > s0 - 2.0);
}

#[test]
fn earth_with_the_overturning_converges() {
    // Criterion 4: with the winds and currents of the energy balance the
    // sea surface with the overturning is periodic within 40 years
    // (prototype 17 on 40,000 cells), and the coupled loop settles within
    // its years (prototype 23, without the overturning 19).
    let sea = earth_overturning_sea_reference();
    let coupled = earth_overturning_coupled_reference();
    let (t, c) = (&sea.temperature, &coupled.sea_surface.temperature);
    println!(
        "sea surface: {} years, last change {:e} K; coupled loop: {} years, {:e} K, relaxed \
         from {:?}",
        t.years, t.change_k, c.years, c.change_k, coupled.relaxed_from_year
    );
    assert!(t.converged && t.years <= 40);
    assert!(c.converged);
}

#[test]
fn extreme_planets_stay_finite_with_the_overturning() {
    // Criterion 4: the corners of M4-05's test on 2,000 cells with the
    // overturning and the mixed layer, each with the winds and currents of
    // its energy balance: 8 h at 0.1 bar, 240 h at 10 bar, a water world
    // (now with equatorial upwelling), a world without ocean; every
    // temperature finite and positive, the run periodic or reported
    // unconverged, and a year's budget within 10⁻⁵ W/m².
    let earth = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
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
        let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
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
        let model = sea_model_with(
            &params,
            grid,
            (&heights, sea_level),
            &temperature,
            &overturning(),
        );
        let insolation = monthly_insolation(&params, grid);
        let t = model.periodic_state(&insolation);
        let (lo, hi) = t
            .surface_k
            .iter()
            .flatten()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        let upwelled = model
            .upwelling_m3_s()
            .iter()
            .flatten()
            .fold(0.0_f64, |a, &w| a.max(w));
        let (worst, deep) = year_budget(&model, &insolation);
        println!(
            "{name}: {} years (converged {}), surface {lo:.1} to {hi:.1} K, largest upwelling \
             {:.3} Sv; largest imbalance {worst:e} W/m², deep heat up to {deep:.3} W/m²",
            t.years,
            t.converged,
            upwelled / 1e6
        );
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
        for month in model.upwelling_m3_s() {
            assert!(month.iter().all(|w| w.is_finite() && *w >= 0.0), "{name}");
        }
        assert!(t.converged || t.years == MAX_YEARS, "{name}");
        assert!(worst <= 1e-5, "{name}");
        if all == Some(false) {
            assert_eq!(upwelled.to_bits(), 0.0_f64.to_bits());
        }
        if all == Some(true) {
            assert!(upwelled > 0.0, "{name}");
        }
    }
}

#[test]
fn golden_fingerprint_of_earth_overturning_sea_surface() {
    // Earth's world of seed 1 on 10,000 cells, the winds and currents of
    // its energy balance, the sea surface with the overturning and the
    // mixed layer at its periodic state: FNV-1a over the bits of the twelve
    // monthly sea-level temperatures, the twelve surface temperatures and
    // the twelve upwellings (f64, little-endian, cells in index order). A
    // change means that the same world has a different sea surface.
    // Recorded after the other tests passed and the maps of out/M4-36 were
    // viewed (ticket M4-36).
    let sea = earth_overturning_sea_10k();
    let t = &sea.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(sea.model.upwelling_m3_s())
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    assert_eq!(fingerprint, GOLDEN);
}

/// The golden fingerprint (recorded after the criteria's tests passed and
/// the maps of out/M4-36 were viewed; 15 years).
const GOLDEN: u64 = 0xAF0E_A094_D4ED_CA5F;

// ---------------------------------------------------------------------------
// Panics.

#[test]
#[should_panic(expected = "the overturning needs `ekman_overturning`")]
fn the_overturning_needs_its_option() {
    let (model, _, _) = one_flux(&single_overturning());
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let entries = offsets(&g)[g.len()];
    SeaSurfaceModel::with_overturning(
        model.balance().clone(),
        &SeaSurfaceParams::single_layer(),
        &g,
        6_371_000.0,
        &vec![0.0; entries],
        every_month(vec![0.0; entries]),
    );
}

#[test]
#[should_panic(expected = "the coastal upwelling needs `ekman_overturning` off")]
fn the_coastal_upwelling_needs_the_option_off() {
    let (model, _, _) = one_flux(&single_overturning());
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let entries = offsets(&g)[g.len()];
    SeaSurfaceModel::new(
        model.balance().clone(),
        &single_overturning(),
        &g,
        6_371_000.0,
        &vec![0.0; entries],
        core::array::from_fn(|_| vec![0.0; g.len()]),
    );
}

#[test]
#[should_panic(expected = "antisymmetric Ekman fluxes")]
fn the_overturning_needs_antisymmetric_fluxes() {
    let (model, _, _) = one_flux(&single_overturning());
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let entries = offsets(&g)[g.len()];
    let mut flux = vec![0.0; entries];
    flux[offsets(&g)[1_000]] = 1.0;
    SeaSurfaceModel::with_overturning(
        model.balance().clone(),
        &single_overturning(),
        &g,
        6_371_000.0,
        &vec![0.0; entries],
        every_month(flux),
    );
}

#[test]
#[should_panic(expected = "no Ekman flux at a land cell")]
fn the_overturning_needs_no_flux_at_land() {
    let (model, _, _) = one_flux(&single_overturning());
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let off = offsets(&g);
    let mut flux = vec![0.0; off[g.len()]];
    // Cell 0 is land.
    let j = g.neighbors(0)[0] as usize;
    flux[off[0]] = 1.0;
    flux[reverse_entry(&g, &off, 0, j)] = -1.0;
    SeaSurfaceModel::with_overturning(
        model.balance().clone(),
        &single_overturning(),
        &g,
        6_371_000.0,
        &vec![0.0; off[g.len()]],
        every_month(flux),
    );
}

#[test]
#[should_panic(expected = "one Ekman flux per CSR entry")]
fn the_overturning_needs_one_flux_per_entry() {
    let (model, _, _) = one_flux(&single_overturning());
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let entries = offsets(&g)[g.len()];
    SeaSurfaceModel::with_overturning(
        model.balance().clone(),
        &single_overturning(),
        &g,
        6_371_000.0,
        &vec![0.0; entries],
        every_month(vec![0.0; 3]),
    );
}

#[test]
#[should_panic(expected = "one ocean flag per cell")]
fn the_ekman_flux_needs_one_flag_per_cell() {
    let g = grid_10k();
    ekman_flux_m3_s(
        &SeaSurfaceParams::earth(),
        &OceanParams::earth(),
        g,
        &[true; 3],
        &uniform_stress(g, 0.1, 0.0),
    );
}

#[test]
#[should_panic(expected = "one convergence per cell")]
fn the_heat_transport_needs_one_convergence_per_cell() {
    northward_heat_transport_w(grid_10k(), &[0.0; 3], &[0.0]);
}

#[test]
#[should_panic(expected = "a latitude is in")]
fn the_heat_transport_needs_latitudes() {
    let g = grid_10k();
    northward_heat_transport_w(g, &vec![0.0; g.len()], &[f64::NAN]);
}

// ---------------------------------------------------------------------------
// The deep water (ticket M4-44).

#[test]
fn the_deep_water_is_the_coldest_annual_mean_bounded() {
    // Four cells, the third land: the ocean cells' annual means are 300 K,
    // 290 K (a seasonal cycle of ±40 K about it, whose coldest month is
    // 250 K: the annual mean counts, not the month) and 295 K, the land's
    // 100 K; so `T_d` = 290 K. Every ocean cell colder than `T_fz` on
    // average gives `T_fz`, every one warmer than 647.096 K gives 647.096 K,
    // and a planet without an ocean cell `T_fz`.
    let params = SeaSurfaceParams::earth();
    let t_fz = params.freezing_temperature_k;
    let ocean = [true, true, false, true];
    let months = |means: [f64; 4]| -> [Vec<f64>; MONTHS] {
        core::array::from_fn(|k| {
            let swing = if k < MONTHS / 2 { 40.0 } else { -40.0 };
            vec![means[0], means[1] + swing, means[2], means[3]]
        })
    };
    let deep = |ocean: &[bool], means: [f64; 4]| {
        deep_water_temperature_k(&params, ocean, &months(means)).to_bits()
    };
    assert_eq!(
        deep(&ocean, [300.0, 290.0, 100.0, 295.0]),
        290.0_f64.to_bits()
    );
    assert_eq!(deep(&ocean, [300.0, 250.0, 100.0, 295.0]), t_fz.to_bits());
    assert_eq!(
        deep(&ocean, [900.0, 700.0, 100.0, 800.0]),
        647.096_f64.to_bits()
    );
    assert_eq!(
        deep(&[false; 4], [300.0, 290.0, 100.0, 295.0]),
        t_fz.to_bits()
    );
}

#[test]
fn upwelling_and_subduction_by_hand_with_a_deep_water() {
    // `upwelling_and_subduction_by_hand` with the deep water at T_d = 280 K
    // instead of T_fz: the upwelled water rises at T_sub = T'_a − κ (T'_a −
    // T_d), so with H = q (T'_b − (1 − κ) T'_a − κ T_d)
    //
    //   m_a (T'_a − T₀) = −κ q (T'_a − T_d) + s_a H
    //   m_b (T'_b − T₀) = q (T'_a − T'_b) + s_b H
    //   m_i (T'_i − T₀) = s_i H              (the other ocean cells)
    //
    // by Cramer's rule; the planet's heat does not change, and cell a cools
    // less than with T_fz.
    let t_d = 280.0;
    let (model, a, b) = one_flux_from(&single_overturning(), t_d);
    assert_eq!(model.deep_water_k().to_bits(), t_d.to_bits());
    let n = model.len();
    let earth = PlanetParams::earth();
    let r2 = earth.radius_m * earth.radius_m;
    let q = 1025.0 * 3990.0 * 1e6 / r2;
    let kappa = 0.3;
    let t0 = 290.0;
    let dt = earth.orbital_period_s / 48.0;
    let c_ocean = EnergyBalanceParams::earth().ocean_heat_capacity_j_m2_k;
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let ocean_area: f64 = areas[1..].iter().sum();
    let m = |i: usize| areas[i] * c_ocean / dt;
    let s = |i: usize| areas[i] / ocean_area;
    let (a11, a12) = (m(a) + kappa * q + s(a) * q * (1.0 - kappa), -s(a) * q);
    let (a21, a22) = (-q + s(b) * q * (1.0 - kappa), m(b) + q - s(b) * q);
    let b1 = m(a) * t0 + kappa * q * t_d - s(a) * q * kappa * t_d;
    let b2 = m(b) * t0 - s(b) * q * kappa * t_d;
    let det = a11 * a22 - a12 * a21;
    let ta = (b1 * a22 - a12 * b2) / det;
    let tb = (a11 * b2 - a21 * b1) / det;
    let h = q * (tb - (1.0 - kappa) * ta - kappa * t_d);
    let mut t = vec![t0; n];
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    println!(
        "a {:.9} against {ta:.9} K, b {:.9} against {tb:.9} K",
        t[a], t[b]
    );
    assert!((t[a] - ta).abs() <= 1e-9 && (t[b] - tb).abs() <= 1e-9);
    let mut heat = 0.0;
    for i in 0..n {
        heat += areas[i] * model.balance().heat_capacity_j_m2_k()[i] * (t[i] - t0);
        if i != 0 && i != a && i != b {
            assert!((t[i] - (t0 + s(i) * h / m(i))).abs() <= 1e-9, "cell {i}");
        }
    }
    assert!(heat.abs() <= 1e-9 * h * dt);
    let total: f64 = areas.iter().sum();
    assert!((budget.upwelling_w_m2 - h / total).abs() <= 1e-9 * h / total);
    let (cold, _, _) = one_flux(&single_overturning());
    let mut with_t_fz = vec![t0; n];
    cold.substep(0, &mut with_t_fz, &vec![0.0; n]);
    assert!(t[a] > with_t_fz[a] && t[a] < t0);
}

#[test]
fn a_frozen_cell_takes_the_heat_of_a_warm_deep_water() {
    // `one_flux` with cell a under full ice (260 K, its water at T_fz) and
    // the deep water at T_d = 280 K, the single layer: a's water leaves for
    // b at T_fz and is replaced from below at T_sub = T_fz + κ (T_d − T_fz),
    // so a gains κ q (T_d − T_fz) (the row's `c_a (T_d − T_fz)` with the
    // divergence's `δ_a (T_d − T_fz)`), b gains q of water at T_fz and sends
    // q at T'_b down, and the deep ocean's heat H = q (T'_b − T_sub) returns
    // by area. In the rows' units (the heat stored over Δt, times the
    // cell's area): a stores κ q (T_d − T_fz) + s_a H, b q (T_fz − T'_b) +
    // s_b H and every other ocean cell s_i H, H with b's computed T'_b; a
    // stays under ice, the planet's heat does not change, and the budget's
    // upwelling is H. Without the frozen cell's own term (the prototype of
    // the ticket) a would store q (T_d − T_fz), as if κ were 1.
    let t_d = 280.0;
    let (model, a, b) = one_flux_from(&single_overturning(), t_d);
    let n = model.len();
    let earth = PlanetParams::earth();
    let r2 = earth.radius_m * earth.radius_m;
    let q = 1025.0 * 3990.0 * 1e6 / r2;
    let kappa = 0.3;
    let t_fz = 273.15 - 1.8;
    let t0 = 290.0;
    let dt = earth.orbital_period_s / 48.0;
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let ocean_area: f64 = areas[1..].iter().sum();
    let s = |i: usize| areas[i] / ocean_area;
    let mut before = vec![t0; n];
    before[a] = 260.0;
    let mut t = before.clone();
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    assert!(budget.settled && budget.solve.converged());
    assert!(t[a] < t_fz, "{}", t[a]);
    let stored = |i: usize| areas[i] * model.balance().stored_j_m2(i, before[i], t[i]) / dt;
    let h = q * (t[b] - t_fz - kappa * (t_d - t_fz));
    let scale = q * (t_d - t_fz);
    println!(
        "a stores {:e} against {:e}, b {:e} against {:e}; H {h:e}",
        stored(a),
        kappa * scale + s(a) * h,
        stored(b),
        q * (t_fz - t[b]) + s(b) * h
    );
    assert!((stored(a) - (kappa * scale + s(a) * h)).abs() <= 1e-8 * scale);
    assert!((stored(b) - (q * (t_fz - t[b]) + s(b) * h)).abs() <= 1e-8 * scale);
    let mut heat = 0.0;
    for i in 0..n {
        heat += stored(i);
        if i != 0 && i != a && i != b {
            assert!((stored(i) - s(i) * h).abs() <= 1e-8 * scale, "cell {i}");
        }
    }
    assert!(heat.abs() <= 1e-8 * scale);
    let total: f64 = areas.iter().sum();
    assert!((budget.upwelling_w_m2 - h / total).abs() <= 1e-8 * scale / total);
}

#[test]
fn the_mixed_layer_conserves_a_warm_deep_water_s_heat() {
    // `a_frozen_cell_takes_the_heat_of_a_warm_deep_water` with the mixed
    // layer: cell a's surface and air at 260 K, the rest at 290 K, the deep
    // water at 280 K. The surface of a stays under ice; the planet's heat
    // (the sub-step's storage) changes by at most 10⁻⁵ W/m², the two
    // layers' tolerance, and the budget's upwelling is the deep ocean's heat
    // q (T'_b − T_fz − κ (T_d − T_fz)) of b's surface by hand.
    let t_d = 280.0;
    let (model, a, b) = one_flux_from(
        &SeaSurfaceParams {
            ekman_overturning: true,
            ..SeaSurfaceParams::earth()
        },
        t_d,
    );
    let n = model.len();
    let earth = PlanetParams::earth();
    let r2 = earth.radius_m * earth.radius_m;
    let q = 1025.0 * 3990.0 * 1e6 / r2;
    let t_fz = 273.15 - 1.8;
    let mut t = vec![290.0; model.state_len()];
    t[a] = 260.0;
    t[model.air_node(a).expect("an ocean cell")] = 260.0;
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    assert!(budget.settled && budget.solve.converged());
    assert!(t[a] < t_fz, "{}", t[a]);
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let total: f64 = (0..n).map(|i| grid.area_sr(i as u32)).sum();
    let h = q * (t[b] - t_fz - 0.3 * (t_d - t_fz)) / total;
    println!("{budget:?}; H {h:e} W/m²");
    assert!(budget.storage_w_m2.abs() <= 1e-5);
    assert!((budget.upwelling_w_m2 - h).abs() <= 1e-5);
}

/// The sea surface of the 2,000 cells of `one_flux` with a continent
/// (`continent`), Earth's sea surface with currents and the stresses of
/// `uniform_stress` varying through the year, the overturning on (both
/// layers with `sea`), with the deep water at `deep_water_k`.
fn continent_model(sea: &SeaSurfaceParams, deep_water_k: f64) -> SeaSurfaceModel {
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let ocean = continent(&g);
    let stress: [WindStress; MONTHS] =
        core::array::from_fn(|k| uniform_stress(&g, 0.02 * k as f64 - 0.1, -0.05));
    let balance = balance_of(
        &g,
        &ocean,
        &SeaSurfaceParams::energy_balance(&PlanetParams::earth()),
    );
    SeaSurfaceModel::from_stress_with_deep_water(
        balance,
        sea,
        &OceanParams::earth(),
        &g,
        &vec![0.0; offsets(&g)[g.len()]],
        &stress,
        deep_water_k,
    )
}

#[test]
fn with_the_freezing_point_as_its_deep_water_the_model_is_bit_for_bit() {
    // The model with `T_d = T_fz` is `from_stress`'s, bit for bit: a year
    // from the warm start 15 K colder (whose winters freeze polar seas), the heat
    // convergence of its months, both layers; and without the overturning
    // `from_stress_with_deep_water` ignores the deep water (the coastal
    // upwelling keeps T_fz, ticket M4-05), bit for bit whatever its value.
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let insolation = monthly_insolation(&PlanetParams::earth(), &g);
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<u64>>();
    for sea in [
        single_overturning(),
        SeaSurfaceParams {
            ekman_overturning: true,
            ..SeaSurfaceParams::earth()
        },
    ] {
        let t_fz = sea.freezing_temperature_k;
        let deep = continent_model(&sea, t_fz);
        let ocean = continent(&g);
        let stress: [WindStress; MONTHS] =
            core::array::from_fn(|k| uniform_stress(&g, 0.02 * k as f64 - 0.1, -0.05));
        let plain = SeaSurfaceModel::from_stress(
            balance_of(
                &g,
                &ocean,
                &SeaSurfaceParams::energy_balance(&PlanetParams::earth()),
            ),
            &sea,
            &OceanParams::earth(),
            &g,
            &vec![0.0; offsets(&g)[g.len()]],
            &stress,
        );
        let (mut x, mut y) = (deep.warm_start(&insolation), plain.warm_start(&insolation));
        assert_eq!(bits(&x), bits(&y));
        // 15 K colder, so that the polar seas freeze in their winter.
        for v in x.iter_mut().chain(y.iter_mut()) {
            *v -= 15.0;
        }
        let mut frozen = 0;
        let (mut mx, mut my): (Vec<Vec<f64>>, Vec<Vec<f64>>) = (Vec::new(), Vec::new());
        for (k, ins) in insolation.iter().enumerate() {
            mx.push(deep.month(k, &mut x, ins));
            my.push(plain.month(k, &mut y, ins));
            assert_eq!(bits(&x), bits(&y), "month {k}");
            frozen += (0..g.len()).filter(|&i| ocean[i] && x[i] < t_fz).count();
        }
        assert!(frozen > 0);
        let mx: [Vec<f64>; MONTHS] = core::array::from_fn(|k| mx[k].clone());
        let my: [Vec<f64>; MONTHS] = core::array::from_fn(|k| my[k].clone());
        assert_eq!(
            bits(&deep.ocean_heat_convergence_w(&mx)),
            bits(&plain.ocean_heat_convergence_w(&my))
        );
    }
    let coastal = SeaSurfaceParams::earth();
    let warm = continent_model(&coastal, 300.0);
    let plain = continent_model(&coastal, coastal.freezing_temperature_k);
    assert_eq!(
        warm.deep_water_k().to_bits(),
        coastal.freezing_temperature_k.to_bits()
    );
    let (mut x, mut y) = (warm.warm_start(&insolation), plain.warm_start(&insolation));
    warm.month(0, &mut x, &insolation[0]);
    plain.month(0, &mut y, &insolation[0]);
    assert_eq!(bits(&x), bits(&y));
}

#[test]
fn the_heat_convergence_follows_the_deep_water() {
    // The ocean's heat convergence is linear in `T_d`: each cell's upwelled
    // water carries `u_i T_d` and the return takes `s_i Σ_k u_k T_d`, with
    // `R² u_i = κ ρ_w c_w W_i` and `W` the month's upwelling (m³/s), whatever
    // the water's temperature (under ice its `T_fz`). So between `T_d` =
    // `T_fz` and `T_fz + 20 K`, at the same months (a year of the first
    // model from its warm start), each cell's convergence changes by
    // 20 K κ ρ_w c_w (W̄_i − s_i Σ_k W̄_k), within 10⁻⁹ of the largest change.
    let g = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let sea = single_overturning();
    let t_fz = sea.freezing_temperature_k;
    let cold = continent_model(&sea, t_fz);
    let warm = continent_model(&sea, t_fz + 20.0);
    let insolation = monthly_insolation(&PlanetParams::earth(), &g);
    let mut t = cold.warm_start(&insolation);
    let months: [Vec<f64>; MONTHS] =
        core::array::from_fn(|k| cold.month(k, &mut t, &insolation[k]));
    let change: Vec<f64> = warm
        .ocean_heat_convergence_w(&months)
        .iter()
        .zip(&cold.ocean_heat_convergence_w(&months))
        .map(|(w, c)| w - c)
        .collect();
    let ocean = continent(&g);
    let areas: Vec<f64> = (0..g.len()).map(|i| g.area_sr(i as u32)).collect();
    let ocean_area: f64 = (0..g.len()).filter(|&i| ocean[i]).map(|i| areas[i]).sum();
    let upwelling = annual(cold.upwelling_m3_s());
    let total: f64 = upwelling.iter().sum();
    let factor = 20.0 * 0.3 * 1025.0 * 3990.0;
    let largest = change.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    println!("the largest change {largest:e} W");
    assert!(largest > 1e9);
    for i in 0..g.len() {
        let share = if ocean[i] { areas[i] / ocean_area } else { 0.0 };
        let expected = factor * (upwelling[i] - share * total);
        assert!((change[i] - expected).abs() <= 1e-9 * largest, "cell {i}");
    }
}

#[test]
fn a_warm_deep_water_closes_every_budget() {
    // `the_overturning_closes_its_budget_in_every_substep` with the deep
    // water at 285 K, above `T_fz`, on Earth's world of 2,000 cells (seed 1)
    // with the winds and currents of its energy balance, both layers, a
    // year from the warm start: every sub-step settles and its storage is
    // the sunlight absorbed less the radiation emitted within 10⁻⁵ W/m²,
    // while cells under full ice take the heat of the warmer upwelled water
    // in some of its sub-steps (review of ticket M4-44: up to about
    // 10⁻⁶ W/m² on 2,000 and 10,000 cells at 285 and 300 K).
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let grid = &world.grid;
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, grid, heights, world.sea_level_m);
    let insolation = monthly_insolation(&params, grid);
    for sea in [single_overturning(), overturning()] {
        let model = sea_model_deep(
            &params,
            grid,
            (heights, world.sea_level_m),
            &temperature,
            &sea,
            285.0,
        );
        let t_fz = sea.freezing_temperature_k;
        let ocean = model.balance().ocean().to_vec();
        let mut t = model.warm_start(&insolation);
        let (mut worst, mut frozen): (f64, usize) = (0.0, 0);
        for (month, ins) in insolation.iter().enumerate() {
            for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
                let b = model.substep(month, &mut t, ins);
                assert!(b.solve.converged() && b.settled, "{b:?}");
                worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
                frozen += (0..model.len())
                    .filter(|&i| ocean[i] && t[i] < t_fz)
                    .count();
            }
        }
        println!(
            "{} nodes: largest imbalance {worst:e} W/m², {frozen} frozen cell sub-steps",
            model.state_len()
        );
        assert!(worst <= 1e-5);
        assert!(frozen > 100);
    }
}
