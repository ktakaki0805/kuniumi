//! Tests of the moisture and precipitation (ticket M4-06).
//!
//! Reference values are closed forms worked out in the tests
//! (Clausius–Clapeyron, the scale height of a saturated column, the
//! balance of a still ocean, the divergence of simple winds, the
//! conservation of water), the empirical fits of Bolton (1980) over water
//! and Murphy & Koop (2005) over ice, and, for the thresholds of the Earth
//! criteria only, the prototype of the ticket. The criteria of the ticket:
//!
//! - criterion 1: `transport_conserves_water_and_is_monotone`,
//!   `the_budget_closes_in_every_substep`, `the_year_budget_closes`;
//! - criterion 2: `earth_is_wet_at_the_equator_and_dry_in_the_subtropics`,
//!   `earth_west_coasts_are_wet_in_the_westerlies`,
//!   `earth_mountains_cast_rain_shadows`, `a_ridge_casts_a_rain_shadow`;
//! - criterion 3: `golden_fingerprint_of_earth_moisture`;
//! - criterion 4: `earth_hydrological_cycle_is_calibrated`,
//!   `earth_converges_to_a_periodic_state`, `extreme_planets_stay_finite`,
//!   `the_saturation_stops_at_the_boiling_point`.
//!
//! Ticket M4-09 (the multigrid): `the_potential_matches_the_jacobi_solver`.
//! Ticket M4-14 (the downwind sweeps and solves):
//! `the_sweeps_solve_a_cell_exactly`, `a_substep_matches_the_jacobi_solver`.
//! Ticket M4-22 (the start and the balance step of the periodic state):
//! `a_slow_ocean_reaches_its_periodic_state_with_the_balance_step` (reference
//! values from `tools/moisture_step_reference.py`),
//! `a_calm_planet_keeps_its_land_dry`,
//! `the_balance_step_leaves_a_periodic_state_alone`,
//! `a_dry_planet_reaches_the_periodic_state_of_its_years`.
//! Ticket M4-23 (the Newton–Krylov step):
//! `the_newton_step_settles_a_seasonal_dry_planet`,
//! `the_linearised_year_is_the_derivative_of_an_affine_year`, and the
//! Newton–Krylov step of an unchanged year in
//! `the_balance_step_leaves_a_periodic_state_alone`.
//! Ticket M4-13 (the energy limit of the evaporation): criterion 1
//! `evaporation_stays_within_its_energy` with
//! `the_sweeps_solve_a_limited_cell_exactly`,
//! `the_rows_solve_a_lifted_cell_exactly` and
//! `a_limited_ocean_rains_its_sunlight` (and the limited case of
//! `the_linearised_year_is_the_derivative_of_an_affine_year`), the energy
//! in `the_energy_is_the_absorbed_sunlight` and the balance step's land in
//! `the_balance_step_takes_the_limited_land`; criterion 2
//! `hot_planets_rain_within_their_sunlight`, and the Earth tests of
//! criterion 2 and 4 above, whose months are limited since.
//!
//! The Earth tests share one run of the Earth-parameter world of seed 1:
//! the sea surface of ticket M4-05 (its temperatures) and the circulation of
//! ticket M4-03 over the temperatures of ticket M4-02 (its winds), as the
//! sea surface itself was computed: 40,000 cells in release builds, the
//! world of the calibration, and 10,000 cells in debug builds, where the
//! world differs and the criteria have the thresholds stated in the tests.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::collections::VecDeque;
use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_math::rng::fnv1a64;
use kuniumi_sphere::{SphereGrid, coords};
use kuniumi_world::{PlanetParams, Settings};

use super::*;
use crate::stages::climate::circulation::{Circulation, monthly_circulation};
use crate::stages::climate::coupling::coupled_sea_surface;
use crate::stages::climate::energy_balance::{EnergyBalanceParams, monthly_temperature};
use crate::stages::climate::test_worlds::{
    EarthSea, Run, earth_10k, earth_reference, earth_sea_10k, earth_sea_reference, m4_60_balance,
    m4_60_sea, sea_model_of,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// Seconds in a day and millimetres in a metre, for printing.
const MM_DAY: f64 = 86_400.0 * 1_000.0;

/// Seconds in a Julian year, for printing.
const YEAR_S: f64 = 31_557_600.0;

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

/// The annual mean of twelve monthly fields.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// The area-weighted mean of `values` over the cells that `keep` selects.
fn mean_where(grid: &SphereGrid, values: &[f64], keep: impl Fn(usize) -> bool) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, v) in values.iter().enumerate() {
        if keep(i) {
            let a = grid.area_sr(i as u32);
            sum += a * v;
            area += a;
        }
    }
    assert!(area > 0.0, "no cells selected");
    sum / area
}

/// Asserts that `actual` and `expected` are the same double, bit for bit.
fn assert_same(actual: f64, expected: f64) {
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{actual} against {expected}"
    );
}

/// The CSR entry of each neighbour pair seen from the other side.
fn reverse_entries(grid: &SphereGrid) -> Vec<usize> {
    let mut offsets = vec![0];
    for i in 0..grid.len() {
        offsets.push(offsets[i] + grid.neighbors(i as u32).len());
    }
    let mut reverse = Vec::new();
    for i in 0..grid.len() {
        for &j in grid.neighbors(i as u32) {
            let s = grid
                .neighbors(j)
                .iter()
                .position(|&b| b as usize == i)
                .expect("symmetric neighbours");
            reverse.push(offsets[j as usize] + s);
        }
    }
    reverse
}

/// Twelve copies of one month.
fn months_of(month: &MoistureMonth) -> [MoistureMonth; MONTHS] {
    core::array::from_fn(|_| month.clone())
}

/// The surface temperatures of a uniform sea-level temperature `t` over
/// the heights `heights` (lapse rate of the energy balance, sea level 0).
fn surface_of(heights: &[f64], t: f64) -> Vec<f64> {
    heights
        .iter()
        .map(|&h| {
            if h > 0.0 {
                t - EnergyBalanceParams::LAPSE_RATE_K_M * h
            } else {
                t
            }
        })
        .collect()
}

/// The moisture's parameters with which its hand-solved tests were designed
/// (tickets M4-06 to M4-60): Earth's with the threshold, the gust speed, the
/// recycling and the divergent fraction of before ticket M4-61, `r_c` 0.85,
/// `U_g` 0.5 m/s, `β` 0.6 and `δ` 0.5, which made the defaults the values
/// tuned on Earth's relief (`the_parameters`); their scenarios (each piece
/// of the rows, the closed forms written with these values) stay bit for
/// bit.
fn designed() -> MoistureParams {
    MoistureParams {
        precipitation_threshold: 0.85,
        gust_speed_m_s: 0.5,
        recycling_fraction: 0.6,
        divergent_fraction: 0.5,
        ..MoistureParams::earth()
    }
}

// ---------------------------------------------------------------------------
// Parameters and saturation.

#[test]
fn the_parameters() {
    // `r_c`, `U_g`, `β` and `δ` tuned on Earth's relief in ticket M4-60, the
    // defaults since ticket M4-61 (module documentation, "Calibration"):
    // before, `r_c` 0.85, `U_g` 0.5 m/s since ticket M4-52 (1.5 m/s since
    // ticket M4-37, 2 m/s before), `β` 0.6 and `δ` 0.5.
    let earth = MoistureParams::earth();
    assert_same(earth.precipitation_threshold, 0.7);
    assert_same(earth.condensation_time_s, 4.0 * 3_600.0);
    assert_same(earth.dalton_number, 1.2e-3);
    assert_same(earth.gust_speed_m_s, 3.75);
    assert_same(earth.recycling_fraction, 0.59);
    assert_same(earth.convergence_efficiency, 1.0);
    assert_same(earth.orographic_efficiency, 0.75);
    assert_same(earth.divergent_fraction, 0.15);
    assert_same(earth.lapse_rate_k_m, EnergyBalanceParams::LAPSE_RATE_K_M);
    assert_same(
        earth.surface_pressure_pa,
        PlanetParams::earth().surface_pressure_pa,
    );
    assert_same(earth.radius_m, PlanetParams::earth().radius_m);
    // Another planet keeps the constants and takes its pressure and radius.
    let other = MoistureParams::for_planet(&PlanetParams {
        surface_pressure_pa: 2e5,
        radius_m: 3.0e6,
        surface_gravity_m_s2: 5.0,
        ..PlanetParams::earth()
    });
    assert_eq!(
        other,
        MoistureParams {
            surface_pressure_pa: 2e5,
            radius_m: 3.0e6,
            ..earth
        }
    );
}

#[test]
fn saturation_follows_clausius_clapeyron() {
    // At the triple point exactly e_t.
    assert_same(saturation_vapour_pressure_pa(TRIPLE_POINT_K), 611.657);
    // The closed form e_t exp((L/R_v)(1/T_t − 1/T)), L_v at and above T_t,
    // L_s below.
    for (t, l) in [(250.0_f64, 2.834e6_f64), (288.0, 2.501e6), (300.0, 2.501e6)] {
        let expected = 611.657 * ((l / 461.5) * (1.0 / 273.16 - 1.0 / t)).exp();
        let e = saturation_vapour_pressure_pa(t);
        assert!(
            (e / expected - 1.0).abs() <= 1e-12,
            "{t} K: {e} against {expected}"
        );
    }
    // Against the empirical fits: Bolton (1980, eq. 10) over water,
    // e = 611.2 exp(17.67 (T − 273.15) / (T − 29.65)) Pa, within 2.6 % at
    // 273–303 K (the constant latent heat over-states the steepness as T
    // rises: 1.2 % at 293 K, 2.5 % at 303 K, 4.2 % at 313 K); Murphy & Koop
    // (2005, eq. 7) over ice, exp(9.550426 − 5723.265/T + 3.53068 ln T −
    // 0.00728332 T) Pa, within 0.25 % at 253–273 K (0.20 % at 253 K).
    let mut worst_water: f64 = 0.0;
    for t in 273..=303 {
        let t = f64::from(t);
        let bolton = 611.2 * (17.67 * (t - 273.15) / (t - 29.65)).exp();
        worst_water = worst_water.max((saturation_vapour_pressure_pa(t) / bolton - 1.0).abs());
    }
    let mut worst_ice: f64 = 0.0;
    for t in 253..=273 {
        let t = f64::from(t);
        let murphy = (9.550426 - 5723.265 / t + 3.53068 * t.ln() - 0.00728332 * t).exp();
        worst_ice = worst_ice.max((saturation_vapour_pressure_pa(t) / murphy - 1.0).abs());
    }
    println!("against Bolton {worst_water:.4}, against Murphy & Koop {worst_ice:.4}");
    assert!(worst_water <= 0.026);
    assert!(worst_ice <= 0.0025);
    // The boiling point at 1 atm: 1/T_b = 1/T_t − (R_v/L_v) ln(p/e_t),
    // 367.93 K by hand with the constant latent heat.
    let tb = boiling_temperature_k(101_325.0);
    let expected = 1.0 / (1.0 / 273.16 - (461.5 / 2.501e6) * (101_325.0_f64 / 611.657).ln());
    assert!(
        (tb - expected).abs() <= 1e-9 && (tb - 367.93).abs() < 0.01,
        "{tb}"
    );
    assert!((saturation_vapour_pressure_pa(tb) / 101_325.0 - 1.0).abs() <= 1e-12);
}

#[test]
fn the_scale_height_is_that_of_the_lapse_rate() {
    // H_w = R_v T² / (Γ (L − R_v T)): 2,486.8 m at 288 K, 2,704.7 m at
    // 300 K, 1,632.3 m at 250 K (over ice), by hand.
    let gamma = EnergyBalanceParams::LAPSE_RATE_K_M;
    for (t, expected) in [(288.0, 2_486.83), (300.0, 2_704.70), (250.0, 1_632.26)] {
        let h = vapour_scale_height_m(t, gamma);
        assert!((h - expected).abs() < 0.01, "{t} K: {h} m");
    }
    // The saturated column W_s = ρ_vs H_w over a surface at T: since
    // dρ_vs/dT = ρ_vs/(Γ H_w), raising the surface by dz (T falls by Γ dz)
    // changes it by dW_s/dz = −ρ_vs (1 + Γ dH_w/dT), with
    // Γ dH_w/dT = R_v T (2L − R_v T) / (L − R_v T)² by hand: 8.7 % (250 K,
    // over ice) to 12.1 % (300 K) more than the vapour of the lowest metre,
    // as ρ_vs H_w is the leading term of the column's integral along the
    // lapse rate (module documentation). Central differences over ±1 m.
    for (t, l) in [
        (250.0, 2.834e6),
        (270.0, 2.834e6),
        (288.0, 2.501e6),
        (300.0, 2.501e6),
    ] {
        let column = |t: f64| {
            saturation_vapour_pressure_pa(t) / (461.5 * t) * vapour_scale_height_m(t, gamma)
        };
        let slope = (column(t - gamma) - column(t + gamma)) / 2.0;
        let density = saturation_vapour_pressure_pa(t) / (461.5 * t);
        let rt = 461.5 * t;
        let factor = 1.0 + rt * (2.0 * l - rt) / ((l - rt) * (l - rt));
        println!("{t} K: dW_s/dz {slope:e}, ρ_vs {density:e}, factor {factor:.4}");
        assert!((slope / -(density * factor) - 1.0).abs() <= 1e-6);
        assert!(factor > 1.08 && factor < 1.13);
    }
}

// ---------------------------------------------------------------------------
// The transport.

/// A world of land at 100 m everywhere (no ocean, no slope), sea level 0.
fn flat_land(n: usize) -> Vec<f64> {
    vec![100.0; n]
}

#[test]
fn edge_flows_are_antisymmetric_and_the_divergent_part_scales_by_delta() {
    let run = earth_10k();
    let grid = &run.world.grid;
    let n = grid.len();
    let reverse = reverse_entries(grid);
    let circulation = monthly_circulation(&PlanetParams::earth(), grid, &run.temperature);
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    for delta in [0.0, 0.5, 1.0] {
        let params = MoistureParams {
            divergent_fraction: delta,
            ..MoistureParams::earth()
        };
        let model = MoistureModel::new(&params, grid, heights, run.world.sea_level_m, YEAR_S);
        let month = model.month(
            &circulation.wind_east_m_s[0],
            &circulation.wind_north_m_s[0],
            &run.temperature.surface_k[0],
        );
        // The flows of an edge cancel bit for bit.
        for (k, &b) in reverse.iter().enumerate() {
            assert_same(month.flow()[k], -month.flow()[b]);
        }
        // The effective divergence is δ D.
        let d = month.divergence_per_s();
        let largest = d.iter().fold(0.0_f64, |a, &x| a.max(x.abs()));
        let worst = (0..n).fold(0.0_f64, |a, i| {
            a.max((month.effective_divergence_per_s()[i] - delta * d[i]).abs())
        });
        println!(
            "δ = {delta}: largest divergence {largest:e} 1/s, error {:e} of it, potential {:?}",
            worst / largest,
            month.potential_solve()
        );
        assert!(largest > 1e-6);
        assert!(worst <= 1e-9 * largest);
        assert!(month.potential_solve().converged());
    }
    // Simple winds on the 10,000-cell grid: a solid-body rotation
    // (u = U cos φ) is free of divergence, the meridional v = V cos φ has
    // the divergence −2 V sin φ / R (the sphere's (1/(R cos φ))
    // ∂(v cos φ)/∂φ), and a height z = Z sin φ under it has the upslope
    // wind V cos φ · Z cos φ / R.
    let grid = grid_10k();
    let n = grid.len();
    let r = PlanetParams::earth().radius_m;
    let (u0, v0, z0) = (10.0, 10.0, 2_000.0);
    let lat: Vec<f64> = (0..n)
        .map(|i| coords::lat_lon(grid.position(i as u32)).0)
        .collect();
    let heights: Vec<f64> = lat.iter().map(|&p| 100.0 + z0 * (p.sin() + 1.0)).collect();
    let model = MoistureModel::new(&MoistureParams::earth(), grid, &heights, 0.0, YEAR_S);
    let t = vec![288.0; n];
    let zero = vec![0.0; n];
    let rotation = model.month(
        &lat.iter().map(|p| u0 * p.cos()).collect::<Vec<_>>(),
        &zero,
        &t,
    );
    let meridional = model.month(
        &zero,
        &lat.iter().map(|p| v0 * p.cos()).collect::<Vec<_>>(),
        &t,
    );
    let scale = 2.0 * v0 / r;
    let rotation_worst = rotation
        .divergence_per_s()
        .iter()
        .fold(0.0_f64, |a, &x| a.max(x.abs()));
    let (mut worst, mut sq) = (0.0_f64, 0.0);
    let (mut up_worst, mut up_sq) = (0.0_f64, 0.0);
    for (i, &phi) in lat.iter().enumerate() {
        let e = meridional.divergence_per_s()[i] - (-2.0 * v0 * phi.sin() / r);
        worst = worst.max(e.abs());
        sq += e * e;
        let expected = v0 * z0 * phi.cos() * phi.cos() / r;
        let e = meridional.upslope_m_s()[i] - expected;
        up_worst = up_worst.max(e.abs());
        up_sq += e * e;
    }
    let up_scale = v0 * z0 / r;
    println!(
        "solid body: largest divergence {:.4} of 2V/R; v = V cos φ: largest error {:.4}, \
         RMS {:.4}; upslope: largest error {:.4}, RMS {:.4} of VZ/R",
        rotation_worst / scale,
        worst / scale,
        (sq / n as f64).sqrt() / scale,
        up_worst / up_scale,
        (up_sq / n as f64).sqrt() / up_scale
    );
    // Measured: 0.0092; 0.021 and 0.0051; 0.010 and 0.0023.
    assert!(rotation_worst <= 0.02 * scale);
    assert!(worst <= 0.05 * scale && (sq / n as f64).sqrt() <= 0.01 * scale);
    assert!(up_worst <= 0.05 * up_scale && (up_sq / n as f64).sqrt() <= 0.01 * up_scale);
}

#[test]
fn transport_conserves_water_and_is_monotone() {
    // Criterion 1. A flat land planet (no ocean, no slope, no convergence
    // term) under Earth's winds of January (10,000 cells), hot enough that
    // no column reaches the threshold (the boiling point at 1 atm, a
    // saturated column of about 2,460 kg/m², a threshold of about
    // 2,100 kg/m²), from a random vapour of
    // 0–1 kg/m²: nothing evaporates or rains, so a year of sub-steps keeps
    // the planet's vapour within the solver's tolerance, with the full
    // divergence of the wind (δ = 1) and without it (δ = 0); without it no
    // value leaves the start's range (the upwind scheme is monotone).
    let run = earth_10k();
    let grid = &run.world.grid;
    let n = grid.len();
    let circulation = monthly_circulation(&PlanetParams::earth(), grid, &run.temperature);
    let mut rng = Rng::for_stream(1, "test/moisture");
    let start: Vec<f64> = (0..n).map(|_| rng.next_f64()).collect();
    let total = |w: &[f64]| (0..n).map(|i| grid.area_sr(i as u32) * w[i]).sum::<f64>();
    for delta in [1.0, 0.0] {
        let params = MoistureParams {
            divergent_fraction: delta,
            convergence_efficiency: 0.0,
            ..MoistureParams::earth()
        };
        let model = MoistureModel::new(&params, grid, &flat_land(n), 0.0, YEAR_S);
        let month = model.month(
            &circulation.wind_east_m_s[0],
            &circulation.wind_north_m_s[0],
            &vec![400.0; n],
        );
        let mut w = start.clone();
        for _ in 0..MONTHS * 4 {
            let step = model.substep(&month, &mut w);
            assert!(step.settled && step.solves_converged);
            assert!(step.precipitation_kg_m2_s.iter().all(|&p| p == 0.0));
            assert!(step.evaporation_kg_m2_s.iter().all(|&e| e == 0.0));
        }
        let drift = (total(&w) - total(&start)).abs() / total(&start);
        let (lo, hi) = w
            .iter()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        let moved = (0..n).fold(0.0_f64, |a, i| a.max((w[i] - start[i]).abs()));
        println!(
            "δ = {delta}: drift {drift:e}, range {lo:e} to {hi:.4}, largest change {moved:.3}"
        );
        assert!(drift <= 1e-10);
        assert!(moved > 0.1);
        if delta == 0.0 {
            let (slo, shi) = start
                .iter()
                .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
            assert!(lo >= slo - 1e-9 && hi <= shi + 1e-9);
        }
    }
}

#[test]
fn the_vapour_flux_is_the_upwind_flow() {
    // The flux through an edge is its flow times the upwind cell's vapour
    // times R², and the fluxes of an edge cancel bit for bit.
    let run = earth_10k();
    let grid = &run.world.grid;
    let n = grid.len();
    let circulation = monthly_circulation(&PlanetParams::earth(), grid, &run.temperature);
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid,
        heights,
        run.world.sea_level_m,
        YEAR_S,
    );
    let month = model.month(
        &circulation.wind_east_m_s[6],
        &circulation.wind_north_m_s[6],
        &run.temperature.surface_k[6],
    );
    let mut rng = Rng::for_stream(2, "test/moisture");
    let w: Vec<f64> = (0..n).map(|_| 50.0 * rng.next_f64()).collect();
    let flux = model.vapour_flux_kg_s(&month, &w);
    let reverse = reverse_entries(grid);
    let r2 = PlanetParams::earth().radius_m * PlanetParams::earth().radius_m;
    let mut k = 0;
    for i in 0..n {
        for &j in grid.neighbors(i as u32) {
            let c = month.flow()[k];
            let up = if c > 0.0 { w[i] } else { w[j as usize] };
            assert_same(flux[k], c * up * r2);
            assert_same(flux[k], -flux[reverse[k]]);
            k += 1;
        }
    }
}

// ---------------------------------------------------------------------------
// Single cells and closed forms.

#[test]
fn a_still_ocean_relaxes_to_its_balance() {
    // An ocean planet at a uniform 288 K without wind: every cell
    // evaporates with the gust speed alone, C_E U_g (ρ_vs − W/H_w), and
    // rains its excess over r_c W_s in τ_c, so its steady vapour is
    // W = (C_E U_g ρ_vs + r_c W_s/τ_c) / (C_E U_g/H_w + 1/τ_c), with the
    // precipitation and evaporation equal: by hand, from the closed forms
    // of the saturation.
    let grid = grid_10k();
    let n = grid.len();
    let params = designed();
    let model = MoistureModel::new(&params, grid, &vec![-1_000.0; n], 0.0, YEAR_S);
    let zero = vec![0.0; n];
    let month = model.month(&zero, &zero, &vec![288.0; n]);
    let moisture = model.periodic_state(&months_of(&month));
    let e = 611.657 * ((2.501e6_f64 / 461.5) * (1.0 / 273.16 - 1.0 / 288.0)).exp();
    let rho = e / (461.5 * 288.0);
    let h = 461.5 * 288.0 * 288.0 / (6.5e-3 * (2.501e6 - 461.5 * 288.0));
    // C_E U_g with U_g = 0.5 m/s since ticket M4-52 (1.5 m/s since ticket
    // M4-37, 2 m/s before).
    let (ce, tau, rc) = (1.2e-3 * 0.5, 14_400.0, 0.85);
    let w = (ce * rho + rc * rho * h / tau) / (ce / h + 1.0 / tau);
    let p = (w - rc * rho * h) / tau / 1_000.0;
    println!(
        "W {w:.6} kg/m², P {:.6} mm/day; {} years",
        p * MM_DAY,
        moisture.years
    );
    for m in 0..MONTHS {
        for i in 0..n {
            assert!((moisture.vapour_kg_m2[m][i] / w - 1.0).abs() <= 1e-9);
            assert!((moisture.precipitation_m_s[m][i] / p - 1.0).abs() <= 1e-6);
            assert!((moisture.evaporation_m_s[m][i] / p - 1.0).abs() <= 1e-6);
        }
    }
    assert!(moisture.converged && moisture.unsettled_steps == 0 && moisture.failed_solves == 0);
}

#[test]
fn land_recycles_its_share_and_lift_rains() {
    // On Earth's world (10,000 cells, July): every land cell evaporates the
    // share β of its precipitation, bit for bit; the ocean evaporates by
    // the bulk formula; and a cell's precipitation is its lift
    // ε_c (−δ D)⁺ + ε_o (v·∇z)⁺ / H_w times its vapour plus its excess over
    // the threshold in τ_c, recomputed here from the month's fields.
    let run = earth_10k();
    let grid = &run.world.grid;
    let n = grid.len();
    let params = designed();
    let circulation = monthly_circulation(&PlanetParams::earth(), grid, &run.temperature);
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = MoistureModel::new(&params, grid, heights, run.world.sea_level_m, YEAR_S);
    let (ue, vn, t) = (
        &circulation.wind_east_m_s[6],
        &circulation.wind_north_m_s[6],
        &earth_sea_10k().temperature.surface_k[6],
    );
    let month = model.month(ue, vn, t);
    let mut w = model.threshold_kg_m2(&month);
    let mut step = model.substep(&month, &mut w);
    for _ in 0..3 {
        step = model.substep(&month, &mut w);
    }
    let active = &step.active;
    let (mut land, mut lifted, mut raining) = (0, 0, 0);
    for i in 0..n {
        let p = step.precipitation_kg_m2_s[i];
        let h = month.scale_height_m()[i];
        let threshold = params.precipitation_threshold * month.saturated_kg_m2()[i];
        let lift = params.convergence_efficiency
            * (-month.effective_divergence_per_s()[i]).max(0.0)
            + params.orographic_efficiency * month.upslope_m_s()[i].max(0.0) / h;
        let excess = if active[i] {
            (w[i] - threshold) / params.condensation_time_s
        } else {
            0.0
        };
        let expected = lift * w[i] + excess;
        assert!(
            (p - expected).abs() <= 1e-12 * expected.abs().max(1e-12),
            "cell {i}: {p} against {expected}"
        );
        assert_eq!(active[i], w[i] > threshold);
        if model.ocean()[i] {
            // The gust speed U_g = 0.5 m/s since ticket M4-52 (1.5 m/s since
            // ticket M4-37, 2 m/s before).
            let speed = (ue[i] * ue[i] + vn[i] * vn[i] + 0.5 * 0.5).sqrt();
            let e = 1.2e-3 * speed * (month.saturation_density_kg_m3()[i] - w[i] / h);
            assert!((step.evaporation_kg_m2_s[i] - e).abs() <= 1e-12 * e.abs());
        } else {
            land += 1;
            assert_same(step.evaporation_kg_m2_s[i], 0.6 * p);
        }
        lifted += usize::from(lift > 0.0);
        raining += usize::from(active[i]);
    }
    println!("{land} land cells, {lifted} lifted, {raining} above the threshold");
    assert!(land > 1_000 && lifted > 1_000 && raining > 100);
}

#[test]
fn the_sweeps_solve_a_cell_exactly() {
    // Ticket M4-14. Without wind (no transport, no lift) every row is its
    // own equation and the downwind order is the index order, so one
    // nonlinear sweep solves each cell's piecewise-linear equation exactly,
    // and in a sub-step the solve that follows only confirms it (one solve,
    // its set repeating). By hand, with e = C_E U_g on the ocean and the land's
    // share 1 − β = 0.4 of its precipitation lost: below the threshold
    // W' = (W/Δt + e ρ_vs)/(1/Δt + e/H_w) (on land W' = W); above it
    // W' = (W/Δt + e ρ_vs + κ r_c W_s/τ_c)/(1/Δt + e/H_w + κ/τ_c), κ = 1 on
    // the ocean and 0.4 on land; a cell rains where the first exceeds the
    // threshold. A random start of 0 to 2 r_c W_s at a uniform 288 K, a
    // third of the cells land: both branches on both surfaces, within
    // 10⁻¹² of the closed form.
    let grid = grid_10k();
    let n = grid.len();
    let params = designed();
    let heights: Vec<f64> = (0..n)
        .map(|i| if i % 3 == 0 { 100.0 } else { -1_000.0 })
        .collect();
    let model = MoistureModel::new(&params, grid, &heights, 0.0, YEAR_S);
    let zero = vec![0.0; n];
    let month = model.month(&zero, &zero, &vec![288.0; n]);
    assert_eq!(month.downwind_order(), (0..n as u32).collect::<Vec<u32>>());
    let rho = month.saturation_density_kg_m3()[0];
    let h = month.scale_height_m()[0];
    let threshold = 0.85 * month.saturated_kg_m2()[0];
    // C_E U_g with U_g = 0.5 m/s since ticket M4-52 (1.5 m/s since ticket
    // M4-37, 2 m/s before).
    let (dt, tau, e) = (model.substep_s(), 14_400.0, 1.2e-3 * 0.5);
    let mut rng = Rng::for_stream(3, "test/moisture");
    let start: Vec<f64> = (0..n).map(|_| 2.0 * threshold * rng.next_f64()).collect();
    let mut swept = start.clone();
    nonlinear_sweep(&month.advection, &model.rows(&month, &start), &mut swept);
    let mut w = start.clone();
    let step = model.substep(&month, &mut w);
    assert!(step.settled && step.solves_converged);
    assert_eq!(step.active_set_iterations, 1);
    let mut counts = [0usize; 4];
    for i in 0..n {
        let (exchange, keep) = if model.ocean()[i] {
            (e, 1.0)
        } else {
            (0.0, 0.4)
        };
        let dry = (start[i] / dt + exchange * rho) / (1.0 / dt + exchange / h);
        let rains = dry > threshold;
        let expected = if rains {
            (start[i] / dt + exchange * rho + keep * threshold / tau)
                / (1.0 / dt + exchange / h + keep / tau)
        } else {
            dry
        };
        for (what, v) in [("one sweep", swept[i]), ("the sub-step", w[i])] {
            assert!(
                (v - expected).abs() <= 1e-12 * expected,
                "{what}, cell {i}: {v} against {expected}"
            );
        }
        assert_eq!(step.active[i], rains, "cell {i}");
        counts[usize::from(model.ocean()[i]) * 2 + usize::from(rains)] += 1;
    }
    println!("land dry, land raining, ocean dry, ocean raining: {counts:?}");
    assert!(counts.iter().all(|&c| c > 100));
}

#[test]
fn the_sweeps_solve_a_limited_cell_exactly() {
    // Ticket M4-13. As `the_sweeps_solve_a_cell_exactly`, with each cell's
    // evaporation limited to E_max = G/L_v of a random energy G (0 to
    // 30 W/m² on the ocean, whose bulk evaporation is here 3–19 W/m², and
    // 0 to 300 W/m² on land, whose recycling of a raining cell reaches
    // about 150 W/m²): one sweep solves each cell's piecewise-linear
    // equation exactly and the sub-step's solve confirms it. By hand, per
    // unit area, with e = C_E U_g on the ocean, r = 1 where the cell rains
    // its excess over the threshold and 0 elsewhere, and κ the land's share
    // 1 − β = 0.4 kept:
    // - the ocean, free: W' (1/Δt + e/H_w + r/τ_c) = W/Δt + e ρ_vs + r r_c W_s/τ_c;
    // - the ocean, limited: W' (1/Δt + r/τ_c) = W/Δt + E_max + r r_c W_s/τ_c;
    // - land, free: W' (1/Δt + r κ/τ_c) = W/Δt + r κ r_c W_s/τ_c;
    // - land, limited: W' (1/Δt + r/τ_c) = W/Δt + E_max + r r_c W_s/τ_c;
    // the piece being the one whose solution agrees with it (it rains where
    // W' exceeds the threshold, it is limited where the bulk evaporation
    // e (ρ_vs − W'/H_w), or the recycling β r (W' − r_c W_s)/τ_c, exceeds
    // E_max). Every piece occurs more than 50 times; the limited cells
    // evaporate E_max bit for bit.
    let grid = grid_10k();
    let n = grid.len();
    let params = designed();
    let heights: Vec<f64> = (0..n)
        .map(|i| if i % 3 == 0 { 100.0 } else { -1_000.0 })
        .collect();
    let model = MoistureModel::new(&params, grid, &heights, 0.0, YEAR_S);
    let zero = vec![0.0; n];
    let mut rng = Rng::for_stream(4, "test/moisture");
    let energy: Vec<f64> = (0..n)
        .map(|i| rng.next_f64() * if model.ocean()[i] { 30.0 } else { 300.0 })
        .collect();
    let month = model.month_limited(&zero, &zero, &vec![288.0; n], &energy);
    let rho = month.saturation_density_kg_m3()[0];
    let h = month.scale_height_m()[0];
    let threshold = 0.85 * month.saturated_kg_m2()[0];
    let (dt, tau, e, beta) = (model.substep_s(), 14_400.0, 1.2e-3 * 0.5, 0.6);
    let start: Vec<f64> = (0..n).map(|_| 2.0 * threshold * rng.next_f64()).collect();
    let mut swept = start.clone();
    nonlinear_sweep(&month.advection, &model.rows(&month, &start), &mut swept);
    let mut w = start.clone();
    let step = model.substep(&month, &mut w);
    assert!(step.settled && step.solves_converged);
    assert_eq!(step.active_set_iterations, 1);
    let mut counts = [0usize; 8];
    for i in 0..n {
        let ocean = model.ocean()[i];
        let e_max = energy[i] / 2.501e6;
        let solve = |r: f64, limited: bool| -> f64 {
            match (ocean, limited) {
                (true, false) => {
                    (start[i] / dt + e * rho + r * threshold / tau) / (1.0 / dt + e / h + r / tau)
                }
                (false, false) => {
                    (start[i] / dt + r * 0.4 * threshold / tau) / (1.0 / dt + r * 0.4 / tau)
                }
                (_, true) => (start[i] / dt + e_max + r * threshold / tau) / (1.0 / dt + r / tau),
            }
        };
        let agrees = |x: f64, rains: bool, limited: bool| -> bool {
            let r = if rains { 1.0 } else { 0.0 };
            let free = if ocean {
                e * (rho - x / h)
            } else {
                beta * r * (x - threshold) / tau
            };
            (x > threshold) == rains && (free > e_max) == limited
        };
        let mut found = None;
        for (rains, limited) in [(false, false), (false, true), (true, false), (true, true)] {
            let x = solve(if rains { 1.0 } else { 0.0 }, limited);
            if found.is_none() && agrees(x, rains, limited) {
                found = Some((x, rains, limited));
            }
        }
        let (expected, rains, limited) = found.expect("a piece that agrees with its solution");
        for (what, v) in [("one sweep", swept[i]), ("the sub-step", w[i])] {
            assert!(
                (v - expected).abs() <= 1e-12 * expected,
                "{what}, cell {i}: {v} against {expected}"
            );
        }
        assert_eq!(
            (step.active[i], step.limited[i]),
            (rains, limited),
            "cell {i}"
        );
        if limited {
            assert_same(
                step.evaporation_kg_m2_s[i],
                month.evaporation_limit_kg_m2_s()[i],
            );
            assert!((month.evaporation_limit_kg_m2_s()[i] / e_max - 1.0).abs() <= 1e-15);
        } else {
            assert!(
                step.evaporation_kg_m2_s[i] <= e_max * (1.0 + 1e-12),
                "cell {i}"
            );
        }
        counts[usize::from(ocean) * 4 + usize::from(rains) * 2 + usize::from(limited)] += 1;
    }
    println!(
        "land dry free, dry limited, raining free, raining limited, then the ocean's: {counts:?}"
    );
    // Land below the threshold has nothing to recycle, so it is never limited.
    assert_eq!(counts[1], 0);
    for (k, &c) in counts.iter().enumerate() {
        assert!(k == 1 || c > 50, "piece {k}: {counts:?}");
    }
}

#[test]
fn the_rows_solve_a_lifted_cell_exactly() {
    // Ticket M4-13, review round 1 (R1-1): each row of a sub-step with lift
    // and transport, solved by itself for its neighbours' vapour
    // (`SubstepRows::solve`, the nonlinear sweeps' step), is the hand
    // solution of its own piecewise-linear equation. Earth's world (10,000
    // cells), July's winds (lift from convergence and slopes) and surface
    // temperatures, a random vapour of 0 to 2 r_c W_s, and random energies
    // on both sides of the limit's breakpoints: on land with lift
    // G = L β lift r_c W_s f, f in [0, 2), so that the recycling reaches
    // E_max below the threshold (f < 1, at W = E_max/(β lift)) or above it;
    // elsewhere G = L u f with u the cell's evaporation at its start
    // (the bulk formula; on land β times 1 mm/day). By hand, in the units
    // of the rows (`out` the month's outflows, `s` the inflow, keep 1 on
    // the ocean and where the land is limited, 1 − β elsewhere):
    // W' (out + a/Δt + a keep lift + [ocean, free] a e/H_w + r a keep/τ_c)
    //   + s = a W/Δt + [ocean, free] a e ρ_vs + [limited] a E_max
    //   + r a keep r_c W_s/τ_c,
    // the piece (r, limited) the one whose solution agrees with it (it rains
    // above the threshold; it is limited where e (ρ_vs − W'/H_w), or on land
    // β (lift W' + r (W' − r_c W_s)/τ_c), exceeds E_max). Within 10⁻¹² of
    // the hand value, and the rows' own breakpoint of the limit
    // (`SubstepRows::is_limited`) agrees; every piece of land with lift
    // occurs, limited both below and above the threshold.
    let earth = earth_moisture_10k();
    let world = &earth.run.world;
    let model = &MoistureModel::new(
        &designed(),
        &world.grid,
        &world.field(SURFACE_HEIGHT).expect("heights").values,
        world.sea_level_m,
        YEAR_S,
    );
    let n = model.len();
    let p = model.params();
    let (dt, tau, beta) = (
        model.substep_s(),
        p.condensation_time_s,
        p.recycling_fraction,
    );
    let k = 6;
    let free_month = model.month(
        &earth.circulation.wind_east_m_s[k],
        &earth.circulation.wind_north_m_s[k],
        &earth.surface_k[k],
    );
    let mut rng = Rng::for_stream(5, "test/moisture");
    let threshold: Vec<f64> = free_month
        .saturated_kg_m2()
        .iter()
        .map(|w| p.precipitation_threshold * w)
        .collect();
    let start: Vec<f64> = (0..n)
        .map(|i| 2.0 * threshold[i] * rng.next_f64())
        .collect();
    let energy: Vec<f64> = (0..n)
        .map(|i| {
            let latent = latent_heat_j_kg(earth.surface_k[k][i]);
            let lift = free_month.lift_per_s[i];
            let f = 2.0 * rng.next_f64();
            if model.ocean()[i] {
                let e = free_month.exchange_m_s[i]
                    * (free_month.saturation_density_kg_m3()[i]
                        - start[i] / free_month.scale_height_m()[i]);
                latent * e.max(0.0) * f
            } else if lift > 0.0 {
                latent * beta * lift * threshold[i] * f
            } else {
                latent * beta * 1e-3 / 86_400.0 * 1_000.0 * f
            }
        })
        .collect();
    let month = model.month_limited(
        &earth.circulation.wind_east_m_s[k],
        &earth.circulation.wind_north_m_s[k],
        &earth.surface_k[k],
        &energy,
    );
    let rows = model.rows(&month, &start);
    let x: Vec<f64> = month.order.iter().map(|&i| start[i as usize]).collect();
    // Land with lift: dry free, dry limited, raining free, raining limited;
    // then the ocean's four.
    let mut counts = [0usize; 8];
    for (q, &cell) in month.order.iter().enumerate() {
        let i = cell as usize;
        let (columns, values) = month.advection.row(q);
        let mut inflow = 0.0;
        for (&c, &v) in columns.iter().zip(values) {
            inflow += v * x[c as usize];
        }
        let a = model.areas_sr[i];
        let ocean = model.ocean()[i];
        let lift = month.lift_per_s[i];
        let (e, rho, h) = (
            month.exchange_m_s[i],
            month.saturation_density_kg_m3()[i],
            month.scale_height_m()[i],
        );
        let thr = threshold[i];
        let e_max = energy[i] / latent_heat_j_kg(earth.surface_k[k][i]);
        let out = month.advection.diagonal()[q];
        let solve = |r: f64, limited: bool| -> f64 {
            let keep = if ocean || limited { 1.0 } else { 1.0 - beta };
            let mut d = out + a / dt + a * keep * lift + r * a * keep / tau;
            let mut b = a * start[i] / dt + r * a * keep * thr / tau;
            if ocean && !limited {
                d += a * e / h;
                b += a * e * rho;
            }
            if limited {
                b += a * e_max;
            }
            (b - inflow) / d
        };
        let agrees = |x: f64, rains: bool, limited: bool| -> bool {
            let r = if rains { 1.0 } else { 0.0 };
            let free = if ocean {
                e * (rho - x / h)
            } else {
                beta * (lift * x + r * (x - thr) / tau)
            };
            (x > thr) == rains && (free > e_max) == limited
        };
        let mut found = None;
        for (rains, limited) in [(false, false), (false, true), (true, false), (true, true)] {
            let v = solve(if rains { 1.0 } else { 0.0 }, limited);
            if found.is_none() && agrees(v, rains, limited) {
                found = Some((v, rains, limited));
            }
        }
        let (expected, rains, limited) = found.expect("a piece that agrees with its solution");
        let got = rows.solve(q, inflow);
        assert!(
            (got - expected).abs() <= 1e-12 * (expected.abs() + thr),
            "cell {i}: {got} against {expected}"
        );
        assert_eq!(rows.is_limited(q, expected), limited, "cell {i}");
        assert_eq!(expected > rows.limit[q], rains, "cell {i}");
        if ocean {
            counts[4 + usize::from(rains) * 2 + usize::from(limited)] += 1;
        } else if lift > 0.0 {
            counts[usize::from(rains) * 2 + usize::from(limited)] += 1;
        }
    }
    println!(
        "land with lift dry free, dry limited, raining free, raining limited, then the \
         ocean's: {counts:?}"
    );
    for (piece, &c) in counts.iter().enumerate() {
        assert!(c > 10, "piece {piece}: {counts:?}");
    }
}

#[test]
fn the_energy_is_the_absorbed_sunlight() {
    // Ticket M4-13, review round 2 (R2-1): the energy G of
    // `evaporation_energy_w_m2` on Earth's world (10,000 cells, the sea
    // surface's monthly temperatures) against the sunlight absorbed,
    // computed here: Q (1 − α) with the month's insolation and the albedo
    // written out from the energy balance's parameters (module
    // documentation of the energy balance, "Albedo" and "Sea ice"):
    // α = (1 − f) (α_type + b (μ_r − μ̄)) + f α_ice, with the ice fraction
    // f = (T_m − T)/(T_m − T_end) clamped to [0, 1], T_end the sea's freezing
    // point on the ocean and −10 °C on land. Every ocean cell's twelve
    // values are the mean of its twelve months, every land cell's its own
    // month's, within 10⁻¹²; the seasons make a difference (some ocean
    // cells' months differ from their mean by more than half of it, some
    // land cells' January and July by more than a tenth), so neither rule
    // passes for the other. The parameters are the coupled state's energy
    // balance's, whose albedos the limit takes since ticket M4-61
    // (`SeaSurfaceParams::energy_balance`; the energy balance alone's, then
    // the same, before). Since ticket M4-62 a land cell's snow takes the
    // albedo of its ice sheet, α_ice + s (α_sheet − α_ice), its share s the
    // snow cover of its warmest month's surface temperature (some cells of
    // this world have one).
    let earth = earth_moisture_10k();
    let params = PlanetParams::earth();
    let grid = &earth.run.world.grid;
    let n = grid.len();
    let ep = SeaSurfaceParams::energy_balance(&params);
    let insolation = crate::stages::climate::insolation::monthly_insolation(&params, grid);
    let zenith = crate::stages::climate::insolation::monthly_zenith_cosine(&params, grid);
    let cover = |ocean: bool, t: f64| {
        let end = if ocean {
            ep.sea_water_freezing_temperature_k
        } else {
            ep.frozen_temperature_k
        };
        ((ep.melting_temperature_k - t) / (ep.melting_temperature_k - end)).clamp(0.0, 1.0)
    };
    let share = |i: usize| -> f64 {
        if earth.model.ocean()[i] {
            return 0.0;
        }
        let warmest = (0..MONTHS)
            .map(|k| earth.surface_k[k][i])
            .fold(f64::NEG_INFINITY, f64::max);
        cover(false, warmest)
    };
    let absorbed = |k: usize, i: usize| -> f64 {
        let ocean = earth.model.ocean()[i];
        let t = earth.surface_k[k][i];
        let base = if ocean {
            ep.ocean_albedo
        } else {
            ep.land_albedo
        };
        let free = base + ep.albedo_zenith_slope * (ep.reference_zenith_cosine - zenith[k][i]);
        let f = cover(ocean, t);
        let snow = ep.ice_albedo + share(i) * (ep.ice_sheet_albedo - ep.ice_albedo);
        insolation[k][i] * (1.0 - ((1.0 - f) * free + f * snow))
    };
    let sheets = (0..n).filter(|&i| share(i) > 0.0).count();
    let (mut seasonal_ocean, mut seasonal_land) = (0, 0);
    for i in 0..n {
        let months: Vec<f64> = (0..MONTHS).map(|k| absorbed(k, i)).collect();
        if earth.model.ocean()[i] {
            let mean = months.iter().sum::<f64>() / MONTHS as f64;
            for k in 0..MONTHS {
                let g = earth.energy[k][i];
                assert!(
                    (g - mean).abs() <= 1e-12 * mean.max(1e-12),
                    "ocean cell {i}, month {k}: {g} against the mean {mean}"
                );
            }
            seasonal_ocean += usize::from(months.iter().any(|&m| (m - mean).abs() > 0.5 * mean));
        } else {
            for (k, &m) in months.iter().enumerate() {
                let g = earth.energy[k][i];
                assert!(
                    (g - m).abs() <= 1e-12 * m.max(1e-12),
                    "land cell {i}, month {k}: {g} against {m}"
                );
            }
            let (january, july) = (earth.energy[0][i], earth.energy[6][i]);
            seasonal_land += usize::from((january - july).abs() > 0.1 * january.max(july));
        }
    }
    println!(
        "{seasonal_ocean} seasonal ocean cells, {seasonal_land} seasonal land cells, \
         {sheets} with an ice sheet"
    );
    assert!(seasonal_ocean > 1_000 && seasonal_land > 1_000);
    assert!(sheets > 0);
}

#[test]
fn the_balance_step_takes_the_limited_land() {
    // Ticket M4-13, review round 2 (R2-2): the land's change of the year's
    // operator where its evaporation is at its limit, all of its
    // precipitation lost, Δt a β (lift + r/τ_c) (r = 1 where it rains).
    // First, each cell's correction recorded from one sub-step of Earth's
    // July (10,000 cells, with lift) whose sets are set here, every cell
    // limited and every other one raining: on land Δt a β (lift + r/τ_c),
    // on the ocean −Δt a C_E U/H_w, by hand. Then the balance step of a
    // still land planet (no wind, no lift, 288 K) whose year rains in every
    // sub-step: with the land limited the diagonal is 48 Δt a/τ_c + μ a,
    // free 48 Δt a (1 − β)/τ_c + μ a, so for a change c everywhere
    // δ = u (1 + Δt κ/τ_c + μ/48)^(−24), u = c/(48 Δt κ/τ_c + μ), with κ = 1
    // and 1 − β, by hand.
    let earth = earth_moisture_10k();
    let model = &earth.model;
    let n = model.len();
    let p = model.params();
    let (dt, tau, beta) = (
        model.substep_s(),
        p.condensation_time_s,
        p.recycling_fraction,
    );
    let month = &earth.months[6];
    let raining: Vec<bool> = (0..n).map(|i| i % 2 == 0).collect();
    let mut sets = YearSets::new(n, false);
    sets.record(model, month, raining.clone(), vec![true; n]);
    let mut lifted = 0;
    for (i, &rains) in raining.iter().enumerate() {
        let a = model.areas_sr[i];
        let expected = if model.ocean()[i] {
            -(dt * a * month.exchange_m_s[i] / month.scale_height_m()[i])
        } else {
            let r = if rains { 1.0 / tau } else { 0.0 };
            lifted += usize::from(month.lift_per_s[i] > 0.0);
            dt * a * beta * (month.lift_per_s[i] + r)
        };
        assert!(
            (sets.limited_sr[i] - expected).abs() <= 1e-14 * expected.abs(),
            "cell {i}: {} against {expected}",
            sets.limited_sr[i]
        );
    }
    assert!(lifted > 1_000, "{lifted} land cells with lift");
    let grid = grid_10k();
    let land = MoistureModel::new(
        &MoistureParams::earth(),
        grid,
        &vec![1_000.0; n],
        0.0,
        YEAR_S,
    );
    let zero = vec![0.0; n];
    let still = land.month_limited(&zero, &zero, &vec![288.0; n], &vec![1.0; n]);
    let months = months_of(&still);
    let year = land.year_operator(&months);
    let (dt, mu, c) = (land.substep_s(), BALANCE_MASS, 1e-3);
    for (limited, keep) in [(true, 1.0), (false, 1.0 - beta)] {
        let mut sets = YearSets::new(n, false);
        for _ in 0..MONTHS * SUBSTEPS_PER_MONTH {
            sets.record(&land, &still, vec![true; n], vec![limited; n]);
        }
        let delta = land
            .balance_step(&year, &sets, &vec![c; n])
            .expect("a step");
        let mut expected = c / (48.0 * dt * keep / tau + mu);
        for _ in 0..24 {
            expected /= 1.0 + dt * keep / tau + mu / 48.0;
        }
        for d in &delta {
            assert!(
                (d / expected - 1.0).abs() <= 1e-9,
                "limited {limited}: {d:e} against {expected:e}"
            );
        }
    }
}

#[test]
fn a_limited_ocean_rains_its_sunlight() {
    // Ticket M4-13. The still ocean of `a_still_ocean_relaxes_to_its_balance`
    // under half the energy that its unlimited evaporation needs,
    // G = ½ L_v P₀: every cell evaporates E_max = G/L_v and rains its excess
    // at the same rate, so its steady vapour is W = r_c W_s + τ_c E_max (by
    // hand); and under an energy far above its evaporation (1,000 W/m²)
    // the periodic state is the unlimited one, bit for bit.
    let grid = grid_10k();
    let n = grid.len();
    let params = designed();
    let model = MoistureModel::new(&params, grid, &vec![-1_000.0; n], 0.0, YEAR_S);
    let zero = vec![0.0; n];
    let surface = vec![288.0; n];
    let e = 611.657 * ((2.501e6_f64 / 461.5) * (1.0 / 273.16 - 1.0 / 288.0)).exp();
    let rho = e / (461.5 * 288.0);
    let h = 461.5 * 288.0 * 288.0 / (6.5e-3 * (2.501e6 - 461.5 * 288.0));
    let (ce, tau, rc) = (1.2e-3 * 0.5, 14_400.0, 0.85);
    let w0 = (ce * rho + rc * rho * h / tau) / (ce / h + 1.0 / tau);
    let p0 = (w0 - rc * rho * h) / tau;
    let energy = 0.5 * 2.501e6 * p0;
    let e_max = energy / 2.501e6;
    let month = model.month_limited(&zero, &zero, &surface, &vec![energy; n]);
    let moisture = model.periodic_state(&months_of(&month));
    let w = rc * rho * h + tau * e_max;
    println!(
        "G {energy:.4} W/m²: W {w:.6} kg/m² (unlimited {w0:.6}), P = E {:.6} mm/day; {} years",
        e_max * 86_400.0,
        moisture.years
    );
    for m in 0..MONTHS {
        for i in 0..n {
            assert!((moisture.vapour_kg_m2[m][i] / w - 1.0).abs() <= 1e-9);
            assert!((moisture.precipitation_m_s[m][i] * 1_000.0 / e_max - 1.0).abs() <= 1e-6);
            assert!((moisture.evaporation_m_s[m][i] * 1_000.0 / e_max - 1.0).abs() <= 1e-12);
        }
    }
    assert!(moisture.converged && moisture.unsettled_steps == 0 && moisture.failed_solves == 0);
    let mut v = moisture.vapour_kg_m2[11].clone();
    let step = model.substep(&month, &mut v);
    assert!(step.limited.iter().all(|&l| l) && step.active.iter().all(|&a| a));
    // The balance step of a year limited and raining in every sub-step
    // (review round 1): the ocean's exchange is out of the year's operator,
    // whose diagonal is then 48 Δt a/τ_c + μ a (no transport, no lift), so
    // for a change c everywhere u = c/(48 Δt/τ_c + μ) and the half year
    // carries it to δ = u (1 + Δt/τ_c + μ/48)^(−24), by hand.
    let months = months_of(&month);
    let year = model.year_operator(&months);
    let mut sets = YearSets::new(n, false);
    for _ in 0..MONTHS * SUBSTEPS_PER_MONTH {
        sets.record(&model, &month, vec![true; n], vec![true; n]);
    }
    let c = 1e-3;
    let delta = model
        .balance_step(&year, &sets, &vec![c; n])
        .expect("a step");
    let (dt, mu) = (model.substep_s(), BALANCE_MASS);
    let u = c / (48.0 * dt / tau + mu);
    let mut expected = u;
    for _ in 0..24 {
        expected /= 1.0 + dt / tau + mu / 48.0;
    }
    for d in &delta {
        assert!(
            (d / expected - 1.0).abs() <= 1e-9,
            "{d:e} against {expected:e}"
        );
    }
    // Far above: the unlimited periodic state, bit for bit.
    let free = model.periodic_state(&months_of(&model.month(&zero, &zero, &surface)));
    let high = model.month_limited(&zero, &zero, &surface, &vec![1_000.0; n]);
    let high = model.periodic_state(&months_of(&high));
    for (a, b) in [
        (&free.vapour_kg_m2, &high.vapour_kg_m2),
        (&free.precipitation_m_s, &high.precipitation_m_s),
        (&free.evaporation_m_s, &high.evaporation_m_s),
    ] {
        for (x, y) in a.iter().flatten().zip(b.iter().flatten()) {
            assert_same(*y, *x);
        }
    }
    assert_eq!(free.years, high.years);
}

/// One backward-Euler sub-step as ticket M4-06 solved it: the active set
/// method from the set `active` with every linear solve by
/// [`crate::sparse::bicgstab`] (the Jacobi preconditioner) on the matrix in
/// the cells' order, built here from the month's flows; the new vapour,
/// the set of the last solve and the solves.
fn substep_by_jacobi(
    model: &MoistureModel,
    month: &MoistureMonth,
    vapour: &[f64],
    active: &[bool],
) -> (Vec<f64>, Vec<bool>, u32) {
    let n = model.len();
    let p = &model.params;
    let (dt, tau) = (model.substep_s, p.condensation_time_s);
    let mut outflows = Vec::with_capacity(n);
    let mut rows: Vec<Vec<(u32, f64)>> = Vec::with_capacity(n);
    for i in 0..n {
        let mut out = 0.0;
        let mut row = Vec::new();
        for k in model.range(i) {
            let c = month.flow[k];
            out += c.max(0.0);
            row.push((model.neighbors[k], c.min(0.0)));
        }
        row.sort_by_key(|e| e.0);
        outflows.push(out);
        rows.push(row);
    }
    let advection = crate::sparse::SparseMatrix::from_rows(outflows, &rows);
    let threshold: Vec<f64> = month
        .saturated_kg_m2
        .iter()
        .map(|w| p.precipitation_threshold * w)
        .collect();
    let mut set = active.to_vec();
    let mut x = vapour.to_vec();
    for solves in 1..=MAX_ACTIVE_SET_ITERATIONS {
        let mut diagonal = advection.diagonal().to_vec();
        let mut rhs = Vec::with_capacity(n);
        for i in 0..n {
            let a = model.areas_sr[i];
            let keep = if model.ocean[i] {
                1.0
            } else {
                1.0 - p.recycling_fraction
            };
            let mut d = a / dt + a * keep * month.lift_per_s[i];
            let mut b = a * vapour[i] / dt;
            if model.ocean[i] {
                d += a * month.exchange_m_s[i] / month.scale_height_m[i];
                b += a * month.exchange_m_s[i] * month.saturation_density_kg_m3[i];
            }
            if set[i] {
                d += a * keep / tau;
                b += a * keep * threshold[i] / tau;
            }
            diagonal[i] += d;
            rhs.push(b);
        }
        let solve = crate::sparse::bicgstab(
            &advection.with_diagonal(diagonal),
            &rhs,
            SOLVER_TOLERANCE,
            SOLVER_MAX_ITERATIONS,
            &mut x,
        );
        assert!(solve.converged());
        let next: Vec<bool> = (0..n).map(|i| x[i] > threshold[i]).collect();
        if next == set {
            return (x, set, solves);
        }
        set = next;
    }
    panic!("the Jacobi active set method did not settle");
}

#[test]
fn a_substep_matches_the_jacobi_solver() {
    // Ticket M4-14: Earth's world on 10,000 cells, the sub-steps of a
    // month from the threshold (the start of the periodic state of ticket
    // M4-06; from no vapour since ticket M4-22), then each sub-step of
    // the next month solved both ways from the same vapour: by the sweeps
    // and the downwind Gauss–Seidel solves of `substep`, and by the active
    // set method of ticket M4-06 with the Jacobi solver (started, as its
    // periodic state was, from the previous sub-step's set). Both solve the
    // same system to SOLVER_TOLERANCE: the same set of raining cells, every
    // vapour within 10⁻⁹ of the largest; the sweeps leave fewer solves.
    // The months of ticket M4-06, without the energy limit of ticket M4-13,
    // which that solver does not have.
    let earth = earth_moisture_10k();
    let model = &earth.model;
    let months: [MoistureMonth; 2] = core::array::from_fn(|k| {
        model.month(
            &earth.circulation.wind_east_m_s[k],
            &earth.circulation.wind_north_m_s[k],
            &earth.surface_k[k],
        )
    });
    let mut w = model.threshold_kg_m2(&months[0]);
    let mut step = model.substep(&months[0], &mut w);
    for _ in 1..4 {
        step = model.substep(&months[0], &mut w);
    }
    let (mut worst, mut largest) = (0.0_f64, 0.0_f64);
    let (mut solves, mut jacobi_solves) = (0, 0);
    for _ in 0..4 {
        let (expected, set, s) = substep_by_jacobi(model, &months[1], &w, &step.active);
        step = model.substep(&months[1], &mut w);
        assert!(step.settled && step.solves_converged);
        assert_eq!(step.active, set);
        for (a, e) in w.iter().zip(&expected) {
            worst = worst.max((a - e).abs());
            largest = largest.max(e.abs());
        }
        solves += step.active_set_iterations;
        jacobi_solves += s;
    }
    println!(
        "largest difference {:e} of the largest vapour {largest:.2} kg/m²; {solves} solves \
         against {jacobi_solves}",
        worst / largest
    );
    assert!(worst <= 1e-9 * largest, "{worst:e} of {largest:e}");
    assert!(solves < jacobi_solves);
}

// ---------------------------------------------------------------------------
// The water budget on Earth's world.

/// Earth's moisture on a run of `test_worlds`: the run, the model, its
/// months (limited by the energy of the evaporation since ticket M4-13),
/// that energy, the surface temperatures, the winds and the periodic state.
struct EarthMoisture {
    run: &'static Run,
    model: MoistureModel,
    months: [MoistureMonth; MONTHS],
    energy: [Vec<f64>; MONTHS],
    surface_k: [Vec<f64>; MONTHS],
    circulation: Circulation,
    moisture: Moisture,
}

fn earth_moisture(run: &'static Run, sea: &EarthSea) -> EarthMoisture {
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let circulation = monthly_circulation(&params, grid, &run.temperature);
    let model = MoistureModel::new(
        &MoistureParams::for_planet(&params),
        grid,
        heights,
        run.world.sea_level_m,
        params.orbital_period_s,
    );
    let energy = evaporation_energy_w_m2(
        &params,
        grid,
        heights,
        run.world.sea_level_m,
        &sea.temperature,
    );
    // The column's surface, `T − Γ z`, which the moisture takes since ticket
    // M4-62 (the reported surface less the ice sheets' inversion).
    let surface_k: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
        sea.model
            .balance()
            .surface_temperature_k(&sea.temperature.sea_level_k[k])
    });
    let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
        model.month_limited(
            &circulation.wind_east_m_s[k],
            &circulation.wind_north_m_s[k],
            &surface_k[k],
            &energy[k],
        )
    });
    let moisture = model.periodic_state(&months);
    EarthMoisture {
        run,
        model,
        months,
        energy,
        surface_k,
        circulation,
        moisture,
    }
}

#[test]
fn the_energy_takes_the_albedo_it_is_given() {
    // Ticket M4-60: `evaporation_energy_with` limits the evaporation with
    // the albedo of the energy balance's parameters it is given (the coupled
    // state's in the Climate stage, which the Earth calibration overrides).
    // With `SeaSurfaceParams::energy_balance` (the coupled state's since
    // ticket M4-61; `EnergyBalanceParams::for_planet`, then the same,
    // before) it is `evaporation_energy_w_m2` bit for bit; with a brighter
    // ice (0.7 for 0.55; for 0.6 before ticket M4-61; and the ice sheets'
    // 0.8 for 0.72 since ticket M4-62) only the cells under snow or ice in
    // a sunlit month change (on the ocean, whose value is the mean of its
    // months, in any such month), each absorbing less; with a brighter ice
    // sheet alone (0.8) only the land cells with an ice sheet (their
    // warmest month under snow) under snow in a sunlit month.
    let earth = earth_moisture_10k();
    let params = PlanetParams::earth();
    let grid = &earth.run.world.grid;
    let heights = &earth
        .run
        .world
        .field(SURFACE_HEIGHT)
        .expect("heights")
        .values;
    let temperature = &earth_sea_10k().temperature;
    let p = SeaSurfaceParams::energy_balance(&params);
    let energy = |balance: &EnergyBalanceParams| {
        evaporation_energy_with(
            &params,
            balance,
            grid,
            heights,
            earth.run.world.sea_level_m,
            temperature,
        )
    };
    let same = energy(&p);
    for (month, expected) in same.iter().zip(&earth.energy) {
        for (a, b) in month.iter().zip(expected) {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }
    let bright = energy(&EnergyBalanceParams {
        ice_albedo: 0.7,
        ice_sheet_albedo: 0.8,
        ..p
    });
    let insolation = crate::stages::climate::insolation::monthly_insolation(&params, grid);
    let ocean = earth.model.ocean();
    let iced = |k: usize, i: usize| {
        insolation[k][i] > 0.0 && p.ice_fraction(ocean[i], earth.surface_k[k][i]) > 0.0
    };
    let mut changed = 0;
    for (k, (month, before)) in bright.iter().zip(&earth.energy).enumerate() {
        for (i, (&g, &g0)) in month.iter().zip(before).enumerate() {
            let under_ice = if ocean[i] {
                (0..MONTHS).any(|m| iced(m, i))
            } else {
                iced(k, i)
            };
            if under_ice {
                assert!(g < g0, "cell {i}, month {k}");
                changed += 1;
            } else {
                assert_eq!(g.to_bits(), g0.to_bits());
            }
        }
    }
    println!("{changed} of {} cell-months under ice", grid.len() * MONTHS);
    assert!(changed > grid.len() && changed < grid.len() * MONTHS / 2);
    let sheets = energy(&EnergyBalanceParams {
        ice_sheet_albedo: 0.8,
        ..p
    });
    let sheet = |i: usize| {
        let warmest = (0..MONTHS)
            .map(|k| earth.surface_k[k][i])
            .fold(f64::NEG_INFINITY, f64::max);
        p.ice_sheet_share(ocean[i], warmest) > 0.0
    };
    let mut changed = 0;
    for (k, (month, before)) in sheets.iter().zip(&earth.energy).enumerate() {
        for (i, (&g, &g0)) in month.iter().zip(before).enumerate() {
            if sheet(i) && iced(k, i) {
                assert!(g < g0, "ice sheet {i}, month {k}");
                changed += 1;
            } else {
                assert_eq!(g.to_bits(), g0.to_bits(), "cell {i}, month {k}");
            }
        }
    }
    println!("{changed} sunlit cell-months on an ice sheet");
    assert!(changed > 0);
}

/// The moisture of the 10,000-cell run, once.
fn earth_moisture_10k() -> &'static EarthMoisture {
    static MOISTURE: OnceLock<EarthMoisture> = OnceLock::new();
    MOISTURE.get_or_init(|| earth_moisture(earth_10k(), earth_sea_10k()))
}

/// The moisture of the run of the criteria: 40,000 cells in release
/// builds, the 10,000 cells of [`earth_moisture_10k`] in debug builds.
fn earth_moisture_reference() -> &'static EarthMoisture {
    static MOISTURE: OnceLock<EarthMoisture> = OnceLock::new();
    if cfg!(debug_assertions) {
        earth_moisture_10k()
    } else {
        MOISTURE.get_or_init(|| earth_moisture(earth_reference(), earth_sea_reference()))
    }
}

#[test]
fn the_budget_closes_in_every_substep() {
    // Criterion 1: Earth on 10,000 cells, a year of sub-steps from the
    // threshold (the start of the periodic state of ticket M4-06; from no
    // vapour since ticket M4-22): the fluxes of the transport cancel, so
    // the global storage equals evaporation less precipitation in every
    // sub-step within 10⁻⁹ of the precipitation; no cell rains a negative
    // amount, and every active set settles.
    let earth = earth_moisture_10k();
    let model = &earth.model;
    let mut w = model.threshold_kg_m2(&earth.months[0]);
    let mut worst: f64 = 0.0;
    let mut iterations = 0;
    for month in &earth.months {
        for _ in 0..4 {
            let step = model.substep(month, &mut w);
            assert!(step.settled && step.solves_converged);
            let imbalance = step.storage_mean_kg_m2_s
                - (step.evaporation_mean_kg_m2_s - step.precipitation_mean_kg_m2_s);
            worst = worst.max(imbalance.abs() / step.precipitation_mean_kg_m2_s);
            iterations = iterations.max(step.active_set_iterations);
            assert!(step.precipitation_kg_m2_s.iter().all(|&p| p >= 0.0));
        }
    }
    println!("largest imbalance {worst:e} of the precipitation, active set up to {iterations}");
    assert!(worst <= 1e-9);
}

#[test]
fn the_year_budget_closes() {
    // Criterion 1: over the periodic year, evaporation − precipitation −
    // storage change is within 10⁻⁹ of the year's precipitation (40,000
    // cells in release builds).
    let m = &earth_moisture_reference().moisture;
    let b = m.budget;
    let residual = b.evaporation_kg - b.precipitation_kg - b.storage_kg;
    println!(
        "evaporation {:e} kg, precipitation {:e} kg, storage {:e} kg, residual {:e} of it",
        b.evaporation_kg,
        b.precipitation_kg,
        b.storage_kg,
        residual / b.precipitation_kg
    );
    assert!(residual.abs() <= 1e-9 * b.precipitation_kg);
    assert!(m.unsettled_steps == 0 && m.failed_solves == 0);
}

/// A planet on `cells` cells (seed 1) through the Crust stage, with the
/// periodic state of its energy balance alone, its winds and its limited
/// moisture ([`monthly_moisture`]); the grid, the heights, the sea level,
/// the temperatures and the moisture.
struct HotPlanet {
    world: kuniumi_world::World,
    heights: Vec<f64>,
    temperature: crate::stages::climate::energy_balance::Temperature,
    circulation: Circulation,
    moisture: Moisture,
}

fn hot_planet(params: &PlanetParams, cells: u32) -> HotPlanet {
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(params, &settings, 1).expect("a partial world");
    let grid = &world.grid;
    let heights = world.field(SURFACE_HEIGHT).expect("heights").values.clone();
    let temperature = monthly_temperature(params, grid, &heights, world.sea_level_m);
    let circulation = monthly_circulation(params, grid, &temperature);
    let moisture = monthly_moisture(
        params,
        grid,
        &heights,
        world.sea_level_m,
        &circulation,
        &temperature,
    );
    HotPlanet {
        world,
        heights,
        temperature,
        circulation,
        moisture,
    }
}

/// The 2,500 W/m² planet of `extreme_planets_stay_finite` (Earth's
/// parameters otherwise).
fn hot_params() -> PlanetParams {
    PlanetParams {
        stellar_flux_w_m2: 2_500.0,
        ..PlanetParams::earth()
    }
}

/// Corner `corner` of the box of the bounds tests (`lib.rs`,
/// `bound_planets`): each bounded field at its lower or upper bound, the
/// upper where bit `k` of `corner` is set (radius, gravity, rotation,
/// orbit, stellar flux, ocean volume, surface pressure), the gravity moved
/// just inside the bulk density range.
fn bounds_corner(corner: u32) -> PlanetParams {
    let bounds = [
        (PlanetParams::MIN_RADIUS_M, PlanetParams::MAX_RADIUS_M),
        (
            PlanetParams::MIN_SURFACE_GRAVITY_M_S2,
            PlanetParams::MAX_SURFACE_GRAVITY_M_S2,
        ),
        (
            PlanetParams::MIN_ROTATION_PERIOD_S,
            PlanetParams::MAX_ROTATION_PERIOD_S,
        ),
        (
            PlanetParams::MIN_ORBITAL_PERIOD_S,
            PlanetParams::MAX_ORBITAL_PERIOD_S,
        ),
        (
            PlanetParams::MIN_STELLAR_FLUX_W_M2,
            PlanetParams::MAX_STELLAR_FLUX_W_M2,
        ),
        (0.0, PlanetParams::MAX_OCEAN_VOLUME_M3),
        (
            PlanetParams::MIN_SURFACE_PRESSURE_PA,
            PlanetParams::MAX_SURFACE_PRESSURE_PA,
        ),
    ];
    let [r, g, rotation, orbit, flux, ocean, pressure] = core::array::from_fn(|k| {
        let (lo, hi) = bounds[k];
        if corner >> k & 1 == 0 { lo } else { hi }
    });
    let mut p = PlanetParams {
        radius_m: r,
        surface_gravity_m_s2: g,
        rotation_period_s: rotation,
        orbital_period_s: orbit,
        stellar_flux_w_m2: flux,
        ocean_volume_m3: ocean,
        surface_pressure_pa: pressure,
        ..PlanetParams::earth()
    };
    let density = p.bulk_density_kg_m3();
    if density < PlanetParams::MIN_BULK_DENSITY_KG_M3 {
        p.surface_gravity_m_s2 *= PlanetParams::MIN_BULK_DENSITY_KG_M3 / density * (1.0 + 1e-12);
    } else if density > PlanetParams::MAX_BULK_DENSITY_KG_M3 {
        p.surface_gravity_m_s2 *= PlanetParams::MAX_BULK_DENSITY_KG_M3 / density * (1.0 - 1e-12);
    }
    assert_eq!(p.validate(), Ok(()), "{p:?}");
    p
}

/// A year of sub-steps of the limited months `months` from the vapour
/// `start` under the energy `energy` (W/m²) at the surface temperatures
/// `surface_k` (K): every cell's latent heat flux `L(T_s) E` at most its
/// energy (within 10⁻¹²), the limited cells' evaporation `E_max` bit for
/// bit, the water budget of every sub-step closed within 10⁻⁹ of its
/// precipitation, every active set settled; and each cell's set agrees
/// with its unlimited evaporation, recomputed here from the month's fields
/// and the sub-step's vapour and precipitation (the bulk formula
/// `C_E U (ρ_vs − W'/H_w)` on the ocean, `β P` on land): at least `E_max`
/// where the cell is limited, at most `E_max` where it is not (within
/// 10⁻⁹ of `E_max`; review round 1, R1-1). The limited ocean cells' and
/// the limited land cells' sub-steps are counted, the latter also where
/// they have lift.
fn check_energy_of_a_year(
    model: &MoistureModel,
    months: &[MoistureMonth; MONTHS],
    energy: &[Vec<f64>; MONTHS],
    surface_k: &[Vec<f64>; MONTHS],
    start: &[f64],
) -> (usize, usize, usize) {
    let n = model.len();
    let beta = model.params().recycling_fraction;
    let mut w = start.to_vec();
    let (mut ocean, mut land, mut lifted) = (0, 0, 0);
    let mut worst: f64 = 0.0;
    for (k, month) in months.iter().enumerate() {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let step = model.substep(month, &mut w);
            assert!(step.settled && step.solves_converged);
            for i in 0..n {
                let flux = latent_heat_j_kg(surface_k[k][i]) * step.evaporation_kg_m2_s[i];
                assert!(
                    flux <= energy[k][i] * (1.0 + 1e-12),
                    "month {k}, cell {i}: {flux} W/m² against {}",
                    energy[k][i]
                );
                let e_max = month.evaporation_limit_kg_m2_s()[i];
                let free = if model.ocean()[i] {
                    month.exchange_m_s[i]
                        * (month.saturation_density_kg_m3()[i] - w[i] / month.scale_height_m()[i])
                } else {
                    beta * step.precipitation_kg_m2_s[i]
                };
                if step.limited[i] {
                    assert_same(step.evaporation_kg_m2_s[i], e_max);
                    assert!(
                        free >= e_max * (1.0 - 1e-9),
                        "month {k}, cell {i}: limited at {e_max:e} with {free:e} unlimited"
                    );
                    if model.ocean()[i] {
                        ocean += 1;
                    } else {
                        land += 1;
                        lifted += usize::from(month.lift_per_s[i] > 0.0);
                    }
                } else {
                    assert!(
                        free <= e_max * (1.0 + 1e-9),
                        "month {k}, cell {i}: free with {free:e} above {e_max:e}"
                    );
                }
            }
            let imbalance = step.storage_mean_kg_m2_s
                - (step.evaporation_mean_kg_m2_s - step.precipitation_mean_kg_m2_s);
            worst = worst.max(imbalance.abs() / step.precipitation_mean_kg_m2_s);
        }
    }
    println!("largest imbalance {worst:e} of the precipitation");
    assert!(worst <= 1e-9);
    (ocean, land, lifted)
}

#[test]
fn evaporation_stays_within_its_energy() {
    // Criterion 1 of ticket M4-13: in every sub-step of a year every cell
    // evaporates at most what its energy pays for, L(T_s) E ≤ G, and the
    // water budget closes as in `the_budget_closes_in_every_substep`: on
    // Earth's world (10,000 cells, from its periodic December), where the
    // limit binds on some cells of the ocean and of the land, and on the
    // 2,500 W/m² planet (2,000 cells), where it binds on most; and each
    // cell limited exactly where its unlimited evaporation exceeds E_max
    // (`check_energy_of_a_year`; review round 1, R1-1).
    let earth = earth_moisture_10k();
    let (ocean, land, lifted) = check_energy_of_a_year(
        &earth.model,
        &earth.months,
        &earth.energy,
        &earth.surface_k,
        &earth.moisture.vapour_kg_m2[11],
    );
    println!(
        "Earth: {ocean} ocean and {land} land cells' sub-steps limited ({lifted} of them with lift)"
    );
    assert!(ocean > 0 && land > 0 && lifted > 0);
    let params = hot_params();
    let hot = hot_planet(&params, 2_000);
    let grid = &hot.world.grid;
    let model = MoistureModel::new(
        &MoistureParams::for_planet(&params),
        grid,
        &hot.heights,
        hot.world.sea_level_m,
        params.orbital_period_s,
    );
    let energy = evaporation_energy_w_m2(
        &params,
        grid,
        &hot.heights,
        hot.world.sea_level_m,
        &hot.temperature,
    );
    let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
        model.month_limited(
            &hot.circulation.wind_east_m_s[k],
            &hot.circulation.wind_north_m_s[k],
            &hot.temperature.surface_k[k],
            &energy[k],
        )
    });
    let (ocean, land, _) = check_energy_of_a_year(
        &model,
        &months,
        &energy,
        &hot.temperature.surface_k,
        &hot.moisture.vapour_kg_m2[11],
    );
    let cells = model.ocean().iter().filter(|&&o| o).count();
    println!(
        "2,500 W/m²: {ocean} of the {} ocean and {land} of the {} land cells' sub-steps limited",
        cells * 48,
        (model.len() - cells) * 48
    );
    assert!(ocean > cells * 24 && land > 0);
}

#[test]
fn hot_planets_rain_within_their_sunlight() {
    // Criterion 2 of ticket M4-13: the planet's annual latent heat flux,
    // the area-weighted mean of L(T_s) E over its cells and months, at most
    // its annual absorbed sunlight, the mean of Q (1 − α) with the energy
    // balance's albedo at each month's temperature (within 10⁻¹²), for the
    // planets that evaporated more than they absorb without the limit
    // (ticket M4-13's prototype, the energy balance's temperatures: the
    // 2,500 W/m² planet 3,189 against 447 W/m²; corners 48, 80 and 112 of
    // the bounds tests, with the stage's climate, 1.96, 2.67 and 59.5
    // times) and for the hottest corner and the 8 h, 0.1 bar planet, below
    // it already (1,351 against 3,185 W/m², 199 against 218 W/m²); each
    // with the temperatures of its energy balance alone and their winds,
    // its moisture periodic and settled.
    let earth = PlanetParams::earth();
    let planets = [
        ("2,500 W/m²", hot_params(), 2_000),
        (
            "the hottest corner",
            PlanetParams {
                stellar_flux_w_m2: 2_500.0,
                orbital_eccentricity: 0.99,
                obliquity_rad: PI / 2.0,
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                ..earth.clone()
            },
            2_000,
        ),
        (
            "8 h, 0.1 bar",
            PlanetParams {
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                ..earth.clone()
            },
            2_000,
        ),
        ("corner 48", bounds_corner(48), 1_000),
        ("corner 80", bounds_corner(80), 1_000),
        ("corner 112", bounds_corner(112), 1_000),
    ];
    for (name, params, cells) in planets {
        let hot = hot_planet(&params, cells);
        let grid = &hot.world.grid;
        let n = grid.len();
        let ep = SeaSurfaceParams::energy_balance(&params);
        let insolation = crate::stages::climate::insolation::monthly_insolation(&params, grid);
        let zenith = crate::stages::climate::insolation::monthly_zenith_cosine(&params, grid);
        let m = &hot.moisture;
        let (mut absorbed, mut latent, mut area) = (0.0, 0.0, 0.0);
        for i in 0..n {
            let a = grid.area_sr(i as u32);
            let ocean = hot.heights[i] <= hot.world.sea_level_m;
            for k in 0..MONTHS {
                let t = hot.temperature.surface_k[k][i];
                absorbed += a * insolation[k][i] * (1.0 - ep.albedo(ocean, zenith[k][i], t));
                latent += a * latent_heat_j_kg(t) * m.evaporation_m_s[k][i] * 1_000.0;
            }
            area += a;
        }
        let (absorbed, latent) = (
            absorbed / (area * MONTHS as f64),
            latent / (area * MONTHS as f64),
        );
        let p = mean_where(grid, &annual(&m.precipitation_m_s), |_| true);
        println!(
            "{name}: L E {latent:.1} W/m² against {absorbed:.1} absorbed ({:.3}), precipitation \
             {:.2} mm/day, {} years",
            latent / absorbed,
            p * MM_DAY,
            m.years
        );
        assert!(latent <= absorbed * (1.0 + 1e-12), "{name}");
        assert!(
            m.converged && m.unsettled_steps == 0 && m.failed_solves == 0,
            "{name}"
        );
    }
}

// ---------------------------------------------------------------------------
// Earth-like patterns (criterion 2).

/// Annual means of Earth's run: precipitation and evaporation (m/s),
/// vapour (kg/m²), the upslope wind (m/s).
struct Annual {
    precipitation: Vec<f64>,
    vapour: Vec<f64>,
    upslope: Vec<f64>,
}

fn annual_of(earth: &EarthMoisture) -> Annual {
    let upslope: [Vec<f64>; MONTHS] =
        core::array::from_fn(|k| earth.months[k].upslope_m_s().to_vec());
    Annual {
        precipitation: annual(&earth.moisture.precipitation_m_s),
        vapour: annual(&earth.moisture.vapour_kg_m2),
        upslope: annual(&upslope),
    }
}

#[test]
fn earth_is_wet_at_the_equator_and_dry_in_the_subtropics() {
    // Criterion 2: 10° S–10° N receives more than 3 times the global mean
    // (prototype: 3.9 on 40,000 cells, 3.8 on 10,000); 20–30° N and
    // 20–30° S less than a quarter of it (0.03 and 0.03; 0.04 and 0.04);
    // the land of 15–35° N and of 15–35° S less than half the land's mean
    // (0.35 and 0.27; 0.13 and 0.28). The zonal means are printed. With the
    // energy limit of ticket M4-13: 4.07, 0.033 and 0.020, 0.360 and 0.213
    // on 40,000 cells; 3.89, 0.054 and 0.037, 0.107 and 0.226 on 10,000.
    // Since the parameters tuned on Earth's relief (ticket M4-61) the rain
    // band is broader: 2.47, 0.585 and 0.503, 1.112 and 0.718 on 40,000
    // cells; 2.35, 0.564 and 0.548, 0.548 and 0.770 on 10,000. On Earth's
    // relief GPCP gives 1.68 times
    // the global mean at 10° S–10° N and 0.68 and 0.75 at 20–30° N and S
    // (the zonal means of `kuniumi calibrate`'s report, ticket M4-61), which
    // M4-06's bounds described no better than these: the bounds are GPCP's
    // ratios with a margin, more than 1.5 times and less than 0.9 times; the
    // land of 15–35°, wetter than the land's mean in the north, less than
    // 1.3 and 0.9 times the land's mean, what it measures with a margin (the
    // owner's decision in ticket M4-61; follow-up M4-66).
    let earth = earth_moisture_reference();
    let grid = &earth.run.world.grid;
    let a = annual_of(earth);
    let p = &a.precipitation;
    let ocean = earth.model.ocean();
    let lat: Vec<f64> = (0..grid.len()).map(|i| lat_lon_deg(grid, i).0).collect();
    let global = mean_where(grid, p, |_| true);
    let land = mean_where(grid, p, |i| !ocean[i]);
    for band in (-90..90).step_by(10) {
        let (lo, hi) = (f64::from(band), f64::from(band + 10));
        let all = mean_where(grid, p, |i| lat[i] >= lo && lat[i] < hi);
        println!(
            "{lo:>4}..{hi:>3}°: {:.2} mm/day, vapour {:.1} kg/m²",
            all * MM_DAY,
            mean_where(grid, &a.vapour, |i| lat[i] >= lo && lat[i] < hi)
        );
    }
    let equator = mean_where(grid, p, |i| lat[i].abs() < 10.0);
    let north = mean_where(grid, p, |i| (20.0..30.0).contains(&lat[i]));
    let south = mean_where(grid, p, |i| (-30.0..-20.0).contains(&lat[i]));
    let land_north = mean_where(grid, p, |i| !ocean[i] && (15.0..35.0).contains(&lat[i]));
    let land_south = mean_where(grid, p, |i| !ocean[i] && (-35.0..-15.0).contains(&lat[i]));
    println!(
        "global {:.2} mm/day, land {:.2}; 10° S–10° N {:.2} times; 20–30° N {:.3}, S {:.3}; \
         land 15–35° N {:.3}, S {:.3} of the land's",
        global * MM_DAY,
        land * MM_DAY,
        equator / global,
        north / global,
        south / global,
        land_north / land,
        land_south / land
    );
    assert!(equator > 1.5 * global);
    assert!(north < 0.9 * global && south < 0.9 * global);
    assert!(land_north < 1.3 * land && land_south < 0.9 * land);
}

/// Whether land cell `i` has an ocean neighbour within 60° of due west
/// (`west`) and within 60° of due east (`east`), in its local frame.
fn coast_sides(grid: &SphereGrid, ocean: &[bool], i: usize) -> (bool, bool) {
    let p = grid.position(i as u32);
    let e = coords::east(p);
    let (mut west, mut east) = (false, false);
    for &j in grid.neighbors(i as u32) {
        if !ocean[j as usize] {
            continue;
        }
        let d = grid.position(j) - p;
        let c = d.dot(e) / d.length();
        west |= c < -0.5;
        east |= c > 0.5;
    }
    (west, east)
}

/// The number of neighbour steps from each cell to the nearest ocean cell
/// (0 at sea), breadth first in index order.
fn steps_from_sea(grid: &SphereGrid, ocean: &[bool]) -> Vec<u32> {
    let mut steps = vec![u32::MAX; grid.len()];
    let mut queue = VecDeque::new();
    for (i, &o) in ocean.iter().enumerate() {
        if o {
            steps[i] = 0;
            queue.push_back(i);
        }
    }
    while let Some(i) = queue.pop_front() {
        for &j in grid.neighbors(i as u32) {
            if steps[j as usize] == u32::MAX {
                steps[j as usize] = steps[i] + 1;
                queue.push_back(j as usize);
            }
        }
    }
    steps
}

#[test]
fn earth_west_coasts_are_wet_in_the_westerlies() {
    // Criterion 2: in 40–60° N and in 40–60° S the land cells with an ocean
    // neighbour within 60° of due west and none within 60° of due east (the
    // west coasts) receive more than twice the land more than 1,000 km from
    // the sea (counted in neighbour steps of the mean spacing) and more
    // than twice the east coasts (prototype, 40,000 cells: N 9.2 and 6.8
    // times, S 5.6 and 8.3; 10,000 cells: N 9.9 and 3.0, S 2.6 and 5.5).
    // With the energy limit of ticket M4-13: N 10.8 and 7.0, S 5.9 and 11.6
    // on 40,000 cells; N 10.0 and 3.0, S 2.7 and 6.9 on 10,000.
    let earth = earth_moisture_reference();
    let grid = &earth.run.world.grid;
    let p = annual(&earth.moisture.precipitation_m_s);
    let ocean = earth.model.ocean();
    let steps = steps_from_sea(grid, ocean);
    let far = (1.0e6
        / (PlanetParams::earth().radius_m
            * kuniumi_sphere::points::mean_spacing_rad(grid.len() as u32))) as u32;
    for (lo, hi) in [(40.0, 60.0), (-60.0, -40.0)] {
        let band = |i: usize| {
            let lat = lat_lon_deg(grid, i).0;
            !ocean[i] && lat >= lo && lat < hi
        };
        let west = mean_where(grid, &p, |i| {
            band(i) && {
                let (w, e) = coast_sides(grid, ocean, i);
                w && !e
            }
        });
        let east = mean_where(grid, &p, |i| {
            band(i) && {
                let (w, e) = coast_sides(grid, ocean, i);
                e && !w
            }
        });
        let interior = mean_where(grid, &p, |i| band(i) && steps[i] >= far);
        println!(
            "{lo}..{hi}°: west coasts {:.2} mm/day, east coasts {:.2}, interior {:.2} \
             ({far} steps): {:.1} and {:.1} times",
            west * MM_DAY,
            east * MM_DAY,
            interior * MM_DAY,
            west / interior,
            west / east
        );
        assert!(west > 2.0 * interior && west > 2.0 * east);
    }
}

#[test]
fn earth_mountains_cast_rain_shadows() {
    // Criterion 2: on land above 300 m, the cells whose annual upslope wind
    // exceeds 0.01 m/s receive more than 3 times those below −0.01 m/s
    // (prototype: 7.1 on 40,000 cells, 11.7 on 10,000; with the energy
    // limit of ticket M4-13 8.8 and 12.9).
    let earth = earth_moisture_reference();
    let grid = &earth.run.world.grid;
    let a = annual_of(earth);
    let sea_level = earth.run.world.sea_level_m;
    let h = &earth
        .run
        .world
        .field(SURFACE_HEIGHT)
        .expect("heights")
        .values;
    let high = |i: usize| h[i] - sea_level > 300.0;
    let windward = mean_where(grid, &a.precipitation, |i| high(i) && a.upslope[i] > 0.01);
    let lee = mean_where(grid, &a.precipitation, |i| high(i) && a.upslope[i] < -0.01);
    println!(
        "windward {:.2} mm/day, lee {:.2} mm/day: {:.1} times",
        windward * MM_DAY,
        lee * MM_DAY,
        windward / lee
    );
    assert!(windward > 3.0 * lee);
}

/// The idealised ridge world of `a_ridge_casts_a_rain_shadow` on 10,000
/// cells: ocean at −1,000 m, a continent of 30–60° N and 20° W–20° E at
/// 200 m, with a meridional ridge of `ridge` metres along 0° (falling to
/// the plain 6° to either side). Besides the heights, the cells of the
/// continent's windward (western) half, of its crest band within 2° of 0°,
/// and of the plain beyond the ridge's eastern foot (east of 6° E).
fn ridge_world(ridge: f64) -> (Vec<f64>, Vec<bool>, Vec<bool>, Vec<bool>) {
    let grid = grid_10k();
    let n = grid.len();
    let (mut heights, mut windward, mut crest, mut lee) =
        (Vec::new(), Vec::new(), Vec::new(), Vec::new());
    for i in 0..n {
        let (lat, lon) = lat_lon_deg(grid, i);
        let land = (30.0..=60.0).contains(&lat) && lon.abs() <= 20.0;
        heights.push(if land {
            200.0 + ridge * (1.0 - lon.abs() / 6.0).max(0.0)
        } else {
            -1_000.0
        });
        windward.push(land && lon < 0.0);
        crest.push(land && lon.abs() < 2.0);
        lee.push(land && lon > 6.0);
    }
    (heights, windward, crest, lee)
}

#[test]
fn a_ridge_casts_a_rain_shadow() {
    // Criterion 2: an ocean planet at a uniform 288 K at sea level (less
    // the lapse rate on land) under a westerly of 10 m/s, with the
    // continent of `ridge_world`. With a ridge of 2 km the plain beyond
    // the ridge's foot (the lee) receives less than a tenth of the
    // windward half of the continent and less than half of what the same
    // plain receives without the ridge, and its air is drier (a lower mean
    // relative humidity W/W_s). The crest band, which rains most, is
    // printed too.
    let grid = grid_10k();
    let n = grid.len();
    let mut results = Vec::new();
    for ridge in [2_000.0, 0.0] {
        let (heights, windward, crest, lee) = ridge_world(ridge);
        let model = MoistureModel::new(&MoistureParams::earth(), grid, &heights, 0.0, YEAR_S);
        let month = model.month(&vec![10.0; n], &vec![0.0; n], &surface_of(&heights, 288.0));
        let m = model.periodic_state(&months_of(&month));
        let p = annual(&m.precipitation_m_s);
        let rh: Vec<f64> = (0..n)
            .map(|i| m.vapour_kg_m2[0][i] / month.saturated_kg_m2()[i])
            .collect();
        let wp = mean_where(grid, &p, |i| windward[i]);
        let cp = mean_where(grid, &p, |i| crest[i]);
        let lp = mean_where(grid, &p, |i| lee[i]);
        let lrh = mean_where(grid, &rh, |i| lee[i]);
        println!(
            "ridge {ridge} m: windward half {:.3} mm/day, crest {:.3}, lee plain {:.3} \
             (relative humidity {lrh:.3})",
            wp * MM_DAY,
            cp * MM_DAY,
            lp * MM_DAY
        );
        results.push((wp, lp, lrh));
    }
    let (wp, lp, lrh) = results[0];
    let (_, flat_lp, flat_lrh) = results[1];
    assert!(lp < 0.1 * wp);
    assert!(lp < 0.5 * flat_lp);
    assert!(lrh < flat_lrh);
}

// ---------------------------------------------------------------------------
// Calibration and convergence (criterion 4).

#[test]
fn earth_hydrological_cycle_is_calibrated() {
    // Criterion 4: with U_g = 2 m/s the 40,000-cell world's global mean
    // precipitation is 1.0 ± 0.1 m/yr (GPCP: about 2.7 mm/day, Adler et al.
    // 2018) and its precipitable water 25 ± 3 kg/m² (Earth: 1.27 × 10¹⁶ kg
    // over 5.1 × 10¹⁴ m², Trenberth & Smith 2005); prototype 1.05 m/yr and
    // 24.5 kg/m². On 10,000 cells in debug builds (another world, prototype
    // 0.93 m/yr and 23.7 kg/m²): 0.8–1.1 m/yr and 20–28 kg/m². These are
    // the winds of the energy balance alone (with the smoothing of ticket
    // M4-17: 1.062 m/yr, 24.6 kg/m²); the climate's own, of the coupled
    // state, meet the same targets
    // (`coupling::tests::earth_is_calibrated_with_its_coupled_climate`).
    // Since the equatorial easterly and the thermocline of ticket M4-52 the
    // sea surface alone has the warm equator of the thermocline's water of
    // its energy balance's state, and it rains more: 1.114 m/yr and
    // 23.75 kg/m² at the gust speed of 0.5 m/s (1.107 m/yr at 0 m/s, the
    // ticket's scratch probe), so the release bound is 1.15 m/yr, what it
    // measures with a margin (the owner's decision in ticket M4-52; 1.109
    // m/yr and 23.72 kg/m² since the lateral mixing of ticket M4-54), while
    // the coupled state, the calibration's target, keeps 1.0 ± 0.1 m/yr
    // (1.097 m/yr); on 10,000 cells 0.947 m/yr and 21.98 kg/m². With the
    // energy limit of ticket M4-13, which takes mostly the recycling of the
    // wet windward slopes and coasts: 1.003 m/yr and 23.61 kg/m², the land
    // evaporating 1.73 mm/day of its 3.59; on 10,000 cells 0.869 m/yr and
    // 21.86 kg/m². Since the parameters tuned on Earth's relief (ticket
    // M4-61): 0.925 m/yr and 26.49 kg/m², the land evaporating 1.45 mm/day
    // of its 2.87; on 10,000 cells 0.863 m/yr and 25.37 kg/m².
    let earth = earth_moisture_reference();
    let grid = &earth.run.world.grid;
    let a = annual_of(earth);
    let e = annual(&earth.moisture.evaporation_m_s);
    let p = mean_where(grid, &a.precipitation, |_| true) * YEAR_S;
    let w = mean_where(grid, &a.vapour, |_| true);
    let ocean = earth.model.ocean();
    println!(
        "global precipitation {p:.3} m/yr, evaporation {:.3} m/yr, vapour {w:.2} kg/m²; \
         land {:.2} mm/day (evaporation {:.2}), ocean {:.2} ({:.2})",
        mean_where(grid, &e, |_| true) * YEAR_S,
        mean_where(grid, &a.precipitation, |i| !ocean[i]) * MM_DAY,
        mean_where(grid, &e, |i| !ocean[i]) * MM_DAY,
        mean_where(grid, &a.precipitation, |i| ocean[i]) * MM_DAY,
        mean_where(grid, &e, |i| ocean[i]) * MM_DAY,
    );
    if cfg!(debug_assertions) {
        assert!((0.8..=1.1).contains(&p) && (20.0..=28.0).contains(&w));
    } else {
        assert!((0.9..=1.15).contains(&p) && (22.0..=28.0).contains(&w));
    }
}

#[test]
fn earth_converges_to_a_periodic_state() {
    // Criterion 4: periodic within 3 years (prototype: the second year
    // already within 10⁻⁸ mm/day of the third); within 4 since the
    // parameters tuned on Earth's relief (ticket M4-61: 3 years on 40,000
    // cells, 4 on 10,000).
    let m = &earth_moisture_reference().moisture;
    println!("{} years, last change {:e} kg/m²", m.years, m.change_kg_m2);
    assert!(m.converged && m.years <= 4);
    assert!(m.change_kg_m2 <= PERIODIC_TOLERANCE_KG_M2);
}

#[test]
fn extreme_planets_stay_finite() {
    // Criterion 4: planets at the corners of the v1 range on 2,000 cells,
    // each with the temperatures of its energy balance (ticket M4-02) and
    // its winds: 8 h at 0.1 bar, 240 h at 10 bar, 2,500 W/m² (hot beyond
    // the boiling point), 400 W/m² (frozen), the hottest corner (2,500 W/m²,
    // e = 0.99, obliquity 90°, 8 h, 0.1 bar: surface temperatures beyond
    // L/R_v, so that only the boiling point keeps the saturation finite), a
    // water world, a world without ocean: every precipitation, evaporation
    // and vapour finite, the precipitation and the vapour non-negative, the
    // year's budget closed, every active set settled and every solve
    // converged.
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
        (
            "2,500 W/m²",
            PlanetParams {
                stellar_flux_w_m2: 2_500.0,
                ..earth.clone()
            },
            None,
        ),
        (
            "400 W/m²",
            PlanetParams {
                stellar_flux_w_m2: 400.0,
                ..earth.clone()
            },
            None,
        ),
        (
            "the hottest corner",
            PlanetParams {
                stellar_flux_w_m2: 2_500.0,
                orbital_eccentricity: 0.99,
                obliquity_rad: PI / 2.0,
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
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
        let mut sea_level = world.sea_level_m;
        if let Some(ocean) = all {
            heights = vec![if ocean { -1_000.0 } else { 1_000.0 }; grid.len()];
            sea_level = 0.0;
        }
        let temperature = monthly_temperature(&params, grid, &heights, sea_level);
        let hottest = temperature
            .surface_k
            .iter()
            .flatten()
            .fold(0.0_f64, |a, &t| a.max(t));
        let circulation = monthly_circulation(&params, grid, &temperature);
        let m = monthly_moisture(
            &params,
            grid,
            &heights,
            sea_level,
            &circulation,
            &temperature,
        );
        let fields = m
            .precipitation_m_s
            .iter()
            .chain(&m.evaporation_m_s)
            .chain(&m.vapour_kg_m2);
        let mut finite = true;
        for field in fields {
            finite &= field.iter().all(|x| x.is_finite());
        }
        let p_min = m
            .precipitation_m_s
            .iter()
            .flatten()
            .fold(f64::MAX, |a, &x| a.min(x));
        let w_min = m
            .vapour_kg_m2
            .iter()
            .flatten()
            .fold(f64::MAX, |a, &x| a.min(x));
        let p_mean = mean_where(grid, &annual(&m.precipitation_m_s), |_| true);
        let b = m.budget;
        let residual = b.evaporation_kg - b.precipitation_kg - b.storage_kg;
        println!(
            "{name}: hottest {hottest:.0} K, {} years (converged {}), precipitation {:.3} \
             mm/day (smallest {p_min:e}), smallest vapour {w_min:e}, budget residual \
             {residual:e} kg of {:e}",
            m.years,
            m.converged,
            p_mean * MM_DAY,
            b.precipitation_kg
        );
        assert!(finite, "{name}");
        assert!(p_min >= 0.0 && w_min >= 0.0, "{name}");
        assert!(
            residual.abs() <= 1e-9 * b.precipitation_kg.max(b.evaporation_kg).max(1.0),
            "{name}"
        );
        assert!(m.unsettled_steps == 0 && m.failed_solves == 0, "{name}");
        assert!(m.converged || m.years == MAX_YEARS, "{name}");
        if name == "the hottest corner" {
            assert!(hottest > 5_419.0, "{name}: {hottest} K");
        }
    }
}

#[test]
fn the_saturation_stops_at_the_boiling_point() {
    // Above the boiling point at the surface pressure the column's
    // saturation is that of the boiling point, bit for bit: at 400 K and at
    // 12,000 K (beyond L/R_v = 5,419 K, where the scale height has no
    // value) on an ocean planet at 1 atm and at 0.1 bar.
    let grid = grid_10k();
    let n = grid.len();
    for pressure in [101_325.0, 1e4] {
        let params = MoistureParams {
            surface_pressure_pa: pressure,
            ..MoistureParams::earth()
        };
        let model = MoistureModel::new(&params, grid, &vec![-1_000.0; n], 0.0, YEAR_S);
        let tb = boiling_temperature_k(pressure);
        let rho = saturation_vapour_pressure_pa(tb) / (VAPOUR_GAS_CONSTANT_J_KG_K * tb);
        let expected = rho * vapour_scale_height_m(tb, params.lapse_rate_k_m);
        let zero = vec![0.0; n];
        for t in [400.0, 12_000.0] {
            let month = model.month(&zero, &zero, &vec![t; n]);
            for i in 0..n {
                assert_same(month.saturated_kg_m2()[i], expected);
                assert_same(month.saturation_density_kg_m3()[i], rho);
            }
        }
        println!("{pressure} Pa: boiling at {tb:.2} K, saturated column {expected:.1} kg/m²");
    }
}

// ---------------------------------------------------------------------------
// The start and the balance step of the periodic state (ticket M4-22).

/// The monthly means of the last year of
/// `a_slow_ocean_reaches_its_periodic_state_with_the_balance_step`, from
/// `tools/moisture_step_reference.py` (kg/m², the nearest doubles).
const SLOW_OCEAN_MONTHS_KG_M2: [f64; MONTHS] = [
    31.809_449_927_004_447,
    31.809_449_927_004_458,
    31.809_449_927_004_47,
    31.809_449_927_004_476,
    31.809_449_927_004_486,
    31.809_449_927_004_497,
    31.809_449_927_004_508,
    31.809_449_927_004_515,
    31.809_449_927_004_525,
    31.809_449_927_004_536,
    31.809_449_927_004_543,
    31.809_449_927_004_554,
];

#[test]
fn a_slow_ocean_reaches_its_periodic_state_with_the_balance_step() {
    // A still ocean planet at 288 K whose threshold is the saturated column
    // itself (r_c = 1), so that a cell below it never rains: each cell is
    // alone and linear, dW/dt = k (W_s − W) with k = C_E U_g / H_w, under a
    // year of 200,000 s (kP = 0.193). From no vapour the years alone need
    // 83 years to the tolerance and leave 1.18 kg/m² of change after 10;
    // with the balance step the periodic state takes 5 years, its last
    // change 1.7362703873399047 × 10⁻⁹ kg/m² and its monthly vapour within
    // 6.7 × 10⁻¹³ kg/m² of W_s = 31.809449927005107 kg/m²
    // (tools/moisture_step_reference.py: the recurrence of the sub-steps and
    // the step of a cell alone, at 50 digits, with the closed forms of the
    // saturation). The model's W_s, from `det::exp` and its products in
    // `f64`, lies about 7 × 10⁻¹³ kg/m² from the script's, so its vapour is
    // compared within 10⁻¹¹ kg/m² (3 × 10⁻¹³ of it), and its last change, a
    // difference of nearly equal monthly means, within 10⁻³ of itself. The
    // script's gust speed is 2 m/s, Earth's until ticket M4-37 (1.5 m/s
    // since), which the planet keeps.
    let grid = grid_10k();
    let n = grid.len();
    let params = MoistureParams {
        precipitation_threshold: 1.0,
        gust_speed_m_s: 2.0,
        ..MoistureParams::earth()
    };
    let model = MoistureModel::new(&params, grid, &vec![-1_000.0; n], 0.0, 200_000.0);
    let zero = vec![0.0; n];
    let month = model.month(&zero, &zero, &vec![288.0; n]);
    let m = model.periodic_state(&months_of(&month));
    println!(
        "{} years, last change {:e} kg/m², month 1 {:.17} kg/m²",
        m.years, m.change_kg_m2, m.vapour_kg_m2[0][0]
    );
    assert!(m.converged && m.unsettled_steps == 0 && m.failed_solves == 0);
    assert_eq!(m.years, 5);
    assert!((m.change_kg_m2 / 1.736_270_387_339_904_7e-9 - 1.0).abs() <= 1e-3);
    for (month, expected) in m.vapour_kg_m2.iter().zip(SLOW_OCEAN_MONTHS_KG_M2) {
        for &w in month {
            assert!((w - expected).abs() <= 1e-11, "{w} against {expected}");
        }
    }
}

#[test]
fn a_calm_planet_keeps_its_land_dry() {
    // Half land (north of the equator, 500 m), half ocean, no wind, 288 K
    // at the sea level: nothing moves and nothing lifts, so a land cell has
    // no outflow and no sink all year (its rows of the year's operator hold
    // only the mass of the balance step) and from no vapour it keeps none,
    // bit for bit; every ocean cell reaches the balance of
    // `a_still_ocean_relaxes_to_its_balance` (by hand, from the closed forms
    // of the saturation).
    let grid = grid_10k();
    let n = grid.len();
    let heights: Vec<f64> = (0..n as u32)
        .map(|i| {
            if grid.position(i).z > 0.0 {
                500.0
            } else {
                -1_000.0
            }
        })
        .collect();
    let model = MoistureModel::new(&designed(), grid, &heights, 0.0, YEAR_S);
    let zero = vec![0.0; n];
    let month = model.month(&zero, &zero, &surface_of(&heights, 288.0));
    let m = model.periodic_state(&months_of(&month));
    let e = 611.657 * ((2.501e6_f64 / 461.5) * (1.0 / 273.16 - 1.0 / 288.0)).exp();
    let rho = e / (461.5 * 288.0);
    let h = 461.5 * 288.0 * 288.0 / (6.5e-3 * (2.501e6 - 461.5 * 288.0));
    // C_E U_g with U_g = 0.5 m/s since ticket M4-52 (1.5 m/s since ticket
    // M4-37, 2 m/s before).
    let (ce, tau, rc) = (1.2e-3 * 0.5, 14_400.0, 0.85);
    let w = (ce * rho + rc * rho * h / tau) / (ce / h + 1.0 / tau);
    println!("{} years, the ocean's balance {w:.6} kg/m²", m.years);
    let (mut land, mut ocean) = (0, 0);
    for k in 0..MONTHS {
        for i in 0..n {
            if model.ocean()[i] {
                ocean += 1;
                assert!((m.vapour_kg_m2[k][i] / w - 1.0).abs() <= 1e-9);
            } else {
                land += 1;
                assert_eq!(m.vapour_kg_m2[k][i].to_bits(), 0, "cell {i}");
                assert_eq!(m.precipitation_m_s[k][i].to_bits(), 0, "cell {i}");
            }
        }
    }
    assert!(land > 50_000 && ocean > 50_000);
    assert!(m.converged && m.unsettled_steps == 0 && m.failed_solves == 0);
}

#[test]
fn the_balance_step_leaves_a_periodic_state_alone() {
    // A year that ends where it started has nothing to correct: the step is
    // zero, bit for bit, so the periodic states are those of the model's
    // own years. A year that gained vapour everywhere is stepped onwards
    // everywhere: the year's operator and the half year's are M-matrices,
    // whose inverses have no negative entry (up to the solver's tolerance).
    // Earth on 10,000 cells, its periodic vapour of December and the set of
    // raining cells of its first sub-step of January.
    let earth = earth_moisture_10k();
    let model = &earth.model;
    let n = model.len();
    let year = model.year_operator(&earth.months);
    let x = earth.moisture.vapour_kg_m2[11].clone();
    let mut w = x.clone();
    let step = model.substep(&earth.months[0], &mut w);
    // That sub-step's sets in each of a month's sub-steps (since ticket
    // M4-13 with its limited cells, whose diagonal of `Y` changes too).
    let mut sets = YearSets::new(n, true);
    for _ in 0..SUBSTEPS_PER_MONTH {
        sets.record(
            model,
            &earth.months[0],
            step.active.clone(),
            step.limited.clone(),
        );
    }
    let zero = vec![0.0; n];
    let delta = model.balance_step(&year, &sets, &zero).expect("a step");
    assert!(delta.iter().all(|d| d.to_bits() == 0));
    // The Newton–Krylov step (ticket M4-23) of the same year, with the sets
    // of that sub-step in each of the year's sub-steps: no change, nothing
    // to solve, no iteration.
    sets.substeps = (0..MONTHS * SUBSTEPS_PER_MONTH)
        .map(|_| SubstepSets {
            raining: step.active.clone(),
            limited: step.limited.clone(),
        })
        .collect();
    let (correction, converged) = model.newton_step(&year, &earth.months, &sets, &zero);
    let correction = correction.expect("a step");
    assert!(converged && correction.len() == n);
    assert!(correction.iter().all(|d| d.to_bits() == 0));
    let gain = vec![1e-3; n];
    let delta = model.balance_step(&year, &sets, &gain).expect("a step");
    let largest = delta.iter().fold(0.0_f64, |a, &d| a.max(d));
    let smallest = delta.iter().fold(f64::MAX, |a, &d| a.min(d));
    println!("a step of {smallest:e} to {largest:e} kg/m² after a gain of 10⁻³");
    assert!(largest > 0.0 && smallest >= -1e-9 * largest);
    assert_eq!(delta.len(), n);
}

/// The solution of the dense system `a x = b` by Gaussian elimination with
/// partial pivoting.
fn dense_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for k in 0..n {
        let p = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .expect("a row");
        a.swap(k, p);
        b.swap(k, p);
        let pivot = a[k].clone();
        for i in k + 1..n {
            let f = a[i][k] / pivot[k];
            for (x, p) in a[i].iter_mut().zip(&pivot).skip(k) {
                *x -= f * p;
            }
            b[i] -= f * b[k];
        }
    }
    let mut x = vec![0.0; n];
    for k in (0..n).rev() {
        let sum: f64 = (k + 1..n).map(|j| a[k][j] * x[j]).sum();
        x[k] = (b[k] - sum) / a[k][k];
    }
    x
}

#[test]
fn gmres_solves_a_small_nonsymmetric_system() {
    // Ticket M4-23 (review round 1). The GMRES of the Newton–Krylov step on
    // a dense nonsymmetric system of 6 unknowns, `A = 6 I + B` with `B` the
    // entries `sin((i + 1)(j + 2))`, in the inner product of the weights 1 to 6,
    // from x₀ = 0, whose residual is b. After one iteration (P v = v) its
    // solution is the minimum of ‖b − α A b‖ in that norm,
    // α = ⟨A b, b⟩ / ⟨A b, A b⟩ (by hand); after six the Krylov space is
    // the whole space and its solution the system's, by Gaussian
    // elimination, also with a diagonal preconditioner P (the solution is
    // `x₀ + Σ γ_j P v_j`); in between the residual as the rotations updated
    // it is the true one and does not grow, and a positive target stops it
    // at the first iteration within it. A start within the target makes no
    // iteration and keeps its bits.
    let n = 6;
    let a: Vec<Vec<f64>> = (0..n)
        .map(|i| {
            (0..n)
                .map(|j| {
                    let diagonal = if i == j { 6.0 } else { 0.0 };
                    diagonal + (((i + 1) * (j + 2)) as f64).sin()
                })
                .collect()
        })
        .collect();
    let b: Vec<f64> = (0..n).map(|i| 1.0 + (i as f64).cos()).collect();
    let weights: Vec<f64> = (1..=n).map(|w| w as f64).collect();
    let times = |x: &[f64]| -> Vec<f64> {
        a.iter()
            .map(|row| row.iter().zip(x).map(|(r, v)| r * v).sum())
            .collect()
    };
    let dot = |u: &[f64], v: &[f64]| -> f64 { (0..n).map(|i| weights[i] * u[i] * v[i]).sum() };
    let norm = |v: &[f64]| dot(v, v).sqrt();
    let solve_to = |target: f64, iterations: usize, diagonal: &[f64]| {
        let mut product = |v: &[f64]| -> Option<(Vec<f64>, Vec<f64>)> {
            let pv: Vec<f64> = v.iter().zip(diagonal).map(|(x, d)| x * d).collect();
            Some((times(&pv), pv))
        };
        let g = gmres(&weights, &b, vec![0.0; n], target, iterations, &mut product)
            .expect("the products");
        (g.correction, g.iterations, g.residual_norm)
    };
    let solve = |iterations: usize, diagonal: &[f64]| solve_to(0.0, iterations, diagonal);
    let ones = vec![1.0; n];
    let (x1, used, r1) = solve(1, &ones);
    let ab = times(&b);
    let alpha = dot(&ab, &b) / dot(&ab, &ab);
    assert_eq!(used, 1);
    for i in 0..n {
        assert!(
            (x1[i] - alpha * b[i]).abs() <= 1e-14,
            "{} against {}",
            x1[i],
            alpha * b[i]
        );
    }
    let mut last = norm(&b);
    for iterations in 1..=n {
        let (x, used, reported) = solve(iterations, &ones);
        let ax = times(&x);
        let residual: Vec<f64> = (0..n).map(|i| b[i] - ax[i]).collect();
        let actual = norm(&residual);
        println!("{iterations} iterations: residual {reported:e} (true {actual:e})");
        assert_eq!(used, iterations);
        assert!((reported - actual).abs() <= 1e-12 * norm(&b));
        assert!(actual <= last + 1e-13 * norm(&b));
        last = actual;
    }
    let exact = dense_solve(a.clone(), b.clone());
    let (x6, _, r6) = solve(n, &ones);
    let (xp, _, rp) = solve(n, &[0.5, 2.0, 1.0, 0.25, 3.0, 1.5]);
    for i in 0..n {
        assert!(
            (x6[i] - exact[i]).abs() <= 1e-12,
            "{} against {}",
            x6[i],
            exact[i]
        );
        assert!(
            (xp[i] - exact[i]).abs() <= 1e-12,
            "{} against {}",
            xp[i],
            exact[i]
        );
    }
    assert!(r1 > 1e-3 && r6 <= 1e-12 * norm(&b) && rp <= 1e-12 * norm(&b));
    // A positive target stops at the first iteration within it: between the
    // residuals after 3 and 4 iterations (9.5 × 10⁻² and 2.4 × 10⁻²), the
    // fourth (review round 2).
    let (_, used, reported) = solve_to(0.05, n, &ones);
    assert!(
        used == 4 && reported <= 0.05,
        "{used} iterations, {reported:e}"
    );
    let start = vec![-0.0, 1.0, 2.0, 3.0, 4.0, 5.0];
    let mut never = |_: &[f64]| -> Option<(Vec<f64>, Vec<f64>)> { None };
    let g = gmres(&weights, &b, start.clone(), 2.0 * norm(&b), n, &mut never).expect("none");
    assert_eq!(g.iterations, 0);
    assert!(
        g.correction
            .iter()
            .zip(&start)
            .all(|(x, y)| x.to_bits() == y.to_bits())
    );
}

#[test]
fn the_linearised_year_is_the_derivative_of_an_affine_year() {
    // Ticket M4-23. Where the sets of raining cells of a year's sub-steps do
    // not change, the year is affine, F(x) = M x + c, and the linearised
    // year of the Newton–Krylov step, M v, is the difference of two years of
    // the model, F(x + v) − F(x), up to the solves (the model's to 10⁻¹²,
    // the linearised year's to 10⁻⁶ of their right-hand sides). A planet at
    // 288 K everywhere, no divergent part (δ = 1) and no recycling (β = 0),
    // ocean south of 17.5° N and flat land of 1 m north of it, and a wind of
    // 0.05 m/s cos(latitude) that blows east in the first six months and
    // north in the other six (operators that do not commute); twice: with
    // the threshold the saturated column itself (r_c = 1), which with β = 0
    // no column exceeds (no cell rains its excess; v of up to 8 kg/m²), and
    // with the model's threshold (r_c = 0.85), above which the ocean rains
    // (298,105 cells' sub-steps in the sets of their last solves, the same
    // for x and x + v; v of up to 4 × 10⁻⁴ kg/m², review round 1). Within
    // 10⁻⁵ of the largest M v: measured 6.0 × 10⁻⁷ and 8.2 × 10⁻⁷. Ticket
    // M4-13 (review round 1, R1-2): a third time with the model's threshold,
    // the recycling β = 0.6 and the evaporation limited by an energy of
    // 2 W/m² on the ocean (whose bulk evaporation is here about 12 W/m²)
    // and 0.05 W/m² on land, so that the limited cells' pieces, without the
    // ocean's exchange and with all of the land's precipitation lost, are in
    // the year's sets, the same for x and x + v.
    let grid = grid_10k();
    let n = grid.len();
    let heights: Vec<f64> = (0..n as u32)
        .map(|i| {
            if grid.position(i).z > 0.3 {
                1.0
            } else {
                -1_000.0
            }
        })
        .collect();
    let t = vec![288.0; n];
    let x: Vec<f64> = (0..n).map(|i| 10.0 + (i % 7) as f64).collect();
    let shape: Vec<f64> = (0..n)
        .map(|i| {
            let p = grid.position(i as u32);
            (1.0 + p.x) * (1.0 + p.y * p.z)
        })
        .collect();
    for (threshold, recycling, limit, scale, rains) in [
        (1.0, 0.0, None, 2.0, false),
        (0.85, 0.0, None, 1e-4, true),
        (0.85, 0.6, Some((2.0, 0.05)), 1e-4, true),
    ] {
        let params = MoistureParams {
            precipitation_threshold: threshold,
            divergent_fraction: 1.0,
            recycling_fraction: recycling,
            ..MoistureParams::earth()
        };
        let model = MoistureModel::new(&params, grid, &heights, 0.0, YEAR_S);
        let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
            let (mut east, mut north) = (vec![0.0; n], vec![0.0; n]);
            for i in 0..n {
                let p = grid.position(i as u32);
                let wind = 0.05 * (1.0 - p.z * p.z).sqrt();
                if k < 6 {
                    east[i] = wind;
                } else {
                    north[i] = wind;
                }
            }
            match limit {
                Some((sea, land)) => {
                    let energy: Vec<f64> = (0..n)
                        .map(|i| if heights[i] < 0.0 { sea } else { land })
                        .collect();
                    model.month_limited(&east, &north, &t, &energy)
                }
                None => model.month(&east, &north, &t),
            }
        });
        // A year from `x`: its end and the sets of its sub-steps.
        let year = |x: &[f64]| -> (Vec<f64>, Vec<SubstepSets>) {
            let mut w = x.to_vec();
            let mut sets = Vec::new();
            for month in &months {
                for _ in 0..SUBSTEPS_PER_MONTH {
                    let step = model.substep(month, &mut w);
                    sets.push(SubstepSets {
                        raining: step.active,
                        limited: step.limited,
                    });
                }
            }
            (w, sets)
        };
        let v: Vec<f64> = shape.iter().map(|s| scale * s).collect();
        let xv: Vec<f64> = x.iter().zip(&v).map(|(a, b)| a + b).collect();
        let (y, sets) = year(&x);
        let (yv, sets_v) = year(&xv);
        let raining = sets.iter().flat_map(|s| &s.raining).filter(|&&a| a).count();
        let limited = sets.iter().flat_map(|s| &s.limited).filter(|&&a| a).count();
        let changed = sets
            .iter()
            .zip(&sets_v)
            .flat_map(|(a, b)| {
                a.raining
                    .iter()
                    .zip(&b.raining)
                    .chain(a.limited.iter().zip(&b.limited))
            })
            .filter(|(a, b)| a != b)
            .count();
        assert!(
            changed == 0 && (raining > 0) == rains && (limited > 0) == limit.is_some(),
            "{raining} raining, {limited} limited, {changed} changed"
        );
        let mv = model.linearised_year(&months, &sets, &v).expect("solves");
        let (mut worst, mut largest): (f64, f64) = (0.0, 0.0);
        for i in 0..n {
            worst = worst.max(((yv[i] - y[i]) - mv[i]).abs());
            largest = largest.max(mv[i].abs());
        }
        println!(
            "r_c = {threshold}, β = {recycling}: {raining} cells' sub-steps raining, {limited} \
             limited, M v up to {largest:e} kg/m², against the two years within {worst:e}"
        );
        assert!(largest > 0.05 * scale && worst <= 1e-5 * largest);
    }
}

/// A dry corner of the bounds tests (`lib.rs`): 13,000 km, a 240-hour
/// day, 2,500 W/m², no water, the year `orbital_period_s` (s) and the
/// surface pressure `surface_pressure_pa` (Pa), its gravity raised to the
/// smallest bulk density (3,000 kg/m³) as there: corner 93 with a 10-year
/// orbit and 10 bar, corner 21 with a 90-day orbit and 0.1 bar.
fn dry_corner(orbital_period_s: f64, surface_pressure_pa: f64) -> PlanetParams {
    let mut p = PlanetParams {
        radius_m: PlanetParams::MAX_RADIUS_M,
        surface_gravity_m_s2: PlanetParams::MIN_SURFACE_GRAVITY_M_S2,
        rotation_period_s: PlanetParams::MAX_ROTATION_PERIOD_S,
        orbital_period_s,
        stellar_flux_w_m2: PlanetParams::MAX_STELLAR_FLUX_W_M2,
        ocean_volume_m3: 0.0,
        surface_pressure_pa,
        ..PlanetParams::earth()
    };
    p.surface_gravity_m_s2 *=
        PlanetParams::MIN_BULK_DENSITY_KG_M3 / p.bulk_density_kg_m3() * (1.0 + 1e-12);
    assert_eq!(p.validate(), Ok(()));
    p
}

/// The moisture of the planet `p` on 1,000 cells (seed 3) and its months,
/// with the winds and the sea surface of its coupled climate, as the
/// Climate stage makes them.
fn coupled_moisture(p: &PlanetParams) -> (MoistureModel, [MoistureMonth; MONTHS]) {
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(p, &settings, 3).expect("a world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let grid = &world.grid;
    let start = monthly_temperature(p, grid, heights, world.sea_level_m);
    let coupled = coupled_sea_surface(p, grid, heights, world.sea_level_m, &start);
    let surface = &coupled.sea_surface.temperature.surface_k;
    let model = MoistureModel::new(
        &MoistureParams::for_planet(p),
        grid,
        heights,
        world.sea_level_m,
        p.orbital_period_s,
    );
    let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
        model.month(
            &coupled.circulation.wind_east_m_s[k],
            &coupled.circulation.wind_north_m_s[k],
            &surface[k],
        )
    });
    (model, months)
}

/// The largest difference of two monthly vapours (kg/m²).
fn largest_difference(a: &[Vec<f64>; MONTHS], b: &[Vec<f64>; MONTHS]) -> f64 {
    let mut worst: f64 = 0.0;
    for (a, b) in a.iter().zip(b) {
        for (x, y) in a.iter().zip(b) {
            worst = worst.max((x - y).abs());
        }
    }
    worst
}

#[test]
fn the_newton_step_settles_a_seasonal_dry_planet() {
    // Ticket M4-23. Corner 21 on 1,000 cells (seed 3), with the winds and
    // the sea surface of its coupled climate: 13,000 km, a 240-hour day, a
    // 90-day year, 2,500 W/m², 0.1 bar, no water. Its slow modes drain
    // under winds that turn with the seasons, which the balance step of
    // ticket M4-22, built on the year's mean operator, misses: alone it
    // reaches the tolerance in 10 years, its change falling by a factor of
    // about 13 a year (18, 27 and 41 years on 10,000, 40,000 and 160,000
    // cells); in 9 since the mixed layer and the gust speed of 1.5 m/s of
    // ticket M4-37. The Newton–Krylov step solves the year map's Newton step:
    // 5 years (prototype); 6 since the Ekman overturning and the `A` and `D`
    // of ticket M4-49 (the balance step alone still 9); 5 again since the
    // equatorial easterly, the thermocline, the `A` and `D` and the gust
    // speed of 0.5 m/s of ticket M4-52 (the balance step alone 9); 5 since
    // the parameters tuned on Earth's relief of ticket M4-61, the climate
    // and the moisture of the Climate stage (the balance step alone 8; the
    // Newton step's residual 6.2 × 10⁻⁴ of the year's change). After
    // the first year, from no vapour, its
    // correction `d` leaves the true residual of the Newton step,
    // ‖r − (I − M)(r + d)‖ (areas' norm, the products by the linearised year
    // of that year's sets), within its tolerance of 10⁻³ ‖r‖ (measured
    // 5.0 × 10⁻⁵; 6.8 × 10⁻⁴ since ticket M4-49, 7.4 × 10⁻⁴ since ticket
    // M4-52), where the balance step alone
    // (`d = δ`) leaves 3 × 10⁻² of it. Its state is the model's own: within
    // 10⁻⁷ kg/m² of the monthly vapour that the same model's years reach
    // alone, run until no monthly mean changes by more than 10⁻⁹ kg/m² (in
    // release builds only).
    let p = dry_corner(
        PlanetParams::MIN_ORBITAL_PERIOD_S,
        PlanetParams::MIN_SURFACE_PRESSURE_PA,
    );
    let (model, months) = coupled_moisture(&p);
    let n = model.len();
    let mut r = vec![0.0; n];
    let mut sets = YearSets::new(n, true);
    for month in &months {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let step = model.substep(month, &mut r);
            sets.record(&model, month, step.active, step.limited);
        }
    }
    let year = model.year_operator(&months);
    let (correction, converged) = model.newton_step(&year, &months, &sets, &r);
    let correction = correction.expect("a step");
    let delta = model.balance_step(&year, &sets, &r).expect("a step");
    let norm = |v: &[f64]| {
        (0..n)
            .map(|i| model.areas_sr[i] * v[i] * v[i])
            .sum::<f64>()
            .sqrt()
    };
    let relative = |d: &[f64]| {
        let e: Vec<f64> = (0..n).map(|i| r[i] + d[i]).collect();
        let me = model
            .linearised_year(&months, &sets.substeps, &e)
            .expect("solves");
        let residual: Vec<f64> = (0..n).map(|i| r[i] - (e[i] - me[i])).collect();
        norm(&residual) / norm(&r)
    };
    let (newton, mean) = (relative(&correction), relative(&delta));
    println!(
        "after the first year: the Newton step's residual {newton:e}, the balance step's {mean:e}"
    );
    assert!(converged && newton <= NEWTON_TOLERANCE && mean > 10.0 * NEWTON_TOLERANCE);
    let stepped = model.periodic_state(&months);
    let mean = model.run_years(&months, MAX_YEARS, PERIODIC_TOLERANCE_KG_M2, Step::Mean);
    println!(
        "with the Newton–Krylov step {} years (change {:e}), with the balance step alone {} \
         (change {:e})",
        stepped.years, stepped.change_kg_m2, mean.years, mean.change_kg_m2
    );
    assert!(stepped.converged && stepped.years == 5);
    assert!(stepped.unsettled_steps == 0 && stepped.failed_solves == 0);
    assert!(mean.converged && mean.years == 8);
    if cfg!(debug_assertions) {
        return;
    }
    let years = model.run_years(&months, 1_000, 1e-9, Step::None);
    let worst = largest_difference(&stepped.vapour_kg_m2, &years.vapour_kg_m2);
    println!(
        "alone {} years (change {:e}); largest difference {worst:e} kg/m²",
        years.years, years.change_kg_m2
    );
    assert!(years.converged && years.years > 20);
    assert!(worst <= 0.1 * PERIODIC_TOLERANCE_KG_M2);
}

#[test]
fn a_dry_planet_reaches_the_periodic_state_of_its_years() {
    // Corner 93 on 1,000 cells (seed 3), with the winds and the sea surface
    // of its coupled climate: its polar air hardly moves (winds below
    // 1 mm/s at −82°), and its vapour drains from there by 14 % a year, so
    // the years alone need 153 years to the tolerance from no vapour (231
    // from the threshold, ticket M4-22, prototype). With the balance step it
    // is periodic within its 10 years (9; 7 with the Newton–Krylov step of
    // ticket M4-23, prototype), and its monthly vapour is within a tenth of
    // the tolerance, 10⁻⁷ kg/m², of the state that the same model's years
    // reach alone, run until no monthly mean changes by more than
    // 10⁻⁹ kg/m² (243 years; as the vapour drains by 14 % a year, about
    // 6 × 10⁻⁹ kg/m² from their periodic state): measured 1.3 × 10⁻⁸. The
    // comparison runs in release builds only.
    let p = dry_corner(
        PlanetParams::MAX_ORBITAL_PERIOD_S,
        PlanetParams::MAX_SURFACE_PRESSURE_PA,
    );
    let (model, months) = coupled_moisture(&p);
    let stepped = model.periodic_state(&months);
    println!(
        "with the step {} years (change {:e})",
        stepped.years, stepped.change_kg_m2
    );
    assert!(stepped.converged && stepped.years <= 7);
    assert!(stepped.unsettled_steps == 0 && stepped.failed_solves == 0);
    if cfg!(debug_assertions) {
        // The years alone take about 40 s in debug builds.
        return;
    }
    let years = model.run_years(&months, 1_000, 1e-9, Step::None);
    let worst = largest_difference(&stepped.vapour_kg_m2, &years.vapour_kg_m2);
    println!(
        "alone {} years (change {:e}); largest difference {worst:e} kg/m²",
        years.years, years.change_kg_m2
    );
    assert!(years.converged && years.years > 100);
    assert!(worst <= 0.1 * PERIODIC_TOLERANCE_KG_M2);
}

// ---------------------------------------------------------------------------
// Panics.

#[test]
#[should_panic(expected = "one height per cell")]
fn the_model_needs_one_height_per_cell() {
    MoistureModel::new(&MoistureParams::earth(), grid_10k(), &[0.0; 3], 0.0, YEAR_S);
}

#[test]
#[should_panic(expected = "threshold in (0, 1]")]
fn the_model_needs_a_threshold_up_to_one() {
    let params = MoistureParams {
        precipitation_threshold: 1.5,
        ..MoistureParams::earth()
    };
    MoistureModel::new(&params, grid_10k(), &vec![0.0; 10_000], 0.0, YEAR_S);
}

#[test]
#[should_panic(expected = "one wind and one temperature per cell")]
fn a_month_needs_one_wind_per_cell() {
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid_10k(),
        &vec![0.0; 10_000],
        0.0,
        YEAR_S,
    );
    model.month(&[0.0; 3], &vec![0.0; 10_000], &vec![288.0; 10_000]);
}

#[test]
#[should_panic(expected = "finite winds and positive finite temperatures")]
fn a_month_needs_finite_winds() {
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid_10k(),
        &vec![0.0; 10_000],
        0.0,
        YEAR_S,
    );
    let mut wind = vec![0.0; 10_000];
    wind[7] = f64::NAN;
    model.month(&wind, &vec![0.0; 10_000], &vec![288.0; 10_000]);
}

#[test]
#[should_panic(expected = "one energy per cell")]
fn a_limited_month_needs_one_energy_per_cell() {
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid_10k(),
        &vec![0.0; 10_000],
        0.0,
        YEAR_S,
    );
    let zero = vec![0.0; 10_000];
    model.month_limited(&zero, &zero, &vec![288.0; 10_000], &[100.0; 3]);
}

#[test]
#[should_panic(expected = "finite non-negative energies")]
fn a_limited_month_needs_finite_non_negative_energies() {
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid_10k(),
        &vec![0.0; 10_000],
        0.0,
        YEAR_S,
    );
    let zero = vec![0.0; 10_000];
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        let mut energy = vec![100.0; 10_000];
        energy[7] = bad;
        let result = std::panic::catch_unwind(|| {
            model.month_limited(&zero, &zero, &vec![288.0; 10_000], &energy)
        });
        assert!(result.is_err(), "{bad}");
    }
    let mut energy = vec![100.0; 10_000];
    energy[7] = -0.5;
    model.month_limited(&zero, &zero, &vec![288.0; 10_000], &energy);
}

#[test]
#[should_panic(expected = "a month of its model's grid")]
fn a_substep_needs_a_month_of_its_grid() {
    let grid = grid_10k();
    let model = MoistureModel::new(
        &MoistureParams::earth(),
        grid,
        &vec![0.0; 10_000],
        0.0,
        YEAR_S,
    );
    let small = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let other = MoistureModel::new(&MoistureParams::earth(), &small, &[0.0; 1_000], 0.0, YEAR_S);
    let month = other.month(&[0.0; 1_000], &[0.0; 1_000], &[288.0; 1_000]);
    model.substep(&month, &mut vec![0.0; 10_000]);
}

#[test]
#[should_panic(expected = "above the triple point")]
fn boiling_needs_a_pressure_above_the_triple_point() {
    boiling_temperature_k(100.0);
}

// ---------------------------------------------------------------------------
// Golden fingerprint.

#[test]
fn the_potential_matches_the_jacobi_solver() {
    // Ticket M4-09: the flows of January (10,000 cells, Earth) with the
    // potential solved by the multigrid against the same flows with the
    // potential solved here by the Jacobi-preconditioned conjugate
    // gradient method of `Laplacian::solve`, both to POTENTIAL_TOLERANCE:
    // every flow within 10⁻⁹ of the largest; the multigrid needs fewer
    // iterations.
    let m = earth_moisture_10k();
    let model = &m.model;
    let month = &m.months[0];
    let n = model.len();
    let mass: Vec<f64> = model.areas_sr.iter().map(|a| POTENTIAL_MASS * a).collect();
    // The surface flows are the model's flows less the scaled divergent
    // part; rebuild them from the winds as `month` does.
    let wind: Vec<Vec3> = (0..n)
        .map(|i| {
            model.east[i] * m.circulation.wind_east_m_s[0][i]
                + model.north[i] * m.circulation.wind_north_m_s[0][i]
        })
        .collect();
    let mut surface = vec![0.0; model.neighbors.len()];
    for i in 0..n {
        for k in model.range(i) {
            let j = model.neighbors[k] as usize;
            if i < j {
                let u = 0.5 * (wind[i] + wind[j]).dot(model.chords[k]);
                let c = u * model.lengths_rad[k] / model.params.radius_m;
                surface[k] = c;
                surface[model.reverse[k] as usize] = -c;
            }
        }
    }
    let rhs: Vec<f64> = (0..n)
        .map(|i| -model.range(i).map(|k| surface[k]).sum::<f64>())
        .collect();
    let mut chi = vec![0.0; n];
    let solve = model
        .laplacian
        .solve(&mass, 1.0, &rhs, POTENTIAL_TOLERANCE, &mut chi);
    assert!(solve.converged());
    let scale = 1.0 - model.params.divergent_fraction;
    let (mut worst, mut largest) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let weights = model.laplacian.weights(i as u32);
        for (s, k) in model.range(i).enumerate() {
            let j = model.neighbors[k] as usize;
            let flow = surface[k] - scale * ((chi[j] - chi[i]) * weights[s]);
            worst = worst.max((flow - month.flow[k]).abs());
            largest = largest.max(flow.abs());
        }
    }
    println!(
        "multigrid {} iterations, Jacobi {}; largest difference {:e} of the largest flow",
        month.potential_solve().iterations,
        solve.iterations,
        worst / largest
    );
    assert!(worst <= 1e-9 * largest, "{worst:e} of {largest:e}");
    assert!(month.potential_solve().iterations < solve.iterations);
}

#[test]
fn golden_fingerprint_of_earth_moisture() {
    // Earth's world of seed 1 on 10,000 cells through the Crust stage, the
    // periodic state of its energy balance (ticket M4-02), its winds
    // (M4-03), its sea surface with currents (M4-05) and the periodic
    // moisture: FNV-1a over the bits of the twelve monthly precipitations,
    // evaporations and vapours (f64, little-endian, cells in index order).
    // `monthly_moisture` gives the same bits. A change means that the same
    // world has a different hydrological cycle. Recorded after the other
    // tests passed and the images of out/M4-06 were viewed (ticket M4-06,
    // Result); recorded again when the solvers of the temperatures and of
    // the potential became the multigrid (ticket M4-09), and when the
    // sub-steps became the downwind sweeps and solves (ticket M4-14, after
    // the tests above passed and the images of out/M4-14 were viewed; this
    // periodic state within 1.1 × 10⁻⁹ kg/m² of the Jacobi solver's); and
    // when the temperatures' periodic states came from the balance step
    // (ticket M4-15); and when the circulation's thermal anomaly was
    // smoothed over 1,000 km (ticket M4-17, after the other tests passed and
    // the images of out/M4-17 were viewed); and when the thermal equator
    // became the warm centre (ticket M4-21, after the other tests passed and
    // the maps of out/M4-21 were viewed).
    let run = earth_10k();
    let earth = earth_moisture_10k();
    let m = &earth.moisture;
    let bytes: Vec<u8> = m
        .precipitation_m_s
        .iter()
        .chain(&m.evaporation_m_s)
        .chain(&m.vapour_kg_m2)
        .flat_map(|f| f.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", m.years);
    // Since ticket M4-13 the months are limited by the energy of the
    // evaporation, as `monthly_moisture`'s.
    let params = PlanetParams::earth();
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let again = monthly_moisture(
        &params,
        &run.world.grid,
        heights,
        run.world.sea_level_m,
        &earth.circulation,
        &earth_sea_10k().temperature,
    );
    assert_eq!(&again, m);
    assert_eq!(fingerprint, GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_earth_moisture`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, and in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; was 0xDA05_CEE5_D1F1_A586)
/// after the other tests passed and the images of out/M4-24 were viewed,
/// and in ticket M4-25 (the basins' solve preconditioned by the multigrid,
/// world-breaking; was 0x57A4_1BC7_5EBF_5C8A) after the other tests passed
/// and the images of out/M4-25 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0xE689_A8F4_B4D6_4E8A) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0xBDEF_A44F_D690_57E8) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0x3BC3_E35D_71C6_822C) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0x5D6F_B917_21F8_5D82) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// was 0x9D77_D68D_0502_1AE3) after the other tests passed and the images of out/M4-31 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0x171B_26F8_77F2_93F6) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-33 (the partial years of the sea surface's
/// frozen seas; world-breaking; was 0x1928_6849_2358_7637) after the other tests passed
/// and the images of out/M4-33 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance;
/// world-breaking; was 0xEB81_91C2_8BD1_9D73) after the other tests passed and the
/// images of out/M4-34 were viewed.
/// Recorded again in ticket M4-37 (the sea surface's mixed layer, with the
/// winter inversion on land only, `A` and `D` fitted again and the gust
/// speed lowered to 1.5 m/s; world-breaking; was 0x4DF4_C432_23A0_8ADE)
/// after the other tests passed and the maps of out/M4-37 were viewed.
/// Recorded again in ticket M4-38 (the partial years of the two layers'
/// frozen seas in the coupled loop whose temperatures and winds drive it;
/// world-breaking; was 0xDE41_3D3B_6D3A_D350) after the other tests passed
/// and the maps of out/M4-38 were viewed.
/// Recorded again in ticket M4-49 (the Climate stage with the Ekman
/// overturning and `A` and `D` fitted again: the coupled winds and
/// temperatures that drive it; world-breaking; was 0x93DC_0DA0_6005_9447)
/// after the other tests passed and the maps of out/M4-49 were viewed (the
/// value of ticket M4-43's implementation).
/// Recorded again in ticket M4-52 (the Climate stage with the equatorial
/// easterly and the thermocline, `A` and `D` fitted again and the gust
/// speed lowered to 0.5 m/s; world-breaking; was 0x02F2_D049_F646_5E7A)
/// after the other tests passed and the maps of out/M4-52 were viewed.
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x6896_9073_0983_B64E) after the other tests
/// passed and the maps of out/M4-51 were viewed (3 years).
/// Recorded again in ticket M4-54 (the lateral mixing of the sea surface's
/// mixed layer in the coupled winds and temperatures that drive it;
/// world-breaking; was 0xC2CE_ACEB_586C_2052) after the other tests passed and the maps of
/// out/M4-54 were viewed (3 years).
/// Recorded again in ticket M4-58 (the stable column of the sea surface in
/// the coupled temperatures that drive it, which on this world change only
/// by Newton's path; world-breaking; was 0x998F_678D_158D_AE24) after the
/// other tests passed and the maps of out/M4-58 were viewed (3 years).
/// Recorded again in ticket M4-13 (the energy limit of the evaporation, its
/// months limited; world-breaking; was 0x0CE1_FB93_C4D8_1E6B, which the
/// months without the limit keep,
/// `the_months_without_the_limit_are_those_of_ticket_m4_06`) after the
/// other tests passed and the maps of out/M4-13 were viewed (3 years).
/// Recorded again in ticket M4-61 (the values tuned on Earth's relief as
/// the defaults of the coupled state's energy balance, `γ` and the
/// moisture; world-breaking; was 0x25D9_7530_5C05_086F) after the other tests passed and
/// the maps of out/M4-61/world were viewed (4 years).
/// Recorded again in ticket M4-62 (the coupled state's ice sheets, their inversion capped at
/// 25 K, and its `A` of 208.25 W/m²,
/// whose albedo limits the evaporation; world-breaking; was
/// 0xC770_9B71_A3CD_290F) after the other tests passed and the maps of
/// out/M4-62/world were viewed (4 years).
/// Recorded again in ticket M4-69 (the ice sheets' emission at their
/// reported surface within the linear law's range, `k` 6.5 K/km and `A`
/// 209.0 W/m²; world-breaking; was 0xF146_73B9_65F0_D16E) after the other tests passed
/// and the maps of out/M4-69/world were viewed (4 years).
const GOLDEN_FINGERPRINT: u64 = 0xA1D6_5D34_056E_83E2;

#[test]
fn the_months_without_the_limit_are_those_of_ticket_m4_06() {
    // Ticket M4-13: the months of `MoistureModel::month`, without the energy
    // limit, are the model of ticket M4-06 bit for bit: the periodic state
    // of `golden_fingerprint_of_earth_moisture`'s world with them has the
    // fingerprint recorded before the limit (on main at e5be665, ticket
    // M4-58), although the rows, sweeps and active set method now have the
    // limit's pieces. Since ticket M4-61, whose defaults change the
    // moisture's parameters and the sea surface's temperatures, on the
    // inputs of then: the moisture's parameters of ticket M4-06 with the gust
    // speed of ticket M4-52 (`designed`), the winds of the energy balance
    // alone (unchanged) and the sea surface of the Climate stage's models of
    // ticket M4-60 (`test_worlds::m4_60_sea` with `m4_60_balance`).
    let earth = earth_moisture_10k();
    let run = earth.run;
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let z = run.world.sea_level_m;
    let sea = sea_model_of(
        &params,
        grid,
        (heights, z),
        &run.temperature,
        (&m4_60_sea(), &m4_60_balance(&params)),
    )
    .periodic_state(&monthly_insolation(&params, grid));
    let model = MoistureModel::new(&designed(), grid, heights, z, params.orbital_period_s);
    let months: [MoistureMonth; MONTHS] = core::array::from_fn(|k| {
        model.month(
            &earth.circulation.wind_east_m_s[k],
            &earth.circulation.wind_north_m_s[k],
            &sea.surface_k[k],
        )
    });
    let m = model.periodic_state(&months);
    let bytes: Vec<u8> = m
        .precipitation_m_s
        .iter()
        .chain(&m.evaporation_m_s)
        .chain(&m.vapour_kg_m2)
        .flat_map(|f| f.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", m.years);
    assert_eq!(fingerprint, 0x0CE1_FB93_C4D8_1E6B);
}
