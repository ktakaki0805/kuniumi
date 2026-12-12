//! Tests of the energy balance (ticket M4-02).
//!
//! Reference values are closed forms worked out in the tests (the
//! radiative balance, the two-mode solution of North, Cahalan & Coakley
//! 1981, the periodic solution of a linear equation under monthly forcing)
//! and the observed sea-level temperature as North & Coakley fitted it
//! (NCC81 Table 1). The criteria of the ticket:
//!
//! - criterion 1: `earth_zonal_means_match_north_and_coakley`;
//! - criterion 2: `continental_interiors_swing_more_than_open_oceans`;
//! - criterion 3: `earth_converges_to_a_periodic_state`,
//!   `test_planets_away_from_the_ice_edge_converge_within_forty_years`,
//!   `extreme_planets_stay_finite_and_report_convergence`,
//!   `an_unfinished_run_reports_its_last_year`;
//! - criterion 4: `energy_is_conserved_in_every_substep`,
//!   `snow_follows_the_surface_temperature`,
//!   `uniform_forcing_gives_the_radiative_balance`,
//!   `the_p2_mode_matches_the_two_mode_solution`,
//!   `the_seasonal_cycle_lags_and_damps` (the Erosion stage's golden values
//!   are its own tests);
//! - criterion 5: `the_parameters_scale_with_the_planet`,
//!   `golden_fingerprint_of_earth_temperature`.
//!
//! Ticket M4-09 (the multigrid): `a_substep_matches_the_jacobi_solver`.
//!
//! Ticket M4-15 (the balance step): criterion 1,
//! `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`,
//! `…_at_twelve_hours`, `…_near_a_bifurcation`,
//! `a_planet_near_the_snowball_edge_freezes_over`; criterion 2,
//! `a_planet_leaves_an_unstable_periodic_state`; criterion 3,
//! `earth_stays_within_the_tolerance_of_its_periodic_state`; and
//! `the_step_weighs_the_drift_by_the_memory_of_the_year`,
//! `the_balance_step_keeps_the_fixed_point`.
//!
//! Ticket M4-10 (the zenith angle law of the albedo, reference values from
//! `tools/zenith_albedo_reference.py` and hand values): criterion 1,
//! `the_zenith_law_keeps_earth_s_albedo`, `earth_keeps_its_planetary_albedo`
//! and `earth_zonal_means_match_north_and_coakley` with the refitted `A`
//! and `D`; criterion 2,
//! `the_poles_absorb_with_their_insolation_at_high_obliquity`; and
//! `snow_and_ice_ramp_the_albedo`, `the_model_takes_each_month_s_free_albedo`,
//! `new_needs_cosines_in_the_unit_interval`,
//! `new_needs_one_cosine_per_cell`.
//!
//! Ticket M4-24 (the step's sunlight at the sub-steps' mean temperatures):
//! criterion 1, `a_mountain_in_the_snow_ramp_settles`,
//! `a_planet_heated_within_a_sub_step_settles` (and the bounds tests of
//! `lib.rs`); criterion 2,
//! `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`;
//! `an_unfinished_run_reports_its_last_year` with the sub-steps recorded.
//!
//! Ticket M4-11 (sea ice, hand values): criterion 2,
//! `energy_is_conserved_in_every_substep`,
//! `a_cell_alone_freezes_and_melts_with_its_latent_heat`; and
//! `the_ocean_enthalpy_is_continuous_and_convex`,
//! `a_planet_without_sea_ice_is_solved_as_before`,
//! `without_held_takes_the_held_cells_out`,
//! `the_step_holds_the_cells_whose_year_freezes`,
//! `new_needs_a_non_negative_latent_heat` (criterion 1 is the sea
//! surface's `frozen_polar_oceans_swing_like_land`, since ticket M4-28
//! `the_frozen_polar_ocean_swings_as_observed`).
//!
//! Ticket M4-30 (the month's hierarchy and the year before's prediction):
//! `the_year_before_predicts_the_sub_step` (by hand),
//! `the_months_take_the_year_before_s_prediction`; and the references of
//! `earth_stays_within_the_tolerance_of_its_periodic_state` and
//! `the_balance_step_keeps_the_fixed_point` with the step to 10⁻⁶ K.
//!
//! Ticket M4-31 (the step adds no sea ice by its shift): criterion 1,
//! `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`;
//! criterion 2, `the_step_adds_no_sea_ice` (hand values); criterion 3, the
//! Earth tests and the other slow-planet tests with their bounds of ticket
//! M4-29.
//!
//! Ticket M4-39 (the swing of the partial years):
//! `a_swing_of_the_partial_years_stops_them` (the rule, hand values) and
//! `partial_years_that_swing_back_are_undone` (the driver),
//! `partial_years_that_reach_their_slow_mode_never_swing` and
//! `partial_years_keep_a_periodic_state` (settled partial years; review
//! R1-2); criterion 1 is
//! the coupling's `a_flipping_frozen_sea_settles_without_its_partial_years`.
//!
//! The Earth tests share one run of the Earth-parameter world of seed 1:
//! on 40,000 cells, the world of the calibration, in release builds (about
//! 12 s), and on 10,000 cells in debug builds, where the world differs
//! and the tolerances of criterion 1 are wider.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;

use kuniumi_math::rng::fnv1a64;
use kuniumi_math::units::deg_to_rad;
use kuniumi_world::{PlanetParams, Settings, World};

use super::*;
use crate::stages::climate::insolation::{MonthlyInsolation, Orbit, monthly_zenith_cosine};
use crate::stages::climate::test_worlds::{earth_10k, earth_reference};
use crate::stages::crust::SURFACE_HEIGHT;

/// Asserts `|actual − expected| ≤ tolerance`.
fn assert_near(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} against {expected} (difference {:e}, tolerance {tolerance:e})",
        actual - expected
    );
}

/// Asserts that `actual` and `expected` are the same double, bit for bit.
fn assert_same(actual: f64, expected: f64, what: &str) {
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{what}: {actual} against {expected}"
    );
}

/// `P₂(x) = (3x² − 1)/2`.
fn p2(x: f64) -> f64 {
    0.5 * (3.0 * x * x - 1.0)
}

/// Earth's parameters without the zenith-angle term of the albedo and
/// without snow or ice (the thresholds far below any temperature here), so
/// that the model is linear.
fn linear_params() -> EnergyBalanceParams {
    EnergyBalanceParams {
        albedo_zenith_slope: 0.0,
        melting_temperature_k: 20.0,
        frozen_temperature_k: 10.0,
        sea_water_freezing_temperature_k: 15.0,
        ..EnergyBalanceParams::earth()
    }
}

/// The same insolation in every month.
fn every_month(values: Vec<f64>) -> [Vec<f64>; MONTHS] {
    core::array::from_fn(|_| values.clone())
}

/// The reference cosine of the zenith angle `μ_r` in every month and cell
/// of `n`, at which the ice-free albedo is `α_ocean` or `α_land` exactly.
fn reference_zenith(n: usize) -> [Vec<f64>; MONTHS] {
    every_month(vec![EnergyBalanceParams::REFERENCE_ZENITH_COSINE; n])
}

/// The annual mean of each cell.
fn annual_k(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    (0..months[0].len())
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// The area-weighted mean of `values` over `grid`.
fn global_mean(grid: &SphereGrid, values: &[f64]) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, v) in values.iter().enumerate() {
        let a = grid.area_sr(i as u32);
        sum += a * v;
        area += a;
    }
    sum / area
}

/// The `P₂` coefficient of `values`: `⟨u P₂⟩ / ⟨P₂²⟩` over the sphere,
/// `⟨P₂²⟩ = 1/5`.
fn p2_coefficient(grid: &SphereGrid, values: &[f64]) -> f64 {
    let weighted: Vec<f64> = values
        .iter()
        .enumerate()
        .map(|(i, v)| v * p2(grid.position(i as u32).z))
        .collect();
    5.0 * global_mean(grid, &weighted)
}

// ---------------------------------------------------------------------------
// The Earth runs: shared with the other climate tests
// ([`crate::stages::climate::test_worlds`]).

/// The latitude (degrees) of cell `i`.
fn latitude_deg(grid: &SphereGrid, i: usize) -> f64 {
    grid.position(i as u32).z.clamp(-1.0, 1.0).asin() * 180.0 / PI
}

/// The cells of `grid` in the 10° band from `lo` degrees.
fn band(grid: &SphereGrid, lo: f64) -> Vec<usize> {
    (0..grid.len())
        .filter(|&i| {
            let lat = latitude_deg(grid, i);
            lat >= lo && (lat < lo + 10.0 || (lo >= 80.0 && lat <= 90.0))
        })
        .collect()
}

// ---------------------------------------------------------------------------
// Parameters, albedo and lapse rate.

#[test]
fn the_parameters_scale_with_the_planet() {
    let earth = EnergyBalanceParams::earth();
    assert_same(
        earth.olr_at_freezing_w_m2,
        EnergyBalanceParams::EARTH_OLR_AT_FREEZING_W_M2,
        "A",
    );
    assert_same(earth.olr_slope_w_m2_k, 2.09, "B");
    assert_same(
        earth.diffusion_w_m2_k,
        EnergyBalanceParams::EARTH_DIFFUSION_W_M2_K,
        "D",
    );
    // The energy balance alone has no ice sheet of its own (ticket M4-62):
    // its ice sheets take the snow's albedo and no inversion.
    assert_same(earth.ice_sheet_albedo, earth.ice_albedo, "α_sheet");
    assert_eq!(earth.ice_sheet_inversion_k_m.to_bits(), 0.0_f64.to_bits());
    // p c_p / g = 101,325 × 1004 / 9.80665 = 10,373,603.63 J m⁻² K⁻¹; the
    // ocean adds 1025 × 3990 × 75 = 306,731,250.
    assert_near(
        earth.land_heat_capacity_j_m2_k,
        10_373_603.63,
        0.01,
        "C_air",
    );
    assert_near(
        earth.ocean_heat_capacity_j_m2_k,
        317_104_853.63,
        0.01,
        "C_ocean",
    );
    // Twice the rotation period: D × 4, exactly.
    let slow = PlanetParams {
        rotation_period_s: 2.0 * PlanetParams::earth().rotation_period_s,
        ..PlanetParams::earth()
    };
    let p = EnergyBalanceParams::for_planet(&slow);
    assert_same(p.diffusion_w_m2_k, 4.0 * earth.diffusion_w_m2_k, "D at 2 P");
    assert_same(
        p.land_heat_capacity_j_m2_k,
        earth.land_heat_capacity_j_m2_k,
        "C_air at 2 P",
    );
    // Ten times the pressure: D × 10 and C_air × 10.
    let dense = PlanetParams {
        surface_pressure_pa: 10.0 * 101_325.0,
        ..PlanetParams::earth()
    };
    let p = EnergyBalanceParams::for_planet(&dense);
    assert_same(
        p.diffusion_w_m2_k,
        10.0 * earth.diffusion_w_m2_k,
        "D at 10 bar",
    );
    assert_near(
        p.land_heat_capacity_j_m2_k,
        10.0 * earth.land_heat_capacity_j_m2_k,
        1e-15 * p.land_heat_capacity_j_m2_k,
        "C_air at 10 bar",
    );
    // Twice the gravity: half the column of air; D unchanged.
    let heavy = PlanetParams {
        surface_gravity_m_s2: 2.0 * 9.806_65,
        ..PlanetParams::earth()
    };
    let p = EnergyBalanceParams::for_planet(&heavy);
    assert_near(
        p.land_heat_capacity_j_m2_k,
        0.5 * earth.land_heat_capacity_j_m2_k,
        1e-15 * p.land_heat_capacity_j_m2_k,
        "C_air at 2 g",
    );
    assert_same(p.diffusion_w_m2_k, earth.diffusion_w_m2_k, "D at 2 g");
    assert_near(
        p.ocean_heat_capacity_j_m2_k - p.land_heat_capacity_j_m2_k,
        306_731_250.0,
        1e-6,
        "the mixed layer",
    );
    // The ends of the v1 range: 8 h at 0.1 bar, 240 h at 10 bar.
    let fast_thin = PlanetParams {
        rotation_period_s: 28_800.0,
        surface_pressure_pa: 1e4,
        ..PlanetParams::earth()
    };
    let slow_thick = PlanetParams {
        rotation_period_s: 864_000.0,
        surface_pressure_pa: 1e6,
        ..PlanetParams::earth()
    };
    let low = EnergyBalanceParams::for_planet(&fast_thin).diffusion_w_m2_k / earth.diffusion_w_m2_k;
    let high =
        EnergyBalanceParams::for_planet(&slow_thick).diffusion_w_m2_k / earth.diffusion_w_m2_k;
    println!("D from {low:.5} to {high:.2} times Earth's");
    // (28,800 / 86,164.0905)² × 10⁴ / 101,325 and
    // (864,000 / 86,164.0905)² × 10⁶ / 101,325.
    assert_near(low, 0.011_025_943_09, 1e-11, "8 h, 0.1 bar");
    assert_near(high, 992.334_878_4, 1e-6, "240 h, 10 bar");
}

#[test]
fn snow_and_ice_ramp_the_albedo() {
    let p = EnergyBalanceParams::earth();
    // The ramp of land's snow: none at and above 273.15 K, all at and
    // below 263.15 K.
    assert_eq!(p.ice_fraction(false, 273.15).to_bits(), 0.0_f64.to_bits());
    assert_eq!(p.ice_fraction(false, 300.0).to_bits(), 0.0_f64.to_bits());
    assert_same(p.ice_fraction(false, 263.15), 1.0, "f at 263.15 K");
    assert_same(p.ice_fraction(false, 150.0), 1.0, "f at 150 K");
    assert_near(p.ice_fraction(false, 268.15), 0.5, 1e-12, "half way");
    assert_near(p.ice_fraction(false, 270.65), 0.25, 1e-12, "a quarter");
    // Ice-free (ticket M4-10): α_type + 0.338 (0.644 − μ̄), exactly α_type
    // at μ̄ = μ_r; under an overhead sun (μ̄ = 1) 0.263 − 0.120328; without
    // light (μ̄ = 0) 0.263 + 0.217672 and 0.363 + 0.217672; at the
    // equator's equinox (μ̄ = π/4) 0.263 − 0.338 (π/4 − 0.644).
    assert_same(p.albedo_zenith_slope, 0.338, "b");
    assert_same(p.reference_zenith_cosine, 0.644, "μ_r");
    assert_same(p.free_albedo(true, 0.644), 0.263, "ocean at μ_r");
    assert_same(p.free_albedo(false, 0.644), 0.363, "land at μ_r");
    assert_near(p.albedo(true, 1.0, 300.0), 0.142_672, 1e-15, "overhead sun");
    assert_near(p.albedo(true, 0.0, 300.0), 0.480_672, 1e-15, "no light");
    assert_near(
        p.albedo(false, 0.0, 300.0),
        0.580_672,
        1e-15,
        "land, no light",
    );
    assert_near(
        p.albedo(true, PI / 4.0, 300.0),
        0.263 - 0.338 * (PI / 4.0 - 0.644),
        1e-15,
        "π/4",
    );
    // Exactly the ice-free value without ice, exactly α_ice under full
    // cover (from 263.15 K on land, from the sea's freezing point 271.35 K
    // at sea, ticket M4-28: 273.15 − 1.8, a rounding below the literal
    // 271.35), the mean half way (268.15 K and 272.25 K).
    let freezing = p.sea_water_freezing_temperature_k;
    for (ocean, s, full, half) in [
        (true, 0.0, freezing, 272.25),
        (false, 0.5, 263.15, 268.15),
        (true, 0.9, freezing, 272.25),
    ] {
        assert_same(
            p.albedo(ocean, s, 273.15),
            p.free_albedo(ocean, s),
            "no ice",
        );
        assert_same(p.albedo(ocean, s, full), 0.6, "full cover");
        assert_same(p.albedo(ocean, s, 100.0), 0.6, "far below");
        assert_near(
            p.albedo(ocean, s, half),
            0.5 * (p.free_albedo(ocean, s) + 0.6),
            1e-12,
            "half covered",
        );
    }
}

#[test]
fn the_sea_freezes_between_its_freezing_and_melting_points() {
    // Ticket M4-28 (Wagner & Eisenman 2015: the sea freezes once its water
    // reaches its freezing point, and its melting ice stays at the melting
    // point): the sea's cover ramps from none at 273.15 K to full at the
    // freezing point of sea water, 273.15 − 1.8 = 271.35 K, the same as
    // the water under the ice of the model with currents (ticket M4-05);
    // land's snow keeps NCC81's ramp to 263.15 K, so at 272.25 K the sea
    // is half covered and land 0.9 / 10 = 0.09.
    let p = EnergyBalanceParams::earth();
    assert_near(p.sea_water_freezing_temperature_k, 271.35, 1e-12, "T_fz");
    assert_same(
        p.sea_water_freezing_temperature_k,
        crate::stages::climate::sea_surface::SeaSurfaceParams::FREEZING_TEMPERATURE_K,
        "the sea surface's T_fz",
    );
    assert_eq!(p.ice_fraction(true, 273.15).to_bits(), 0.0_f64.to_bits());
    let freezing = p.sea_water_freezing_temperature_k;
    assert_same(p.ice_fraction(true, freezing), 1.0, "full at T_fz");
    assert_same(p.ice_fraction(true, 265.0), 1.0, "below T_fz");
    assert_near(p.ice_fraction(true, 272.25), 0.5, 1e-12, "the sea half way");
    assert_near(p.ice_fraction(true, 272.7), 0.25, 1e-12, "a quarter");
    assert_near(p.ice_fraction(false, 272.25), 0.09, 1e-12, "land");
}

#[test]
fn the_inversion_factor_follows_dark_snow_and_ice() {
    // Ticket M4-28, hand values of g_i = 1 − (1 − g) f w with g = 0.5,
    // w = clamp(1 − S / E, 0, 1): under full cover in the polar night
    // (S = 0) 0.5; without cover, or where the sun supplies the whole
    // emission (S ≥ E), exactly 1; at half cover with half the emission
    // supplied 1 − 0.5 × 0.5 × 0.5 = 0.875; a quarter cover in the dark
    // 0.875 too; an emission that is not positive (a cell far below
    // −97 °C) takes no darkness, 1.
    let p = EnergyBalanceParams::earth();
    assert_same(p.inversion_transport_factor, 0.5, "g");
    assert_same(p.inversion_factor(1.0, 0.0, 150.0), 0.5, "dark, full cover");
    assert_eq!(
        p.inversion_factor(0.0, 0.0, 150.0).to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        p.inversion_factor(1.0, 200.0, 150.0).to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        p.inversion_factor(1.0, 150.0, 150.0).to_bits(),
        1.0_f64.to_bits()
    );
    assert_near(
        p.inversion_factor(0.5, 75.0, 150.0),
        0.875,
        1e-15,
        "half, half",
    );
    assert_near(
        p.inversion_factor(0.25, 0.0, 150.0),
        0.875,
        1e-15,
        "a quarter, dark",
    );
    assert_eq!(
        p.inversion_factor(1.0, 0.0, -5.0).to_bits(),
        1.0_f64.to_bits()
    );
    assert_eq!(
        p.inversion_factor(1.0, 0.0, 0.0).to_bits(),
        1.0_f64.to_bits()
    );
    // With g = 1 the transport is whole everywhere.
    let whole = EnergyBalanceParams {
        inversion_transport_factor: 1.0,
        ..p
    };
    assert_eq!(
        whole.inversion_factor(1.0, 0.0, 150.0).to_bits(),
        1.0_f64.to_bits()
    );
}

#[test]
fn the_lapse_rate_cools_land_only() {
    // Heights −100, 0, 0.5, 1000 and 8848 m around a sea level of 0.5 m:
    // the first three are ocean (h ≤ sea level) and keep their sea-level
    // temperature bit for bit; land is 6.5 K/km colder per metre above the
    // sea.
    let grid = SphereGrid::octahedron();
    let heights = [-100.0, 0.0, 0.5, 1000.0, 8848.0, 3.0];
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &grid,
        &heights,
        0.5,
        3.0e7,
        &reference_zenith(6),
    );
    assert_eq!(model.ocean(), [true, true, true, false, false, false]);
    let sea = [280.0, 281.0, 282.0, 283.0, 284.0, 285.0];
    let surface = model.surface_temperature_k(&sea);
    for i in 0..3 {
        assert_eq!(surface[i].to_bits(), sea[i].to_bits(), "ocean cell {i}");
    }
    assert_near(surface[3], 283.0 - 6.5e-3 * 999.5, 1e-12, "1000 m");
    assert_near(surface[4], 284.0 - 6.5e-3 * 8847.5, 1e-12, "8848 m");
    assert_near(surface[5], 285.0 - 6.5e-3 * 2.5, 1e-12, "3 m");
    // Land holds the column of air, the ocean the mixed layer too.
    let p = EnergyBalanceParams::earth();
    let c = model.heat_capacity_j_m2_k();
    assert_same(c[0], p.ocean_heat_capacity_j_m2_k, "ocean");
    assert_same(c[3], p.land_heat_capacity_j_m2_k, "land");
    assert_same(model.substep_s(), 3.0e7 / 48.0, "the sub-step");
}

#[test]
fn snow_follows_the_surface_temperature() {
    // On the octahedron, a land cell 2,000 m above the sea at a sea-level
    // temperature of 280 K has a surface at 280 − 6.5e-3 × 2000 = 267 K,
    // so (273.15 − 267) / 10 = 0.615 of it is under snow; an ocean cell at
    // 280 K has none, one at 272.25 K is half covered (the sea's ramp from
    // 271.35 K, ticket M4-28).
    let grid = SphereGrid::octahedron();
    let heights = [2000.0, -10.0, -10.0, 0.5, 0.5, 0.5];
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &grid,
        &heights,
        0.0,
        3.0e7,
        &reference_zenith(6),
    );
    let p = EnergyBalanceParams::earth();
    let sea = [280.0, 280.0, 272.25, 300.0, 300.0, 300.0];
    let albedos = model.albedos(0, &sea);
    let s = [EnergyBalanceParams::REFERENCE_ZENITH_COSINE; 6];
    assert_same(albedos[1], 0.263, "an ice-free ocean at μ_r");
    let f = (273.15 - 267.0) / 10.0;
    assert_near(
        albedos[0],
        (1.0 - f) * p.free_albedo(false, s[0]) + f * 0.6,
        1e-12,
        "land at 2,000 m",
    );
    assert_same(albedos[1], p.free_albedo(true, s[1]), "ocean at 280 K");
    assert_near(
        albedos[2],
        0.5 * (p.free_albedo(true, s[2]) + 0.6),
        1e-12,
        "ocean at 272.25 K",
    );
}

// ---------------------------------------------------------------------------
// Ice sheets (ticket M4-62).

/// The coupled state's energy balance of Earth with an ice sheet's albedo
/// of 0.7 and an inversion of 5 K/km, and the octahedron with land at
/// 2,000, 3,000, 500 and 1,000 m and two ocean cells, at a sea level of
/// 0 m.
fn ice_sheet_octahedron() -> (EnergyBalanceParams, EnergyBalance) {
    // `A` set, so that the hand values do not follow Earth's tuned value.
    let p = EnergyBalanceParams {
        olr_at_freezing_w_m2: 208.25,
        ice_sheet_albedo: 0.7,
        ice_sheet_inversion_k_m: 5e-3,
        ..crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(
            &PlanetParams::earth(),
        )
    };
    let grid = SphereGrid::octahedron();
    let heights = [2000.0, -10.0, 3000.0, 500.0, 1000.0, -5.0];
    let model = EnergyBalance::new(&p, &grid, &heights, 0.0, 3.0e7, &reference_zenith(6));
    (p, model)
}

#[test]
fn an_ice_sheet_is_the_snow_cover_of_its_warmest_month() {
    // Hand values: each cell's monthly sea-level temperature peaks in July
    // (2 K a month on either side) at 270, 250, 290, 280, 275.65 and 250
    // K. Its warmest surface is 270 − 13 = 257 K at 2,000 m (at most
    // T_f = 263.15 K: a whole ice sheet), 290 − 19.5 = 270.5 K at 3,000 m
    // ((273.15 − 270.5) / 10 = 0.265 of one), 280 − 3.25 = 276.75 K at
    // 500 m (none, above T_m) and 275.65 − 6.5 = 269.15 K at 1,000 m
    // (0.4); the ocean has none, however cold.
    let (p, model) = ice_sheet_octahedron();
    let warmest = [270.0, 250.0, 290.0, 280.0, 275.65, 250.0];
    let months: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
        let away = (k as f64 - 6.0).abs();
        warmest.iter().map(|t| t - 2.0 * away).collect()
    });
    let shares = model.ice_sheet_shares(&months);
    assert_same(shares[0], 1.0, "2,000 m");
    assert_near(shares[2], 0.265, 1e-12, "3,000 m");
    assert_near(shares[4], 0.4, 1e-12, "1,000 m");
    for i in [1, 3, 5] {
        assert_eq!(shares[i].to_bits(), 0.0_f64.to_bits(), "cell {i}");
    }
    // The parameters' own: the land's snow ramp of the warmest surface, none
    // at sea.
    assert_same(p.ice_sheet_share(false, 263.15), 1.0, "at T_f");
    assert_near(p.ice_sheet_share(false, 268.15), 0.5, 1e-12, "half way");
    assert_eq!(
        p.ice_sheet_share(false, 273.15).to_bits(),
        0.0_f64.to_bits()
    );
    assert_eq!(p.ice_sheet_share(true, 200.0).to_bits(), 0.0_f64.to_bits());
    // A new model has none.
    assert!(
        model
            .ice_sheets()
            .iter()
            .all(|&s| s.to_bits() == 0.0_f64.to_bits())
    );
}

#[test]
fn an_ice_sheet_brightens_its_snow_only() {
    // Hand values with α_ice = 0.55 and α_sheet = 0.7: under full snow an
    // ice sheet takes 0.7, half of one 0.55 + 0.5 × 0.15 = 0.625, a land
    // cell without one α_ice exactly; half covered by snow (268.15 K at its
    // surface) a whole ice sheet takes (f_free + 0.7) / 2; snow-free, the
    // free albedo exactly; the frozen sea α_ice exactly.
    let (p, mut model) = ice_sheet_octahedron();
    assert_same(p.ice_albedo, 0.55, "α_ice");
    model.set_ice_sheets(vec![1.0, 0.0, 0.5, 0.0, 1.0, 0.0]);
    assert_same(model.ice_sheets()[2], 0.5, "kept");
    let mu = EnergyBalanceParams::REFERENCE_ZENITH_COSINE;
    // Surfaces 250 K at 2,000 m, 250 K at 3,000 m, 250 K at 500 m, 268.15 K
    // at 1,000 m; the seas at 260 and 300 K.
    let sea = [263.0, 260.0, 269.5, 253.25, 274.65, 300.0];
    let albedos = model.albedos(0, &sea);
    assert_near(albedos[0], 0.7, 1e-15, "a whole ice sheet");
    assert_near(albedos[2], 0.625, 1e-15, "half an ice sheet");
    assert_same(albedos[3], 0.55, "no ice sheet");
    assert_same(albedos[1], 0.55, "the frozen sea");
    assert_same(albedos[5], p.free_albedo(true, mu), "the open sea");
    assert_near(
        albedos[4],
        0.5 * (p.free_albedo(false, mu) + 0.7),
        1e-12,
        "half under snow",
    );
    let warm = [300.0; 6];
    assert_same(
        model.albedos(0, &warm)[0],
        p.free_albedo(false, mu),
        "no snow",
    );
    // The parameters' albedo with a share, and the sub-step's sunlight.
    for i in 0..6 {
        let surface = model.surface_temperature_k(&sea)[i];
        let ocean = model.ocean()[i];
        let share = model.ice_sheets()[i];
        assert_same(
            p.albedo_with_ice_sheet(ocean, mu, surface, share),
            albedos[i],
            "the parameters' albedo",
        );
        let (_, absorbed) = model.cell_sunlight(0, i, sea[i], 300.0);
        assert_same(absorbed, 300.0 * (1.0 - albedos[i]), "the sunlight");
    }
    // The warm start's annual sunlight: what full snow takes, with the
    // ice sheet's albedo.
    let (free, lost) = model.annual_sunlight_w_m2(&every_month(vec![300.0; 6]));
    assert_near(
        lost[0],
        300.0 * (0.7 - p.free_albedo(false, mu)),
        1e-12,
        "lost",
    );
    assert_near(
        lost[3],
        300.0 * (0.55 - p.free_albedo(false, mu)),
        1e-12,
        "lost without",
    );
    assert_near(
        free[0],
        300.0 * (1.0 - p.free_albedo(false, mu)),
        1e-12,
        "free",
    );
}

#[test]
fn the_step_s_sunlight_takes_the_ice_sheets_albedo() {
    // The balance step's annual sunlight (`annual_absorbed_w_m2`) under
    // 300 W/m² all year, every sub-step under full snow (the cells far
    // below T_f, the seas below T_fz) and no shift: Q (1 − α) with the snow
    // albedo of each cell's ice sheet, α_ice + s (α_sheet − α_ice) with
    // α_ice = 0.55 and α_sheet = 0.7: 300 × 0.3 = 90 W/m² on a whole ice
    // sheet, 300 × 0.375 = 112.5 on half of one, 300 × 0.45 = 135 without,
    // on land and at sea.
    let (_, mut model) = ice_sheet_octahedron();
    model.set_ice_sheets(vec![1.0, 0.0, 0.5, 0.0, 0.0, 0.0]);
    let cold = vec![240.0; 6];
    let substeps = vec![cold.clone(); YEAR_SUBSTEPS];
    let absorbed =
        model.annual_absorbed_w_m2(&substeps, &cold, &[0.0; 6], &every_month(vec![300.0; 6]));
    assert_near(absorbed[0], 90.0, 1e-9, "a whole ice sheet");
    assert_near(absorbed[2], 112.5, 1e-9, "half of one");
    for i in [1, 3, 4, 5] {
        assert_near(absorbed[i], 135.0, 1e-9, "without one");
    }
}

#[test]
#[should_panic(expected = "an ice sheet needs land")]
fn an_ice_sheet_needs_land() {
    let (_, mut model) = ice_sheet_octahedron();
    model.set_ice_sheets(vec![0.0, 0.5, 0.0, 0.0, 0.0, 0.0]);
}

#[test]
#[should_panic(expected = "a share of an ice sheet in [0, 1]")]
fn an_ice_sheet_needs_a_share_in_the_unit_interval() {
    let (_, mut model) = ice_sheet_octahedron();
    model.set_ice_sheets(vec![1.5, 0.0, 0.0, 0.0, 0.0, 0.0]);
}

#[test]
fn an_ice_sheet_s_inversion_lowers_its_reported_surface() {
    // Hand values with k = 5 K/km, A = 208.25 W/m², B = 2.09 W m⁻² K⁻¹:
    // cell 0, a whole ice sheet at 2,000 m in the dark (no sunlight, w = 1)
    // under full snow, is 5e-3 × 2000 = 10 K below `T − Γ z`; cell 4, half
    // an ice sheet at 1,000 m under full snow, emitting
    // E = 208.25 + 2.09 (262 − 273.15) = 184.9465 W/m² and absorbing
    // 92.47325 W/m² (w = 0.5), 5e-3 × 1000 × 0.5 × 0.5 = 1.25 K below; cell
    // 2, a whole ice sheet in the sun (S ≥ E, w = 0), and cell 3, no ice
    // sheet, keep `T − Γ z` bit for bit, as do the seas.
    let (p, mut model) = ice_sheet_octahedron();
    assert_same(p.olr_at_freezing_w_m2, 208.25, "A");
    model.set_ice_sheets(vec![1.0, 0.0, 1.0, 0.0, 0.5, 0.0]);
    let sea = [263.0, 260.0, 269.5, 253.25, 262.0, 300.0];
    let surface = model.surface_temperature_k(&sea);
    // The insolation that gives cell 4 its absorbed 92.47325 W/m² under
    // the ice sheet's albedo 0.625 (full snow, half an ice sheet), and cell
    // 2 more than its emission.
    let insolation = [0.0, 0.0, 1000.0, 0.0, 92.47325 / 0.375, 0.0];
    let reported = model.month_surface_temperature_k(0, &sea, &insolation);
    assert_near(reported[0], surface[0] - 10.0, 1e-12, "dark, whole");
    assert_near(reported[4], surface[4] - 1.25, 1e-9, "half dark, half");
    for i in [1, 2, 3, 5] {
        assert_same(reported[i], surface[i], "untouched");
    }
    // Without the inversion's strength, the surface bit for bit.
    let mut plain = EnergyBalance::new(
        &EnergyBalanceParams {
            ice_sheet_inversion_k_m: 0.0,
            ..p
        },
        &SphereGrid::octahedron(),
        &[2000.0, -10.0, 3000.0, 500.0, 1000.0, -5.0],
        0.0,
        3.0e7,
        &reference_zenith(6),
    );
    plain.set_ice_sheets(vec![1.0, 0.0, 1.0, 0.0, 0.5, 0.0]);
    let reported = plain.month_surface_temperature_k(0, &sea, &insolation);
    for i in 0..6 {
        assert_same(reported[i], surface[i], "k = 0");
    }
}

#[test]
fn an_ice_sheet_emits_as_its_reported_surface() {
    // Ticket M4-69. The octahedron of the test above without diffusion
    // (every cell alone, D = 0), A = 208.25 W/m², B = 2.09 W m⁻² K⁻¹,
    // k = 5 K/km, one sub-step of January from the same sea-level
    // temperatures and insolation: cell 0, a whole ice sheet at 2,000 m in
    // the dark under full snow (I = 10 K), and cell 4, half an ice sheet at
    // 1,000 m half in the dark (I = 1.25 K), emit Budyko's law at the
    // surface they report, A + B (T − I − T₀), with the inversion of the
    // sub-step's start: each is the backward-Euler step of its column of
    // air, `(C/Δt + B) T' = C T/Δt + S − A + B T₀ + B I`, within 10⁻⁶ K;
    // cell 2 (in the sun, w = 0) and cell 3 (no ice sheet) the same with
    // I = 0, and every cell as the model with k = 0 but cells 0 and 4. The
    // step's budget emits the law at the surface and closes within
    // 10⁻⁶ W/m².
    let (p, _) = ice_sheet_octahedron();
    let alone = |k_m: f64| {
        let mut model = EnergyBalance::new(
            &EnergyBalanceParams {
                diffusion_w_m2_k: 0.0,
                ice_sheet_inversion_k_m: k_m,
                ..p
            },
            &SphereGrid::octahedron(),
            &[2000.0, -10.0, 3000.0, 500.0, 1000.0, -5.0],
            0.0,
            3.0e7,
            &reference_zenith(6),
        );
        model.set_ice_sheets(vec![1.0, 0.0, 1.0, 0.0, 0.5, 0.0]);
        model
    };
    let (model, flat) = (alone(5e-3), alone(0.0));
    let sea = [263.0, 260.0, 269.5, 253.25, 262.0, 300.0];
    let insolation = [0.0, 0.0, 1000.0, 0.0, 92.47325 / 0.375, 0.0];
    let mut t = sea.to_vec();
    let budget = model.substep(0, &mut t, &insolation);
    assert!(budget.solve.converged() && budget.settled, "{budget:?}");
    let mut t_flat = sea.to_vec();
    flat.substep(0, &mut t_flat, &insolation);
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let (c, dt) = (p.land_heat_capacity_j_m2_k, model.substep_s());
    // Cell 2's sunlight under the whole ice sheet's albedo 0.7 (full snow:
    // 269.5 − 19.5 = 250 K).
    let inversions = [10.0, 0.0, 0.0, 0.0, 1.25, 0.0];
    for (i, absorbed) in [(0, 0.0), (2, 300.0), (3, 0.0), (4, 92.47325)] {
        let expected = (c * sea[i] / dt + absorbed - a + b * ZERO_CELSIUS_K + b * inversions[i])
            / (c / dt + b);
        assert_near(t[i], expected, 1e-6, &format!("cell {i}"));
    }
    for i in [1, 2, 3, 5] {
        assert_near(t[i], t_flat[i], 1e-6, &format!("cell {i} as without k"));
    }
    for i in [0, 4] {
        assert!(
            t[i] > t_flat[i] + 0.5 * b * inversions[i] / (c / dt + b),
            "cell {i}: {} against {}",
            t[i],
            t_flat[i]
        );
    }
    let areas = SphereGrid::octahedron();
    let (mut area, mut emitted) = (0.0, 0.0);
    for (i, &ti) in t.iter().enumerate() {
        let s = areas.area_sr(i as u32);
        area += s;
        emitted += s * (a + b * (ti - inversions[i] - ZERO_CELSIUS_K));
    }
    assert_near(
        budget.emitted_w_m2,
        emitted / area,
        1e-9,
        "the law at the surface",
    );
    let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
    assert!(imbalance.abs() <= 1e-6, "{imbalance}");
}

#[test]
fn an_ice_sheet_emits_its_surface_only_within_the_law_s_range() {
    // Ticket M4-69. The emission's cut `B I` of cell 0 of the octahedron of
    // `ice_sheet_octahedron`, a whole ice sheet at 2,000 m in the dark under
    // full snow (I = 10 K at k = 5 K/km, its column's emission positive),
    // fades with its column's sea-level temperature below the fitted range
    // of the linear law: the whole `B I` = 20.9 W/m² from 240 K, half at
    // 235 K, none at and below 230 K; cell 1 (sea) and the cells without an
    // ice sheet have none. Without an ice sheet, or with k = 0, none at all.
    assert_same(
        EnergyBalanceParams::ICE_SHEET_EMISSION_FULL_K,
        240.0,
        "full",
    );
    assert_same(
        EnergyBalanceParams::ICE_SHEET_EMISSION_NONE_K,
        230.0,
        "none",
    );
    let (p, mut model) = ice_sheet_octahedron();
    let b = p.olr_slope_w_m2_k;
    assert!(
        model
            .inversion_emission_w_m2(&[250.0; 6], &[0.0; 6])
            .is_none()
    );
    model.set_ice_sheets(vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    for (t, expected) in [
        (250.0, b * 10.0),
        (240.0, b * 10.0),
        (235.0, 0.5 * b * 10.0),
        (230.0, 0.0),
        (225.0, 0.0),
    ] {
        let cut = model
            .inversion_emission_w_m2(&[t; 6], &[0.0; 6])
            .expect("an ice sheet");
        assert_near(cut[0], expected, 1e-12, &format!("{t} K"));
        for (i, &c) in cut.iter().enumerate().skip(1) {
            assert_same(c, 0.0, &format!("cell {i} at {t} K"));
        }
    }
    let mut flat = EnergyBalance::new(
        &EnergyBalanceParams {
            ice_sheet_inversion_k_m: 0.0,
            ..p
        },
        &SphereGrid::octahedron(),
        &[2000.0, -10.0, 3000.0, 500.0, 1000.0, -5.0],
        0.0,
        3.0e7,
        &reference_zenith(6),
    );
    flat.set_ice_sheets(vec![1.0, 0.0, 0.0, 0.0, 0.0, 0.0]);
    assert!(
        flat.inversion_emission_w_m2(&[250.0; 6], &[0.0; 6])
            .is_none()
    );
}

#[test]
fn an_ice_sheet_s_inversion_is_at_most_25_k() {
    // The inversion `min(k z, ΔT_max) s f w` with ΔT_max = 25 K (ticket
    // M4-62, review round 1): with k = 7.5 K/km a whole ice sheet in the
    // dark at 5,000 m is 25 K below `T − Γ z` (37.5 K without the cap), at
    // 3,000 m 22.5 K, under it; by hand, 10,000 m with half an ice sheet
    // half in the dark, 25 × 0.5 × 0.5 = 6.25 K, and at 2,000 m with
    // k = 5 K/km 10 × 0.5 × 0.5 = 2.5 K, as without the cap.
    let p = EnergyBalanceParams {
        ice_sheet_albedo: 0.7,
        ice_sheet_inversion_k_m: 7.5e-3,
        ..crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(
            &PlanetParams::earth(),
        )
    };
    assert_same(
        EnergyBalanceParams::ICE_SHEET_INVERSION_MAX_K,
        25.0,
        "ΔT_max",
    );
    assert_same(
        p.ice_sheet_inversion_k(5000.0, 1.0, 1.0, 0.0, 150.0),
        25.0,
        "capped",
    );
    assert_near(
        p.ice_sheet_inversion_k(3000.0, 1.0, 1.0, 0.0, 150.0),
        22.5,
        1e-12,
        "under the cap",
    );
    assert_near(
        p.ice_sheet_inversion_k(10_000.0, 0.5, 1.0, 75.0, 150.0),
        6.25,
        1e-12,
        "half, half",
    );
    let q = EnergyBalanceParams {
        ice_sheet_inversion_k_m: 5e-3,
        ..p
    };
    assert_near(
        q.ice_sheet_inversion_k(2000.0, 0.5, 1.0, 75.0, 150.0),
        2.5,
        1e-12,
        "k = 5 K/km",
    );
    let grid = SphereGrid::octahedron();
    let heights = [5000.0, -10.0, 3000.0, 500.0, 1000.0, -5.0];
    let mut model = EnergyBalance::new(&p, &grid, &heights, 0.0, 3.0e7, &reference_zenith(6));
    model.set_ice_sheets(vec![1.0, 0.0, 1.0, 0.0, 0.0, 0.0]);
    let sea = [280.0, 260.0, 260.0, 260.0, 260.0, 300.0];
    let surface = model.surface_temperature_k(&sea);
    let reported = model.month_surface_temperature_k(0, &sea, &[0.0; 6]);
    assert_near(reported[0], surface[0] - 25.0, 1e-12, "5,000 m");
    assert_near(reported[2], surface[2] - 22.5, 1e-12, "3,000 m");
}

#[test]
fn without_an_ice_sheet_the_balance_is_as_before() {
    // A year of Earth's world of 2,000 cells: with an ice sheet's albedo
    // and inversion but no ice sheet set, and with an ice sheet everywhere
    // on land but its albedo the snow's and no inversion, the months and
    // their reported surfaces are those of the model without them, bit
    // for bit.
    let (world, _, insolation) = earth_2k();
    let params = PlanetParams::earth();
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let base = crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(&params);
    let build = |p: &EnergyBalanceParams| {
        EnergyBalance::new(
            p,
            &world.grid,
            heights,
            world.sea_level_m,
            params.orbital_period_s,
            &monthly_zenith_cosine(&params, &world.grid),
        )
    };
    let year = |model: &EnergyBalance| {
        let mut t = model.warm_start(&insolation);
        let months: Vec<(Vec<f64>, Vec<f64>)> = (0..MONTHS)
            .map(|k| {
                let mean = model.month(k, &mut t, &insolation[k]);
                let surface = model.month_surface_temperature_k(k, &mean, &insolation[k]);
                (mean, surface)
            })
            .collect();
        months
    };
    let reference = year(&build(&EnergyBalanceParams {
        ice_sheet_albedo: base.ice_albedo,
        ice_sheet_inversion_k_m: 0.0,
        ..base
    }));
    let unset = year(&build(&EnergyBalanceParams {
        ice_sheet_albedo: 0.7,
        ice_sheet_inversion_k_m: 5e-3,
        ..base
    }));
    let mut everywhere = build(&EnergyBalanceParams {
        ice_sheet_albedo: base.ice_albedo,
        ice_sheet_inversion_k_m: 0.0,
        ..base
    });
    let land: Vec<f64> = everywhere
        .ocean()
        .iter()
        .map(|&o| if o { 0.0 } else { 1.0 })
        .collect();
    everywhere.set_ice_sheets(land);
    let everywhere = year(&everywhere);
    for (k, ((r, u), e)) in reference.iter().zip(&unset).zip(&everywhere).enumerate() {
        for i in 0..r.0.len() {
            assert_same(u.0[i], r.0[i], &format!("unset, month {k}, cell {i}"));
            assert_same(
                u.1[i],
                r.1[i],
                &format!("unset surface, month {k}, cell {i}"),
            );
            assert_same(e.0[i], r.0[i], &format!("everywhere, month {k}, cell {i}"));
            assert_same(
                e.1[i],
                r.1[i],
                &format!("everywhere surface, month {k}, cell {i}"),
            );
        }
    }
}

#[test]
fn energy_is_conserved_under_ice_sheets() {
    // A year of sub-steps on Earth's world of 2,000 cells with an ice sheet
    // on every land cell (albedo 0.7, inversion 5 K/km): the heat stored is
    // the sunlight absorbed less the radiation emitted, to within
    // 10⁻⁵ W/m², as without them (`energy_is_conserved_in_every_substep`);
    // the ice sheets take more sunlight away than snow alone, and in the
    // dark their surface emits less than their column (ticket M4-69).
    let (world, _, insolation) = earth_2k();
    let params = PlanetParams::earth();
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let p = EnergyBalanceParams {
        ice_sheet_albedo: 0.7,
        ice_sheet_inversion_k_m: 5e-3,
        ..crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(&params)
    };
    let mut model = EnergyBalance::new(
        &p,
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let snow_only = model.clone();
    let land: Vec<f64> = model
        .ocean()
        .iter()
        .map(|&o| if o { 0.0 } else { 1.0 })
        .collect();
    model.set_ice_sheets(land);
    let mut t = model.warm_start(&insolation);
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let areas = model.areas_sr().to_vec();
    let total: f64 = areas.iter().sum();
    let (mut worst, mut brighter, mut cut) = (0.0_f64, 0, 0.0_f64);
    for (k, month) in insolation.iter().enumerate() {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let sheets = model.albedos(k, &t);
            let snow = snow_only.albedos(k, &t);
            brighter += sheets.iter().zip(&snow).filter(|(a, b)| a > b).count();
            let budget = model.substep(k, &mut t, month);
            assert!(budget.solve.converged() && budget.settled, "{budget:?}");
            let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
            worst = worst.max(imbalance.abs());
            // The columns' law less the step's emission.
            let column: f64 = t
                .iter()
                .zip(&areas)
                .map(|(&ti, &s)| s * (a + b * (ti - ZERO_CELSIUS_K)))
                .sum();
            cut = cut.max(column / total - budget.emitted_w_m2);
        }
    }
    println!(
        "largest imbalance {worst:.2e} W/m²; {brighter} brighter cell-steps; the surface's \
         emission up to {cut:.3} W/m² below the columns'"
    );
    assert!(worst <= 1e-5, "{worst}");
    assert!(brighter > 0);
    assert!(cut > 0.1, "{cut}");
}

// ---------------------------------------------------------------------------
// The zenith angle law (ticket M4-10).

/// The annual means at each cell of `grid` on the planet `params` of the
/// insolation (W/m²) and of the sunlight absorbed by an ice-free ocean
/// (W/m²) with the zenith angle law and with North & Coakley's form
/// `α_ocean + 0.08 P₂(sin φ)` of ticket M4-02, in closed form.
fn ice_free_sunlight(params: &PlanetParams, grid: &SphereGrid) -> [Vec<f64>; 3] {
    let p = EnergyBalanceParams::earth();
    let insolation = monthly_insolation(params, grid);
    let zenith = monthly_zenith_cosine(params, grid);
    let n = grid.len();
    let (mut q, mut law, mut p2_form) = (vec![0.0; n], vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        let old = 0.263 + 0.08 * p2(grid.position(i as u32).z);
        for (q_k, mu_k) in insolation.iter().zip(&zenith) {
            let qk = q_k[i];
            q[i] += qk / MONTHS as f64;
            law[i] += qk * (1.0 - p.free_albedo(true, mu_k[i])) / MONTHS as f64;
            p2_form[i] += qk * (1.0 - old) / MONTHS as f64;
        }
    }
    [q, law, p2_form]
}

#[test]
fn the_zenith_law_keeps_earth_s_albedo() {
    // Criterion 1 (ticket M4-10). On Earth's orbit, the annual ice-free
    // absorbed sunlight of an ocean planet with the law has the global
    // mean and the P₂ moment of North & Coakley's form (the script
    // tools/zenith_albedo_reference.py: within 4.7 × 10⁻⁵ and 3.3 × 10⁻⁵
    // with the rounded b and μ_r, in exact integrals), here within 10⁻³ on
    // the grid; and each 10° band's insolation-weighted annual ice-free
    // albedo (relative to α_ocean) is within 0.005 of the form's
    // equatorward of 60° and within 0.03 poleward, and within 10⁻³ of the
    // script's bands (exact integrals over the band, either hemisphere).
    let cells = if cfg!(debug_assertions) {
        10_000
    } else {
        40_000
    };
    let grid = SphereGrid::fibonacci(cells, 1).expect("grid");
    let [q, law, form] = ice_free_sunlight(&PlanetParams::earth(), &grid);
    let (mean_law, mean_form) = (global_mean(&grid, &law), global_mean(&grid, &form));
    let (p2_law, p2_form) = (p2_coefficient(&grid, &law), p2_coefficient(&grid, &form));
    println!(
        "{cells} cells: global {mean_law:.4} against {mean_form:.4} W/m², \
         P₂ {p2_law:.4} against {p2_form:.4} W/m²"
    );
    assert!((mean_law / mean_form - 1.0).abs() <= 1e-3);
    assert!((p2_law / p2_form - 1.0).abs() <= 1e-3);
    let script = [
        (-0.036_239_625_686_335_58, -0.038_798_321_893_847_64),
        (-0.030_598_544_592_137_61, -0.031_776_074_518_068_373),
        (-0.019_646_984_588_987_605, -0.018_577_205_530_790_673),
        (-0.004_073_014_380_547_546, -0.000_790_303_824_375_710_5),
        (0.015_023_576_219_170_51, 0.019_446_744_321_066_966),
        (0.036_122_542_355_544_477, 0.039_711_178_509_132_97),
        (0.058_475_435_213_815_89, 0.057_624_447_605_633_566),
        (0.085_834_386_672_568_74, 0.071_044_892_966_331_62),
        (0.106_230_830_776_551_57, 0.078_176_251_181_401_78),
    ];
    for b in 0..18 {
        let lo = -90.0 + 10.0 * b as f64;
        let (mut sq, mut sl, mut sf) = (0.0, 0.0, 0.0);
        for i in band(&grid, lo) {
            let a = grid.area_sr(i as u32);
            sq += a * q[i];
            sl += a * (q[i] - law[i]);
            sf += a * (q[i] - form[i]);
        }
        let (albedo_law, albedo_form) = (sl / sq - 0.263, sf / sq - 0.263);
        let (expected_law, expected_form) = script[if lo < 0.0 { 8 - b } else { b - 9 }];
        println!(
            "{lo:>4}° to {:>3}°: law {albedo_law:+.4} (script {expected_law:+.4}), \
             P₂ form {albedo_form:+.4} (script {expected_form:+.4})",
            lo + 10.0
        );
        let tolerance = if (-60.0..60.0).contains(&lo) {
            0.005
        } else {
            0.03
        };
        assert!((albedo_law - albedo_form).abs() <= tolerance, "{lo}°");
        assert_near(albedo_law, expected_law, 1e-3, "the law's band");
        assert_near(albedo_form, expected_form, 1e-3, "the form's band");
    }
}

#[test]
fn the_poles_absorb_with_their_insolation_at_high_obliquity() {
    // Criterion 2 (ticket M4-10). At obliquity 90° the annual
    // insolation-weighted cosine of the zenith angle is π/4 at the poles
    // (∫ sin² λ / ∫ sin λ over the half year of light) and π²/16 at the
    // equator ((π/4) ∫ cos² λ / ∫ |cos λ|), whatever the eccentricity, so
    // the ice-free ocean's annual co-albedo is
    // 1 − 0.263 − 0.338 (0.644 − μ̄): 0.784 79 and 0.727 82 (script), where
    // North & Coakley's form gives 0.657 and 0.777. The pole's absorbed
    // sunlight over the equator's then exceeds the ratio of their
    // insolation, π/2 (circular orbit; S/π against 2S/π²); with the P₂
    // form it falls short. On the grid (10,000 cells) the cells poleward of
    // 80° have at least the co-albedo of those within 10° of the equator,
    // in the model's own monthly ice-free albedos.
    let params = PlanetParams {
        obliquity_rad: deg_to_rad(90.0),
        ..PlanetParams::earth()
    };
    let table = MonthlyInsolation::new(&Orbit::of(&params));
    let p = EnergyBalanceParams::earth();
    let annual = |sin: f64, cos: f64| {
        let (q, mu) = (table.at(sin, cos), table.zenith_cosines(sin, cos));
        let total: f64 = q.iter().sum();
        let weighted: f64 = q.iter().zip(&mu).map(|(q, m)| q * m).sum::<f64>() / total;
        let absorbed: f64 = q
            .iter()
            .zip(&mu)
            .map(|(q, &m)| q * (1.0 - p.free_albedo(true, m)))
            .sum::<f64>();
        (total / MONTHS as f64, weighted, absorbed / total)
    };
    let (q_pole, mu_pole, co_pole) = annual(1.0, 0.0);
    let (q_equator, mu_equator, co_equator) = annual(0.0, 1.0);
    println!(
        "pole: {q_pole:.2} W/m², μ̄ {mu_pole:.6}, co-albedo {co_pole:.5} (P₂ form 0.657); \
         equator: {q_equator:.2} W/m², μ̄ {mu_equator:.6}, co-albedo {co_equator:.5} (0.777); \
         absorbed ratio {:.4} (P₂ form {:.4}), insolation ratio {:.4}",
        q_pole * co_pole / (q_equator * co_equator),
        q_pole * 0.657 / (q_equator * 0.777),
        q_pole / q_equator
    );
    assert_near(mu_pole, PI / 4.0, 1e-4, "π/4");
    assert_near(mu_equator, PI * PI / 16.0, 1e-4, "π²/16");
    assert_near(
        co_pole,
        0.784_792_579_228_337_5,
        1e-4,
        "the pole's co-albedo",
    );
    assert_near(co_equator, 0.727_823_392_973_012_7, 1e-4, "the equator's");
    assert!(q_pole * co_pole / (q_equator * co_equator) >= q_pole / q_equator);
    // The model on an ocean planet.
    let grid = SphereGrid::fibonacci(10_000, 1).expect("grid");
    let n = grid.len();
    let model = EnergyBalance::new(
        &p,
        &grid,
        &vec![-1000.0; n],
        0.0,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &grid),
    );
    let insolation = monthly_insolation(&params, &grid);
    let co_albedo = |keep: &dyn Fn(f64) -> bool| {
        let (mut q, mut absorbed) = (0.0, 0.0);
        for i in (0..n).filter(|&i| keep(latitude_deg(&grid, i))) {
            let a = grid.area_sr(i as u32);
            for (k, month) in insolation.iter().enumerate() {
                q += a * month[i];
                absorbed += a * month[i] * (1.0 - model.free_albedos(k)[i]);
            }
        }
        absorbed / q
    };
    let polar = co_albedo(&|lat| lat.abs() >= 80.0);
    let equatorial = co_albedo(&|lat| lat.abs() <= 10.0);
    println!("grid: polar co-albedo {polar:.5}, equatorial {equatorial:.5}");
    assert!(polar >= equatorial, "{polar} against {equatorial}");
}

#[test]
fn the_model_takes_each_month_s_free_albedo() {
    // The ice-free albedo of each cell and month is the law at the cell's
    // monthly cosine, bit for bit, and the albedo of a month without ice is
    // that value (Earth's world of seed 1, 2,000 cells, 400 K at sea level,
    // so that no mountain is under snow).
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let zenith = monthly_zenith_cosine(&params, &world.grid);
    let p = EnergyBalanceParams::earth();
    let model = EnergyBalance::new(
        &p,
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &zenith,
    );
    let hot = vec![400.0; model.len()];
    for (k, mu) in zenith.iter().enumerate() {
        let albedos = model.albedos(k, &hot);
        for (i, (&albedo, &ocean)) in albedos.iter().zip(model.ocean()).enumerate() {
            let free = p.free_albedo(ocean, mu[i]);
            assert_same(model.free_albedos(k)[i], free, "the month's free albedo");
            assert_same(albedo, free, "without ice");
        }
    }
}

#[test]
#[should_panic(expected = "EnergyBalance needs cosines of the zenith angle in [0, 1]")]
fn new_needs_cosines_in_the_unit_interval() {
    let mut zenith = reference_zenith(6);
    zenith[4][2] = 1.0 + 1e-15;
    EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &zenith,
    );
}

#[test]
#[should_panic(expected = "month 8 of the zenith cosines needs one value per cell")]
fn new_needs_one_cosine_per_cell() {
    let mut zenith = reference_zenith(6);
    zenith[7].pop();
    EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &zenith,
    );
}

#[test]
fn earth_keeps_its_planetary_albedo() {
    // Criterion 1 (ticket M4-10): the planetary albedo of Earth's periodic
    // state, 1 − Σ Q_k (1 − α_k) / Σ Q_k over the cells (area-weighted)
    // and months with each month's albedo at its mean temperature, within
    // 0.005 of ticket M4-02's 0.3006 (with the P₂ form, on the same
    // 40,000-cell world in release builds; measured with the zenith law
    // 0.2998, and 0.2990 with the A and D before its fit); on the 10,000
    // cells of debug builds (another world) within 0.01 (measured 0.2963).
    let run = earth_reference();
    let grid = &run.world.grid;
    let insolation = monthly_insolation(&PlanetParams::earth(), grid);
    let (mut q, mut absorbed) = (0.0, 0.0);
    for (k, (month, temperature)) in insolation
        .iter()
        .zip(&run.temperature.sea_level_k)
        .enumerate()
    {
        let albedos = run.model.albedos(k, temperature);
        for (i, (&q_i, &albedo)) in month.iter().zip(&albedos).enumerate() {
            let a = grid.area_sr(i as u32);
            q += a * q_i;
            absorbed += a * q_i * (1.0 - albedo);
        }
    }
    let albedo = 1.0 - absorbed / q;
    println!("{} cells: planetary albedo {albedo:.4}", grid.len());
    let tolerance = if cfg!(debug_assertions) { 0.01 } else { 0.005 };
    assert_near(albedo, 0.3006, tolerance, "the planetary albedo");
}

// ---------------------------------------------------------------------------
// Closed forms.

#[test]
fn uniform_forcing_gives_the_radiative_balance() {
    // All ocean, the same 340 W/m² everywhere in every month, no ice, no
    // zenith-angle term: every cell sits at T₀ + (Q (1 − α) − A) / B,
    // whatever D, in every month, and the state is periodic after two
    // years.
    let grid = SphereGrid::fibonacci(1_000, 2).expect("grid");
    let n = grid.len();
    let params = linear_params();
    let model = EnergyBalance::new(
        &params,
        &grid,
        &vec![-1000.0; n],
        0.0,
        3.155_76e7,
        &reference_zenith(n),
    );
    let expected =
        273.15 + (340.0 * (1.0 - 0.263) - EnergyBalanceParams::EARTH_OLR_AT_FREEZING_W_M2) / 2.09;
    let t = model.periodic_state(&every_month(vec![340.0; n]));
    println!(
        "{} years, change {:e} K, expected {expected} K",
        t.years, t.change_k
    );
    assert!(t.converged);
    assert_eq!(t.years, 2);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        for &v in month {
            assert_near(v, expected, 1e-9, "the radiative balance");
        }
    }
}

#[test]
fn the_p2_mode_matches_the_two_mode_solution() {
    // All ocean, no ice, no zenith-angle term, Q = Q̄ (1 + s₂ P₂(sin φ)) in
    // every month with Q̄ = 340.25 W/m² and s₂ = −0.477 (NCC81 Table 1, the
    // P₂ coefficient of the annual insolation): P₂ is an eigenfunction of
    // the Laplacian on the unit sphere with eigenvalue −6, so the steady
    // state is T₀ + (Q̄ (1 − α) − A)/B + T₂ P₂ with
    // T₂ = Q̄ s₂ (1 − α) / (6D + B) (NCC81 eq. 30). On the grid the
    // solution converges as M3-04 measured for the implicit step: within
    // 5e-4 of |T₂| on 10,000 cells (measured: 3.9e-4).
    let grid = SphereGrid::fibonacci(10_000, 1).expect("grid");
    let n = grid.len();
    let params = linear_params();
    let (q, s2, alpha) = (340.25, -0.477, 0.263);
    let insolation: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| q * (1.0 + s2 * p2(p.z)))
        .collect();
    let model = EnergyBalance::new(
        &params,
        &grid,
        &vec![-1000.0; n],
        0.0,
        3.155_76e7,
        &reference_zenith(n),
    );
    let t = model.periodic_state(&every_month(insolation));
    assert!(t.converged);
    let d = params.diffusion_w_m2_k;
    let mean = 273.15 + (q * (1.0 - alpha) - params.olr_at_freezing_w_m2) / 2.09;
    let t2 = q * s2 * (1.0 - alpha) / (6.0 * d + 2.09);
    let annual = annual_k(&t.sea_level_k);
    let mut worst = 0.0_f64;
    for (i, &v) in annual.iter().enumerate() {
        let expected = mean + t2 * p2(grid.position(i as u32).z);
        worst = worst.max((v - expected).abs());
    }
    println!(
        "T₂ = {t2:.4} K (coefficient on the grid {:.4}), largest error {:.2e} of |T₂|, {} years",
        p2_coefficient(&grid, &annual),
        worst / t2.abs(),
        t.years
    );
    assert!(worst <= 5e-4 * t2.abs(), "{worst}");
}

/// The exact periodic monthly means of `C Ṫ = F_k − B T` for the monthly
/// forcings `forcing[k]` (W/m²), each held through a month of `month_s`:
/// in month `k`, `T` relaxes towards `e_k = F_k / B` with the rate
/// `λ = B / C`, and its mean over the month is
/// `e_k + (T_k − e_k)(1 − E)/(λ Δ)` with `E = e^{−λΔ}`.
fn exact_monthly_means(forcing: &[f64; MONTHS], b: f64, c: f64, month_s: f64) -> [f64; MONTHS] {
    let lambda = b / c;
    let decay = (-lambda * month_s).exp();
    let e: Vec<f64> = forcing.iter().map(|f| f / b).collect();
    let mut start = 0.0;
    for (k, ek) in e.iter().enumerate() {
        start += ek * (1.0 - decay) * decay.powi((MONTHS - 1 - k) as i32);
    }
    start /= 1.0 - decay.powi(MONTHS as i32);
    let mut t = start;
    core::array::from_fn(|k| {
        let mean = e[k] + (t - e[k]) * (1.0 - decay) / (lambda * month_s);
        t = e[k] + (t - e[k]) * decay;
        mean
    })
}

/// The amplitude and phase (rad) of the annual harmonic of monthly means,
/// each at the middle of its month.
fn annual_harmonic(means: &[f64; MONTHS]) -> (f64, f64) {
    let (mut re, mut im) = (0.0, 0.0);
    for (k, v) in means.iter().enumerate() {
        let angle = 2.0 * PI * (k as f64 + 0.5) / MONTHS as f64;
        re += v * angle.cos();
        im -= v * angle.sin();
    }
    let scale = 2.0 / MONTHS as f64;
    ((re * scale).hypot(im * scale), im.atan2(re))
}

#[test]
fn the_seasonal_cycle_lags_and_damps() {
    // The same insolation everywhere, Q̄ + Q₁ cos(2π τ) as monthly means
    // (τ the year fraction), all land or all ocean, no ice, no latitude
    // term: every cell follows C Ṫ = Q (1 − α) − A − B (T − T₀) and D does
    // not act. Against the exact periodic solution of that equation under
    // the same monthly forcing (`exact_monthly_means`), backward Euler with
    // four sub-steps a month damps the annual harmonic of land (C/B = 57
    // days) by 3.2 % and moves it 1.9 days earlier, the ocean's (C/B = 4.8
    // years) by 0.2 % (computed for the scheme while implementing; ticket
    // M4-02): within 4 % and 3 days.
    let grid = SphereGrid::fibonacci(500, 3).expect("grid");
    let n = grid.len();
    let params = EnergyBalanceParams {
        lapse_rate_k_m: 0.0,
        ..linear_params()
    };
    let year_s = 3.155_76e7;
    let (q, q1) = (340.0, 100.0);
    let forcing_w_m2: [f64; MONTHS] = core::array::from_fn(|k| {
        let (a, b) = (k as f64 / 12.0, (k + 1) as f64 / 12.0);
        q + q1 * ((2.0 * PI * b).sin() - (2.0 * PI * a).sin()) / (2.0 * PI / 12.0)
    });
    let insolation: [Vec<f64>; MONTHS] = core::array::from_fn(|k| vec![forcing_w_m2[k]; n]);
    for (name, height, capacity, a) in [
        ("land", 10.0, params.land_heat_capacity_j_m2_k, 0.363),
        ("ocean", -10.0, params.ocean_heat_capacity_j_m2_k, 0.263),
    ] {
        let model = EnergyBalance::new(
            &params,
            &grid,
            &vec![height; n],
            0.0,
            year_s,
            &reference_zenith(n),
        );
        let t = model.periodic_state_with(&insolation, true, 1e-9, 400);
        assert!(t.converged, "{name}: {} years, {}", t.years, t.change_k);
        let model_means: [f64; MONTHS] = core::array::from_fn(|k| t.sea_level_k[k][0]);
        // Every cell alike, to the solver's tolerance: 10⁻¹⁰ of the
        // right-hand side, about 3e-8 K a sub-step, which the ocean
        // remembers for years (measured: 1.7e-7 K).
        for month in &t.sea_level_k {
            for &v in month {
                assert_near(v, month[0], 1e-6, "a uniform state");
            }
        }
        let net: [f64; MONTHS] = core::array::from_fn(|k| {
            forcing_w_m2[k] * (1.0 - a) - params.olr_at_freezing_w_m2 + 2.09 * 273.15
        });
        let exact = exact_monthly_means(&net, 2.09, capacity, year_s / 12.0);
        let (amp, phase) = annual_harmonic(&model_means);
        let (amp_exact, phase_exact) = annual_harmonic(&exact);
        let ratio = amp / amp_exact;
        let shift_days = (phase - phase_exact) / (2.0 * PI) * 365.25;
        let mean = model_means.iter().sum::<f64>() / 12.0;
        let mean_exact = exact.iter().sum::<f64>() / 12.0;
        println!(
            "{name}: amplitude {amp:.4} K against {amp_exact:.4} K (ratio {ratio:.4}), \
             phase {shift_days:+.3} days, mean {mean:.6} against {mean_exact:.6}, {} years",
            t.years
        );
        assert!((ratio - 1.0).abs() <= 0.04, "{name}: {ratio}");
        assert!(shift_days.abs() <= 3.0, "{name}: {shift_days}");
        assert_near(mean, mean_exact, 1e-6, "the annual mean");
    }
}

// ---------------------------------------------------------------------------
// Conservation, convergence and the periodic state.

#[test]
fn energy_is_conserved_in_every_substep() {
    // A year of sub-steps on Earth's world of 10,000 cells from the warm
    // start: the heat stored equals the sunlight absorbed less the
    // radiation emitted, the diffusion moving heat without making it, to
    // within 10⁻⁵ W/m² (the solver's tolerance of 10⁻¹⁰ of the right-hand
    // side, whose largest term is the ocean's C T / Δt ≈ 1.4 × 10⁵ W/m²).
    // Since ticket M4-11 the storage is that of the enthalpy, the latent
    // heat of the sea ice included: the year freezes and melts the polar
    // seas, so sub-steps take more than one Newton iteration, and each
    // settles (its cells end in the pieces they were solved in).
    // Since ticket M4-28 the diffusion of dark cells under snow and ice is
    // decoupled in most sub-steps (the matrix of each made again), and
    // still moves heat without making it.
    let run = earth_10k();
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let mut t = run.model.warm_start(&insolation);
    let mut worst = 0.0_f64;
    let (mut most, mut iterated, mut decoupled) = (0, 0, 0);
    for (k, month) in insolation.iter().enumerate() {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let albedos = run.model.albedos(k, &t);
            let absorbed: Vec<f64> = (0..t.len())
                .map(|i| month[i] * (1.0 - albedos[i]))
                .collect();
            decoupled += usize::from(run.model.inversion_factors(&t, &absorbed).is_some());
            let budget = run.model.substep(k, &mut t, month);
            assert!(budget.solve.converged() && budget.settled, "{budget:?}");
            let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
            worst = worst.max(imbalance.abs());
            most = most.max(budget.iterations);
            iterated += usize::from(budget.iterations > 1);
        }
    }
    println!(
        "largest imbalance {worst:.2e} W/m²; {iterated} sub-steps iterated, at most {most} \
         iterations; {decoupled} decoupled"
    );
    assert!(worst <= 1e-5, "{worst}");
    assert!(iterated > 0);
    assert!(decoupled > YEAR_SUBSTEPS / 2, "{decoupled}");
}

// ---------------------------------------------------------------------------
// Sea ice (ticket M4-11).

/// Earth's enthalpy of an ocean cell by hand (tickets M4-11 and M4-28):
/// `C_air` = 101,325 × 1004 / 9.80665, `C_ocean` = `C_air` + 1025 × 3990
/// × 75, `C_ice` = `C_air` + 3.79 × 10⁸ / 1.8 K, and the enthalpy (J/m², 0
/// at 273.15 K) with these slopes from 273.15 K up, from 271.35 K to
/// 273.15 K and below 271.35 K; with the three slopes.
fn hand_enthalpy() -> (impl Fn(f64) -> f64, [f64; 3]) {
    let air = 101_325.0 * 1004.0 / 9.806_65;
    let ocean = air + 1025.0 * 3990.0 * 75.0;
    let ice = air + 3.79e8 / 1.8;
    let enthalpy = move |t: f64| {
        if t >= 273.15 {
            ocean * (t - 273.15)
        } else if t >= 271.35 {
            -ice * (273.15 - t)
        } else {
            -ice * 1.8 - air * (271.35 - t)
        }
    };
    (enthalpy, [air, ice, ocean])
}

#[test]
fn the_ocean_enthalpy_is_continuous_and_convex() {
    // Ticket M4-11, criterion 2, with the sea's ramp of ticket M4-28 (from
    // the freezing point of sea water, 271.35 K). Earth's `C_ice` =
    // 10,373,603.63 + 3.79 × 10⁸ / 1.8 = 220,929,159.18 J m⁻² K⁻¹ (with
    // the ramp of 10 K of ticket M4-11 it was NMS83's 9.2 × 5.25 × 10⁶);
    // the latent heat 3.79 × 10⁸ J/m² is that of 3.79 × 10⁸ / (917 ×
    // 3.34 × 10⁵) = 1.237 m of ice. The enthalpy is the hand formula,
    // continuous at both kinks and convex: `C_air < C_ice < C_ocean`.
    let p = EnergyBalanceParams::earth();
    let (enthalpy, [air, ice, ocean]) = hand_enthalpy();
    assert_same(p.sea_ice_latent_heat_j_m2, 3.79e8, "L_ice");
    assert_near(
        p.sea_ice_heat_capacity_j_m2_k(),
        220_929_159.18,
        0.01,
        "C_ice",
    );
    assert_near(3.79e8 / (917.0 * 3.34e5), 1.237, 1e-3, "metres of ice");
    assert!(air < ice && ice < ocean);
    for t in [
        200.0, 250.0, 263.15, 268.0, 271.3, 271.35, 271.4, 272.0, 273.1, 273.15, 275.0, 300.0,
    ] {
        assert_near(
            p.ocean_enthalpy_j_m2(t),
            enthalpy(t),
            1e-6 * ocean,
            &format!("H({t})"),
        );
    }
    assert_same(p.ocean_enthalpy_j_m2(273.15), 0.0, "H(T_m)");
    for (t, c) in [
        (250.0, air),
        (270.0, air),
        (271.35, ice),
        (272.5, ice),
        (273.15, ocean),
        (290.0, ocean),
    ] {
        assert_near(
            p.ocean_heat_capacity_at_j_m2_k(t),
            c,
            1e-12 * c,
            &format!("C({t})"),
        );
    }
    // Continuous: a nanokelvin either side of each kink.
    for kink in [271.35, 273.15] {
        let below = p.ocean_enthalpy_j_m2(kink - 1e-9);
        let above = p.ocean_enthalpy_j_m2(kink + 1e-9);
        assert!(
            (above - below).abs() <= 2e-9 * ocean + 1e-6,
            "{kink}: {below} {above}"
        );
    }
}

/// The backward-Euler step of an ocean cell alone, without diffusion, by
/// hand (ticket M4-11): `H(T') + Δt B T' = H(T) + Δt F` with `H` of
/// [`hand_enthalpy`], `F = Q (1 − α) − A + B T₀`. The left side rises
/// strictly with `T'` and is linear on each piece, so `T'` lies in the
/// piece whose linear solution falls inside it.
fn cell_alone_step(t: f64, forcing_w_m2: f64, b: f64, dt: f64) -> f64 {
    let (enthalpy, [air, ice, ocean]) = hand_enthalpy();
    let right = enthalpy(t) + dt * forcing_w_m2;
    // Each piece: H(x) = c x + h on it, with h from a point of the piece.
    for (c, at, lo, hi) in [
        (ocean, 280.0, 273.15, f64::INFINITY),
        (ice, 272.0, 271.35, 273.15),
        (air, 250.0, f64::NEG_INFINITY, 271.35),
    ] {
        let h = enthalpy(at) - c * at;
        let x = (right - h) / (c + dt * b);
        if x >= lo && x < hi {
            return x;
        }
    }
    unreachable!("the step has a solution in one piece");
}

#[test]
fn a_cell_alone_freezes_and_melts_with_its_latent_heat() {
    // Ticket M4-11, criterion 2: an all-ocean planet without diffusion
    // (every cell alone, D = 0) and without the zenith angle term of the
    // albedo, dark for six months and lit by 900 W/m² for six, from 280 K:
    // each sub-step of each cell is the backward-Euler step of the hand
    // enthalpy (within 10⁻⁶ K), the albedo at the start of the sub-step
    // (the ramp from 0.263 at 273.15 K to 0.6 at 271.35 K since ticket
    // M4-28; the inversion's decoupling acts on no diffusion), and the budget
    // closes in every sub-step within 10⁻⁶ W/m²: the year freezes the sea
    // through the ramp, where it gives up its latent heat, cools to the
    // dark's balance under full ice, and melts again in the light.
    let grid = SphereGrid::fibonacci(200, 1).expect("grid");
    let n = grid.len();
    let params = EnergyBalanceParams {
        albedo_zenith_slope: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let year_s = 3.155_76e7;
    let model = EnergyBalance::new(
        &params,
        &grid,
        &vec![-10.0; n],
        0.0,
        year_s,
        &reference_zenith(n),
    );
    let (a, b) = (params.olr_at_freezing_w_m2, params.olr_slope_w_m2_k);
    let dt = model.substep_s();
    let mut t = vec![280.0; n];
    let mut expected = 280.0;
    let (mut coldest, mut warmest, mut worst, mut most) = (f64::MAX, f64::MIN, 0.0_f64, 0);
    for year in 0..2 {
        for k in 0..MONTHS {
            let q = if k < 6 { 0.0 } else { 900.0 };
            for _ in 0..SUBSTEPS_PER_MONTH {
                let f = params.ice_fraction(true, expected);
                let albedo = (1.0 - f) * 0.263 + f * 0.6;
                let forcing = q * (1.0 - albedo) - a + b * ZERO_CELSIUS_K;
                expected = cell_alone_step(expected, forcing, b, dt);
                let budget = model.substep(k, &mut t, &vec![q; n]);
                assert!(budget.settled && budget.solve.converged(), "{budget:?}");
                let imbalance = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
                worst = worst.max(imbalance.abs());
                most = most.max(budget.iterations);
                let off = t.iter().fold(0.0_f64, |m, &v| m.max((v - expected).abs()));
                assert!(
                    off <= 1e-6,
                    "year {year}, month {k}: {off:e} K from {expected}"
                );
                coldest = coldest.min(expected);
                warmest = warmest.max(expected);
            }
        }
    }
    println!(
        "from {coldest:.2} to {warmest:.2} K; largest imbalance {worst:e} W/m²; at most {most} \
         iterations a sub-step"
    );
    assert!(coldest < 271.35 && warmest > 273.15);
    assert!(worst <= 1e-6, "{worst}");
    assert!(most > 1);
}

#[test]
fn a_planet_without_sea_ice_is_solved_as_before() {
    // Ticket M4-11: where no ocean cell lies below `T_m`, every sub-step
    // takes one solve of the system of ticket M4-02 (`C` of open water and
    // land in the matrix of the model's multigrid, `a (C T / Δt + Q (1 −
    // α) − A + B T₀)` on the right), bit for bit: Earth's world on 2,000
    // cells with the thresholds of the ice far below its temperatures, a
    // year from the warm start.
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let warm = EnergyBalanceParams {
        melting_temperature_k: 20.0,
        frozen_temperature_k: 10.0,
        sea_water_freezing_temperature_k: 15.0,
        ..EnergyBalanceParams::earth()
    };
    let model = EnergyBalance::new(
        &warm,
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let (a, b) = (warm.olr_at_freezing_w_m2, warm.olr_slope_w_m2_k);
    let dt = model.substep_s();
    let n = model.len();
    let mut t = model.warm_start(&insolation);
    for (k, month) in insolation.iter().enumerate() {
        for _ in 0..SUBSTEPS_PER_MONTH {
            let albedos = model.albedos(k, &t);
            let rhs: Vec<f64> = (0..n)
                .map(|i| {
                    let c = model.heat_capacity_j_m2_k()[i];
                    let q = month[i] * (1.0 - albedos[i]);
                    model.areas_sr()[i] * (c * t[i] / dt + q - a + b * ZERO_CELSIUS_K)
                })
                .collect();
            let mut by_hand = t.clone();
            multigrid::conjugate_gradient(
                model.step_multigrid().matrix(),
                model.step_multigrid(),
                &rhs,
                SOLVER_TOLERANCE,
                SOLVER_MAX_ITERATIONS,
                &mut by_hand,
            );
            let budget = model.substep(k, &mut t, month);
            assert_eq!((budget.iterations, budget.settled), (1, true));
            assert!(
                t.iter()
                    .zip(&by_hand)
                    .all(|(x, y)| x.to_bits() == y.to_bits())
            );
        }
    }
}

#[test]
fn the_shares_take_each_cell_s_own_ramp_and_emission() {
    // Ticket M4-28 (review), hand values of `inversion_factors` on the
    // octahedron with Earth's parameters (A = 202.8 W/m², B = 2.09,
    // g = 0.5): a land cell 2,000 m above the sea at a sea-level
    // temperature of 280 K has its surface at 267 K, under snow over
    // (273.15 − 267) / 10 = 0.615 of it (land's ramp), and emits
    // E = 202.8 + 2.09 × 6.85 = 217.1165 W/m² (at its sea-level
    // temperature); absorbing 100 W/m², w = 1 − 100 / 217.1165 and
    // g = 1 − 0.5 × 0.615 w. An ocean cell at 272.25 K is half under ice
    // (the sea's ramp to 271.35 K; land's would give 0.09) and emits
    // 202.8 − 2.09 × 0.9 = 200.919 W/m²; absorbing 50 W/m²,
    // g = 1 − 0.5 × 0.5 (1 − 50 / 200.919). The others, at 300 K, keep
    // their whole transport.
    let grid = SphereGrid::octahedron();
    let heights = [2000.0, -10.0, -10.0, 0.5, 0.5, 0.5];
    let p = EnergyBalanceParams::earth();
    let model = EnergyBalance::new(&p, &grid, &heights, 0.0, 3.0e7, &reference_zenith(6));
    let sea = [280.0, 272.25, 300.0, 300.0, 300.0, 300.0];
    let absorbed = [100.0, 50.0, 0.0, 0.0, 0.0, 0.0];
    let g = model
        .inversion_factors(&sea, &absorbed)
        .expect("two cells take a share");
    assert_same(p.olr_at_freezing_w_m2, 202.8, "A");
    let land = 1.0 - 0.5 * ((273.15 - 267.0) / 10.0) * (1.0 - 100.0 / 217.1165);
    let ocean = 1.0 - 0.5 * 0.5 * (1.0 - 50.0 / 200.919);
    assert_near(g[0], land, 1e-12, "land at 2,000 m");
    assert_near(g[1], ocean, 1e-12, "the sea at 272.25 K");
    for (k, &x) in g.iter().enumerate().skip(2) {
        assert_eq!(x.to_bits(), 1.0_f64.to_bits(), "cell {k}");
    }
    // Without snow or ice in the dark: none.
    assert!(model.inversion_factors(&[300.0; 6], &[0.0; 6]).is_none());
}

#[test]
fn a_substep_decouples_dark_snow_and_ice() {
    // Ticket M4-28: Earth's world of 2,000 cells all land (the sea level
    // far below it, so that no sea ice iterates the step, and no lapse
    // rate, so that its surface is at its sea-level temperature), a
    // sub-step of January from the warm start. By hand, from the grid's
    // weights and the formula of the module documentation: each cell's
    // share g_i = 1 − (1 − 0.5) f_i w_i, with f_i its snow cover at its
    // surface temperature (NCC81's ramp from 273.15 to 263.15 K) and
    // w_i = clamp(1 − S_i / E_i, 0, 1) for its absorbed sunlight S_i and
    // emission E_i = A + B (T_i − T₀) at the sub-step's start; and the
    // residual of a_i (C/Δt + B) T'_i + D Σ_j w_ij h_ij (T'_i − T'_j) =
    // a_i (C T_i / Δt + S_i − A + B T₀) with h_ij the harmonic mean of
    // g_i and g_j: within 10⁻⁹ of the right-hand side's norm (the solver
    // stops at 10⁻¹⁰), while the same T' leaves a residual 10⁴ times
    // larger in the equation without the decoupling, so the step solved
    // the decoupled one. Some cells are dark and snowy, others are not.
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let p = EnergyBalanceParams {
        lapse_rate_k_m: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let model = EnergyBalance::new(
        &p,
        &world.grid,
        heights,
        -20_000.0,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    assert!(model.ocean().iter().all(|&o| !o));
    let insolation = monthly_insolation(&params, &world.grid);
    let n = model.len();
    let start = model.warm_start(&insolation);
    let (a, b, d) = (
        p.olr_at_freezing_w_m2,
        p.olr_slope_w_m2_k,
        p.diffusion_w_m2_k,
    );
    let dt = model.substep_s();
    let c = p.land_heat_capacity_j_m2_k;
    let albedos = model.albedos(0, &start);
    let mut g = vec![0.0; n];
    let mut rhs = vec![0.0; n];
    for i in 0..n {
        let cover = ((273.15 - start[i]) / 10.0).clamp(0.0, 1.0);
        let absorbed = insolation[0][i] * (1.0 - albedos[i]);
        let emitted = a + b * (start[i] - 273.15);
        let w = if emitted > 0.0 {
            (1.0 - absorbed / emitted).clamp(0.0, 1.0)
        } else {
            0.0
        };
        g[i] = 1.0 - 0.5 * cover * w;
        rhs[i] = world.grid.area_sr(i as u32) * (c * start[i] / dt + absorbed - a + b * 273.15);
    }
    let dark = g.iter().filter(|&&x| x < 0.75).count();
    let whole = g.iter().filter(|&&x| x >= 1.0).count();
    assert!(dark > 10 && whole > n / 4, "{dark} dark, {whole} whole");
    let mut t = start.clone();
    let budget = model.substep(0, &mut t, &insolation[0]);
    assert!(budget.solve.converged() && budget.settled);
    let residual = |decoupled: bool| -> f64 {
        let mut sum = 0.0;
        for i in 0..n as u32 {
            let k = i as usize;
            let mut r = world.grid.area_sr(i) * (c / dt + b) * t[k] - rhs[k];
            for (s, &j) in world.grid.neighbors(i).iter().enumerate() {
                let j = j as usize;
                let w = world.grid.edge_lengths_rad(i)[s] / world.grid.centre_distances_rad(i)[s];
                let h = if decoupled {
                    2.0 * g[k] * g[j] / (g[k] + g[j])
                } else {
                    1.0
                };
                r += d * w * h * (t[k] - t[j]);
            }
            sum += r * r;
        }
        sum.sqrt()
    };
    let norm = rhs.iter().map(|x| x * x).sum::<f64>().sqrt();
    let (with, without) = (residual(true) / norm, residual(false) / norm);
    println!(
        "{dark} dark cells, {whole} whole; relative residual {with:.2e}, without {without:.2e}"
    );
    assert!(with <= 1e-9, "{with:e}");
    assert!(without >= 1e4 * with.max(1e-12), "{without:e}");
}

#[test]
fn the_year_before_predicts_the_sub_step() {
    // Ticket M4-30, by hand: with the year before's starts T'_s of a
    // month's sub-steps and the next month's in the record, the end of
    // sub-step s from its start T is predicted as T + (T'_{s+1} − T'_s);
    // nothing without both (the record of the year's last month, an empty
    // record, the first year's empty starts).
    let starts: Vec<Vec<f64>> = (0..2 * SUBSTEPS_PER_MONTH)
        .map(|s| {
            let s = s as f64;
            vec![270.0 + s, 271.5 - 0.25 * s, 290.0 + 0.125 * s * s]
        })
        .collect();
    let t = [272.0, 269.0, 300.0];
    for step in 0..SUBSTEPS_PER_MONTH {
        let predicted = year_before(&starts, step, &t).expect("a prediction");
        for i in 0..3 {
            let by_hand = t[i] + (starts[step + 1][i] - starts[step][i]);
            assert_same(predicted[i], by_hand, "the prediction");
        }
    }
    // The 4th sub-step of the year's last month: no next start.
    let last = &starts[SUBSTEPS_PER_MONTH..];
    assert!(year_before(last, SUBSTEPS_PER_MONTH - 1, &t).is_none());
    assert!(year_before(last, SUBSTEPS_PER_MONTH - 2, &t).is_some());
    assert!(year_before(&[], 0, &t).is_none());
    let first = vec![Vec::new(); 2 * SUBSTEPS_PER_MONTH];
    assert!(year_before(&first, 0, &t).is_none());
    let mut half = starts.clone();
    half[2].clear();
    assert!(year_before(&half, 1, &t).is_none());
    assert!(year_before(&half, 2, &t).is_none());
    assert!(year_before(&half, 0, &t).is_some());
}

#[test]
fn the_months_take_the_year_before_s_prediction() {
    // Ticket M4-30: Earth's world of 10,000 cells, a year from the warm
    // start recorded by the months, then the next year's sub-steps along
    // the months' path (the month's hierarchy under ice or the winter
    // inversion kept, each Newton iteration started from the year before's
    // prediction where it exists, else from the month's extrapolation)
    // against each sub-step solved afresh from the same start: within
    // 10⁻⁵ K (the solves stop at a relative residual of 10⁻¹⁰), every one
    // converged and settled and its budget closing to 10⁻⁵ W/m²
    // (`energy_is_conserved_in_every_substep`). The path is the months'
    // own: `month_recording` with the same record gives the same months
    // and end, bit for bit. All but the year's last sub-step are
    // predicted by the year before.
    let run = earth_10k();
    let model = &run.model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let n = model.len();
    let mut t = model.warm_start(&insolation);
    let mut record = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(k, &mut t, q, &mut record[k * SUBSTEPS_PER_MONTH..]);
    }
    let start = t.clone();
    let mut recorded = record.clone();
    let (mut worst, mut imbalance) = (0.0_f64, 0.0_f64);
    let (mut path_iterations, mut fresh_iterations, mut predicted) = (0, 0, 0);
    let mut means = Vec::new();
    for (k, q) in insolation.iter().enumerate() {
        let (mut system, mut previous): (_, Option<Vec<f64>>) = (None, None);
        let mut sum: Vec<f64> = t.iter().map(|x| 0.5 * x).collect();
        for step in 0..SUBSTEPS_PER_MONTH {
            let from_year = year_before(&record[k * SUBSTEPS_PER_MONTH..], step, &t);
            predicted += usize::from(from_year.is_some());
            let guess = from_year.or_else(|| previous.as_ref().map(|p| extrapolate(p, &t)));
            record[k * SUBSTEPS_PER_MONTH + step] = t.clone();
            previous = Some(t.clone());
            let mut fresh = t.clone();
            let alone = model.substep(k, &mut fresh, q);
            let b = model.substep_from(k, &mut t, q, (&mut system, guess.as_deref()));
            for budget in [&b, &alone] {
                assert!(budget.solve.converged() && budget.settled, "{budget:?}");
                let off = budget.storage_w_m2 - (budget.absorbed_w_m2 - budget.emitted_w_m2);
                imbalance = imbalance.max(off.abs());
            }
            path_iterations += b.iterations;
            fresh_iterations += alone.iterations;
            for i in 0..n {
                worst = worst.max((t[i] - fresh[i]).abs());
            }
            let weight = if step + 1 == SUBSTEPS_PER_MONTH {
                0.5
            } else {
                1.0
            };
            for (s, &x) in sum.iter_mut().zip(t.iter()) {
                *s += weight * x;
            }
        }
        means.push(
            sum.iter()
                .map(|s| s / SUBSTEPS_PER_MONTH as f64)
                .collect::<Vec<f64>>(),
        );
    }
    println!(
        "{predicted} sub-steps predicted by the year before; within {worst:.2e} K of the \
         sub-steps solved afresh, budgets within {imbalance:.2e} W/m², {path_iterations} \
         Newton iterations against {fresh_iterations}"
    );
    assert_eq!(predicted, YEAR_SUBSTEPS - 1);
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(imbalance <= 1e-5, "{imbalance:e}");
    let mut u = start;
    for (k, q) in insolation.iter().enumerate() {
        let mean = model.month_recording(k, &mut u, q, &mut recorded[k * SUBSTEPS_PER_MONTH..]);
        for (a, b) in mean.iter().zip(&means[k]) {
            assert_same(*a, *b, "the month's mean");
        }
    }
    for (a, b) in u.iter().zip(&t) {
        assert_same(*a, *b, "the year's end");
    }
    for (a, b) in recorded.iter().flatten().zip(record.iter().flatten()) {
        assert_same(*a, *b, "the sub-step's start");
    }
}

#[test]
fn without_held_takes_the_held_cells_out() {
    // Ticket M4-11, by hand: the 3 × 3 matrix [[4, −1, −2], [−1, 5, −3],
    // [−2, −3, 6]] with cell 1 held keeps every diagonal entry and drops
    // the entries of row 1 and column 1: [[4, 0, −2], [0, 5, 0],
    // [−2, 0, 6]], still symmetric.
    let matrix = SparseMatrix::from_rows(
        vec![4.0, 5.0, 6.0],
        &[
            vec![(1, -1.0), (2, -2.0)],
            vec![(0, -1.0), (2, -3.0)],
            vec![(0, -2.0), (1, -3.0)],
        ],
    );
    let held = without_held(&matrix, &[false, true, false]);
    assert_eq!(held.diagonal(), &[4.0, 5.0, 6.0]);
    assert_eq!(held.row(0), (&[2_u32][..], &[-2.0][..]));
    assert_eq!(held.row(1), (&[][..], &[][..]));
    assert_eq!(held.row(2), (&[0_u32][..], &[-2.0][..]));
}

#[test]
fn the_step_holds_the_cells_whose_year_freezes() {
    // Ticket M4-11: the balance step holds the ocean cells whose sea
    // freezes over in the year (a sub-step's start or the year's end below
    // T_f = 263.15 K, deep under full ice since the sea's ramp of ticket
    // M4-28 ends at 271.35 K), whose seasonal cycle depends on its temperature (the
    // heat capacity of each piece of the enthalpy), so that shifting it is
    // not the cell's next year: Earth's world of 10,000 cells, a year from
    // the warm start and its step. The held cells are those by hand, the
    // polar seas, and keep the year's end bit for bit; the others move with
    // the step.
    let run = earth_10k();
    let model = &run.model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let n = model.len();
    let start = model.warm_start(&insolation);
    let mut t = start.clone();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let end = t.clone();
    let by_hand: Vec<bool> = (0..n)
        .map(|i| model.ocean()[i] && (end[i] < 263.15 || substeps.iter().any(|s| s[i] < 263.15)))
        .collect();
    assert_eq!(model.held_by_ice(&end, &substeps), by_hand);
    let held = by_hand.iter().filter(|&&h| h).count();
    let ocean = model.ocean().iter().filter(|&&o| o).count();
    let annual = model.annual_multigrid();
    let solves = model.balance(&annual, &start, &mut t, &substeps, &insolation);
    let moved = (0..n)
        .filter(|&i| !by_hand[i] && t[i].to_bits() != end[i].to_bits())
        .count();
    println!("{held} of {ocean} ocean cells held; {moved} others moved; {solves} solves");
    assert!(held > 0 && held < ocean);
    assert!(moved > n / 2);
    for i in 0..n {
        if by_hand[i] {
            assert_eq!(t[i].to_bits(), end[i].to_bits(), "cell {i}");
        }
    }
}

#[test]
fn the_frozen_seas_take_their_own_rows() {
    // Ticket M4-32, by hand: cells 0 and 2 of the 3 × 3 matrix of
    // `without_held_takes_the_held_cells_out` frozen, numbered 0 and 1, and
    // their rows and columns [[4, −2], [−2, 6]] (cell 1's entries, a
    // Dirichlet value, out).
    let matrix = SparseMatrix::from_rows(
        vec![4.0, 5.0, 6.0],
        &[
            vec![(1, -1.0), (2, -2.0)],
            vec![(0, -1.0), (2, -3.0)],
            vec![(0, -2.0), (1, -3.0)],
        ],
    );
    let frozen = FrozenSeas::new(&[true, false, true]);
    assert_eq!(frozen.len(), 2);
    assert_eq!(frozen.cells(), &[0, 2]);
    assert_eq!(
        (frozen.local(0), frozen.local(1), frozen.local(2)),
        (Some(0), None, Some(1))
    );
    assert_eq!(gather(&frozen, &[270.0, 280.0, 260.0]), vec![270.0, 260.0]);
    let rows = frozen.rows_of(&matrix);
    assert_eq!(rows.diagonal(), &[4.0, 6.0]);
    assert_eq!(rows.row(0), (&[1_u32][..], &[-2.0][..]));
    assert_eq!(rows.row(1), (&[0_u32][..], &[-2.0][..]));
    assert!(FrozenSeas::new(&[false, false]).is_empty());
}

/// The values of the frozen seas `frozen` among `values` (one per cell), in
/// their order.
fn gather(frozen: &FrozenSeas, values: &[f64]) -> Vec<f64> {
    frozen.cells().iter().map(|&i| values[i]).collect()
}

/// Earth's world of 2,000 cells (seed 1) with Earth's energy balance, and
/// its insolation.
fn earth_2k() -> (World, EnergyBalance, [Vec<f64>; MONTHS]) {
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    (world, model, insolation)
}

#[test]
fn a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas() {
    // Ticket M4-32: with the other cells at the start and the end that the
    // whole sub-step gives them, the frozen sub-step is the whole sub-step's
    // system restricted to the frozen seas' rows, so its solution is the
    // whole sub-step's there. Earth's world of 2,000 cells, three months
    // from the warm start, then the first sub-step of April (the northern
    // sea melting, the southern freezing; the winter inversion over the
    // dark southern ice): the frozen seas are every ocean cell below T_m at
    // the start (under the ramp or full ice), some of them changing their
    // piece in the sub-step. Within 10⁻⁶ K (both solves to 10⁻¹⁰ of their
    // right-hand sides), from the start's pieces and from a guess, the same
    // pieces settled; the reference is the model's own sub-step.
    let (_, model, insolation) = earth_2k();
    let p = *model.params();
    let n = model.len();
    let mut state = model.warm_start(&insolation);
    for (k, month) in insolation.iter().enumerate().take(3) {
        model.month(k, &mut state, month);
    }
    let month = 3;
    let mask: Vec<bool> = (0..n)
        .map(|i| model.ocean()[i] && state[i] < p.melting_temperature_k)
        .collect();
    let frozen = FrozenSeas::new(&mask);
    let mut whole = state.clone();
    let budget = model.substep(month, &mut whole, &insolation[month]);
    assert!(budget.settled && budget.solve.converged());
    let decoupled = frozen
        .cells()
        .iter()
        .filter(|&&i| model.cell_share(month, i, state[i], insolation[month][i]) < 1.0)
        .count();
    let crossed = frozen
        .cells()
        .iter()
        .filter(|&&i| p.ocean_piece(state[i]) != p.ocean_piece(whole[i]))
        .count();
    let moved = frozen
        .cells()
        .iter()
        .map(|&i| (whole[i] - state[i]).abs())
        .fold(0.0_f64, f64::max);
    println!(
        "{} frozen seas, {decoupled} under the inversion, {crossed} changing their piece; the \
         sub-step moves them by up to {moved:.2} K",
        frozen.len()
    );
    assert!(frozen.len() > 50 && decoupled > 10 && crossed > 0 && moved > 1.0);
    let hierarchy = model.frozen_hierarchy(&frozen);
    let expected = gather(&frozen, &whole);
    let wrong_guess: Vec<f64> = gather(&frozen, &state).iter().map(|t| t - 3.0).collect();
    for guess in [
        None,
        Some(expected.as_slice()),
        Some(wrong_guess.as_slice()),
    ] {
        let mut values = gather(&frozen, &state);
        let (iterations, settled) = model.frozen_substep(
            &frozen,
            (&hierarchy, &mut None),
            FrozenStep {
                month,
                insolation_w_m2: &insolation[month],
                around_k: (&state, &whole),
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
        assert!(difference <= 1e-6, "{difference:e}");
        for (l, &v) in values.iter().enumerate() {
            assert_eq!(
                p.ocean_piece(v),
                p.ocean_piece(expected[l]),
                "frozen sea {l}"
            );
        }
    }
}

#[test]
fn the_other_cells_answer_the_frozen_seas() {
    // Ticket M4-32: after the frozen seas' annual means change by Δh (here
    // 1 K at the seas under full ice, below T_fz = 271.35 K, in a year from
    // the warm start on Earth's world of 2,000 cells, which those of
    // `frozen_seas` are by hand, 0 elsewhere), the other cells' shift δ' closes
    // their annual balance against them, K_oo δ' + K_oh Δh = 0 with K =
    // B a + D L: the residual of the other cells' rows within 10⁻⁵ of
    // ‖K_oh Δh‖ (the solve to 10⁻⁶), δ' = 0 at the frozen seas, and δ' ≥ 0
    // (the inverse of the M-matrix K_oo has no negative entry), positive at
    // every neighbour of a frozen sea.
    let (world, model, insolation) = earth_2k();
    let n = model.len();
    let mut t = model.warm_start(&insolation);
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let mask = model.frozen_seas(&t, &substeps);
    let by_hand: Vec<bool> = (0..n)
        .map(|i| model.ocean()[i] && (t[i] < 271.35 || substeps.iter().any(|s| s[i] < 271.35)))
        .collect();
    assert_eq!(mask, by_hand);
    let held = model.held_by_ice(&t, &substeps);
    assert!(
        (0..n).all(|i| !held[i] || mask[i]),
        "the held seas are frozen"
    );
    let count = mask.iter().filter(|&&f| f).count();
    let held_count = held.iter().filter(|&&h| h).count();
    assert!(
        count > held_count && held_count > 20 && count < n / 4,
        "{count} frozen, {held_count} held"
    );
    let change: Vec<f64> = mask.iter().map(|&h| if h { 1.0 } else { 0.0 }).collect();
    let annual = model.annual_multigrid();
    let others = without_held(annual.matrix(), &mask);
    let answer = frozen_answer(&model, (&others, &annual), &mask, &change);
    let matrix = annual.matrix();
    let (mut with, mut coupled) = (vec![0.0; n], vec![0.0; n]);
    let total: Vec<f64> = (0..n).map(|i| answer[i] + change[i]).collect();
    matrix.apply(&total, &mut with);
    matrix.apply(&change, &mut coupled);
    let (mut residual, mut norm) = (0.0, 0.0);
    for i in (0..n).filter(|&i| !mask[i]) {
        residual += with[i] * with[i];
        norm += coupled[i] * coupled[i];
    }
    let relative = (residual / norm).sqrt();
    let next_to_frozen: Vec<usize> = (0..n)
        .filter(|&i| {
            !mask[i]
                && world
                    .grid
                    .neighbors(i as u32)
                    .iter()
                    .any(|&j| mask[j as usize])
        })
        .collect();
    let smallest = next_to_frozen
        .iter()
        .map(|&i| answer[i])
        .fold(f64::INFINITY, f64::min);
    println!(
        "{count} frozen seas ({held_count} held); relative residual {relative:.2e}; the answer next to them at least \
         {smallest:.3} K"
    );
    assert!(relative <= 1e-5, "{relative:e}");
    for i in 0..n {
        if mask[i] {
            assert_same(answer[i], 0.0, "the answer at a frozen sea");
        } else {
            assert!(answer[i] >= -1e-9, "cell {i}: {}", answer[i]);
        }
    }
    assert!(smallest > 0.0);
}

/// The annual mean of each frozen sea of the cycle `cycle` (the starts of
/// the year's sub-steps and its end, one value per frozen sea each): the
/// trapezoid of the sub-steps.
fn annual_mean_of(cycle: &[Vec<f64>], l: usize) -> f64 {
    let mut sum = 0.0;
    for s in 0..YEAR_SUBSTEPS {
        sum += 0.5 * (cycle[s][l] + cycle[s + 1][l]);
    }
    sum / YEAR_SUBSTEPS as f64
}

#[test]
fn partial_years_run_the_frozen_seas_and_the_others_answer() {
    // Ticket M4-32 (review): from a state far from periodic (Earth's world
    // of 2,000 cells, a year from the warm start and its balance step), the
    // partial years by hand: the frozen seas' cycle the year's record
    // shifted by the step; each partial year the chain of the 48 frozen
    // sub-steps from the end of the one before, the other cells on the
    // record shifted by the step and the answers so far; after each the
    // frozen seas' change of annual mean from their cycle before and the
    // others' answer; the years stop at the tolerance or at PARTIAL_YEARS.
    // The next start is `run_partial_years`'s, bit for bit: the frozen seas
    // at the end of their last partial year, the others at the year's end
    // shifted by the step and the answers. And, whatever the rounds: the
    // others' shift beyond the step `x` closes their annual balance against
    // the frozen seas' whole change of annual mean `ΔH` from their stepped
    // cycle, `K_oo x + K_oh ΔH = 0`, within 10⁻⁵ of `‖K_oh ΔH‖` (each answer
    // solved to 10⁻⁶; the answers are linear in the changes). Since ticket
    // M4-34 the hand stops at the slow mode too: from the second partial
    // year on, where a change above the tolerance is parallel to the one
    // before to within PARTIAL_YEARS_COSINE (0.999, its cosine from the
    // hand's own sums) and at least PARTIAL_YEARS_RATIO (0.9) of it, the
    // partial years left are taken at once along it, the frozen seas'
    // cycle moved on by F times its change and the others' shift by F
    // times the answer, F = Σ_{k=1}^{K} min(λ, 1)^k by hand, and the years
    // stop; on this world the slow mode comes before PARTIAL_YEARS (the
    // prototype: the fifth, cosine 0.9990, ratio 0.977).
    let (_, model, insolation) = earth_2k();
    let n = model.len();
    let annual = model.annual_multigrid();
    let start = model.warm_start(&insolation);
    let mut t = start.clone();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let end = t.clone();
    model.balance(&annual, &start, &mut t, &substeps, &insolation);
    let stepped = t;
    let mut next = stepped.clone();
    let years = run_partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut next,
        &insolation,
        &mut PartialYearsHistory::new(),
    );
    // By hand.
    let mask = model.frozen_seas(&end, &substeps);
    let frozen = FrozenSeas::new(&mask);
    let m = frozen.len();
    let hierarchy = model.frozen_hierarchy(&frozen);
    let others = without_held(annual.matrix(), &mask);
    let record = |s: usize| -> &[f64] {
        if s < YEAR_SUBSTEPS {
            &substeps[s]
        } else {
            &end
        }
    };
    let mut shift: Vec<f64> = (0..n).map(|i| stepped[i] - end[i]).collect();
    let first_cycle: Vec<Vec<f64>> = (0..=YEAR_SUBSTEPS)
        .map(|s| {
            frozen
                .cells()
                .iter()
                .map(|&i| record(s)[i] + shift[i])
                .collect()
        })
        .collect();
    let mut cycle = first_cycle.clone();
    let mut by_hand = 0;
    let mut changes = Vec::new();
    let mut last: Option<Vec<f64>> = None;
    let mut slow = None;
    while by_hand < PARTIAL_YEARS {
        by_hand += 1;
        let mut values = cycle[YEAR_SUBSTEPS].clone();
        let mut new_cycle = vec![values.clone()];
        let mut system = None;
        for s in 0..YEAR_SUBSTEPS {
            let month = s / SUBSTEPS_PER_MONTH;
            if s % SUBSTEPS_PER_MONTH == 0 {
                system = None;
            }
            let around_start: Vec<f64> = (0..n).map(|i| record(s)[i] + shift[i]).collect();
            let around_end: Vec<f64> = (0..n).map(|i| record(s + 1)[i] + shift[i]).collect();
            let guess: Vec<f64> = (0..m)
                .map(|l| values[l] + (cycle[s + 1][l] - cycle[s][l]))
                .collect();
            let (_, settled) = model.frozen_substep(
                &frozen,
                (&hierarchy, &mut system),
                FrozenStep {
                    month,
                    insolation_w_m2: &insolation[month],
                    around_k: (&around_start, &around_end),
                    guess: Some(&guess),
                },
                &mut values,
            );
            assert!(settled);
            new_cycle.push(values.clone());
        }
        let mut change = vec![0.0; n];
        let mut largest = 0.0_f64;
        for (l, &i) in frozen.cells().iter().enumerate() {
            change[i] = annual_mean_of(&new_cycle, l) - annual_mean_of(&cycle, l);
            largest = largest.max(change[i].abs());
        }
        changes.push(largest);
        // The slow mode by hand.
        let ours: Vec<f64> = frozen.cells().iter().map(|&i| change[i]).collect();
        let mut factor = None;
        if let (Some(before), true) = (&last, largest > PERIODIC_TOLERANCE_K) {
            let (mut cc, mut bb, mut cb) = (0.0, 0.0, 0.0);
            for (c, b) in ours.iter().zip(before) {
                cc += c * c;
                bb += b * b;
                cb += c * b;
            }
            let (cosine, ratio) = (cb / (cc * bb).sqrt(), cb / bb);
            if cosine >= 0.999 && ratio >= 0.9 {
                let lambda = if ratio < 1.0 { ratio } else { 1.0 };
                let (mut sum, mut power) = (0.0, 1.0);
                for _ in by_hand..PARTIAL_YEARS {
                    power *= lambda;
                    sum += power;
                }
                factor = Some(sum);
                slow = Some((by_hand, cosine, ratio, sum));
            }
        }
        if let Some(f) = factor {
            for (new, old) in new_cycle.iter_mut().zip(&cycle) {
                for (v, o) in new.iter_mut().zip(old) {
                    *v += f * (*v - o);
                }
            }
        }
        cycle = new_cycle;
        let answer = frozen_answer(&model, (&others, &annual), &mask, &change);
        let scale = 1.0 + factor.unwrap_or(0.0);
        for (s, a) in shift.iter_mut().zip(&answer) {
            *s += scale * a;
        }
        if largest <= PERIODIC_TOLERANCE_K || factor.is_some() {
            break;
        }
        last = Some(ours);
    }
    assert_eq!(years, by_hand);
    for i in 0..n {
        let expected = match frozen.local(i) {
            Some(l) => cycle[YEAR_SUBSTEPS][l],
            None => end[i] + shift[i],
        };
        assert_same(next[i], expected, "the next start");
    }
    // The others' shift beyond the step against the frozen seas' change.
    let (mut total, mut change) = (vec![0.0; n], vec![0.0; n]);
    for i in 0..n {
        match frozen.local(i) {
            Some(l) => {
                change[i] = annual_mean_of(&cycle, l) - annual_mean_of(&first_cycle, l);
                total[i] = change[i];
            }
            None => total[i] = next[i] - stepped[i],
        }
    }
    let (mut with, mut coupled) = (vec![0.0; n], vec![0.0; n]);
    annual.matrix().apply(&total, &mut with);
    annual.matrix().apply(&change, &mut coupled);
    let (mut residual, mut norm) = (0.0, 0.0);
    for i in (0..n).filter(|&i| !mask[i]) {
        residual += with[i] * with[i];
        norm += coupled[i] * coupled[i];
    }
    let relative = (residual / norm).sqrt();
    let moved = frozen
        .cells()
        .iter()
        .map(|&i| (next[i] - stepped[i]).abs())
        .fold(0.0_f64, f64::max);
    println!(
        "{m} frozen seas, {years} partial years (largest changes {changes:.2?} K; the slow \
         mode (partial year, cosine, ratio, F) {slow:?}); the frozen seas moved by up to \
         {moved:.2} K; relative residual of the others' balance {relative:.2e}"
    );
    assert!(years > 1 && moved > 0.1);
    assert!(
        slow.is_some_and(|(p, ..)| p < PARTIAL_YEARS),
        "the slow mode before PARTIAL_YEARS: {slow:?}"
    );
    assert!(relative <= 1e-5, "{relative:e}");
}

#[test]
fn partial_years_keep_a_periodic_state() {
    // Ticket M4-32: at a periodic state the frozen seas' partial year is
    // their year and the other cells' answer 0, so the partial years stop
    // after one and leave the next start where the year ends: Earth's world
    // of 2,000 cells run to 10⁻⁶ K, its last year again from its start, its
    // balance step, then the partial years: one, every cell within 10⁻⁵ K
    // of the year's end. Since ticket M4-39 (review R1-2): partial years that
    // stop at the tolerance never swing, so the history forgets them, and
    // from a history holding -d/2 (against their displacement `d` of the
    // cells and smaller, which a `d` that did not settle would swing
    // against) the next start is the same bit for bit, the history neither
    // stopped nor keeping anything.
    let (_, model, insolation) = earth_2k();
    let (state, start) = periodic_run(&model, &insolation, None, true, 1e-6, 1_000);
    assert!(state.converged);
    let annual = model.annual_multigrid();
    let mut t = start.clone();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let end = t.clone();
    model.balance(&annual, &start, &mut t, &substeps, &insolation);
    let frozen = model
        .frozen_seas(&end, &substeps)
        .iter()
        .filter(|&&h| h)
        .count();
    let stepped = t.clone();
    let mut history = PartialYearsHistory::new();
    let years = run_partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
        &mut history,
    );
    let moved = largest_difference_k(&end, &t);
    println!(
        "{} years to 10⁻⁶ K; {frozen} frozen seas, {years} partial years, the next start within \
         {moved:.2e} K of the year's end",
        state.years
    );
    assert!(frozen > 20);
    assert_eq!(years, 1);
    assert!(moved <= 1e-5, "{moved:e}");
    assert_eq!(history, PartialYearsHistory::new());
    let d: Vec<f64> = t.iter().zip(&stepped).map(|(a, b)| a - b).collect();
    assert!(d.iter().any(|v| *v != 0.0));
    let mut against = PartialYearsHistory {
        unsettled: Some(d.iter().map(|v| -0.5 * v).collect()),
        stopped: false,
    };
    let mut next = stepped;
    run_partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut next,
        &insolation,
        &mut against,
    );
    for (a, b) in next.iter().zip(&t) {
        assert_same(*a, *b, "against a settled year");
    }
    assert_eq!(against, PartialYearsHistory::new());
}

#[test]
fn partial_years_that_reach_their_slow_mode_never_swing() {
    // Ticket M4-39 (review R1-2): partial years that stop at their slow mode
    // settled, so they never swing and the history forgets them. Earth's
    // world of 2,000 cells, its first year from the warm start and its
    // balance step, whose partial years stop at their slow mode before
    // PARTIAL_YEARS (the fifth, cosine 0.9990, ratio 0.977;
    // `partial_years_run_the_frozen_seas_and_the_others_answer`, which
    // follows them by hand): from a new history they move the cells by `d`
    // and leave the history empty; from a history holding -d/2 (against `d`
    // and smaller, which a `d` that did not settle would swing against) the
    // next start is the same bit for bit, the history neither stopped nor
    // keeping anything.
    let (_, model, insolation) = earth_2k();
    let annual = model.annual_multigrid();
    let start = model.warm_start(&insolation);
    let mut t = start.clone();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let end = t.clone();
    model.balance(&annual, &start, &mut t, &substeps, &insolation);
    let stepped = t;
    let run = |history: &mut PartialYearsHistory| {
        let mut next = stepped.clone();
        let years = run_partial_years(
            &model,
            &annual,
            (&substeps, &end),
            &mut next,
            &insolation,
            history,
        );
        (years, next)
    };
    let mut new = PartialYearsHistory::new();
    let (years, kept) = run(&mut new);
    println!("{years} partial years");
    assert!(years > 1 && years < PARTIAL_YEARS, "{years}");
    assert_eq!(new, PartialYearsHistory::new());
    let d: Vec<f64> = kept.iter().zip(&stepped).map(|(a, b)| a - b).collect();
    assert!(d.iter().any(|v| v.abs() > 1e-3));
    let mut against = PartialYearsHistory {
        unsettled: Some(d.iter().map(|v| -0.5 * v).collect()),
        stopped: false,
    };
    let (_, next) = run(&mut against);
    for (a, b) in next.iter().zip(&kept) {
        assert_same(*a, *b, "against a slow mode");
    }
    assert_eq!(against, PartialYearsHistory::new());
}

#[test]
fn the_step_moves_no_snow_and_adds_no_sea_ice() {
    // Ticket M4-31: in the balance step's sunlight S(T + δ) a shift may
    // take ice from a sea but not add any. Ticket M4-51: a shift neither
    // adds snow to land nor takes any; the land keeps the snow of its own
    // sub-steps (until then both ways: f = 0.6 shifted down, 0.4 up).
    // On the octahedron with Earth's parameters and no lapse rate, the
    // year's sub-steps all at one temperature per cell, 400 W/m² in every
    // month: by hand, the ice fraction of each sub-step is that of the
    // ramps (land from 273.15 to 263.15 K, the sea from 273.15 to
    // 271.35 K), and S = (1/12) Σ_k 400 (1 − ((1 − f) α_k + f α_ice)) with
    // α_k the month's ice-free albedo of the cell. Cells: land at 268.15 K
    // (f = 0.5), a sea open at 273.65 K (f = 0), a sea in its ramp at
    // 272.25 K (f = 0.5), a sea under full ice at 270 K (f = 1), two seas
    // at 300 K. Shifted down (−1, −1, −0.45, −2 K) the land keeps f = 0.5
    // and each sea its own fraction (0, 0.5, 1: the shift would have given
    // 0.2778, 0.75 and 1); shifted up (+1, +1, +0.45, +2 K) the land keeps
    // f = 0.5 and the seas take 0, 0.25 and (273.15 − 272) / 1.8 = 0.6389.
    // S does not fall as the shift rises, from −3 to +3 K in steps of
    // 0.05 K, and the land's is the same at every shift, bit for bit.
    let grid = SphereGrid::octahedron();
    let heights = [0.5, -10.0, -10.0, -10.0, -10.0, -10.0];
    let p = EnergyBalanceParams {
        lapse_rate_k_m: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let model = EnergyBalance::new(&p, &grid, &heights, 0.0, 3.0e7, &reference_zenith(6));
    assert_eq!(model.ocean(), [false, true, true, true, true, true]);
    let temperature = [268.15, 273.65, 272.25, 270.0, 300.0, 300.0];
    let substeps = vec![temperature.to_vec(); YEAR_SUBSTEPS];
    let insolation = every_month(vec![400.0; 6]);
    let by_hand = |i: usize, f: f64| -> f64 {
        (0..MONTHS)
            .map(|k| {
                let free = model.free_albedos(k)[i];
                400.0 * (1.0 - ((1.0 - f) * free + f * p.ice_albedo))
            })
            .sum::<f64>()
            / MONTHS as f64
    };
    let up_sea = (273.15 - 272.0) / (273.15 - 271.35);
    for (shift, fractions) in [
        (
            [-1.0, -1.0, -0.45, -2.0, 0.0, 0.0],
            [0.5, 0.0, 0.5, 1.0, 0.0, 0.0],
        ),
        (
            [1.0, 1.0, 0.45, 2.0, 0.0, 0.0],
            [0.5, 0.0, 0.25, up_sea, 0.0, 0.0],
        ),
        ([0.0; 6], [0.5, 0.0, 0.5, 1.0, 0.0, 0.0]),
    ] {
        let absorbed = model.annual_absorbed_w_m2(&substeps, &temperature, &shift, &insolation);
        for i in 0..6 {
            assert_near(
                absorbed[i],
                by_hand(i, fractions[i]),
                1e-9,
                &format!("cell {i}, shift {} K", shift[i]),
            );
        }
    }
    let mut before = model.annual_absorbed_w_m2(&substeps, &temperature, &[-3.0; 6], &insolation);
    let land = before[0];
    for step in 1..=120 {
        let shift = -3.0 + 0.05 * f64::from(step);
        let absorbed =
            model.annual_absorbed_w_m2(&substeps, &temperature, &[shift; 6], &insolation);
        for i in 0..6 {
            assert!(absorbed[i] >= before[i], "cell {i} at {shift} K");
        }
        assert_same(absorbed[0], land, "the land's sunlight");
        before = absorbed;
    }
}

#[test]
fn earth_converges_to_a_periodic_state() {
    let run = earth_reference();
    let t = &run.temperature;
    println!(
        "{} cells: {} years, last change {:.2e} K",
        run.world.grid.len(),
        t.years,
        t.change_k
    );
    assert!(t.converged);
    assert!(t.change_k <= PERIODIC_TOLERANCE_K);
    assert!(t.years <= 40, "{}", t.years);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
}

#[test]
fn the_damping_halves_a_swinging_step() {
    // Ticket M4-15: cell 0 swings (its drift turns and is as large as the
    // year before), cell 1 keeps its sign, cell 2 turns but falls to a third
    // each year. The shifts are 1 K beyond the end of the year.
    let mut damping = StepDamping::new(3);
    let start = [0.0, 0.0, 0.0];
    let floor = 1.0 / 64.0;
    let mut expected = [1.0, 1.0, 1.0];
    for year in 0..10 {
        let sign = if year % 2 == 0 { 1.0 } else { -1.0 };
        let third = sign / f64::from(3_u32.pow(year));
        let end = [sign, 1.0, third];
        let mut stepped: Vec<f64> = end.iter().map(|e| e + 1.0).collect();
        damping.apply(&start, &end, &mut stepped);
        if year > 0 {
            expected[0] = if expected[0] > floor {
                0.5 * expected[0]
            } else {
                floor
            };
        }
        for i in 0..3 {
            assert_same(stepped[i] - end[i], expected[i], "the damped shift");
        }
    }
    assert_same(expected[0], floor, "the floor");
    // Cell 0 turns once more (from −1 to +1), staying at the floor, then
    // keeps its sign and doubles back to the whole shift.
    for factor in [
        floor,
        2.0 * floor,
        4.0 * floor,
        8.0 * floor,
        16.0 * floor,
        0.5,
        1.0,
        1.0,
    ] {
        let end = [1.0, 1.0, 1.0];
        let mut stepped: Vec<f64> = end.iter().map(|e| e + 1.0).collect();
        damping.apply(&start, &end, &mut stepped);
        assert_same(stepped[0] - end[0], factor, "the factor again");
    }
}

#[test]
fn a_released_damping_doubles_back() {
    // Ticket M4-56: the coupled loop, once accelerated, applies the step's
    // damping released. Cell 0 swings twice (its drift turns and is as
    // large), so its factor halves twice, to 1/4; cell 1 keeps its sign.
    // Released, the factors double back to 1 whatever the drifts, through
    // further swings, and scale the shifts (1 K beyond the end of the year);
    // a cell whose factor is 1 keeps its shift bit for bit.
    let mut damping = StepDamping::new(2);
    let start = [0.0, 0.0];
    for end in [[1.0, 1.0], [-1.0, 1.0], [1.0, 1.0]] {
        let mut stepped: Vec<f64> = end.iter().map(|e| e + 1.0).collect();
        damping.apply(&start, &end, &mut stepped);
    }
    let ends = [[-1.0, 1.0], [1.0, -1.0], [-1.0, 1.0], [1.0, 1.0]];
    for (end, factor) in ends.iter().zip([0.5, 1.0, 1.0, 1.0]) {
        let mut stepped: Vec<f64> = end.iter().map(|e| e + 1.0).collect();
        damping.apply_released(end, &mut stepped);
        assert_same(stepped[0] - end[0], factor, "the released factor");
        assert_eq!(stepped[1].to_bits(), (end[1] + 1.0).to_bits());
    }
}

/// The starts `x_k = x* + Σ_m c_m λ_mᵏ v_m` of a sequence of three cells
/// converging geometrically along the modes `(c_m, λ_m, v_m)` to `x*`.
fn geometric_start(limit: &[f64; 3], modes: &[(f64, f64, [f64; 3])], k: i32) -> Vec<f64> {
    (0..3)
        .map(|i| {
            let mut x = limit[i];
            for &(c, lambda, v) in modes {
                x += c * lambda.powi(k) * v[i];
            }
            x
        })
        .collect()
}

/// Feeds the extrapolation `e` the years `0..years` of the sequence of
/// `geometric_start` (each year from its own start, whatever the
/// extrapolation did to the one before) and returns, for each year,
/// whether it extrapolated and the start it gave the next year.
fn feed(
    e: &mut Extrapolation,
    limit: &[f64; 3],
    modes: &[(f64, f64, [f64; 3])],
    years: i32,
) -> Vec<(bool, Vec<f64>)> {
    (0..years)
        .map(|k| {
            let start = geometric_start(limit, modes, k);
            let mut next = geometric_start(limit, modes, k + 1);
            let moved = e.apply(&start, &mut next);
            (moved, next)
        })
        .collect()
}

#[test]
fn the_extrapolation_finds_the_limit_of_a_geometric_sequence() {
    // Ticket M4-29: starts `x_k = x* + c λᵏ v` (λ = 0.6): the changes
    // `Δ_k = c λᵏ (λ − 1) v` are parallel with the ratio λ, so after the
    // third change the next start becomes `x_3 + Δ_2 λ / (1 − λ)`, which is
    // `x*` (by hand: `c λ³ v + c λ² (λ − 1) v λ / (1 − λ) = 0`). The years
    // before are left alone, bit for bit.
    let limit = [280.0, 271.0, 250.0];
    let modes = [(3.0, 0.6, [1.0, -2.0, 0.5])];
    let mut e = Extrapolation::new();
    let years = feed(&mut e, &limit, &modes, 3);
    for (k, (moved, next)) in years.iter().take(2).enumerate() {
        assert!(!moved, "year {k}");
        let own = geometric_start(&limit, &modes, k as i32 + 1);
        for (a, b) in next.iter().zip(&own) {
            assert_same(*a, *b, "a start left alone");
        }
    }
    let (moved, next) = &years[2];
    assert!(moved);
    for (x, l) in next.iter().zip(&limit) {
        assert_near(*x, *l, 1e-12, "the limit");
    }
    // A fast mode beside it (10 μᵏ w, μ = 0.01, w orthogonal to v) keeps
    // the first changes apart (a cosine of 0.25, then a ratio of 0.59 after
    // 0.019): the extrapolation waits until they are parallel and steady,
    // at the fourth change (year 4), and then leaves of the fast mode its
    // start and its last change times λ / (1 − λ) = 1.5, by hand
    // `x* + 10 μ⁴ w + 1.5 × 10 μ³ (μ − 1) w`, within 2 × 10⁻⁵ K: the fast
    // mode lowers the ratio by 3.0 × 10⁻⁶, which leaves 4.8 × 10⁻⁶ K of the
    // slow mode per unit of v.
    let w = [2.0, 1.0, 0.0];
    let modes = [(3.0, 0.6, [1.0, -2.0, 0.5]), (10.0, 0.01, w)];
    let mut e = Extrapolation::new();
    let years = feed(&mut e, &limit, &modes, 6);
    let first = years
        .iter()
        .position(|(moved, _)| *moved)
        .expect("an extrapolation");
    assert_eq!(first, 3);
    let mu: f64 = 0.01;
    for i in 0..3 {
        let expected =
            limit[i] + 10.0 * mu.powi(4) * w[i] + 1.5 * 10.0 * mu.powi(3) * (mu - 1.0) * w[i];
        assert_near(
            years[first].1[i],
            expected,
            2e-5,
            "the limit beside a fast mode",
        );
    }
}

#[test]
fn the_extrapolation_refuses_what_is_not_geometric() {
    // Ticket M4-29: none of these sequences moves a start in 8 years: a
    // ratio above SLOW_EXTRAPOLATION_RATIO (0.99; until ticket M4-57, whose
    // slow mode takes a steady ratio up to 0.98, a ratio of 0.95 above
    // EXTRAPOLATION_RATIO), a negative one (alternating changes), changes
    // turning between two orthogonal directions, a ratio that does not hold
    // (0.5, 0.6, 0.7, …: steps of 0.1 against EXTRAPOLATION_STEADINESS =
    // 0.05), and no change at all.
    let limit = [280.0, 271.0, 250.0];
    let v = [1.0, -2.0, 0.5];
    for (name, lambda) in [("ratio 0.99", 0.99), ("ratio −0.5", -0.5)] {
        let mut e = Extrapolation::new();
        let years = feed(&mut e, &limit, &[(3.0, lambda, v)], 8);
        assert!(years.iter().all(|(moved, _)| !moved), "{name}");
    }
    let w = [2.0, 1.0, 0.0];
    let mut e = Extrapolation::new();
    let mut start = vec![280.0, 271.0, 250.0];
    let mut size = 1.0;
    for k in 0..8 {
        let direction = if k % 2 == 0 { v } else { w };
        let mut next: Vec<f64> = (0..3).map(|i| start[i] + size * direction[i]).collect();
        let before = next.clone();
        assert!(!e.apply(&start, &mut next), "turning, year {k}");
        assert_eq!(next, before);
        start = next;
        size *= 0.5;
    }
    let mut e = Extrapolation::new();
    let mut start = vec![280.0, 271.0, 250.0];
    let mut change = 1.0;
    for k in 0..8 {
        let mut next: Vec<f64> = (0..3).map(|i| start[i] + change * v[i]).collect();
        assert!(!e.apply(&start, &mut next), "unsteady, year {k}");
        start = next;
        change *= 0.5 + 0.1 * f64::from(k);
    }
    let mut e = Extrapolation::new();
    for k in 0..8 {
        let start = vec![280.0, 271.0, 250.0];
        let mut next = start.clone();
        assert!(!e.apply(&start, &mut next), "no change, year {k}");
        assert_eq!(next, start);
    }
    // Changes that turn by θ each year in a plane, halving: a steady ratio
    // of 0.5 cos θ, but a cosine of 0.95, below EXTRAPOLATION_COSINE (the
    // final extrapolation's 0.9 would take it).
    let (cosine, sine) = (0.95_f64, (1.0 - 0.95_f64 * 0.95).sqrt());
    let mut e = Extrapolation::new();
    let mut start = vec![280.0, 271.0, 250.0];
    let mut direction = [1.0, 0.0];
    let mut size = 1.0;
    for k in 0..8 {
        let mut next = vec![
            start[0] + size * direction[0],
            start[1] + size * direction[1],
            start[2],
        ];
        assert!(!e.apply(&start, &mut next), "a cosine of 0.95, year {k}");
        start = next;
        direction = [
            cosine * direction[0] - sine * direction[1],
            sine * direction[0] + cosine * direction[1],
        ];
        size *= 0.5;
    }
}

#[test]
fn the_extrapolation_waits_after_one() {
    // Ticket M4-29: a geometric sequence fed year after year from its own
    // starts (λ = 0.6): the first extrapolation comes at the third change
    // (year 3, counting from 1); after it the next year's change is not
    // compared and EXTRAPOLATION_WAIT_YEARS (2) pass, so the next come at
    // years 7 and 11 (by hand: after year E the changes of E + 2 to E + 4).
    let limit = [280.0, 271.0, 250.0];
    let modes = [(3.0, 0.6, [1.0, -2.0, 0.5])];
    let mut e = Extrapolation::new();
    let years = feed(&mut e, &limit, &modes, 12);
    let moved: Vec<i32> = years
        .iter()
        .enumerate()
        .filter(|(_, (m, _))| *m)
        .map(|(k, _)| k as i32 + 1)
        .collect();
    assert_eq!(moved, [3, 7, 11]);
}

#[test]
fn the_extrapolation_takes_a_slow_steady_mode() {
    // Ticket M4-57: starts `x_k = x* + c λᵏ v` with λ = 0.96, above
    // EXTRAPOLATION_RATIO (0.9) but within SLOW_EXTRAPOLATION_RATIO (0.98):
    // the changes are parallel (a cosine of 1) and their ratio steady, so
    // after the third change the next start becomes `x_3 + Δ_2 λ / (1 − λ)`
    // (a factor of 24), which is `x*` by hand as for λ = 0.6
    // (`the_extrapolation_finds_the_limit_of_a_geometric_sequence`); the
    // factor carries the rounding of the changes, so within 10⁻⁹ K. The
    // years before are left alone, and the extrapolations come at years 3,
    // 7 and 11, as the ordinary ones (`the_extrapolation_waits_after_one`).
    let limit = [280.0, 271.0, 250.0];
    let v = [1.0, -2.0, 0.5];
    let modes = [(3.0, 0.96, v)];
    let mut e = Extrapolation::new();
    let years = feed(&mut e, &limit, &modes, 3);
    for (k, (moved, next)) in years.iter().take(2).enumerate() {
        assert!(!moved, "year {k}");
        let own = geometric_start(&limit, &modes, k as i32 + 1);
        for (a, b) in next.iter().zip(&own) {
            assert_same(*a, *b, "a start left alone");
        }
    }
    let (moved, next) = &years[2];
    assert!(moved);
    for (x, l) in next.iter().zip(&limit) {
        assert_near(*x, *l, 1e-9, "the limit of the slow mode");
    }
    let mut e = Extrapolation::new();
    let moved: Vec<i32> = feed(&mut e, &limit, &modes, 12)
        .iter()
        .enumerate()
        .filter(|(_, (m, _))| *m)
        .map(|(k, _)| k as i32 + 1)
        .collect();
    assert_eq!(moved, [3, 7, 11]);
    // Steady geometric sequences on either side of SLOW_EXTRAPOLATION_RATIO
    // (0.98): a ratio of 0.975 is taken at its third change, 0.985 never
    // (review of ticket M4-57). At the bounds themselves, by the rule alone:
    // a cosine of exactly 0.9999 and a ratio of exactly 0.98 (the owner's
    // values, SLOW_EXTRAPOLATION_COSINE and SLOW_EXTRAPOLATION_RATIO) are
    // taken, the next double above 0.98, the one below 0.9999 and
    // EXTRAPOLATION_RATIO itself (the ordinary tier's) are not, nor is a
    // ratio without one the year before.
    for (lambda, extrapolated) in [(0.975, Some(2)), (0.985, None)] {
        let mut e = Extrapolation::new();
        let first = feed(&mut e, &limit, &[(3.0, lambda, v)], 8)
            .iter()
            .position(|(m, _)| *m);
        assert_eq!(first, extrapolated, "a ratio of {lambda}");
    }
    let (bound, cosine) = (0.98_f64, 0.9999_f64);
    let above = f64::from_bits(bound.to_bits() + 1);
    let below = f64::from_bits(cosine.to_bits() - 1);
    assert!(slow_mode_of_the_years(1.0, bound, Some(bound)));
    assert!(slow_mode_of_the_years(cosine, 0.95, Some(0.95)));
    assert!(!slow_mode_of_the_years(1.0, above, Some(above)));
    assert!(!slow_mode_of_the_years(below, 0.95, Some(0.95)));
    assert!(!slow_mode_of_the_years(
        1.0,
        EXTRAPOLATION_RATIO,
        Some(EXTRAPOLATION_RATIO)
    ));
    assert!(!slow_mode_of_the_years(1.0, 0.95, None));
    // A ratio that is steady within EXTRAPOLATION_STEADINESS but not within
    // SLOW_EXTRAPOLATION_STEADINESS × (1 − λ): ratios of 0.91, 0.92, …,
    // 0.98, steps of 0.01 against at most 0.0045 (at λ = 0.91).
    let mut e = Extrapolation::new();
    let mut start = vec![280.0, 271.0, 250.0];
    let mut size = 1.0;
    for k in 0..8 {
        let mut next: Vec<f64> = (0..3).map(|i| start[i] + size * v[i]).collect();
        assert!(
            !e.apply(&start, &mut next),
            "a drifting slow ratio, year {k}"
        );
        start = next;
        size *= 0.91 + 0.01 * f64::from(k);
    }
    // Changes that turn by θ each year in a plane at a steady ratio of
    // 0.96 cos θ: with a cosine of 0.9995, below SLOW_EXTRAPOLATION_COSINE
    // (0.9999), never; with 0.99995 at the third change.
    for (cosine, extrapolated) in [(0.9995_f64, None), (0.99995, Some(2))] {
        let sine = (1.0 - cosine * cosine).sqrt();
        let mut e = Extrapolation::new();
        let mut start = vec![280.0, 271.0, 250.0];
        let mut direction = [1.0, 0.0];
        let mut size = 1.0;
        let mut first = None;
        for k in 0..8 {
            let mut next = vec![
                start[0] + size * direction[0],
                start[1] + size * direction[1],
                start[2],
            ];
            if e.apply(&start, &mut next) && first.is_none() {
                first = Some(k);
            }
            start = next;
            direction = [
                cosine * direction[0] - sine * direction[1],
                sine * direction[0] + cosine * direction[1],
            ];
            size *= 0.96;
        }
        assert_eq!(first, extrapolated, "a cosine of {cosine}");
    }
}

#[test]
fn the_final_extrapolation_takes_a_looser_cosine() {
    // Ticket M4-29: `finish` extrapolates the last change along the one
    // before where their cosine is at least FINAL_EXTRAPOLATION_COSINE
    // (0.9), with no steadiness asked, once: changes `Δ_0 = (1, 0, 0)` and
    // `Δ_1 = 0.5 (cos θ, sin θ, 0)` with cos θ = 0.95 have the ratio
    // `r = 0.475` and move the next start by `Δ_1 r / (1 − r)`; at
    // cos θ = 0.85 nothing moves; nor without a change before.
    let start = vec![280.0, 271.0, 250.0];
    let step = |x: &[f64], d: [f64; 3]| -> Vec<f64> { (0..3).map(|i| x[i] + d[i]).collect() };
    for (cosine, expected) in [(0.95_f64, true), (0.85, false)] {
        let sine = (1.0 - cosine * cosine).sqrt();
        let mut e = Extrapolation::new();
        let x1 = step(&start, [1.0, 0.0, 0.0]);
        let mut first = x1.clone();
        assert!(!e.apply(&start, &mut first));
        let d1 = [0.5 * cosine, 0.5 * sine, 0.0];
        let x2 = step(&x1, d1);
        let mut next = x2.clone();
        assert_eq!(e.finish(&x1, &mut next), expected, "cosine {cosine}");
        if expected {
            let r = 0.5 * cosine;
            for i in 0..3 {
                assert_near(
                    next[i],
                    x2[i] + d1[i] * r / (1.0 - r),
                    1e-12,
                    "the final start",
                );
            }
            // Once a run.
            let mut again = x2.clone();
            assert!(!e.finish(&x1, &mut again));
            assert_eq!(again, x2);
        } else {
            assert_eq!(next, x2);
        }
    }
    let mut e = Extrapolation::new();
    let mut next = step(&start, [1.0, 0.0, 0.0]);
    assert!(!e.finish(&start, &mut next), "no change before");
    // Parallel changes with a ratio of 0.95, above EXTRAPOLATION_RATIO: the
    // factor λ / (1 − λ) would be 19.
    let mut e = Extrapolation::new();
    let x1 = step(&start, [1.0, 0.0, 0.0]);
    let mut first = x1.clone();
    assert!(!e.apply(&start, &mut first));
    let x2 = step(&x1, [0.95, 0.0, 0.0]);
    let mut next = x2.clone();
    assert!(!e.finish(&x1, &mut next), "a ratio of 0.95");
    assert_eq!(next, x2);
}

#[test]
fn the_final_extrapolation_waits_as_the_others() {
    // Ticket M4-29 (review): after the final extrapolation the run goes on,
    // and its next year's change, which carries the jump, is not compared,
    // as after any extrapolation: a geometric sequence (λ = 0.6) whose
    // third change is extrapolated by `finish` is extrapolated again by
    // `apply` only at its seventh (by hand: after year E the changes of
    // E + 2 to E + 4), as in `the_extrapolation_waits_after_one`.
    let limit = [280.0, 271.0, 250.0];
    let modes = [(3.0, 0.6, [1.0, -2.0, 0.5])];
    let mut e = Extrapolation::new();
    let mut moved = Vec::new();
    for k in 0..10 {
        let start = geometric_start(&limit, &modes, k);
        let mut next = geometric_start(&limit, &modes, k + 1);
        let extrapolated = if k == 2 {
            e.finish(&start, &mut next)
        } else {
            e.apply(&start, &mut next)
        };
        if extrapolated {
            moved.push(k + 1);
        }
    }
    assert_eq!(moved, [3, 7]);
}

/// A model of two cells whose year turns their state about `centre_k` by
/// the angle of cosine and sine `turn` and shrinks it by `factor`: every
/// monthly mean of a year is the state at its start, the balance step moves
/// nothing and there are no partial years. Two successive changes of the
/// start then have the turn's cosine and the ratio `factor` times it.
struct Turning {
    centre_k: [f64; 2],
    start_k: [f64; 2],
    factor: f64,
    turn: (f64, f64),
}

impl Turning {
    /// The state a year after `t`, by hand.
    fn year(&self, t: [f64; 2]) -> [f64; 2] {
        let (c, s) = self.turn;
        let (u, v) = (t[0] - self.centre_k[0], t[1] - self.centre_k[1]);
        [
            self.centre_k[0] + self.factor * (c * u - s * v),
            self.centre_k[1] + self.factor * (s * u + c * v),
        ]
    }
}

impl Seasons for Turning {
    fn annual(&self) -> Multigrid {
        Multigrid::new(SparseMatrix::from_rows(vec![1.0, 1.0], &[vec![], vec![]]))
    }

    fn start(&self, _annual: &Multigrid, _insolation_w_m2: &[Vec<f64>; MONTHS]) -> Vec<f64> {
        self.start_k.to_vec()
    }

    fn step_month(
        &self,
        month: usize,
        temperature_k: &mut [f64],
        _insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> Vec<f64> {
        let mean = temperature_k.to_vec();
        for start in starts.iter_mut().take(SUBSTEPS_PER_MONTH) {
            start.clear();
            start.extend_from_slice(temperature_k);
        }
        if month + 1 == MONTHS {
            let next = self.year([temperature_k[0], temperature_k[1]]);
            temperature_k.copy_from_slice(&next);
        }
        mean
    }

    fn balance_year(
        &self,
        _annual: &Multigrid,
        _start: &[f64],
        _temperature_k: &mut [f64],
        _substeps: &[Vec<f64>],
        _insolation_w_m2: &[Vec<f64>; MONTHS],
    ) {
    }

    fn surface_k(&self, _month: usize, sea_level_k: &[f64], _insolation_w_m2: &[f64]) -> Vec<f64> {
        sea_level_k.to_vec()
    }
}

#[test]
fn the_final_extrapolation_is_tried_again() {
    // Ticket M4-32: where the year that first settles is refused its final
    // extrapolation, the run goes on for a year and tries again at the next
    // year that settles, which it returns, extrapolated or not
    // (FINAL_EXTRAPOLATION_TRIES = 2). On a model whose changes never are
    // parallel (`Turning`: a turn of 30°, cosine 0.866, below both cosines
    // of the extrapolation, and a factor of 0.5 a year about (280, 270) K,
    // from (281, 270) K) every try is refused, so the run returns the year
    // after the first that settles, its change by hand (ticket M4-29
    // returned that first year).
    let model = Turning {
        centre_k: [280.0, 270.0],
        start_k: [281.0, 270.0],
        factor: 0.5,
        turn: (0.75_f64.sqrt(), 0.5),
    };
    let (first, starts, change) = turning_by_hand(&model);
    let insolation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; 2]);
    assert!(change[first + 1] <= PERIODIC_TOLERANCE_K);
    let (t, start) = periodic_run(
        &model,
        &insolation,
        None,
        true,
        PERIODIC_TOLERANCE_K,
        MAX_YEARS,
    );
    println!(
        "first settled year {first} (change {:.3e} K); returned year {} (change {:.3e} K)",
        change[first], t.years, t.change_k
    );
    assert!(t.converged);
    assert_eq!(t.years as usize, first + 1);
    assert_same(t.change_k, change[first + 1], "the returned year's change");
    assert_eq!(start, starts[first].to_vec());
}

#[test]
fn a_small_refused_change_is_not_tried_again() {
    // Ticket M4-34: a year that settles with a change of at most the
    // tolerance × (1 − EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO (a ninth
    // of it) and whose final extrapolation is refused is returned, as with
    // one try: no extrapolation the run accepts (a ratio of at most
    // EXTRAPOLATION_RATIO, a move of at most 9 times the change) could move
    // it by the tolerance. The turning model of
    // `the_final_extrapolation_is_tried_again` shrinking by 0.01 a year:
    // its first settled year's change below a ninth of the tolerance, by
    // hand; the run returns that year, its change and its start (ticket
    // M4-32 ran a year more).
    let model = Turning {
        centre_k: [280.0, 270.0],
        start_k: [281.0, 270.0],
        factor: 0.01,
        turn: (0.75_f64.sqrt(), 0.5),
    };
    let (first, starts, change) = turning_by_hand(&model);
    let insolation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; 2]);
    let ninth = PERIODIC_TOLERANCE_K * (1.0 - EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO;
    assert!(
        change[first] > 0.0 && change[first] <= ninth,
        "{:e}",
        change[first]
    );
    let (t, start) = periodic_run(
        &model,
        &insolation,
        None,
        true,
        PERIODIC_TOLERANCE_K,
        MAX_YEARS,
    );
    println!(
        "first settled year {first} (change {:.3e} K, a ninth of the tolerance {ninth:.3e} K); \
         returned year {} (change {:.3e} K)",
        change[first], t.years, t.change_k
    );
    assert!(t.converged);
    assert_eq!(t.years as usize, first);
    assert_same(t.change_k, change[first], "the returned year's change");
    assert_eq!(start, starts[first - 1].to_vec());
}

#[test]
fn a_refused_final_extrapolation_is_worth_another_try_above_a_ninth() {
    // Ticket M4-34 (review): the threshold of the second try, which both
    // drivers take (`periodic_run` and the coupled loop), at its boundary:
    // tolerance × (1 − 0.9) / 0.9, by hand, is not above it, the next float
    // up is; a change of 0 (a year that repeats the one before) never is, at
    // any tolerance; with a tolerance of 0 any change above 0 is, as before
    // the threshold.
    let tolerance = PERIODIC_TOLERANCE_K;
    let ninth = tolerance * (1.0 - 0.9) / 0.9;
    assert!(!worth_another_try(ninth, tolerance));
    assert!(worth_another_try(
        f64::from_bits(ninth.to_bits() + 1),
        tolerance
    ));
    assert!(!worth_another_try(0.5 * ninth, tolerance));
    assert!(worth_another_try(2.0 * ninth, tolerance));
    assert!(!worth_another_try(0.0, tolerance));
    assert!(!worth_another_try(0.0, 0.0));
    assert!(worth_another_try(1e-12, 0.0));
}

#[test]
fn the_slow_mode_takes_the_partial_years_left() {
    // Ticket M4-34: two changes of the frozen seas' annual means parallel to
    // within PARTIAL_YEARS_COSINE (0.999) at a ratio of at least
    // PARTIAL_YEARS_RATIO (0.9) are a slow mode, and the partial years left
    // are taken at once along it, each min(λ, 1) times the one before:
    // F = Σ_{k=1}^{K} min(λ, 1)^k, by hand; none where the changes are less
    // parallel, fall faster or one is 0.
    let last = [0.3, -0.2, 0.1, 0.05];
    let scaled = |r: f64| -> Vec<f64> { last.iter().map(|v| r * v).collect() };
    // λ = 0.95, 6 partial years left: 0.95 + 0.95² + … + 0.95⁶.
    let by_hand = 0.95 * (1.0 - 0.735_091_890_625) / 0.05;
    let f = slow_mode(&scaled(0.95), &last, 6).expect("a slow mode");
    assert_near(f, by_hand, 1e-12, "F at 0.95");
    // λ = 1.05 counts as 1: K.
    assert_near(
        slow_mode(&scaled(1.05), &last, 7).expect("a slow mode"),
        7.0,
        1e-12,
        "F at 1.05",
    );
    // No partial year left: a slow mode, no step.
    assert_eq!(slow_mode(&scaled(0.95), &last, 0), Some(0.0));
    // A ratio below PARTIAL_YEARS_RATIO.
    assert_eq!(slow_mode(&scaled(0.85), &last, 6), None);
    // A cosine of about 0.998: the last entry turned.
    let mut turned = scaled(0.95);
    turned[3] = 0.95 * 0.05 + 0.023;
    let (mut tt, mut ll, mut tl) = (0.0, 0.0, 0.0);
    for (t, l) in turned.iter().zip(&last) {
        tt += t * t;
        ll += l * l;
        tl += t * l;
    }
    let cosine = tl / (tt * ll).sqrt();
    assert!(cosine > 0.997 && cosine < 0.999, "{cosine}");
    assert_eq!(slow_mode(&turned, &last, 6), None);
    // A change of 0.
    assert_eq!(slow_mode(&[0.0; 4], &last, 6), None);
    assert_eq!(slow_mode(&last, &[0.0; 4], 6), None);
}

#[test]
fn a_swing_of_the_partial_years_stops_them() {
    // Ticket M4-39: the partial years of a counted year swing where those of
    // the counted year before did not settle either and their displacement
    // of the cells turns against that one's (a negative inner product) and
    // is at least as large (the plain 2-norm), a swing that does not die
    // down. Values exact in binary, so that the boundaries hold exactly: -1
    // and -1.5 times the one before swing (-1: as large, the boundary);
    // -0.9 times (smaller), +1.5 times (the same way), one orthogonal to it
    // and larger (an inner product of exactly 0) and 0 do not, nor anything
    // against a displacement of 0.
    let before = vec![0.5, -0.25, 0.125, 0.0625];
    let scaled = |r: f64| -> Vec<f64> { before.iter().map(|v| r * v).collect() };
    assert!(swings(&scaled(-1.0), &before));
    assert!(swings(&scaled(-1.5), &before));
    assert!(!swings(&scaled(-0.9), &before));
    assert!(!swings(&scaled(1.5), &before));
    assert!(!swings(&[0.5, 1.0, 0.0, 0.0], &before));
    assert!(!swings(&[0.0; 4], &before));
    assert!(!swings(&scaled(-1.5), &[0.0; 4]));
    // The history of a run: an unsettled year kept, the next unsettled one
    // that swings against it undone, and the partial years stopped.
    let mut history = PartialYearsHistory::new();
    assert!(!history.stopped());
    assert!(!history.after(false, before.clone()));
    assert!(!history.stopped());
    assert!(history.after(false, scaled(-1.5)));
    assert!(history.stopped());
    // A settled year never swings and forgets the one before; then nothing
    // is there to swing against; the same way, or smaller, is no swing.
    let mut history = PartialYearsHistory::new();
    assert!(!history.after(false, before.clone()));
    assert!(!history.after(true, scaled(-1.5)));
    assert!(!history.after(false, scaled(-1.5)));
    assert!(!history.after(false, scaled(-2.0)));
    assert!(!history.after(false, scaled(1.0)));
    assert!(!history.stopped());
    // A counted year without partial years (no sea under full ice) breaks
    // the row.
    let mut history = PartialYearsHistory::new();
    assert!(!history.after(false, before.clone()));
    history.forget();
    assert!(!history.after(false, scaled(-1.5)));
    assert!(!history.stopped());
}

#[test]
fn partial_years_that_swing_back_are_undone() {
    // Ticket M4-39: the energy balance of 8 h at 0.1 bar and obliquity 60°
    // (2,000 cells, seed 1), its first year from the warm start, its
    // balance step and damping. From a new history its partial years run
    // all PARTIAL_YEARS without settling (the ice edge retreating from the
    // warm start; the prototype of the ticket) and move the cells by `d`
    // (the next start less the stepped one), which the history keeps. With
    // a history holding -d/2 (against `d` and smaller) the same partial
    // years swing: they run, the next start is the stepped one bit for bit,
    // the history stops, and the stopped history runs none and leaves the
    // next start alone. With -2d (larger) they are kept: the next start is
    // that of the new history, bit for bit, and the history keeps `d`.
    let params = PlanetParams {
        rotation_period_s: 28_800.0,
        surface_pressure_pa: 1e4,
        obliquity_rad: deg_to_rad(60.0),
        ..PlanetParams::earth()
    };
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::for_planet(&params),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let annual = model.annual_multigrid();
    let start = model.warm_start(&insolation);
    let mut t = start.clone();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for (k, month) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            month,
            &mut substeps[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH],
        );
    }
    let end = t.clone();
    model.balance(&annual, &start, &mut t, &substeps, &insolation);
    StepDamping::new(t.len()).apply(&start, &end, &mut t);
    let stepped = t;
    let run = |history: &mut PartialYearsHistory| {
        let mut next = stepped.clone();
        let years = run_partial_years(
            &model,
            &annual,
            (&substeps, &end),
            &mut next,
            &insolation,
            history,
        );
        (years, next)
    };
    let same = |a: &[f64], b: &[f64], what: &str| {
        assert_eq!(a.len(), b.len(), "{what}");
        for (x, y) in a.iter().zip(b) {
            assert_same(*x, *y, what);
        }
    };
    let mut new = PartialYearsHistory::new();
    let (years, kept) = run(&mut new);
    let d: Vec<f64> = kept.iter().zip(&stepped).map(|(a, b)| a - b).collect();
    let largest = d.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
    println!("{years} partial years, the cells moved by up to {largest:.3} K");
    assert_eq!(years, PARTIAL_YEARS);
    assert!(!new.stopped());
    same(new.unsettled.as_deref().expect("unsettled"), &d, "kept");
    assert!(largest > 1.0, "{largest}");
    // Against and smaller: undone, stopped.
    let mut against = PartialYearsHistory {
        unsettled: Some(d.iter().map(|v| -0.5 * v).collect()),
        stopped: false,
    };
    let (years, undone) = run(&mut against);
    assert_eq!(years, PARTIAL_YEARS);
    same(&undone, &stepped, "undone");
    assert!(against.stopped());
    let (years, alone) = run(&mut against);
    assert_eq!(years, 0);
    same(&alone, &stepped, "stopped");
    // Against and larger: kept.
    let mut larger = PartialYearsHistory {
        unsettled: Some(d.iter().map(|v| -2.0 * v).collect()),
        stopped: false,
    };
    let (_, next) = run(&mut larger);
    same(&next, &kept, "larger");
    assert!(!larger.stopped());
    same(
        larger.unsettled.as_deref().expect("unsettled"),
        &d,
        "larger",
    );
}

/// The years of `model` by hand until its first extrapolation, which a turn
/// whose cosine is below [`EXTRAPOLATION_COSINE`] never allows: the first
/// year whose largest change from the year before (every month's mean
/// being the year's start) is at most [`PERIODIC_TOLERANCE_K`], the starts
/// of the years (year `y` at `y − 1`) and the changes (year `y` at `y`; 0
/// for the first, which has none).
fn turning_by_hand(model: &Turning) -> (usize, Vec<[f64; 2]>, Vec<f64>) {
    let mut starts = vec![model.start_k];
    for _ in 0..MAX_YEARS {
        let last = *starts.last().expect("a start");
        starts.push(model.year(last));
    }
    let mut change = vec![0.0; 2];
    for year in 2..starts.len() {
        let (a, b) = (starts[year - 2], starts[year - 1]);
        let (x, y) = ((b[0] - a[0]).abs(), (b[1] - a[1]).abs());
        change.push(if x > y { x } else { y });
    }
    let first = (2..change.len())
        .find(|&y| change[y] <= PERIODIC_TOLERANCE_K)
        .expect("a year that settles");
    (first, starts, change)
}

#[test]
fn the_balance_step_keeps_the_fixed_point() {
    // Earth's world on 2,000 cells, run with and without the balance step
    // (ticket M4-15; the annual correction of ticket M4-02 before), both to
    // 10⁻⁷ K until ticket M4-30: the same periodic state within 10⁻⁵ K, in
    // fewer years with it. Since
    // ticket M4-30 the months with the step start their sub-steps from the
    // year before's prediction, whose solves leave the years' changes at a
    // floor of a few 10⁻⁷ K: the run with the step to 10⁻⁶ K (the owner's
    // decision; measured 19 years, where it took 540 to 10⁻⁷ K; 18 since the
    // partial years of ticket M4-32), the run without it, which records
    // nothing, to 10⁻⁷ K as before (84 years).
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let with = model.periodic_state_with(&insolation, true, 1e-6, 1_000);
    let without = model.periodic_state_with(&insolation, false, 1e-7, 1_000);
    let difference = largest_change_k(&with.sea_level_k, &without.sea_level_k);
    println!(
        "with the step {} years, without {} years; largest difference {difference:.2e} K",
        with.years, without.years
    );
    assert!(with.converged && without.converged);
    assert!(with.years < without.years);
    assert!(difference <= 1e-5, "{difference}");
}

#[test]
fn extreme_planets_stay_finite_and_report_convergence() {
    // Earth changed at the corners of the v1 range, on 2,000 cells: every
    // temperature finite and positive, and the result periodic or reported
    // as not periodic (`converged` exactly when the last change reached
    // the tolerance, within MAX_YEARS). Thin, fast planets with strong
    // seasons may take hundreds of years (module documentation, "The
    // periodic state"); here they happen to converge.
    let earth = PlanetParams::earth();
    let planets = [
        (
            "8 h, 0.1 bar",
            PlanetParams {
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                ..earth.clone()
            },
        ),
        (
            "240 h, 10 bar",
            PlanetParams {
                rotation_period_s: 864_000.0,
                surface_pressure_pa: 1e6,
                ..earth.clone()
            },
        ),
        (
            "8 h, 0.1 bar, obliquity 60°",
            PlanetParams {
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                obliquity_rad: deg_to_rad(60.0),
                ..earth.clone()
            },
        ),
        (
            "8 h, 0.1 bar, obliquity 90°",
            PlanetParams {
                rotation_period_s: 28_800.0,
                surface_pressure_pa: 1e4,
                obliquity_rad: deg_to_rad(90.0),
                ..earth.clone()
            },
        ),
        (
            "400 W/m²",
            PlanetParams {
                stellar_flux_w_m2: 400.0,
                ..earth.clone()
            },
        ),
        (
            "2,500 W/m²",
            PlanetParams {
                stellar_flux_w_m2: 2_500.0,
                ..earth.clone()
            },
        ),
        (
            "obliquity 90°, e = 0.99",
            PlanetParams {
                obliquity_rad: deg_to_rad(90.0),
                orbital_eccentricity: 0.99,
                ..earth.clone()
            },
        ),
        (
            "a year of 90 days",
            PlanetParams {
                orbital_period_s: 7_776_000.0,
                ..earth.clone()
            },
        ),
        (
            "a year of 3,650 days",
            PlanetParams {
                orbital_period_s: 315_360_000.0,
                ..earth.clone()
            },
        ),
        (
            "1,500 km, 1.5 m/s²",
            PlanetParams {
                radius_m: 1.5e6,
                surface_gravity_m_s2: 1.5,
                ..earth.clone()
            },
        ),
        (
            "13,000 km, 40 m/s²",
            PlanetParams {
                radius_m: 1.3e7,
                surface_gravity_m_s2: 40.0,
                ..earth.clone()
            },
        ),
        (
            "all ocean",
            PlanetParams {
                ocean_volume_m3: PlanetParams::MAX_OCEAN_VOLUME_M3,
                ..earth.clone()
            },
        ),
        (
            "no ocean",
            PlanetParams {
                ocean_volume_m3: 0.0,
                ..earth.clone()
            },
        ),
    ];
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    for (name, params) in &planets {
        assert_eq!(params.validate(), Ok(()), "{name}");
        let world = crate::generate_through_crust(params, &settings, 1).expect("a partial world");
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let t = monthly_temperature(params, &world.grid, heights, world.sea_level_m);
        let annual = annual_k(&t.surface_k);
        let (lo, hi) = annual
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), &v| {
                (lo.min(v), hi.max(v))
            });
        println!(
            "{name}: {} years, change {:.1e} K, annual surface {lo:.1} to {hi:.1} K, mean {:.1} K",
            t.years,
            t.change_k,
            global_mean(&world.grid, &annual)
        );
        assert_eq!(t.converged, t.change_k <= PERIODIC_TOLERANCE_K, "{name}");
        assert!(t.years <= MAX_YEARS && (t.converged || t.years == MAX_YEARS));
        // Those with at least half Earth's D lie away from an ice–albedo
        // bifurcation here: periodic within 40 years (criterion 3).
        let d = EnergyBalanceParams::for_planet(params).diffusion_w_m2_k;
        if d >= 0.5 * EnergyBalanceParams::EARTH_DIFFUSION_W_M2_K {
            assert!(t.converged && t.years <= 40, "{name}: {} years", t.years);
        }
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
    }
}

#[test]
fn test_planets_away_from_the_ice_edge_converge_within_forty_years() {
    // Planets with at least half Earth's D, at obliquities up to 90°, on
    // 2,000 cells (seed 1), away from an ice–albedo bifurcation: periodic
    // within 40 years (criterion 3; Earth itself in
    // `earth_converges_to_a_periodic_state`, the corners of the range with
    // Earth's D in `extreme_planets_stay_finite_and_report_convergence`).
    // Near a bifurcation, or with less heat transport and strong seasons,
    // planets took up to 113 and 988 years before the balance step of
    // ticket M4-15 (`a_planet_near_the_snowball_edge_freezes_over`,
    // `slow_planets_reach_a_stable_periodic_state_*`).
    let earth = PlanetParams::earth();
    // Pressures in standard atmospheres (101,325 Pa).
    let planet = |hours: f64, atm: f64, obliquity_deg: f64| PlanetParams {
        rotation_period_s: hours * 3_600.0,
        surface_pressure_pa: atm * 101_325.0,
        obliquity_rad: deg_to_rad(obliquity_deg),
        ..earth.clone()
    };
    let planets = [
        planet(24.0, 1.0, 90.0),
        planet(24.0, 1.0, 60.0),
        planet(24.0, 0.5, 90.0),
        planet(24.0, 0.5, 45.0),
        planet(17.0, 1.0, 90.0),
        planet(17.0, 1.0, 60.0),
        planet(48.0, 0.3, 60.0),
        planet(24.0, 9.8, 90.0),
    ];
    let half = 0.5 * EnergyBalanceParams::EARTH_DIFFUSION_W_M2_K;
    for (k, params) in planets.iter().enumerate() {
        let d = EnergyBalanceParams::for_planet(params).diffusion_w_m2_k;
        assert!(d >= half, "planet {k}: D = {d}");
        let settings = Settings {
            cells: 2_000,
            allow_partial: true,
            ..Settings::default()
        };
        let world = crate::generate_through_crust(params, &settings, 1).expect("a partial world");
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let t = monthly_temperature(params, &world.grid, heights, world.sea_level_m);
        println!(
            "{:.0} h, {:.1} atm, obliquity {:.0}° (D = {:.3} D⊕): {} years, change {:.1e} K",
            params.rotation_period_s / 3_600.0,
            params.surface_pressure_pa / 101_325.0,
            params.obliquity_rad * 180.0 / PI,
            d / EnergyBalanceParams::EARTH_DIFFUSION_W_M2_K,
            t.years,
            t.change_k
        );
        assert!(
            t.converged && t.years <= 40,
            "planet {k}: {} years",
            t.years
        );
    }
}

/// A planet of the ticket M4-15 cases: Earth with a rotation period of
/// `hours`, a surface pressure of `pressure_pa`, an obliquity of
/// `obliquity_deg` and a stellar flux of `flux_w_m2`.
fn slow_planet(hours: f64, pressure_pa: f64, obliquity_deg: f64, flux_w_m2: f64) -> PlanetParams {
    PlanetParams {
        rotation_period_s: hours * 3_600.0,
        surface_pressure_pa: pressure_pa,
        obliquity_rad: deg_to_rad(obliquity_deg),
        stellar_flux_w_m2: flux_w_m2,
        ..PlanetParams::earth()
    }
}

/// Checks that the energy balance of the planet `params` on the world of
/// `seed` with `cells` cells reaches a stable periodic state within
/// MAX_YEARS (ticket M4-15, criterion 1): periodic, and 30 more years
/// without the balance step from the start of its last year move no
/// monthly mean by more than 10⁻² K and end with a change of at most the
/// periodic tolerance (an unstable state or a ghost would move on).
/// Returns the years.
fn assert_stable_periodic_state(name: &str, params: &PlanetParams, seed: u64, cells: u32) -> u32 {
    assert_stable_periodic_state_with(
        name,
        params,
        &EnergyBalanceParams::for_planet(params),
        seed,
        cells,
    )
}

/// [`assert_stable_periodic_state`] with the energy balance's parameters
/// `balance` (ticket M4-51: those of the sea surface,
/// `SeaSurfaceParams::energy_balance`, as the coupled loop runs them).
fn assert_stable_periodic_state_with(
    name: &str,
    params: &PlanetParams,
    balance: &EnergyBalanceParams,
    seed: u64,
    cells: u32,
) -> u32 {
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(params, &settings, seed).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        balance,
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(params, &world.grid),
    );
    let insolation = monthly_insolation(params, &world.grid);
    let (t, start) = periodic_run(
        &model,
        &insolation,
        None,
        true,
        PERIODIC_TOLERANCE_K,
        MAX_YEARS,
    );
    let (bare, _) = periodic_run(&model, &insolation, Some(start), false, 0.0, 30);
    let moved = largest_change_k(&t.sea_level_k, &bare.sea_level_k);
    println!(
        "{name} ({cells} cells, seed {seed}): {} years, change {:.2e} K; 30 years without the \
         step move it by {moved:.2e} K, the last by {:.2e} K",
        t.years, t.change_k, bare.change_k
    );
    assert!(t.converged, "{name}: {} years, {:e} K", t.years, t.change_k);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
    }
    assert!(moved <= 1e-2, "{name}: {moved:e}");
    assert!(
        bare.change_k <= PERIODIC_TOLERANCE_K,
        "{name}: {:e}",
        bare.change_k
    );
    t.years
}

/// The cells of the slow-planet tests: 10,000 in release builds, where the
/// planets took 59 to 203 years with the annual correction of ticket M4-02
/// (ticket M4-15), and 2,000 in debug builds, where these planets are not
/// slow but the same checks run.
fn slow_cells() -> u32 {
    if cfg!(debug_assertions) {
        2_000
    } else {
        10_000
    }
}

#[test]
fn slow_planets_reach_a_stable_periodic_state_with_little_heat_transport() {
    // Ticket M4-15, criterion 1: 8 h at 0.1 bar (D = D⊕ / 91), the
    // obliquities 45°, 60° and 90°, seed 1: 130, 203 and 119 years on
    // 10,000 cells with the correction of ticket M4-02, 11, 18 and 15
    // with the balance step in the prototype; each within 40 years until
    // the sea ice of ticket M4-11. With it (the balance step holding the
    // ocean cells that freeze over; accepted with the owner, follow-up
    // M4-29) 45° and 90° settle within the years measured then on 10,000
    // cells, 80 and 50 (the bounds), and within 40 on the 2,000 of debug
    // builds (21, 12 and 16 years); 60° does not settle within MAX_YEARS
    // on 10,000 cells, its equatorial sea
    // dipping into the ramp of the ice in some years and not in others,
    // which the step swings by up to 9 K (its own years settle in 309), and
    // is checked to stay finite and to report it. With the extrapolation of
    // ticket M4-29 the same on 10,000 cells (71 and 45 years; 60°: a sea
    // frozen for 5 weeks above `T_f` cycling by 0.12–0.21 K in its
    // September mean), 23, 12 and 22 on 2,000 (follow-up M4-31). Since the
    // step adds no sea ice by its shift (ticket M4-31; the owner's bounds)
    // 65, 51 and 33 years on 10,000 cells, 60° periodic for the first time
    // since the sea ice (the bounds 80, 60 and 40), and 23, 12 and 24 on
    // 2,000. The rest is the retreat of the ice edge from the warm start, a
    // cell every two to three years, as in the model's own years (163, 107
    // and 73 years without the step; follow-up M4-32). Since the partial
    // years of the frozen seas of ticket M4-32 within 40 again in both
    // builds (measured 20, 17 and 16 years on 10,000 cells, 14, 13 and 13 on
    // 2,000; at seeds 2 and 3 on 10,000 cells 17, 15 and 12 and 23, 23 and
    // 17).
    for obliquity in [45.0, 60.0, 90.0] {
        let params = slow_planet(8.0, 1e4, obliquity, 1361.0);
        let name = format!("8 h, 0.1 bar, {obliquity}°");
        let years = assert_stable_periodic_state(&name, &params, 1, slow_cells());
        assert!(years <= 40, "{name}: {years} years");
    }
}

#[test]
fn slow_planets_reach_a_stable_periodic_state_at_twelve_hours() {
    // Ticket M4-15, criterion 1: 12 h at 0.3 bar and obliquity 60°, seed 1:
    // 153 years on 10,000 cells with the correction of ticket M4-02, 29
    // with the balance step in the prototype. Since the sea ice of ticket
    // M4-11 (the step holding the ocean cells that freeze over; accepted
    // with the owner, follow-up M4-29) 38 years on 10,000 cells and 50 on
    // the 2,000 of debug builds, the bound of debug builds raised to them.
    // Since the sea's ramp from its freezing point and the winter inversion
    // of ticket M4-28 57 years on 10,000 cells (its own years without the
    // step 91 instead of 62: the sea's ice-albedo feedback over 1.8 K
    // instead of 10 K; with the ramp alone 43, with the inversion alone
    // 36), the bound of release builds raised to 60 (accepted with the
    // owner; follow-up M4-29). Since the extrapolation of the year's change
    // of ticket M4-29 within 40 again in both builds (37 years on 10,000
    // cells, 26 on 2,000). Since the partial years of ticket M4-32 19 and
    // 14.
    let params = slow_planet(12.0, 3e4, 60.0, 1361.0);
    let years = assert_stable_periodic_state("12 h, 0.3 bar, 60°", &params, 1, slow_cells());
    let cap = 40;
    assert!(years <= cap, "{years} years");
}

#[test]
fn slow_planets_reach_a_stable_periodic_state_near_a_bifurcation() {
    // Ticket M4-15, criterion 1: Earth at 1,282 W/m² (seed 1; a snowball
    // after 70 years with the correction of ticket M4-02), and 24 h at
    // 0.5 atm with obliquity 90° at 1,370 and 1,375 W/m² (seed 2; 64 and 59
    // years): 10, 11 and 13 years with the balance step in the prototype;
    // 9, 10 and 25 since the zenith angle law of the albedo (ticket M4-10;
    // with the A and D before its fit, Earth at 1,282 W/m² took 27); 9, 10
    // and 26 since the step takes its sunlight at the sub-steps' mean
    // temperatures (ticket M4-24, which raised the bound of the 24-hour
    // planets from 25 to 30 years with the owner: near the bifurcation the
    // ice edge advances by jumps of the step whose years shift by a few
    // with any change of the step; 28 with the sub-steps' starts).
    let earth = PlanetParams {
        stellar_flux_w_m2: 1_282.0,
        ..PlanetParams::earth()
    };
    // Since the sea ice of ticket M4-11 (the step holding the ocean cells
    // that freeze over; accepted with the owner, follow-up M4-29) the
    // 24-hour planets take longer: the bound is the years measured then
    // on 10,000 cells, 48 and 56 (30 before), and 40 on the 2,000 of debug
    // builds (18 and 15 years); Earth at 1,282 W/m² now takes 4. Since the
    // extrapolation of the year's change of ticket M4-29 within 30 again
    // in both builds (20 and 22 years on 10,000 cells, 25 and 20 on
    // 2,000); Earth at 1,282 W/m² 5 (the final extrapolation's year). Since
    // the partial years of ticket M4-32 16 and 15 years on 10,000 cells, 14
    // and 14 on 2,000; Earth at 1,282 W/m², a snowball whose seas all run
    // partial years, 7 in both.
    let years = assert_stable_periodic_state("Earth at 1,282 W/m²", &earth, 1, slow_cells());
    assert!(years <= 25, "{years} years");
    let cap = 30;
    for flux in [1_370.0, 1_375.0] {
        let params = slow_planet(24.0, 0.5 * 101_325.0, 90.0, flux);
        let name = format!("24 h, 0.5 atm, 90°, {flux} W/m²");
        let years = assert_stable_periodic_state(&name, &params, 2, slow_cells());
        assert!(years <= cap, "{name}: {years} years");
    }
}

/// Corner 16 of the bounds tests (`lib.rs`, `bound_planets`): Earth with
/// the lower bounds of the radius (1,500 km), the rotation period (8 h),
/// the orbital period (90 days), the ocean volume (none) and the surface
/// pressure (0.1 bar), the upper bound of the stellar flux (2,500 W/m²),
/// and the lower bound of the gravity, 1 m/s², moved just inside the bulk
/// density of 3,000 kg/m³ (about 1.26 m/s²) as the bounds tests move it.
fn corner_16() -> PlanetParams {
    let mut params = PlanetParams {
        radius_m: PlanetParams::MIN_RADIUS_M,
        surface_gravity_m_s2: PlanetParams::MIN_SURFACE_GRAVITY_M_S2,
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        orbital_period_s: PlanetParams::MIN_ORBITAL_PERIOD_S,
        stellar_flux_w_m2: PlanetParams::MAX_STELLAR_FLUX_W_M2,
        ocean_volume_m3: 0.0,
        surface_pressure_pa: PlanetParams::MIN_SURFACE_PRESSURE_PA,
        ..PlanetParams::earth()
    };
    let density = params.bulk_density_kg_m3();
    assert!(density < PlanetParams::MIN_BULK_DENSITY_KG_M3);
    params.surface_gravity_m_s2 *= PlanetParams::MIN_BULK_DENSITY_KG_M3 / density * (1.0 + 1e-12);
    assert_eq!(params.validate(), Ok(()));
    params
}

#[test]
fn the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures() {
    // Ticket M4-24: the balance step's annual sunlight S(T + δ) is the mean
    // over the year's 48 sub-steps of Q (1 − α) at each sub-step's mean
    // temperature, the trapezoid of its start and end, shifted by δ. The
    // months record the starts of their sub-steps without changing their
    // own bits; per cell S is bit for bit the albedos of those means summed
    // by hand (the land's unshifted since ticket M4-51: a shift moves no
    // snow; the seas' shifted, the shift being positive, at which a shift
    // takes their ice, ticket M4-31); and the mean of each month's four
    // sub-step means is its
    // monthly mean, the trapezoidal mean of the ends of its sub-steps
    // (within 10⁻¹² relative: the same sums in another order). On Earth's
    // world of 2,000 cells (seed 1) and on corner 16's of 1,000 (seed 3),
    // each from its warm start. Each sub-step by hand settles and its
    // budget closes within 10⁻⁵ W/m² (review of ticket M4-11).
    let earth = PlanetParams::earth();
    for (name, params, cells, seed) in [
        ("Earth", earth, 2_000, 1),
        ("corner 16", corner_16(), 1_000, 3),
    ] {
        let settings = Settings {
            cells,
            allow_partial: true,
            ..Settings::default()
        };
        let world =
            crate::generate_through_crust(&params, &settings, seed).expect("a partial world");
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let model = EnergyBalance::new(
            &EnergyBalanceParams::for_planet(&params),
            &world.grid,
            heights,
            world.sea_level_m,
            params.orbital_period_s,
            &monthly_zenith_cosine(&params, &world.grid),
        );
        let n = model.len();
        let insolation = monthly_insolation(&params, &world.grid);
        let warm = model.warm_start(&insolation);
        // The year by hand, sub-step by sub-step, each but a month's first
        // from the pieces its predecessor predicts (ticket M4-11), with the
        // month's hierarchy under ice or the winter inversion (ticket
        // M4-30).
        let mut t = warm.clone();
        let mut starts = Vec::new();
        for (k, q) in insolation.iter().enumerate() {
            let (mut system, mut previous): (_, Option<Vec<f64>>) = (None, None);
            for _ in 0..SUBSTEPS_PER_MONTH {
                starts.push(t.clone());
                let guess = previous.as_ref().map(|p| extrapolate(p, &t));
                previous = Some(t.clone());
                let b = model.substep_from(k, &mut t, q, (&mut system, guess.as_deref()));
                // The budget of the path the months take, with the
                // predicted pieces and the kept hierarchy (review of ticket
                // M4-11): as `energy_is_conserved_in_every_substep`'s.
                let imbalance = b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2);
                assert!(b.solve.converged() && b.settled, "{name}: {b:?}");
                assert!(imbalance.abs() <= 1e-5, "{name}: {imbalance:e}");
            }
        }
        // The same year recorded by the months, and its monthly means.
        let mut recorded = vec![Vec::new(); YEAR_SUBSTEPS];
        let (mut u, mut plain) = (warm.clone(), warm.clone());
        let mut means = Vec::new();
        for (k, q) in insolation.iter().enumerate() {
            let starts_k = &mut recorded[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH];
            let mean = model.month_recording(k, &mut u, q, starts_k);
            let expected = model.month(k, &mut plain, q);
            for (a, b) in mean.iter().zip(&expected) {
                assert_same(*a, *b, "the month recorded");
            }
            means.push(mean);
        }
        for (a, b) in recorded.iter().flatten().zip(starts.iter().flatten()) {
            assert_same(*a, *b, "the sub-step's start");
        }
        for (a, b) in u.iter().zip(&t) {
            assert_same(*a, *b, "the year's end");
        }
        // The sub-steps' mean temperatures by hand.
        let sub_means: Vec<Vec<f64>> = (0..YEAR_SUBSTEPS)
            .map(|s| {
                let end = starts.get(s + 1).unwrap_or(&t);
                (0..n).map(|i| 0.5 * (starts[s][i] + end[i])).collect()
            })
            .collect();
        let mut worst = 0.0_f64;
        for (k, month) in means.iter().enumerate() {
            for i in 0..n {
                let quarter = &sub_means[k * SUBSTEPS_PER_MONTH..(k + 1) * SUBSTEPS_PER_MONTH];
                let mean = quarter.iter().map(|m| m[i]).sum::<f64>() / SUBSTEPS_PER_MONTH as f64;
                assert_near(
                    mean,
                    month[i],
                    1e-12 * month[i],
                    "a month of sub-step means",
                );
                worst = worst.max((mean - month[i]).abs());
            }
        }
        for shift in [0.0, 0.37] {
            let absorbed = model.annual_absorbed_w_m2(&recorded, &t, &vec![shift; n], &insolation);
            let mut by_hand = vec![0.0; n];
            for (s, mean) in sub_means.iter().enumerate() {
                let k = s / SUBSTEPS_PER_MONTH;
                let shifted: Vec<f64> = mean
                    .iter()
                    .zip(model.ocean())
                    .map(|(x, &ocean)| if ocean { x + shift } else { *x })
                    .collect();
                let albedos = model.albedos(k, &shifted);
                for i in 0..n {
                    by_hand[i] += insolation[k][i] * (1.0 - albedos[i]);
                }
            }
            for (a, b) in absorbed.iter().zip(&by_hand) {
                assert_same(*a, b / YEAR_SUBSTEPS as f64, "the step's sunlight");
            }
            println!(
                "{name}, shift {shift} K: the step's sunlight {:.6} W/m² over the sphere; the \
                 months' sub-step means within {worst:.1e} K of the monthly means",
                global_mean(&world.grid, &absorbed)
            );
        }
    }
}

/// Orbit planet 0 of the bounds tests (`lib.rs`,
/// `the_orbits_at_their_bounds_generate_finite_worlds`): Earth with
/// obliquity 90°, e = 0.99, 2,500 W/m², 8-hour days and 0.1 bar.
fn orbit_planet_0() -> PlanetParams {
    PlanetParams {
        obliquity_rad: core::f64::consts::FRAC_PI_2,
        orbital_eccentricity: 0.99,
        stellar_flux_w_m2: PlanetParams::MAX_STELLAR_FLUX_W_M2,
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        surface_pressure_pa: PlanetParams::MIN_SURFACE_PRESSURE_PA,
        ..PlanetParams::earth()
    }
}

#[test]
fn a_planet_heated_within_a_sub_step_settles() {
    // Ticket M4-24: orbit planet 0 of the bounds tests on their world
    // (1,000 cells, seed 3). A land cell at 44.9° S receives 58,173 W/m²
    // in month 3 alone and forgets a shift within days (C/B = 5.6 days):
    // month 3's first sub-step starts at 273 K, at the edge of the snow's
    // ramp, and ends near 9,700 K. With the step's sunlight at the
    // sub-steps' starts, that sub-step's albedo was a feedback of
    // 33 W m⁻² K⁻¹ on the step's uniform shift and the step cycled for 100
    // years (a monthly mean changing by 41, 30 and 11 K in turn); at the
    // sub-steps' mean temperatures (about 5,000 K there), as at the monthly
    // means before, periodic in 8 years.
    let years = assert_stable_periodic_state("orbit planet 0", &orbit_planet_0(), 3, 1_000);
    assert!(years <= 20, "{years} years");
}

#[test]
fn a_mountain_in_the_snow_ramp_settles() {
    // Ticket M4-24: corner 16 of the bounds tests on their world (1,000
    // cells, seed 3), whose mountains of 7,500–8,600 m at 36–45° N pass
    // through the ramp of the snow's albedo within a month of 7.5 days.
    // With the step's sunlight at the monthly means it cycled for 400
    // years (a monthly mean changing by 0.37 to 1.43 K a year), its own
    // years settling in 207; with the sunlight at the sub-steps' mean
    // temperatures, periodic in 10 years at the state of the years (within
    // 1.1 × 10⁻² K of their 207-year run, no cell's annual mean 1 K apart;
    // a scratch tool of the ticket).
    // Since the sea ice of ticket M4-11 (the step holding the ocean cells
    // that freeze over; accepted with the owner, follow-up M4-29) within
    // the years measured then, 44 (20 before); since the sea's ramp from
    // its freezing point and the winter inversion of ticket M4-28 in 12,
    // and with the extrapolation of ticket M4-29 in 12, within 20 again.
    // Since the step's sunlight without the land's snow feedback (ticket
    // M4-51) in 19, the step no longer carrying the mountains' snow (30
    // years without the step then move no monthly mean by more than
    // 1.0 × 10⁻⁵ K).
    let years = assert_stable_periodic_state("corner 16", &corner_16(), 3, 1_000);
    assert!(years <= 20, "{years} years");
}

#[test]
fn a_dry_planet_s_mountains_settle() {
    // Ticket M4-51: corner 16 (1,500 km, 8-hour days, a 90-day year,
    // 2,500 W/m², no water, 0.1 bar) off the bounds tests' box, on 1,000
    // cells. Its sea level lies at its lowest surface, −8,000 m, and its
    // mountains stand up to 13.6 km above it, in the ramp of the snow's
    // albedo though their sea-level temperatures are 290–400 K. Until the
    // ticket the step's sunlight shifted the land's snow with the whole
    // seasonal cycle, a feedback of up to about 20 W m⁻² K⁻¹ in a sunlit
    // sub-step against B = 2.09, while a land cell keeps only e^{−z} = 13 %
    // of a shift of its start through the 90-day year (C/B = 44 days): the
    // step jumped by +11 to +38 K on drifts of +0.05 to +0.31 K, the next
    // year undid most of it, and the cycle repeated every 4 to 5 years. At
    // obliquity 45° and e = 0.6, seed 1, the energy balance was not periodic
    // after 100 years; at 45° and e = 0.0167, seed 2, with the sea surface's
    // `A` and `D` (as the coupled loop runs it; cells 663, 697 and 752
    // traced) not within 1,000 (the ticket's scratch probe). In M4-38's scan
    // of corner 16 (obliquities 0°, 45°, 60° and 90°, e = 0.0167, 0.3 and
    // 0.6, seeds 1 to 8) its energy balance did not settle in 25 of the 96
    // runs, with the sea surface's `A` and `D` in 31; with the land's snow
    // out of the step, in none and in 2. Measured here: 16 and 19 years.
    // 45° as the probe's (45 π) / 180.
    let obliquity_rad = 45.0 * core::f64::consts::PI / 180.0;
    let eccentric = PlanetParams {
        obliquity_rad,
        orbital_eccentricity: 0.6,
        ..corner_16()
    };
    let years = assert_stable_periodic_state("corner 16 at 45°, e = 0.6", &eccentric, 1, 1_000);
    assert!(years <= 30, "{years} years");
    let tilted = PlanetParams {
        obliquity_rad,
        ..corner_16()
    };
    let years = assert_stable_periodic_state_with(
        "corner 16 at 45° with the sea surface's A and D",
        &tilted,
        &crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(&tilted),
        2,
        1_000,
    );
    assert!(years <= 30, "{years} years");
}

#[test]
fn a_dry_planet_s_slow_land_mode_settles() {
    // Ticket M4-57: corner 16 (1,500 km, 8-hour days, a 90-day year,
    // 2,500 W/m², no water, 0.1 bar) off the bounds tests' box, on 1,000
    // cells, with the sea surface's `A` and `D` (as the coupled loop runs
    // it): at obliquity 90°, e = 0.3, seed 2 and at 60°, e = 0.0167, seed 1
    // the energy balance was not periodic after 100 years (3.98 × 10⁻³ and
    // 2.96 × 10⁻³ K in the last year), 0.133 and 0.075 K from its periodic
    // state run to 10⁻⁷ K (462 and 368 years), the two of M4-38's 864 planets
    // left since ticket M4-51. The year's own map has a slow mode there: the
    // surface of a highland of 5,652 m at 6.7° N (and of 6,996 m at 25.7° S)
    // crosses the snow's ramp in 16 (11) of its 48 sub-steps under a high
    // sun, whose snow feedback exceeds B, and held by the diffusion the
    // Jacobian of the year on the cell and its two rings of neighbours has
    // its largest eigenvalue at 0.973 (0.981), which the balance step,
    // without the land's snow (ticket M4-51), leaves at a ratio of 0.95 to
    // 0.97 a year, above EXTRAPOLATION_RATIO (the ticket's scratch probe,
    // `out/M4-57/probe/`). With the slow mode of the extrapolation (module
    // documentation, "The extrapolation") periodic in 38 and 45 years,
    // 2.7 × 10⁻³ and 3.7 × 10⁻⁴ K from those states (the prototype).
    // Release builds only (a few seconds).
    if cfg!(debug_assertions) {
        return;
    }
    // The obliquities as the probe's (90 π) / 180 and (60 π) / 180.
    for (name, obliquity_deg, eccentricity, seed, bound) in [
        ("corner 16 at 90°, e = 0.3, seed 2", 90.0, 0.3, 2, 50),
        ("corner 16 at 60°, e = 0.0167, seed 1", 60.0, 0.0167, 1, 60),
    ] {
        let params = PlanetParams {
            obliquity_rad: obliquity_deg * PI / 180.0,
            orbital_eccentricity: eccentricity,
            ..corner_16()
        };
        let settings = Settings {
            cells: 1_000,
            allow_partial: true,
            ..Settings::default()
        };
        let world =
            crate::generate_through_crust(&params, &settings, seed).expect("a partial world");
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let model = EnergyBalance::new(
            &crate::stages::climate::sea_surface::SeaSurfaceParams::energy_balance(&params),
            &world.grid,
            heights,
            world.sea_level_m,
            params.orbital_period_s,
            &monthly_zenith_cosine(&params, &world.grid),
        );
        let insolation = monthly_insolation(&params, &world.grid);
        let (t, _) = periodic_run(
            &model,
            &insolation,
            None,
            true,
            PERIODIC_TOLERANCE_K,
            MAX_YEARS,
        );
        let (reference, _) = periodic_run(&model, &insolation, None, true, 1e-7, 3_000);
        let distance = largest_change_k(&t.sea_level_k, &reference.sea_level_k);
        println!(
            "{name}: {} years, change {:.2e} K; {distance:.2e} K from its state run to 10⁻⁷ K \
             ({} years)",
            t.years, t.change_k, reference.years
        );
        assert!(t.converged, "{name}: {} years, {:e} K", t.years, t.change_k);
        assert!(t.years <= bound, "{name}: {} years", t.years);
        assert!(reference.converged, "{name}: the reference");
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
        assert!(distance <= 5e-3, "{name}: {distance:e} K");
    }
}

#[test]
fn a_run_that_settled_is_not_undone_by_its_final_extrapolation() {
    // Ticket M4-29 (review): a run whose final extrapolation unsettles the
    // year after it, and which settles again later, returns the year that
    // settled where it stops before (corner 64 of the bounds tests on their
    // world, 1,000 cells, seed 3, settled in year 35, its final
    // extrapolation at a ratio of 0.85 made year 36 change by about
    // 5.5 × 10⁻³ K, and it settled again in year 38; since the partial years
    // of ticket M4-32 it settles in 11 years without). Here `Turning`, a
    // turn of 15° (cosine 0.966: the final extrapolation's cosine, not the
    // others') and a factor of 0.8 a year about (280, 270) K, from
    // (281, 270) K: its first settled year by hand is extrapolated (the
    // ratio 0.77, its change and the one before parallel within the
    // cosine), the next does not settle, so a run cut there returns the
    // first settled year, the same bit for bit as a run cut at it, and the
    // whole run settles later.
    let (c, s) = (0.75_f64.sqrt(), 0.5);
    let model = Turning {
        centre_k: [280.0, 270.0],
        start_k: [281.0, 270.0],
        factor: 0.8,
        // Half the turn of 30°: cos 15° = √((1 + cos 30°)/2), sin 15° = sin 30° / (2 cos 15°).
        turn: (
            ((1.0 + c) / 2.0).sqrt(),
            s / (2.0 * ((1.0 + c) / 2.0).sqrt()),
        ),
    };
    let (first, _, change) = turning_by_hand(&model);
    let insolation: [Vec<f64>; MONTHS] = core::array::from_fn(|_| vec![0.0; 2]);
    let run = |max_years| {
        periodic_run(
            &model,
            &insolation,
            None,
            true,
            PERIODIC_TOLERANCE_K,
            max_years,
        )
        .0
    };
    let full = run(MAX_YEARS);
    let cut = run(first as u32 + 1);
    println!(
        "first settled year {first} (change {:.3e} K); the whole run {} years, change {:e} K; cut \
         at {}: {} years, change {:e} K",
        change[first],
        full.years,
        full.change_k,
        first + 1,
        cut.years,
        cut.change_k
    );
    assert!(
        full.converged && full.years as usize > first + 1,
        "{}",
        full.years
    );
    assert!(
        cut.converged && cut.years as usize == first,
        "{}",
        cut.years
    );
    assert_same(cut.change_k, change[first], "the settled year's change");
    // The year that settled is the run cut at it, bit for bit.
    let at_first = run(first as u32);
    assert!(at_first.converged && at_first.years as usize == first);
    assert_eq!(cut, at_first);
}

#[test]
fn earth_stays_within_the_tolerance_of_its_periodic_state() {
    // Ticket M4-15, criterion 3 (as reworded with the owner): Earth's
    // periodic state (the shared run: 40,000 cells in release builds,
    // 10,000 in debug builds) within 3 × 10⁻⁴ K of the same model run to
    // 10⁻⁷ K (measured 9.84 × 10⁻⁵ and 6.73 × 10⁻⁵ K; the annual
    // correction of ticket M4-02 landed 1.05 × 10⁻³ and 6.9 × 10⁻⁴ K
    // away). Since the sea ice of ticket M4-11, whose ocean cells that
    // freeze over the balance step holds, within 10⁻³ K (accepted with the
    // owner; measured 6.17 × 10⁻⁴ K on 40,000 cells, 5.16 × 10⁻⁴ K on
    // 10,000; follow-up M4-29). Since the sea's ramp from its freezing
    // point and the winter inversion of ticket M4-28 within 2 × 10⁻³ K
    // (measured 9.14 × 10⁻⁴ K on 40,000 cells, 20 years, and 1.19 × 10⁻³ K
    // on 10,000), as the sea surface's (accepted with the owner; follow-up
    // M4-29). Since the extrapolation of the year's change and the final
    // extrapolation of ticket M4-29 within 3 × 10⁻⁴ K again (measured
    // 1.83 × 10⁻⁴ K on 40,000 cells, 13 years, and 3.58 × 10⁻⁵ K on 10,000,
    // 15 years). Since the year before's prediction of the sub-steps of
    // ticket M4-30 the reference runs to 10⁻⁶ K: the years' changes stay
    // at a floor of a few 10⁻⁷ K, the solves' tolerance (the owner's
    // decision; to 10⁻⁷ K the prototype took 46 and 73 years). Since the
    // partial years of the frozen seas and the final extrapolation's second
    // try of ticket M4-32 3.16 × 10⁻⁵ K on 40,000 cells and 1.25 × 10⁻⁵ K
    // on 10,000, 13 years each.
    let run = earth_reference();
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let converged = run.model.periodic_state_with(&insolation, true, 1e-6, 400);
    let difference = largest_change_k(&run.temperature.sea_level_k, &converged.sea_level_k);
    println!(
        "{} cells: {} years; to 10⁻⁶ K in {} years, {difference:.2e} K away",
        run.world.grid.len(),
        run.temperature.years,
        converged.years
    );
    assert!(converged.converged);
    assert!(difference <= 3e-4, "{difference:e}");
}

#[test]
fn a_planet_near_the_snowball_edge_freezes_over() {
    // Earth with 1,296 W/m² on the world of seed 2 (2,000 cells): close to
    // the ice–albedo bifurcation its years creep past the ghost of the lost
    // warm state and collapse into a snowball, periodic only after 113
    // years with the annual correction of ticket M4-02 and about 540
    // without any step (ticket M4-15, prototype). With the balance step it
    // is periodic within MAX_YEARS (prototype: 13 years; since the zenith
    // angle law of ticket M4-10, 20 years at 236.3 K, and 721 without the
    // step; with the A and D before its fit it stayed warm, at 275.3 K) at
    // that snowball:
    // in release builds within 10⁻² K of the years without the step, run
    // here to the same tolerance (the convergence errors of the two, each
    // at most 10⁻³ K a year; prototype 2.7 × 10⁻³ K); in debug builds, too
    // slow for those years, frozen over everywhere. Since the sea ice of
    // ticket M4-11 the frozen sea has the small heat capacity of the air and
    // the planet freezes over within 4 years, with or without
    // the step (which holds the cells that freeze over), so the years
    // without it no longer need more than MAX_YEARS.
    let params = PlanetParams {
        stellar_flux_w_m2: 1_296.0,
        ..PlanetParams::earth()
    };
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 2).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::for_planet(&params),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let t = model.periodic_state(&insolation);
    let annual = annual_k(&t.surface_k);
    println!(
        "{} years, change {:.3e} K, global mean surface {:.2} K",
        t.years,
        t.change_k,
        global_mean(&world.grid, &annual)
    );
    assert!(t.converged && t.years <= MAX_YEARS);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
    // Frozen over: every cell under full snow and ice (at or below `T_f`)
    // in every month.
    let frozen = model.params().frozen_temperature_k;
    for month in &t.surface_k {
        assert!(month.iter().all(|&v| v <= frozen));
    }
    if !cfg!(debug_assertions) {
        let years = model.periodic_state_with(&insolation, false, PERIODIC_TOLERANCE_K, 1_000);
        let difference = largest_change_k(&t.sea_level_k, &years.sea_level_k);
        println!(
            "without the step {} years; largest difference {difference:.2e} K",
            years.years
        );
        assert!(years.converged);
        assert!(difference <= 1e-2, "{difference}");
    }
}

#[test]
fn a_planet_leaves_an_unstable_periodic_state() {
    // Closed form (ticket M4-15): an all-ocean planet without the
    // zenith-angle term of the albedo under Q = 340 W/m² in every month and
    // every cell, with Earth's A of ticket M4-10 (202.8 W/m², kept when
    // ticket M4-11 fitted A again),
    // so that each cell obeys C dT/dt = Q (1 − α(T)) − A − B (T − T₀) and
    // the diffusion does not act. It has three balances: warm,
    // T₀ + (Q (1 − α_ocean) − A) / B = 296.011 K; cold,
    // T₀ + (Q (1 − α_ice) − A) / B = 241.188 K; and in the ramp of the
    // albedo [A − B T₀ − Q (1 − α_ocean) + g T_m] / (g − B) = 272.374 K,
    // with g = Q (α_ice − α_ocean) / (T_m − T_fz) = 63.656 W m⁻² K⁻¹ > B
    // (the sea's ramp of ticket M4-28, 1.8 K; 268.050 K and
    // 11.458 W m⁻² K⁻¹ with the ramp of 10 K before):
    // unstable, the feedback stronger than the emission. Started 0.01 K
    // above and below it, the periodic state (to 10⁻⁹ K) is the warm and
    // the cold balance, and not the unstable one, which a root-finder of
    // the year map would find from there: within 10⁻⁵ K, as the solves of
    // the sub-steps stop at 10⁻¹⁰ of a right-hand side dominated by
    // `a C T / Δt` (about 3 × 10⁻⁸ K a sub-step, which the ocean remembers
    // for years; measured at most 1.35 × 10⁻⁶ K over every cell and month).
    let grid = SphereGrid::fibonacci(1_000, 2).expect("grid");
    let n = grid.len();
    let params = EnergyBalanceParams {
        albedo_zenith_slope: 0.0,
        olr_at_freezing_w_m2: 202.8,
        ..EnergyBalanceParams::earth()
    };
    let model = EnergyBalance::new(
        &params,
        &grid,
        &vec![-1000.0; n],
        0.0,
        3.155_76e7,
        &reference_zenith(n),
    );
    let insolation = every_month(vec![340.0; n]);
    let (q, a, b) = (340.0, params.olr_at_freezing_w_m2, params.olr_slope_w_m2_k);
    let (melting, frozen) = (
        params.melting_temperature_k,
        params.sea_water_freezing_temperature_k,
    );
    let warm = ZERO_CELSIUS_K + (q * (1.0 - params.ocean_albedo) - a) / b;
    let cold = ZERO_CELSIUS_K + (q * (1.0 - params.ice_albedo) - a) / b;
    let g = q * (params.ice_albedo - params.ocean_albedo) / (melting - frozen);
    let unstable =
        (a - b * ZERO_CELSIUS_K - q * (1.0 - params.ocean_albedo) + g * melting) / (g - b);
    assert_near(warm, 296.011, 1e-3, "the warm balance");
    assert_near(cold, 241.188, 1e-3, "the cold balance");
    assert_near(unstable, 272.374, 1e-3, "the unstable balance");
    assert!(g > b && unstable > frozen && unstable < melting);
    for (offset, expected) in [(0.01, warm), (-0.01, cold)] {
        let (t, _) = periodic_run(
            &model,
            &insolation,
            Some(vec![unstable + offset; n]),
            true,
            1e-9,
            MAX_YEARS,
        );
        println!(
            "from {offset:+} K: {} years, {:.6} K against {expected:.6} K",
            t.years, t.sea_level_k[0][0]
        );
        assert!(
            t.converged,
            "{offset}: {} years, {:e} K",
            t.years, t.change_k
        );
        for month in &t.sea_level_k {
            for &v in month {
                assert_near(v, expected, 1e-5, "the stable balance");
            }
        }
    }
}

#[test]
fn the_step_weighs_the_drift_by_the_memory_of_the_year() {
    // Closed form (ticket M4-15): a linear planet, all ocean or all land,
    // under 400 W/m² everywhere in every month, started 10 K above its
    // balance T* = T₀ + (Q (1 − α) − A) / B. Each sub-step of backward Euler
    // keeps 1 / (1 + B Δt / C) of an error, a year E = (1 + B Δt / C)⁻⁴⁸,
    // and the step adds (y − x) / (e^z − 1), z = B P / C, so a year and the
    // step keep E − (1 − E) / (e^z − 1) of it: the monthly means of the
    // second year lie that fraction as far from the periodic state as the
    // first year's. Without the weight φ (the annual correction of ticket
    // M4-02) the step would add (y − x) / z: −0.088 of the error for the
    // ocean, −0.15 for land, which overshoots.
    let grid = SphereGrid::fibonacci(500, 3).expect("grid");
    let n = grid.len();
    let params = EnergyBalanceParams {
        lapse_rate_k_m: 0.0,
        ..linear_params()
    };
    let year_s = 3.155_76e7;
    let insolation = every_month(vec![400.0; n]);
    assert_same(EnergyBalance::memory(700.0), 0.0, "φ beyond 700");
    // A short year: φ(z) = 1 − z/2 + z²/12 − …, on both sides of the
    // series' threshold of 10⁻⁴.
    assert_same(EnergyBalance::memory(0.0), 1.0, "φ(0)");
    for z in [1e-6, 0.999_999e-4, 1e-4, 1e-3] {
        let series = 1.0 - 0.5 * z + z * z / 12.0;
        assert_near(EnergyBalance::memory(z), series, 1e-11, "φ of a short year");
    }
    for (name, height, capacity, albedo) in [
        (
            "ocean",
            -10.0,
            params.ocean_heat_capacity_j_m2_k,
            params.ocean_albedo,
        ),
        (
            "land",
            10.0,
            params.land_heat_capacity_j_m2_k,
            params.land_albedo,
        ),
    ] {
        let model = EnergyBalance::new(
            &params,
            &grid,
            &vec![height; n],
            0.0,
            year_s,
            &reference_zenith(n),
        );
        let (a, b) = (params.olr_at_freezing_w_m2, params.olr_slope_w_m2_k);
        let balance = ZERO_CELSIUS_K + (400.0 * (1.0 - albedo) - a) / b;
        let z = b * year_s / capacity;
        let kept = 1.0 / (1.0 + b * model.substep_s() / capacity);
        let mut year = 1.0;
        for _ in 0..MONTHS * SUBSTEPS_PER_MONTH {
            year *= kept;
        }
        let expected = year - (1.0 - year) / (z.exp() - 1.0);
        let start = Some(vec![balance + 10.0; n]);
        let (first, _) = periodic_run(&model, &insolation, start.clone(), true, 0.0, 1);
        let (second, _) = periodic_run(&model, &insolation, start, true, 0.0, 2);
        let ratio = (second.sea_level_k[0][0] - balance) / (first.sea_level_k[0][0] - balance);
        println!(
            "{name}: z = {z:.4}, φ = {:.4}, a year keeps {year:.5}, with the step {ratio:.6} \
             against {expected:.6}",
            EnergyBalance::memory(z)
        );
        assert_near(EnergyBalance::memory(z), z / (z.exp() - 1.0), 1e-12, "φ");
        assert_near(ratio, expected, 1e-5, name);
        assert!(ratio.abs() < 0.01, "{name}: {ratio}");
    }
}

#[test]
fn an_unfinished_run_reports_its_last_year() {
    // Earth's world of 2,000 cells cut off after 3 years: not converged,
    // 3 years, the change of the last year, and finite temperatures of the
    // third year (the same as the first three years of the full run).
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let cut = model.periodic_state_with(&insolation, true, PERIODIC_TOLERANCE_K, 3);
    println!("after 3 years: change {:.3e} K", cut.change_k);
    assert!(!cut.converged);
    assert_eq!(cut.years, 3);
    assert!(cut.change_k > PERIODIC_TOLERANCE_K && cut.change_k.is_finite());
    for month in cut.sea_level_k.iter().chain(&cut.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
    // The third year by hand: the same steps from the warm start, each
    // balance step on the temperatures at the start of the year's 48
    // sub-steps (ticket M4-24), with its damping and the partial years of
    // the frozen seas (ticket M4-32), one history of them for the run
    // (ticket M4-39); the months recording
    // those starts (`month_recording`, whose sub-steps follow the pieces
    // their predecessors predict, ticket M4-11, or since ticket M4-30 the
    // year before's starts, which the record holds until it is
    // overwritten).
    let annual = model.annual_multigrid();
    let mut t = model.warm_start(&insolation);
    let mut damping = StepDamping::new(t.len());
    let mut history = PartialYearsHistory::new();
    let mut third = Vec::new();
    let mut substeps = vec![Vec::new(); YEAR_SUBSTEPS];
    for year in 0..3 {
        let start = t.clone();
        let means: [Vec<f64>; MONTHS] = core::array::from_fn(|k| {
            model.month_recording(
                k,
                &mut t,
                &insolation[k],
                &mut substeps[k * SUBSTEPS_PER_MONTH..],
            )
        });
        if year < 2 {
            let end = t.clone();
            model.balance(&annual, &start, &mut t, &substeps, &insolation);
            damping.apply(&start, &end, &mut t);
            run_partial_years(
                &model,
                &annual,
                (&substeps, &end),
                &mut t,
                &insolation,
                &mut history,
            );
        } else {
            third = means.to_vec();
        }
    }
    for (month, expected) in cut.sea_level_k.iter().zip(&third) {
        for (a, b) in month.iter().zip(expected) {
            assert_same(*a, *b, "the third year");
        }
    }
}

// ---------------------------------------------------------------------------
// Earth: the criteria.

#[test]
fn earth_zonal_means_match_north_and_coakley() {
    // North & Coakley's fit of the observed annual sea-level temperature,
    // symmetrised northern hemisphere (NCC81 Table 1):
    // T(x) = 288.05 − 28.0 P₂(x) K, rms error 2.0 K; its mean over a band
    // from x₀ to x₁ (x = sin φ) is 288.05 − 28.0 [(x³ − x)/2] / (x₁ − x₀).
    // In release builds, on the world of the calibration (40,000 cells):
    // every 10° band within 5 K, the P₂ coefficient −28.0 ± 0.5 K and the
    // global mean surface temperature 288.0 ± 0.3 K. In debug builds, on
    // 10,000 cells, a different world: 6 K, ± 3 K and ± 1 K.
    let run = earth_reference();
    let grid = &run.world.grid;
    let (band_tolerance, p2_tolerance, mean_tolerance) = if cfg!(debug_assertions) {
        (6.0, 3.0, 1.0)
    } else {
        (5.0, 0.5, 0.3)
    };
    let sea = annual_k(&run.temperature.sea_level_k);
    let surface = annual_k(&run.temperature.surface_k);
    let mut worst = 0.0_f64;
    for b in 0..18 {
        let lo = -90.0 + 10.0 * b as f64;
        let cells = band(grid, lo);
        let (x0, x1) = (deg_to_rad(lo).sin(), deg_to_rad(lo + 10.0).sin());
        let observed =
            288.05 - 28.0 * (0.5 * (x1 * x1 * x1 - x1) - 0.5 * (x0 * x0 * x0 - x0)) / (x1 - x0);
        let (mut sum, mut area, mut sum_s) = (0.0, 0.0, 0.0);
        for &i in &cells {
            let a = grid.area_sr(i as u32);
            sum += a * sea[i];
            sum_s += a * surface[i];
            area += a;
        }
        let model = sum / area;
        println!(
            "{lo:>4}° to {:>3}°: sea level {model:.2} K, observed {observed:.2} K ({:+.2}), surface {:.2} K",
            lo + 10.0,
            model - observed,
            sum_s / area
        );
        worst = worst.max((model - observed).abs());
    }
    let coefficient = p2_coefficient(grid, &sea);
    let mean = global_mean(grid, &surface);
    println!(
        "{} cells: largest difference {worst:.2} K, P₂ coefficient {coefficient:.3} K, \
         global mean surface {mean:.3} K (sea level {:.3} K)",
        grid.len(),
        global_mean(grid, &sea)
    );
    assert!(worst <= band_tolerance, "{worst}");
    assert_near(coefficient, -28.0, p2_tolerance, "the P₂ coefficient");
    assert_near(mean, 288.0, mean_tolerance, "the global mean");
}

#[test]
fn continental_interiors_swing_more_than_open_oceans() {
    // In every 10° band between 30° and 60° of either hemisphere, the
    // seasonal range (warmest less coldest month, surface) of land at least
    // 1,000 km from the sea against that of ocean at least 1,000 km from
    // land: at least twice, where a band has 20 cells of each. In release
    // builds (40,000 cells) at least two bands qualify; the 10,000 cells of
    // debug builds have few interior cells.
    let run = earth_reference();
    let grid = &run.world.grid;
    let ocean = run.model.ocean();
    let reach = (1.0e6 / PlanetParams::earth().radius_m).cos();
    let positions = grid.positions();
    let ranges: Vec<f64> = (0..grid.len())
        .map(|i| {
            let (lo, hi) = run
                .temperature
                .surface_k
                .iter()
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), m| {
                    (lo.min(m[i]), hi.max(m[i]))
                });
            hi - lo
        })
        .collect();
    let far = |i: usize| {
        let p = positions[i];
        (0..grid.len()).all(|j| ocean[j] == ocean[i] || p.dot(positions[j]) < reach)
    };
    let mut qualifying = 0;
    for lo in [-60.0, -50.0, -40.0, 30.0, 40.0, 50.0] {
        let (mut land, mut sea) = (Vec::new(), Vec::new());
        for i in band(grid, lo) {
            if far(i) {
                if ocean[i] {
                    sea.push(ranges[i]);
                } else {
                    land.push(ranges[i]);
                }
            }
        }
        let mean = |v: &[f64]| v.iter().sum::<f64>() / v.len() as f64;
        if land.len() < 20 || sea.len() < 20 {
            println!(
                "{lo}° to {}°: {} interior and {} open cells, skipped",
                lo + 10.0,
                land.len(),
                sea.len()
            );
            continue;
        }
        qualifying += 1;
        let (l, s) = (mean(&land), mean(&sea));
        println!(
            "{lo}° to {}°: interior {l:.2} K ({} cells), open ocean {s:.2} K ({} cells), ratio {:.2}",
            lo + 10.0,
            land.len(),
            sea.len(),
            l / s
        );
        assert!(l >= 2.0 * s, "{lo}°: {l} against {s}");
    }
    if !cfg!(debug_assertions) {
        assert!(qualifying >= 2, "{qualifying} bands");
    }
}

// ---------------------------------------------------------------------------
// Panics.

#[test]
#[should_panic(expected = "EnergyBalance needs one height per cell")]
fn new_needs_one_height_per_cell() {
    EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0; 5],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "EnergyBalance needs a finite, non-negative latent heat of the sea ice")]
fn new_needs_a_non_negative_latent_heat() {
    // Ticket M4-11 (review): a negative `L_ice` would make `C_ice < C_air`,
    // and the enthalpy would no longer be convex.
    EnergyBalance::new(
        &EnergyBalanceParams {
            sea_ice_latent_heat_j_m2: -1.0,
            ..EnergyBalanceParams::earth()
        },
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(
    expected = "EnergyBalance needs the freezing point of sea water below the melting point"
)]
fn new_needs_the_sea_s_freezing_point_below_its_melting_point() {
    // Ticket M4-28: the sea's ramp from `T_fz` to `T_m` needs a width, or
    // `C_ice` would be infinite.
    EnergyBalance::new(
        &EnergyBalanceParams {
            sea_water_freezing_temperature_k: 273.15,
            ..EnergyBalanceParams::earth()
        },
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "EnergyBalance needs a convex enthalpy of the ocean")]
fn new_needs_a_convex_enthalpy() {
    // Ticket M4-28 (review): over a ramp of 0.65 K (to 272.5 K) Earth's
    // latent heat gives `C_ice` = 1.04 × 10⁷ + 3.79 × 10⁸ / 0.65 = 5.9 × 10⁸
    // J m⁻² K⁻¹, more than open water's 3.17 × 10⁸: the enthalpy would not
    // be convex. Earth's own ramp of 1.8 K gives 2.21 × 10⁸, 0.70 of it.
    let p = EnergyBalanceParams::earth();
    assert!(p.sea_ice_heat_capacity_j_m2_k() <= 0.7 * p.ocean_heat_capacity_j_m2_k);
    EnergyBalance::new(
        &EnergyBalanceParams {
            sea_water_freezing_temperature_k: 272.5,
            ..EnergyBalanceParams::earth()
        },
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "EnergyBalance needs a share of the transport under the inversion")]
fn new_needs_a_share_of_the_transport_in_the_unit_interval() {
    // Ticket M4-28: a share of 0 would cut a dark, frozen cell off its
    // neighbours (the harmonic mean of two zeros is not defined).
    EnergyBalance::new(
        &EnergyBalanceParams {
            inversion_transport_factor: 0.0,
            ..EnergyBalanceParams::earth()
        },
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "EnergyBalance needs finite heights and a finite sea level")]
fn new_needs_finite_heights() {
    EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0, 0.0, f64::NAN, 0.0, 0.0, 0.0],
        0.0,
        3e7,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "EnergyBalance needs a finite positive year")]
fn new_needs_a_positive_year() {
    EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        0.0,
        &reference_zenith(6),
    );
}

#[test]
#[should_panic(expected = "month 3 of the insolation needs one value per cell")]
fn insolation_needs_one_value_per_cell() {
    let model = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &SphereGrid::octahedron(),
        &[0.0; 6],
        0.0,
        3e7,
        &reference_zenith(6),
    );
    let mut months = every_month(vec![300.0; 6]);
    months[2].pop();
    model.warm_start(&months);
}

#[test]
fn a_substep_matches_the_jacobi_solver() {
    // Ticket M4-09: a sub-step of Earth (10,000 cells, January, from the
    // periodic state) by the multigrid against the same system solved here
    // by the Jacobi-preconditioned conjugate gradient method of
    // `Laplacian::solve` that the model used before, both to
    // SOLVER_TOLERANCE: within 10⁻⁵ K. Both stop at a residual of 10⁻¹⁰ of
    // a right-hand side dominated by `a C T / Δt` (`‖b‖₂` about 10⁴ here),
    // which bounds the error by about `10⁻⁶ / λ_min`, `λ_min` ≈ 0.02 the
    // smallest row of land. The same for the warm start's first solve, the
    // ice-free annual balance with the matrix `B a + D L` of
    // `diffusion_multigrid`.
    // Since ticket M4-11 the northern sea is frozen in January: the system
    // is that of the step's last Newton iteration, which the pieces of the
    // enthalpy of its result give (it settled), the storage term on the
    // right linearised in each cell's piece. Since ticket M4-28 the dark
    // snow and ice of January take a share of the transport: the system's
    // matrix is then the Laplacian with those shares
    // (`Laplacian::matrix_with_factors`), solved here by the
    // Jacobi-preconditioned BiCGSTAB of `crate::sparse`, which the step does
    // not use.
    let run = earth_10k();
    let model = &run.model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let start = run.temperature.sea_level_k[0].clone();
    let mut multigrid = start.clone();
    let budget = model.substep(0, &mut multigrid, &insolation[0]);
    assert!(budget.settled);
    let p = model.params();
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let dt = model.substep_s();
    let albedos = model.albedos(0, &start);
    let n = model.len();
    let (mut start_pieces, mut pieces) = (Vec::new(), Vec::new());
    model.pieces_into(&start, &mut start_pieces);
    model.pieces_into(&multigrid, &mut pieces);
    assert!(pieces.iter().any(|&q| q != Piece::Open));
    let (h_start, h_end) = (model.enthalpy_j_m2(&start), model.enthalpy_j_m2(&multigrid));
    let mut mass = Vec::with_capacity(n);
    let mut rhs = Vec::with_capacity(n);
    for i in 0..n {
        let c = model.capacity_in(i, pieces[i]);
        let area = model.areas_sr()[i];
        let q = insolation[0][i] * (1.0 - albedos[i]);
        // H(T') − c T' is the same at every point of the piece.
        let stored = if pieces[i] == start_pieces[i] {
            c * start[i]
        } else {
            h_start[i] - (h_end[i] - c * multigrid[i])
        };
        mass.push(area * (c / dt + b));
        rhs.push(area * (stored / dt + q - a + b * ZERO_CELSIUS_K));
    }
    let absorbed: Vec<f64> = (0..n)
        .map(|i| insolation[0][i] * (1.0 - albedos[i]))
        .collect();
    let factors = model
        .inversion_factors(&start, &absorbed)
        .expect("January's dark snow and ice take a share of the transport");
    let matrix = model
        .laplacian()
        .matrix_with_factors(&mass, p.diffusion_w_m2_k, &factors);
    let mut jacobi = start.clone();
    let solve = crate::sparse::bicgstab(
        &matrix,
        &rhs,
        SOLVER_TOLERANCE,
        SOLVER_MAX_ITERATIONS,
        &mut jacobi,
    );
    let worst = largest_difference_k(&multigrid, &jacobi);
    println!(
        "multigrid {} iterations, Jacobi {}; largest difference {worst:e} K",
        budget.solve.iterations, solve.iterations
    );
    assert!(budget.solve.converged() && solve.converged());
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(budget.solve.iterations < solve.iterations);
    // The warm start's first solve, the ice-free annual balance.
    let mut warm_mass = Vec::with_capacity(n);
    let mut warm_rhs = Vec::with_capacity(n);
    let mut start = Vec::with_capacity(n);
    for (i, &area) in model.areas_sr().iter().enumerate() {
        let absorbed = insolation
            .iter()
            .enumerate()
            .map(|(k, month)| month[i] * (1.0 - model.free_albedos(k)[i]))
            .sum::<f64>()
            / MONTHS as f64;
        warm_mass.push(area * b);
        warm_rhs.push(area * (absorbed - a + b * ZERO_CELSIUS_K));
        start.push(ZERO_CELSIUS_K + (absorbed - a) / b);
    }
    let warm = model.diffusion_multigrid(&warm_mass);
    let mut multigrid = start.clone();
    let solve = multigrid::conjugate_gradient(
        warm.matrix(),
        &warm,
        &warm_rhs,
        SOLVER_TOLERANCE,
        SOLVER_MAX_ITERATIONS,
        &mut multigrid,
    );
    let mut jacobi = start;
    let jacobi_solve = model.laplacian().solve(
        &warm_mass,
        p.diffusion_w_m2_k,
        &warm_rhs,
        SOLVER_TOLERANCE,
        &mut jacobi,
    );
    let worst = largest_difference_k(&multigrid, &jacobi);
    println!(
        "warm start: multigrid {} iterations, Jacobi {}; largest difference {worst:e} K",
        solve.iterations, jacobi_solve.iterations
    );
    assert!(solve.converged() && jacobi_solve.converged());
    assert!(worst <= 1e-5, "{worst:e}");
}

// ---------------------------------------------------------------------------
// Golden value.

#[test]
fn golden_fingerprint_of_earth_temperature() {
    // Earth's world of seed 1 on 10,000 cells through the Crust stage, its
    // periodic state with Earth's parameters: FNV-1a over the bits of the
    // twelve monthly sea-level temperatures, then the twelve surface
    // temperatures (f64, little-endian, cells in index order). A change
    // means that the same world has a different climate. Recorded after the
    // other tests passed and the images of out/M4-02 were viewed (ticket
    // M4-02, Result); recorded again when the solver became the multigrid,
    // after the other tests passed and the images of out/M4-09 were viewed
    // (ticket M4-09: the same years, every value within the solver's
    // tolerance of the old one); and again when the balance step replaced
    // the annual correction, after the other tests passed and the images of
    // out/M4-15 were viewed (ticket M4-15: 7 years instead of 10, every
    // monthly mean within 6.5 × 10⁻⁴ K of the old one).
    let t = &earth_10k().temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    assert_eq!(fingerprint, GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_earth_temperature`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, and in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; was 0xFC6C_0021_4D38_7341)
/// after the other tests passed and the images of out/M4-24 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0x8FFD_9BB9_6E2B_E86F) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0x282B_6D68_206F_BDE5) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0x89FE_BE22_EDD7_49E3) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0xA409_C6C2_700C_7B3B) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// was 0x383E_0F3F_AB1F_6A1E) after the other tests passed and the images of out/M4-31 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0x9689_988F_2CF1_6A57) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance;
/// world-breaking; was 0x400A_FAF3_3E4A_5BAF) after the other tests passed and the
/// images of out/M4-34 were viewed.
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x60CF_9EA7_D59B_037A) after the other tests
/// passed and the maps of out/M4-51 were viewed (13 years, as before).
const GOLDEN_FINGERPRINT: u64 = 0xA6A7_9FBB_ABD2_83C7;
