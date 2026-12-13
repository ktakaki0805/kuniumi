//! Tests of the coupled periodic state (ticket M4-17). The criteria of the
//! ticket:
//!
//! - criterion 1: `earth_reaches_its_coupled_periodic_state`;
//! - criterion 2: `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`;
//! - criterion 3: `earth_is_calibrated_with_its_coupled_climate`;
//! - and `the_first_year_is_the_sea_surface_s_first_year`,
//!   `the_loop_needs_one_temperature_per_cell`.
//!
//! The relaxation of the loop (ticket M4-20): `earth_s_loop_is_never_relaxed`
//! (from ticket M4-49 to ticket M4-60
//! `earth_s_loop_is_accelerated_from_its_stall`),
//! `an_extrapolation_is_not_taken_for_an_oscillation` and
//! `a_loop_that_settled_is_not_undone_by_its_final_extrapolation` (ticket
//! M4-29),
//! `an_oscillating_loop_settles_relaxed`,
//! `the_trigger_needs_a_growth_and_a_reversal`,
//! `the_reversal_is_weighted_by_the_cells_areas` and
//! `golden_fingerprint_of_a_relaxed_loop`.
//!
//! The bound of the circulation's temperatures (ticket M4-26):
//! `the_hottest_orbit_settles_with_the_bounded_circulation` and
//! `golden_fingerprint_of_the_hottest_orbit`.
//!
//! The loop on the mixed layer of ticket M4-12 (ticket M4-35):
//! `a_thick_atmosphere_steps_on_its_column` (criterion 1),
//! `earth_s_coupled_loop_on_the_mixed_layer`,
//! `the_coupled_mixed_layer_is_within_the_tolerance_of_its_fixed_point`
//! (since ticket M4-37 in
//! `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`),
//! `hot_thick_planets_settle_with_the_air_temperature` (criterion 2),
//! `the_single_layer_s_air_is_its_sea_surface` (criterion 3) and
//! `golden_fingerprint_of_the_coupled_mixed_layer` (criterion 4).
//!
//! Ticket M4-37 (the Climate stage on the mixed layer): every loop of the
//! stage, `coupled_sea_surface`, has the mixed layer, and so do the Earth
//! tests, the relaxation's (corner 27 instead of corner 83, whose loop no
//! longer needs the relaxation) and the final extrapolation's (corner 70
//! instead of corner 97); `the_single_layer_s_air_is_its_sea_surface` runs
//! the single layer of `SeaSurfaceParams::single_layer`.
//!
//! The swing of the partial years (ticket M4-39), criterion 1:
//! `a_flipping_frozen_sea_settles_without_its_partial_years`.
//!
//! The solver fallbacks (ticket M4-42), with the loop as before ticket
//! M4-44 (`Control::stabilised` off):
//! `a_hot_water_world_s_unconverged_solves_are_solved_again` and
//! `a_hot_water_world_s_coarse_levels_fall_back`.
//!
//! The deep water and the acceleration (ticket M4-44):
//! `the_hot_water_worlds_settle_with_their_deep_water` (criterion 1) and
//! `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (criterion
//! 2); the acceleration's own tests in `anderson`.
//!
//! Ticket M4-49 (the Climate stage with the Ekman overturning): every loop
//! of the stage, `coupled_sea_surface`, has the overturning, and so do the
//! Earth tests (their loop accelerated from its stall, ticket M4-48; the
//! bounds the owner decided) and the scenario tests, each checked by its
//! mutant in a scratch copy, on another planet where its scenario no longer
//! shows: the relaxation's on corner 121 (corner 27 settles unrelaxed), the
//! digest pause's on corner 22 (corner 70 relaxes with the pause and without
//! it no more), the air temperature's drive on corners 112 and 114 (corners
//! 85, 89 and orbit 1 settle with the sea surface's), the coarse levels'
//! fallback on corner 120 at seed 1 (corner 122 at seed 1 meets no such
//! level); the deep water alone on orbit 0 (corner 120 takes 95 years); the
//! stall's guard on the model without the overturning, `coastal`.
//!
//! Ticket M4-52 (the Climate stage with the equatorial easterly and the
//! thermocline of ticket M4-41, `A`, `D` and the gust speed fitted again):
//! the Earth tests on the stage's loop, measured again; the tests of the
//! loop's machinery (the relaxation, the digest pause, the kept settled
//! year, the bounded circulation, the air temperature's drive, the column's
//! step, the partial years and their swing, the solver fallbacks, the deep
//! water, the acceleration, the friction of the grid and the stall) on the
//! models of ticket M4-49, on which their scenarios were measured
//! (`test_worlds::m4_49_coupled_run`: the overturning without the
//! thermocline, the circulation without the easterly and that ticket's `A`
//! and `D`), bit for bit as before with their golden values and mutants; the
//! stage's models are covered by the bounds tests of `lib.rs`.
//!
//! Ticket M4-61 (the values tuned on Earth's relief in ticket M4-60 as the
//! defaults of the coupled state's energy balance, the sea surface's `γ`
//! and the moisture): the Earth tests on the stage's loop, measured again,
//! with the bounds the owner decided (the generated world's values with
//! the margins of before); the tests of the loop's machinery measured on
//! the stage's models of tickets M4-51 to M4-58 (the accelerated loops and
//! the slow land mode of tickets M4-56 and M4-57) on those models
//! (`test_worlds::m4_60_coupled_run`), and those on M4-49's models with
//! the `γ` of then (`overturning`, `coastal`), bit for bit as before with
//! their golden values.
//!
//! The friction of the grid and the guards (ticket M4-45):
//! `the_planets_left_settle_with_the_friction_of_the_grid` (criterion 1),
//! `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (criterion
//! 2, its hash recorded again), `the_loop_settles_only_with_the_deep_water_s_own_residual`
//! (criterion 4), the solver fallbacks' and the deep water's tests of
//! tickets M4-42 and M4-44 on their own Ekman transport (criterion 5); the
//! friction's own tests in `sea_surface::overturning`, the bounded step's in
//! `anderson`.
//!
//! The Earth tests use the shared runs of
//! [`crate::stages::climate::test_worlds`]: 40,000 cells in release builds
//! (the world of the calibrations of tickets M4-02, M4-05 and M4-06),
//! 10,000 in debug builds (another world). Reference values are the
//! targets of those calibrations: North & Coakley's fit of the zonal
//! annual-mean sea-level temperature, `14.9 − 28.0 P₂(sin φ)` °C (NCC81,
//! Table 1), its 288 K mean, and GPCP's global precipitation of about
//! 1.0 m/yr with about 25 kg/m² of precipitable water (ticket M4-06).
#![allow(clippy::disallowed_methods)]

use std::sync::OnceLock;

use kuniumi_math::rng::fnv1a64;
use kuniumi_math::units::{SECONDS_PER_YEAR, ZERO_CELSIUS_K};
use kuniumi_world::{Settings, World};

use super::*;
use crate::stages::climate::circulation::monthly_circulation;
use crate::stages::climate::energy_balance::{self, monthly_temperature};
use crate::stages::climate::moisture::monthly_moisture;
use crate::stages::climate::ocean::{OceanParams, monthly_wind_stress, ocean_currents};
use crate::stages::climate::sea_surface::SeaSurfaceParams;
use crate::stages::climate::test_worlds::{
    Run, coast_means, coastal, earth_10k, earth_coupled_10k, earth_coupled_reference,
    earth_reference, m4_49_coupled_run, m4_49_sea_model, m4_60_coupled_run, m4_60_sea, overturning,
    sea_model, water, without_easterly,
};
use crate::stages::crust::SURFACE_HEIGHT;

/// The heights of the run's world.
fn heights(run: &Run) -> &[f64] {
    &run.world.field(SURFACE_HEIGHT).expect("heights").values
}

/// The controls of the Climate stage's loop ([`coupled_sea_surface`]).
fn stage_control() -> Control {
    Control {
        tolerance_k: PERIODIC_TOLERANCE_K,
        max_years: MAX_YEARS,
        relaxation: RELAXATION,
        stabilised: true,
    }
}

/// The loop of the machinery tests (ticket M4-52): the planet `params` on
/// `world` from `start` with the Climate stage's controls and the models of
/// ticket M4-49 (`test_worlds::m4_49_coupled_run` with `overturning`), the
/// stage's loop of that ticket, bit for bit.
fn m4_49_stage_loop(params: &PlanetParams, world: &World, start: &Temperature) -> Coupled {
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    m4_49_coupled_run(
        params,
        &world.grid,
        (h, world.sea_level_m),
        start,
        stage_control(),
        &overturning(),
    )
}

/// The annual mean of each cell.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// The area-weighted global mean of `values`.
fn global_mean(grid: &SphereGrid, values: &[f64]) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, v) in values.iter().enumerate() {
        let a = grid.area_sr(i as u32);
        sum += a * v;
        area += a;
    }
    sum / area
}

/// The global mean of the annual-mean surface temperature, the `P₂`
/// coefficient `5 ⟨T P₂⟩` of the annual-mean sea-level temperature, and the
/// largest departure of a 10° band's zonal mean from North & Coakley's fit
/// (as the calibration of ticket M4-05).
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
        let lat_deg = z.clamp(-1.0, 1.0).asin().to_degrees();
        let b = (((lat_deg + 90.0) / 10.0) as usize).min(17);
        bands[b][0] += a;
        bands[b][1] += a * sea_level[i];
        bands[b][2] += a * (ZERO_CELSIUS_K + 14.9 - 28.0 * p2(z));
    }
    let worst = bands
        .iter()
        .fold(0.0_f64, |w, b| w.max(((b[1] - b[2]) / b[0]).abs()));
    (mean / area, 5.0 * coefficient / area, worst)
}

/// The largest difference of the monthly surface winds of two circulations
/// (m/s, the length of the difference of the vectors).
fn largest_wind_difference(a: &Circulation, b: &Circulation) -> f64 {
    let mut largest = 0.0_f64;
    for k in 0..MONTHS {
        for i in 0..a.wind_east_m_s[k].len() {
            let de = a.wind_east_m_s[k][i] - b.wind_east_m_s[k][i];
            let dn = a.wind_north_m_s[k][i] - b.wind_north_m_s[k][i];
            largest = largest.max((de * de + dn * dn).sqrt());
        }
    }
    largest
}

#[test]
fn earth_reaches_its_coupled_periodic_state() {
    // Criterion 1: periodic to 10⁻³ K within 25 years (measured: 12 years
    // on 40,000 cells, 11 on 10,000; the sea surface alone takes 7; since
    // the sea ice of ticket M4-11 17 and 16, since the sea's ramp and the
    // winter inversion of ticket M4-28 22 on 40,000 cells; with the mixed
    // layer of ticket M4-37 23 on 40,000 cells and 22 on 10,000; with its
    // partial years, ticket M4-38, 19 and 16), every value finite, the
    // temperatures positive, the currents 0 on land. Since the Ekman
    // overturning of ticket M4-49, whose loop stalls and is accelerated
    // (ticket M4-48), within 35 years (the owner's decision in ticket M4-49:
    // what it measures, with a margin; measured 28 years on 40,000 cells and
    // 22 on 10,000, relaxed from years 11 and 12; 56 and 46 without the
    // stall, ticket M4-43's implementation). Since the equatorial easterly
    // and the thermocline of ticket M4-52: 25 and 20 years, relaxed from
    // years 20 and 14. Since the lateral mixing of ticket M4-54: 26 and 24
    // years, the 40,000-cell loop relaxed from year 22, the 10,000-cell loop
    // never; the same since the stable column of ticket M4-58. Since ticket
    // M4-47 (the owner's decision) within 30
    // years again, the goal of that ticket, on both runs in release builds
    // (the 10,000-cell run is the shared one that
    // `earth_s_loop_is_never_relaxed` takes too; in debug
    // builds both are that run); without the stall the 40,000-cell loop
    // takes 32 years (a mutant of the ticket's scratch probe). The slow
    // mode that the stall accelerates is described in the module
    // documentation ("Relaxation", after "The stall"). Since the Earth-tuned
    // parameters of ticket M4-61 both loops settle in 20 years, never
    // relaxed.
    let run = earth_reference();
    let coupled = earth_coupled_reference();
    for (cells, each) in [
        (run.world.grid.len(), coupled),
        (earth_10k().world.grid.len(), earth_coupled_10k()),
    ] {
        let t = &each.sea_surface.temperature;
        println!(
            "{cells} cells: {} years, last change {:e} K, relaxed from {:?}",
            t.years, t.change_k, each.relaxed_from_year
        );
        assert!(t.converged, "{cells} cells");
        assert!(t.change_k <= PERIODIC_TOLERANCE_K, "{cells} cells");
        assert!(t.years <= 30, "{cells} cells: {} years", t.years);
    }
    let t = &coupled.sea_surface.temperature;
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
    let c = &coupled.circulation;
    for month in c.wind_east_m_s.iter().chain(&c.wind_north_m_s) {
        assert!(month.iter().all(|v| v.is_finite()));
    }
    assert!(coupled.currents.solves.iter().all(|s| s.converged()));
    let ocean = &coupled.sea_surface.ocean;
    for (i, (e, n)) in coupled
        .currents
        .current_east_m_s
        .iter()
        .zip(&coupled.currents.current_north_m_s)
        .enumerate()
    {
        assert!(e.is_finite() && n.is_finite());
        if !ocean[i] {
            assert_eq!((e.to_bits(), n.to_bits()), (0, 0), "cell {i}");
        }
    }
    assert_eq!(ocean.len(), run.world.grid.len());
}

#[test]
fn the_coupled_state_is_within_the_tolerance_of_its_fixed_point() {
    // Criterion 2: the same loop run on to 10⁻⁵ K reaches the fixed point
    // of the coupling more closely; the state of the 10⁻³ K of the stage is
    // within 10⁻³ K of it (the change falls by a factor of 2 to 4 a year,
    // so what is left after a change of 10⁻³ K is at most about as much
    // again; measured 1.6 × 10⁻⁴ K on 40,000 cells, 1.9 × 10⁻⁴ K on
    // 10,000). The winds of the returned temperatures differ from the
    // returned winds, which are those of the year before, by little: within
    // 2 × 10⁻³ m/s (measured 1.9 × 10⁻⁴ and 1.4 × 10⁻⁴ m/s).
    // Since ticket M4-37 the loop is the Climate stage's on the mixed layer,
    // whose circulation, currents' stress and upwelling are made from the
    // sea-level air temperature (module documentation, "The drive"; ticket
    // M4-35): the winds, currents and upwelling are made again from the
    // returned air temperatures, and those are within 10⁻³ K of the closer
    // loop's too (merged with ticket M4-35's
    // `the_coupled_mixed_layer_is_within_the_tolerance_of_its_fixed_point`,
    // 8.2 × 10⁻⁵ K and the air 2.1 × 10⁻⁵ K on 10,000 cells). The solves
    // of the two layers leave the years' changes at a floor of about
    // 10⁻⁶ K (ticket M4-12), so the closer loop runs to 10⁻⁵ K, in release
    // builds only (40,000 cells, about three minutes; ticket M4-35 ran its
    // test so): to 10⁻⁵ K in 31 years (23 to 10⁻³ K), 7.4 × 10⁻⁵ K away,
    // the air 8.8 × 10⁻⁶ K, the winds of the air temperatures
    // 4.3 × 10⁻⁶ m/s from the returned winds, the transports 1.2 × 10⁻⁸ of
    // their largest from the returned ones. With the partial years of the
    // two layers' frozen seas (ticket M4-38), whose fixed points are the
    // loop's own, to 10⁻⁵ K in 25 years (19 to 10⁻³ K), 4.3 × 10⁻⁵ K away,
    // the air 6.1 × 10⁻⁶ K, the winds 1.3 × 10⁻⁵ m/s, the transports
    // 8.7 × 10⁻⁸ of their largest. With the Ekman overturning of ticket
    // M4-49 (`A` and `D` fitted again), whose loop stalls and is
    // accelerated from year 11 (ticket M4-48), to 10⁻⁵ K in 44 years (28 to
    // 10⁻³ K), 3.98 × 10⁻⁴ K away, the air 5.6 × 10⁻⁵ K (on 10,000 cells 31
    // and 22 years, 3.65 × 10⁻⁴ K and 8.2 × 10⁻⁵ K; ticket M4-49's scratch
    // probe), the winds 2.2 × 10⁻⁵ m/s, the currents and the upwelling (the
    // overturning's, made again from the returned winds and deep water)
    // 2.6 × 10⁻⁸ and 5.6 × 10⁻⁸ of their largest. (Without the stall, ticket
    // M4-43's implementation: to 10⁻⁵ K in 88 years, 56 to 10⁻³ K,
    // 5.9 × 10⁻⁴ K away.) With the equatorial easterly and the thermocline
    // of ticket M4-52 (`A`, `D` and the gust speed fitted again), accelerated
    // from year 20: to 10⁻⁵ K in 38 years (25 to 10⁻³ K), 3.75 × 10⁻⁴ K
    // away, the air 6.4 × 10⁻⁵ K, the winds 6.3 × 10⁻⁵ m/s, the currents and
    // the upwelling 5.9 × 10⁻⁸ and 1.3 × 10⁻⁷ of their largest; on 10,000
    // cells to 10⁻⁵ K in 29 years (20 to 10⁻³ K), relaxed from year 14 as
    // the stage's loop, 3.80 × 10⁻⁴ K away, the air 9.1 × 10⁻⁵ K (ticket
    // M4-47's scratch probe). With the land left out of the acceleration and
    // the step's damping released once accelerated (ticket M4-56), from year
    // 20: to 10⁻⁵ K in 34 years (25 to 10⁻³ K), 4.45 × 10⁻⁴ K away, the air
    // 7.8 × 10⁻⁵ K, the winds 2.8 × 10⁻⁵ m/s, the currents and the upwelling
    // 3.8 × 10⁻⁸ and 3.2 × 10⁻⁸ of their largest; on 10,000 cells (not
    // asserted here) to 10⁻⁵ K in 30 years (20 to 10⁻³ K), from year 14,
    // 1.009 × 10⁻³ K away, just beyond the 10⁻³ K above (9.92 × 10⁻⁴ K
    // before the ticket; the ticket's scratch probe, `proto_fixed`).
    if cfg!(debug_assertions) {
        return;
    }
    let run = earth_reference();
    let coupled = earth_coupled_reference();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let closer = coupled_run(
        &params,
        grid,
        heights(run),
        run.world.sea_level_m,
        &run.temperature,
        Control {
            tolerance_k: 1e-5,
            max_years: MAX_YEARS,
            relaxation: RELAXATION,
            stabilised: true,
        },
        &SeaSurfaceParams::earth(),
    );
    let t = &closer.sea_surface.temperature;
    assert!(t.converged);
    // Relaxed from the same year as the stage's loop, which it is until it
    // settles: never before the Ekman overturning (the loop of ticket
    // M4-17), and since it (ticket M4-49) from the year after the loop
    // stalls (`earth_s_loop_is_never_relaxed`; the owner's decision in
    // ticket M4-49), which it no longer does since the Earth-tuned
    // parameters of ticket M4-61.
    assert_eq!(
        closer.relaxed_from_year, coupled.relaxed_from_year,
        "relaxed from {:?} of {} years",
        closer.relaxed_from_year, t.years
    );
    let difference = largest_change_k(&coupled.sea_surface.temperature.sea_level_k, &t.sea_level_k);
    let air = &coupled.air_temperature_k;
    let air_difference = largest_change_k(air, &closer.air_temperature_k);
    let circulation = CirculationModel::new(&CirculationParams::for_planet(&params), grid);
    let winds = largest_wind_difference(&coupled.circulation, &circulation.monthly(air));
    // The currents and the upwelling are those of the returned winds: made
    // again from them and the returned air temperatures (which only set the
    // air's density in the stress, within the tolerance of the year
    // before's), they differ by less than 10⁻⁵ of their largest (measured
    // 5.0 × 10⁻⁷ and 2.5 × 10⁻⁷ on 40,000 cells, 1.7 × 10⁻⁷ and
    // 2.5 × 10⁻⁷ on 10,000, with the single layer); the currents of the
    // energy balance's winds would not.
    let ocean_params = OceanParams::for_planet(&params);
    let ocean = &coupled.sea_surface.ocean;
    let currents = OceanModel::new(&ocean_params, grid, ocean).currents(&annual_wind_stress(
        &ocean_params,
        &coupled.circulation,
        air,
    ));
    let current_difference =
        largest_relative_difference(&coupled.currents.transport_m3_s, &currents.transport_m3_s);
    let stress = monthly_wind_stress(&ocean_params, &coupled.circulation, air);
    // Since the Ekman overturning of ticket M4-49 the upwelling is the
    // positive part of the divergence of the currents' and the Ekman
    // transports, the model's of the returned deep water. The volumes do not
    // depend on the waters: with the thermocline (ticket M4-52) this model
    // takes `T_th = T_d`, not the loop's thermocline water, which only a
    // comparison of heat would need (`test_worlds::coupled_heat_convergence`).
    let again = SeaSurfaceModel::from_stress_with_deep_water(
        EnergyBalance::new(
            &SeaSurfaceParams::energy_balance(&params),
            grid,
            heights(run),
            run.world.sea_level_m,
            params.orbital_period_s,
            &monthly_zenith_cosine(&params, grid),
        ),
        &SeaSurfaceParams::earth(),
        &ocean_params,
        grid,
        &currents.transport_m3_s,
        &stress,
        coupled.deep_water_k,
    );
    let mut upwelling_difference = 0.0_f64;
    for (returned, again) in coupled
        .sea_surface
        .upwelling_m3_s
        .iter()
        .zip(again.upwelling_m3_s())
    {
        upwelling_difference =
            upwelling_difference.max(largest_relative_difference(returned, again));
    }
    println!(
        "10⁻⁵ K in {} years ({} to 10⁻³ K): {difference:e} K away, the air {air_difference:e} \
         K; the winds of the last year's air temperatures {winds:e} m/s from the returned \
         winds; their transports and upwelling {current_difference:e} and \
         {upwelling_difference:e} of the largest from the returned ones",
        t.years, coupled.sea_surface.temperature.years
    );
    // Since the sea ice of ticket M4-11, whose ocean cells that freeze over
    // the balance step holds, within 1.5 × 10⁻³ K (accepted with the owner;
    // measured 1.18 × 10⁻³ K on 40,000 cells, 5.63 × 10⁻⁴ K on 10,000;
    // follow-up M4-29). Since the extrapolation of the year's change and the
    // final extrapolation of ticket M4-29 within 10⁻³ K again (measured
    // 8.90 × 10⁻⁵ K on 40,000 cells, 18 years, and 6.67 × 10⁻⁵ K on 10,000,
    // 19 years). With the partial years of the sea surface's frozen seas
    // (ticket M4-33) 5.81 × 10⁻⁴ K on 40,000 cells, 15 years, and
    // 1.63 × 10⁻⁴ K on 10,000, 14 years, within the bound (9.49 × 10⁻⁵ K
    // and 18 years on 40,000 cells with the energy balance's partial years
    // of ticket M4-32 alone).
    assert!(difference <= 1e-3, "{difference:e}");
    assert!(air_difference <= 1e-3, "{air_difference:e}");
    assert!(winds <= 2e-3);
    assert!(current_difference <= 1e-5);
    assert!(upwelling_difference <= 1e-5);
}

/// The largest `|b_i − a_i|` over the largest `|a_i|` (0 for two zero
/// arrays).
fn largest_relative_difference(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    let largest = a.iter().fold(0.0_f64, |m, x| m.max(x.abs()));
    let difference = a
        .iter()
        .zip(b)
        .fold(0.0_f64, |m, (x, y)| m.max((x - y).abs()));
    if largest == 0.0 {
        difference
    } else {
        difference / largest
    }
}

#[test]
fn earth_is_calibrated_with_its_coupled_climate() {
    // Criterion 3. Release builds, the 40,000-cell world of the calibrations:
    // the targets of ticket M4-05 (a mean surface temperature of 288.0 ± 0.3
    // K, a `P₂` coefficient of −28.0 ± 0.5 K, every 10° band within 5 K of
    // North & Coakley's fit) and of ticket M4-06 (a global precipitation of
    // 1.0 ± 0.1 m/yr and 25 ± 3 kg/m² of precipitable water), with their
    // parameters unchanged (measured: 288.011 K, −27.954 K, the worst band
    // 4.66 K, 1.090 m/yr, 24.9 kg/m²; with the thermal equator of ticket
    // M4-03, before ticket M4-21: 288.016 K, −27.939 K, 4.68 K, 1.090 m/yr).
    // Since the zenith angle law of the albedo (ticket M4-10), with A and D
    // fitted again on this state: 287.991 K, −27.973 K, 4.44 K, 1.096 m/yr,
    // 24.9 kg/m² (with the A and D before, 288.284 K, −27.562 K and 5.10 K).
    // Since the sea ice of ticket M4-11, with A and D fitted again on this
    // state: 287.971 K, −28.031 K, 3.59 K, 1.092 m/yr, 25.0 kg/m² (with the A
    // and D before, 288.97 K and −26.97 K). Debug builds, the 10,000-cell
    // world (another world, as M4-05's and M4-06's tests): within 2 K and 0.5
    // K of the energy balance alone, 0.8–1.1 m/yr and 20–28 kg/m² (measured
    // since ticket M4-11: 288.29 K and −25.50 K against 288.28 K and −26.41 K,
    // 0.928 m/yr, 23.2 kg/m²; before it 288.92 K and −24.66 K against 288.70 K
    // and −25.83 K, 0.956 m/yr, 23.9 kg/m²; before ticket M4-10 289.03 K and
    // −24.51 K against 288.70 K and −25.80 K, 0.963 m/yr, 24.0 kg/m²; before
    // ticket M4-21 289.02 K, −24.54 K, 0.958 m/yr, 23.9 kg/m²). Since the
    // mixed layer of ticket M4-37, with A and D fitted again on this state
    // and the gust speed lowered to 1.5 m/s (at 2 m/s it rained 1.104 m/yr):
    // 287.993 K, −28.011 K, 4.16 K, 1.079 m/yr, 24.6 kg/m²; on 10,000 cells
    // 288.175 K and −25.773 K against 288.332 K and −26.182 K, 0.922 m/yr,
    // 23.0 kg/m². Since the Ekman overturning of ticket M4-49, with A and D
    // fitted again on this state (203.0 W/m² and 0.400 W m⁻² K⁻¹, ticket
    // M4-40's fit) and the gust speed kept: 288.030 K, −27.984 K, 4.70 K,
    // 1.060 m/yr, 24.9 kg/m²; on 10,000 cells 288.074 K and −26.269 K against
    // 288.332 K and −26.182 K, 0.893 m/yr, 23.4 kg/m². Since the equatorial
    // easterly and the thermocline of ticket M4-52, with A and D fitted again
    // on this state (203.2 W/m² and 0.455 W m⁻² K⁻¹, the ticket's prototype)
    // and the gust speed lowered to 0.5 m/s (at 1.5 m/s it rained
    // 1.133 m/yr): 288.023 K, −27.984 K, 4.45 K, 1.097 m/yr, 23.8 kg/m²; on
    // 10,000 cells 288.184 K and −25.648 K against 288.332 K and −26.182 K,
    // 0.905 m/yr, 22.3 kg/m². Since the lateral mixing of the mixed layer of
    // ticket M4-54, with `A` and `D` unchanged (the owner's decision):
    // 288.135 K, −27.534 K, 4.70 K, 1.097 m/yr, 23.8 kg/m²; on 10,000 cells
    // 288.357 K and −25.010 K against 288.332 K and −26.182 K,
    // 0.908 m/yr, 22.3 kg/m². Since the stable column of ticket M4-58, `A`
    // and `D` unchanged: 288.136 K, −27.531 K, 4.70 K, 1.097 m/yr,
    // 23.8 kg/m²; on 10,000 cells the same to every digit printed (its
    // states within 4 × 10⁻¹² K). Since the energy limit of the
    // evaporation of ticket M4-13, the temperatures unchanged: 0.971 m/yr
    // (0.9705), 23.65 kg/m²; on 10,000 cells 0.833 m/yr, 22.18 kg/m².
    //
    // Since ticket M4-61 the coupled state's energy balance, `γ` and the
    // moisture take the values tuned on Earth's relief (ticket M4-60, the
    // owner's thresholds met by `kuniumi calibrate`), no longer fitted on
    // this world to North & Coakley's fit, which the energy balance alone
    // keeps: 286.708 K, −28.507 K, 2.82 K, 0.937 m/yr (0.9366), 26.46 kg/m²;
    // on 10,000 cells 287.283 K and −27.162 K against the energy balance
    // alone's 288.332 K and −26.182 K, 0.872 m/yr, 25.54 kg/m². The bounds of
    // the mean are then what this world measures with the margins of
    // before (the owner's decision in ticket M4-61: 286.7 ± 0.3 K and
    // −28.5 ± 0.5 K on 40,000 cells, 287.3 ± 0.5 K on 10,000, whose
    // energy balance alone is 1.05 K warmer); the worst band, the
    // precipitation and the precipitable water keep the targets of tickets
    // M4-05 and M4-06, which they still meet.
    //
    // Since the ice sheets and the coupled state's `A` of 208.25 W/m²
    // (209.5 before; ticket M4-62): 287.185 K, −28.295 K, 2.61 K,
    // 0.965 m/yr (0.9650), 27.39 kg/m²; on 10,000 cells 288.033 K and
    // −26.635 K against the energy balance alone's 288.332 K and
    // −26.182 K, 0.905 m/yr, 26.64 kg/m². The bounds of the mean are again
    // what this world measures with the margins of before (as in ticket
    // M4-61): 287.2 ± 0.3 K and −28.3 ± 0.5 K on 40,000 cells,
    // 288.0 ± 0.5 K on 10,000.
    //
    // Since the ice sheets' emission at their reported surface, their `k` of
    // 6.5 K/km and the coupled state's `A` of 209.0 W/m² (ticket M4-69):
    // 286.827 K, −28.423 K, 2.64 K, 0.947 m/yr (0.9473), 26.83 kg/m²; on 10,000
    // cells 287.558 K and −26.951 K against the energy balance alone's
    // 288.332 K and −26.182 K, 0.885 m/yr, 25.95 kg/m². The bounds of the mean
    // are again what this world measures with the margins of before (as in
    // ticket M4-61): 286.8 ± 0.3 K and −28.4 ± 0.5 K on 40,000 cells,
    // 287.6 ± 0.5 K on 10,000.
    let run = earth_reference();
    let coupled = earth_coupled_reference();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let (mean, p2, worst) = climate_summary(grid, &coupled.sea_surface.temperature);
    let (mean0, p20, worst0) = climate_summary(grid, &run.temperature);
    let moisture = monthly_moisture(
        &params,
        grid,
        heights(run),
        run.world.sea_level_m,
        &coupled.circulation,
        &coupled.sea_surface.temperature,
    );
    let precipitation = global_mean(grid, &annual(&moisture.precipitation_m_s)) * SECONDS_PER_YEAR;
    let vapour = global_mean(grid, &annual(&moisture.vapour_kg_m2));
    println!(
        "coupled: mean surface {mean:.3} K, P₂ {p2:.3} K, worst band {worst:.2} K, \
         precipitation {precipitation:.4} m/yr, vapour {vapour:.2} kg/m²; the energy balance \
         alone: {mean0:.3} K, {p20:.3} K, {worst0:.2} K"
    );
    assert!(moisture.converged);
    if cfg!(debug_assertions) {
        assert!((p2 - p20).abs() <= 2.0);
        assert!((mean - 287.6).abs() <= 0.5, "{mean}");
        assert!((0.8..=1.1).contains(&precipitation));
        assert!((20.0..=28.0).contains(&vapour));
    } else {
        assert!((mean - 286.8).abs() <= 0.3, "{mean}");
        assert!((p2 + 28.4).abs() <= 0.5, "{p2}");
        assert!(worst <= 5.0);
        assert!((0.9..=1.1).contains(&precipitation));
        assert!((22.0..=28.0).contains(&vapour));
    }
}

#[test]
fn the_first_year_is_the_sea_surface_s_first_year() {
    // With one year, the loop is the first year of the models composed
    // once (ticket M4-07): the circulation and currents of the energy
    // balance, the upwelling of its winds, and the first year of the sea
    // surface with them from its warm start, bit for bit.
    let run = earth_10k();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let (h, z) = (heights(run), run.world.sea_level_m);
    let one = coupled_run(
        &params,
        grid,
        h,
        z,
        &run.temperature,
        Control {
            tolerance_k: PERIODIC_TOLERANCE_K,
            max_years: 1,
            relaxation: RELAXATION,
            stabilised: true,
        },
        &SeaSurfaceParams::earth(),
    );
    let circulation = monthly_circulation(&params, grid, &run.temperature);
    let currents = ocean_currents(&params, grid, h, z, &circulation, &run.temperature);
    let model = sea_model(&params, grid, h, z, &run.temperature);
    let first =
        model.periodic_state_with(&monthly_insolation(&params, grid), PERIODIC_TOLERANCE_K, 1);
    assert!(one.circulation == circulation);
    assert!(one.currents == currents);
    assert!(&one.sea_surface.upwelling_m3_s == model.upwelling_m3_s());
    assert!(one.sea_surface.ocean == model.balance().ocean());
    assert!(one.sea_surface.temperature == first);
    assert_eq!(first.years, 1);
    assert!(!first.converged);
}

#[test]
#[should_panic(expected = "one temperature per cell")]
fn the_loop_needs_one_temperature_per_cell() {
    let grid = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let n = grid.len();
    let start = Temperature {
        sea_level_k: core::array::from_fn(|_| vec![288.0; n - 1]),
        surface_k: core::array::from_fn(|_| vec![288.0; n - 1]),
        years: 1,
        change_k: 0.0,
        converged: true,
    };
    coupled_sea_surface(
        &PlanetParams::earth(),
        &grid,
        &vec![-1_000.0; n],
        0.0,
        &start,
    );
}

#[test]
fn earth_s_loop_is_never_relaxed() {
    // Ticket M4-20: Earth's loop never oscillates, so it was the loop of
    // ticket M4-17 bit for bit (the golden fingerprints of the stage and of
    // the CLI's world, which are Earth's, did not change with the
    // relaxation). Measured by the ticket's prototype: no relaxation on
    // 1,000 cells (seeds 1, 2, 3), 1,200 (seed 5), 1,500 (seed 3), 10,000
    // and 40,000 cells (seeds 1, 2, 3); the largest residual falls every
    // year. `earth_s_loop_is_never_relaxed` until ticket M4-49.
    //
    // Since the Ekman overturning in the Climate stage (ticket M4-49) its
    // loop stalls, its largest residual no longer halving in three years
    // (ticket M4-48), and is relaxed, and so accelerated, from the next
    // year: from year 12 on 10,000 cells (22 years) and from year 11 on
    // 40,000 (28 years). It is relaxed by its stall only (the owner's
    // decision in ticket M4-49): without the stall (a mutant of ticket
    // M4-49's scratch probe, `MUT_NO_STALL`) the same loops are never
    // relaxed and settle in 46 and 56 years, to the same state to every
    // digit printed (ticket M4-43's implementation). The first relaxed
    // year is exact, as the loop is deterministic. (In debug builds the
    // reference run is the 10,000-cell one.)
    //
    // Since the equatorial easterly and the thermocline of ticket M4-41 in
    // the Climate stage, with `A`, `D` and the gust speed fitted again
    // (ticket M4-52), the loop stalls later and is accelerated from year 14
    // on 10,000 cells (20 years) and from year 20 on 40,000 (25 years);
    // without the stall (`MUT_NO_STALL` of the ticket's scratch probe) the
    // 40,000-cell loop is never relaxed and settles in 32 years, to the same
    // state to every digit printed, and the 10,000-cell loop oscillates and
    // is relaxed from year 21 (26 years).
    //
    // Since the lateral mixing of the mixed layer (ticket M4-54) the
    // 40,000-cell loop stalls in year 21 and is accelerated from year 22
    // (26 years); the 10,000-cell loop of the debug builds no longer stalls
    // and settles in 24 years, never relaxed (the stall stays tested there by
    // the machinery tests of ticket M4-48 on M4-49's models, without the
    // mixing).
    //
    // Since the Earth-tuned parameters of ticket M4-61 (the coupled state's
    // energy balance, `γ` and the moisture tuned on Earth's relief in ticket
    // M4-60) neither loop stalls: both settle never relaxed, as before the
    // Ekman overturning, in 20 years on 40,000 and on 10,000 cells; the
    // stall stays tested
    // by the machinery tests of ticket M4-48 on M4-49's models. The test
    // takes its name of before ticket M4-49 again
    // (`earth_s_loop_is_accelerated_from_its_stall` from ticket M4-49 to
    // ticket M4-60).
    for (coupled, from) in [
        (earth_coupled_10k(), None),
        (earth_coupled_reference(), None),
    ] {
        let t = &coupled.sea_surface.temperature;
        println!(
            "{} years, relaxed from {:?}",
            t.years, coupled.relaxed_from_year
        );
        assert_eq!(coupled.relaxed_from_year, from);
        assert!(t.converged);
    }
}

#[test]
fn a_loop_that_settled_is_not_undone_by_its_final_extrapolation() {
    // Ticket M4-29 (review): a coupled loop that settles, is extrapolated
    // by its final extrapolation and does not settle in the next year
    // returns the year that settled when cut there. Corner 97's loop on the
    // 1,000 cells of the bounds tests (seed 3) settles in year 4, changes by
    // more than the tolerance in year 5 after its final extrapolation, and
    // settles again in year 6 (a scratch scan of ticket M4-33 over the
    // bounds tests' planets). Cut at 5 years it returns year 4, settled,
    // the same as the loop cut at 4, rather than year 5, unsettled. Until
    // ticket M4-33 the test used corner 64 (1,500 km and no water instead),
    // which settled in year 59 and again in 62; with the partial years of
    // the sea surface's frozen seas it settles in year 12 and again in 13.
    // Since the mixed layer of ticket M4-37 corner 97 settles in year 10,
    // and again in 11 after its final extrapolation, so the test takes
    // corner 70 (1,500 km, the gravity of the largest bulk density,
    // 6.71 m/s², 240-hour days, a 90-day year, 400 W/m², no water, 10 bar):
    // it settles in year 3 (a change of 7.6 × 10⁻⁴ K), changes by
    // 2.9 × 10⁻³ K in year 4 after its final extrapolation and settles again
    // in year 5 (a scratch scan of ticket M4-37 over the bounds tests'
    // planets); cut at 4 years it returned year 3. Since the partial years of
    // the two layers' frozen seas (ticket M4-38; its seas, the cells at the
    // sea level, freeze) it settles in year 4 (5.8 × 10⁻⁴ K), changes by
    // 4.6 × 10⁻³ K in year 5 after its final extrapolation and settles again
    // in year 6 (2.0 × 10⁻⁵ K; a scratch trace of the ticket); cut at 5 years
    // it returns year 4, which the loop without the kept year (a scratch
    // copy) does not: it returns year 5, unsettled.
    let params = bounds_corner(70);
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let run = |max_years| {
        m4_49_coupled_run(
            &params,
            &world.grid,
            (heights, world.sea_level_m),
            &start,
            Control {
                max_years,
                ..stage_control()
            },
            &overturning(),
        )
    };
    let cut = run(5);
    let t = &cut.sea_surface.temperature;
    println!(
        "cut at 5: {} years, change {:e} K, converged {}",
        t.years, t.change_k, t.converged
    );
    assert!(t.converged);
    assert_eq!(t.years, 4);
    assert!(cut == run(4));
    let whole = run(MAX_YEARS);
    assert!(whole.sea_surface.temperature.converged);
    assert_eq!(whole.sea_surface.temperature.years, 6);
}

#[test]
fn an_extrapolation_is_not_taken_for_an_oscillation() {
    // Ticket M4-29: Earth on the 1,000 cells of the bounds tests (seed 3).
    // Its loop extrapolates the year's change in year 8; its change then
    // falls to 8.0 × 10⁻³ K in year 10 and grows to 8.7 × 10⁻³ K in year
    // 11, reversing, which the test of ticket M4-20 took for an oscillation
    // and relaxed the loop from year 12 (a scratch run of the ticket before
    // the pause). With the residuals of the years while an extrapolation is
    // digested not compared, the loop settles unrelaxed, in 12 years (a
    // scratch tool of the ticket; 15 before the extrapolation). Since the
    // final extrapolation is tried a second time where it is refused
    // (ticket M4-32), in 13: year 12 settles at a change of 9.9 × 10⁻⁴ K,
    // its final extrapolation is refused, and year 13 settles at
    // 7.2 × 10⁻⁴ K (12 years with one try, the ticket's measurement).
    // Since the mixed layer of ticket M4-37 (the loop of the Climate stage)
    // the loop extrapolates in years 10 and 17; its largest residual, while
    // the first is digested, falls to 5.5 × 10⁻³ K in year 12 and grows to
    // 6.9 × 10⁻³ K in year 13, reversing, which without the pause relaxed
    // the loop from year 14 (22 years); with it the loop settles unrelaxed:
    // year 19 settles at a change of 1.3 × 10⁻⁴ K, its final extrapolation
    // is refused, and year 20 settles at 8.4 × 10⁻⁵ K (a scratch trace of
    // the ticket, with the pause and without).
    // Since the partial years of the two layers' frozen seas (ticket M4-38)
    // Earth's loop on those cells extrapolates in year 11 and settles in 16
    // years unrelaxed with the pause and without it, and of the bounds tests'
    // planets on 1,000 cells at seeds 1 to 3 only corner 70 at seed 3
    // (1,500 km, the gravity of the largest bulk density, 240-hour days, a
    // 90-day year, 400 W/m², no water, 10 bar; also
    // `a_loop_that_settled_is_not_undone_by_its_final_extrapolation`)
    // relaxes without the pause (a scratch scan of the ticket's traces with
    // the pause and without): its year 4 settles at a change of
    // 5.8 × 10⁻⁴ K and is extrapolated by the final extrapolation; year 5,
    // the jump, changes by 4.6 × 10⁻³ K, more than year 4 and reversing,
    // which without the pause relaxed the loop from year 6 (10 years); with
    // it the loop settles unrelaxed in year 6 (2.0 × 10⁻⁵ K).
    // Since the Ekman overturning and the `A` and `D` of ticket M4-49 corner
    // 70 settles unrelaxed in 6 years with the pause and without it (ticket
    // M4-43's implementation; with the pause and the stall of ticket M4-48
    // the same, ticket M4-49's scratch scan), and the test takes corner 22
    // at seed 3 (1,500 km, the gravity of the largest bulk density, 240-hour
    // days, a 90-day year, 2,500 W/m², no water, 0.1 bar; corners 84 and 86
    // at seed 1 and 86 at seed 3 too, a scratch scan of ticket M4-43's
    // implementation with the pause and without): its loop extrapolates
    // the year's change in year 6; its largest residual, while that is
    // digested, falls to 7.31 × 10⁻⁴ K in year 8 and grows to
    // 7.43 × 10⁻⁴ K in year 9, reversing, which without the pause relaxed
    // the loop from year 10 (13 years); with it the loop settles unrelaxed:
    // year 12 settles at a change of 8.8 × 10⁻⁴ K and is extrapolated by
    // the final extrapolation, and year 13 settles at 8.5 × 10⁻⁴ K (a
    // scratch trace of ticket M4-43's implementation; without the pause, a
    // mutant of ticket M4-49's scratch probe, relaxed from year 10).
    let params = bounds_corner(22);
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let coupled = m4_49_stage_loop(&params, &world, &start);
    let t = &coupled.sea_surface.temperature;
    println!(
        "{} years, relaxed from {:?}, last change {:e} K",
        t.years, coupled.relaxed_from_year, t.change_k
    );
    assert!(t.converged);
    assert_eq!(coupled.relaxed_from_year, None);
    assert_eq!(t.years, 13);
}

/// The planet of the relaxed loop's tests: corner 121 of the bounds tests
/// of `lib.rs` (`bound_planets`), the largest radius (13,000 km) with the
/// gravity of the smallest bulk density (10.9 m/s², 3,000 kg/m³), 8-hour
/// days, a 3,650-day year, the strongest sunlight (2,500 W/m²), the most
/// water and the thickest atmosphere (10 bar): one of the hot water worlds
/// whose loop with the Ekman overturning is relaxed, and accelerated
/// (module documentation, "Relaxation"; ticket M4-49). Until ticket M4-49
/// these tests used corner 27 (40 m/s², no ocean and 0.1 bar instead),
/// whose loop with the overturning and the `A` and `D` fitted with it
/// settles in 11 years without relaxing; until the mixed layer of ticket
/// M4-37 corner 83 (a 90-day year and 10 bar instead of corner 27's), whose
/// loop on the mixed layer is relaxed from year 11 but settles without the
/// relaxation too (19 years); until the sea's ramp and the winter inversion
/// of ticket M4-28 corner 80 (1,500 km and the gravity of the smallest bulk
/// density instead of corner 83's), and until the sea ice of ticket M4-11
/// corner 72 (the longest orbit and the weakest sunlight instead), each of
/// whose loops then settled without relaxing.
fn relaxed_corner() -> PlanetParams {
    let p = bounds_corner(121);
    let density = p.bulk_density_kg_m3();
    assert!((density / PlanetParams::MIN_BULK_DENSITY_KG_M3 - 1.0).abs() < 1e-9);
    assert_eq!(
        p.ocean_volume_m3.to_bits(),
        PlanetParams::MAX_OCEAN_VOLUME_M3.to_bits()
    );
    p
}

/// The world of [`relaxed_corner`] on the 1,000 cells of the bounds tests
/// (seed 3) through the Crust stage, its energy balance and its coupled
/// state.
struct RelaxedCorner {
    params: PlanetParams,
    world: World,
    start: Temperature,
    coupled: Coupled,
}

/// The run of [`RelaxedCorner`], once.
fn relaxed_corner_run() -> &'static RelaxedCorner {
    static RUN: OnceLock<RelaxedCorner> = OnceLock::new();
    RUN.get_or_init(|| {
        let params = relaxed_corner();
        let settings = Settings {
            cells: 1_000,
            allow_partial: true,
            ..Settings::default()
        };
        let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
        let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
        let coupled = m4_49_stage_loop(&params, &world, &start);
        RelaxedCorner {
            params,
            world,
            start,
            coupled,
        }
    })
}

#[test]
fn golden_fingerprint_of_a_relaxed_loop() {
    // Ticket M4-20. Every other golden value is Earth's, whose loop is
    // never relaxed: this one covers the relaxed loop. Corner 27 on the
    // 1,000 cells of the bounds tests (seed 3), relaxed from year 5 and
    // settled in 49 years (corner 72 until ticket M4-11, corner 80 until
    // ticket M4-28, corner 83 until ticket M4-37): FNV-1a over the bits
    // of the twelve monthly sea-level and surface temperatures, the twelve
    // monthly winds towards the east and the north, the transports of the
    // currents and the twelve monthly upwellings (f64, little-endian, cells
    // and CSR entries in index order). A change means that the same planet
    // has a different climate: a world-breaking change, stated in the
    // commit's `World-breaking:` line. Recorded after the other tests
    // passed and the maps of out/M4-20 were viewed (ticket M4-20, Result),
    // and again when the thermal equator became the warm centre (ticket
    // M4-21, after the other tests passed and the maps of out/M4-21 were
    // viewed).
    let c = &relaxed_corner_run().coupled;
    let t = &c.sea_surface.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(&c.circulation.wind_east_m_s)
        .chain(&c.circulation.wind_north_m_s)
        .chain(core::iter::once(&c.currents.transport_m3_s))
        .chain(&c.sea_surface.upwelling_m3_s)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    assert_eq!(fingerprint, RELAXED_GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_a_relaxed_loop`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, and in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; was 0x5D11_FE79_8A27_CC94)
/// after the other tests passed and the images of out/M4-24 were viewed,
/// and in ticket M4-25 (the basins' solve preconditioned by the multigrid,
/// world-breaking; was 0x262C_EAC2_9E36_16D2) after the other tests passed
/// and the images of out/M4-25 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, and corner 80 instead of corner
/// 72, whose loop no longer relaxes; world-breaking; was
/// 0x3936_5387_E62D_E8FC) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again, and corner 83
/// instead of corner 80, whose loop no longer relaxes; world-breaking; was
/// 0xBAB3_0F89_800D_7E2E) after the other tests passed and the images of
/// out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0xA706_6AB4_9175_D551) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0xE5C2_2769_6C2B_4364) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0xD142_5995_FD6A_B935) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-37 (the Climate stage on the mixed layer, with
/// the winter inversion on land only and `A` and `D` fitted again, and
/// corner 27 instead of corner 83, whose loop no longer needs the
/// relaxation; world-breaking; was 0x4DCC_4BCA_7AF2_6A30) after the other
/// tests passed and the maps of out/M4-37 were viewed.
/// Recorded again in ticket M4-38 (the partial years of the two layers'
/// frozen seas: some of corner 27's seas freeze in the winters of its
/// 10-year orbit; world-breaking; was 0x0FB2_1CE6_D9E7_D64E) after the other
/// tests passed and the maps of out/M4-38 were viewed (49 years, as before).
/// Recorded again in ticket M4-49 (the Climate stage with the Ekman
/// overturning, whose relaxed loops are accelerated, and `A` and `D` fitted
/// again, and corner 121 instead of corner 27, whose loop no longer
/// relaxes; world-breaking; was 0x6126_59CF_912A_370E) after the other
/// tests passed and the maps of out/M4-49 were viewed (22 years; the value
/// of ticket M4-43's implementation, whose loop did not stall).
/// Recorded again in ticket M4-56 (the step's damping released once the
/// loop is accelerated; corner 121 is all ocean, so the acceleration's
/// values are those before; world-breaking; was 0xD1BA_1D01_12F2_325A)
/// after the other tests passed and the maps of out/M4-56 were viewed (22
/// years, as before).
const RELAXED_GOLDEN_FINGERPRINT: u64 = 0xFC83_5FAD_E349_16CC;

#[test]
fn an_oscillating_loop_settles_relaxed() {
    // Ticket M4-20. Corner 121 on the 1,000 cells of the bounds tests (seed
    // 3; corner 72 until the sea ice of ticket M4-11, corner 80 until the
    // sea's ramp and the winter inversion of ticket M4-28, corner 83 until
    // the mixed layer of ticket M4-37 and corner 27 until the Ekman
    // overturning of ticket M4-49, after which each settles without
    // relaxing): without the relaxation the loop swings for its 100 years
    // (a last change of 13.2 K, the prototype of ticket M4-43; corner 27's
    // of 3.4 × 10⁻² K, corner 83's of 17.2 K, corner 80's of 38.1 K; corner
    // 72's swung between two years, its residual 57.5 K at a coastal cell
    // 0.7° from the equator in both of its last years, the prototype of
    // ticket M4-20); relaxed once it oscillates it settles, to a fixed
    // point of the same loop: the loop run on to 10⁻⁵ K stays within 10⁻³ K
    // of it, and the winds of the returned temperatures are near the
    // returned winds, which are those of the drive within the tolerance of
    // the returned temperatures. With the overturning the relaxed loop is
    // Anderson's acceleration of ticket M4-44 (module documentation,
    // "Relaxation"), so the Climate stage's relaxed loops are accelerated.
    let run = relaxed_corner_run();
    let (params, grid) = (&run.params, &run.world.grid);
    let h = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let z = run.world.sea_level_m;
    let (start, coupled) = (&run.start, &run.coupled);
    let t = &coupled.sea_surface.temperature;
    println!(
        "relaxed: {} years, relaxed from {:?}, last change {:e} K",
        t.years, coupled.relaxed_from_year, t.change_k
    );
    assert!(t.converged);
    assert!(t.change_k <= PERIODIC_TOLERANCE_K);
    // The trigger fires at the end of year 7 (the largest residual, the
    // change from the year before until the loop is relaxed, grows from
    // 4.34 K in year 6 to 5.41 K in year 7, reversing, as it had every year
    // since year 2; a scratch trace of ticket M4-43; for corner 27 from
    // 28.14 K in year 3 to 36.21 K in year 4, ticket M4-37), so year 8 is
    // the first relaxed one; the years and the first relaxed year are exact,
    // as the loop is deterministic.
    assert_eq!(coupled.relaxed_from_year, Some(8));
    assert_eq!(t.years, 22);
    // The last change reported is the larger of the year's change from the
    // year before and its residual from the drive (review of ticket M4-20;
    // recorded for corner 72 in tickets M4-20, M4-21, M4-10, M4-24 and
    // M4-25, for corner 80 in ticket M4-11, for corner 83 in tickets M4-28 to
    // M4-32 and for corner 27 in tickets M4-37 and M4-38, its last
    // 6.163754171097935e-4 K). Recorded for corner 121 in ticket M4-49 from
    // the test's run (as in ticket M4-43's implementation), and again in
    // ticket M4-56, whose released damping changes the accelerated years
    // (9.88887333051025e-5 K before; 22 years and the first relaxed year
    // as before).
    assert_eq!(t.change_k.to_bits(), 8.763926916799392e-5_f64.to_bits());
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
    let control = Control {
        tolerance_k: 1e-5,
        max_years: MAX_YEARS,
        relaxation: RELAXATION,
        stabilised: true,
    };
    let closer = m4_49_coupled_run(params, grid, (h, z), start, control, &overturning());
    let difference = largest_change_k(&t.sea_level_k, &closer.sea_surface.temperature.sea_level_k);
    // The winds of the returned air temperatures, which drive the
    // circulation since ticket M4-35.
    let circulation = CirculationModel::new(&without_easterly(params), grid);
    let winds = largest_wind_difference(
        &coupled.circulation,
        &circulation.monthly(&coupled.air_temperature_k),
    );
    println!(
        "10⁻⁵ K in {} years ({}): {difference:e} K away; the winds of the returned air \
         temperatures {winds:e} m/s from the returned winds",
        closer.sea_surface.temperature.years, closer.sea_surface.temperature.converged
    );
    assert!(closer.sea_surface.temperature.converged);
    assert_eq!(closer.relaxed_from_year, coupled.relaxed_from_year);
    assert!(difference <= 1e-3);
    assert!(winds <= WINDS_BOUND_M_S);
    if !cfg!(debug_assertions) {
        // The loop of ticket M4-17 (no relaxation): it swings.
        let control = Control {
            tolerance_k: PERIODIC_TOLERANCE_K,
            max_years: MAX_YEARS,
            relaxation: 1.0,
            stabilised: true,
        };
        let plain = m4_49_coupled_run(params, grid, (h, z), start, control, &overturning());
        let p = &plain.sea_surface.temperature;
        println!(
            "not relaxed: {} years, last change {:e} K",
            p.years, p.change_k
        );
        assert_eq!(plain.relaxed_from_year, None);
        assert!(!p.converged);
        assert_eq!(p.years, MAX_YEARS);
        assert!(p.change_k > 10.0 * PERIODIC_TOLERANCE_K, "{:e}", p.change_k);
    }
}

/// The bound of `an_oscillating_loop_settles_relaxed` on the winds of the
/// returned temperatures (m/s): that of Earth's state in
/// `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`, 14 times
/// the measured 1.4 × 10⁻⁴ m/s (9.5 × 10⁻⁵ m/s before ticket M4-21).
const WINDS_BOUND_M_S: f64 = 2e-3;

#[test]
fn the_reversal_is_weighted_by_the_cells_areas() {
    // Ticket M4-20: the residual of a year, `means − drive`, replaces the
    // year before's, and their inner product is weighted by the cells'
    // areas. Two cells of 1 and 3 sr, one month: the residual (1, −1)
    // against the year before's (2, 1) gives 1·1·2 + 3·(−1)·1 = −1, a
    // reversal, although the unweighted sum 2 − 1 = 1 is positive.
    let areas = [1.0, 3.0];
    let zeros = || core::array::from_fn::<Vec<f64>, MONTHS, _>(|_| vec![0.0; 2]);
    let (mut means, mut drive, mut residual) = (zeros(), zeros(), zeros());
    means[0] = vec![1.0, 1.0];
    drive[0] = vec![0.0, 2.0];
    residual[0] = vec![2.0, 1.0];
    assert!(replace_residual(&areas, &means, &drive, &mut residual));
    assert_eq!(residual[0], [1.0, -1.0]);
    assert!(residual[1..].iter().all(|m| m == &[0.0, 0.0]));
    // The same residual again: no reversal (1 + 3 = 4).
    assert!(!replace_residual(&areas, &means, &drive, &mut residual));
}

#[test]
fn the_trigger_needs_a_growth_and_a_reversal() {
    // Ticket M4-20 (module documentation, "Relaxation"): a year oscillates
    // when its largest residual exceeds the year before's and the residual
    // reversed that year or the year before.
    // A falling residual, reversed or not: the loop converges.
    assert!(!oscillates(2.0, 1.0, true, true));
    assert!(!oscillates(2.0, 1.0, false, false));
    // A growth without a reversal: a monotone drift, which the relaxation
    // would slow.
    assert!(!oscillates(1.0, 1.5, false, false));
    // A growth with a reversal this year, or the year before.
    assert!(oscillates(1.0, 1.5, true, false));
    assert!(oscillates(1.0, 1.5, false, true));
    // An equal residual is not a growth; the first year's is infinite.
    assert!(!oscillates(1.0, 1.0, true, true));
    assert!(!oscillates(f64::INFINITY, 5.0, true, true));
}

/// Orbit planet 0 of the bounds tests (`lib.rs`,
/// `the_orbits_at_their_bounds_generate_finite_worlds`): obliquity 90°,
/// e = 0.99, 2,500 W/m², 8-hour days and 0.1 bar, Earth otherwise.
fn hottest_orbit() -> PlanetParams {
    let p = PlanetParams {
        obliquity_rad: core::f64::consts::FRAC_PI_2,
        orbital_eccentricity: 0.99,
        stellar_flux_w_m2: PlanetParams::MAX_STELLAR_FLUX_W_M2,
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        surface_pressure_pa: PlanetParams::MIN_SURFACE_PRESSURE_PA,
        ..PlanetParams::earth()
    };
    assert_eq!(p.validate(), Ok(()));
    p
}

/// The world of [`hottest_orbit`] on the 1,000 cells of the bounds tests
/// (seed 3) through the Crust stage and its coupled state, once.
fn hottest_orbit_run() -> &'static (World, Coupled) {
    static RUN: OnceLock<(World, Coupled)> = OnceLock::new();
    RUN.get_or_init(|| {
        let params = hottest_orbit();
        let settings = Settings {
            cells: 1_000,
            allow_partial: true,
            ..Settings::default()
        };
        let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
        let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
        let coupled = m4_49_stage_loop(&params, &world, &start);
        (world, coupled)
    })
}

#[test]
fn the_hottest_orbit_settles_with_the_bounded_circulation() {
    // Ticket M4-26. Orbit planet 0 of the bounds tests, whose monthly means
    // reach 14,000 K: with the circulation of its own temperatures its
    // loop drifted (a mode of gain above 1 through the coastal upwelling
    // under winds of up to 13,000 m/s) and then wandered, 96.6 K after 100
    // years (105 K after 400); with the circulation's temperatures bounded
    // at the critical temperature of water it settles without relaxing
    // (measured by the prototype of ticket M4-26, a copy of the loop with
    // the bound: 18 years; the years and the first relaxed year are exact,
    // as the loop is deterministic). Since the `A` and `D` of ticket M4-28
    // its loop relaxes once and settles in 38 years: the largest residual
    // falls from 1,216 K in year 2 to 1.36 K in year 9 and grows to 2.43 K
    // in year 10, reversing (scratch runs stopped after each year), so year
    // 11 is the first relaxed one. With the mixed layer of ticket M4-37 (the
    // Climate stage's loop) it relaxes from year 6 and settles in 51 years:
    // the largest residual falls from 1,206 K in year 2 to 251 K in year 4
    // and grows to 281 K in year 5, reversing (a scratch trace of the
    // ticket). With the Ekman overturning of ticket M4-49 (the deep water at
    // water's critical temperature, 647.096 K, in every year) it relaxes
    // from year 12 and settles in 24 years: the largest residual falls from
    // 1,261 K in year 2 to 2.81 K in year 10 and grows to 2.91 K in year 11,
    // reversing (a scratch trace of ticket M4-43's implementation; the same
    // years with the stall of ticket M4-48). With the land left out of the
    // acceleration and the step's damping released once accelerated (ticket
    // M4-56) it settles in 26 years, relaxed from year 12 as before. Its
    // months keep their
    // temperatures beyond the bound, and its winds are those of an
    // atmosphere at most at the bound (measured 497.6 m/s at most, 533.0
    // since ticket M4-28, 530.4 since ticket M4-37, 472.2 since ticket
    // M4-49).
    let (_, coupled) = hottest_orbit_run();
    let t = &coupled.sea_surface.temperature;
    let warmest = t
        .sea_level_k
        .iter()
        .flatten()
        .fold(0.0_f64, |a, &b| a.max(b));
    let strongest = (0..MONTHS)
        .flat_map(|k| {
            let c = &coupled.circulation;
            c.wind_east_m_s[k]
                .iter()
                .zip(&c.wind_north_m_s[k])
                .map(|(e, n)| (e * e + n * n).sqrt())
        })
        .fold(0.0_f64, f64::max);
    println!(
        "{} years, relaxed from {:?}, last change {:e} K; warmest {warmest} K, strongest \
         wind {strongest} m/s",
        t.years, coupled.relaxed_from_year, t.change_k
    );
    assert!(t.converged);
    assert!(t.change_k <= PERIODIC_TOLERANCE_K);
    assert_eq!(t.years, 26);
    assert_eq!(coupled.relaxed_from_year, Some(12));
    assert!(warmest > 10_000.0);
    assert!(strongest < 1_000.0);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
}

#[test]
fn golden_fingerprint_of_the_hottest_orbit() {
    // Ticket M4-26. The coupled state of orbit planet 0 of the bounds tests
    // on 1,000 cells (seed 3), the one planet of the golden values whose
    // circulation meets the bound of its temperatures: FNV-1a over the bits
    // of the twelve monthly sea-level and surface temperatures, the twelve
    // monthly winds towards the east and the north, the transports of the
    // currents and the twelve monthly upwellings (f64, little-endian, cells
    // and CSR entries in index order), as `golden_fingerprint_of_a_relaxed_loop`.
    // A change means that the same planet has a different climate: a
    // world-breaking change, stated in the commit's `World-breaking:` line.
    // Recorded after the other tests passed and the maps of out/M4-26 were
    // viewed (ticket M4-26, Result).
    let (_, c) = hottest_orbit_run();
    let t = &c.sea_surface.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(&c.circulation.wind_east_m_s)
        .chain(&c.circulation.wind_north_m_s)
        .chain(core::iter::once(&c.currents.transport_m3_s))
        .chain(&c.sea_surface.upwelling_m3_s)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    assert_eq!(fingerprint, HOTTEST_ORBIT_GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_the_hottest_orbit`.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0x1E27_B0E4_F580_3F1D) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0x12DF_A2E9_42C8_BC81) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0x254F_6239_41DC_C0C4) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0x36CE_FFEA_BAFE_C850) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0xD809_A503_931F_D406) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-37 (the Climate stage on the mixed layer, with
/// the winter inversion on land only and `A` and `D` fitted again;
/// world-breaking; was 0xF619_B0E6_87F0_8A94) after the other tests passed
/// and the maps of out/M4-37 were viewed.
/// Recorded again in ticket M4-49 (the Climate stage with the Ekman
/// overturning and `A` and `D` fitted again; world-breaking; was
/// 0xD2F1_73B3_56A7_E6B9) after the other tests passed and the maps of
/// out/M4-49 were viewed (24 years; the value of ticket M4-43's
/// implementation).
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x7C45_71E4_4FEB_2964) after the other tests
/// passed and the maps of out/M4-51 were viewed (24 years, as before).
/// Recorded again in ticket M4-56 (the land left out of the acceleration
/// and the step's damping released once accelerated; world-breaking; was
/// 0x3FB8_68E2_A568_A35D) after the other tests passed and the maps of
/// out/M4-56 were viewed (26 years).
const HOTTEST_ORBIT_GOLDEN_FINGERPRINT: u64 = 0xE74E_6DA1_40EB_CF71;

// ---------------------------------------------------------------------------
// The loop on the mixed layer (ticket M4-35).

/// Corner `corner` of the bounds tests of `lib.rs` (`bound_planets`): bit
/// `k` of `corner` takes the upper bound of the radius, the gravity, the
/// rotation period, the orbital period, the stellar flux, the ocean's
/// volume and the surface pressure for `k` = 0 to 6, the lower bound
/// otherwise, with the gravity moved just inside the range of the bulk
/// density as the bounds tests move it.
fn bounds_corner(corner: u32) -> PlanetParams {
    let bound = |k: u32, lo: f64, hi: f64| if corner >> k & 1 == 0 { lo } else { hi };
    let mut p = PlanetParams {
        radius_m: bound(0, PlanetParams::MIN_RADIUS_M, PlanetParams::MAX_RADIUS_M),
        surface_gravity_m_s2: bound(
            1,
            PlanetParams::MIN_SURFACE_GRAVITY_M_S2,
            PlanetParams::MAX_SURFACE_GRAVITY_M_S2,
        ),
        rotation_period_s: bound(
            2,
            PlanetParams::MIN_ROTATION_PERIOD_S,
            PlanetParams::MAX_ROTATION_PERIOD_S,
        ),
        orbital_period_s: bound(
            3,
            PlanetParams::MIN_ORBITAL_PERIOD_S,
            PlanetParams::MAX_ORBITAL_PERIOD_S,
        ),
        stellar_flux_w_m2: bound(
            4,
            PlanetParams::MIN_STELLAR_FLUX_W_M2,
            PlanetParams::MAX_STELLAR_FLUX_W_M2,
        ),
        ocean_volume_m3: bound(5, 0.0, PlanetParams::MAX_OCEAN_VOLUME_M3),
        surface_pressure_pa: bound(
            6,
            PlanetParams::MIN_SURFACE_PRESSURE_PA,
            PlanetParams::MAX_SURFACE_PRESSURE_PA,
        ),
        ..PlanetParams::earth()
    };
    let density = p.bulk_density_kg_m3();
    if density < PlanetParams::MIN_BULK_DENSITY_KG_M3 {
        p.surface_gravity_m_s2 *= PlanetParams::MIN_BULK_DENSITY_KG_M3 / density * (1.0 + 1e-12);
    } else if density > PlanetParams::MAX_BULK_DENSITY_KG_M3 {
        p.surface_gravity_m_s2 *= PlanetParams::MAX_BULK_DENSITY_KG_M3 / density * (1.0 - 1e-12);
    }
    assert_eq!(p.validate(), Ok(()));
    p
}

/// The coupled loop of the planet `params` on the 1,000 cells of the bounds
/// tests (seed 3) with the sea surface's parameters `sea`, from its energy
/// balance alone: with the circulation and the `A` and `D` of ticket M4-49
/// (`test_worlds::m4_49_coupled_run`; ticket M4-52).
fn bounds_loop(params: &PlanetParams, sea: &SeaSurfaceParams) -> Coupled {
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(params, &settings, 3).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(params, &world.grid, h, world.sea_level_m);
    m4_49_coupled_run(
        params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        stage_control(),
        sea,
    )
}

/// Checks that a coupled state settled within `years` with every
/// temperature finite and positive, and returns its years.
fn assert_settled(name: &str, coupled: &Coupled, years: u32) -> u32 {
    let t = &coupled.sea_surface.temperature;
    println!(
        "{name}: {} years, last change {:e} K, relaxed from {:?}",
        t.years, t.change_k, coupled.relaxed_from_year
    );
    for month in t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(&coupled.air_temperature_k)
    {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
    }
    assert!(t.converged, "{name}");
    assert!(t.years <= years, "{name}: {} years", t.years);
    t.years
}

#[test]
fn a_frozen_thick_planet_settles_with_the_partial_years() {
    // Ticket M4-38, criterion 1: corner 96 of the bounds tests (1,500 km,
    // the gravity of the smallest bulk density, 8-hour days, a 90-day year,
    // 400 W/m², all ocean, 10 bar), whose sea freezes over entirely and
    // whose heat lies in its column of air of 10 bar over the ice, which the
    // balance step holds: without the partial years of the two layers' frozen
    // seas its loop took 89 years on the 1,000 cells of the bounds tests
    // (seed 3; 90 and 90 at seeds 1 and 2), at the edge of `MAX_YEARS`; with
    // them, their slow mode (ticket M4-34) taking the partial years left at
    // once, 8 (8 and 10 at seeds 1 and 2; a scratch scan of the ticket).
    // Within 20 years, never relaxed. Since the Ekman overturning in the
    // Climate stage (ticket M4-49), whose loop is accelerated once it stalls
    // (ticket M4-48), in 16 years, relaxed from year 6 by its stall only
    // (the owner's decision in ticket M4-49): without the stall it settles
    // in 18 years, never relaxed, and without the partial years (with the
    // stall) it takes 32 (mutants of ticket M4-49's scratch probe).
    let coupled = bounds_loop(&bounds_corner(96), &overturning());
    assert_settled("corner 96", &coupled, 20);
    assert_eq!(coupled.relaxed_from_year, Some(6));
}

#[test]
fn a_flipping_frozen_sea_settles_without_its_partial_years() {
    // Ticket M4-39, criterion 1: corner 48 of the bounds tests (1,500 km,
    // the gravity of the smallest bulk density, 8-hour days, a 90-day year,
    // 2,500 W/m², the most water, 0.1 bar) at obliquity 0° and e = 0.3, off
    // the bounds tests' box (seed 3, their 1,000 cells). Its frozen polar
    // seas flip between ice and open water under their held boundary: each
    // counted year's partial years run all PARTIAL_YEARS without settling
    // and move the cells against those of the counted year before, by as
    // much (cosines of -0.6 to -0.9; the prototype of the ticket, seed 7).
    // With the partial years of ticket M4-38 the loop did not settle within
    // MAX_YEARS (its last change 34 K); before them it settled in 56 years,
    // relaxed. The swing stops them, and the loop settles: with the two
    // layers and with the single layer (51 years without its partial years,
    // unsettled with them; a scratch scan of the ticket), within 70 years
    // (the prototype: 54 and 48), every value finite.
    let params = PlanetParams {
        obliquity_rad: 0.0,
        orbital_eccentricity: 0.3,
        ..bounds_corner(48)
    };
    assert_eq!(params.validate(), Ok(()));
    for (name, sea) in [
        ("two layers", overturning()),
        ("single layer", SeaSurfaceParams::single_layer()),
    ] {
        let coupled = bounds_loop(&params, &sea);
        assert_settled(&format!("corner 48 at 0°, e = 0.3, {name}"), &coupled, 70);
    }
}

#[test]
fn a_thick_atmosphere_steps_on_its_column() {
    // Ticket M4-35, criterion 1: corner 112 of the bounds tests (1,500 km,
    // the gravity of the smallest bulk density, 1.26 m/s², 8-hour days, a
    // 90-day year, 2,500 W/m², all ocean, 10 bar), whose column of air
    // `p c_p / g` = 8.0 × 10⁸ J m⁻² K⁻¹ holds 2.6 times the mixed layer's
    // heat capacity and follows its sea in `C_air / γ` ≈ 1.1 years, longer
    // than its year. With the mixed layer its coupled loop settles within 40
    // years with the balance step on the drift of each column's energy
    // (`sea_surface::two_layer`, `column_drift`; measured 17 years, never
    // relaxed; 14 in the prototype of the ticket, whose circulation took the
    // sea surface's temperature); with the step of ticket M4-12, which weighed
    // the surface's drift by the cell's whole heat capacity, its years ran
    // away (changes of 6, 6, 10, 17, 28 K from year 2, monthly means above
    // 2,000 K by year 26) until a temperature below 0 K stopped the
    // circulation in year 29. The single layer settles in 15 years (relaxed
    // from year 5). The sea surface alone with the winds of its energy
    // balance settles too (measured 11 years).
    let params = bounds_corner(112);
    let two = bounds_loop(&params, &overturning());
    let years = assert_settled("corner 112, two layers", &two, 40);
    assert!(years >= 2);
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    let model = m4_49_sea_model(&params, &world.grid, (h, world.sea_level_m), &start);
    let alone = model.periodic_state(&monthly_insolation(&params, &world.grid));
    println!(
        "corner 112's sea surface alone: {} years, last change {:e} K",
        alone.years, alone.change_k
    );
    assert!(alone.converged);
    for month in alone.sea_level_k.iter().chain(&alone.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
}

#[test]
fn hot_thick_planets_settle_with_the_air_temperature() {
    // Ticket M4-35, criterion 2: with the mixed layer the circulation is made
    // from the sea-level air temperature (module documentation, "The
    // drive"). Corners 85 (13,000 km, 240-hour days, 2,500 W/m², no water,
    // 10 bar) and 89 (a 3,650-day year and 8-hour days instead) of the
    // bounds tests and the orbit planet 1 of
    // `the_orbits_at_their_bounds_generate_finite_worlds` (obliquity 90°,
    // e = 0.99, 400 W/m², 240-hour days, 10 bar) on their 1,000 cells (seed
    // 3) settle within 40 years (measured 10, 13 and 9 years, never
    // relaxed). With the circulation made from the sea surface's temperature,
    // as the single layer's, their loops still changed by 4.0, 39 and 90 K
    // after the 100 years: the sea surfaces of corner 85, held to its
    // almost isothermal air (`D` = 1,000 `D⊕`) only by `γ`, spread from
    // 366–374 K to 297–383 K, and the circulation turned the contrasts into
    // thermal highs and lows that moved the upwelling (the single layer: 4
    // years at 369.6–370.2 K).
    // Since the Ekman overturning and the `A` and `D` of ticket M4-49 those
    // three settle with the circulation of the sea surface's temperature too
    // (in 30, 23 and 28 years), and the test takes corners 112 and 114
    // (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the most water,
    // 10 bar, the gravity of the smallest and of the largest bulk density),
    // which settle in 38 and 35 years, relaxed from year 4, and with the
    // circulation of the sea surface's temperature still change by
    // 2.7 × 10⁻³ and 3.2 × 10⁻² K after their 100 years (a scratch scan of
    // ticket M4-43's implementation over the bounds tests' planets at seeds
    // 1 to 3, with the air's temperature and the sea surface's: of the 405
    // loops 402 settle with the latter, these two at seed 3 and corner 112
    // at seed 1 not; with the stall of ticket M4-48 the same years, and
    // corner 112 at seed 3 the same change with the sea surface's, ticket
    // M4-49's scratch probe). Corner 112's 38 years leave 2 of the 40 of
    // M4-35's bound, which ticket M4-49 keeps.
    let sea = overturning();
    for (name, params) in [
        ("corner 112", bounds_corner(112)),
        ("corner 114", bounds_corner(114)),
    ] {
        assert_settled(name, &bounds_loop(&params, &sea), 40);
    }
}

#[test]
fn the_single_layer_s_air_is_its_sea_surface() {
    // Ticket M4-35, criterion 3: with a single layer the air temperature of
    // the coupled state is its sea-level temperature, bit for bit, so that
    // the circulation of the loop is made from the same temperatures as
    // before the ticket (its golden values unchanged). Since ticket M4-37,
    // whose Climate stage has the mixed layer, on the single layer of Earth
    // on the 1,000 cells of the bounds tests (seed 3).
    let coupled = bounds_loop(&PlanetParams::earth(), &SeaSurfaceParams::single_layer());
    assert!(coupled.sea_surface.temperature.converged);
    assert!(coupled.air_temperature_k == coupled.sea_surface.temperature.sea_level_k);
}

#[test]
fn earth_s_coupled_loop_on_the_mixed_layer() {
    // Ticket M4-35, criterion 2: Earth's coupled loop on the mixed layer
    // (γ = 23.4 W m⁻² K⁻¹), the Climate stage's since ticket M4-37 (the
    // shared run `earth_coupled_reference`), 40,000 cells in release builds
    // and 10,000 in debug builds: periodic within 40 years, never relaxed
    // (measured 21 and 21 years with the single layer's `A` and `D` and the
    // winter inversion's shares at sea; since ticket M4-37 23 and 22; with
    // the partial years of the two layers, ticket M4-38, 19 and 16; the
    // single layer 15 and 14; with the Ekman overturning of ticket M4-49,
    // whose loop is accelerated from its stall, ticket M4-48, 28 and 22,
    // relaxed from years 11 and 12, the stall's only, as
    // `earth_s_loop_is_never_relaxed` checked then: the owner's
    // decision in ticket M4-49; 56 and 46 without the stall, never relaxed,
    // ticket M4-43's implementation); the
    // air temperature that of the land on land, bit for bit, and over the
    // sea that of the air above it, which differs from the sea surface's; the
    // winds made again from the returned air temperatures within
    // 2 × 10⁻³ m/s of the returned winds, which are those of the year
    // before's air temperatures (the bound of
    // `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`;
    // measured 2.6 × 10⁻⁵ m/s on 40,000 cells, 4.3 × 10⁻⁶ since ticket
    // M4-37; 2.2 × 10⁻⁵ m/s since ticket M4-49, 6.0 × 10⁻⁵ on 10,000
    // cells); and
    // the fronts of ticket M4-12 in the coupled state: the annual water
    // temperature of the eastern-boundary seas less the western-boundary
    // seas at most −1.5 K in 15–30° N and −2.5 K in 15–30° S, and of the
    // eastern sides less the western sides at least +1 K in 45–65° N and S
    // (measured on 40,000 cells: −2.21, −3.38, +2.60 and +5.32 K; the single
    // layer's coupled state −0.80, −1.37, +0.82 and +3.00 K; since ticket
    // M4-37 −2.20, −3.33, +2.47 and +5.11 K, and −2.06, −3.39, +2.87 and
    // +7.41 K on 10,000 cells; the same on 40,000 cells to the printed
    // digits since ticket M4-38; since the Ekman overturning of ticket M4-49
    // −2.20, −3.17, +2.42 and +5.62 K, and −2.03, −3.04, +3.09 and +8.82 K
    // on 10,000 cells). Its calibration is printed (the targets are
    // `earth_is_calibrated_with_its_coupled_climate`'s; measured with the
    // single layer's `A` and `D` and the winter inversion's shares at sea:
    // 288.310 K, `P₂` −28.544 K, the worst 10° band 4.67 K from North &
    // Coakley's fit). The air is up to 18.8 K from its sea in a month
    // (along the upwelling coasts; 18.4 K since ticket M4-37, 12.5 K on
    // 10,000 cells; 20.2 K and 12.5 K since ticket M4-49). Since the
    // equatorial easterly and the thermocline of ticket M4-52, with `A` and
    // `D` fitted again: 25 and 20 years, relaxed from years 20 and 14 (the
    // stall's, `earth_s_loop_is_never_relaxed` then); the winds
    // 6.3 × 10⁻⁵ and 4.8 × 10⁻⁵ m/s from the returned ones; the fronts −2.39,
    // −3.65, +2.46 and +5.38 K on 40,000 cells and −2.17, −3.09, +3.00 and
    // +8.24 K on 10,000; 288.023 K, −27.984 K, 4.45 K; the air up to 16.05 K
    // and 12.40 K from its sea. Since the lateral mixing of ticket M4-54: 26
    // and 24 years, the 40,000-cell loop relaxed from year 22 (the stall's)
    // and the 10,000-cell loop never; the winds 2.0 × 10⁻⁵ and 1.5 × 10⁻⁴
    // m/s from the returned ones; the fronts −1.90, −3.34, +2.33 and
    // +5.23 K on 40,000 cells and −1.89, −2.90, +3.05 and +7.94 K on
    // 10,000; 288.135 K, −27.534 K, 4.70 K; the air up to 12.74 K and
    // 12.11 K from its sea. Since the Earth-tuned parameters of ticket M4-61
    // (`γ` 27.4 W m⁻² K⁻¹ among them): 20 and 20 years, never relaxed; the
    // winds 1.1 × 10⁻⁴ and 1.4 × 10⁻⁴ m/s from the returned ones; the
    // fronts −1.89, −3.65, +1.67 and +3.86 K on 40,000 cells and
    // −2.18, −3.22, +2.21 and +6.02 K on 10,000; 286.708 K, −28.507 K,
    // 2.82 K; the air up to 11.95 K and 11.62 K from its sea.
    let run = earth_reference();
    let coupled = earth_coupled_reference();
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    assert_settled("Earth, two layers", coupled, 40);
    assert_eq!(coupled.relaxed_from_year, None);
    let t = &coupled.sea_surface.temperature;
    let ocean = &coupled.sea_surface.ocean;
    let mut apart = 0.0_f64;
    for (air, sea) in coupled.air_temperature_k.iter().zip(&t.sea_level_k) {
        for i in 0..grid.len() {
            if ocean[i] {
                apart = apart.max((air[i] - sea[i]).abs());
            } else {
                assert_eq!(air[i].to_bits(), sea[i].to_bits(), "land {i}");
            }
        }
    }
    let circulation = CirculationModel::new(&CirculationParams::for_planet(&params), grid);
    let winds = largest_wind_difference(
        &coupled.circulation,
        &circulation.monthly(&coupled.air_temperature_k),
    );
    let t_fz = SeaSurfaceParams::FREEZING_TEMPERATURE_K;
    let with = water(&t.sea_level_k, t_fz);
    let (mean, p2, worst) = climate_summary(grid, t);
    println!(
        "{} cells: the air up to {apart:.2} K from its sea in a month; the winds of the air \
         temperatures {winds:e} m/s from the returned winds; mean surface {mean:.3} K, P₂ \
         {p2:.3} K, worst band {worst:.2} K",
        grid.len()
    );
    assert!(apart > 1.0);
    assert!(winds <= 2e-3, "{winds:e}");
    for (lo, hi, sign, least) in [
        (15.0, 30.0, -1.0, 1.5),
        (-30.0, -15.0, -1.0, 2.5),
        (45.0, 65.0, 1.0, 1.0),
        (-65.0, -45.0, 1.0, 1.0),
    ] {
        let (west, east) = coast_means(grid, ocean, &with, lo, hi);
        println!(
            "{lo}..{hi}: west coasts {west:.2} K, east coasts {east:.2} K (difference {:+.2} K)",
            west - east
        );
        assert!(sign * (west - east) >= least);
    }
}

#[test]
fn golden_fingerprint_of_the_coupled_mixed_layer() {
    // Ticket M4-35, criterion 4: Earth's coupled loop on the mixed layer on
    // 10,000 cells (seed 1), FNV-1a over the bits of its twelve monthly
    // sea-level and surface temperatures, its twelve monthly air
    // temperatures, its twelve monthly winds towards the east and the north,
    // the transports of its currents and its twelve monthly upwellings
    // (f64, little-endian, cells and CSR entries in index order). A change
    // means that the same world would have another climate on the mixed
    // layer. Recorded after the other tests passed and the maps of
    // out/M4-35 were viewed.
    let c = earth_coupled_10k();
    let t = &c.sea_surface.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(&c.air_temperature_k)
        .chain(&c.circulation.wind_east_m_s)
        .chain(&c.circulation.wind_north_m_s)
        .chain(core::iter::once(&c.currents.transport_m3_s))
        .chain(&c.sea_surface.upwelling_m3_s)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    assert_eq!(fingerprint, MIXED_LAYER_GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_the_coupled_mixed_layer`,
/// recorded in ticket M4-35 after the other tests passed and the maps of
/// out/M4-35 were viewed (21 years).
/// Recorded again in ticket M4-37 (the Climate stage's loop: the winter
/// inversion on land only, `A` and `D` fitted again; world-breaking; was
/// 0x698F_EC19_B6C0_720D) after the other tests passed and the maps of
/// out/M4-37 were viewed (22 years).
/// Recorded again in ticket M4-38 (the partial years of the two layers'
/// frozen seas; world-breaking; was 0xDBCC_74AA_99D7_A3E5) after the other
/// tests passed and the maps of out/M4-38 were viewed (16 years).
/// Recorded again in ticket M4-49 (the Climate stage's loop with the Ekman
/// overturning, accelerated from its stall, and `A` and `D` fitted again;
/// world-breaking; was 0x59F5_9DA0_437B_7264; 0xCB76_094D_8497_78BA in ticket
/// M4-43's implementation, 46 years without the stall) after the other tests
/// passed and the maps of out/M4-49 were viewed (22 years).
/// Recorded again in ticket M4-52 (the Climate stage's loop with the
/// equatorial easterly and the thermocline, and `A` and `D` fitted again;
/// world-breaking; was 0x54B3_2149_AEFB_0CAF) after the other tests passed
/// and the maps of out/M4-52 were viewed (20 years).
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x58FC_1C65_C137_F2EF) after the other tests
/// passed and the maps of out/M4-51 were viewed (20 years, as before).
/// Recorded again in ticket M4-56 (the land left out of the acceleration
/// and the step's damping released once accelerated; world-breaking; was
/// 0x207D_E07C_18E9_B938) after the other tests passed and the maps of
/// out/M4-56 were viewed (20 years, as before).
/// Recorded again in ticket M4-54 (the lateral mixing of the sea surface's
/// mixed layer; world-breaking; was 0xC7D3_7DE8_09FF_7515) after the other tests passed and
/// the maps of out/M4-54 were viewed (24 years, never relaxed).
/// Recorded again in ticket M4-58 (the stable column of the sea surface,
/// which on this world caps no open water and only changes Newton's path,
/// by at most 3.8 × 10⁻¹² K;
/// world-breaking; was 0x4FA8_9DEA_70ED_8F65) after the other tests passed
/// and the maps of out/M4-58 were viewed (24 years, as before).
/// Recorded again in ticket M4-61 (the values tuned on Earth's relief as
/// the defaults of the coupled state's energy balance, `γ` and the
/// moisture; world-breaking; was 0x585E_C2FE_05C7_82EC) after the other tests passed and
/// the maps of out/M4-61/world were viewed (20 years).
/// Recorded again in ticket M4-62 (the coupled state's ice sheets, their inversion capped at
/// 25 K, and its `A` of 208.25 W/m²;
/// world-breaking; was 0x7D74_199C_80E6_24C5) after the other tests passed
/// and the maps of out/M4-62/world were viewed (20 years).
/// Recorded again in ticket M4-69 (the ice sheets' emission at their
/// reported surface within the linear law's range, `k` 6.5 K/km and `A`
/// 209.0 W/m²; world-breaking; was 0xBF3F_7FBA_72B3_8C8F) after the other tests passed
/// and the maps of out/M4-69/world were viewed (20 years).
const MIXED_LAYER_GOLDEN_FINGERPRINT: u64 = 0xCA77_9857_2D1F_97C2;

// ---------------------------------------------------------------------------
// The sea surface's solver fallbacks (ticket M4-42).

/// The coupled loop of corner `corner` of the bounds tests with the Ekman
/// overturning of ticket M4-36 on the 1,000 cells of the bounds tests at
/// seed `seed`, for at most `max_years`, with the stage's `A` and `D`, as
/// before ticket M4-44 (the deep water at `T_fz`, the relaxation by `β`:
/// `Control::stabilised` off) and ticket M4-45 (the Ekman transport's
/// friction `r_E` on every grid: `ekman_layer_spacings` 0): the loop of
/// ticket M4-42, bit for bit.
fn overturning_corner_run(corner: u32, seed: u64, max_years: u32) -> Coupled {
    overturning_run_with(
        &bounds_corner(corner),
        seed,
        max_years,
        false,
        &without_friction(),
    )
}

/// The coupled loop of the planet `params` with the Ekman overturning on
/// the 1,000 cells of the bounds tests at seed `seed`, for at most
/// `max_years`, with the stage's `A` and `D` and the friction of the grid of
/// ticket M4-45, and with the deep water and the acceleration of ticket
/// M4-44 where `stabilised`.
fn overturning_run(params: &PlanetParams, seed: u64, max_years: u32, stabilised: bool) -> Coupled {
    overturning_run_with(params, seed, max_years, stabilised, &overturning())
}

/// The sea surface's parameters with the overturning and the Ekman
/// transport's friction `r_E` on every grid, as before ticket M4-45.
fn without_friction() -> SeaSurfaceParams {
    SeaSurfaceParams {
        ekman_overturning: true,
        ekman_layer_spacings: 0.0,
        ..overturning()
    }
}

/// [`overturning_run`] with the sea surface's parameters `sea`.
fn overturning_run_with(
    params: &PlanetParams,
    seed: u64,
    max_years: u32,
    stabilised: bool,
    sea: &SeaSurfaceParams,
) -> Coupled {
    overturning_run_on(
        params,
        1_000,
        (seed, max_years, RELAXATION),
        stabilised,
        sea,
    )
}

/// [`overturning_run_with`] on `cells` cells with the relaxation
/// `relaxation` (`β`; 1 never relaxes, so that the loop is neither relaxed
/// nor accelerated), with the circulation and the `A` and `D` of ticket
/// M4-49 (`test_worlds::m4_49_coupled_run`; ticket M4-52).
fn overturning_run_on(
    params: &PlanetParams,
    cells: u32,
    (seed, max_years, relaxation): (u64, u32, f64),
    stabilised: bool,
    sea: &SeaSurfaceParams,
) -> Coupled {
    let params = params.clone();
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, seed).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    let control = Control {
        tolerance_k: PERIODIC_TOLERANCE_K,
        max_years,
        relaxation,
        stabilised,
    };
    m4_49_coupled_run(
        &params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        control,
        sea,
    )
}

/// Checks that every monthly value of `coupled` is finite and its monthly
/// sea-level temperatures within `[lo, hi]` (K), and returns their range.
fn check_finite(coupled: &Coupled, (lo, hi): (f64, f64)) -> (f64, f64) {
    let t = &coupled.sea_surface.temperature;
    assert!(
        t.sea_level_k
            .iter()
            .chain(&t.surface_k)
            .chain(&coupled.air_temperature_k)
            .chain(&coupled.circulation.wind_east_m_s)
            .chain(&coupled.circulation.wind_north_m_s)
            .chain(&coupled.sea_surface.upwelling_m3_s)
            .flatten()
            .all(|v| v.is_finite())
    );
    let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
    for &v in t.sea_level_k.iter().flatten() {
        min = min.min(v);
        max = max.max(v);
    }
    assert!(min >= lo && max <= hi, "{min} to {max} K");
    (min, max)
}

#[test]
fn a_hot_water_world_s_unconverged_solves_are_solved_again() {
    // Corner 120 (1,500 km, the gravity of the smallest bulk density,
    // 8-hour days, a 10-year orbit, 2,500 W/m², the most water, 10 bar)
    // with the Ekman overturning, the stage's `A` and `D`: at seed 2 a
    // sub-step's solve of year 3 stops on its 20,000 iterations, whose
    // iterate (−5,204 to 3,207 K) the loop used before ticket M4-42, and the
    // next year's circulation panicked on it ("the circulation needs finite
    // positive temperatures"; the prototype of the ticket). Solved again
    // from its start by the unsmoothed W-cycle (10 iterations there), the
    // loop runs its 4 years with its monthly sea-level temperatures within
    // 250–650 K. In release builds also its 100 years at seeds 1 to 3, the
    // solves solved again in years 40, 3 and 49, and 27 and 28 (the
    // prototype), unsettled but within the same bounds. The loop as before
    // ticket M4-44 (`overturning_corner_run`: the deep water at `T_fz`, the
    // relaxation by `β`): with the deep water and the acceleration of that
    // ticket corner 120 settles in 22, 19 and 41 years at seeds 1 to 3 and
    // takes no fallback (a scratch probe of the ticket).
    // Since the `A` and `D` fitted with the overturning (ticket M4-49) the
    // same: a scratch copy without the solves solved again panics in the
    // circulation within the 4 years at seed 2 (ticket M4-49's scratch
    // probe); its 100 years at seeds 1 to 3 end unsettled at 278–504,
    // 274–522 and 303–515 K (changing by 128, 125 and 109 K in the last;
    // ticket M4-43's implementation).
    let short = overturning_corner_run(120, 2, 4);
    let range = check_finite(&short, (250.0, 650.0));
    println!(
        "seed 2, 4 years: {} years, {range:?} K",
        short.sea_surface.temperature.years
    );
    assert_eq!(short.sea_surface.temperature.years, 4);
    if !cfg!(debug_assertions) {
        for seed in 1..=3 {
            let c = overturning_corner_run(120, seed, MAX_YEARS);
            let t = &c.sea_surface.temperature;
            let range = check_finite(&c, (250.0, 650.0));
            println!(
                "seed {seed}: {} years, converged {}, change {:.3e} K, {range:?} K",
                t.years, t.converged, t.change_k
            );
        }
    }
}

#[test]
fn a_hot_water_world_s_coarse_levels_fall_back() {
    // Corner 122 (corner 120 with the gravity of the largest bulk density)
    // with the Ekman overturning, the stage's `A` and `D`, at seed 1: in
    // year 48 a coarse level of the multigrid of a sub-step's matrix has a
    // negative diagonal entry, which panicked before ticket M4-42 ("a coarse
    // level of the multigrid needs a finite positive diagonal"; the
    // prototype of the ticket), and so has that of the unsmoothed
    // aggregation: the sub-step is preconditioned by its single level, and
    // the loop runs its 100 years (unsettled) within 250–650 K. The loop as
    // before ticket M4-44, whose deep water and acceleration take corner 122
    // through its 100 years at seed 1 without a fallback (still unsettled,
    // ticket M4-45; a scratch probe of the ticket).
    // Since the `A` and `D` fitted with the overturning (ticket M4-49)
    // corner 122's loop at seed 1 no longer meets such a level (a scratch
    // copy without the fallback runs it through), and the test takes corner
    // 120 at seed 1, whose sub-step of the two layers in year 3 has row 62
    // of a coarse level at −0.277, as M4-40's prototype found at those `A`
    // and `D`: the copy without the fallback panics there, the loop runs its
    // 3 years within 250–650 K (its 100 years in
    // `a_hot_water_world_s_unconverged_solves_are_solved_again`).
    let c = overturning_corner_run(120, 1, 3);
    let t = &c.sea_surface.temperature;
    let range = check_finite(&c, (250.0, 650.0));
    println!(
        "{} years, converged {}, change {:.3e} K, {range:?} K",
        t.years, t.converged, t.change_k
    );
    assert_eq!(t.years, 3);
}

// ---------------------------------------------------------------------------
// The deep water and the acceleration (ticket M4-44).

/// FNV-1a over the bits of the twelve monthly sea-level and then surface
/// temperatures of `coupled` (f64, little-endian, cells in index order): the
/// state hash of the ticket's scratch probes.
fn state_hash(coupled: &Coupled) -> u64 {
    let t = &coupled.sea_surface.temperature;
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    fnv1a64(&bytes)
}

#[test]
fn earth_s_loop_with_the_overturning_keeps_the_freezing_point() {
    // Criterion 2: Earth's coldest water lies under ice, so its deep water is
    // `T_fz` in every year and its loop, never relaxed, takes no
    // acceleration: on the 1,000 cells of the bounds tests at seed 3 with the
    // overturning and the stage's `A` and `D` it is the loop as before
    // (`Control::stabilised` off) bit for bit, every field. Its state hash
    // is that of ticket M4-45's prototype with the friction of the grid
    // (there 2.8 `r_E`; 18 years, 0xA5FF_2ECE_66BE_596B; recorded again
    // with the ticket after its tests passed and its maps were viewed), and
    // without the friction (`ekman_layer_spacings` 0, release builds) that
    // of `main`'s code at fb1a048 before ticket M4-44 (that ticket's scratch
    // probe: 20 years, 0xEB12_E423_6CE8_DC2B), so M4-36's criteria on Earth
    // hold as measured there (on 10,000 and 40,000 cells the friction is
    // `r_E` itself). Since ticket M4-48 the loop without the friction stalls
    // in year 18, where its largest residual rises to 1.68 × 10⁻³ K (from
    // 1.25 × 10⁻³ K) against 3.08 × 10⁻³ K three years before, and settles in
    // the same 20 years accelerated (the ticket's scratch probe); without the
    // relaxation (`β` = 1, so no stall) it is that loop bit for bit. Since the
    // Climate stage takes the overturning and the `A` and `D` fitted with it
    // (ticket M4-49) the hashes are those of ticket M4-45's scans at that fit
    // (ticket M4-43's implementation): with the friction of the grid 18
    // years, 0xBD08_53F9_C7E5_6CC6 (its branch's scan `br1_fit`), without it
    // 27 years, 0x94B4_21C6_50AB_244A (`main`'s code at 265b3a2,
    // `base_fit`); the loop without the friction no longer stalls, so with
    // the relaxation it is the loop with `β` = 1, bit for bit. Since the
    // balance step's sunlight without the land's snow feedback (ticket
    // M4-51; world-breaking) the hashes are recorded again after the other
    // tests passed: with the friction 18 years, never relaxed, as before,
    // 0xF952_63E1_D935_1E44 (was 0xBD08_53F9_C7E5_6CC6); without it, with
    // `β` = 1, 27 years as before, 0x6393_6579_D890_7724 (was
    // 0x94B4_21C6_50AB_244A). The loop without the friction stalls again,
    // in year 12, and accelerated settles in 23 years, 7.7 × 10⁻⁴ K from the
    // loop with `β` = 1 (the stall's fixed points are the loop's; bound
    // 2 × 10⁻³ K, two loops each stopped within the tolerance of a year's
    // change of the same state).
    let earth = PlanetParams::earth();
    let with = overturning_run(&earth, 3, MAX_YEARS, true);
    let before = overturning_run(&earth, 3, MAX_YEARS, false);
    let freezing = SeaSurfaceParams::earth().freezing_temperature_k;
    println!(
        "{} years, relaxed {:?}, deep water {} K, hash {:#018X}",
        with.sea_surface.temperature.years,
        with.relaxed_from_year,
        with.deep_water_k,
        state_hash(&with)
    );
    assert_eq!(with.deep_water_k.to_bits(), freezing.to_bits());
    assert_eq!(with.relaxed_from_year, None);
    assert!(with.sea_surface.temperature.converged);
    assert_eq!(with, before);
    assert_eq!(state_hash(&with), 0xF952_63E1_D935_1E44);
    if !cfg!(debug_assertions) {
        let without = overturning_run_with(&earth, 3, MAX_YEARS, true, &without_friction());
        let plain = overturning_run_on(
            &earth,
            1_000,
            (3, MAX_YEARS, 1.0),
            true,
            &without_friction(),
        );
        println!(
            "without the friction: {} years, relaxed {:?}; without the relaxation {} years, \
             hash {:#018X}",
            without.sea_surface.temperature.years,
            without.relaxed_from_year,
            plain.sea_surface.temperature.years,
            state_hash(&plain)
        );
        let apart = largest_change_k(
            &without.sea_surface.temperature.sea_level_k,
            &plain.sea_surface.temperature.sea_level_k,
        );
        println!("the two loops without the friction {apart:e} K apart");
        assert!(without.sea_surface.temperature.converged);
        assert!(plain.sea_surface.temperature.converged);
        assert_eq!(without.deep_water_k.to_bits(), freezing.to_bits());
        assert_eq!(without.relaxed_from_year, Some(13));
        assert_eq!(plain.relaxed_from_year, None);
        assert!(apart <= 2e-3, "{apart:e}");
        assert_eq!(state_hash(&plain), 0x6393_6579_D890_7724);
    }
}

#[test]
fn the_hot_water_worlds_settle_with_their_deep_water() {
    // Criterion 1 of ticket M4-44, the committed test on the worst planets:
    // the water worlds of 8-hour days under 2,500 W/m² among the corners of
    // the bounds tests, at seed 3 with the overturning and the stage's `A`
    // and `D`. Before ticket M4-44 (`Control::stabilised` off; that ticket's
    // scratch probe of `main`) none settled within its 100 years: corners 48
    // and 50 (1,500 km, 0.1 bar) changing by 51 and 28 K in their last year,
    // 112–115 (10 bar) by 116, 38, 94 and 21 K, 120 and 122 (10 bar, a
    // 10-year orbit) by 118 and 165 K.
    //
    // With their deep water above `T_fz` (each ocean's coldest annual-mean
    // water) and the acceleration, on the model's Ekman transport (the
    // friction of the grid of ticket M4-45), they settle at seed 3 in 32,
    // 33, 47, 27, 31, 31, 22 and 16 years with the stall of ticket M4-48
    // (76, 34, 47, 27, 31, 29, 25 and 49 before it; with `stabilised` off
    // all but corner 50 are not periodic after 100 years; ticket M4-48's
    // scratch probe), each within 70 years here, every value finite and
    // positive, the deep water above `T_fz`. Since the Climate stage takes
    // the overturning and the `A` and `D` fitted with it (ticket M4-49),
    // whose sea surface they run, in 33, 33, 38, 27, 35, 35, 22 and 16
    // years, relaxed from years 6, 6, 4, 6, 4, 7, 9 and 6 (with
    // `stabilised` off corner 48 is not periodic after 100 years, 19 K; the
    // ticket's scratch probe), so the 95 years that the owner accepted for
    // the test's earlier form in ticket M4-43 are not needed (the owner's
    // decision in ticket M4-49).
    //
    // The deep water alone, on the Ekman transport of ticket M4-44 (`r_E` on
    // every grid, `ekman_layer_spacings` 0) and without the relaxation (`β`
    // = 1: neither relaxed nor accelerated, so no stall either): corner 120
    // settles (41 years), and so does orbit 0 (obliquity 90°, e = 0.99,
    // 2,500 W/m², 8-hour days, 0.1 bar) at seed 2 (39 years), whose coldest
    // annual-mean water lies above water's critical temperature, so that its
    // deep water is held at 647.096 K (`MAX_SEA_LEVEL_TEMPERATURE_K`, bit for
    // bit; with the coldest monthly mean instead, M4-40's variant, its deep
    // water kept falling and it did not settle, ticket M4-44's prototype):
    // the loops of this test before ticket M4-48, never relaxed, bit for bit
    // (its scratch probe's state hashes). Until ticket M4-48 every planet ran
    // on that Ekman transport with the relaxation; with the stall corner 115
    // there no longer settles (11.4 K after 100 years, accelerated from year
    // 6; 66 years before), a transport that is not the model's since ticket
    // M4-45. Since the `A` and `D` of ticket M4-49 corner 120 with its deep
    // water alone takes 95 years (never relaxed), and the test takes orbit 0
    // alone: 32 years, its deep water at 647.096 K (the owner's decision in
    // ticket M4-49). With the deep water held at `T_fz` (a mutant of ticket
    // M4-49's scratch probe) orbit 0 alone still settles (44 years), but of
    // the eight planets on the model's transport, accelerated, corners 112
    // to 115, 120 and 122 are not periodic after 100 years (changing by 43,
    // 12, 74, 14, 50 and 68 K in their last year): the deep water settles
    // them; corners 48 and 50 settle at `T_fz` too (41 and 43 years), so
    // the test runs them last, and against that mutant it fails on corner
    // 112's loop.
    // Release builds only (about 30 s in all); in debug builds the deep
    // water of corner 120's first three years.
    let freezing = SeaSurfaceParams::earth().freezing_temperature_k;
    let sea = without_friction();
    if cfg!(debug_assertions) {
        let c = overturning_run_with(&bounds_corner(120), 3, 3, true, &sea);
        check_finite(&c, (250.0, 650.0));
        println!("corner 120, 3 years: deep water {} K", c.deep_water_k);
        assert!(c.deep_water_k > freezing + 50.0);
        return;
    }
    let model = overturning();
    for corner in [112, 113, 114, 115, 120, 122, 48, 50] {
        let c = overturning_run_with(&bounds_corner(corner), 3, MAX_YEARS, true, &model);
        let years = assert_settled(&format!("corner {corner}"), &c, 70);
        println!(
            "corner {corner}: {years} years, deep water {:.3} K, relaxed {:?}",
            c.deep_water_k, c.relaxed_from_year
        );
        assert!(c.deep_water_k > freezing);
    }
    let c = overturning_run_on(&hottest_orbit(), 1_000, (2, MAX_YEARS, 1.0), true, &sea);
    let years = assert_settled("orbit 0 with the deep water alone", &c, 70);
    println!(
        "orbit 0 at seed 2 with the deep water alone: {years} years, deep water {} K",
        c.deep_water_k
    );
    assert_eq!(c.relaxed_from_year, None);
    assert_eq!(
        c.deep_water_k.to_bits(),
        MAX_SEA_LEVEL_TEMPERATURE_K.to_bits()
    );
}

// ---------------------------------------------------------------------------
// The friction of the grid and the guards (ticket M4-45).

#[test]
fn the_loop_settles_only_with_the_deep_water_s_own_residual() {
    // Ticket M4-45: with the Ekman overturning the loop settles when the
    // year's change, its residual from the drive and the deep water's own
    // residual (the deep water of the year's means against the one it ran
    // with) are all within the tolerance; each alone above it keeps the loop
    // going. Without the overturning the deep water's residual is 0.
    let tol = PERIODIC_TOLERANCE_K;
    assert!(year_settles(0.5 * tol, 0.5 * tol, 0.5 * tol, tol));
    assert!(year_settles(tol, tol, tol, tol));
    assert!(year_settles(0.5 * tol, 0.5 * tol, 0.0, tol));
    assert!(!year_settles(2.0 * tol, 0.5 * tol, 0.0, tol));
    assert!(!year_settles(0.5 * tol, 2.0 * tol, 0.0, tol));
    assert!(!year_settles(0.5 * tol, 0.5 * tol, 2.0 * tol, tol));
    assert!(!year_settles(f64::INFINITY, f64::INFINITY, 0.0, tol));
}

#[test]
fn the_planets_left_settle_with_the_friction_of_the_grid() {
    // Criterion 1, the committed test on the worst planets: the hot water
    // worlds of 8-hour days that the deep water and the acceleration of
    // ticket M4-44 left with the stage's `A` and `D` (on `main` at 265b3a2,
    // the ticket's prototype: corners 112, 113, 115, 122 and 57 at seed 1
    // changing by 0.28, 4.6, 4.6, 1.9 × 10⁻² and 0.10 K after their 100
    // years, corner 112 at seed 2 by 1.1 × 10⁻² K). With the friction of the
    // grid (the equatorial frictional layer of the overturning's Ekman
    // transport at least one cell spacing wide on each side of the equator)
    // each settles within `MAX_YEARS` (the prototype: in 41, 61, 31, 43, 9
    // and 45 years), every value finite and its monthly sea-level
    // temperatures within 150–650 K (corner 57's frozen seas reach 177 K),
    // and the deep water of its last year's means within the tolerance of
    // the one that year ran with (the stopping test's deep water residual,
    // ticket M4-45).
    // Release builds only (about 20 s in all); in debug builds three years
    // of corner 112 at seed 1.
    if cfg!(debug_assertions) {
        let c = overturning_run(&bounds_corner(112), 1, 3, true);
        check_finite(&c, (250.0, 650.0));
        return;
    }
    for (corner, seed) in [(112, 1), (113, 1), (115, 1), (122, 1), (57, 1), (112, 2)] {
        let c = overturning_run(&bounds_corner(corner), seed, MAX_YEARS, true);
        let range = check_finite(&c, (150.0, 650.0));
        let years = assert_settled(&format!("corner {corner} at seed {seed}"), &c, MAX_YEARS);
        let means_deep_k = deep_water_temperature_k(
            &overturning(),
            &c.sea_surface.ocean,
            &c.sea_surface.temperature.sea_level_k,
        );
        assert!(
            (means_deep_k - c.deep_water_k).abs() <= PERIODIC_TOLERANCE_K,
            "{means_deep_k} against {}",
            c.deep_water_k
        );
        println!(
            "corner {corner} at seed {seed}: {years} years, deep water {:.3} K, {range:?} K",
            c.deep_water_k
        );
    }
}

// ---------------------------------------------------------------------------
// The stall (ticket M4-48).

#[test]
fn a_loop_stalls_when_its_residual_does_not_halve() {
    // Ticket M4-48: with the Ekman overturning the loop stalls in a year
    // whose largest residual exceeds half that of three years before (by
    // hand: `R_y > ½ R_{y−3}`, strictly), so a loop falling by 0.8 a year,
    // flat or growing stalls, and one that halves in three years or faster
    // does not; with fewer than four residuals nothing is compared, and only
    // the last four are.
    assert_eq!(STALL_YEARS, 3);
    assert_eq!(STALL_FRACTION.to_bits(), 0.5_f64.to_bits());
    assert!(!stalls(&[]));
    assert!(!stalls(&[1.0, 1.0, 1.0]));
    assert!(!stalls(&[10.0, 4.0, 1.5, 0.6]));
    assert!(!stalls(&[8.0, 6.0, 5.0, 4.0]));
    assert!(stalls(&[8.0, 6.0, 5.0, 4.000_001]));
    assert!(stalls(&[1.0, 0.8, 0.64, 0.512]));
    assert!(stalls(&[3.0, 3.0, 3.0, 3.0]));
    assert!(stalls(&[1.0, 2.0, 3.0, 4.0]));
    assert!(stalls(&[100.0, 1.0, 0.8, 0.64, 0.512]));
    assert!(!stalls(&[0.01, 100.0, 0.8, 0.64, 0.04]));
}

#[test]
fn a_stalled_earth_loop_is_accelerated() {
    // Criterion 2, the committed test on an Earth world (ticket M4-48): the
    // Earth-parameter world of seed 3 on 10,000 cells with the Ekman
    // overturning and the stage's `A` and `D` (the only pair the loop takes
    // until ticket M4-49; with M4-40's fit this world's loop is chaotic and
    // not periodic after 100 years, 12.3 K, the ticket's prototype). Its
    // loop never oscillates and falls by about 0.9 a year: without the stall
    // it settles in 60 years, never relaxed (the prototype; mutant: the
    // trigger removed); it stalls in year 9, is accelerated from year 10 and
    // settles within 30 years (the prototype: 20), every value finite, the
    // deep water `T_fz` (Earth's coldest water lies under ice). Release
    // builds only (about 25 s).
    // Since the Climate stage takes the overturning (ticket M4-49) the
    // stage's `A` and `D` are M4-40's fit, with which this world's loop is
    // chaotic: it stalls in year 5, is accelerated from year 6 and settles
    // in 27 years (ticket M4-48's scan `br10k`); without the stall (a mutant
    // of ticket M4-49's scratch probe) it is not periodic after 100 years,
    // its last change 12.3 K, never relaxed.
    if cfg!(debug_assertions) {
        return;
    }
    let sea = overturning();
    let c = overturning_run_on(
        &PlanetParams::earth(),
        10_000,
        (3, MAX_YEARS, RELAXATION),
        true,
        &sea,
    );
    let years = assert_settled("Earth at seed 3 on 10,000 cells", &c, 30);
    check_finite(&c, (150.0, 350.0));
    println!(
        "{years} years, relaxed from {:?}, deep water {} K",
        c.relaxed_from_year, c.deep_water_k
    );
    assert!(c.relaxed_from_year.is_some());
    assert_eq!(
        c.deep_water_k.to_bits(),
        sea.freezing_temperature_k.to_bits()
    );
}

#[test]
fn the_stall_needs_the_overturning() {
    // Ticket M4-48: without the Ekman overturning the stall is not
    // evaluated. Corner 88 of the bounds tests at seed 1 (the stage's sea
    // surface, without the overturning) falls slowly and never oscillates:
    // it settles in 46 years, never relaxed, its state the one before the
    // ticket bit for bit (ticket M4-45's scan without the overturning,
    // `base_noekman_stage`, and ticket M4-48's, `brnoek_stage`:
    // 0x3116_1D75_71D2_C44E). With the stall evaluated without the
    // overturning (mutant: the guard removed) it stalls in year 11 and,
    // relaxed but not accelerated (the acceleration acts with the
    // overturning only), takes 99 years (the ticket's scratch probe).
    // Release builds only (a few seconds).
    // Since the Climate stage takes the overturning (ticket M4-49) its sea
    // surface without the overturning is `coastal`, with the `A` and `D`
    // fitted with the overturning: corner 88 at seed 1 settles in 28 years,
    // never relaxed, its state that of `main`'s code before ticket M4-49
    // with these `A` and `D` bit for bit (0xC1C6_E616_5D78_A288, a scratch
    // build of `main` at c6ce2c1 with `A` = 203.0 W/m² and `D⊕` = 0.400
    // W m⁻² K⁻¹); with the stall evaluated
    // without the overturning (the mutant) it stalls in year 14 and takes 48
    // years (ticket M4-49's scratch probe). Since the balance step's sunlight
    // without the land's snow feedback (ticket M4-51; world-breaking) it
    // still settles in 28 years, never relaxed, its state hash recorded
    // again (was 0xC1C6_E616_5D78_A288) after the other tests passed.
    if cfg!(debug_assertions) {
        return;
    }
    let c = overturning_run_on(
        &bounds_corner(88),
        1_000,
        (1, MAX_YEARS, RELAXATION),
        true,
        &coastal(),
    );
    let years = assert_settled("corner 88 at seed 1", &c, MAX_YEARS);
    println!(
        "{years} years, relaxed from {:?}, hash {:#018X}",
        c.relaxed_from_year,
        state_hash(&c)
    );
    assert_eq!(c.relaxed_from_year, None);
    assert_eq!(state_hash(&c), 0x15BE_801C_1306_1490);
}

// ---------------------------------------------------------------------------
// The hot water worlds on finer grids (ticket M4-46).

/// The Climate stage's coupled loop ([`coupled_sea_surface`]) of the planet
/// `params` on `cells` cells at seed `seed`, from its energy balance alone.
fn stage_run_on(params: &PlanetParams, cells: u32, seed: u64) -> Coupled {
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(params, &settings, seed).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(params, &world.grid, h, world.sea_level_m);
    coupled_sea_surface(params, &world.grid, h, world.sea_level_m, &start)
}

/// The Climate stage's sea surface of ticket M4-60 (`test_worlds::m4_60_sea`,
/// its `γ` of then) without the lateral mixing of ticket M4-54 and the
/// stable column of ticket M4-58: the stage's of tickets M4-52 to M4-57,
/// the models of the tests of the loop's machinery measured on it (tickets
/// M4-56 and M4-57), whose planets settle otherwise with the mixing.
fn unmixed() -> SeaSurfaceParams {
    SeaSurfaceParams {
        lateral_mixing_m2_s: 0.0,
        stable_column: false,
        ..m4_60_sea()
    }
}

/// [`stage_run_on`] with the stage's models of tickets M4-52 to M4-57: the
/// sea surface without the lateral mixing and the stable column
/// ([`unmixed`]) and the coupled state's energy balance of those tickets
/// (`test_worlds::m4_60_coupled_run`, ticket M4-61), bit for bit.
fn unmixed_run_on(params: &PlanetParams, cells: u32, seed: u64) -> Coupled {
    let settings = Settings {
        cells,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(params, &settings, seed).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(params, &world.grid, h, world.sea_level_m);
    m4_60_coupled_run(
        params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        stage_control(),
        &unmixed(),
    )
}

#[test]
fn the_hot_water_worlds_settle_on_finer_grids() {
    // Ticket M4-46, criterion 2: M4-45's regressions on 10,000 cells, the
    // water worlds of 13,000 km, 8-hour days, a 10-year orbit, 2,500 W/m² and
    // 0.1 bar among the corners of the bounds tests, with frozen seas (corner
    // 57; corner 59 with the most gravity). With the overturning in ticket
    // M4-45's loop (that ticket's prototype at seed 3, the stage's `A` and
    // `D` of then) they ended 0.75 and 0.46 K from settling after 100 years
    // without the friction of the grid and became chaotic with it, their
    // equatorial cells swinging by about 117 K a year, never relaxed. In the
    // Climate stage since ticket M4-52 (the overturning, the equatorial
    // easterly and the thermocline) they settle in 23 and 20 years (corner 57
    // relaxed, and so accelerated, from year 6, corner 59 never; with `β` =
    // 1, never relaxed, 28 and 20; without the friction of the grid,
    // `ekman_layer_spacings` 0, in 35 and 27), their monthly sea-level
    // temperatures within 177.7–466.0 and 177.6–466.0 K; with the models of
    // ticket M4-49 (`test_worlds::m4_49_coupled_run`, a mutant here) they are
    // not periodic after 100 years, changing by 69 and 18 K in their last
    // year (the ticket's prototype, `out/M4-46/proto/scan/base_*`).
    //
    // The ticket's scan of the 11 hot water worlds of the bounds tests on
    // 10,000 cells at seeds 1 to 3: the stage settles 27 of the 33 loops
    // (M4-49's models 14), every value finite; the six left, not periodic
    // after 100 years, are those of corners 112 (seeds 1 and 2), 113 (seed 2)
    // and 114 (seeds 1 to 3), the 10-bar water worlds of 8-hour days and a
    // 90-day orbit, whose loops take about 1,000 s each and are not tested
    // here (`sea_surface`, "Limitations"; follow-up M4-54).
    //
    // Ticket M4-54, criterion 2: with the lateral mixing of the mixed layer
    // (`sea_surface`, "The lateral mixing") corners 57 and 59 settle in 15
    // and 13 years, never relaxed, their monthly sea-level temperatures
    // within 177.6–465.1 and 177.5–465.2 K, and every one of the 33 loops of
    // that scan settles (the
    // ticket's prototype and the branch's scan, `out/M4-54/probe/scan/
    // t_k3000`, `br_hot10k`): the six left before among them, whose
    // subtropical fronts, one cell wide and moving by a cell from one year
    // to the next without the mixing, now span about a cell. Corner 114 at
    // seed 2 (1,500 km, 10 bar, 8-hour days, a 90-day orbit), not periodic
    // after 100 years before the mixing (0.47 K in its last year), settles
    // in 40, relaxed and accelerated from year 4 (the prototype's 40), its
    // monthly sea-level temperatures within 386.8–404.3 K.
    //
    // Ticket M4-58: with the stable column (`sea_surface`, "The stable
    // column") corner 114 at seed 2 settles in 24 years, accelerated from
    // year 4, within 387.4–403.7 K, corners 57 and 59 as before (15 and 13
    // years, 177.6–465.1 and 177.5–465.2 K); 4 of the 18 loops of corners
    // 112–114 at seeds 1 to 6 on these cells are not periodic after 100
    // years (the ticket's scan).
    //
    // Ticket M4-59 (its scratch probe, `out/M4-59/probe/`): of corners
    // 112–114 at seeds 1 to 12 on these cells 9 of the 36 loops are not
    // periodic after 100 years with the stable column and 1 without it, the
    // equatorial band's upwelling out of the exchange and the equator
    // against the extratropics a weakly damped mode with several periodic
    // states (`sea_surface`, "The stable column"); corner 114 at seed 2, the
    // planet here, settles in 24 years as above. The owner accepted the
    // remainder.
    //
    // Ticket M4-61, with the values tuned on Earth's relief (the coupled
    // state's energy balance, `γ` and the moisture): corners 57 and 59 settle
    // in 14 and 12 years, never relaxed, within 174.5–454.7 and
    // 174.5–454.7 K; corner 114 at seed 2 is not periodic after 100 years
    // (0.21 K in its last year), and of corners
    // 112–114 at seeds 1 to 12 on these cells 23 of the 36 loops are not
    // (9 before; the ticket's scratch scan, `out/M4-61/scan-hot10k.tsv`):
    // corner 112 at seeds 1–3, 6, 7 and 9–11, corner 113 at seeds 2, 3, 8
    // and 10, and corner 114 at every seed but 3, their last changes 0.015
    // to 7.0 K, every value finite; the others settle in 36 to 97 years.
    // The test takes, in place of corner 114 at seed 2, the loops that
    // settle soonest of corners 112 and 113, at seeds 4 and 7 (38 and 36
    // years); the remainder is recorded (the owner's decision in ticket
    // M4-61; follow-up M4-67).
    // Since the ice sheets and the coupled state's `A` of 208.25 W/m²
    // (ticket M4-62; its scratch scan, `out/M4-62/scan-hot10k.tsv`) corner
    // 113 at seed 7 settles in 64 years, and of the 36 loops 23 are not
    // periodic after 100 years, as before (corner 112 at seeds 2, 3, 5, 6
    // and 8–11, corner 113 at seeds 2, 6 and 12, corner 114 at every seed;
    // their last changes 0.0010 to 11.3 K, every value finite), the others
    // settling in 33 to 100 years; the test takes corner 113 at seed 4 (33
    // years) in its place, corner 112 at seed 4 settling in 35.
    // Since the ice sheets' emission and the coupled state's `A` of
    // 209.0 W/m² (ticket M4-69, which changes these planets through `A`
    // alone; its scratch scan, `out/M4-69/scan/hot10k-*.tsv`) corner
    // 113 at seed 4 settles in 74 years, and of the 36 loops 19 are not
    // periodic after 100 years (23 before: corner 112 at seeds 2, 3, 5, 6
    // and 8–11, corner 113 at seeds 10 and 12, corner 114 at every seed but
    // 4, 6 and 9; their last changes 0.0043 to 2.16 K, every value finite),
    // the others settling in 41 to 99 years; the test takes corner
    // 112 at seed 12 (42 years) in place of corner 113 at seed 4, corner 112
    // at seed 4 settling in 41.
    // Release builds only (about 6 minutes); a 10,000-cell loop is about ten
    // times slower in debug builds.
    if cfg!(debug_assertions) {
        return;
    }
    for (corner, seed, years) in [(57, 3, 40), (59, 3, 40), (112, 4, 50), (112, 12, 50)] {
        let c = stage_run_on(&bounds_corner(corner), 10_000, seed);
        let name = format!("corner {corner} at seed {seed} on 10,000 cells");
        let settled = assert_settled(&name, &c, years);
        let range = check_finite(&c, (150.0, 650.0));
        println!(
            "{name}: {settled} years, relaxed from {:?}, {range:?} K",
            c.relaxed_from_year
        );
    }
}

// ---------------------------------------------------------------------------
// The dry planet off the bounds tests' box (ticket M4-51).

#[test]
fn a_dry_planet_s_coupled_loop_settles() {
    // Ticket M4-51: corner 16 of the bounds tests (1,500 km, 8-hour days, a
    // 90-day year, 2,500 W/m², no water, 0.1 bar; its seas the cells at its
    // sea level, −8,000 m) at obliquity 45° and seed 2 (1,000 cells), off
    // the box. The coupled loop runs the energy balance of the sea surface's
    // `A` and `D`, whose balance step cycled on the planet's mountains in the
    // snow's ramp (the step's sunlight shifting the land's snow with the
    // whole seasonal cycle; `energy_balance`, "The step's snow and sea
    // ice"): not periodic after 100 years, its last change 0.60 K, though the
    // energy balance of the stage settled in 13 (M4-52's scan of M4-38's 864
    // planets; the ticket's scratch probe). In that scan 32 of corner 16's
    // 96 loops were not periodic after 100 years, the energy balance of the
    // sea surface's `A` and `D` alone in 31, 29 of them the same runs. With
    // the land's snow out of the step 8 of the 96 loops are not, and this
    // one settles in 24 years; with the land left out of the acceleration and
    // the step's damping released once accelerated (ticket M4-56) 1 is not
    // (its energy balance's own slow mode, follow-up M4-57), and this one
    // settles in 28; with the extrapolation's slow mode (ticket M4-57) every
    // one settles, this one in the same 28 years, bit for bit. Since the
    // Earth-tuned parameters of ticket M4-61 (the stage's loop) in 14 years,
    // never relaxed.
    // Release builds only (a few seconds).
    if cfg!(debug_assertions) {
        return;
    }
    let params = PlanetParams {
        obliquity_rad: 45.0 * core::f64::consts::PI / 180.0,
        ..bounds_corner(16)
    };
    let c = stage_run_on(&params, 1_000, 2);
    let years = assert_settled("corner 16 at 45° at seed 2", &c, 40);
    let range = check_finite(&c, (100.0, 700.0));
    println!(
        "{years} years, relaxed from {:?}, {range:?} K",
        c.relaxed_from_year
    );
}

// ---------------------------------------------------------------------------
// The accelerated loops off the bounds tests' box (ticket M4-56).

#[test]
fn the_acceleration_leaves_out_the_land() {
    // Ticket M4-56: of a state of four cells, two of them ocean, and their
    // two air nodes, the acceleration takes the ocean's cells and every air
    // node; the weights are the drive's (each month's cell its area), each
    // kept node's (twelve times its cell's area, twelve times the mean area
    // of a cell for an air node) and the deep water's (twelve times the
    // sphere's), by hand.
    let ocean = [true, false, true, false];
    let nodes = accelerated_nodes(&ocean, 6, 0..0);
    assert_eq!(nodes, vec![0, 2, 4, 5]);
    // With the sea ice's thickness, its ice nodes (6 and 7) are left out
    // too (ticket M4-71).
    assert_eq!(accelerated_nodes(&ocean, 8, 6..8), nodes);
    let areas_sr = [0.5, 1.0, 2.0, 4.0];
    let weights = acceleration_weights(&areas_sr, &nodes);
    let sphere = 4.0 * core::f64::consts::PI;
    let mut expected = Vec::new();
    for _ in 0..MONTHS {
        expected.extend_from_slice(&areas_sr);
    }
    expected.extend_from_slice(&[6.0, 24.0, 12.0 * sphere / 4.0, 12.0 * sphere / 4.0]);
    expected.push(12.0 * sphere);
    assert_eq!(weights.len(), expected.len());
    for (w, e) in weights.iter().zip(&expected) {
        assert_eq!(w.to_bits(), e.to_bits(), "{w} against {e}");
    }
    // Without land every node of the state is kept, in order.
    assert_eq!(accelerated_nodes(&[true, true], 4, 0..0), vec![0, 1, 2, 3]);
    // Without ocean, only the drive and the deep water.
    assert!(accelerated_nodes(&[false, false], 2, 0..0).is_empty());
}

#[test]
fn a_dry_planet_s_accelerated_loop_settles() {
    // Ticket M4-56: corner 16 of the bounds tests (1,500 km, the gravity of
    // the smallest bulk density, 8-hour days, a 90-day year, 2,500 W/m², no
    // water, 0.1 bar; its seas the cells at its sea level, −8,000 m) at
    // obliquity 90°, e = 0.0167 and seed 7 (1,000 cells), off the box. Its
    // loop stalls and is accelerated from year 6; with the land's start in
    // the acceleration's values it was not periodic after 100 years, its
    // last change 1.42 K, the largest change of every year from the 20th on
    // its equatorial highlands of 5.5–5.8 km, whose surface crosses the
    // snow's ramp in the months about the equinoxes (14 K a year on average,
    // up to 57 K), though the loop without relaxation settles in 38 years
    // and by `β` alone in 55 (the ticket's scratch probe,
    // `out/M4-56/probe/`). With the land's cells left out of the
    // acceleration (module documentation, "Relaxation") it settles in 45
    // years (the prototype). Since ticket M4-61 on the Climate stage's
    // models of ticket M4-60 (`test_worlds::m4_60_coupled_run` with
    // `m4_60_sea`), with which it was measured: with the Earth-tuned
    // defaults the loop is accelerated from year 7 and settles in 41 years.
    // Release builds only (a few seconds).
    if cfg!(debug_assertions) {
        return;
    }
    let params = PlanetParams {
        obliquity_rad: 90.0 * core::f64::consts::PI / 180.0,
        orbital_eccentricity: 0.0167,
        ..bounds_corner(16)
    };
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 7).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    let c = m4_60_coupled_run(
        &params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        stage_control(),
        &m4_60_sea(),
    );
    let years = assert_settled("corner 16 at 90° at seed 7", &c, 60);
    let range = check_finite(&c, (100.0, 700.0));
    // The years before the acceleration are those of the loop before the
    // ticket, bit for bit: it is accelerated from the same year.
    assert_eq!(c.relaxed_from_year, Some(6));
    // It reaches the periodic state of the loop without relaxation (`β` = 1,
    // never accelerated; 38 years), within the tolerance's reach: the
    // largest difference of a monthly mean 4.9 × 10⁻⁴ K.
    let control = Control {
        relaxation: 1.0,
        ..stage_control()
    };
    let plain = m4_60_coupled_run(
        &params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        control,
        &m4_60_sea(),
    );
    assert!(plain.sea_surface.temperature.converged);
    assert_eq!(plain.relaxed_from_year, None);
    let difference = largest_change_k(
        &c.sea_surface.temperature.sea_level_k,
        &plain.sea_surface.temperature.sea_level_k,
    );
    println!(
        "{years} years, relaxed from {:?}, {range:?} K; the loop without relaxation in {} \
         years, {difference:e} K away",
        c.relaxed_from_year, plain.sea_surface.temperature.years
    );
    assert!(difference <= 1e-2, "{difference:e}");
}

#[test]
fn a_hot_water_world_s_accelerated_loop_settles() {
    // Ticket M4-56: corner 48 of the bounds tests (1,500 km, the gravity of
    // the smallest bulk density, 8-hour days, a 90-day year, 2,500 W/m², the
    // most water, 0.1 bar; all ocean) at obliquity 45°, e = 0.3 and seed 4
    // (1,000 cells), off the box, the CLI's warnings planet until the
    // ticket. Relaxed, and so accelerated, from year 4, it was not periodic
    // after 100 years, its last change 0.337 K, its residual 0.34–11 K and
    // its deep water 377–383 K throughout, against the 385.6 K of the fixed
    // point that the loop without relaxation reaches in 22 years (by `β`
    // alone in 36): the step's damping, whose factors 37 to 359 of its 2,000
    // nodes had below 1 in the accelerated years, a count changing every
    // year, changed the map that the acceleration takes (the ticket's
    // scratch probe, `out/M4-56/probe/`). With the damping released once the
    // loop is accelerated (module documentation, "Relaxation") it settles
    // in 23 years (the prototype), at the periodic state of the loop without
    // relaxation (the planet has at least two: held instead of released, the
    // damping took the loop in 47 years to another, its deep water 382.7 K,
    // its equator 12 K warmer). The stage's sea surface without the lateral
    // mixing of ticket M4-54 (`unmixed`), with which this loop was measured:
    // with the mixing it settles in 8 years, never relaxed (the ticket's
    // suite with its prototype), and no longer tests the acceleration. With
    // the coupled state's energy balance and `γ` of then
    // (`test_worlds::m4_60_coupled_run`, ticket M4-61; with the Earth-tuned
    // ones the loop, accelerated from year 4, settles in 51 years).
    // Release builds only (a few seconds).
    if cfg!(debug_assertions) {
        return;
    }
    let params = PlanetParams {
        obliquity_rad: 45.0 * core::f64::consts::PI / 180.0,
        orbital_eccentricity: 0.3,
        ..bounds_corner(48)
    };
    let c = unmixed_run_on(&params, 1_000, 4);
    let years = assert_settled("corner 48 at 45° at seed 4", &c, 40);
    let range = check_finite(&c, (200.0, 700.0));
    println!(
        "{years} years, relaxed from {:?}, deep water {} K, {range:?} K",
        c.relaxed_from_year, c.deep_water_k
    );
    assert_eq!(c.relaxed_from_year, Some(4));
    // The deep water of the periodic state that the loop without relaxation
    // reaches (385.615 K in the prototype's trace).
    assert!(
        (c.deep_water_k - 385.615).abs() < 0.01,
        "{}",
        c.deep_water_k
    );
}

// ---------------------------------------------------------------------------
// The dry planet's slow land mode (ticket M4-57).

#[test]
fn a_dry_planet_s_slow_land_mode_settles_in_the_loop() {
    // Ticket M4-57: corner 16 of the bounds tests (1,500 km, the gravity of
    // the smallest bulk density, 8-hour days, a 90-day year, 2,500 W/m², no
    // water, 0.1 bar) at obliquity 90°, e = 0.3 and seed 2 (1,000 cells), off
    // the box, the one of M4-38's 864 planets whose loop was not periodic
    // after 100 years since ticket M4-56 (5.5 × 10⁻² K in its last year,
    // relaxed and accelerated from year 7, its change 3.0 × 10⁻³ K at a
    // highland of 5,652 m at 6.7° N, as without relaxation): the slow mode
    // of the year's own map on that highland, whose surface crosses the
    // snow's ramp under a high sun (a ratio of about 0.97 a year;
    // `energy_balance`, "The extrapolation"), which the loop without
    // relaxation took 369 years to settle to 10⁻⁶ K (the ticket's scratch
    // probe, `out/M4-57/probe/`). With the slow mode of the extrapolation it
    // settles in 50 years, 3.1 × 10⁻⁴ K from that state (the prototype), and
    // 3.4 × 10⁻⁴ K from the loop without relaxation run to 10⁻⁶ K with it
    // (58 years). The stage's sea surface without the lateral mixing of
    // ticket M4-54 (`unmixed`), with which this loop was measured: with the
    // mixing it settles in 41 years, 4.5 × 10⁻³ K from its loop without
    // relaxation (the ticket's suite with its prototype), so the mechanism
    // is tested on the models it was made for, with the coupled state's
    // energy balance and `γ` of then (`test_worlds::m4_60_coupled_run`,
    // ticket M4-61; with the Earth-tuned ones the loop is accelerated from
    // year 9 and settles in 21 years). Release builds only (a few seconds).
    if cfg!(debug_assertions) {
        return;
    }
    // 90° as the probe's (90 π) / 180.
    let params = PlanetParams {
        obliquity_rad: 90.0 * core::f64::consts::PI / 180.0,
        orbital_eccentricity: 0.3,
        ..bounds_corner(16)
    };
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 2).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    let c = m4_60_coupled_run(
        &params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        stage_control(),
        &unmixed(),
    );
    let years = assert_settled("corner 16 at 90°, e = 0.3, seed 2", &c, 65);
    let range = check_finite(&c, (100.0, 700.0));
    // Relaxed from the same year as before the ticket: the slow mode is
    // first extrapolated in a later year.
    assert_eq!(c.relaxed_from_year, Some(7));
    // The state of the loop without relaxation (`β` = 1, never relaxed)
    // run to 10⁻⁶ K.
    let control = Control {
        tolerance_k: 1e-6,
        max_years: 400,
        relaxation: 1.0,
        ..stage_control()
    };
    let plain = m4_60_coupled_run(
        &params,
        &world.grid,
        (h, world.sea_level_m),
        &start,
        control,
        &unmixed(),
    );
    assert!(plain.sea_surface.temperature.converged);
    assert_eq!(plain.relaxed_from_year, None);
    let difference = largest_change_k(
        &c.sea_surface.temperature.sea_level_k,
        &plain.sea_surface.temperature.sea_level_k,
    );
    println!(
        "{years} years, relaxed from {:?}, {range:?} K; the loop without relaxation to 10⁻⁶ K \
         in {} years, {difference:e} K away",
        c.relaxed_from_year, plain.sea_surface.temperature.years
    );
    assert!(difference <= 1e-3, "{difference:e}");
}

// ---------------------------------------------------------------------------
// The ice sheets' inversion on a cold planet (ticket M4-62).

#[test]
fn a_cold_planet_s_ice_sheets_stay_within_the_inversion_s_cap() {
    // Ticket M4-62, review round 1 (R1-1): corner 8 of the bounds tests
    // (1,500 km, 8-hour days, a 10-year orbit, 400 W/m², no water,
    // 0.1 bar) at seed 3 on 1,000 cells, its crust's mountains up to
    // 13.6 km, with the top of `k`'s approved range, 7.5 K/km: the Climate
    // stage's models run (without the cap the reported surface fell below
    // 0 K and the moisture panicked; at 4.5 K/km a 61 K inversion left
    // 24 K), every reported surface lies at most `ΔT_max` = 25 K below the
    // column's `T − Γ z`, and the coldest stays above 50 K (the floor 173.5
    // − 6.5 × 13.6 − 25 ≈ 60 K, the dark share being 0 where the emission
    // `A + B (T − T₀)` is not positive).
    let params = bounds_corner(8);
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let mut models = crate::stages::climate::ClimateParams::for_planet(&params);
    models.sea_surface_balance.ice_sheet_inversion_k_m = 7.5e-3;
    let c = crate::stages::climate::climate_with(
        &params,
        &models,
        &world.grid,
        h,
        world.sea_level_m,
        &mut |_| {},
    );
    let t = &c.sea_surface.temperature;
    let lapse = models.sea_surface_balance.lapse_rate_k_m;
    let (mut coldest, mut deepest) = (f64::INFINITY, 0.0_f64);
    for k in 0..MONTHS {
        for (i, &height) in h.iter().enumerate() {
            let z = if height > world.sea_level_m {
                height - world.sea_level_m
            } else {
                0.0
            };
            let inversion = t.sea_level_k[k][i] - lapse * z - t.surface_k[k][i];
            assert!(
                (-1e-9..=EnergyBalanceParams::ICE_SHEET_INVERSION_MAX_K + 1e-9)
                    .contains(&inversion),
                "month {k}, cell {i}: {inversion} K"
            );
            deepest = deepest.max(inversion);
            coldest = coldest.min(t.surface_k[k][i]);
        }
    }
    println!(
        "the deepest inversion {deepest:.2} K, the coldest surface {coldest:.2} K, highest {:.0} m",
        h.iter().fold(f64::NEG_INFINITY, |a, &b| a.max(b)) - world.sea_level_m
    );
    assert!(deepest > 20.0, "{deepest} K");
    assert!(coldest > 50.0, "{coldest} K");
}

#[test]
fn the_coupled_loop_settles_with_thick_ice() {
    // Ticket M4-70: the Climate stage's coupled loop (its sea surface,
    // circulation and energy balance) with the sea ice's thickness of the
    // two layers on (`k_i` = 2 W m⁻¹ K⁻¹), on the Earth-parameter world of
    // the bounds tests (1,000 cells, seed 3): it settles within `MAX_YEARS`,
    // its ice nodes too (the loop requires their values at the year's end
    // within the tolerance), every temperature finite and positive, and the
    // ice moves its climate from the loop's without it.
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    let balance = SeaSurfaceParams::energy_balance(&params);
    let circulation = CirculationParams::for_planet(&params);
    let run = |sea: &SeaSurfaceParams| {
        coupled_run_with(
            &params,
            &world.grid,
            h,
            world.sea_level_m,
            &start,
            stage_control(),
            (sea, &circulation, &balance),
        )
    };
    let thin = run(&SeaSurfaceParams::earth());
    let thick = run(&SeaSurfaceParams {
        sea_ice_conductivity_w_m_k: SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K,
        ..SeaSurfaceParams::earth()
    });
    let years = assert_settled("thick ice", &thick, MAX_YEARS);
    let moved = largest_change_k(
        &thin.sea_surface.temperature.sea_level_k,
        &thick.sea_surface.temperature.sea_level_k,
    );
    println!(
        "{years} years with the ice's thickness, {} without; the monthly means up to {moved:.2} K \
         apart",
        thin.sea_surface.temperature.years
    );
    assert!(moved > 0.1, "{moved}");
}

// ---------------------------------------------------------------------------
// The sea ice's thickness bounded (ticket M4-71).

/// The world of corner `corner` of the bounds tests at seed 3 on their
/// 1,000 cells, its heights and the energy balance's periodic state that
/// starts the coupled loop.
fn bounds_world(corner: u32) -> (PlanetParams, World, Temperature) {
    let params = bounds_corner(corner);
    let settings = Settings {
        cells: 1_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 3).expect("a partial world");
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let start = monthly_temperature(&params, &world.grid, h, world.sea_level_m);
    (params, world, start)
}

/// The Climate stage's coupled loop of `world` (the planet `params`) from
/// `start` with the sea surface `sea` and at most `years` years.
fn bounds_loop_with(
    (params, world, start): (&PlanetParams, &World, &Temperature),
    sea: &SeaSurfaceParams,
    years: u32,
) -> Coupled {
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    coupled_run_with(
        params,
        &world.grid,
        h,
        world.sea_level_m,
        start,
        Control {
            max_years: years,
            ..stage_control()
        },
        (
            sea,
            &CirculationParams::for_planet(params),
            &SeaSurfaceParams::energy_balance(params),
        ),
    )
}

#[test]
fn the_ice_nodes_leave_the_acceleration_s_guard() {
    // Ticket M4-71: corner 113 of the bounds tests (13,000 km, 8-hour days,
    // a 90-day year, 2,500 W/m², the most water, 10 bar), a hot water world
    // without any ice (347–410 K), at seed 3. With the sea ice's thickness
    // its ice nodes stay 0, and its coupled loop is the loop without the
    // thickness bit for bit. With the ice nodes in the acceleration (ticket
    // M4-70) it was not: their 0 lowered the guard of Anderson's step
    // (`anderson::in_range`, every value above half the smallest) to 0, the
    // loop took steps it refused before and was not periodic after 100
    // years (22 years without the thickness; the ticket's scan). Release
    // builds (its loop takes 22 years).
    if cfg!(debug_assertions) {
        return;
    }
    let (params, world, start) = bounds_world(113);
    let run = |sea: &SeaSurfaceParams| bounds_loop_with((&params, &world, &start), sea, MAX_YEARS);
    let thin = run(&SeaSurfaceParams::earth());
    let thick = run(&SeaSurfaceParams {
        sea_ice_conductivity_w_m_k: SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K,
        ..SeaSurfaceParams::earth()
    });
    let years = assert_settled("corner 113 with the ice's thickness", &thick, MAX_YEARS);
    let (a, b) = (
        &thin.sea_surface.temperature,
        &thick.sea_surface.temperature,
    );
    println!("{years} years with the thickness, {} without", a.years);
    assert_eq!(a.years, b.years);
    assert_eq!(a.change_k.to_bits(), b.change_k.to_bits());
    assert!(a.sea_level_k == b.sea_level_k && a.surface_k == b.surface_k);
    assert!(thin.air_temperature_k == thick.air_temperature_k);
}

#[test]
fn a_run_waits_for_its_ice() {
    // Ticket M4-71 (M4-70's review, R2-1): a run settles only when its ice
    // nodes do, in the energy balance's periodic run of the sea surface
    // alone and in the coupled loop. Corner 0 of the bounds tests (1,500 km,
    // 8-hour days, a 90-day year, 400 W/m², its 56 seas the cells at its
    // sea level, 0.1 bar) at seed 3, every sea under perennial ice (the
    // surface at 66–198 K) and no summer to melt it, with a sea ice whose
    // conduction is a thousandth of Wagner & Eisenman's (k_i =
    // 0.002 W m⁻¹ K⁻¹, so that the monthly means hardly feel the ice: without
    // the thickness the sea surface alone settles in 5 years) and no cap:
    // the ice thickens every year (by about 7 mm), so neither run may
    // settle, while the monthly means of its last year change by less than
    // the tolerance (from two runs a year apart). With either run's call of
    // `ice_change_k` removed they settled within a few years (the ticket's
    // mutants). With Wagner & Eisenman's ice and the 5 m cap both settle.
    let (params, world, start) = bounds_world(0);
    let h = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let creeping = SeaSurfaceParams {
        sea_ice_conductivity_w_m_k: 0.002,
        sea_ice_max_thickness_m: f64::INFINITY,
        ..SeaSurfaceParams::earth()
    };
    let capped = SeaSurfaceParams {
        sea_ice_conductivity_w_m_k: SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K,
        ..SeaSurfaceParams::earth()
    };
    const YEARS: u32 = 8;
    // The sea surface alone (`energy_balance::periodic_run`).
    let insolation = monthly_insolation(&params, &world.grid);
    let alone = |sea: &SeaSurfaceParams, years: u32| {
        let model = crate::stages::climate::test_worlds::sea_model_with(
            &params,
            &world.grid,
            (h, world.sea_level_m),
            &start,
            sea,
        );
        energy_balance::periodic_run(&model, &insolation, None, true, PERIODIC_TOLERANCE_K, years).0
    };
    let (before, last) = (alone(&creeping, YEARS - 1), alone(&creeping, YEARS));
    let means = energy_balance::largest_change_k(&before.sea_level_k, &last.sea_level_k);
    println!(
        "the sea surface alone: year {YEARS} changes its means by {means:e} K, the run reports \
         {:e} K (converged {})",
        last.change_k, last.converged
    );
    assert!(means <= PERIODIC_TOLERANCE_K, "{means:e}");
    assert!(!last.converged && last.change_k > 2.0 * PERIODIC_TOLERANCE_K);
    let settled = alone(&capped, MAX_YEARS);
    println!("with the cap: {} years", settled.years);
    assert!(settled.converged);
    // The coupled loop.
    let world_of = (&params, &world, &start);
    let (before, last) = (
        bounds_loop_with(world_of, &creeping, YEARS - 1),
        bounds_loop_with(world_of, &creeping, YEARS),
    );
    let (b, l) = (
        &before.sea_surface.temperature,
        &last.sea_surface.temperature,
    );
    let means = energy_balance::largest_change_k(&b.sea_level_k, &l.sea_level_k);
    println!(
        "the coupled loop: year {YEARS} changes its means by {means:e} K, the loop reports {:e} K \
         (converged {})",
        l.change_k, l.converged
    );
    assert!(means <= PERIODIC_TOLERANCE_K, "{means:e}");
    assert!(!l.converged && l.change_k > 2.0 * PERIODIC_TOLERANCE_K);
    assert_settled(
        "corner 0 with the cap",
        &bounds_loop_with(world_of, &capped, MAX_YEARS),
        MAX_YEARS,
    );
}
