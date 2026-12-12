//! Tests of the sea-surface temperature (ticket M4-05).
//!
//! Reference values are closed forms worked out in the tests (the Ekman
//! transport, the upwelling of a straight coast, the conservation of heat),
//! the energy balance of ticket M4-02 and North & Coakley's observed
//! sea-level temperature (NCC81 Table 1). The criteria of the ticket:
//!
//! - criterion 1: `earth_west_coasts_are_colder_and_eastern_high_latitudes_warmer`;
//! - criterion 2: `the_advection_conserves_heat_in_a_closed_basin`,
//!   `the_budget_closes_in_every_substep`,
//!   `upwelling_cools_its_cell_and_returns_the_heat_by_area`;
//! - criterion 3: `earth_stays_calibrated`,
//!   `earth_converges_to_a_periodic_state`,
//!   `without_currents_it_is_the_energy_balance`,
//!   `extreme_planets_stay_finite`;
//! - criterion 4: `golden_fingerprint_of_earth_sea_surface`.
//!
//! Ticket M4-09 (the multigrid): `a_substep_matches_the_jacobi_solver`.
//!
//! Ticket M4-15 (the balance step): criterion 1,
//! `slow_sea_surfaces_reach_a_stable_periodic_state`; criterion 3,
//! `earth_stays_within_the_tolerance_of_its_periodic_state`.
//!
//! Ticket M4-24 (the step's sunlight at the sub-steps' mean temperatures):
//! `the_months_record_the_starts_of_their_sub_steps`.
//!
//! Ticket M4-11 (sea ice): criterion 1, `frozen_polar_oceans_swing_like_land`
//! (since ticket M4-28 `the_frozen_polar_ocean_swings_as_observed`, its
//! criterion 1);
//! criterion 2, `a_frozen_basin_conserves_its_enthalpy`,
//! `a_frozen_cell_takes_no_upwelling`, `currents_melt_the_ice_they_flow_under`,
//! `the_budget_closes_in_every_substep`; `without_ice_it_is_m4_05`.
//!
//! Ticket M4-33 (the partial years of the sea surface's frozen seas):
//! criterion 1, `slow_sea_surfaces_reach_a_stable_periodic_state` (60° on
//! 10,000 cells back in it); criterion 2,
//! `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step`; criterion
//! 3, `earth_stays_within_the_tolerance_of_its_periodic_state` and
//! `without_currents_it_is_the_energy_balance` (against the energy balance
//! with its partial years); `the_months_record_the_starts_of_their_sub_steps`
//! (the hand's second year after the partial years); and (review)
//! `the_other_cells_answer_the_sea_surface_s_frozen_seas` and
//! `partial_years_keep_the_sea_surface_s_periodic_state`.
//!
//! Ticket M4-30 (the month's hierarchy, the year before's prediction, the
//! return inside BiCGSTAB and the open-water returns made when first
//! taken): `the_months_take_the_year_before_s_prediction`,
//! `the_return_under_ice_is_solved_inside_bicgstab` (against
//! Sherman–Morrison by hand), `the_open_water_returns_are_made_when_first_taken`
//! and `without_ice_it_is_m4_05` (the solve of M4-05 by hand); the
//! reference of `earth_stays_within_the_tolerance_of_its_periodic_state`
//! to 10⁻⁶ K.
//!
//! Ticket M4-37 (the mixed layer of ticket M4-12 in `SeaSurfaceParams::earth`
//! and the Climate stage): the tests of the single layer's machinery (the
//! closed and frozen basins, upwelling by area, the budget, the returns of
//! the upwelled heat, the months' prediction and record, the Jacobi
//! comparison, the frozen sub-step and the partial years, the periodic
//! state's tolerance, the slow sea surfaces) run on
//! `SeaSurfaceParams::single_layer` and the shared runs
//! `test_worlds::earth_single_sea_*`; the Earth tests (criteria 1 and 3,
//! the frozen polar ocean, the extreme planets and the golden fingerprint)
//! on the mixed layer, merged with their duplicates of ticket M4-12.
//!
//! Ticket M4-38 (the partial years of the two layers): criterion 1,
//! `slow_sea_surfaces_reach_a_stable_periodic_state` on the mixed layer
//! again; the two layers' own machinery in `two_layer/tests.rs`.
//!
//! The Earth tests share one run of the Earth-parameter world of seed 1
//! with its M4-02 temperatures, M4-03 winds and M4-04 currents: 40,000
//! cells in release builds, the world of the calibration (about half a
//! minute with the energy balance's own run), and 10,000 cells in debug
//! builds, where the world differs and criterion 1 and the calibration
//! have the thresholds stated in the tests.
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_math::rng::fnv1a64;
use kuniumi_world::{PlanetParams, Settings, World};

use super::*;
use crate::stages::climate::circulation::monthly_circulation;
use crate::stages::climate::energy_balance::monthly_temperature;
use crate::stages::climate::insolation::monthly_zenith_cosine;
use crate::stages::climate::ocean::{OceanModel, ocean_currents};
use crate::stages::climate::test_worlds::{
    earth_10k, earth_coastal_sea_reference, earth_coupled_reference, earth_reference,
    earth_sea_10k, earth_sea_reference, earth_single_sea_10k, earth_single_sea_reference,
    sea_model, sea_model_deep, sea_model_waters, sea_model_with, water,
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

/// Whether ocean cell `i` has a land neighbour within 60° of due west
/// (`west`) and within 60° of due east (`east`), in its local frame (as in
/// the tests of ticket M4-04).
fn coast_sides(grid: &SphereGrid, ocean: &[bool], i: usize) -> (bool, bool) {
    let p = grid.position(i as u32);
    let e = coords::east(p);
    let (mut west, mut east) = (false, false);
    for &j in grid.neighbors(i as u32) {
        if ocean[j as usize] {
            continue;
        }
        let d = grid.position(j) - p;
        let c = d.dot(e) / d.length();
        west |= c < -0.5;
        east |= c > 0.5;
    }
    (west, east)
}

/// The annual mean of twelve monthly fields.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    let n = months[0].len();
    (0..n)
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// Asserts that `actual` and `expected` are the same double, bit for bit.
fn assert_same(actual: f64, expected: f64) {
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{actual} against {expected}"
    );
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

/// The CSR offsets of a grid.
fn offsets(grid: &SphereGrid) -> Vec<usize> {
    let mut out = vec![0];
    for i in 0..grid.len() {
        out.push(out[i] + grid.neighbors(i as u32).len());
    }
    out
}

/// Heights of a mask: −1,000 m in the ocean, +1,000 m on land (sea level 0).
fn heights_of(ocean: &[bool]) -> Vec<f64> {
    ocean
        .iter()
        .map(|&o| if o { -1_000.0 } else { 1_000.0 })
        .collect()
}

/// A zonal stress `τ_x(φ)` (Pa).
fn zonal_stress(grid: &SphereGrid, tau: impl Fn(f64) -> f64) -> WindStress {
    WindStress {
        east_pa: grid.positions().iter().map(|p| tau(p.z.asin())).collect(),
        north_pa: vec![0.0; grid.len()],
    }
}

/// A uniform stress (Pa, east and north).
fn uniform_stress(grid: &SphereGrid, east: f64, north: f64) -> WindStress {
    WindStress {
        east_pa: vec![east; grid.len()],
        north_pa: vec![north; grid.len()],
    }
}

/// No upwelling in any month.
fn no_upwelling(n: usize) -> [Vec<f64>; MONTHS] {
    core::array::from_fn(|_| vec![0.0; n])
}

// ---------------------------------------------------------------------------
// Parameters, the Ekman transport and the upwelling.

#[test]
fn the_parameters() {
    // κ = 0.3, r_E = 1/(2 days), T_fz = −1.8 °C, ρ_w c_w = 1025 × 3990, the
    // mixed layer's γ = 27.4 W m⁻² K⁻¹ (tuned on Earth's relief in ticket
    // M4-60, the default since ticket M4-61; 23.4 since ticket M4-37), the
    // Ekman overturning of ticket M4-36 with the friction of the grid of
    // ticket M4-45 (s = 1), the Climate stage's since ticket M4-49, with the
    // thermocline of ticket M4-41 since ticket M4-52, and the single layer
    // of tickets M4-05 to M4-34 with the coastal upwelling, without it; the
    // energy balance with currents is M4-02's but for A = 209.0 W/m² (209.5
    // in ticket M4-60, tuned again with the ice sheets in ticket M4-62,
    // 208.25, and with their emission at the reported surface in ticket
    // M4-69), D⊕ = 0.475 W m⁻² K⁻¹, the ocean's and the land's albedos 0.283
    // and 0.28, the ice's 0.55 and the winter inversion's share g = 0.7
    // (tuned on Earth's relief in ticket M4-60, the defaults since ticket
    // M4-61), and its ice sheets' albedo 0.72 and inversion 6.5 K/km
    // (tickets M4-62, 4.5 K/km, and M4-69; the energy balance alone's ice
    // sheets take the ice's albedo and none); A =
    // 203.2 and D⊕ = 0.455 fitted in ticket M4-52 on the coupled state with
    // the equatorial easterly and the thermocline, with the energy balance
    // alone's albedos and g; 203.0 and 0.400 with the overturning alone,
    // ticket M4-40, taken in ticket M4-49; 203.4 and 0.561 before, ticket
    // M4-37), and D scales with the rotation period as there (× 4 at twice
    // Earth's). The stable column of ticket M4-58 is the stage's, not the
    // single layer's.
    let p = SeaSurfaceParams::earth();
    assert_same(p.upwelling_contrast, 0.3);
    assert_same(p.ekman_friction_rate_per_s, 1.0 / (2.0 * 86_400.0));
    assert!((p.freezing_temperature_k - 271.35).abs() < 1e-12);
    assert_same(p.volumetric_heat_capacity_j_m3_k, 4_089_750.0);
    assert_same(p.air_sea_coupling_w_m2_k, 27.4);
    assert!(p.ekman_overturning);
    assert_same(p.ekman_layer_spacings, 1.0);
    assert!(p.thermocline);
    assert!(p.stable_column);
    let single = SeaSurfaceParams::single_layer();
    assert!(!single.ekman_overturning && !single.has_mixed_layer() && !single.thermocline);
    assert!(!single.stable_column);
    assert_same(SeaSurfaceParams::EARTH_OLR_AT_FREEZING_W_M2, 209.0);
    assert_same(SeaSurfaceParams::EARTH_DIFFUSION_W_M2_K, 0.475);
    assert_same(SeaSurfaceParams::EARTH_OCEAN_ALBEDO, 0.283);
    assert_same(SeaSurfaceParams::EARTH_LAND_ALBEDO, 0.28);
    assert_same(SeaSurfaceParams::EARTH_ICE_ALBEDO, 0.55);
    assert_same(SeaSurfaceParams::EARTH_INVERSION_TRANSPORT_FACTOR, 0.7);
    assert_same(SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO, 0.72);
    assert_same(SeaSurfaceParams::EARTH_ICE_SHEET_INVERSION_K_M, 6.5e-3);
    let earth = PlanetParams::earth();
    let alone = EnergyBalanceParams::earth();
    let with = SeaSurfaceParams::energy_balance(&earth);
    assert_eq!(
        with,
        EnergyBalanceParams {
            olr_at_freezing_w_m2: 209.0,
            diffusion_w_m2_k: 0.475,
            ocean_albedo: 0.283,
            land_albedo: 0.28,
            ice_albedo: 0.55,
            inversion_transport_factor: 0.7,
            ice_sheet_albedo: 0.72,
            ice_sheet_inversion_k_m: 6.5e-3,
            ..alone
        }
    );
    let slow = PlanetParams {
        rotation_period_s: 2.0 * earth.rotation_period_s,
        ..earth.clone()
    };
    assert_same(
        SeaSurfaceParams::energy_balance(&slow).diffusion_w_m2_k,
        4.0 * SeaSurfaceParams::EARTH_DIFFUSION_W_M2_K,
    );
    // The energy balance alone keeps its own values.
    assert_same(
        EnergyBalanceParams::for_planet(&slow).diffusion_w_m2_k,
        4.0 * 0.612,
    );
}

#[test]
fn the_ekman_transport_is_right_of_the_stress() {
    // M = (r_E T − f k × T) / (r_E² + f²), T = τ/ρ₀, checked against the
    // same balance written with 3-D vectors (k the radial unit vector, the
    // stress a tangent vector) at every cell, and its limits: away from the
    // equator it is T/|f| at 90° to the right of the stress in the north
    // and to the left in the south, turned back towards the stress by
    // atan(r_E/|f|) (at 45°, f = 1.0313e-4 s⁻¹: 3.21°, and
    // |M| = 0.1/1025 / √(r_E² + f²) = 0.94455 m²/s for 0.1 Pa); at the
    // equator downwind, T/r_E = 0.1/1025 × 172,800 = 16.859 m²/s.
    let g = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean = OceanParams::earth();
    let stress = WindStress {
        east_pa: g.positions().iter().map(|p| 0.1 * (1.0 + p.x)).collect(),
        north_pa: g.positions().iter().map(|p| 0.05 * p.y).collect(),
    };
    let (east, north) = ekman_transport_m2_s(&params, &ocean, g, &stress);
    let r = params.ekman_friction_rate_per_s;
    for i in 0..g.len() {
        let p = g.position(i as u32);
        let t = (coords::east(p) * stress.east_pa[i] + coords::north(p) * stress.north_pa[i])
            / ocean.seawater_density_kg_m3;
        let f = 2.0 * ocean.rotation_rate_rad_s * p.z;
        let m = (t * r - p.cross(t) * f) / (r * r + f * f);
        let scale = m.length().max(1e-6);
        assert!((east[i] - m.dot(coords::east(p))).abs() <= 1e-12 * scale);
        assert!((north[i] - m.dot(coords::north(p))).abs() <= 1e-12 * scale);
    }
    // The limits under a uniform eastward stress of 0.1 Pa.
    let stress = uniform_stress(g, 0.1, 0.0);
    let (east, north) = ekman_transport_m2_s(&params, &ocean, g, &stress);
    let t = 0.1 / 1_025.0;
    let near = |lat: f64| {
        (0..g.len())
            .min_by(|&a, &b| {
                (lat_lon_deg(g, a).0 - lat)
                    .abs()
                    .total_cmp(&(lat_lon_deg(g, b).0 - lat).abs())
            })
            .expect("a cell")
    };
    let north45 = near(45.0);
    let f45 = 2.0 * ocean.rotation_rate_rad_s * (45.0 * DEG).sin();
    assert!((f45 - 1.0313e-4).abs() < 1e-8);
    assert!((t / (r * r + f45 * f45).sqrt() - 0.94455).abs() < 1e-4);
    // Southward (to the right of an eastward stress) in the north, with a
    // little downwind; northward in the south.
    let speed = east[north45].hypot(north[north45]);
    assert!((speed - 0.94455).abs() < 0.03, "{speed}");
    let turn = (east[north45] / -north[north45]).atan() / DEG;
    assert!(north[north45] < 0.0 && (turn - 3.21).abs() < 0.2, "{turn}");
    let south45 = near(-45.0);
    assert!(north[south45] > 0.0 && east[south45] > 0.0);
    assert!((east[south45].hypot(north[south45]) - 0.94455).abs() < 0.03);
    // At the equator, the four equatorial cells of the octahedron.
    assert!((t / r - 16.859).abs() < 1e-3);
    let octahedron = SphereGrid::octahedron();
    let (east, north) = ekman_transport_m2_s(
        &params,
        &ocean,
        &octahedron,
        &uniform_stress(&octahedron, 0.1, 0.0),
    );
    let mut equatorial = 0;
    for (i, p) in octahedron.positions().iter().enumerate() {
        if p.z == 0.0 {
            equatorial += 1;
            assert!((east[i] - t / r).abs() <= 1e-12 * (t / r));
            assert_same(north[i].abs(), 0.0);
        }
    }
    assert_eq!(equatorial, 4);
}

/// The ocean west of a continent between 0° and 60° E from 60° S to 60° N.
fn continent(grid: &SphereGrid) -> Vec<bool> {
    (0..grid.len())
        .map(|i| {
            let (lat, lon) = lat_lon_deg(grid, i);
            !(lon > 0.0 && lon < 60.0 && lat.abs() < 60.0)
        })
        .collect()
}

#[test]
fn a_straight_coast_upwells_its_offshore_transport() {
    // A southward stress of 0.1 Pa along the meridional west coast of a
    // continent (0° E): in the north its Ekman transport, f T/(r_E² + f²)
    // across the coast (westward, offshore), must come from below, so the
    // upwelling of the coastal cells from 15° to 45° N adds up to
    // R ∫ f T/(r_E² + f²) dφ over the latitudes of their stretch of coast
    // (Simpson's rule here), from half a cell's spacing below the first to
    // half a spacing above the last (each cell takes the coast around it;
    // about 4.4 Sv on 10,000 cells); in the south the transport is onshore
    // there and offshore at the east coast (60° E). A northward stress
    // reverses both. No cell without a land neighbour upwells, nor any land
    // cell.
    let g = grid_10k();
    let params = SeaSurfaceParams::earth();
    let ocean_params = OceanParams::earth();
    let ocean = continent(g);
    let r = params.ekman_friction_rate_per_s;
    let t = 0.1 / 1_025.0;
    let crosswind = |phi: f64| {
        let f = 2.0 * ocean_params.rotation_rate_rad_s * phi.sin();
        f.abs() * t / (r * r + f * f)
    };
    let band = |w: &[f64], lat0: f64, lat1: f64, lon0: f64, lon1: f64| -> (f64, f64, f64) {
        // The upwelling of the band's coastal cells, and the latitudes of
        // its stretch of coast: the first and last cell's, widened by half
        // their mean spacing.
        let (mut sum, mut lo, mut hi, mut count) = (0.0, 90.0_f64, -90.0_f64, 0);
        for i in 0..g.len() {
            let (lat, lon) = lat_lon_deg(g, i);
            if !ocean[i] || lat < lat0 || lat > lat1 || lon < lon0 || lon > lon1 {
                continue;
            }
            if g.neighbors(i as u32).iter().any(|&j| !ocean[j as usize]) {
                sum += w[i];
                lo = lo.min(lat);
                hi = hi.max(lat);
                count += 1;
            }
        }
        let half = 0.5 * (hi - lo) / (count - 1) as f64;
        (sum, lo - half, hi + half)
    };
    let integral = |lat0: f64, lat1: f64| {
        let steps = 1_000;
        let h = (lat1 - lat0) * DEG / steps as f64;
        let mut sum = crosswind(lat0 * DEG) + crosswind(lat1 * DEG);
        for k in 1..steps {
            let weight = if k % 2 == 1 { 4.0 } else { 2.0 };
            sum += weight * crosswind(lat0 * DEG + k as f64 * h);
        }
        ocean_params.radius_m * sum * h / 3.0
    };
    let southward = coastal_upwelling_m3_s(
        &params,
        &ocean_params,
        g,
        &ocean,
        &uniform_stress(g, 0.0, -0.1),
    );
    let northward = coastal_upwelling_m3_s(
        &params,
        &ocean_params,
        g,
        &ocean,
        &uniform_stress(g, 0.0, 0.1),
    );
    for w in [&southward, &northward] {
        for i in 0..g.len() {
            let coastal = ocean[i] && g.neighbors(i as u32).iter().any(|&j| !ocean[j as usize]);
            assert!(w[i] >= 0.0 && w[i].is_finite());
            if !coastal {
                assert_eq!(w[i].to_bits(), 0.0_f64.to_bits(), "cell {i}");
            }
        }
    }
    let assert_coast = |w: &[f64], lat0: f64, lat1: f64, lon0: f64, lon1: f64| {
        let (sum, lo, hi) = band(w, lat0, lat1, lon0, lon1);
        let exact = integral(lo, hi);
        println!(
            "{lat0}..{lat1}, {lon0}..{lon1}: {:.4} Sv against {:.4} Sv ({lo:.2}..{hi:.2})",
            sum / 1e6,
            exact / 1e6
        );
        assert!((sum - exact).abs() <= 0.05 * exact);
        exact
    };
    let west = assert_coast(&southward, 15.0, 45.0, -10.0, 1.0);
    assert!((west / 1e6 - 4.4).abs() < 0.3, "{}", west / 1e6);
    assert_coast(&southward, -45.0, -15.0, 59.0, 70.0);
    assert_coast(&northward, -45.0, -15.0, -10.0, 1.0);
    assert_coast(&northward, 15.0, 45.0, 59.0, 70.0);
    // The onshore sides: at most 2 % of the offshore transport (notches of
    // the Voronoi coast).
    for (w, lat0, lat1, lon0, lon1) in [
        (&southward, -45.0, -15.0, -10.0, 1.0),
        (&southward, 15.0, 45.0, 59.0, 70.0),
        (&northward, 15.0, 45.0, -10.0, 1.0),
        (&northward, -45.0, -15.0, 59.0, 70.0),
    ] {
        let (sum, _, _) = band(w, lat0, lat1, lon0, lon1);
        println!(
            "onshore {lat0}..{lat1}, {lon0}..{lon1}: {:.4} Sv",
            sum / 1e6
        );
        assert!(sum <= 0.02 * west);
    }
}

// ---------------------------------------------------------------------------
// Conservation.

/// The closed basin of ticket M4-04 (10–50° N, 40° W to 40° E), on a planet
/// without radiation or diffusion (`A = B = D = 0`), its currents under the
/// zonal stress `−0.1 cos(π (φ − 10°)/40°)` Pa, and no upwelling: the
/// advection alone.
fn closed_basin() -> (Vec<bool>, SeaSurfaceModel, OceanCurrents) {
    let g = grid_10k();
    let ocean: Vec<bool> = (0..g.len())
        .map(|i| {
            let (lat, lon) = lat_lon_deg(g, i);
            lat > 10.0 && lat < 50.0 && lon > -40.0 && lon < 40.0
        })
        .collect();
    let stress = zonal_stress(g, |phi| {
        -0.1 * (PI * (phi - 10.0 * DEG) / (40.0 * DEG)).cos()
    });
    let currents = OceanModel::new(&OceanParams::earth(), g, &ocean).currents(&stress);
    let earth = PlanetParams::earth();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &silent,
        g,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, g),
    );
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        g,
        earth.radius_m,
        &currents.transport_m3_s,
        no_upwelling(g.len()),
    );
    (ocean, model, currents)
}

#[test]
fn the_advection_conserves_heat_in_a_closed_basin() {
    // Criterion 2. The advective flux of an edge is the same from both
    // sides with the opposite sign, bit for bit, so the fluxes of a random
    // temperature field sum to zero over the basin (to rounding, 10⁻¹² of
    // Σ |flux|); a uniform temperature gives each cell fluxes that sum to
    // zero within 10⁻¹² of its largest (its transports do, ticket M4-04);
    // and a year of implicit steps of the advection alone keeps the basin's
    // heat Σ a C T within the bound of the solver's tolerance and every
    // temperature within the start's range (the upwind scheme is monotone),
    // while moving the temperatures by kelvins. Since ticket M4-11 the
    // field lies above 273.15 K (open water, whose heat is `C T`; the
    // frozen basin is `a_frozen_basin_conserves_its_enthalpy`): 275 to
    // 300 K instead of 270 to 300 K.
    let g = grid_10k();
    let n = g.len();
    let (ocean, model, currents) = closed_basin();
    let offsets = offsets(g);
    let mut rng = Rng::for_stream(1, "test/sea_surface/basin");
    let random: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(275.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    let flux = model.advective_heat_flux_w(&random);
    let (mut sum, mut magnitude, mut moving) = (0.0, 0.0, 0);
    for i in 0..n {
        for k in offsets[i]..offsets[i + 1] {
            let j = g.neighbors(i as u32)[k - offsets[i]] as usize;
            let back = reverse_entry(g, &offsets, i, j);
            assert_eq!(flux[back].abs().to_bits(), flux[k].abs().to_bits());
            assert!(flux[k] == 0.0 || flux[back].is_sign_negative() != flux[k].is_sign_negative());
            if !(ocean[i] && ocean[j]) {
                assert_same(flux[k].abs(), 0.0);
            }
            sum += flux[k];
            magnitude += flux[k].abs();
            moving += usize::from(flux[k] != 0.0);
        }
    }
    println!("basin: Σ flux {sum:e} of Σ |flux| {magnitude:e}, {moving} entries");
    assert!(moving > 1_000);
    assert!(sum.abs() <= 1e-12 * magnitude);
    let uniform = model.advective_heat_flux_w(&vec![288.0; n]);
    let mut worst: f64 = 0.0;
    for i in 0..n {
        let cell = &uniform[offsets[i]..offsets[i + 1]];
        let largest = cell.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
        let total: f64 = cell.iter().sum();
        if largest > 0.0 {
            worst = worst.max(total.abs() / largest);
        }
    }
    println!("uniform: largest cell sum {worst:e} of its largest flux");
    assert!(worst <= 1e-12);
    // The advection alone, a year of sub-steps (no sunlight, no radiation).
    let areas: Vec<f64> = (0..n).map(|i| g.area_sr(i as u32)).collect();
    let capacity = model.balance().heat_capacity_j_m2_k().to_vec();
    let heat = |t: &[f64]| -> f64 {
        let mut h = 0.0;
        for i in 0..n {
            if ocean[i] {
                h += areas[i] * capacity[i] * t[i];
            }
        }
        h
    };
    let (lo, hi) = (0..n)
        .filter(|&i| ocean[i])
        .fold((f64::MAX, f64::MIN), |(a, b), i| {
            (a.min(random[i]), b.max(random[i]))
        });
    let start = heat(&random);
    let mut t = random.clone();
    let dark = vec![0.0; n];
    let mut drift: f64 = 0.0;
    for month in 0..MONTHS {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let budget = model.substep(month, &mut t, &dark);
            assert!(budget.solve.converged());
            drift = drift.max((heat(&t) - start).abs() / start);
            for i in 0..n {
                if ocean[i] {
                    assert!(t[i] >= lo - 1e-9 && t[i] <= hi + 1e-9, "cell {i}: {}", t[i]);
                } else {
                    assert!((t[i] - 280.0).abs() <= 1e-9);
                }
            }
        }
    }
    let moved = (0..n).fold(0.0_f64, |a, i| a.max((t[i] - random[i]).abs()));
    println!("a year of advection: heat drift {drift:e}, largest change {moved:.2} K");
    assert!(moved > 1.0);
    assert!(drift <= 1e-10);
    // The currents are those of the basin.
    assert!(currents.transport_m3_s.iter().any(|&q| q > 1e6));
}

#[test]
fn the_decoupled_operator_scales_the_diffusion_only() {
    // Ticket M4-28 (review): the closed basin of
    // `the_advection_conserves_heat_in_a_closed_basin` with Earth's
    // diffusion, its currents and shares of the transport from 0.05 to 1
    // (a hash of the cell). Without frozen cells, the operator with the
    // shares less the operator without them is, entry by entry, the
    // Laplacian with the shares less the Laplacian without them
    // (`Laplacian::matrix_with_factors` and `Laplacian::matrix` with no
    // mass): the shares scale the diffusion by the harmonic mean of each
    // edge's two cells and leave the advection as it is (within 10⁻¹² of
    // the largest entry).
    let g = grid_10k();
    let n = g.len();
    let (ocean, _, currents) = closed_basin();
    let earth = PlanetParams::earth();
    let balance = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        g,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, g),
    );
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        g,
        earth.radius_m,
        &currents.transport_m3_s,
        no_upwelling(n),
    );
    let shares: Vec<f64> = (0..n)
        .map(|i| 0.05 + 0.95 * (fnv1a64(&(i as u64).to_le_bytes()) % 1000) as f64 / 999.0)
        .collect();
    let none = vec![false; n];
    let with = model.operator_with(0, &none, Some(&shares));
    let without = model.operator_with(0, &none, None);
    let d = model.balance().params().diffusion_w_m2_k;
    let laplacian = model.balance().laplacian();
    let zeros = vec![0.0; n];
    let scaled = laplacian.matrix_with_factors(&zeros, d, &shares);
    let whole = laplacian.matrix(&zeros, d);
    let largest = without
        .diagonal()
        .iter()
        .fold(0.0_f64, |m, &x| m.max(x.abs()));
    let mut worst = 0.0_f64;
    for i in 0..n {
        let expected = scaled.diagonal()[i] - whole.diagonal()[i];
        worst = worst.max((with.diagonal()[i] - without.diagonal()[i] - expected).abs());
        let (columns, values) = with.row(i);
        let (columns_without, values_without) = without.row(i);
        let (columns_scaled, values_scaled) = scaled.row(i);
        let (columns_whole, values_whole) = whole.row(i);
        assert!(
            columns == columns_without && columns == columns_scaled && columns == columns_whole
        );
        for k in 0..columns.len() {
            let expected = values_scaled[k] - values_whole[k];
            worst = worst.max((values[k] - values_without[k] - expected).abs());
        }
    }
    println!("largest difference {worst:e} of the largest entry {largest:e}");
    assert!(worst <= 1e-12 * largest, "{worst:e}");
    assert!(with != without);
}

#[test]
fn a_frozen_basin_conserves_its_enthalpy() {
    // Ticket M4-11, criterion 2: the closed basin of
    // `the_advection_conserves_heat_in_a_closed_basin` with a random sea of
    // 250 to 300 K, much of it under ice. The water of a cell colder than
    // T_fz = 271.35 K lies at T_fz under its ice, so the flux out of such
    // a cell is `ρ_w c_w Q_e T_fz`, bit for bit, and the flux of each edge
    // is still the same from both sides: the fluxes of the basin sum to
    // zero within 10⁻¹² of Σ |flux|. A year of the advection alone (no
    // sunlight, radiation or diffusion) keeps the basin's enthalpy
    // Σ a H(T) within 10⁻¹⁰ of the heat of its water Σ a C_ocean T
    // (the solver's bound), and the currents melt the ice they carry warm
    // water under: frozen cells downstream of warm water warm.
    let g = grid_10k();
    let n = g.len();
    let (ocean, model, currents) = closed_basin();
    let offsets = offsets(g);
    let t_fz = 273.15 - 1.8;
    let mut rng = Rng::for_stream(1, "test/sea_surface/frozen_basin");
    let random: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(250.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    let flux = model.advective_heat_flux_w(&random);
    let (mut sum, mut magnitude, mut frozen_out) = (0.0, 0.0, 0);
    for i in 0..n {
        for k in offsets[i]..offsets[i + 1] {
            let j = g.neighbors(i as u32)[k - offsets[i]] as usize;
            let back = reverse_entry(g, &offsets, i, j);
            assert_eq!(flux[back].abs().to_bits(), flux[k].abs().to_bits());
            sum += flux[k];
            magnitude += flux[k].abs();
            // Out of a frozen cell: ρ_w c_w Q_e T_fz, bit for bit.
            let q = currents.transport_m3_s[k];
            if q > 0.0 && random[i] < t_fz {
                frozen_out += 1;
                assert_eq!(flux[k].to_bits(), (1025.0 * 3990.0 * q * t_fz).to_bits());
            }
        }
    }
    println!("frozen basin: Σ flux {sum:e} of Σ |flux| {magnitude:e}; {frozen_out} out of ice");
    assert!(frozen_out > 100);
    assert!(sum.abs() <= 1e-12 * magnitude);
    let areas: Vec<f64> = (0..n).map(|i| g.area_sr(i as u32)).collect();
    let balance = model.balance();
    let ocean_capacity = balance.params().ocean_heat_capacity_j_m2_k;
    let enthalpy = |t: &[f64]| -> f64 {
        let h = balance.enthalpy_j_m2(t);
        (0..n).filter(|&i| ocean[i]).map(|i| areas[i] * h[i]).sum()
    };
    let scale: f64 = (0..n)
        .filter(|&i| ocean[i])
        .map(|i| areas[i] * ocean_capacity * random[i])
        .sum();
    let start = enthalpy(&random);
    let mut t = random.clone();
    let dark = vec![0.0; n];
    let (mut drift, mut most): (f64, u32) = (0.0, 0);
    for month in 0..MONTHS {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let budget = model.substep(month, &mut t, &dark);
            assert!(budget.solve.converged() && budget.settled, "{budget:?}");
            most = most.max(budget.iterations);
            drift = drift.max((enthalpy(&t) - start).abs() / scale);
        }
    }
    let warmed = (0..n)
        .filter(|&i| ocean[i] && random[i] < 263.15 && t[i] > random[i] + 1.0)
        .count();
    println!(
        "a year of advection under ice: enthalpy drift {drift:e}, {warmed} frozen cells \
         warmed, at most {most} iterations"
    );
    assert!(drift <= 1e-10);
    assert!(warmed > 10);
    assert!(most > 1);
}

#[test]
fn a_frozen_cell_takes_no_upwelling() {
    // Ticket M4-11: the planet of
    // `upwelling_cools_its_cell_and_returns_the_heat_by_area` (no sunlight,
    // radiation, diffusion or currents; 1 Sv of upwelling in a neighbour
    // `c` of the land cell 0), with `c` at 260 K under ice: its water lies
    // at T_fz, so upwelling takes no heat and returns none, and every cell
    // keeps its temperature (within 10⁻⁹ K); with `c` at 290 K the
    // upwelling took heat (that test).
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let ocean: Vec<bool> = (0..n).map(|i| i != 0).collect();
    let earth = PlanetParams::earth();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &silent,
        &grid,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &grid),
    );
    let c = grid.neighbors(0)[0] as usize;
    let mut upwelling = no_upwelling(n);
    upwelling[0][c] = 1e6;
    let entries: usize = (0..n).map(|i| grid.neighbors(i as u32).len()).sum();
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        &grid,
        earth.radius_m,
        &vec![0.0; entries],
        upwelling,
    );
    let mut t = vec![290.0; n];
    t[c] = 260.0;
    let start = t.clone();
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    println!("cell {c} at {:.9} K; budget {budget:?}", t[c]);
    assert_same(budget.upwelling_w_m2, 0.0);
    assert!(budget.settled);
    assert!(t.iter().zip(&start).all(|(a, b)| (a - b).abs() <= 1e-9));
}

/// The closed basin of `the_advection_conserves_heat_in_a_closed_basin`
/// (no sunlight, radiation or diffusion) with 1 Sv of upwelling at one
/// cell and the thresholds of the ice far below its temperatures (275 to
/// 300 K): its ocean, the model and the cell that upwells.
fn warm_basin() -> (Vec<bool>, SeaSurfaceModel, usize) {
    let g = grid_10k();
    let n = g.len();
    let (ocean, _, currents) = closed_basin();
    let earth = PlanetParams::earth();
    let warm = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        melting_temperature_k: 20.0,
        frozen_temperature_k: 10.0,
        sea_water_freezing_temperature_k: 5.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &warm,
        g,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, g),
    );
    let upwelled = (0..n).find(|&i| ocean[i]).expect("an ocean cell");
    let mut upwelling = no_upwelling(n);
    for month in &mut upwelling {
        month[upwelled] = 1e6;
    }
    let params = SeaSurfaceParams {
        freezing_temperature_k: 5.0,
        ..SeaSurfaceParams::single_layer()
    };
    let model = SeaSurfaceModel::new(
        balance,
        &params,
        g,
        earth.radius_m,
        &currents.transport_m3_s,
        upwelling,
    );
    (ocean, model, upwelled)
}

/// `z = A⁻¹ s` of month `month`'s matrix of open water by hand: the solve of
/// ticket M4-05 (BiCGSTAB with the model's hierarchy, from zero, to
/// 10⁻¹²).
fn open_return_by_hand(model: &SeaSurfaceModel, month: usize) -> Vec<f64> {
    let matrix = model.matrix(&model.step_mass, &model.upwelling_coupling[month]);
    let mut z = vec![0.0; model.len()];
    let solve = multigrid::bicgstab(
        &matrix,
        &model.step_multigrid,
        &model.share,
        1e-12,
        SOLVER_MAX_ITERATIONS,
        &mut z,
    );
    assert!(solve.converged(), "{solve:?}");
    z
}

#[test]
fn without_ice_it_is_m4_05() {
    // Ticket M4-11: where no cell lies below `T_m` or `T_fz`, every
    // sub-step takes one solve of the system of ticket M4-05 (the month's
    // matrix of open water, its multigrid and the return of the upwelled
    // heat by Sherman–Morrison with the month's `z`; the right-hand side
    // `a C T / Δt + u T_fz`), bit for bit: the warm basin (`warm_basin`), a
    // year from a random sea. Since ticket M4-30 the month's `z` is made
    // when first taken, the solve of ticket M4-05 by hand.
    let g = grid_10k();
    let n = g.len();
    let (ocean, model, upwelled) = warm_basin();
    let mut rng = Rng::for_stream(1, "test/sea_surface/without_ice");
    let mut t: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(275.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    let dark = vec![0.0; n];
    let areas = model.balance().areas_sr();
    let capacity = model.balance().heat_capacity_j_m2_k();
    let dt = model.balance().substep_s();
    for month in 0..MONTHS {
        let u = &model.upwelling_coupling[month];
        let matrix = model.matrix(&model.step_mass, u);
        let z = open_return_by_hand(&model, month);
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let mut rhs: Vec<f64> = (0..n)
                .map(|i| areas[i] * (capacity[i] * t[i] / dt) + u[i] * 5.0)
                .collect();
            let mut by_hand = t.clone();
            model.solve_with_return(
                (&matrix, &model.step_multigrid),
                &model.step_mass,
                (u, None),
                &z,
                &mut rhs,
                &mut by_hand,
            );
            let budget = model.substep(month, &mut t, &dark);
            assert_eq!(budget.iterations, 1);
            assert!(budget.settled && budget.solve.converged());
            for (a, b) in t.iter().zip(&by_hand) {
                assert_same(*a, *b);
            }
        }
    }
    assert!(t[upwelled] < 275.0 && t.iter().all(|&x| x > 20.0));
}

#[test]
fn the_open_water_returns_are_made_when_first_taken() {
    // Ticket M4-30: `SeaSurfaceModel::new` solves no month's `z`; each is
    // made the first time the month's open-water path takes it, the solve
    // of ticket M4-05 bit for bit (the warm basin, a sub-step of each
    // month). Earth's sea surface, some cell of which is under ice or the
    // winter inversion in every month, never takes one through its years
    // (10,000 cells, its periodic state run).
    let (_, model, _) = warm_basin();
    assert!(model.returns.iter().all(|z| z.get().is_none()));
    let dark = vec![0.0; model.len()];
    let mut t = vec![290.0; model.len()];
    for month in 0..MONTHS {
        assert!(model.returns[month].get().is_none(), "month {month}");
        model.substep(month, &mut t, &dark);
        let made = model.returns[month].get().expect("the month's z");
        let by_hand = open_return_by_hand(&model, month);
        assert_eq!(made.len(), by_hand.len());
        for (a, b) in made.iter().zip(&by_hand) {
            assert_same(*a, *b);
        }
        assert!(model.returns[month + 1..].iter().all(|z| z.get().is_none()));
    }
    let earth = &earth_single_sea_10k().model;
    assert!(earth_single_sea_10k().temperature.years > 1);
    assert!(earth.returns.iter().all(|z| z.get().is_none()));
}

#[test]
fn the_return_under_ice_is_solved_inside_bicgstab() {
    // Ticket M4-30: the system of a January sub-step of Earth's sea surface
    // (10,000 cells, a year from the warm start) under ice and the winter
    // inversion, with the return of the upwelled heat,
    // `(A − s uᵀ) T' = b − s Σ u T_fz` (the frozen cells' water at T_fz,
    // the decoupled diffusion, the couplings of the cells that upwell):
    // solved inside BiCGSTAB with the rank-one term (`solve_iced`) and by
    // Sherman–Morrison by hand, `T' = y + z (u·y) / (1 − u·z)` with `y` and
    // `z = A⁻¹ s` solved to 10⁻¹⁰ and 10⁻¹² as ticket M4-11 did. Within
    // 10⁻⁵ K of each other, both with a true residual of the system within
    // 10⁻⁹ of its right-hand side (the solves stop at 10⁻¹⁰).
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let mut t = model.warm_start(&insolation);
    for (k, q) in insolation.iter().enumerate() {
        model.month(k, &mut t, q);
    }
    let balance = model.balance();
    let p = balance.params();
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let dt = balance.substep_s();
    let areas = balance.areas_sr();
    let ocean = balance.ocean();
    let n = model.len();
    let t_fz = model.params.freezing_temperature_k;
    let albedos = balance.albedos(0, &t);
    let absorbed: Vec<f64> = (0..n)
        .map(|i| insolation[0][i] * (1.0 - albedos[i]))
        .collect();
    let factors = balance
        .inversion_factors(&t, &absorbed)
        .expect("the winter inversion");
    let mut pieces = Vec::new();
    balance.pieces_into(&t, &mut pieces);
    let frozen: Vec<bool> = (0..n).map(|i| ocean[i] && t[i] < t_fz).collect();
    let u = &model.upwelling_coupling[0];
    let couplings: Vec<f64> = (0..n).map(|i| if frozen[i] { 0.0 } else { u[i] }).collect();
    let operator = model.operator_with(0, &frozen, Some(&factors));
    let base = operator.diagonal();
    let matrix = operator.with_diagonal(
        (0..n)
            .map(|i| {
                base[i] + areas[i] * (balance.capacity_in(i, pieces[i]) / dt + b) + couplings[i]
            })
            .collect(),
    );
    let hierarchy = Multigrid::with_prolongators_of(matrix.clone(), balance.step_multigrid());
    let rhs: Vec<f64> = (0..n)
        .map(|i| {
            let c = balance.capacity_in(i, pieces[i]);
            areas[i] * (c * t[i] / dt + absorbed[i] - a + b * ZERO_CELSIUS_K)
                + couplings[i] * t_fz
                + model.frozen_inflow(0, i, &frozen)
        })
        .collect();
    let returned = couplings.iter().sum::<f64>() * t_fz;
    let shifted: Vec<f64> = rhs
        .iter()
        .zip(&model.share)
        .map(|(r, s)| r - s * returned)
        .collect();
    // Inside BiCGSTAB.
    let mut inside = t.clone();
    let mut b_inside = rhs.clone();
    let solve = model.solve_iced(
        (&matrix, &hierarchy),
        (&couplings, None),
        &mut b_inside,
        &mut inside,
    );
    assert!(solve.converged(), "{solve:?}");
    // Sherman–Morrison by hand.
    let mut z = vec![0.0; n];
    let zs = multigrid::bicgstab(&matrix, &hierarchy, &model.share, 1e-12, 20_000, &mut z);
    let mut y = t.clone();
    let ys = multigrid::bicgstab(&matrix, &hierarchy, &shifted, 1e-10, 20_000, &mut y);
    assert!(zs.converged() && ys.converged());
    let uy: f64 = couplings.iter().zip(&y).map(|(p, q)| p * q).sum();
    let uz: f64 = couplings.iter().zip(&z).map(|(p, q)| p * q).sum();
    let formula: Vec<f64> = y
        .iter()
        .zip(&z)
        .map(|(p, q)| p + q * uy / (1.0 - uz))
        .collect();
    let residual = |x: &[f64]| -> f64 {
        let mut ax = vec![0.0; n];
        matrix.apply(x, &mut ax);
        let ux: f64 = couplings.iter().zip(x).map(|(p, q)| p * q).sum();
        let (mut rr, mut bb) = (0.0, 0.0);
        for i in 0..n {
            let r = ax[i] - model.share[i] * ux - shifted[i];
            rr += r * r;
            bb += shifted[i] * shifted[i];
        }
        (rr / bb).sqrt()
    };
    let worst = inside
        .iter()
        .zip(&formula)
        .map(|(p, q)| (p - q).abs())
        .fold(0.0_f64, f64::max);
    let (r_inside, r_formula) = (residual(&inside), residual(&formula));
    let frozen_cells = frozen.iter().filter(|&&f| f).count();
    let upwelling = couplings.iter().filter(|&&c| c > 0.0).count();
    println!(
        "{frozen_cells} frozen cells, {upwelling} upwelling, u·z = {uz:.3e}: {} iterations \
         inside against {} + {}; within {worst:.2e} K; residuals {r_inside:.1e} and \
         {r_formula:.1e}",
        solve.iterations, ys.iterations, zs.iterations
    );
    assert!(frozen_cells > 0 && upwelling > 0);
    for (a, b) in b_inside.iter().zip(&shifted) {
        assert_same(*a, *b);
    }
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(
        r_inside <= 1e-9 && r_formula <= 1e-9,
        "{r_inside:e}, {r_formula:e}"
    );
}

#[test]
fn without_its_return_vector_the_return_is_solved_inside_bicgstab() {
    // Ticket M4-42: where the return's vector `z = A⁻¹ s` does not converge
    // with the fallbacks, `return_vector` gives none and `solve_with_return`
    // solves the return inside BiCGSTAB (`solve_iced`), bit for bit, instead
    // of dividing by `Σ mass z` = 0. January's open-water system of Earth's
    // sea surface (10,000 cells) from its warm start, with a right-hand side
    // of the sub-step's form: within 10⁻⁵ K of the Sherman–Morrison solve
    // with `z` (both stop at 10⁻¹⁰).
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let t = model.warm_start(&insolation);
    let balance = model.balance();
    let (b, dt) = (balance.params().olr_slope_w_m2_k, balance.substep_s());
    let (areas, capacities) = (balance.areas_sr(), balance.heat_capacity_j_m2_k());
    let t_fz = model.params.freezing_temperature_k;
    let u = &model.upwelling_coupling[0];
    assert!(model.returns_heat(u));
    let matrix = with_couplings(&model.month_operator(0), &model.step_mass, u);
    let rhs: Vec<f64> = (0..model.len())
        .map(|i| areas[i] * (capacities[i] * t[i] / dt + b * t[i] - 30.0) + u[i] * t_fz)
        .collect();
    let z = model.open_return(0).to_vec();
    assert!(!z.is_empty());
    let mut with_z = t.clone();
    let solve = model.solve_with_return(
        (&matrix, &model.step_multigrid),
        &model.step_mass,
        (u, None),
        &z,
        &mut rhs.clone(),
        &mut with_z,
    );
    assert!(solve.converged());
    let mut without = t.clone();
    let solve = model.solve_with_return(
        (&matrix, &model.step_multigrid),
        &model.step_mass,
        (u, None),
        &[],
        &mut rhs.clone(),
        &mut without,
    );
    assert!(solve.converged());
    let mut inside = t.clone();
    model.solve_iced(
        (&matrix, &model.step_multigrid),
        (u, None),
        &mut rhs.clone(),
        &mut inside,
    );
    assert_eq!(without, inside);
    let worst = with_z
        .iter()
        .zip(&without)
        .map(|(p, q)| (p - q).abs())
        .fold(0.0_f64, f64::max);
    println!("within {worst:.2e} K");
    assert!(worst <= 1e-5, "{worst:e}");
}

#[test]
fn the_months_take_the_year_before_s_prediction() {
    // Ticket M4-30, as the energy balance's test of the same name: Earth's
    // sea surface (10,000 cells), a year from the warm start recorded by
    // the months, then the next year's sub-steps along the months' path
    // (the month's hierarchy under ice or the winter inversion kept, the
    // year before's prediction, the return inside BiCGSTAB) against each
    // sub-step solved afresh from the same start: within 10⁻⁵ K, every one
    // converged and settled and its budget closing to 10⁻⁵ W/m²
    // (`the_budget_closes_in_every_substep`); `month_recording` with the
    // same record the same months and end, bit for bit (the prototype:
    // within 1.9 × 10⁻⁶ K, 149 Newton iterations against 156).
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let steps = energy_balance::SUBSTEPS_PER_MONTH;
    let n = model.len();
    let mut t = model.warm_start(&insolation);
    let mut record = vec![Vec::new(); MONTHS * steps];
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(k, &mut t, q, &mut record[k * steps..]);
    }
    let start = t.clone();
    let mut recorded = record.clone();
    let (mut worst, mut imbalance) = (0.0_f64, 0.0_f64);
    let (mut path_iterations, mut fresh_iterations, mut predicted) = (0, 0, 0);
    let mut means = Vec::new();
    for (k, q) in insolation.iter().enumerate() {
        let matrix = model.matrix(&model.step_mass, &model.upwelling_coupling[k]);
        let (mut system, mut previous): (_, Option<Vec<f64>>) = (None, None);
        let mut sum: Vec<f64> = t.iter().map(|x| 0.5 * x).collect();
        for step in 0..steps {
            let from_year = energy_balance::year_before(&record[k * steps..], step, &t);
            predicted += usize::from(from_year.is_some());
            let guess = from_year.or_else(|| {
                previous
                    .as_ref()
                    .map(|p| energy_balance::extrapolate(p, &t))
            });
            record[k * steps + step] = t.clone();
            previous = Some(t.clone());
            let mut fresh = t.clone();
            let alone = model.substep(k, &mut fresh, q);
            let b = model.step(
                (&model.operator, &matrix),
                k,
                &mut t,
                q,
                (&mut system, guess.as_deref()),
            );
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
            let weight = if step + 1 == steps { 0.5 } else { 1.0 };
            for (s, &x) in sum.iter_mut().zip(t.iter()) {
                *s += weight * x;
            }
        }
        means.push(sum.iter().map(|s| s / steps as f64).collect::<Vec<f64>>());
    }
    println!(
        "{predicted} sub-steps predicted by the year before; within {worst:.2e} K of the \
         sub-steps solved afresh, budgets within {imbalance:.2e} W/m², {path_iterations} \
         Newton iterations against {fresh_iterations}"
    );
    assert_eq!(predicted, MONTHS * steps - 1);
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(imbalance <= 1e-5, "{imbalance:e}");
    let mut u = start;
    for (k, q) in insolation.iter().enumerate() {
        let mean = model.month_recording(k, &mut u, q, &mut recorded[k * steps..]);
        for (a, b) in mean.iter().zip(&means[k]) {
            assert_same(*a, *b);
        }
    }
    for (a, b) in u.iter().zip(&t) {
        assert_same(*a, *b);
    }
    for (a, b) in recorded.iter().flatten().zip(record.iter().flatten()) {
        assert_same(*a, *b);
    }
}

#[test]
fn currents_melt_the_ice_they_flow_under() {
    // Ticket M4-11 (review): the water under ice is carried at T_fz in the
    // sub-step itself. One sub-step on an ocean planet of 2,000 cells
    // without sunlight, radiation, diffusion or upwelling (A = B = D = 0)
    // whose only current is a loop of Q = 10⁵ m³/s through three mutually
    // adjacent cells, i → j → k → i: i open at 290 K, j under full ice at
    // 250 K, k open at 280 K. With the masses m = a C_ocean / Δt of the
    // open cells and g = ρ_w c_w Q / R² (W/K per steradian), written out
    // here, the step is
    //   k: m_k (T'_k − T_k) = g (T_fz − T'_k)    (k takes j's water at T_fz),
    //   i: m_i (T'_i − T_i) = g (T'_k − T'_i),
    //   j: a_j (H(T'_j) − H(T_j)) / Δt = g (T'_i − T_fz),
    // so T'_k = (m_k T_k + g T_fz) / (m_k + g), T'_i = (m_i T_i + g T'_k) /
    // (m_i + g), and the ice of j takes the heat of i's water above T_fz,
    // ΔH_j = Δt g (T'_i − T_fz) / a_j (measured 1.60 × 10⁷ J/m², 1.5 K of
    // the air's capacity, so j stays under full ice); every other cell
    // keeps its temperature. Water moved at the cell's temperature instead
    // would give k water at 250 K (T'_k 0.070 K lower) and take j's heat
    // out at 250 K.
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let ocean = vec![true; n];
    let earth = PlanetParams::earth();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &silent,
        &grid,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &grid),
    );
    let i = 0_usize;
    let j = grid.neighbors(0)[0] as usize;
    let k = grid
        .neighbors(0)
        .iter()
        .map(|&c| c as usize)
        .find(|&c| c != j && grid.neighbors(j as u32).iter().any(|&d| d as usize == c))
        .expect("a common neighbour");
    let offsets = offsets(&grid);
    let entry = |from: usize, to: usize| reverse_entry(&grid, &offsets, to, from);
    let q = 1e5;
    let mut transport = vec![0.0; offsets[n]];
    for (from, to) in [(i, j), (j, k), (k, i)] {
        transport[entry(from, to)] = q;
        transport[entry(to, from)] = -q;
    }
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        &grid,
        earth.radius_m,
        &transport,
        no_upwelling(n),
    );
    let r2 = earth.radius_m * earth.radius_m;
    let g = 1025.0 * 3990.0 * q / r2;
    let t_fz = 273.15 - 1.8;
    let dt = earth.orbital_period_s / 48.0;
    let ocean_capacity = EnergyBalanceParams::earth().ocean_heat_capacity_j_m2_k;
    let area = |c: usize| grid.area_sr(c as u32);
    let mass = |c: usize| area(c) * ocean_capacity / dt;
    let mut t = vec![285.0; n];
    (t[i], t[j], t[k]) = (290.0, 250.0, 280.0);
    let start = t.clone();
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    let expected_k = (mass(k) * 280.0 + g * t_fz) / (mass(k) + g);
    let expected_i = (mass(i) * 290.0 + g * expected_k) / (mass(i) + g);
    let melted = dt * g * (expected_i - t_fz) / area(j);
    let p = model.balance().params();
    let gained = p.ocean_enthalpy_j_m2(t[j]) - p.ocean_enthalpy_j_m2(250.0);
    let unmasked_k = (mass(k) * 280.0 + g * 250.0) / (mass(k) + g);
    println!(
        "i {:.9} K against {expected_i:.9}, k {:.9} K against {expected_k:.9} (at the \
         cell's temperature {unmasked_k:.9}), j {:.6} K, ΔH_j {gained:e} against {melted:e} \
         J/m²; budget {budget:?}",
        t[i], t[k], t[j]
    );
    assert!(budget.settled && budget.solve.converged());
    assert!((t[k] - expected_k).abs() <= 1e-8);
    assert!((t[i] - expected_i).abs() <= 1e-8);
    assert!((gained - melted).abs() <= 1e-7 * melted);
    assert!(t[j] < p.sea_water_freezing_temperature_k && t[j] > 250.0 + 1.0);
    assert!(expected_k - unmasked_k > 0.05);
    for c in (0..n).filter(|&c| c != i && c != j && c != k) {
        assert!((t[c] - start[c]).abs() <= 1e-9, "cell {c}: {}", t[c]);
    }
}

/// The largest `|storage − (absorbed − emitted)|` (W/m²) of a year of
/// sub-steps of `model` from its warm start, the most heat upwelling took
/// in a sub-step, and the sub-steps in which a cell takes a share of the
/// transport below 1 under the winter inversion (of the cells, with one
/// layer or two) and in which an ice sheet's surface inversion cuts a
/// cell's emission (ticket M4-69); every solve converged and every sub-step
/// settled (ticket M4-11).
fn year_budget(
    model: &SeaSurfaceModel,
    insolation: &[Vec<f64>; MONTHS],
) -> (f64, f64, usize, usize) {
    let mut t = model.warm_start(insolation);
    assert_eq!(t.len(), model.state_len());
    let n = model.len();
    let (mut worst, mut upwelled): (f64, f64) = (0.0, 0.0);
    let (mut most, mut decoupled, mut inverted) = (0, 0, 0);
    let balance = model.balance();
    for (month, ins) in insolation.iter().enumerate() {
        for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
            let cells = &t[..n];
            let albedos = balance.albedos(month, cells);
            let absorbed: Vec<f64> = (0..n).map(|i| ins[i] * (1.0 - albedos[i])).collect();
            decoupled += usize::from(balance.inversion_factors(cells, &absorbed).is_some());
            inverted += usize::from(
                balance
                    .inversion_emission_w_m2(cells, &absorbed)
                    .is_some_and(|cut| cut.iter().any(|&c| c > 0.0)),
            );
            let b = model.substep(month, &mut t, ins);
            assert!(b.solve.converged() && b.settled, "{b:?}");
            worst = worst.max((b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2)).abs());
            upwelled = upwelled.max(b.upwelling_w_m2);
            most = most.max(b.iterations);
        }
    }
    println!(
        "at most {most} Newton iterations a sub-step, {decoupled} decoupled, {inverted} with an \
         ice sheet's surface emitting below its column"
    );
    (worst, upwelled, decoupled, inverted)
}

#[test]
fn the_budget_closes_in_every_substep() {
    // Criterion 2: Earth on 10,000 cells, a year from the warm start; the
    // advection and the upwelling with its return create no heat, so the
    // storage equals the sunlight absorbed less the radiation emitted in
    // every sub-step within 10⁻⁵ W/m², while upwelling takes (and the
    // return gives back) more than 1 W/m² over the planet: without the
    // return the budget would miss by that much. Since ticket M4-28 most
    // sub-steps decouple the diffusion of dark snow and ice (the winter
    // inversion), which still moves heat without making it; and since ticket
    // M4-69 the ice sheets' surfaces emit below their columns in some
    // sub-steps, which the budget's emission counts.
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let (worst, upwelled, decoupled, inverted) = year_budget(model, &insolation);
    println!("largest imbalance {worst:e} W/m², upwelling up to {upwelled:.3} W/m²");
    assert!(worst <= 1e-5);
    assert!(upwelled > 1.0);
    assert!(decoupled > energy_balance::YEAR_SUBSTEPS / 2, "{decoupled}");
    assert!(inverted > 0, "{inverted}");
}

#[test]
fn upwelling_cools_its_cell_and_returns_the_heat_by_area() {
    // One sub-step on a planet without sunlight, radiation, diffusion or
    // currents (A = B = D = 0), 2,000 cells, land only at cell 0, a uniform
    // 290 K, and 1 Sv of upwelling in one neighbour `c` of cell 0, written
    // out here: u_c = κ ρ_w c_w W / R² = 0.3 × 1025 × 3990 × 10⁶ / R². With
    // m_i = a_i C_i / Δt and the share s_i = a_i / Σ_ocean a, the step is
    // m_c (T'_c − T₀) = −u_c (T'_c − T_fz) + s_c u_c (T'_c − T_fz), so
    // T'_c = T_fz + m_c (T₀ − T_fz) / (m_c + (1 − s_c) u_c), and every other
    // ocean cell warms by s_i u_c (T'_c − T_fz) / m_i; land keeps 290 K, and
    // the heat of the planet does not change.
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let ocean: Vec<bool> = (0..n).map(|i| i != 0).collect();
    let earth = PlanetParams::earth();
    let silent = EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    };
    let balance = EnergyBalance::new(
        &silent,
        &grid,
        &heights_of(&ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, &grid),
    );
    let c = grid.neighbors(0)[0] as usize;
    let mut upwelling = no_upwelling(n);
    upwelling[0][c] = 1e6;
    let entries: usize = (0..n).map(|i| grid.neighbors(i as u32).len()).sum();
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        &grid,
        earth.radius_m,
        &vec![0.0; entries],
        upwelling,
    );
    let r2 = earth.radius_m * earth.radius_m;
    let u_c = 0.3 * (1025.0 * 3990.0) * 1e6 / r2;
    let t_fz = 273.15 - 1.8;
    let dt = earth.orbital_period_s / 48.0;
    let ocean_capacity = EnergyBalanceParams::earth().ocean_heat_capacity_j_m2_k;
    let areas: Vec<f64> = (0..n).map(|i| grid.area_sr(i as u32)).collect();
    let ocean_area: f64 = areas[1..].iter().sum();
    let mass = |i: usize| areas[i] * ocean_capacity / dt;
    let share = |i: usize| areas[i] / ocean_area;
    let mut t = vec![290.0; n];
    let budget = model.substep(0, &mut t, &vec![0.0; n]);
    let expected_c = t_fz + mass(c) * (290.0 - t_fz) / (mass(c) + (1.0 - share(c)) * u_c);
    println!(
        "cell {c}: {:.9} K against {expected_c:.9} K; budget {budget:?}",
        t[c]
    );
    assert!((t[c] - expected_c).abs() <= 1e-9);
    assert!(t[c] < 290.0 - 0.1);
    let mut heat = 0.0;
    for i in 0..n {
        heat += areas[i] * model.balance().heat_capacity_j_m2_k()[i] * (t[i] - 290.0);
        if i == 0 {
            assert!((t[i] - 290.0).abs() <= 1e-9);
        } else if i != c {
            let expected = 290.0 + share(i) * u_c * (expected_c - t_fz) / mass(i);
            assert!(
                (t[i] - expected).abs() <= 1e-9,
                "cell {i}: {} against {expected}",
                t[i]
            );
        }
    }
    // The heat the cell lost is the heat the others gained: none is lost.
    let moved = (1.0 - share(c)) * u_c * (expected_c - t_fz) * dt;
    println!(
        "heat lost by the cell {:e} W; the planet's change {:e} of it",
        moved / dt * r2,
        heat / moved
    );
    assert!(heat.abs() <= 1e-9 * moved);
    let taken = u_c * (expected_c - t_fz) / areas.iter().sum::<f64>();
    assert!((budget.upwelling_w_m2 - taken).abs() <= 1e-9 * taken);
    assert!(budget.storage_w_m2.abs() <= 1e-9 * taken);
}

#[test]
fn without_currents_it_is_the_energy_balance() {
    // With no transport and no upwelling the sea surface is the energy
    // balance of ticket M4-02 solved by another method (BiCGSTAB for the
    // conjugate gradient): Earth's world on 2,000 cells, the same years and
    // the same periodic state within 10⁻⁴ K. Both run the partial years of
    // their frozen seas (tickets M4-32 and M4-33), each with its own frozen
    // sub-step and the answer of the other cells by its own solver.
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let balance = EnergyBalance::new(
        &EnergyBalanceParams::earth(),
        &world.grid,
        heights,
        world.sea_level_m,
        params.orbital_period_s,
        &monthly_zenith_cosine(&params, &world.grid),
    );
    let insolation = monthly_insolation(&params, &world.grid);
    let alone = balance.periodic_state(&insolation);
    let entries: usize = (0..world.grid.len())
        .map(|i| world.grid.neighbors(i as u32).len())
        .sum();
    let model = SeaSurfaceModel::new(
        balance,
        &SeaSurfaceParams::single_layer(),
        &world.grid,
        params.radius_m,
        &vec![0.0; entries],
        no_upwelling(world.grid.len()),
    );
    let coupled = model.periodic_state(&insolation);
    let mut largest: f64 = 0.0;
    for (a, b) in alone.sea_level_k.iter().zip(&coupled.sea_level_k) {
        for (x, y) in a.iter().zip(b) {
            largest = largest.max((x - y).abs());
        }
    }
    println!(
        "{} and {} years, largest difference {largest:e} K",
        alone.years, coupled.years
    );
    assert_eq!(alone.years, coupled.years);
    assert!(largest <= 1e-4);
}

// ---------------------------------------------------------------------------
// The partial years (ticket M4-33).

/// The values of `values` at the frozen seas `frozen`, in their order.
fn gather(frozen: &FrozenSeas, values: &[f64]) -> Vec<f64> {
    frozen.cells().iter().map(|&i| values[i]).collect()
}

/// Earth's sea surface on 2,000 cells (seed 1) with the single layer, which
/// runs the partial years (the mixed layer does not; ticket M4-12): the
/// model with the winds and currents of its energy balance's periodic
/// state, and its insolation.
fn earth_sea_2k() -> (World, SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    earth_sea_2k_with(&SeaSurfaceParams::single_layer())
}

/// [`earth_sea_2k`] with the sea surface's parameters `sea`.
fn earth_sea_2k_with(sea: &SeaSurfaceParams) -> (World, SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let model = sea_model_with(
        &params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        sea,
    );
    let insolation = monthly_insolation(&params, &world.grid);
    (world, model, insolation)
}

/// [`earth_sea_2k_with`] with the deep water at `deep_water_k` (K; ticket
/// M4-44).
fn earth_sea_2k_deep(
    sea: &SeaSurfaceParams,
    deep_water_k: f64,
) -> (World, SeaSurfaceModel, [Vec<f64>; MONTHS]) {
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let model = sea_model_deep(
        &params,
        &world.grid,
        (heights, world.sea_level_m),
        &temperature,
        sea,
        deep_water_k,
    );
    let insolation = monthly_insolation(&params, &world.grid);
    (world, model, insolation)
}

/// What the cells solved by a frozen sub-step hold
/// (`a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step`).
#[derive(Debug, Default)]
struct Solved {
    /// Cells solved.
    cells: usize,
    /// Under full ice (below `T_fz`) at the whole sub-step's end.
    iced: usize,
    /// Open (at least `T_m`) at its end.
    open: usize,
    /// Upwelling with their water above `T_fz` at its end.
    upwelling: usize,
    /// Under the winter inversion (a share below 1) at its start.
    decoupled: usize,
    /// Changing their piece of the enthalpy in it.
    crossed: usize,
    /// Currents between two of them (each direction).
    within: usize,
    /// Currents into them from another cell.
    inflow: usize,
    /// Currents from or into ice among those.
    iced_flow: usize,
    /// Currents into them from another cell under full ice at its end.
    inflow_from_ice: usize,
    /// Other cells under full ice at its end that upwell, whose upwelled
    /// heat the return brings at `θ(T) = T_fz`.
    iced_upwelling_around: usize,
}

/// The frozen sub-step of the cells `mask` from `state` in month `month`,
/// the other cells at `state` and at the whole sub-step's end `whole`,
/// against the whole sub-step: within [`FROZEN_STEP_BOUND_K`] and in the
/// same pieces and states of the water, from the start's pieces, from the
/// exact end and from a guess 3 K low. Returns what the cells solved hold.
fn check_frozen_substep(
    model: &SeaSurfaceModel,
    insolation: &[Vec<f64>; MONTHS],
    month: usize,
    (state, whole): (&[f64], &[f64]),
    mask: &[bool],
) -> Solved {
    let p = *model.balance().params();
    let t_fz = model.params().freezing_temperature_k;
    let n = model.len();
    let frozen = FrozenSeas::new(mask);
    let u = &model.upwelling_coupling[month];
    let count = |f: &dyn Fn(usize) -> bool| frozen.cells().iter().filter(|&&i| f(i)).count();
    let mut solved = Solved {
        cells: frozen.len(),
        iced: count(&|i| whole[i] < t_fz),
        open: count(&|i| whole[i] >= p.melting_temperature_k),
        upwelling: count(&|i| u[i] > 0.0 && whole[i] >= t_fz),
        decoupled: count(&|i| {
            model
                .balance()
                .cell_share(month, i, state[i], insolation[month][i])
                < 1.0
        }),
        crossed: count(&|i| p.ocean_piece(state[i]) != p.ocean_piece(whole[i])),
        iced_upwelling_around: (0..n)
            .filter(|&i| !mask[i] && u[i] > 0.0 && whole[i] < t_fz)
            .count(),
        ..Solved::default()
    };
    for &i in frozen.cells() {
        for k in model.offsets[i] as usize..model.offsets[i + 1] as usize {
            let j = model.neighbors[k] as usize;
            let q = model.advection[k];
            if q == 0.0 {
                continue;
            }
            if mask[j] {
                solved.within += 1;
            } else if q < 0.0 {
                solved.inflow += 1;
                if whole[j] < t_fz {
                    solved.inflow_from_ice += 1;
                }
            }
            if whole[i] < t_fz || whole[j] < t_fz {
                solved.iced_flow += 1;
            }
        }
    }
    println!("{solved:?}");
    let hierarchy = model.balance().frozen_hierarchy(&frozen);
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
        for (l, &v) in values.iter().enumerate() {
            assert_eq!(p.ocean_piece(v), p.ocean_piece(expected[l]), "cell {l}");
            assert_eq!(v < t_fz, expected[l] < t_fz, "cell {l}");
        }
    }
    solved
}

/// The bound of `check_frozen_substep` (K): 3 × 10⁻⁶, the precision of the
/// two solves (each to 10⁻¹⁰ of its right-hand side). 10⁻⁶ K until ticket
/// M4-37, whose `A` and `D` put the first set's frozen sub-step 1.14 × 10⁻⁶ K
/// from the whole sub-step; with both solves to 10⁻¹² the difference is
/// 1.3 × 10⁻⁹ K (a scratch run of the ticket), so the solves' tolerance, not
/// the restriction to the frozen seas' rows, sets it. 2 × 10⁻⁶ K until ticket
/// M4-49, whose `A` and `D` put it at 2.35 × 10⁻⁶ K, and at 2.4 × 10⁻⁸ K with
/// both solves to 10⁻¹² (a scratch run of ticket M4-43's implementation; the
/// bound the owner accepted there).
const FROZEN_STEP_BOUND_K: f64 = 3e-6;

#[test]
fn a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step() {
    // Ticket M4-33: as the energy balance's
    // `a_frozen_sub_step_is_the_whole_sub_step_on_the_frozen_seas`, with the
    // currents, the upwelling and its return: with the other cells at the
    // start and the end that the whole sub-step gives them, the frozen
    // sub-step is the whole sub-step's system restricted to the frozen
    // seas' rows, so its solution is the whole sub-step's there. Earth's
    // sea surface on 2,000 cells, three months from the warm start, then the
    // first sub-step of the next. Two sets of cells solved: every ocean
    // cell below T_m at the start (under the ramp or full ice) and their
    // ocean neighbours, so that water under full ice, in the ramp and open
    // flows between them and from the other cells, some of them upwell and
    // the return of their heat is the rank-one term; and the ocean cells at
    // or above T_fz next to a sea below it, without the ice (review of the
    // ticket), so that water flows in from other cells under full ice, at
    // their water's θ(T) = T_fz, and the return brings the upwelled heat of
    // other cells at their water's temperature. Each within 2 × 10⁻⁶ K
    // (`FROZEN_STEP_BOUND_K`; both solves to 10⁻¹⁰ of their right-hand
    // sides), from the start's pieces,
    // from the exact end and from a guess 3 K low, the same pieces and
    // states of the water settled; the reference is the model's own
    // sub-step.
    let (world, model, insolation) = earth_sea_2k();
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
    let solved = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(solved.iced > 10 && solved.open > 10 && solved.upwelling > 0);
    assert!(solved.decoupled > 10 && solved.crossed > 0);
    assert!(solved.within > 10 && solved.inflow > 0 && solved.iced_flow > 0);
    let iced: Vec<bool> = (0..n).map(|i| ocean[i] && state[i] < t_fz).collect();
    let the_edge: Vec<bool> = (0..n)
        .map(|i| ocean[i] && !iced[i] && next_to(i, &iced))
        .collect();
    let solved = check_frozen_substep(&model, &insolation, month, (&state, &whole), &the_edge);
    assert!(solved.cells > 10 && solved.within > 0 && solved.inflow_from_ice > 0);
    assert!(solved.iced_upwelling_around > 0);
}

#[test]
fn a_frozen_sub_step_with_the_mixing_is_its_whole_sub_step() {
    // Ticket M4-54: as `a_frozen_sub_step_of_the_sea_surface_is_its_whole_
    // sub_step` with the lateral mixing of the mixed layer (the Climate
    // stage's `K_h`, 3,000 m²/s), whose exchange the frozen sub-step takes
    // with the masks of the upwind advection: towards another cell at that
    // cell's end's water temperature `θ(T_j)` on the right-hand side (`T_fz`
    // for a cell under full ice), between two frozen seas in the matrix,
    // from a sea under full ice at `T_fz`. Two sets of seas: every ocean cell
    // below T_m at the start and its ocean neighbours, and the open cells
    // next to a sea under full ice (review of the ticket); each within
    // `FROZEN_STEP_BOUND_K` of the whole sub-step.
    let sea = SeaSurfaceParams {
        lateral_mixing_m2_s: SeaSurfaceParams::LATERAL_MIXING_M2_S,
        ..SeaSurfaceParams::single_layer()
    };
    let (world, model, insolation) = earth_sea_2k_with(&sea);
    assert!(model.exchange.iter().any(|&e| e > 0.0));
    let p = *model.balance().params();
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
    let solved = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(solved.iced > 10 && solved.open > 10 && solved.within > 10);
    let t_fz = model.params().freezing_temperature_k;
    let iced: Vec<bool> = (0..n).map(|i| ocean[i] && state[i] < t_fz).collect();
    let the_edge: Vec<bool> = (0..n)
        .map(|i| {
            ocean[i]
                && !iced[i]
                && world
                    .grid
                    .neighbors(i as u32)
                    .iter()
                    .any(|&j| iced[j as usize])
        })
        .collect();
    let solved = check_frozen_substep(&model, &insolation, month, (&state, &whole), &the_edge);
    assert!(solved.cells > 10, "{}", solved.cells);
}

#[test]
fn a_frozen_sub_step_with_the_overturning_is_its_whole_sub_step() {
    // Ticket M4-36 (review): the frozen sub-step with the Ekman overturning
    // (`sea_surface::overturning`), whose month's transports, `δ T_fz` in
    // the rows and deep constant in the return it takes, is the whole
    // sub-step's system restricted to the solved cells' rows, as
    // `a_frozen_sub_step_of_the_sea_surface_is_its_whole_sub_step` checks it
    // without: Earth's sea surface on 2,000 cells, months 3 and 7 from the
    // warm start, two sets of cells: every ocean cell below T_m and its ocean
    // neighbours, and every ocean cell within 10° of the equator, where the
    // divergence is largest; each within `FROZEN_STEP_BOUND_K`.
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        ..SeaSurfaceParams::single_layer()
    };
    let (world, model, insolation) = earth_sea_2k_with(&sea);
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
            let solved = check_frozen_substep(&model, &insolation, month, (&state, &whole), mask);
            assert!(solved.cells > 10 && solved.inflow > 0);
        }
    }
}

#[test]
fn a_frozen_sub_step_with_a_warm_deep_water_is_its_whole_sub_step() {
    // Ticket M4-44: `a_frozen_sub_step_with_the_overturning_is_its_whole_
    // sub_step` with the deep water at 285 K, above `T_fz`, so that the
    // seas under full ice take the heat `c_i (T_d − T_fz)` of the upwelled
    // water in their rows and the return (`sea_surface`, "The deep water"),
    // and the other cells' upwelled heat comes back at `θ − T_d`: Earth's
    // sea surface on 2,000 cells, the single layer, month 3 from the warm
    // start, every ocean cell below T_m and its ocean neighbours, within
    // `FROZEN_STEP_BOUND_K` of the whole sub-step.
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        ..SeaSurfaceParams::single_layer()
    };
    let (world, model, insolation) = earth_sea_2k_deep(&sea, 285.0);
    assert_eq!(model.deep_water_k().to_bits(), 285.0_f64.to_bits());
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
    let solved = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(solved.iced > 10 && solved.inflow > 0);
}

#[test]
fn a_frozen_sub_step_with_the_stable_column_is_its_whole_sub_step() {
    // Ticket M4-58: `a_frozen_sub_step_with_a_warm_deep_water_is_its_whole_
    // sub_step` with the stable column, the single layer: the seas under
    // full ice and the open seas colder than the deep water at 285 K take
    // their water at their own temperature in the frozen sub-step's Newton
    // iteration as in the whole sub-step's; month 3 from the warm start,
    // every ocean cell below T_m and its ocean neighbours, within
    // `FROZEN_STEP_BOUND_K` of the whole sub-step.
    let sea = SeaSurfaceParams {
        ekman_overturning: true,
        stable_column: true,
        ..SeaSurfaceParams::single_layer()
    };
    let t_d = 285.0;
    let (world, model, insolation) = earth_sea_2k_deep(&sea, t_d);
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
    let solved = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    println!("{capped_open} open upwelling seas colder than the deep water");
    assert!(solved.iced > 10 && solved.inflow > 0 && capped_open > 0);
}

#[test]
fn a_frozen_sub_step_with_capped_thermocline_water_is_its_whole_sub_step() {
    // Ticket M4-58 (review): the two layers' `a_frozen_sub_step_of_two_
    // layers_with_capped_thermocline_water_is_its_whole_sub_step` on the
    // single layer (the stage's sea surface with γ = ∞, the thermocline and
    // the stable column, the thermocline's water at 330 K): the equatorial
    // cells' reference heat leaves their rows and the deep ocean's constant
    // in the frozen sub-step as in the whole sub-step, with the capped cells
    // among the other cells and then among the frozen seas, within
    // `FROZEN_STEP_BOUND_K` (measured 3.7 × 10⁻⁷ K, 28 capped cells outside
    // the frozen seas; the mutants of the two layers' test 0.15 and 1.65 K
    // off).
    let params = PlanetParams::earth();
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let world = crate::generate_through_crust(&params, &settings, 1).expect("a partial world");
    let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
    let temperature = monthly_temperature(&params, &world.grid, heights, world.sea_level_m);
    let sea = SeaSurfaceParams {
        air_sea_coupling_w_m2_k: f64::INFINITY,
        ..SeaSurfaceParams::earth()
    };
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
    let solved = check_frozen_substep(
        &model,
        &insolation,
        month,
        (&state, &whole),
        &around_the_cold,
    );
    assert!(solved.iced > 10 && outside > 10);
    let with_capped: Vec<bool> = (0..n).map(|i| around_the_cold[i] || capped[i]).collect();
    let more = check_frozen_substep(&model, &insolation, month, (&state, &whole), &with_capped);
    assert_eq!(more.cells, solved.cells + outside);
    // Review round 2 of the ticket: the masks of the upwelled water in the
    // frozen sub-step's Newton iteration. A guess that lifts the capped
    // frozen seas 1 K above `T_ref,i`, whose first iteration takes their
    // water from `T_ref,i` and leaves them below it; and a start at which
    // the capped other cells away from the frozen seas lie 1 K above
    // `T_ref,i`, which the frozen sub-step reads only through their masks,
    // taken at their ends: each within `FROZEN_STEP_BOUND_K` of the whole
    // sub-step, the first in at least two iterations.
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
        let frozen = FrozenSeas::new(mask);
        let hierarchy = model.balance().frozen_hierarchy(&frozen);
        let expected = gather(&frozen, &whole);
        let guess: Vec<f64> = frozen
            .cells()
            .iter()
            .map(|&i| if capped[i] { lifted(i) } else { whole[i] })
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
fn the_other_cells_answer_the_sea_surface_s_frozen_seas() {
    // Ticket M4-33 (review), as the energy balance's
    // `the_other_cells_answer_the_frozen_seas`: after the frozen seas'
    // annual means change by Δh (1 K at the seas under full ice in a year
    // from the warm start of Earth's sea surface on 2,000 cells, 0
    // elsewhere), the other cells' shift δ' closes their annual balance
    // against them through the sea surface's annual operator, K_oo δ' +
    // K_oh Δh = 0 with K = B a + D L + q + ū (not symmetric: the upwind
    // advection), solved by BiCGSTAB: the residual of the other cells' rows
    // within 10⁻⁵ of ‖K_oh Δh‖ (the solve to 10⁻⁶), δ' = 0 at the frozen
    // seas; and δ' ≥ 0, positive at every neighbour of a frozen sea, as K is
    // a Z-matrix (checked: its entries off the diagonal are not positive)
    // whose rows have positive sums (checked), so that K_oo⁻¹ has no
    // negative entry.
    let (world, model, insolation) = earth_sea_2k();
    let n = model.len();
    let mut t = model.warm_start(&insolation);
    let mut substeps = energy_balance::year_substeps(true);
    for (k, q) in insolation.iter().enumerate() {
        model.month_recording(
            k,
            &mut t,
            q,
            energy_balance::month_substeps(&mut substeps, k),
        );
    }
    let mask = model.balance().frozen_seas(&t, &substeps);
    let count = mask.iter().filter(|&&f| f).count();
    assert!(count > 20 && count < n / 4, "{count} frozen seas");
    let change: Vec<f64> = mask.iter().map(|&f| if f { 1.0 } else { 0.0 }).collect();
    let annual = model.annual_multigrid();
    let others = energy_balance::without_held(annual.matrix(), &mask);
    let answer = energy_balance::frozen_answer(&model, (&others, &annual), &mask, &change);
    let matrix = annual.matrix();
    assert!(!crate::multigrid::is_symmetric(matrix), "the advection");
    for i in 0..n {
        let (_, values) = matrix.row(i);
        assert!(values.iter().all(|&v| v <= 0.0), "row {i}");
        let sum: f64 = matrix.diagonal()[i] + values.iter().sum::<f64>();
        assert!(sum > 0.0, "row {i}: {sum:e}");
    }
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
    let smallest = (0..n)
        .filter(|&i| {
            !mask[i]
                && world
                    .grid
                    .neighbors(i as u32)
                    .iter()
                    .any(|&j| mask[j as usize])
        })
        .map(|i| answer[i])
        .fold(f64::INFINITY, f64::min);
    println!(
        "{count} frozen seas; relative residual {relative:.2e}; the answer next to them at least \
         {smallest:.3} K"
    );
    assert!(relative <= 1e-5, "{relative:e}");
    for i in 0..n {
        if mask[i] {
            assert_same(answer[i], 0.0);
        } else {
            assert!(answer[i] >= -1e-9, "cell {i}: {}", answer[i]);
        }
    }
    assert!(smallest > 0.0);
}

#[test]
fn partial_years_keep_the_sea_surface_s_periodic_state() {
    // Ticket M4-33 (review), as the energy balance's
    // `partial_years_keep_a_periodic_state`: at a periodic state the frozen
    // seas' partial year is their year and the other cells' answer 0, so the
    // partial years stop after one and leave the next start where the year
    // ends. Earth's sea surface on 2,000 cells run to 10⁻⁶ K, its last year
    // again from its start, its balance step, then the partial years: one,
    // every cell within 10⁻⁵ K of the year's end.
    let (_, model, insolation) = earth_sea_2k();
    let (state, start) = energy_balance::periodic_run(&model, &insolation, None, true, 1e-6, 1_000);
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
    model.balance_step(&annual, &start, &mut t, &substeps, &insolation);
    let frozen = model
        .balance()
        .frozen_seas(&end, &substeps)
        .iter()
        .filter(|&&f| f)
        .count();
    let years = energy_balance::run_partial_years(
        &model,
        &annual,
        (&substeps, &end),
        &mut t,
        &insolation,
        &mut energy_balance::PartialYearsHistory::new(),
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
}

// ---------------------------------------------------------------------------
// Earth.

/// The area-weighted annual mean of `values` over the ocean cells of the
/// latitudes `[lo, hi)`: of the eastern-boundary cells (land within 60° of
/// due east, none within 60° of due west: the west coasts of continents)
/// and of the western-boundary cells (the reverse).
fn coast_means(grid: &SphereGrid, ocean: &[bool], values: &[f64], lo: f64, hi: f64) -> (f64, f64) {
    let mut sums = [[0.0; 2]; 2];
    for i in 0..grid.len() {
        let lat = lat_lon_deg(grid, i).0;
        if !ocean[i] || lat < lo || lat >= hi {
            continue;
        }
        let (west, east) = coast_sides(grid, ocean, i);
        let kind = if east && !west {
            0
        } else if west && !east {
            1
        } else {
            continue;
        };
        let a = grid.area_sr(i as u32);
        sums[kind][0] += a;
        sums[kind][1] += a * values[i];
    }
    (sums[0][1] / sums[0][0], sums[1][1] / sums[1][0])
}

#[test]
fn earth_west_coasts_are_colder_and_eastern_high_latitudes_warmer() {
    // Criterion 1 on the Earth-parameter world of seed 1: the annual-mean
    // sea-surface temperature of the eastern-boundary cells (the west
    // coasts of continents) against the western-boundary cells (the east
    // coasts). In 15–30° N and 15–30° S the west coasts are colder, by at
    // least 0.5 K on 40,000 cells and 0.2 K on 10,000 (prototype: 0.80 and
    // 1.33 K; 0.44 and 1.85 K); in 45–65° N and 45–65° S the eastern sides
    // of the oceans are warmer by at least 1 K (2.02 and 3.64 K; 3.92 and
    // 5.78 K). The energy balance alone, printed for comparison, has no
    // such contrast (prototype, 40,000 cells: +0.07, +0.17, −0.46, −0.37 K).
    // Since the sea ice of ticket M4-11 the sea-surface temperature is that
    // of the water, `max(T, T_fz)`: under ice the sea surface lies at its
    // freezing point, while the cell's temperature is that of the ice and
    // the air above it. In 45–65° N on 40,000 cells the eastern sides of
    // the oceans are then warmer by at least 0.5 K, a limit accepted with
    // the owner (measured +0.53 K, +0.78 K on the cell's temperature, +1.83 K
    // before the sea ice; on 10,000 cells +1.95 K): before it the water of
    // the western sides cooled below its freezing point (an annual mean of
    // 272.35 K), which the water no longer does, and the summers of the
    // frozen seas are warmer, so the western sides warmed by 3.6 K
    // (follow-up M4-12). Measured with the other bounds: 15–30° N −0.89 K,
    // 15–30° S −1.48 K, 45–65° S +2.47 K (40,000 cells); −0.75, −2.03 and
    // +3.83 K (10,000 cells).
    // Since ticket M4-37 the sea surface has the mixed layer of ticket M4-12
    // (`SeaSurfaceParams::earth`), whose criterion 1 the test takes, merged
    // with its `earth_fronts_with_a_mixed_layer`: the west coasts colder by
    // at least 1.5 K in 15–30° N and 2.5 K in 15–30° S and the eastern sides
    // warmer by at least 1 K in 45–65° N and in 45–65° S, on 40,000 and on
    // 10,000 cells, every contrast stronger than the single layer's
    // (ticket M4-12: −2.20, −3.36, +2.50 and +5.10 K on 40,000 cells,
    // −2.08, −3.47, +2.97 and +6.97 K on 10,000; measured since the
    // winter inversion on land only and `A` and `D` of ticket M4-37: −2.20,
    // −3.34, +2.40 and +4.88 K on 40,000 cells, the single layer −0.74,
    // −1.29, +0.66 and +2.51 K; −2.04, −3.44, +2.86 and +6.70 K on 10,000,
    // the single layer −0.53, −1.75, +2.33 and +4.04 K). Since the Ekman
    // overturning of ticket M4-49, with `A` and `D` fitted again: −2.65,
    // −3.73, +2.02 and +4.72 K on 40,000 cells, the single layer (the coastal
    // upwelling) −1.17, −2.01, +0.47 and +2.11 K; −2.42, −3.50, +2.76 and
    // +7.01 K on 10,000, the single layer −1.09, −2.67, +1.78 and +3.49 K.
    // Since the equatorial easterly and the thermocline of ticket M4-52, with
    // `A` and `D` fitted again: −2.53, −4.07, +2.20 and +4.84 K on 40,000
    // cells, the single layer −1.06, −2.08, +0.58 and +2.46 K; −2.38, −3.63, +2.88 and +7.20 K, the single layer
    // −0.85, −2.58, +2.09 and +3.91 K
    // on 10,000. Since the lateral mixing of the mixed layer of ticket M4-54,
    // which widens and warms the one-cell cold bands of coastal upwelling
    // (the single layer has none): −2.02, −3.74, +2.09 and +4.70 K on 40,000
    // cells; −2.09, −3.42, +2.95 and +6.95 K on 10,000.
    let run = earth_reference();
    let sea = earth_sea_reference();
    let single = earth_single_sea_reference();
    let grid = &run.world.grid;
    let ocean = sea.model.balance().ocean();
    let t_fz = sea.model.params().freezing_temperature_k;
    let two = water(&sea.temperature.sea_level_k, t_fz);
    let one = water(&single.temperature.sea_level_k, t_fz);
    let alone = water(&run.temperature.sea_level_k, t_fz);
    for (lo, hi, sign, least) in [
        (15.0, 30.0, -1.0, 1.5),
        (-30.0, -15.0, -1.0, 2.5),
        (45.0, 65.0, 1.0, 1.0),
        (-65.0, -45.0, 1.0, 1.0),
    ] {
        let (west_coasts, east_coasts) = coast_means(grid, ocean, &two, lo, hi);
        let (w1, e1) = coast_means(grid, ocean, &one, lo, hi);
        let (w0, e0) = coast_means(grid, ocean, &alone, lo, hi);
        println!(
            "{lo}..{hi}: west coasts {west_coasts:.2} K, east coasts {east_coasts:.2} K \
             (difference {:+.2} K; the single layer {:+.2} K, the energy balance alone \
             {:+.2} K)",
            west_coasts - east_coasts,
            w1 - e1,
            w0 - e0
        );
        assert!(sign * (west_coasts - east_coasts) >= least);
        assert!(sign * (west_coasts - east_coasts) > sign * (w1 - e1));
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
        let b = (((lat_lon_deg(grid, i).0 + 90.0) / 10.0) as usize).min(17);
        bands[b][0] += a;
        bands[b][1] += a * sea_level[i];
        bands[b][2] += a * (ZERO_CELSIUS_K + 14.9 - 28.0 * p2(z));
    }
    let worst = bands
        .iter()
        .fold(0.0_f64, |w, b| w.max(((b[1] - b[2]) / b[0]).abs()));
    (mean / area, 5.0 * coefficient / area, worst)
}

#[test]
fn earth_stays_calibrated() {
    // Criterion 3 with the refitted A and D. Since ticket M4-17 the targets
    // (on the 40,000-cell world of the calibration, release: the P₂
    // coefficient −28.0 ± 0.5 K, the mean surface temperature
    // 288.0 ± 0.3 K and every 10° band within 5 K of North & Coakley's fit)
    // are those of the coupled state of the sea surface, winds and
    // currents (`coupling::tests::earth_is_calibrated_with_its_coupled_climate`);
    // here, with the winds and currents of the energy balance alone (now
    // with its thermal anomaly smoothed), the sea surface stays within 1 K
    // of the two targets and every band within 5 K (ticket M4-10, with the
    // zenith angle law and the A and D fitted again: 287.72 K, −28.75 K,
    // 3.45 K; ticket M4-17: 287.72 K, −28.74 K, 3.51 K; 287.99 K and
    // −27.97 K before the smoothing; ticket M4-11, with the sea ice and
    // A and D fitted again: 287.91 K, −28.33 K, 3.29 K). On
    // the 10,000-cell world of debug builds (another world) within 2 K and
    // 0.5 K of the energy balance alone on the same world (prototype of
    // ticket M4-05: 1.3 K and 0.25 K). Since ticket M4-37 on the mixed
    // layer, with its A and D (merged with ticket M4-12's
    // `earth_with_a_mixed_layer_stays_calibrated`, the same bounds; the single
    // layer with the same A and D printed): 287.959 K, −28.214 K, 4.02 K on
    // 40,000 cells (the single layer 287.706 K, −28.033 K, 3.92 K); on
    // 10,000 cells 288.146 K and −25.897 K against the energy balance
    // alone's 288.332 K and −26.182 K.
    // Since ticket M4-49 with the Ekman overturning of the Climate stage and
    // the `A` and `D` fitted on its coupled state: with the winds of the
    // energy balance alone, which have no equatorial divergence, the
    // overturning sinks water along the equator and rises at 5–10° (ticket
    // M4-36), so the sea surface alone is off the calibration of the coupled
    // state, and the bounds are those the owner decided (ticket M4-43): the
    // mean within 1 K, `P₂` within 4 K and every band within 8 K on 40,000
    // cells (the prototype of ticket M4-43: 287.499 K, −31.512 K, 7.26 K),
    // within 3 K and 1 K of the energy balance alone on 10,000 (287.717 K
    // and −28.627 K against 288.332 K and −26.182 K). Without the
    // overturning (printed) it is further off with these `A` and `D`
    // (286.564 K, −36.042 K, 11.44 K on 40,000 cells). Since the equatorial
    // easterly and the thermocline of ticket M4-52 (the energy balance's
    // winds have the easterly too, and the sea surface alone takes the
    // thermocline's water of their state; `standalone_waters_k`), with `A`
    // and `D` fitted again on the coupled state: 287.741 K, −29.735 K,
    // 4.68 K on 40,000 cells (without the overturning 287.156 K, −32.631 K,
    // 7.52 K; the single layer 286.854 K, −32.958 K, 10.54 K), 288.025 K and −26.646 K against
    // the energy balance alone's 288.332 K and −26.182 K on
    // 10,000. Since the lateral mixing of the mixed layer of ticket M4-54
    // (the runs with the overturning; `A` and `D` unchanged): 287.868 K,
    // −29.229 K, 4.25 K on 40,000 cells, 288.196 K and −26.003 K against
    // 288.332 K and −26.182 K on 10,000. Since ticket M4-61, with the
    // coupled state's energy balance and `γ` tuned on Earth's relief
    // (ticket M4-60; `SeaSurfaceParams::energy_balance`), no longer fitted
    // on this world to North & Coakley's fit, which the energy balance alone
    // keeps: 286.662 K, −28.899 K, 3.06 K on 40,000 cells, 287.268 K and
    // −27.178 K against the energy balance alone's 288.332 K and −26.182 K
    // on 10,000; the bounds of the mean are what this world measures with
    // the margins of before (the owner's decision in ticket M4-61: 286.7 ±
    // 1 K on 40,000 cells, 287.3 ± 1 K on 10,000, whose energy balance
    // alone is 1.06 K warmer), the others unchanged.
    let run = earth_reference();
    let sea = earth_sea_reference();
    let grid = &run.world.grid;
    let (mean, p2, worst) = climate_summary(grid, &sea.temperature);
    let (mean0, p20, worst0) = climate_summary(grid, &run.temperature);
    let (mean1, p21, worst1) = climate_summary(grid, &earth_single_sea_reference().temperature);
    let (mean2, p22, worst2) = climate_summary(grid, &earth_coastal_sea_reference().temperature);
    println!(
        "with currents: mean surface {mean:.3} K, P₂ {p2:.3} K, worst band {worst:.2} K; \
         without the overturning {mean2:.3} K, {p22:.3} K, {worst2:.2} K; the single layer \
         {mean1:.3} K, {p21:.3} K, {worst1:.2} K; alone: {mean0:.3} K, {p20:.3} K, {worst0:.2} K"
    );
    if cfg!(debug_assertions) {
        assert!((p2 - p20).abs() <= 3.0);
        assert!((mean - 287.3).abs() <= 1.0, "{mean}");
    } else {
        assert!((p2 + 28.0).abs() <= 4.0);
        assert!((mean - 286.7).abs() <= 1.0, "{mean}");
        assert!(worst <= 8.0);
    }
}

/// The area-weighted seasonal range (K, warmest less coldest monthly-mean
/// surface temperature), coldest and warmest monthly mean (K) of the ocean
/// cells poleward of 70° N fully under ice in their coldest month (at most
/// 263.15 K, the cells of ticket M4-11), of the land poleward of 70° N, and
/// of the ocean cells poleward of 70° S under ice likewise, with their
/// numbers of cells.
fn polar_ranges(grid: &SphereGrid, ocean: &[bool], t: &Temperature) -> [([f64; 3], usize); 3] {
    let mut sums = [[0.0; 4]; 3];
    let mut counts = [0; 3];
    for i in 0..grid.len() {
        let lat = lat_lon_deg(grid, i).0;
        let (lo, hi) = t
            .surface_k
            .iter()
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), m| {
                (lo.min(m[i]), hi.max(m[i]))
            });
        let kind = if lat >= 70.0 && ocean[i] && lo <= 263.15 {
            0
        } else if lat >= 70.0 && !ocean[i] {
            1
        } else if lat <= -70.0 && ocean[i] && lo <= 263.15 {
            2
        } else {
            continue;
        };
        let a = grid.area_sr(i as u32);
        sums[kind][0] += a;
        sums[kind][1] += a * (hi - lo);
        sums[kind][2] += a * lo;
        sums[kind][3] += a * hi;
        counts[kind] += 1;
    }
    core::array::from_fn(|k| {
        let s = sums[k];
        ([s[1] / s[0], s[2] / s[0], s[3] / s[0]], counts[k])
    })
}

#[test]
fn the_frozen_polar_ocean_swings_as_observed() {
    // Ticket M4-28, criterion 1: the coupled state of the sea surface,
    // winds and currents (the Climate stage's temperatures) on the
    // Earth-parameter world of seed 1. On the 40,000 cells of the
    // calibration (release) the ocean poleward of 70° N fully under ice in
    // its coldest month swings by 30 to 36 K a year, its warmest month at
    // most +0.5 °C (273.65 K) and its coldest at most −28 °C (245.15 K),
    // area-weighted. Observed at the Soviet drifting stations NP-7 and NP-8
    // in the central Arctic Ocean (United States CIA 1978, Polar Regions
    // Atlas, p. 8; the panel's bars read to about ±1 °C): about −32 to
    // −34 °C from December to March, about 0 °C in July, a range of about
    // 33–34 K, the annual mean −18.2 °C; "around −30 to −35 °C" in winter
    // and "within a degree of freezing" in summer over the Arctic Basin
    // (ticket M4-28, "Observations"). Measured 33.01 K, −32.91 °C and
    // +0.11 °C (prototype of ticket M4-28; 28.35 K, −27.28 °C and +1.07 °C
    // with the sea ice of ticket M4-11 alone, 4.50 K before it). As in
    // ticket M4-11 the frozen ocean swings at least 80 % as much as the
    // land poleward of 70° N (34.85 K) and the frozen ocean poleward of
    // 70° S by at least 14 K (25.59 K). On the 10,000 cells of debug builds
    // (another world, 160 frozen cells poleward of 70° N) at least 26 K, at
    // most +1 °C and at most −26 °C (measured 28.89 K, +0.46 °C and
    // −28.43 °C; land 31.07 K, the south 21.19 K). Since the mixed layer of
    // ticket M4-37 (the winter inversion on land only, `A` and `D` fitted
    // again) the warmest month is at most +1.5 °C (274.65 K), a limit
    // accepted with the owner: open water at the margin of the summer ice,
    // about 1 K warmer than with one layer, whose summer surface took its
    // air's temperature. Measured 32.62 K, −31.65 °C and +0.97 °C (land
    // 33.96 K, the south 25.28 K); on 10,000 cells 29.36 K, +0.85 °C and
    // −28.51 °C (land 32.30 K, the south 22.10 K). Since the Ekman
    // overturning of ticket M4-49, with `A` and `D` fitted again: 35.47 K,
    // −34.93 °C and +0.53 °C (land 38.73 K, the south 24.82 K); on 10,000
    // cells 33.29 K, +0.24 °C and −33.05 °C (land 38.10 K, the south
    // 22.83 K). Since the equatorial easterly and the thermocline of ticket
    // M4-52, with `A` and `D` fitted again: 34.54 K, −33.74 °C and +0.80 °C
    // (land 36.96 K, the south 24.85 K); on 10,000 cells 31.27 K, +0.60 °C
    // and −30.66 °C (land 35.68 K, the south 21.83 K). Since the lateral
    // mixing of the mixed layer of ticket M4-54: 34.00 K, −33.11 °C and
    // +0.89 °C (land 36.46 K, the south 24.21 K); on 10,000 cells 30.43 K, +0.76 °C and
    // −29.68 °C (land 35.19 K, the south 20.87 K). Since the Earth-tuned
    // parameters of ticket M4-61 (the coupled state's `g` 0.7 and its ice's
    // albedo 0.55 among them): 35.46 K, −34.35 °C and +1.11 °C (land
    // 38.15 K, the south 30.01 K); on 10,000 cells 32.02 K, +1.04 °C and
    // −30.98 °C (land 36.27 K, the south 26.56 K), so that the warmest month
    // there is at most +1.5 °C, the bound of 40,000 cells since ticket M4-37
    // (the owner's decision in ticket M4-61).
    let run = earth_reference();
    let coupled = earth_coupled_reference();
    let grid = &run.world.grid;
    let [(north, n_north), (land, n_land), (south, n_south)] = polar_ranges(
        grid,
        &coupled.sea_surface.ocean,
        &coupled.sea_surface.temperature,
    );
    let [range, coldest, warmest] = north;
    println!(
        "frozen ocean north of 70° N {range:.2} K ({n_north} cells), coldest month {:.2} °C, \
         warmest {:.2} °C; land {:.2} K ({n_land}); frozen ocean south of 70° S {:.2} K \
         ({n_south})",
        coldest - 273.15,
        warmest - 273.15,
        land[0],
        south[0]
    );
    if cfg!(debug_assertions) {
        assert!(range >= 26.0, "{range}");
        assert!(warmest <= 274.65, "{warmest}");
        assert!(coldest <= 247.15, "{coldest}");
    } else {
        assert!((30.0..=36.0).contains(&range), "{range}");
        assert!(warmest <= 274.65, "{warmest}");
        assert!(coldest <= 245.15, "{coldest}");
    }
    assert!(range >= 0.8 * land[0], "{range} against {}", land[0]);
    assert!(south[0] >= 14.0, "{}", south[0]);
}

#[test]
fn earth_converges_to_a_periodic_state() {
    // Criterion 3: periodic within 40 years (prototype: 12 years on 40,000
    // cells, 9 on 10,000), every temperature finite and positive. Since
    // ticket M4-37 on the mixed layer, which ran no partial years (merged
    // with ticket M4-12's `earth_with_a_mixed_layer_converges`: 18 years on
    // 40,000 and on 10,000 cells there; since the winter inversion on land
    // only and the `A` and `D` of ticket M4-37 21 and 18, the single layer
    // 15 and 14, printed); with the partial years of the two layers (ticket
    // M4-38) 16 and 16; with the Ekman overturning of ticket M4-49 17 and 18
    // (the single layer, with the coastal upwelling, 15 and 14); with the
    // equatorial easterly and the thermocline of ticket M4-52 18 and
    // 16 (the single layer 14 and 14).
    let t = &earth_sea_reference().temperature;
    let single = &earth_single_sea_reference().temperature;
    println!(
        "{} years, last change {:e} K; the single layer {} years",
        t.years, t.change_k, single.years
    );
    assert!(t.converged);
    assert!(t.years <= 40);
    for month in t.sea_level_k.iter().chain(&t.surface_k) {
        assert!(month.iter().all(|v| v.is_finite() && *v > 0.0));
    }
}

#[test]
fn the_months_record_the_starts_of_their_sub_steps() {
    // Ticket M4-24 (review): on Earth's sea surface of 10,000 cells, from
    // its warm start, each month run by hand sub-step by sub-step (the
    // starts copied before each sub-step, the mean summed as `month` sums
    // it; since ticket M4-11 each sub-step but a month's first from the
    // pieces its predecessor predicts, with the month's hierarchy under ice
    // or the winter inversion, ticket M4-30) and again with `month_recording` and `month`: the same starts,
    // means and ends, bit for bit. Then two years of the driver against
    // the same two years by hand, the first followed by the balance step on
    // the hand's starts, its damping and (since ticket M4-33) the partial
    // years of its frozen seas: the second year's months bit for bit (since
    // ticket M4-30 its sub-steps from the first year's prediction). Each
    // sub-step by hand settles and its budget closes within 10⁻⁵ W/m²
    // (review of ticket M4-11).
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let steps = energy_balance::SUBSTEPS_PER_MONTH;
    // One year by hand after the year whose sub-steps started at `before`
    // (empty vectors for none): its sub-steps' starts and its monthly
    // means, each sub-step from the year before's prediction where it has
    // one (ticket M4-30).
    let by_hand =
        |start: &[f64], before: &[Vec<f64>]| -> (Vec<Vec<f64>>, Vec<Vec<f64>>, Vec<f64>) {
            let mut t = start.to_vec();
            let (mut starts, mut means) = (Vec::new(), Vec::new());
            let mut record = before.to_vec();
            for (k, q) in insolation.iter().enumerate() {
                let mut sum: Vec<f64> = t.iter().map(|x| 0.5 * x).collect();
                let matrix = model.matrix(&model.step_mass, &model.upwelling_coupling[k]);
                let (mut system, mut previous): (_, Option<Vec<f64>>) = (None, None);
                for step in 0..steps {
                    starts.push(t.clone());
                    let guess = energy_balance::year_before(&record[k * steps..], step, &t)
                        .or_else(|| {
                            previous
                                .as_ref()
                                .map(|p| energy_balance::extrapolate(p, &t))
                        });
                    record[k * steps + step] = t.clone();
                    previous = Some(t.clone());
                    let b = model.step(
                        (&model.operator, &matrix),
                        k,
                        &mut t,
                        q,
                        (&mut system, guess.as_deref()),
                    );
                    // The budget of the path the months take, with the
                    // predicted pieces and the kept system (review of ticket
                    // M4-11): as `the_budget_closes_in_every_substep`'s.
                    let imbalance = b.storage_w_m2 - (b.absorbed_w_m2 - b.emitted_w_m2);
                    assert!(b.solve.converged() && b.settled, "{b:?}");
                    assert!(imbalance.abs() <= 1e-5, "{imbalance:e}");
                    let weight = if step + 1 == steps { 0.5 } else { 1.0 };
                    for (s, &x) in sum.iter_mut().zip(t.iter()) {
                        *s += weight * x;
                    }
                }
                means.push(sum.iter().map(|s| s / steps as f64).collect());
            }
            (starts, means, t)
        };
    let warm = model.warm_start(&insolation);
    let (starts, means, end) = by_hand(&warm, &vec![Vec::new(); MONTHS * steps]);
    let mut recorded = vec![Vec::new(); MONTHS * steps];
    let (mut u, mut plain) = (warm.clone(), warm.clone());
    for (k, q) in insolation.iter().enumerate() {
        let mean = model.month_recording(k, &mut u, q, &mut recorded[k * steps..]);
        let expected = model.month(k, &mut plain, q);
        for ((a, b), c) in mean.iter().zip(&expected).zip(&means[k]) {
            assert_same(*a, *b);
            assert_same(*a, *c);
        }
    }
    for (a, b) in recorded.iter().flatten().zip(starts.iter().flatten()) {
        assert_same(*a, *b);
    }
    for ((a, b), c) in u.iter().zip(&plain).zip(&end) {
        assert_same(*a, *b);
        assert_same(*a, *c);
    }
    // The driver's second year against the hand's.
    let annual = model.annual_multigrid();
    let mut stepped = end.clone();
    model.balance_step(&annual, &warm, &mut stepped, &starts, &insolation);
    let mut damping = energy_balance::StepDamping::new(model.len());
    damping.apply(&warm, &end, &mut stepped);
    let partial = energy_balance::run_partial_years(
        model,
        &annual,
        (&starts, &end),
        &mut stepped,
        &insolation,
        &mut energy_balance::PartialYearsHistory::new(),
    );
    assert!(
        partial > 0,
        "the warm start's frozen seas run partial years"
    );
    let (_, second, _) = by_hand(&stepped, &starts);
    let driver = model.periodic_state_with(&insolation, 0.0, 2);
    assert_eq!(driver.years, 2);
    for (a, b) in driver
        .sea_level_k
        .iter()
        .flatten()
        .zip(second.iter().flatten())
    {
        assert_same(*a, *b);
    }
}

#[test]
fn earth_stays_within_the_tolerance_of_its_periodic_state() {
    // Ticket M4-15, criterion 3 (as reworded with the owner): Earth's sea
    // surface (the shared run: 40,000 cells in release builds, 10,000 in
    // debug builds) within 3 × 10⁻⁴ K of the same model run to 10⁻⁷ K
    // (measured 2.11 × 10⁻⁴ and 9.97 × 10⁻⁵ K; the annual correction of
    // ticket M4-02 landed 8.9 × 10⁻⁴ and 3.0 × 10⁻⁴ K away). Since the
    // sea ice of ticket M4-11, whose ocean cells that freeze over the
    // balance step holds, within 10⁻³ K (accepted with the owner; measured
    // 6.80 × 10⁻⁴ K on 40,000 cells, 7.23 × 10⁻⁴ K on 10,000; follow-up
    // M4-29). Since the sea's ramp from its freezing point and the winter
    // inversion of ticket M4-28 within 2 × 10⁻³ K (measured 1.09 × 10⁻³ K
    // on 40,000 cells, 21 years, and 1.50 × 10⁻³ K on 10,000; accepted with
    // the owner, follow-up M4-29). Since the extrapolation of the year's
    // change and the final extrapolation of ticket M4-29 within 3 × 10⁻⁴ K
    // again (measured 1.06 × 10⁻⁴ K on 40,000 cells, 16 years, and
    // 2.92 × 10⁻⁴ K on 10,000, 15 years, where the last two changes are not
    // parallel enough for the final extrapolation). Since the year before's
    // prediction of the sub-steps of ticket M4-30 the reference runs to
    // 10⁻⁶ K: the years' changes stay at a floor of a few 10⁻⁷ K, the
    // solves' tolerance (the owner's decision; to 10⁻⁷ K the prototype took
    // 158 years on 40,000 cells and did not settle within 400 on 10,000).
    // With the partial years of its frozen seas (ticket M4-33) 15 years and
    // 3.39 × 10⁻⁵ K on 40,000 cells (16 and 1.05 × 10⁻⁴ K before), 14 years
    // and 3.62 × 10⁻⁵ K on 10,000. Since ticket M4-37 the test runs the
    // single layer, the machinery whose tolerance it measures: the mixed
    // layer's years stop falling at about 10⁻⁶ K (ticket M4-12) and did not
    // reach it in 400 years; with the `A` and `D` of ticket M4-37 13 years
    // and 5.17 × 10⁻⁵ K on 40,000 cells, 14 years and 1.49 × 10⁻⁵ K on
    // 10,000.
    let sea = earth_single_sea_reference();
    let grid = &earth_reference().world.grid;
    let insolation = monthly_insolation(&PlanetParams::earth(), grid);
    let converged = sea.model.periodic_state_with(&insolation, 1e-6, 400);
    let mut difference = 0.0_f64;
    for (a, b) in sea
        .temperature
        .sea_level_k
        .iter()
        .zip(&converged.sea_level_k)
    {
        for (x, y) in a.iter().zip(b) {
            difference = difference.max((x - y).abs());
        }
    }
    println!(
        "{} cells: {} years; to 10⁻⁶ K in {} years, {difference:.2e} K away",
        grid.len(),
        sea.temperature.years,
        converged.years
    );
    assert!(converged.converged);
    assert!(difference <= 3e-4, "{difference:e}");
}

#[test]
fn slow_sea_surfaces_reach_a_stable_periodic_state() {
    // Ticket M4-15, criterion 1: the sea surface of Earth at 1,282 W/m²
    // (seed 1; 75 years with the annual correction of ticket M4-02) and of
    // 8 h at 0.1 bar with obliquity 60° (seed 1; 18 years), with the winds
    // and currents of their energy balances, on 10,000 cells in release
    // builds and 2,000 in debug builds; and in both builds the latter on
    // 2,000 cells, whose sea surface the balance step without its damping
    // swung between two years by 1.04 K at an upwelling coast in the ramp
    // of the albedo (the years without the step: periodic in 56 years).
    // Each periodic within 40 years, and 30 more years without the step
    // from the start of the last year move no monthly mean by more than
    // 10⁻² K and end with a change of at most the periodic tolerance.
    // Since the sea ice of ticket M4-11 (the balance step holding the ocean
    // cells that freeze over; accepted with the owner, follow-up M4-29) the
    // energy balance of 8 h at 0.1 bar with obliquity 60° does not settle
    // on 10,000 cells (`energy_balance` tests,
    // `slow_planets_reach_a_stable_periodic_state_with_little_heat_transport`),
    // and that planet is left out there; the others still settle within
    // the 40 years (measured: Earth at 1,282 W/m² 4 years on 10,000 cells
    // and on 2,000, 8 h at 60° on 2,000 cells 12). Since the step adds no
    // sea ice by its shift (ticket M4-31) that energy balance settles (51
    // years), but the sea surface's own run from its own warm start takes
    // 93 years on 10,000 cells (its held seas falling from 4,709 to 2,249
    // over about 85: the retreat of the ice edge, follow-up M4-32), so near
    // MAX_YEARS that it stays out (the owner's decision); the coupled loop
    // of the Climate stage, which starts the sea surface from the same warm
    // start under the circulation of the energy balance's state, settled in
    // 61 years, unrelaxed (review of ticket M4-31). Measured since: Earth at
    // 1,282 W/m² 5 years, 60° on 2,000 cells 15. Since the partial years of
    // the energy balance's frozen seas (ticket M4-32) that energy balance
    // settles in 17 years (Earth at 1,282 W/m² 5 years, 60° on 2,000 cells
    // 16). With the sea surface's own partial years (ticket M4-33) its run
    // of 60° on 10,000 cells is back in the test: 33 years instead of 84,
    // 30 years without the step moving it by 9.2 × 10⁻⁵ K (seeds 2 and 3:
    // 19 and 28 years); Earth at 1,282 W/m² 7 years on 10,000 cells and on
    // 2,000, 60° on 2,000 cells 10 (the prototype of the ticket). Since the
    // mixed layer of ticket M4-37, which ran no partial years, the test ran
    // the single layer (the owner's limit: the mixed layer's 60° planet on
    // 10,000 cells took 61 years from its warm start); with the `A` and `D`
    // of ticket M4-37 Earth at 1,282 W/m² took 7 years and the 60° planet 25
    // on 10,000 cells and 11 on 2,000. Since the partial years of the two
    // layers (ticket M4-38) the test runs the mixed layer, the stage's sea
    // surface: Earth at 1,282 W/m² in 6 years and the 60° planet in 19 on
    // 10,000 cells (61 without them, 30 years without the step moving it by
    // 2.0 × 10⁻⁴ K) and 10 on 2,000 (23); in debug builds, on 2,000 cells, 6
    // and 10. Since the Ekman overturning of ticket M4-49, with the `A` and
    // `D` fitted again, within 50 years (the owner's decision in ticket
    // M4-43): Earth at 1,282 W/m² 7 years on 10,000 cells, the 60° planet 41
    // (31 without the overturning), 30 years without the step moving it by
    // 7.1 × 10⁻⁵ K (the prototype of ticket M4-43). Since the equatorial
    // easterly and the thermocline of ticket M4-52, with `A` and `D` fitted
    // again: Earth at 1,282 W/m² 7 years, the 60° planet 21 on 10,000 cells
    // and 11 on 2,000, 30 years without the step moving it by
    // 1.9 × 10⁻⁴ K and 4.6 × 10⁻⁵ K.
    let cells = if cfg!(debug_assertions) {
        2_000
    } else {
        10_000
    };
    let earth = PlanetParams::earth();
    let thin = PlanetParams {
        rotation_period_s: 28_800.0,
        surface_pressure_pa: 1e4,
        obliquity_rad: 60.0 * DEG,
        ..earth.clone()
    };
    let mut planets = vec![
        (
            "Earth at 1,282 W/m²",
            PlanetParams {
                stellar_flux_w_m2: 1_282.0,
                ..earth.clone()
            },
            cells,
        ),
        ("8 h, 0.1 bar, 60°", thin.clone(), cells),
    ];
    if cells != 2_000 {
        planets.push(("8 h, 0.1 bar, 60°", thin, 2_000));
    }
    for (name, params, cells) in &planets {
        let settings = Settings {
            cells: *cells,
            allow_partial: true,
            ..Settings::default()
        };
        let world = crate::generate_through_crust(params, &settings, 1).expect("a partial world");
        let grid = &world.grid;
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let temperature = monthly_temperature(params, grid, heights, world.sea_level_m);
        assert!(temperature.converged, "{name}: the energy balance");
        let model = sea_model_with(
            params,
            grid,
            (heights, world.sea_level_m),
            &temperature,
            &SeaSurfaceParams::earth(),
        );
        let insolation = monthly_insolation(params, grid);
        let (t, start) = energy_balance::periodic_run(
            &model,
            &insolation,
            None,
            true,
            PERIODIC_TOLERANCE_K,
            MAX_YEARS,
        );
        let (bare, _) =
            energy_balance::periodic_run(&model, &insolation, Some(start), false, 0.0, 30);
        let mut moved = 0.0_f64;
        for (a, b) in t.sea_level_k.iter().zip(&bare.sea_level_k) {
            for (x, y) in a.iter().zip(b) {
                moved = moved.max((x - y).abs());
            }
        }
        println!(
            "{name} ({cells} cells): {} years, change {:.2e} K; 30 years without the step move \
             it by {moved:.2e} K, the last by {:.2e} K",
            t.years, t.change_k, bare.change_k
        );
        assert!(t.converged && t.years <= 50, "{name}: {} years", t.years);
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
        assert!(moved <= 1e-2, "{name}: {moved:e}");
        assert!(
            bare.change_k <= PERIODIC_TOLERANCE_K,
            "{name}: {:e}",
            bare.change_k
        );
    }
}

#[test]
fn extreme_planets_stay_finite() {
    // Planets at the corners of the v1 range on 2,000 cells, each with the
    // temperatures of its energy balance, its winds and its currents: 8 h
    // at 0.1 bar (tropical winds of tens of m/s), 240 h at 10 bar, a water
    // world (no coast, so no coastal upwelling), a world without ocean
    // (nothing to carry or upwell): every temperature finite and positive,
    // the upwelling finite and non-negative, and the run periodic or
    // reported unconverged. Since ticket M4-37 with the mixed layer (merged
    // with ticket M4-12's `extreme_planets_stay_finite_with_a_mixed_layer`),
    // its year's budget closing within 10⁻⁵ W/m² as the single layer's.
    // Since ticket M4-49 with the Ekman overturning, the Climate stage's sea
    // surface (merged with ticket M4-36's
    // `extreme_planets_stay_finite_with_the_overturning`, the same planets):
    // the water world upwells at its equator, the world without ocean not at
    // all.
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
        let circulation = monthly_circulation(&params, grid, &temperature);
        let currents = ocean_currents(
            &params,
            grid,
            &heights,
            sea_level,
            &circulation,
            &temperature,
        );
        let sea = monthly_sea_surface_temperature(
            &params,
            grid,
            &heights,
            sea_level,
            &circulation,
            &temperature,
            &currents,
        );
        let t = &sea.temperature;
        let (lo, hi) = t
            .surface_k
            .iter()
            .flatten()
            .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
        let upwelled = sea
            .upwelling_m3_s
            .iter()
            .flatten()
            .fold(0.0_f64, |a, &w| a.max(w));
        println!(
            "{name}: {} years (converged {}), surface {lo:.1} to {hi:.1} K, \
             largest upwelling {:.3} Sv",
            t.years,
            t.converged,
            upwelled / 1e6
        );
        for month in t.sea_level_k.iter().chain(&t.surface_k) {
            assert!(month.iter().all(|v| v.is_finite() && *v > 0.0), "{name}");
        }
        for month in &sea.upwelling_m3_s {
            assert!(month.iter().all(|w| w.is_finite() && *w >= 0.0), "{name}");
        }
        assert_eq!(t.converged, t.change_k <= PERIODIC_TOLERANCE_K, "{name}");
        assert!(t.converged || t.years == MAX_YEARS, "{name}");
        if all == Some(false) {
            assert_same(upwelled, 0.0);
        }
        if all == Some(true) {
            assert!(upwelled > 0.0, "{name}");
        }
        // The budget of a year of sub-steps, with the upwelling and its
        // return in balance.
        let model = sea_model(&params, grid, &heights, sea_level, &temperature);
        let (worst, upwelling, _, _) = year_budget(&model, &monthly_insolation(&params, grid));
        println!(
            "  {} nodes; largest imbalance {worst:e} W/m², upwelling up to {upwelling:.3} W/m²",
            model.state_len()
        );
        assert!(worst <= 1e-5, "{name}");
    }
}

// ---------------------------------------------------------------------------
// Panics.

#[test]
#[should_panic(expected = "one transport per CSR entry")]
fn the_model_needs_one_transport_per_entry() {
    let (_, model, _) = closed_basin();
    let g = grid_10k();
    SeaSurfaceModel::new(
        model.balance().clone(),
        &SeaSurfaceParams::single_layer(),
        g,
        6_371_000.0,
        &[0.0; 3],
        no_upwelling(g.len()),
    );
}

#[test]
#[should_panic(expected = "the sea surface needs the energy balance's freezing point of sea water")]
fn the_model_needs_the_energy_balance_s_freezing_point() {
    // Ticket M4-28 (review): the water under the ice (`T_fz` here) and the
    // sea's full ice (the energy balance's) begin at the same temperature.
    let (_, model, currents) = closed_basin();
    let g = grid_10k();
    let params = SeaSurfaceParams {
        freezing_temperature_k: 270.0,
        ..SeaSurfaceParams::single_layer()
    };
    SeaSurfaceModel::new(
        model.balance().clone(),
        &params,
        g,
        6_371_000.0,
        &currents.transport_m3_s,
        no_upwelling(g.len()),
    );
}

#[test]
#[should_panic(expected = "antisymmetric transports")]
fn the_model_needs_antisymmetric_transports() {
    let (_, model, currents) = closed_basin();
    let g = grid_10k();
    let mut transport = currents.transport_m3_s.clone();
    let k = transport.iter().position(|&q| q > 0.0).expect("a flow");
    transport[k] *= 2.0;
    SeaSurfaceModel::new(
        model.balance().clone(),
        &SeaSurfaceParams::single_layer(),
        g,
        6_371_000.0,
        &transport,
        no_upwelling(g.len()),
    );
}

#[test]
#[should_panic(expected = "zero on land")]
fn the_model_needs_no_upwelling_on_land() {
    let (ocean, model, currents) = closed_basin();
    let g = grid_10k();
    let mut upwelling = no_upwelling(g.len());
    upwelling[3][ocean.iter().position(|&o| !o).expect("land")] = 1.0;
    SeaSurfaceModel::new(
        model.balance().clone(),
        &SeaSurfaceParams::single_layer(),
        g,
        6_371_000.0,
        &currents.transport_m3_s,
        upwelling,
    );
}

#[test]
#[should_panic(expected = "κ in [0, 1]")]
fn the_model_needs_a_contrast_between_zero_and_one() {
    let (_, model, currents) = closed_basin();
    let g = grid_10k();
    let params = SeaSurfaceParams {
        upwelling_contrast: 1.5,
        ..SeaSurfaceParams::single_layer()
    };
    SeaSurfaceModel::new(
        model.balance().clone(),
        &params,
        g,
        6_371_000.0,
        &currents.transport_m3_s,
        no_upwelling(g.len()),
    );
}

#[test]
#[should_panic(expected = "one ocean flag per cell")]
fn the_upwelling_needs_one_flag_per_cell() {
    let g = grid_10k();
    coastal_upwelling_m3_s(
        &SeaSurfaceParams::earth(),
        &OceanParams::earth(),
        g,
        &[true; 5],
        &uniform_stress(g, 0.1, 0.0),
    );
}

#[test]
#[should_panic(expected = "a finite stress")]
fn the_ekman_transport_needs_a_finite_stress() {
    let g = grid_10k();
    let mut stress = uniform_stress(g, 0.1, 0.0);
    stress.north_pa[7] = f64::NAN;
    ekman_transport_m2_s(
        &SeaSurfaceParams::earth(),
        &OceanParams::earth(),
        g,
        &stress,
    );
}

#[test]
#[should_panic(expected = "a month is 0 to 11")]
fn a_month_is_below_twelve() {
    let (_, model, _) = closed_basin();
    let n = grid_10k().len();
    model.substep(12, &mut vec![280.0; n], &vec![0.0; n]);
}

// ---------------------------------------------------------------------------
// Golden fingerprint.

#[test]
fn a_substep_matches_the_jacobi_solver() {
    // Ticket M4-09: a sub-step of July (10,000 cells, Earth, from the
    // periodic state) by BiCGSTAB with the multigrid of the annual-mean
    // matrix against the same step with the Jacobi preconditioner of
    // `sparse::bicgstab` that the model used before, its return vector
    // solved the same way: within 10⁻⁵ K (the bound of the energy balance's
    // `a_substep_matches_the_jacobi_solver`); and the multigrid needs fewer
    // iterations. Since ticket M4-11 the southern sea is frozen in July:
    // the system is that of the step's last Newton iteration, which the
    // pieces of the enthalpy and the frozen water of its result give (it
    // settled): the masses of those pieces, the water under the ice at
    // T_fz for the advection and the upwelling, and on the right the
    // storage term of the enthalpy linearised in each cell's piece. Since
    // ticket M4-28 the dark snow and ice of July (the southern winter)
    // take a share of the transport: the operator's diffusion with the
    // shares of the step's start. Since ticket M4-69 the ice sheets' surfaces
    // emit as cold: the emission's cut of the step's start on the right.
    let run = earth_10k();
    let model = &earth_single_sea_10k().model;
    let insolation = monthly_insolation(&PlanetParams::earth(), &run.world.grid);
    let start = earth_single_sea_10k().temperature.sea_level_k[6].clone();
    let mut multigrid = start.clone();
    let budget = model.substep(6, &mut multigrid, &insolation[6]);
    assert!(budget.settled);
    let n = model.len();
    let balance = model.balance();
    let p = balance.params();
    let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
    let dt = balance.substep_s();
    let areas = balance.areas_sr();
    let t_fz = model.params().freezing_temperature_k;
    let albedos = balance.albedos(6, &start);
    let (mut start_pieces, mut pieces) = (Vec::new(), Vec::new());
    balance.pieces_into(&start, &mut start_pieces);
    balance.pieces_into(&multigrid, &mut pieces);
    let frozen: Vec<bool> = (0..n)
        .map(|i| balance.ocean()[i] && multigrid[i] < t_fz)
        .collect();
    let frozen_cells = frozen.iter().filter(|&&f| f).count();
    let u: Vec<f64> = (0..n)
        .map(|i| {
            if frozen[i] {
                0.0
            } else {
                model.upwelling_coupling[6][i]
            }
        })
        .collect();
    let capacity: Vec<f64> = (0..n).map(|i| balance.capacity_in(i, pieces[i])).collect();
    let mass: Vec<f64> = (0..n).map(|i| areas[i] * (capacity[i] / dt + b)).collect();
    let absorbed: Vec<f64> = (0..n)
        .map(|i| insolation[6][i] * (1.0 - albedos[i]))
        .collect();
    let factors = balance
        .inversion_factors(&start, &absorbed)
        .expect("July's dark snow and ice take a share of the transport");
    let cut = balance
        .inversion_emission_w_m2(&start, &absorbed)
        .expect("ice sheets");
    let operator = model.operator_with(6, &frozen, Some(&factors));
    let base = operator.diagonal();
    let matrix = operator.with_diagonal((0..n).map(|i| base[i] + mass[i] + u[i]).collect());
    let mut z = vec![0.0; n];
    crate::sparse::bicgstab(&matrix, &model.share, 1e-12, SOLVER_MAX_ITERATIONS, &mut z);
    let total: f64 = u.iter().sum();
    let (h_start, h_end) = (
        balance.enthalpy_j_m2(&start),
        balance.enthalpy_j_m2(&multigrid),
    );
    let mut rhs = Vec::with_capacity(n);
    for i in 0..n {
        let q = insolation[6][i] * (1.0 - albedos[i]);
        let c = capacity[i];
        // H(T') − c T' is the same at every point of the piece.
        let stored = if pieces[i] == start_pieces[i] {
            c * start[i]
        } else {
            h_start[i] - (h_end[i] - c * multigrid[i])
        };
        rhs.push(
            areas[i] * (stored / dt + q - a + b * ZERO_CELSIUS_K + cut[i])
                + u[i] * t_fz
                + model.frozen_inflow(6, i, &frozen)
                - model.share[i] * total * t_fz,
        );
    }
    let mut jacobi = start.clone();
    let solve = crate::sparse::bicgstab(
        &matrix,
        &rhs,
        SOLVER_TOLERANCE,
        SOLVER_MAX_ITERATIONS,
        &mut jacobi,
    );
    let (mut uy, mut denominator) = (0.0, 0.0);
    for i in 0..n {
        uy += u[i] * jacobi[i];
        denominator += mass[i] * z[i];
    }
    for i in 0..n {
        jacobi[i] += z[i] * (uy / denominator);
    }
    let worst = largest_difference_k(&multigrid, &jacobi);
    println!(
        "{frozen_cells} cells frozen; multigrid {} iterations ({} Newton), Jacobi {}; largest \
         difference {worst:e} K",
        budget.solve.iterations, budget.iterations, solve.iterations
    );
    assert!(frozen_cells > 0);
    assert!(budget.solve.converged() && solve.converged());
    assert!(worst <= 1e-5, "{worst:e}");
    assert!(budget.solve.iterations < solve.iterations);
}

#[test]
fn golden_fingerprint_of_earth_sea_surface() {
    // Earth's world of seed 1 on 10,000 cells through the Crust stage, the
    // periodic state of its energy balance (ticket M4-02), its winds and
    // currents, and the periodic state with currents and upwelling: FNV-1a
    // over the bits of the twelve monthly sea-level temperatures, the
    // twelve surface temperatures and the twelve upwellings (f64,
    // little-endian, cells in index order). `monthly_sea_surface_temperature`
    // gives the same bits. A change means that the same world has a
    // different sea surface. Recorded after the other tests passed and the
    // images of out/M4-05 were viewed (ticket M4-05, Result); recorded again
    // when the solver became the multigrid, after the other tests passed
    // and the images of out/M4-09 were viewed (ticket M4-09); and when the
    // balance step replaced the annual correction, after the other tests
    // passed and the images of out/M4-15 were viewed (ticket M4-15: 7 years
    // instead of 9, every monthly mean within 3.6 × 10⁻⁴ K of the old one);
    // and when the circulation's thermal anomaly was smoothed over 1,000 km,
    // after the other tests passed and the images of out/M4-17 were viewed
    // (ticket M4-17); and when the thermal equator became the warm centre,
    // after the other tests passed and the maps of out/M4-21 were viewed
    // (ticket M4-21).
    let run = earth_10k();
    let sea = earth_sea_10k();
    let t = &sea.temperature;
    let upwelling = sea.model.upwelling_m3_s();
    let bytes: Vec<u8> = t
        .sea_level_k
        .iter()
        .chain(&t.surface_k)
        .chain(upwelling)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .collect();
    let fingerprint = fnv1a64(&bytes);
    println!("fingerprint {fingerprint:#018X}, {} years", t.years);
    let params = PlanetParams::earth();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let circulation = monthly_circulation(&params, grid, &run.temperature);
    let currents = ocean_currents(
        &params,
        grid,
        heights,
        run.world.sea_level_m,
        &circulation,
        &run.temperature,
    );
    let again = monthly_sea_surface_temperature(
        &params,
        grid,
        heights,
        run.world.sea_level_m,
        &circulation,
        &run.temperature,
        &currents,
    );
    assert_eq!(&again.temperature, t);
    assert_eq!(&again.upwelling_m3_s, upwelling);
    assert_eq!(again.ocean, sea.model.balance().ocean());
    assert_eq!(fingerprint, GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_earth_sea_surface`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, and in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; was 0x4DD4_C2E1_3E10_F277)
/// after the other tests passed and the images of out/M4-24 were viewed,
/// and in ticket M4-25 (the basins' solve preconditioned by the multigrid,
/// world-breaking; was 0xEEC2_7DC7_6648_0527) after the other tests passed
/// and the images of out/M4-25 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0xB3D1_2ECC_E863_CA4C) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0xA0EF_2F89_95B9_186C) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0xE116_EDA5_B601_43DF) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0xF7F6_96AA_C106_BC13) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// was 0xA9AF_0AC3_FFC0_E3C7) after the other tests passed and the images of out/M4-31 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0x3D9B_4C17_30EB_E9A2) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-33 (the partial years of the sea surface's
/// frozen seas; world-breaking; was 0xA566_238C_A8E7_A1D2) after the other tests passed
/// and the images of out/M4-33 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance;
/// world-breaking; was 0x27C1_5AB7_60BA_4C13) after the other tests passed and the
/// images of out/M4-34 were viewed.
/// Recorded again in ticket M4-37 (the mixed layer of ticket M4-12 in
/// `SeaSurfaceParams::earth`, with the winter inversion on land only and
/// `A` and `D` fitted again; world-breaking; was 0xC0B3_7A5F_9FBB_7B8A;
/// it replaces ticket M4-12's `golden_fingerprint_of_earth_two_layer_sea_surface`,
/// 0x5B95_BF81_9CD4_D872, the same run before ticket M4-37) after the other
/// tests passed and the maps of out/M4-37 were viewed (18 years).
/// Recorded again in ticket M4-38 (the partial years of the two layers'
/// frozen seas; world-breaking; was 0x2026_03CF_9952_5146) after the other
/// tests passed and the maps of out/M4-38 were viewed (16 years).
/// Recorded again in ticket M4-49 (the Climate stage's sea surface with the
/// Ekman overturning and `A` and `D` fitted again; world-breaking; was
/// 0xC7D4_A244_64E6_D59D; it replaces ticket M4-36's
/// `golden_fingerprint_of_earth_overturning_sea_surface`, 0xAF0E_A094_D4ED_CA5F,
/// the same model with the `A` and `D` before) after the other tests passed
/// and the maps of out/M4-49 were viewed (18 years; the value of ticket
/// M4-43's implementation).
/// Recorded again in ticket M4-52 (the Climate stage's sea surface with the
/// thermocline, the winds of the energy balance with the equatorial
/// easterly, and `A` and `D` fitted again; world-breaking; was
/// 0xA37A_311A_A87C_E451) after the other tests passed and the maps of
/// out/M4-52 were viewed (16 years).
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x9794_30D4_B6EF_5C0E) after the other tests
/// passed and the maps of out/M4-51 were viewed (17 years; 16 before).
/// Recorded again in ticket M4-54 (the lateral mixing of the sea surface's
/// mixed layer; world-breaking; was 0xC3EC_EC15_407F_AE4F) after the other tests passed and
/// the maps of out/M4-54 were viewed (15 years; 17 before).
/// Recorded again in ticket M4-58 (the stable column, which on this world
/// moves the monthly temperatures by at most 7.0 × 10⁻¹² K, through
/// Newton's path;
/// world-breaking; was 0xAC65_AA59_57D2_B111) after the other tests passed
/// and the maps of out/M4-58 were viewed (15 years, as before).
/// Recorded again in ticket M4-61 (the values tuned on Earth's relief as
/// the defaults of the coupled state's energy balance, `γ` and the
/// moisture; world-breaking; was 0x4D14_CF41_C172_CD3F) after the other tests passed and
/// the maps of out/M4-61/world were viewed (14 years).
/// Recorded again in ticket M4-62 (the coupled state's ice sheets, their inversion capped at
/// 25 K, and its `A` of 208.25 W/m²,
/// the sea surface alone with the ice sheets of its start; world-breaking;
/// was 0x0C44_F369_C52C_7D47) after the other tests passed and the maps of
/// out/M4-62/world were viewed (14 years).
/// Recorded again in ticket M4-69 (the ice sheets' emission at their
/// reported surface within the linear law's range, `k` 6.5 K/km and `A`
/// 209.0 W/m²; world-breaking; was 0x8EF6_4FC9_7799_141A) after the other tests passed
/// and the maps of out/M4-69/world were viewed (14 years).
const GOLDEN_FINGERPRINT: u64 = 0xD4D2_D9ED_97D1_C678;
