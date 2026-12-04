//! Tests of the pressure belts and surface winds (ticket M4-03).
//!
//! Reference values are hand calculations, worked in the comments (the
//! cells of the scaling, the stretched latitude, the half-cosine profile,
//! the balance of the wind, the hydrostatic factor of a thermal anomaly),
//! and the observed facts of the criteria. The criteria of the ticket:
//!
//! - criterion 1: `earth_has_trade_winds_and_westerlies`,
//!   `the_itcz_follows_the_seasons`;
//! - criterion 2: `a_ten_times_longer_day_widens_the_hadley_cells`,
//!   `the_cells_scale_with_the_rotation_rate`;
//! - criterion 3: `the_mean_pressure_is_the_surface_pressure`,
//!   `surface_wind_balances_pressure_coriolis_and_friction`,
//!   `earth_winds_cross_the_isobars_by_20_to_30_degrees_in_the_midlatitudes`,
//!   `belt_winds_match_the_closed_form`, `extreme_temperatures_stay_finite`
//!   (the gradient's convergence is tested in `operators::tests`);
//! - criterion 4: `golden_fingerprint_of_earth_circulation`.
//!
//! The thermal equator as the warm centre (ticket M4-21), with reference
//! values from `tools/thermal_equator_reference.py`:
//! `the_thermal_equator_is_continuous_between_two_competing_maxima`,
//! `the_thermal_equator_is_the_centre_of_the_warm_latitudes`,
//! `earth_s_thermal_equator_is_near_its_warmest_latitude`,
//! `warm_centre_needs_a_positive_band` and
//! `warm_centre_needs_a_cap_within_the_poles`.
//!
//! The bound of the temperatures (ticket M4-26), against the test's own
//! bound and the closed form of the belts' winds:
//! `the_bound_is_the_critical_temperature_of_water`,
//! `the_circulation_bounds_its_temperatures` and
//! `a_month_beyond_the_bound_has_the_belts_winds`.
//!
//! The Earth tests use the energy balance's shared Earth runs
//! ([`crate::stages::climate::test_worlds`]): 40,000 cells in release
//! builds, 10,000 in debug builds, with the same thresholds.
#![allow(clippy::disallowed_methods)]

use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_math::rng::fnv1a64;
use kuniumi_world::Settings;

use super::*;
use crate::stages::climate::energy_balance::monthly_temperature;
use crate::stages::climate::test_worlds::{earth_10k, earth_reference};
use crate::stages::crust::SURFACE_HEIGHT;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// Earth's sidereal rotation period (s), `PlanetParams::earth()`.
const EARTH_DAY_S: f64 = 86_164.090_5;

/// Asserts `|actual − expected| ≤ tolerance`.
fn assert_near(actual: f64, expected: f64, tolerance: f64, what: &str) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{what}: {actual} against {expected} (difference {:e}, tolerance {tolerance:e})",
        actual - expected
    );
}

/// Earth's parameters without the equatorial easterly (ticket M4-41), which
/// [`CirculationParams::earth`] has since ticket M4-52: the balance of the
/// belts and the thermal anomaly alone, whose closed forms and golden values
/// these tests check.
fn balance_only() -> CirculationParams {
    CirculationParams {
        equatorial_easterly_width_rad: 0.0,
        ..CirculationParams::earth()
    }
}

/// Asserts that `actual` and `expected` are the same double, bit for bit.
fn assert_same(actual: f64, expected: f64) {
    assert_eq!(
        actual.to_bits(),
        expected.to_bits(),
        "{actual} against {expected}"
    );
}

/// The 10,000-cell grid of seed 1, built once.
fn grid_10k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(10_000, 1).expect("grid"))
}

/// The latitude (rad) of cell `i`.
fn latitude_rad(grid: &SphereGrid, i: usize) -> f64 {
    grid.position(i as u32).z.clamp(-1.0, 1.0).asin()
}

/// The area-weighted mean of `values` over the cells whose latitude lies
/// in `[lo_deg, hi_deg)` (and where `keep`), with the number of cells.
fn band_mean_where(
    grid: &SphereGrid,
    values: &[f64],
    lo_deg: f64,
    hi_deg: f64,
    keep: impl Fn(usize) -> bool,
) -> (f64, usize) {
    let (mut sum, mut area, mut count) = (0.0, 0.0, 0);
    for (i, v) in values.iter().enumerate() {
        let lat = latitude_rad(grid, i) / DEG;
        if lat >= lo_deg && lat < hi_deg && keep(i) {
            let a = grid.area_sr(i as u32);
            sum += a * v;
            area += a;
            count += 1;
        }
    }
    (sum / area, count)
}

/// The area-weighted mean of `values` over the band `[lo_deg, hi_deg)`.
fn band_mean(grid: &SphereGrid, values: &[f64], lo_deg: f64, hi_deg: f64) -> f64 {
    let (mean, count) = band_mean_where(grid, values, lo_deg, hi_deg, |_| true);
    assert!(count > 0, "no cell in [{lo_deg}, {hi_deg})");
    mean
}

/// The area-weighted mean over the sphere.
fn global_mean(grid: &SphereGrid, values: &[f64]) -> f64 {
    let (mut sum, mut area) = (0.0, 0.0);
    for (i, v) in values.iter().enumerate() {
        let a = grid.area_sr(i as u32);
        sum += a * v;
        area += a;
    }
    sum / area
}

/// The annual mean of each cell.
fn annual(months: &[Vec<f64>; MONTHS]) -> Vec<f64> {
    (0..months[0].len())
        .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / MONTHS as f64)
        .collect()
}

/// The 5° bands of a hemisphere between `lo_deg` and `hi_deg` (north
/// positive): `[(lo, lo + 5), …]`, mirrored for the south.
fn bands(lo_deg: f64, hi_deg: f64, south: bool) -> Vec<(f64, f64)> {
    let mut out = Vec::new();
    let mut lo = lo_deg;
    while lo + 5.0 <= hi_deg + 1e-9 {
        out.push(if south {
            (-(lo + 5.0), -lo)
        } else {
            (lo, lo + 5.0)
        });
        lo += 5.0;
    }
    out
}

/// A zonally symmetric temperature (K), warmest at the equator:
/// `300 − 30 z²`.
fn symmetric_temperature(grid: &SphereGrid) -> Vec<f64> {
    grid.positions()
        .iter()
        .map(|p| 300.0 - 30.0 * p.z * p.z)
        .collect()
}

// ---------------------------------------------------------------------------
// Parameters and cells.

#[test]
fn the_parameters_scale_with_the_planet() {
    let earth = CirculationParams::earth();
    assert_same(earth.hadley_edge_rad, PI / 6.0);
    assert_same(earth.cell_width_rad, PI / 6.0);
    assert_same(earth.equatorial_low_pa, 101_000.0);
    assert_same(earth.subtropical_high_pa, 101_800.0);
    assert_same(earth.subpolar_low_pa, 100_000.0);
    assert_same(earth.polar_high_pa, 101_500.0);
    assert_same(earth.thermal_depth, 0.36);
    assert_same(earth.friction_rate_per_s, 4.8e-5);
    assert_same(earth.gas_constant_j_kg_k, 287.05);
    assert_same(earth.mean_pressure_pa, 101_325.0);
    assert_same(earth.radius_m, 6_371_000.0);
    assert_same(earth.smoothing_length_m, 1.0e6);
    // Ω = 2π / 86,164.0905 s = 7.292116e-5 rad/s.
    assert_near(earth.rotation_rate_rad_s, 7.292_116e-5, 1e-11, "Ω");
    // Twice the surface pressure doubles every belt; the mean follows.
    let thick = CirculationParams::for_planet(&PlanetParams {
        surface_pressure_pa: 202_650.0,
        ..PlanetParams::earth()
    });
    assert_same(thick.equatorial_low_pa, 202_000.0);
    assert_same(thick.subtropical_high_pa, 203_600.0);
    assert_same(thick.subpolar_low_pa, 200_000.0);
    assert_same(thick.polar_high_pa, 203_000.0);
    assert_same(thick.mean_pressure_pa, 202_650.0);
    assert_same(thick.hadley_edge_rad, earth.hadley_edge_rad);
    // The smoothing's length is the same for every planet (ticket M4-17).
    assert_same(thick.smoothing_length_m, 1.0e6);
    // Twice the day and twice the radius keep Ω a, so the cells.
    let same = CirculationParams::for_planet(&PlanetParams {
        rotation_period_s: 2.0 * EARTH_DAY_S,
        radius_m: 2.0 * 6_371_000.0,
        surface_gravity_m_s2: 9.806_65,
        ..PlanetParams::earth()
    });
    assert_same(same.hadley_edge_rad, earth.hadley_edge_rad);
    assert_same(same.cell_width_rad, earth.cell_width_rad);
    assert_near(
        same.rotation_rate_rad_s,
        0.5 * earth.rotation_rate_rad_s,
        1e-18,
        "Ω/2",
    );
}

/// The cells of an Earth with the rotation period `period_s` and radius
/// `radius_m`.
fn cells_of(period_s: f64, radius_m: f64) -> Cells {
    Cells::new(&CirculationParams::for_planet(&PlanetParams {
        rotation_period_s: period_s,
        radius_m,
        ..PlanetParams::earth()
    }))
}

#[test]
fn the_cells_scale_with_the_rotation_rate() {
    // k = √((P⊕/P)(a/a⊕)), φ_H = min(30°/k, 90°), w = 30°/k,
    // m = ⌊(90° − φ_H)/(2w) + ½⌋, worked by hand (Python):
    // 8 h: k = 1.729685, φ_H = 17.3442°, (90 − φ_H)/(2w) = 2.0945, m = 2;
    // 48 h: k = 0.706141, φ_H = 42.4844°, 0.5592, m = 1;
    // 96 h: k = 0.499317, φ_H = 60.0821°, 0.2490, m = 0 (a flat high);
    // 240 h: φ_H = 94.998° → 90°, m = 0;
    // 13,000 km at 8 h: k = 2.470784, φ_H = 12.1419°, 3.2062, m = 3.
    let a = 6_371_000.0;
    let cases: [(f64, f64, usize, &[f64]); 6] = [
        (EARTH_DAY_S, a, 3, &[0.0, 30.0, 60.0, 90.0]),
        (
            28_800.0,
            a,
            5,
            &[0.0, 17.3442, 35.5082, 53.6721, 71.8361, 90.0],
        ),
        (172_800.0, a, 3, &[0.0, 42.4844, 66.2422, 90.0]),
        (345_600.0, a, 1, &[0.0, 60.0821, 90.0]),
        (864_000.0, a, 1, &[0.0, 90.0]),
        (
            28_800.0,
            1.3e7,
            7,
            &[
                0.0, 12.1419, 25.1182, 38.0946, 51.0709, 64.0473, 77.0236, 90.0,
            ],
        ),
    ];
    for (period, radius, count, bounds) in cases {
        let cells = cells_of(period, radius);
        assert_eq!(cells.per_hemisphere(), count, "{period} s, {radius} m");
        assert_eq!(cells.boundaries_rad().len(), bounds.len());
        for (b, e) in cells.boundaries_rad().iter().zip(bounds) {
            assert_near(b / DEG, *e, 1e-4, "boundary");
        }
        assert_same(cells.boundaries_rad()[0], 0.0);
        assert_same(*cells.boundaries_rad().last().expect("a pole"), FRAC_PI_2);
        assert_same(cells.hadley_edge_rad(), cells.boundaries_rad()[1]);
    }
    // Earth's pressures: low, high, low, high; a fast rotator's further
    // highs take the subtropical value and lows the subpolar one; the flat
    // high of a slow one the subtropical value.
    assert_eq!(
        cells_of(EARTH_DAY_S, a).pressures_pa(),
        &[101_000.0, 101_800.0, 100_000.0, 101_500.0]
    );
    assert_eq!(
        cells_of(28_800.0, a).pressures_pa(),
        &[
            101_000.0, 101_800.0, 100_000.0, 101_800.0, 100_000.0, 101_500.0
        ]
    );
    assert_eq!(
        cells_of(345_600.0, a).pressures_pa(),
        &[101_000.0, 101_800.0, 101_800.0]
    );
    assert_eq!(
        cells_of(864_000.0, a).pressures_pa(),
        &[101_000.0, 101_800.0]
    );
    // Over the v1 range of periods the Hadley edge never narrows and the
    // count never grows as the day lengthens.
    let mut last = cells_of(28_800.0, a);
    for hours in 9..=240 {
        let cells = cells_of(f64::from(hours) * 3_600.0, a);
        assert!(
            cells.hadley_edge_rad() >= last.hadley_edge_rad(),
            "{hours} h"
        );
        assert!(cells.per_hemisphere() <= last.per_hemisphere(), "{hours} h");
        assert_eq!(cells.per_hemisphere() % 2, 1, "{hours} h");
        last = cells;
    }
}

/// `dB/dψ` of `cells` at `|ψ|` (Pa/rad), worked from the half-cosine
/// `B = B_k + (B_{k+1} − B_k)(1 − cos πs)/2`, `s = (ψ − ψ_k)/(ψ_{k+1} − ψ_k)`:
/// `(B_{k+1} − B_k) (π/2) sin(πs) / (ψ_{k+1} − ψ_k)`.
fn profile_slope(cells: &Cells, psi_rad: f64) -> f64 {
    let (b, p) = (cells.boundaries_rad(), cells.pressures_pa());
    let x = psi_rad.abs();
    let k = (0..b.len() - 1)
        .find(|&k| x <= b[k + 1])
        .unwrap_or(b.len() - 2);
    let width = b[k + 1] - b[k];
    let s = (x - b[k]) / width;
    psi_rad.signum() * (p[k + 1] - p[k]) * 0.5 * PI * (PI * s).sin() / width
}

#[test]
fn the_profile_is_smooth_with_extrema_on_the_boundaries() {
    let earth = cells_of(EARTH_DAY_S, 6_371_000.0);
    // The boundaries take their values; half-way the mean of the two.
    for (b, p) in earth.boundaries_rad().iter().zip(earth.pressures_pa()) {
        assert_near(earth.pressure_pa(*b), *p, 1e-9, "boundary");
        assert_near(earth.pressure_pa(-*b), *p, 1e-9, "boundary, south");
    }
    assert_near(earth.pressure_pa(15.0 * DEG), 101_400.0, 1e-9, "15°");
    assert_near(earth.pressure_pa(45.0 * DEG), 100_900.0, 1e-9, "45°");
    assert_near(earth.pressure_pa(75.0 * DEG), 100_750.0, 1e-9, "75°");
    // (1 − cos 60°)/2 = 1/4 of the way at a third of the cell.
    assert_near(earth.pressure_pa(10.0 * DEG), 101_200.0, 1e-9, "10°");
    for cells in [
        earth.clone(),
        cells_of(28_800.0, 6_371_000.0),
        cells_of(345_600.0, 6_371_000.0),
    ] {
        let largest = (0..=9000)
            .map(|k| profile_slope(&cells, f64::from(k) * 0.01 * DEG).abs())
            .fold(0.0, f64::max);
        for &b in cells.boundaries_rad() {
            // Flat at every boundary, from both sides.
            for x in [b - 1e-7, b + 1e-7] {
                if x > 0.0 && x < FRAC_PI_2 {
                    let numeric =
                        (cells.pressure_pa(x + 1e-9) - cells.pressure_pa(x - 1e-9)) / 2e-9;
                    assert!(numeric.abs() <= 1e-3 * largest, "slope {numeric} at {b}");
                }
            }
        }
        // The slope of the formula, and monotone between boundaries; the
        // same on both sides of the equator.
        for k in 1..9000 {
            let x = f64::from(k) * 0.01 * DEG;
            let numeric = (cells.pressure_pa(x + 1e-7) - cells.pressure_pa(x - 1e-7)) / 2e-7;
            assert!(
                (numeric - profile_slope(&cells, x)).abs() <= 1e-5 * largest,
                "slope at {x}: {numeric} against {}",
                profile_slope(&cells, x)
            );
            assert_eq!(
                cells.pressure_pa(-x).to_bits(),
                cells.pressure_pa(x).to_bits()
            );
        }
    }
    // The flat high of a slow rotator.
    let slow = cells_of(345_600.0, 6_371_000.0);
    for x in [61.0, 70.0, 89.0, 90.0] {
        assert_same(slow.pressure_pa(x * DEG), 101_800.0);
    }
}

#[test]
fn the_stretch_keeps_the_poles_and_moves_the_equator() {
    for t in [-60.0, -5.0, 0.0, 7.0, 60.0] {
        let t_rad = t * DEG;
        assert_same(stretched_latitude_rad(t_rad, t_rad), 0.0);
        assert_same(stretched_latitude_rad(FRAC_PI_2, t_rad), FRAC_PI_2);
        assert_same(stretched_latitude_rad(-FRAC_PI_2, t_rad), -FRAC_PI_2);
        let mut last = f64::NEG_INFINITY;
        for k in -900..=900 {
            let psi = stretched_latitude_rad(f64::from(k) * 0.1 * DEG, t_rad);
            assert!(psi > last, "monotone at {k} for {t}");
            last = psi;
        }
    }
    // By hand: with φ_T = 10°, 50° is half-way from 10° to 90°, ψ = 45°;
    // −40° is half-way from 10° to −90°, ψ = −45°.
    assert_near(
        stretched_latitude_rad(50.0 * DEG, 10.0 * DEG),
        45.0 * DEG,
        1e-15,
        "50°",
    );
    assert_near(
        stretched_latitude_rad(-40.0 * DEG, 10.0 * DEG),
        -45.0 * DEG,
        1e-15,
        "−40°",
    );
    assert_near(stretched_latitude_rad(0.3, 0.0), 0.3, 1e-16, "no shift");
}

// ---------------------------------------------------------------------------
// The zonal fit and the thermal equator.

/// `P_l(x)` by Bonnet's recurrence, for the tests.
fn legendre(l: usize, x: f64) -> f64 {
    let (mut p0, mut p1) = (1.0, x);
    if l == 0 {
        return p0;
    }
    for n in 1..l {
        let nf = n as f64;
        let p2 = ((2.0 * nf + 1.0) * x * p1 - nf * p0) / (nf + 1.0);
        p0 = p1;
        p1 = p2;
    }
    p1
}

#[test]
fn the_zonal_fit_recovers_legendre_polynomials() {
    // u = 280 − 5 P₁ + 20 P₂ + 3 P₅: the projections `(2l + 1) ⟨u P_l⟩`
    // recover the coefficients, up to the error of the cells' quadrature
    // (area-weighted values at the centres).
    let grid = grid_10k();
    let expected = [280.0, -5.0, 20.0, 0.0, 0.0, 3.0, 0.0, 0.0, 0.0];
    let u: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| {
            expected
                .iter()
                .enumerate()
                .map(|(l, c)| c * legendre(l, p.z))
                .sum()
        })
        .collect();
    let fit = ZonalFit::new(grid, &u, ZONAL_FIT_DEGREE);
    assert_eq!(fit.coefficients().len(), ZONAL_FIT_DEGREE + 1);
    // The quadrature error of the deviation from the mean: about 10⁻³ at
    // 10,000 cells, 3 × 10⁻⁵ of the field's size.
    for (l, (c, e)) in fit.coefficients().iter().zip(&expected).enumerate() {
        println!("P_{l}: {c} against {e}");
        assert_near(*c, *e, 0.005, "coefficient");
    }
    for k in -10..=10 {
        let x = f64::from(k) / 10.0;
        let exact: f64 = expected
            .iter()
            .enumerate()
            .map(|(l, c)| c * legendre(l, x))
            .sum();
        assert_near(fit.at(x), exact, 0.02, "fit");
    }
    // A constant is a constant.
    let constant = ZonalFit::new(grid, &vec![288.0; grid.len()], 4);
    assert_near(constant.at(0.3), 288.0, 1e-9, "constant");
}

#[test]
fn the_thermal_equator_is_the_warmest_latitude() {
    let grid = grid_10k();
    // T = 300 − 40 (z − sin φ₀)²: warmest at φ₀ (a parabola in z, which
    // the fit holds up to the quadrature).
    for (peak, expected, tolerance) in [
        (12.3, 12.3, 0.05),
        (-7.0, -7.0, 0.05),
        (0.0, 0.0, 0.05),
        (59.0, 59.0, 0.05),
        (75.0, 60.0, 0.05),
        (-70.0, -60.0, 0.05),
        // Between the steps of 0.1° (−60° + 0.1° k): only the parabola
        // brings these within 0.01° (without it the error reaches 0.05°;
        // the quadrature's own is about 0.003° at low latitudes).
        (12.35, 12.35, 0.01),
        (12.34, 12.34, 0.01),
        (-7.05, -7.05, 0.01),
        (3.27, 3.27, 0.01),
    ] {
        let s = (peak * DEG).sin();
        let t: Vec<f64> = grid
            .positions()
            .iter()
            .map(|p| 300.0 - 40.0 * (p.z - s) * (p.z - s))
            .collect();
        let found = ZonalFit::new(grid, &t, ZONAL_FIT_DEGREE).maximum_rad(THERMAL_EQUATOR_CAP_RAD);
        println!("peak {peak}°: found {}°", found / DEG);
        assert_near(found / DEG, expected, tolerance, "thermal equator");
        assert!(found.abs() <= THERMAL_EQUATOR_CAP_RAD);
    }
    // At the cap exactly.
    let t: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| 300.0 + 10.0 * p.z)
        .collect();
    let fit = ZonalFit::new(grid, &t, ZONAL_FIT_DEGREE);
    assert_same(
        fit.maximum_rad(THERMAL_EQUATOR_CAP_RAD),
        THERMAL_EQUATOR_CAP_RAD,
    );
    assert_same(fit.maximum_rad(0.5), 0.5);
}

// ---------------------------------------------------------------------------
// The thermal equator as the warm centre (ticket M4-21).
//
// Reference values from `tools/thermal_equator_reference.py`: the centre of
// the continuous profile, `∫ asin(z) e(z) dz / ∫ e(z) dz` over the band's
// intervals in `z = sin φ` (with `cos φ dφ = dz`), its largest value and
// the band's ends as roots of polynomials, by mpmath at 50 digits;
// independent of the code's sum over latitudes 0.1° apart of a fit of the
// cells' temperatures.

/// The warm centre (rad) of the fit of `t` (K, one per cell of `grid`),
/// as [`CirculationModel::month`] takes it, and the fit.
fn warm_centre_of(grid: &SphereGrid, t: &[f64]) -> (f64, ZonalFit) {
    let fit = ZonalFit::new(grid, t, ZONAL_FIT_DEGREE);
    let centre = fit.warm_centre_rad(THERMAL_EQUATOR_CAP_RAD, THERMAL_EQUATOR_BAND_K);
    (centre, fit)
}

/// `T = 300 − 40 (z² − ¼)² + δ z` (K) on the cells of `grid`: two peaks
/// near ±30°, 2.5 K above the valley at the equator, the northern warmer
/// by about `δ` (K).
fn two_peaks(grid: &SphereGrid, delta_k: f64) -> Vec<f64> {
    grid.positions()
        .iter()
        .map(|p| {
            let q = p.z * p.z - 0.25;
            300.0 - 40.0 * q * q + delta_k * p.z
        })
        .collect()
}

#[test]
fn the_thermal_equator_is_continuous_between_two_competing_maxima() {
    // Criterion 1 of ticket M4-21. As `δ` goes from −4 to +4 K in steps of
    // 0.02 K the warmest latitude jumps from the southern peak to the
    // northern one at `δ` = 0, by about 60°; the warm centre moves through
    // the latitudes between them. The script: the centre rises
    // monotonically, by at most 0.376° in a step (near `δ` = ±1.4 K), is 0
    // at `δ` = 0 and 5.813°, 13.411°, 29.883°, 30.354° and 31.639° at
    // `δ` = 0.5, 1, 2, 2.5 and 4 K (antisymmetric in `δ`; at 2.5 K the
    // southern peak has left the band).
    let grid = grid_10k();
    // By `k` of `δ = k / 50` K.
    let reference = [
        (25, 5.813_143_372_91),
        (50, 13.410_910_765_6),
        (100, 29.882_742_277_3),
        (125, 30.354_399_157_2),
        (200, 31.639_089_420_7),
    ];
    let mut previous: Option<(f64, f64)> = None;
    let (mut largest_rise, mut largest_jump, mut jump_at) = (0.0_f64, 0.0_f64, 0.0);
    for k in -200_i32..=200 {
        let delta = f64::from(k) / 50.0;
        let (centre, fit) = warm_centre_of(grid, &two_peaks(grid, delta));
        let (centre, warmest) = (centre / DEG, fit.maximum_rad(THERMAL_EQUATOR_CAP_RAD) / DEG);
        if let Some((last_centre, last_warmest)) = previous {
            let rise = centre - last_centre;
            assert!(
                (0.0..=0.5).contains(&rise),
                "δ {delta} K: the centre moved from {last_centre}° to {centre}°"
            );
            largest_rise = largest_rise.max(rise);
            if (warmest - last_warmest).abs() > largest_jump {
                largest_jump = (warmest - last_warmest).abs();
                jump_at = delta;
            }
        }
        previous = Some((centre, warmest));
        if k == 0 {
            println!("δ 0 K: centre {centre}°, warmest {warmest}°");
            assert_near(centre, 0.0, 0.05, "the centre at δ = 0");
        }
        for (at, expected) in reference {
            if k.abs() == at {
                let expected = if k < 0 { -expected } else { expected };
                println!("δ {delta} K: centre {centre}° (script {expected}°)");
                assert_near(centre, expected, 0.05, "the centre");
            }
        }
    }
    println!(
        "largest rise of the centre {largest_rise}° a step; the warmest latitude jumps by \
         {largest_jump}° up to δ {jump_at} K"
    );
    assert!(largest_jump > 50.0);
    assert!(jump_at.abs() <= 0.02 + 1e-12, "{jump_at}");
}

#[test]
fn the_thermal_equator_is_the_centre_of_the_warm_latitudes() {
    // Single peaks, `300 − c (z − sin φ₀)²`, and the fit warmest at the
    // cap, `300 + 20 z`: the centre of the latitudes within 2 K of the
    // warmest, weighted by their excess and their area, lies a little
    // poleward of a peak in `z` (the band reaches further in latitude on
    // the poleward side) and inside the cap where the warmest latitude is
    // at or near it (the band beyond 60° is cut). The script's centres.
    let grid = grid_10k();
    let parabola = |c: f64, peak_deg: f64| -> Vec<f64> {
        let s = (peak_deg * DEG).sin();
        grid.positions()
            .iter()
            .map(|p| 300.0 - c * (p.z - s) * (p.z - s))
            .collect()
    };
    let rising: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| 300.0 + 20.0 * p.z)
        .collect();
    // Within 0.05° (the quadrature of the fit and the sum over steps of
    // 0.1°; measured at most 0.0097°), and closer at the cap, where the
    // trapezoidal half weights of the two ends matter: without them the
    // centre would move by 0.024° (peak at 59°) and 0.031° (`300 + 20 z`;
    // review of ticket M4-21), measured 0.0097° and 0.0019° off.
    for (name, t, expected, tolerance) in [
        ("40, 12.3°", parabola(40.0, 12.3), 12.366_654_874_3, 0.05),
        ("40, −7°", parabola(40.0, -7.0), -7.036_317_733_49, 0.05),
        ("40, 59°", parabola(40.0, 59.0), 51.389_450_287_6, 0.015),
        ("30, 20°", parabola(30.0, 20.0), 20.162_349_703_3, 0.05),
        ("30, 0°", parabola(30.0, 0.0), 0.0, 0.05),
        ("300 + 20 z", rising, 56.452_182_747, 0.01),
    ] {
        let (centre, fit) = warm_centre_of(grid, &t);
        let warmest = fit.maximum_rad(THERMAL_EQUATOR_CAP_RAD);
        let below = fit.at(warmest.sin()) - fit.at(centre.sin());
        println!(
            "{name}: centre {}° (script {expected}°), warmest {}°, {below} K below it",
            centre / DEG,
            warmest / DEG
        );
        assert_near(centre / DEG, expected, tolerance, name);
        assert!(centre.abs() <= THERMAL_EQUATOR_CAP_RAD);
        // One warm region: its centre lies in it.
        assert!(below <= THERMAL_EQUATOR_BAND_K, "{name}: {below} K");
    }
    // A uniform field: every latitude of the cap within the band, weighted
    // by its area alone, centred on the equator.
    let (centre, _) = warm_centre_of(grid, &vec![288.0; grid.len()]);
    println!("uniform: {centre:e} rad");
    assert!(centre.abs() <= 1e-12, "{centre}");
}

#[test]
fn earth_s_thermal_equator_is_near_its_warmest_latitude() {
    // Criterion 1 of ticket M4-21 on Earth: the circulation of the energy
    // balance's periodic temperatures (the shared Earth run), whose fit has
    // one warm region a month, takes a thermal equator within 1° of the
    // warmest latitude of the same fit (the thermal equator of ticket
    // M4-03). Measured by the ticket's prototype: within 0.085° on 40,000
    // cells and 0.61° on 10,000 (seed 1). Since ticket M4-28 (the sea's
    // ramp from its freezing point, the winter inversion, and `A` and `D`
    // fitted again) within 1.02° on 40,000 cells, in June (the thermal
    // equator at 0.145° N, the warmest latitude at 0.875° S), when the warm
    // region crosses the equator; the bound raised to 1.1° (accepted with
    // the owner).
    let (run, circulation) = earth_reference_circulation();
    let grid = &run.world.grid;
    let mut largest = 0.0_f64;
    for (k, &equator) in circulation.thermal_equator_rad.iter().enumerate() {
        let (centre, fit) = warm_centre_of(grid, &run.temperature.sea_level_k[k]);
        assert_same(equator, centre);
        let warmest = fit.maximum_rad(THERMAL_EQUATOR_CAP_RAD);
        println!(
            "month {}: thermal equator {:.3}°, warmest latitude {:.3}°",
            k + 1,
            equator / DEG,
            warmest / DEG
        );
        largest = largest.max((equator - warmest).abs() / DEG);
    }
    println!("largest difference {largest:.3}°");
    assert!(largest <= 1.1, "{largest}°");
}

#[test]
#[should_panic(expected = "finite positive band")]
fn warm_centre_needs_a_positive_band() {
    let grid = SphereGrid::octahedron();
    ZonalFit::new(&grid, &[288.0; 6], 2).warm_centre_rad(THERMAL_EQUATOR_CAP_RAD, 0.0);
}

#[test]
#[should_panic(expected = "a cap in (0, π/2]")]
fn warm_centre_needs_a_cap_within_the_poles() {
    // Beyond the poles `cos φ` would weigh latitudes negatively.
    let grid = SphereGrid::octahedron();
    ZonalFit::new(&grid, &[288.0; 6], 2).warm_centre_rad(2.0, THERMAL_EQUATOR_BAND_K);
}

// ---------------------------------------------------------------------------
// The wind.

#[test]
fn surface_wind_balances_pressure_coriolis_and_friction() {
    let r = CirculationParams::FRICTION_RATE_PER_S;
    let mut rng = Rng::for_stream(3, "test/wind");
    for _ in 0..1_000 {
        let ge = rng.range_f64(-2e-3, 2e-3);
        let gn = rng.range_f64(-2e-3, 2e-3);
        let f = rng.range_f64(-4e-4, 4e-4);
        let rho = rng.range_f64(0.1, 12.0);
        let (u, v) = surface_wind(ge, gn, f, rho, r);
        // 0 = −∇p/ρ − f k × v − r v, with k × (u, v) = (−v, u).
        let (re, rn) = (-ge / rho + f * v - r * u, -gn / rho - f * u - r * v);
        let scale = (ge * ge + gn * gn).sqrt() / rho;
        assert!(re.abs() <= 1e-12 * scale && rn.abs() <= 1e-12 * scale);
        // Always towards low pressure: v · ∇p = −r |∇p|²/(ρ (r² + f²)) < 0.
        assert!(u * ge + v * gn < 0.0 || (ge == 0.0 && gn == 0.0));
    }
    // At the equator: straight down the gradient, G / r.
    let (u, v) = surface_wind(1e-3, -2e-3, 0.0, 1.2, r);
    assert_near(u, -1e-3 / (1.2 * r), 1e-12, "u at f = 0");
    assert_near(v, 2e-3 / (1.2 * r), 1e-12, "v at f = 0");
    // Without friction: geostrophic, u = −(1/ρf) ∂p/∂y, v = (1/ρf) ∂p/∂x.
    let f = 1e-4;
    let (u, v) = surface_wind(3e-4, 1e-3, f, 1.2, 1e-12);
    assert_near(u, -1e-3 / (1.2 * f), 1e-6, "geostrophic u");
    assert_near(v, 3e-4 / (1.2 * f), 1e-6, "geostrophic v");
    // The pressure rising northwards in the north: geostrophic easterly,
    // turned towards the low (south) by atan(r/f), slowed by its cosine.
    let (u, v) = surface_wind(0.0, 1e-3, f, 1.2, r);
    assert!(u < 0.0 && v < 0.0);
    assert_near((v / u).atan(), (r / f).atan(), 1e-12, "angle");
    let geostrophic = 1e-3 / (1.2 * f);
    assert_near(
        (u * u + v * v).sqrt(),
        geostrophic * (r / f).atan().cos(),
        1e-12,
        "speed",
    );
}

#[test]
fn earth_winds_cross_the_isobars_by_20_to_30_degrees_in_the_midlatitudes() {
    // atan(r / 2Ω sin φ) with r = 4.8e-5 s⁻¹, Ω = 7.292116e-5 rad/s, by
    // hand (Python): 29.848° at 35°, 24.960° at 45°, 20.809° at 60°,
    // 51.819° at 15°, 90° at the equator.
    let p = CirculationParams::earth();
    let angle = |lat: f64| {
        let f = 2.0 * p.rotation_rate_rad_s * (lat * DEG).sin();
        let (u, v) = surface_wind(0.0, 1e-3, f, 1.2, p.friction_rate_per_s);
        (v / u).atan() / DEG
    };
    assert_near(angle(35.0), 29.848, 1e-3, "35°");
    assert_near(angle(45.0), 24.960, 1e-3, "45°");
    assert_near(angle(60.0), 20.809, 1e-3, "60°");
    assert_near(angle(15.0), 51.819, 1e-3, "15°");
    for k in 0..=250 {
        let a = angle(35.0 + f64::from(k) * 0.1);
        assert!((20.0..=30.0).contains(&a), "{a}");
    }
    let (u, v) = surface_wind(0.0, 1e-3, 0.0, 1.2, p.friction_rate_per_s);
    assert_same(u.abs(), 0.0);
    assert!(v < 0.0);
}

/// The winds of the month of the zonally symmetric temperature `t` on
/// `grid` against the closed form of the belts (the test below), with the
/// thermal equator expected within 0.05° of `equator_deg`; returns the
/// month.
fn check_belt_winds(grid: &SphereGrid, t: &[f64], equator_deg: f64) -> CirculationMonth {
    let params = balance_only();
    let model = CirculationModel::new(&params, grid);
    let month = model.month(t);
    let equator = month.thermal_equator_rad;
    assert_near(equator / DEG, equator_deg, 0.05, "thermal equator");
    // dψ/dφ of the stretch, by hand: 90° / (90° − φ_T) north of the thermal
    // equator and 90° / (90° + φ_T) south of it.
    let (north, south) = (
        FRAC_PI_2 / (FRAC_PI_2 - equator),
        FRAC_PI_2 / (FRAC_PI_2 + equator),
    );
    let cells = model.cells();
    let (mut largest, mut squares, mut scale) = (0.0_f64, 0.0, 0.0_f64);
    for (i, &temperature) in t.iter().enumerate() {
        let lat = latitude_rad(grid, i);
        let psi = stretched_latitude_rad(lat, equator);
        let dpsi = if lat >= equator { north } else { south };
        let dlnb = profile_slope(cells, psi) * dpsi / (cells.pressure_pa(psi) * params.radius_m);
        let f = 2.0 * params.rotation_rate_rad_s * grid.position(i as u32).z;
        let r = params.friction_rate_per_s;
        let common = -params.gas_constant_j_kg_k * temperature * dlnb / (r * r + f * f);
        let (u, v) = (f * common, r * common);
        let error =
            ((month.wind_east_m_s[i] - u).powi(2) + (month.wind_north_m_s[i] - v).powi(2)).sqrt();
        largest = largest.max(error);
        squares += error * error;
        scale = scale.max((u * u + v * v).sqrt());
    }
    let rms = (squares / grid.len() as f64).sqrt();
    println!(
        "thermal equator {:.3}°: largest speed {scale:.3} m/s, error largest {largest:.3e}, \
         RMS {rms:.3e} m/s",
        equator / DEG
    );
    // The belts' gradient is exact; what is left is the least-squares
    // gradient of the anomaly's exponent, which here is only the fit's
    // quadrature error (`x` of order 10⁻⁶).
    assert!(largest <= 0.01 * scale && rms <= 0.003 * scale);
    month
}

#[test]
fn belt_winds_match_the_closed_form() {
    // A zonally symmetric temperature that the fit of degree 8 holds (to
    // its quadrature) has no thermal anomaly. Then `ln p = ln B(ψ) + const`
    // and, with `ρ = p/(R_d T)`, the balance gives
    // `u = −f R_d T ∂(ln B)/∂y / (r² + f²)` and
    // `v = −r R_d T ∂(ln B)/∂y / (r² + f²)`, with
    // `∂(ln B)/∂y = (1/a) (dB/dψ)(dψ/dφ) / B`: the normalisation of the mean
    // cancels. Three thermal equators, the warm centres of
    // `tools/thermal_equator_reference.py` (ticket M4-21): at the equator
    // (`300 − 30 z²`), at 20.162° N (`300 − 30 (z − sin 20°)²`, warmest at
    // 20°) and at 56.452° N (`300 + 20 z`, warmest at the pole and so at the
    // cap of 60°).
    let grid = grid_10k();
    let symmetric = symmetric_temperature(grid);
    let month = check_belt_winds(grid, &symmetric, 0.0);
    let s = (20.0 * DEG).sin();
    let shifted: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| 300.0 - 30.0 * (p.z - s) * (p.z - s))
        .collect();
    check_belt_winds(grid, &shifted, 20.162_349_703_3);
    let rising: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| 300.0 + 20.0 * p.z)
        .collect();
    check_belt_winds(grid, &rising, 56.452_182_747);
    // Over the zonal isobars the wind crosses by atan(r/|f|), 20–30°
    // between 35° and 55° (away from the belts' extrema at 30° and 60°,
    // where the belts' gradient vanishes).
    for i in 0..grid.len() {
        let lat = latitude_rad(grid, i).abs() / DEG;
        if (35.0..=55.0).contains(&lat) {
            let (u, v) = (month.wind_east_m_s[i], month.wind_north_m_s[i]);
            let across = (v.abs() / u.abs()).atan() / DEG;
            assert!(
                (19.9..=30.1).contains(&across),
                "cell {i} at {lat}°: {across}°"
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Pressure.

#[test]
fn the_mean_pressure_is_the_surface_pressure() {
    let (run, circulation) = earth_reference_circulation();
    let grid = &run.world.grid;
    for k in 0..MONTHS {
        let mean = global_mean(grid, &circulation.pressure_pa[k]);
        assert_near(mean, 101_325.0, 1e-12 * 101_325.0, "mean");
        assert!(circulation.pressure_pa[k].iter().all(|&p| p > 0.0));
    }
    // A planet at 2 bar, with a synthetic month.
    let params = CirculationParams::for_planet(&PlanetParams {
        surface_pressure_pa: 200_000.0,
        ..PlanetParams::earth()
    });
    let month =
        CirculationModel::new(&params, grid_10k()).month(&symmetric_temperature(grid_10k()));
    assert_near(
        global_mean(grid_10k(), &month.pressure_pa),
        200_000.0,
        2e-7,
        "2 bar",
    );
}

#[test]
fn thermal_anomalies_follow_the_temperature() {
    // A warm patch (+10 K) at 40° N and a cold one (−15 K) at 40° S, each
    // a Gaussian of 8° on the symmetric temperature. At the centre of a
    // patch the pressure differs from the month without patches by the
    // hydrostatic factor, to first order `δp / p = −h δT / T̄` with
    // `T̄ = 300 − 30 sin² 40° = 287.6 K` (the fit of the patched field
    // differs little from the symmetric part): −0.36 × 10 / 287.6 = −1.25 %
    // and +0.36 × 15 / 287.6 = +1.88 %. Without the smoothing of ticket
    // M4-17, which spreads the patches (tested below, "Smoothing").
    let grid = grid_10k();
    let params = CirculationParams {
        smoothing_length_m: 0.0,
        ..CirculationParams::earth()
    };
    let model = CirculationModel::new(&params, grid);
    let base = symmetric_temperature(grid);
    let warm = kuniumi_sphere::coords::from_lat_lon(40.0 * DEG, 0.0);
    let cold = kuniumi_sphere::coords::from_lat_lon(-40.0 * DEG, 2.0);
    let patched: Vec<f64> = grid
        .positions()
        .iter()
        .zip(&base)
        .map(|(p, t)| {
            let dw = kuniumi_sphere::coords::great_circle_rad(*p, warm) / (8.0 * DEG);
            let dc = kuniumi_sphere::coords::great_circle_rad(*p, cold) / (8.0 * DEG);
            t + 10.0 * (-dw * dw).exp() - 15.0 * (-dc * dc).exp()
        })
        .collect();
    let before = model.month(&base);
    let after = model.month(&patched);
    let t_bar = 300.0 - 30.0 * (40.0 * DEG).sin().powi(2);
    for (centre, delta_t) in [(warm, 10.0), (cold, -15.0)] {
        let i = grid.nearest(centre, 0) as usize;
        let expected = -0.36 * delta_t / t_bar;
        let actual = after.pressure_pa[i] / before.pressure_pa[i] - 1.0;
        println!("δT {delta_t} K: δp/p {actual:.5} against {expected:.5}");
        assert_near(actual, expected, 0.1 * expected.abs(), "anomaly");
    }
    // Far from both patches the pressure barely moves (the mean's
    // normalisation and the fit spread the patches thinly).
    let far = grid.nearest(kuniumi_sphere::coords::from_lat_lon(0.0, PI), 0) as usize;
    let moved = after.pressure_pa[far] / before.pressure_pa[far] - 1.0;
    assert!(moved.abs() < 0.1 * 0.0125, "{moved}");
    // The winds of the patches. Around the warm patch, a low in the north,
    // the change of the wind blows in and turns counter-clockwise seen from
    // above (cyclonic); around the cold patch, a high in the south, it
    // blows out and turns counter-clockwise too (anticyclonic in the
    // south). Averaged over a ring, a change uniform over the ring (the
    // belts' small shift) drops out, and the balance turns the inflow or
    // outflow by `atan(|f| / r)` into the tangential flow:
    // `|tangential| / |radial| ≈ 2Ω sin 40° / r = 9.3746e-5 / 4.8e-5 = 1.953`.
    let expected_ratio = 2.0 * 7.292_116e-5 * (40.0 * DEG).sin() / 4.8e-5;
    for (centre, low) in [(warm, true), (cold, false)] {
        let (mut radial, mut tangential, mut count) = (0.0, 0.0, 0);
        for (i, &q) in grid.positions().iter().enumerate() {
            let d = kuniumi_sphere::coords::great_circle_rad(q, centre);
            if !(3.0 * DEG..=8.0 * DEG).contains(&d) {
                continue;
            }
            // Away from the centre in the tangent plane at q, and a quarter
            // turn counter-clockwise from it seen from outside.
            let outwards = (q * q.dot(centre) - centre)
                .normalized()
                .expect("off the centre");
            let around = q.cross(outwards);
            let change = kuniumi_sphere::coords::east(q)
                * (after.wind_east_m_s[i] - before.wind_east_m_s[i])
                + kuniumi_sphere::coords::north(q)
                    * (after.wind_north_m_s[i] - before.wind_north_m_s[i]);
            radial += change.dot(outwards);
            tangential += change.dot(around);
            count += 1;
        }
        assert!(count >= 20, "{count} cells on the ring");
        let (radial, tangential) = (radial / f64::from(count), tangential / f64::from(count));
        let ratio = tangential / radial.abs();
        println!(
            "ring of the {} patch ({count} cells): radial {radial:.3} m/s, tangential \
             {tangential:.3} m/s, ratio {ratio:.3} against {expected_ratio:.3}",
            if low { "warm" } else { "cold" }
        );
        if low {
            assert!(radial < 0.0, "a heat low draws air in: {radial}");
        } else {
            assert!(radial > 0.0, "a cold high sends air out: {radial}");
        }
        assert!(tangential > 0.0, "counter-clockwise: {tangential}");
        assert_near(ratio, expected_ratio, 0.15 * expected_ratio, "turning");
    }
}

#[test]
fn winter_continents_have_higher_pressure_than_summer_ones() {
    // The monsoon reversal: in each hemisphere's mid-latitudes (30–60°)
    // land stands higher against the ocean in its winter month than in
    // its summer month (January and July).
    let (run, circulation) = earth_reference_circulation();
    let grid = &run.world.grid;
    let heights = &run.world.field(SURFACE_HEIGHT).expect("heights").values;
    let land = |i: usize| heights[i] > run.world.sea_level_m;
    let contrast = |k: usize, lo: f64, hi: f64| {
        let (l, nl) = band_mean_where(grid, &circulation.pressure_pa[k], lo, hi, land);
        let (o, no) = band_mean_where(grid, &circulation.pressure_pa[k], lo, hi, |i| !land(i));
        assert!(nl >= 20 && no >= 20, "{nl} land and {no} ocean cells");
        l - o
    };
    let (north_winter, north_summer) = (contrast(0, 30.0, 60.0), contrast(6, 30.0, 60.0));
    let (south_winter, south_summer) = (contrast(6, -60.0, -30.0), contrast(0, -60.0, -30.0));
    println!(
        "land − ocean (Pa): north January {north_winter:.1}, July {north_summer:.1}; \
         south July {south_winter:.1}, January {south_summer:.1}"
    );
    assert!(north_winter > north_summer);
    assert!(south_winter > south_summer);
}

// ---------------------------------------------------------------------------
// Criterion 1: Earth.

/// The circulation of the reference Earth run, once.
fn earth_reference_circulation() -> (
    &'static crate::stages::climate::test_worlds::Run,
    &'static Circulation,
) {
    static CIRCULATION: OnceLock<Circulation> = OnceLock::new();
    let run = earth_reference();
    let circulation = CIRCULATION.get_or_init(|| {
        monthly_circulation(&PlanetParams::earth(), &run.world.grid, &run.temperature)
    });
    (run, circulation)
}

#[test]
fn earth_has_trade_winds_and_westerlies() {
    let (run, circulation) = earth_reference_circulation();
    let grid = &run.world.grid;
    let u = annual(&circulation.wind_east_m_s);
    for south in [false, true] {
        let hemisphere = if south { "south" } else { "north" };
        let mut strongest_easterly = 0.0_f64;
        for (lo, hi) in bands(5.0, 25.0, south) {
            let mean = band_mean(grid, &u, lo, hi);
            println!("annual u {lo}..{hi}: {mean:.2} m/s");
            assert!(mean < 0.0, "trades, {hemisphere}, {lo}..{hi}: {mean}");
            strongest_easterly = strongest_easterly.min(mean);
        }
        let mut strongest_westerly = 0.0_f64;
        for (lo, hi) in bands(35.0, 60.0, south) {
            let mean = band_mean(grid, &u, lo, hi);
            println!("annual u {lo}..{hi}: {mean:.2} m/s");
            assert!(mean > 0.0, "westerlies, {hemisphere}, {lo}..{hi}: {mean}");
            strongest_westerly = strongest_westerly.max(mean);
        }
        assert!(
            (-8.0..=-2.0).contains(&strongest_easterly),
            "{strongest_easterly}"
        );
        assert!(
            (3.0..=10.0).contains(&strongest_westerly),
            "{strongest_westerly}"
        );
        for k in [0, 6] {
            for (lo, hi) in bands(10.0, 25.0, south) {
                let mean = band_mean(grid, &circulation.wind_east_m_s[k], lo, hi);
                assert!(mean < 0.0, "month {}, {lo}..{hi}: {mean}", k + 1);
            }
            for (lo, hi) in bands(35.0, 55.0, south) {
                let mean = band_mean(grid, &circulation.wind_east_m_s[k], lo, hi);
                assert!(mean > 0.0, "month {}, {lo}..{hi}: {mean}", k + 1);
            }
        }
    }
}

#[test]
fn the_itcz_follows_the_seasons() {
    let (run, circulation) = earth_reference_circulation();
    let grid = &run.world.grid;
    let t: Vec<f64> = circulation
        .thermal_equator_rad
        .iter()
        .map(|t| t / DEG)
        .collect();
    println!("thermal equator by month (°): {t:.2?}");
    assert!(t[0] < 0.0 && t[6] > 0.0, "January {}, July {}", t[0], t[6]);
    let (lo, hi) = t
        .iter()
        .fold((f64::MAX, f64::MIN), |(a, b), &x| (a.min(x), b.max(x)));
    assert!(hi - lo >= 5.0, "range {lo}..{hi}");
    for (k, &equator) in t.iter().enumerate() {
        let south = band_mean(
            grid,
            &circulation.wind_north_m_s[k],
            equator - 10.0,
            equator - 2.0,
        );
        let north = band_mean(
            grid,
            &circulation.wind_north_m_s[k],
            equator + 2.0,
            equator + 10.0,
        );
        assert!(
            south > 0.0 && north < 0.0,
            "month {}: {south} and {north}",
            k + 1
        );
    }
}

// ---------------------------------------------------------------------------
// Criterion 2: a slower spin.

#[test]
fn a_ten_times_longer_day_widens_the_hadley_cells() {
    // Earth and Earth with a ten times longer day on the 2,000-cell world of
    // seed 1, each with its own periodic temperatures.
    let earth = PlanetParams::earth();
    let slow = PlanetParams {
        rotation_period_s: 10.0 * earth.rotation_period_s,
        ..earth.clone()
    };
    let settings = Settings {
        cells: 2_000,
        allow_partial: true,
        ..Settings::default()
    };
    let mut found = Vec::new();
    for params in [&earth, &slow] {
        let world = crate::generate_through_crust(params, &settings, 1).expect("a partial world");
        let heights = &world.field(SURFACE_HEIGHT).expect("heights").values;
        let temperature = monthly_temperature(params, &world.grid, heights, world.sea_level_m);
        let circulation = monthly_circulation(params, &world.grid, &temperature);
        let u = annual(&circulation.wind_east_m_s);
        let p = annual(&circulation.pressure_pa);
        // The latitude of the highest 5° band of the annual pressure, in
        // each hemisphere.
        let crest = |south: bool| {
            bands(0.0, 90.0, south)
                .into_iter()
                .map(|(lo, hi)| (band_mean(&world.grid, &p, lo, hi), 0.5 * (lo + hi)))
                .fold((f64::MIN, 0.0), |a, b| if b.0 > a.0 { b } else { a })
                .1
        };
        let (north, south) = (crest(false), crest(true));
        found.push((world, circulation, u, north, south));
    }
    let (earth_world, earth_c, earth_u, earth_north, earth_south) = &found[0];
    let (slow_world, slow_c, slow_u, slow_north, slow_south) = &found[1];
    println!(
        "pressure crest: Earth {earth_north}° and {earth_south}°, slow {slow_north}° and {slow_south}°"
    );
    assert_eq!(earth_c.cells.per_hemisphere(), 3);
    assert_same(earth_c.cells.hadley_edge_rad(), PI / 6.0);
    assert_eq!(slow_c.cells.per_hemisphere(), 1);
    assert_same(slow_c.cells.hadley_edge_rad(), FRAC_PI_2);
    assert!((25.0..=35.0).contains(earth_north) && (-35.0..=-25.0).contains(earth_south));
    assert!(*slow_north >= 80.0 && *slow_south <= -80.0);
    for south in [false, true] {
        for (lo, hi) in bands(35.0, 55.0, south) {
            let mean = band_mean(&earth_world.grid, earth_u, lo, hi);
            assert!(mean > 1.0, "Earth {lo}..{hi}: {mean}");
        }
        for (lo, hi) in bands(5.0, 85.0, south) {
            let mean = band_mean(&slow_world.grid, slow_u, lo, hi);
            println!("slow annual u {lo}..{hi}: {mean:.3} m/s");
            assert!(mean < 0.1, "slow {lo}..{hi}: {mean}");
        }
    }
}

// ---------------------------------------------------------------------------
// Extremes and inputs.

#[test]
fn extreme_temperatures_stay_finite() {
    // Monthly temperatures from 95 K to 11,600 K, the range the energy
    // balance reaches at combined corners of the v1 range (ticket M4-02),
    // on planets at the corners of the circulation's inputs.
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let mut rng = Rng::for_stream(5, "test/extremes");
    let months: [Vec<f64>; 4] = [
        vec![95.0; n],
        grid.positions()
            .iter()
            .map(|p| if p.z > 0.0 { 11_600.0 } else { 95.0 })
            .collect(),
        (0..n).map(|_| rng.range_f64(95.0, 11_600.0)).collect(),
        grid.positions()
            .iter()
            .map(|p| 95.0 + 11_505.0 * p.x * p.x)
            .collect(),
    ];
    let earth = PlanetParams::earth();
    let mut planets = Vec::new();
    for period in [28_800.0, 864_000.0] {
        for pressure in [1e4, 1e6] {
            for (radius, gravity) in [(1.5e6, 1.5), (1.3e7, 40.0), (6_371_000.0, 9.806_65)] {
                planets.push(PlanetParams {
                    rotation_period_s: period,
                    surface_pressure_pa: pressure,
                    radius_m: radius,
                    surface_gravity_m_s2: gravity,
                    ..earth.clone()
                });
            }
        }
    }
    for planet in &planets {
        let model = CirculationModel::new(&CirculationParams::for_planet(planet), &grid);
        for t in &months {
            let month = model.month(t);
            assert!(month.pressure_pa.iter().all(|p| p.is_finite() && *p > 0.0));
            assert!(
                month
                    .wind_east_m_s
                    .iter()
                    .chain(&month.wind_north_m_s)
                    .all(|w| w.is_finite())
            );
            assert!(month.thermal_equator_rad.abs() <= THERMAL_EQUATOR_CAP_RAD);
        }
    }
}

#[test]
fn the_bound_is_the_critical_temperature_of_water() {
    // Ticket M4-26: `T_c` of water, 647.096 K (W. Wagner & A. Pruß 2002,
    // "The IAPWS formulation 1995 for the thermodynamic properties of
    // ordinary water substance for general and scientific use", J. Phys.
    // Chem. Ref. Data 31, 387–535: the critical point, 647.096 K,
    // 22.064 MPa, 322 kg/m³).
    assert_same(MAX_SEA_LEVEL_TEMPERATURE_K, 647.096);
}

/// `t` with every temperature above 647.096 K, the critical temperature
/// of water, replaced by it: the test's own bound.
fn bounded_by_hand(t: &[f64]) -> Vec<f64> {
    t.iter()
        .map(|&x| if x > 647.096 { 647.096 } else { x })
        .collect()
}

/// Asserts that two months are the same circulation, bit for bit.
fn assert_same_month(a: &CirculationMonth, b: &CirculationMonth, what: &str) {
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
    assert_eq!(
        bits(&a.pressure_pa),
        bits(&b.pressure_pa),
        "{what}: pressure"
    );
    assert_eq!(
        bits(&a.wind_east_m_s),
        bits(&b.wind_east_m_s),
        "{what}: wind east"
    );
    assert_eq!(
        bits(&a.wind_north_m_s),
        bits(&b.wind_north_m_s),
        "{what}: wind north"
    );
    assert_same(a.thermal_equator_rad, b.thermal_equator_rad);
}

#[test]
fn the_circulation_bounds_its_temperatures() {
    // Ticket M4-26. The circulation takes the sea-level temperatures
    // bounded above at the critical temperature of water: a month with
    // cells beyond it is the circulation of the month bounded by hand, bit
    // for bit, for the planet whose months reach 14,000 K (orbit planet 0 of
    // the bounds tests: 8-hour days, 0.1 bar) and for Earth's parameters,
    // on the 2,000 cells of `extreme_temperatures_stay_finite`; a month
    // below it is its own (the existing golden fingerprints, Earth's).
    let grid = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let n = grid.len();
    let mut rng = Rng::for_stream(7, "test/bound");
    let months: [Vec<f64>; 3] = [
        // A month 3 of orbit planet 0: 485 K to 14,000 K.
        grid.positions()
            .iter()
            .map(|p| 485.0 + 13_515.0 * p.x * p.x)
            .collect(),
        (0..n).map(|_| rng.range_f64(150.0, 14_000.0)).collect(),
        // Earth-like but for a hot patch of a few cells.
        grid.positions()
            .iter()
            .map(|p| {
                let t = 300.0 - 30.0 * p.z * p.z;
                if p.x > 0.95 { 3_000.0 } else { t }
            })
            .collect(),
    ];
    let hottest = PlanetParams {
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        surface_pressure_pa: PlanetParams::MIN_SURFACE_PRESSURE_PA,
        ..PlanetParams::earth()
    };
    for planet in [hottest, PlanetParams::earth()] {
        let model = CirculationModel::new(&CirculationParams::for_planet(&planet), &grid);
        for (k, t) in months.iter().enumerate() {
            let above = t.iter().filter(|&&x| x > 647.096).count();
            assert!(above > 0 && above < n, "month {k}: {above} cells above");
            assert_same_month(
                &model.month(t),
                &model.month(&bounded_by_hand(t)),
                &format!("month {k}"),
            );
        }
    }
}

#[test]
fn a_month_beyond_the_bound_has_the_belts_winds() {
    // Ticket M4-26. A month whose every cell is above the critical
    // temperature of water (700 K to 14,000 K, not zonal) is the uniform
    // month at 647.096 K, bit for bit, which has no thermal anomaly: its
    // winds are the closed form of the belts at that temperature
    // (`check_belt_winds`, the thermal equator at the equator).
    let grid = grid_10k();
    let hot: Vec<f64> = grid
        .positions()
        .iter()
        .map(|p| 700.0 + 13_300.0 * p.x * p.x)
        .collect();
    let uniform = vec![647.096; grid.len()];
    let model = CirculationModel::new(&balance_only(), grid);
    let belts = check_belt_winds(grid, &uniform, 0.0);
    assert_same_month(&model.month(&hot), &belts, "beyond the bound");
}

#[test]
#[should_panic(expected = "one temperature per cell")]
fn month_needs_one_temperature_per_cell() {
    let grid = SphereGrid::octahedron();
    CirculationModel::new(&CirculationParams::earth(), &grid).month(&[288.0; 5]);
}

#[test]
#[should_panic(expected = "finite positive temperatures")]
fn month_needs_positive_temperatures() {
    let grid = SphereGrid::octahedron();
    CirculationModel::new(&CirculationParams::earth(), &grid)
        .month(&[288.0, 288.0, 0.0, 288.0, 288.0, 288.0]);
}

#[test]
#[should_panic(expected = "finite positive temperatures")]
fn month_needs_finite_temperatures() {
    let grid = SphereGrid::octahedron();
    CirculationModel::new(&CirculationParams::earth(), &grid).month(&[
        288.0,
        288.0,
        f64::NAN,
        288.0,
        288.0,
        288.0,
    ]);
}

#[test]
#[should_panic(expected = "within a factor of 1,000")]
fn month_needs_temperatures_within_a_factor_of_1000() {
    let grid = SphereGrid::octahedron();
    CirculationModel::new(&CirculationParams::earth(), &grid)
        .month(&[288.0, 288.0, 0.2, 288.0, 288.0, 288.0]);
}

#[test]
#[should_panic(expected = "finite positive parameters")]
fn the_model_needs_positive_friction() {
    let params = CirculationParams {
        friction_rate_per_s: 0.0,
        ..CirculationParams::earth()
    };
    CirculationModel::new(&params, &SphereGrid::octahedron());
}

#[test]
#[should_panic(expected = "finite positive parameters")]
fn the_model_needs_a_non_negative_smoothing_length() {
    let params = CirculationParams {
        smoothing_length_m: -1.0,
        ..CirculationParams::earth()
    };
    CirculationModel::new(&params, &SphereGrid::octahedron());
}

// ---------------------------------------------------------------------------
// Smoothing (ticket M4-17).

/// The 40,000-cell grid of seed 1, built once.
fn grid_40k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(40_000, 1).expect("grid"))
}

#[test]
fn the_smoothing_damps_harmonics_as_the_helmholtz_filter() {
    // `(a + (ℓ/R)² L) x̃ = a x` is the screened Poisson equation
    // `x̃ − (ℓ/R)² ∇² x̃ = x` on the unit sphere, whose Laplacian has the
    // spherical harmonics of degree `l` as eigenfunctions with eigenvalue
    // `−l(l + 1)`: a harmonic comes back multiplied by
    // `1 / (1 + (ℓ/R)² l(l + 1))`. Earth, ℓ = 1,000 km: (ℓ/R)² =
    // (1/6.371)² = 0.024 637, so by hand 1/(1 + 0.024 637 × 6) = 0.871 21
    // for degree 2, 1/(1 + 0.024 637 × 110) = 0.269 54 for degree 10 and
    // 1/(1 + 0.024 637 × 420) = 0.088 13 for degree 20; the sectoral
    // harmonic Re((x + iy)¹⁰) of degree 10 likewise 0.269 54. The ratio is
    // measured as the projection `Σ a x̃ x / Σ a x²` on 40,000 cells, where
    // the finite-volume Laplacian is first-order accurate (ticket M3-04).
    let grid = grid_40k();
    let params = CirculationParams::earth();
    let model = CirculationModel::new(&params, grid);
    let c = (1.0e6 / 6.371e6) * (1.0e6 / 6.371e6);
    let sectoral = |p: &kuniumi_math::Vec3| {
        // Re((x + iy)^10) by the binomial expansion of its real part.
        let (x, y) = (p.x, p.y);
        let (x2, y2) = (x * x, y * y);
        x2.powi(5) - 45.0 * x2.powi(4) * y2 + 210.0 * x2.powi(3) * y2 * y2
            - 210.0 * x2 * x2 * y2.powi(3)
            + 45.0 * x2 * y2.powi(4)
            - y2.powi(5)
    };
    let cases: [(&str, f64, Vec<f64>); 4] = [
        (
            "P_2",
            2.0,
            grid.positions().iter().map(|p| legendre(2, p.z)).collect(),
        ),
        (
            "P_10",
            10.0,
            grid.positions().iter().map(|p| legendre(10, p.z)).collect(),
        ),
        (
            "P_20",
            20.0,
            grid.positions().iter().map(|p| legendre(20, p.z)).collect(),
        ),
        (
            "Y_10,10",
            10.0,
            grid.positions().iter().map(sectoral).collect(),
        ),
    ];
    for (name, l, field) in cases {
        let smoothed = model.smoothed(&field);
        let (mut projection, mut norm) = (0.0, 0.0);
        for (i, (&x, &y)) in field.iter().zip(&smoothed).enumerate() {
            let a = grid.area_sr(i as u32);
            projection += a * x * y;
            norm += a * x * x;
        }
        let ratio = projection / norm;
        let expected = 1.0 / (1.0 + c * l * (l + 1.0));
        println!("{name}: damped to {ratio:.5} against {expected:.5}");
        assert_near(ratio, expected, 0.02 * expected, name);
    }
}

#[test]
fn the_smoothing_keeps_the_mean_and_the_constants() {
    // The columns of the Laplacian sum to zero, so `Σ a x̃ = Σ a x` up to
    // the solver's residual (10⁻¹⁰ of the right-hand side); a constant
    // solves the system exactly and comes back bit for bit.
    let grid = grid_10k();
    let model = CirculationModel::new(&CirculationParams::earth(), grid);
    let mut rng = Rng::for_stream(7, "test/smoothing");
    let noisy: Vec<f64> = (0..grid.len())
        .map(|_| 1.0 + rng.range_f64(-1.0, 1.0))
        .collect();
    let smoothed = model.smoothed(&noisy);
    let (before, after) = (global_mean(grid, &noisy), global_mean(grid, &smoothed));
    println!("mean {before} → {after}");
    assert_near(after, before, 1e-9 * before, "mean");
    // Noise of the cell scale is nearly gone.
    let spread = |v: &[f64], m: f64| {
        (global_mean(
            grid,
            &v.iter().map(|x| (x - m) * (x - m)).collect::<Vec<_>>(),
        ))
        .sqrt()
    };
    assert!(spread(&smoothed, after) < 0.1 * spread(&noisy, before));
    let constant = vec![0.25; grid.len()];
    for (x, y) in constant.iter().zip(model.smoothed(&constant)) {
        assert_same(y, *x);
    }
}

#[test]
fn a_zero_length_skips_the_smoothing() {
    // With ℓ = 0 the model skips the smoothing: the circulation of ticket
    // M4-03 (as of ticket M4-15), whose golden fingerprint it kept, but
    // with the thermal equator of ticket M4-21 (the warm centre); without
    // the equatorial easterly of ticket M4-41, which `for_planet` has since
    // ticket M4-52.
    let run = earth_10k();
    let params = CirculationParams {
        smoothing_length_m: 0.0,
        ..balance_only()
    };
    let c = CirculationModel::new(&params, &run.world.grid).monthly(&run.temperature.sea_level_k);
    let fingerprint = circulation_fingerprint(&c);
    println!("fingerprint {fingerprint:#018X}");
    assert_eq!(fingerprint, UNSMOOTHED_GOLDEN_FINGERPRINT);
}

/// FNV-1a over the bits of the twelve monthly pressures, then the twelve
/// eastward and the twelve northward winds, then the twelve thermal
/// equators of `c` (f64, little-endian, cells in index order).
fn circulation_fingerprint(c: &Circulation) -> u64 {
    let bytes: Vec<u8> = c
        .pressure_pa
        .iter()
        .chain(&c.wind_east_m_s)
        .chain(&c.wind_north_m_s)
        .flat_map(|m| m.iter().flat_map(|v| v.to_bits().to_le_bytes()))
        .chain(
            c.thermal_equator_rad
                .iter()
                .flat_map(|v| v.to_bits().to_le_bytes()),
        )
        .collect();
    fnv1a64(&bytes)
}

/// The fingerprint of `a_zero_length_skips_the_smoothing`: that of
/// `golden_fingerprint_of_earth_circulation` before ticket M4-17
/// (0xA63E_8ED9_C397_F5B8) until the thermal equator became the warm centre;
/// recorded again by ticket M4-21 after the other tests passed and the maps
/// of out/M4-21 were viewed, by ticket M4-10 (the zenith angle law of
/// the albedo, world-breaking) after the other tests passed and the images
/// of out/M4-10 were viewed, and by ticket M4-24 (the balance step's
/// sunlight at the sub-steps' mean temperatures, world-breaking; was
/// 0x0812_F5E2_4A6D_4F1C) after the other tests passed and the images of
/// out/M4-24 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0x5BCE_AC57_B859_C399) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0xB25F_4E51_2224_BAC0) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0xC899_A70F_CBCD_3C57) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0x1F8F_0B47_1680_A7E6) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// was 0x24AF_CF08_925F_F642) after the other tests passed and the images of out/M4-31 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0x13F6_7EA8_FF26_ACFC) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance;
/// world-breaking; was 0x8CC1_8038_4296_2315) after the other tests passed and the
/// images of out/M4-34 were viewed.
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x7AA0_8692_111C_7FF1) after the other tests
/// passed and the maps of out/M4-51 were viewed.
const UNSMOOTHED_GOLDEN_FINGERPRINT: u64 = 0xE0E2_1E03_C58D_9DE4;

// ---------------------------------------------------------------------------
// The equatorial easterly (ticket M4-41).

#[test]
fn the_equatorial_easterly_s_width() {
    // `L = min(φ_H, π/2) / 6`: Earth 5°, an 8-hour day 30°/√3 / 6 = 2.89°,
    // a 240-hour day (its cell to the pole) 15°; in `for_planet` since
    // ticket M4-52 (off before), so that `with_equatorial_easterly` leaves
    // its parameters as they are.
    let earth = CirculationParams::earth();
    assert_near(
        earth.equatorial_easterly_width_rad,
        5.0 * DEG,
        1e-15,
        "Earth",
    );
    assert_eq!(earth.with_equatorial_easterly(), earth);
    assert_eq!(balance_only().with_equatorial_easterly(), earth);
    let fast = CirculationParams::for_planet(&PlanetParams {
        rotation_period_s: PlanetParams::MIN_ROTATION_PERIOD_S,
        ..PlanetParams::earth()
    });
    let fast_width = 30.0 * DEG / (EARTH_DAY_S / PlanetParams::MIN_ROTATION_PERIOD_S).sqrt() / 6.0;
    assert_near(
        fast.equatorial_easterly_width_rad,
        fast_width,
        1e-15,
        "8 hours",
    );
    let slow = CirculationParams::for_planet(&PlanetParams {
        rotation_period_s: PlanetParams::MAX_ROTATION_PERIOD_S,
        ..PlanetParams::earth()
    });
    assert!(slow.hadley_edge_rad > FRAC_PI_2);
    assert_near(
        slow.equatorial_easterly_width_rad,
        15.0 * DEG,
        1e-15,
        "240 hours",
    );
}

/// The strongest zonal-mean trades of the two hemispheres within the Hadley
/// cell (edge `hadley_rad`), averaged and at most 0, of the zonal winds
/// `east` of `grid`: the documented rule, with the bands of the grid's mean
/// spacing (an independent implementation for the test).
fn trades_of(grid: &SphereGrid, east: &[f64], hadley_rad: f64) -> f64 {
    let bands = (PI / (4.0 * PI / grid.len() as f64).sqrt()).floor() as usize;
    let height = PI / bands as f64;
    let mut sums = vec![(0.0, 0.0); bands];
    for (i, u) in east.iter().enumerate() {
        let lat = latitude_rad(grid, i);
        let k = (((lat + FRAC_PI_2) / height) as usize).min(bands - 1);
        sums[k].0 += grid.area_sr(i as u32);
        sums[k].1 += grid.area_sr(i as u32) * u;
    }
    let (mut north, mut south) = (f64::INFINITY, f64::INFINITY);
    for (k, (area, sum)) in sums.iter().enumerate() {
        let centre = -FRAC_PI_2 + (k as f64 + 0.5) * height;
        if *area > 0.0 {
            if (0.0..=hadley_rad).contains(&centre) {
                north = north.min(sum / area);
            }
            if (-hadley_rad..=0.0).contains(&centre) {
                south = south.min(sum / area);
            }
        }
    }
    (0.5 * (north + south)).min(0.0)
}

#[test]
fn the_equatorial_easterly_carries_the_trades() {
    // Module documentation, "The equatorial easterly": on the 10,000-cell
    // Earth's energy balance (each month), the easterly adds to every cell's
    // zonal wind `U_t exp(−φ²/(2 L²))`, `U_t` the mean of the hemispheres'
    // strongest zonal-mean trades of the balance's own winds (the rule in
    // `trades_of`), and changes neither the pressure nor the meridional
    // wind; Earth's trades are a few m/s (the ticket's prototype: about
    // −2.6 m/s in the coupled state's annual mean).
    let run = earth_10k();
    let grid = &run.world.grid;
    let params = balance_only();
    let with = CirculationParams::earth();
    let (plain, easterly) = (
        CirculationModel::new(&params, grid),
        CirculationModel::new(&with, grid),
    );
    let width = with.equatorial_easterly_width_rad;
    for (k, month) in run.temperature.sea_level_k.iter().enumerate() {
        let a = plain.month(month);
        let b = easterly.month(month);
        assert_eq!(a.pressure_pa, b.pressure_pa);
        assert_eq!(a.wind_north_m_s, b.wind_north_m_s);
        assert_same(a.thermal_equator_rad, b.thermal_equator_rad);
        let trades = trades_of(grid, &a.wind_east_m_s, params.hadley_edge_rad);
        println!("month {}: U_t {trades:+.3} m/s", k + 1);
        assert!((-5.0..=-1.0).contains(&trades), "{trades}");
        for i in 0..grid.len() {
            let x = latitude_rad(grid, i) / width;
            let added = trades * (-0.5 * x * x).exp();
            assert_near(
                b.wind_east_m_s[i] - a.wind_east_m_s[i],
                added,
                1e-12,
                "the added easterly",
            );
        }
    }
}

#[test]
fn the_equatorial_easterly_is_at_least_a_grid_spacing_wide() {
    // Ticket M4-53: the band's half-width is `max(L, Δ)`, `Δ = √(4π/n)` the
    // grid's mean spacing, so that a coarse grid resolves it. On the 1,000
    // cells of the bounds tests `Δ` = 6.4228° (Python:
    // math.degrees(math.sqrt(4 * math.pi / 1000))), wider than Earth's
    // `L` = 5°: the easterly adds `U_t exp(−φ²/(2Δ²))` to each cell's zonal
    // wind (`U_t` the rule of `trades_of`), here under a zonal climate of
    // 300 − 40 sin²φ K with a 4 K wave in longitude; on 10,000 cells (`Δ` =
    // 2.03°) the band is `L` wide (`the_equatorial_easterly_carries_the_trades`);
    // without the easterly (`L` = 0) nothing is added.
    let grid = SphereGrid::fibonacci(1_000, 1).expect("grid");
    let n = grid.len();
    let spacing = (4.0 * PI / n as f64).sqrt();
    assert_near(spacing / DEG, 6.422_847, 1e-6, "the spacing");
    let with = CirculationParams::earth();
    assert!(with.equatorial_easterly_width_rad < spacing);
    let month: Vec<f64> = (0..n)
        .map(|i| {
            let p = grid.position(i as u32);
            let (lat, lon) = coords::lat_lon(p);
            300.0 - 40.0 * lat.sin() * lat.sin() + 4.0 * lon.cos()
        })
        .collect();
    let a = CirculationModel::new(&balance_only(), &grid).month(&month);
    let b = CirculationModel::new(&with, &grid).month(&month);
    assert_eq!(a.pressure_pa, b.pressure_pa);
    assert_eq!(a.wind_north_m_s, b.wind_north_m_s);
    let trades = trades_of(&grid, &a.wind_east_m_s, with.hadley_edge_rad);
    println!("1,000 cells: U_t {trades:+.3} m/s");
    assert!(trades < -1.0, "{trades}");
    let (mut worst, mut beyond) = (0.0_f64, 0.0_f64);
    for i in 0..n {
        let lat = latitude_rad(&grid, i);
        let x = lat / spacing;
        let added = trades * (-0.5 * x * x).exp();
        let actual = b.wind_east_m_s[i] - a.wind_east_m_s[i];
        worst = worst.max((actual - added).abs());
        // What the band of `L` alone would add, where the two differ most.
        let narrow = lat / with.equatorial_easterly_width_rad;
        beyond = beyond.max((added - trades * (-0.5 * narrow * narrow).exp()).abs());
    }
    println!(
        "the added easterly within {worst:e} m/s; the band of L alone off by up to {beyond:.3} m/s"
    );
    assert!(worst <= 1e-12, "{worst}");
    assert!(beyond > 0.1 * trades.abs(), "{beyond}");
}

#[test]
#[should_panic(expected = "finite positive parameters")]
fn the_model_needs_a_non_negative_easterly_width() {
    let params = CirculationParams {
        equatorial_easterly_width_rad: -1.0,
        ..CirculationParams::earth()
    };
    CirculationModel::new(&params, &SphereGrid::octahedron());
}

// ---------------------------------------------------------------------------
// Golden fingerprint.

#[test]
fn golden_fingerprint_of_earth_circulation() {
    // Earth's world of seed 1 on 10,000 cells through the Crust stage, its
    // periodic temperatures (ticket M4-02) and their circulation: FNV-1a
    // over the bits of the twelve monthly pressures, then the twelve
    // eastward and the twelve northward winds, then the twelve thermal
    // equators (f64, little-endian, cells in index order). A change means
    // that the same world has a different circulation. Recorded after the
    // other tests passed and the images of out/M4-03 were viewed (ticket
    // M4-03, Result); recorded again when the temperatures' solver became
    // the multigrid (ticket M4-09), when their periodic state came from
    // the balance step (ticket M4-15) and when the thermal anomaly was
    // smoothed over 1,000 km (ticket M4-17, after the other tests passed and
    // the images of out/M4-17 were viewed; the unsmoothed circulation kept
    // its value, `a_zero_length_skips_the_smoothing`), and when the thermal
    // equator became the warm centre (ticket M4-21, world-breaking, with the
    // unsmoothed circulation's, after the other tests passed and the maps of
    // out/M4-21 were viewed).
    let run = earth_10k();
    let c = monthly_circulation(&PlanetParams::earth(), &run.world.grid, &run.temperature);
    let fingerprint = circulation_fingerprint(&c);
    println!("fingerprint {fingerprint:#018X}");
    assert_eq!(fingerprint, GOLDEN_FINGERPRINT);
}

/// The fingerprint of `golden_fingerprint_of_earth_circulation`.
/// Recorded again in ticket M4-10 (the zenith angle law of the albedo,
/// world-breaking) after the other tests passed and the images of out/M4-10
/// were viewed, and in ticket M4-24 (the balance step's sunlight at the
/// sub-steps' mean temperatures, world-breaking; was 0xD7D2_9D99_F54A_59B3)
/// after the other tests passed and the images of out/M4-24 were viewed.
/// Recorded again in ticket M4-11 (sea ice in the energy balance and the sea
/// surface, with `A` and `D` fitted again, world-breaking; was
/// 0xC953_0269_3247_BAEA) after the other tests passed and the images of
/// out/M4-11 were viewed.
/// Recorded again in ticket M4-28 (the sea's ramp from its freezing point
/// and the winter inversion, with `A` and `D` fitted again; world-breaking;
/// was 0x49C7_1EBB_8B4A_CAE8) after the other tests passed and the images
/// of out/M4-28 were viewed.
/// Recorded again in ticket M4-29 (the extrapolation of the year's change
/// and the final extrapolation; world-breaking; was 0x38BF_AD31_7965_D049) after the
/// other tests passed and the images of out/M4-29 were viewed.
/// Recorded again in ticket M4-30 (the month's hierarchy under ice, the year
/// before's prediction of the sub-steps and the return inside BiCGSTAB:
/// Earth's fields move within the solvers' tolerance; world-breaking; was
/// 0xC38F_2BBE_C66C_6DDF) after the other tests passed and the images of out/M4-30 were
/// viewed.
/// Recorded again in ticket M4-31 (the balance step adds no sea ice by its
/// shift: Earth's fields move within the solvers' tolerance; world-breaking;
/// was 0xF784_E9AC_26E2_413C) after the other tests passed and the images of out/M4-31 were
/// viewed.
/// Recorded again in ticket M4-32 (the partial years of the frozen seas and
/// the final extrapolation's second try; world-breaking; was 0x27CD_D71D_FB60_2E2E) after
/// the other tests passed and the images of out/M4-32 were viewed.
/// Recorded again in ticket M4-34 (the partial years' slow mode and the
/// final extrapolation's second try above a ninth of the tolerance;
/// world-breaking; was 0x1DFA_06AC_3F02_0151) after the other tests passed and the
/// images of out/M4-34 were viewed.
/// Recorded again in ticket M4-52 (the equatorial easterly of ticket M4-41
/// in `CirculationParams::for_planet`; world-breaking; was
/// 0x4F64_D55F_84DD_A2CE) after the other tests passed and the maps of
/// out/M4-52 were viewed.
/// Recorded again in ticket M4-51 (the balance step's sunlight without the
/// land's snow feedback; world-breaking; was 0x1AC3_6403_AD93_3560) after the other tests
/// passed and the maps of out/M4-51 were viewed.
const GOLDEN_FINGERPRINT: u64 = 0x03A3_84A5_51C4_0B11;
