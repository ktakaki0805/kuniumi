//! Tests of the lateral mixing of the mixed layer (ticket M4-54).
//!
//! Reference values are closed forms worked out in the tests (the exchange
//! of an edge from the mixed layer's heat capacity, the diffusivity and the
//! Laplacian's weight, the masks of the water under ice, the ocean's heat
//! convergence) and conservation identities (the heat of a basin under the
//! mixing alone, the range of its temperatures). The criteria of the
//! ticket:
//!
//! - criterion 1: `the_mixing_s_parameters`,
//!   `the_exchange_is_the_mixed_layer_s_eddy_diffusion`,
//!   `the_mixing_conserves_heat_and_keeps_the_range`,
//!   `a_frozen_cell_mixes_at_its_freezing_point` and the frozen sub-steps
//!   with the mixing (`sea_surface::tests`, `sea_surface::two_layer::tests`).
#![allow(clippy::disallowed_methods)]

use core::f64::consts::PI;
use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_world::PlanetParams;

use super::super::*;
use crate::stages::climate::insolation::monthly_zenith_cosine;

/// One degree in radians.
const DEG: f64 = PI / 180.0;

/// The 1,000-cell grid of seed 1, built once.
fn grid_1k() -> &'static SphereGrid {
    static GRID: OnceLock<SphereGrid> = OnceLock::new();
    GRID.get_or_init(|| SphereGrid::fibonacci(1_000, 1).expect("grid"))
}

/// An ocean around a continent between 30° W and 30° E and 40° S and
/// 40° N.
fn ocean_of(grid: &SphereGrid) -> Vec<bool> {
    (0..grid.len())
        .map(|i| {
            let (lat, lon) = coords::lat_lon(grid.position(i as u32));
            !(lat.abs() < 40.0 * DEG && lon.abs() < 30.0 * DEG)
        })
        .collect()
}

/// Heights of a mask: −1,000 m in the ocean, +1,000 m on land (sea level 0).
fn heights_of(ocean: &[bool]) -> Vec<f64> {
    ocean
        .iter()
        .map(|&o| if o { -1_000.0 } else { 1_000.0 })
        .collect()
}

/// The sea surface over `ocean` on `grid` with the sea surface's parameters
/// `sea` (without the Ekman overturning), Earth's radius and year, no
/// currents and no upwelling, and the energy balance's parameters
/// `balance` (Earth's, or a planet without radiation or diffusion).
fn still_model(
    grid: &SphereGrid,
    ocean: &[bool],
    sea: &SeaSurfaceParams,
    balance: &EnergyBalanceParams,
) -> SeaSurfaceModel {
    let earth = PlanetParams::earth();
    let energy = EnergyBalance::new(
        balance,
        grid,
        &heights_of(ocean),
        0.0,
        earth.orbital_period_s,
        &monthly_zenith_cosine(&earth, grid),
    );
    let entries: usize = (0..grid.len())
        .map(|i| grid.neighbors(i as u32).len())
        .sum();
    SeaSurfaceModel::new(
        energy,
        sea,
        grid,
        earth.radius_m,
        &vec![0.0; entries],
        core::array::from_fn(|_| vec![0.0; grid.len()]),
    )
}

/// A planet without radiation or diffusion (`A = B = D = 0`).
fn silent() -> EnergyBalanceParams {
    EnergyBalanceParams {
        olr_at_freezing_w_m2: 0.0,
        olr_slope_w_m2_k: 0.0,
        diffusion_w_m2_k: 0.0,
        ..EnergyBalanceParams::earth()
    }
}

/// The Climate stage's sea surface without the Ekman overturning and the
/// thermocline (which [`SeaSurfaceModel::new`] does not take), with its
/// lateral mixing: the two layers.
fn two_layers() -> SeaSurfaceParams {
    SeaSurfaceParams {
        ekman_overturning: false,
        thermocline: false,
        ..SeaSurfaceParams::earth()
    }
}

/// The single layer with the Climate stage's lateral mixing.
fn one_layer() -> SeaSurfaceParams {
    SeaSurfaceParams {
        lateral_mixing_m2_s: SeaSurfaceParams::LATERAL_MIXING_M2_S,
        ..SeaSurfaceParams::single_layer()
    }
}

/// The CSR entry of the edge from `j` back to `i`.
fn reverse_entry(model: &SeaSurfaceModel, i: usize, j: usize) -> usize {
    (model.offsets[j] as usize..model.offsets[j + 1] as usize)
        .find(|&k| model.neighbors[k] as usize == i)
        .expect("the grid's neighbours are symmetric")
}

#[test]
fn the_mixing_s_parameters() {
    // The Climate stage's `K_h` = 3,000 m²/s, the same on every grid (the
    // mixing of the grid that ticket M4-54 measured, `K_h n₀/n` below
    // 10,000 cells, was not taken: the owner's decision); the single layer
    // of tickets M4-05 to M4-34 has none; a diffusivity is finite and at
    // least 0.
    let p = SeaSurfaceParams::earth();
    assert_eq!(p.lateral_mixing_m2_s.to_bits(), 3_000.0_f64.to_bits());
    let single = SeaSurfaceParams::single_layer();
    assert_eq!(single.lateral_mixing_m2_s.to_bits(), 0.0_f64.to_bits());
    for bad in [-1.0, f64::NAN, f64::INFINITY] {
        let params = SeaSurfaceParams {
            lateral_mixing_m2_s: bad,
            ..p
        };
        assert!(!params.is_valid(), "{bad}");
    }
}

#[test]
#[should_panic(expected = "the sea surface needs")]
fn the_model_needs_a_finite_mixing() {
    let g = grid_1k();
    let ocean = ocean_of(g);
    let params = SeaSurfaceParams {
        lateral_mixing_m2_s: -1.0,
        ..two_layers()
    };
    still_model(g, &ocean, &params, &silent());
}

#[test]
fn the_exchange_is_the_mixed_layer_s_eddy_diffusion() {
    // The heat the mixed layer exchanges across the Voronoi edge of two
    // ocean cells, `C_ml K ℓ_ij / d_ij (θ_j − θ_i)` (W), in the rows' units
    // (W/K over R²) `e_ij = C_ml K w_ij / R²` per kelvin: `C_ml = ρ_w c_w
    // H_ml` = 1025 × 3990 × 75 = 306,731,250 J m⁻² K⁻¹ (the energy balance's
    // ocean heat capacity less its column of air, within rounding), `K_h` =
    // 3,000 m²/s on every grid (on these 1,000 cells and on 2,000),
    // `w_ij = ℓ_ij / d_ij` the energy balance's Laplacian, `R` Earth's
    // radius; 0 across a coast. The exchange is the same from both sides,
    // bit for bit, and the model without the mixing has none.
    let g = grid_1k();
    let n = g.len();
    let ocean = ocean_of(g);
    let model = still_model(g, &ocean, &two_layers(), &EnergyBalanceParams::earth());
    let p = model.balance().params();
    let c_ml = 1025.0_f64 * 3990.0 * 75.0;
    assert_eq!(c_ml.to_bits(), 306_731_250.0_f64.to_bits());
    let from_balance = p.ocean_heat_capacity_j_m2_k - p.land_heat_capacity_j_m2_k;
    assert!(
        (from_balance - c_ml).abs() <= 1e-12 * c_ml,
        "{from_balance}"
    );
    let r = PlanetParams::earth().radius_m;
    let laplacian = model.balance().laplacian();
    assert_eq!(model.exchange.len(), model.neighbors.len());
    let (mut wet, mut coast) = (0, 0);
    for i in 0..n {
        let w = laplacian.weights(i as u32);
        for (s, k) in (model.offsets[i] as usize..model.offsets[i + 1] as usize).enumerate() {
            let j = model.neighbors[k] as usize;
            let e = model.exchange[k];
            if ocean[i] && ocean[j] {
                let expected = c_ml * 3_000.0 * w[s] / (r * r);
                assert!(
                    (e - expected).abs() <= 1e-14 * expected,
                    "{i}–{j}: {e} {expected}"
                );
                wet += 1;
            } else {
                assert_eq!(e.to_bits(), 0.0_f64.to_bits(), "{i}–{j}");
                coast += usize::from(ocean[i] || ocean[j]);
            }
            assert_eq!(
                e.to_bits(),
                model.exchange[reverse_entry(&model, i, j)].to_bits()
            );
        }
    }
    println!("{wet} wet entries, {coast} across a coast");
    assert!(wet > 4_000 && coast > 100);
    // The same diffusivity on a finer grid: each wet entry over its weight is
    // `C_ml K_h / R²` again.
    let g2 = SphereGrid::fibonacci(2_000, 1).expect("grid");
    let ocean2 = ocean_of(&g2);
    let finer = still_model(&g2, &ocean2, &two_layers(), &EnergyBalanceParams::earth());
    let laplacian2 = finer.balance().laplacian();
    let per_weight = c_ml * 3_000.0 / (r * r);
    let mut checked = 0;
    for i in 0..g2.len() {
        let w = laplacian2.weights(i as u32);
        for (s, k) in (finer.offsets[i] as usize..finer.offsets[i + 1] as usize).enumerate() {
            let e = finer.exchange[k];
            if e != 0.0 {
                assert!((e / w[s] - per_weight).abs() <= 1e-14 * per_weight);
                checked += 1;
            }
        }
    }
    assert!(checked > 8_000, "{checked}");
    let none = still_model(
        g,
        &ocean,
        &SeaSurfaceParams {
            lateral_mixing_m2_s: 0.0,
            ..two_layers()
        },
        &EnergyBalanceParams::earth(),
    );
    assert!(none.exchange.is_empty());
}

#[test]
fn the_mixing_conserves_heat_and_keeps_the_range() {
    // On a planet without radiation, diffusion, currents or upwelling, a
    // year of sub-steps under the mixing alone: with one layer the ocean's
    // heat Σ a C T and with two layers Σ a ((C − C_air) T_o + C_air T_a)
    // stay within 10⁻¹⁰ (the solver's tolerance), every node within the
    // start's range (the implicit exchange is monotone), land at its 280 K,
    // while the random sea (275–300 K, the air at its cell's) moves by
    // kelvins (on 1,000 cells of Earth's radius, 713 km apart, a cell's mixing
    // time `Δx²/K_h` at 3,000 m²/s is about 5.4 years, against each of its
    // about six neighbours); without the mixing it does not move.
    let g = grid_1k();
    let n = g.len();
    let ocean = ocean_of(g);
    let quiet = silent();
    let c_air = quiet.land_heat_capacity_j_m2_k;
    let areas: Vec<f64> = (0..n).map(|i| g.area_sr(i as u32)).collect();
    let mut rng = Rng::for_stream(1, "test/sea_surface/mixing/basin");
    let cells: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(275.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    for (name, with) in [("one layer", one_layer()), ("two layers", two_layers())] {
        let mut moved_by = [0.0; 2];
        for (m, sea) in [
            with,
            SeaSurfaceParams {
                lateral_mixing_m2_s: 0.0,
                ..with
            },
        ]
        .iter()
        .enumerate()
        {
            let model = still_model(g, &ocean, sea, &quiet);
            let capacity = model.balance().heat_capacity_j_m2_k().to_vec();
            let heat = |t: &[f64]| -> f64 {
                let mut h = 0.0;
                for i in 0..n {
                    if ocean[i] {
                        h += match model.air_node(i) {
                            Some(k) => areas[i] * ((capacity[i] - c_air) * t[i] + c_air * t[k]),
                            None => areas[i] * capacity[i] * t[i],
                        };
                    }
                }
                h
            };
            let mut state = model.state_of(&cells);
            let first = state.clone();
            let (lo, hi) = (0..n)
                .filter(|&i| ocean[i])
                .fold((f64::MAX, f64::MIN), |(a, b), i| {
                    (a.min(cells[i]), b.max(cells[i]))
                });
            let start = heat(&state);
            let dark = vec![0.0; n];
            let mut drift: f64 = 0.0;
            for month in 0..MONTHS {
                for _ in 0..energy_balance::SUBSTEPS_PER_MONTH {
                    let budget = model.substep(month, &mut state, &dark);
                    assert!(budget.solve.converged());
                    drift = drift.max((heat(&state) - start).abs() / start);
                    for (i, &sea) in ocean.iter().enumerate() {
                        let nodes = core::iter::once(i).chain(model.air_node(i));
                        for k in nodes {
                            if sea {
                                assert!(
                                    state[k] >= lo - 1e-9 && state[k] <= hi + 1e-9,
                                    "{name}: node {k}: {}",
                                    state[k]
                                );
                            } else {
                                assert!((state[k] - 280.0).abs() <= 1e-9);
                            }
                        }
                    }
                }
            }
            moved_by[m] = largest_difference_k(&first, &state);
            println!(
                "{name}, mixing {}: heat drift {drift:e}, largest change {:.3e} K",
                sea.lateral_mixing_m2_s, moved_by[m]
            );
            assert!(drift <= 1e-10, "{name}: {drift:e}");
        }
        assert!(moved_by[0] > 1.0, "{name}: {}", moved_by[0]);
        assert!(moved_by[1] < 1e-6, "{name}: {}", moved_by[1]);
    }
}

#[test]
fn a_frozen_cell_mixes_at_its_freezing_point() {
    // The water under full ice lies at `T_fz` (the parent module's "The
    // model", "Sea ice"), so the exchange of a frozen cell takes the masks of
    // the upwind advection: against the model without the mixing, the
    // operator of the single layer with the cells `frozen` gains `Σ_j e_ij`
    // on the diagonal of an open cell (none on a frozen cell's) and `−e_ij`
    // towards an open neighbour (none towards a frozen one), and the
    // right-hand side of `frozen_inflow` gains `−Σ_j e_ij T_fz` at a frozen
    // cell and `+e_ij T_fz` for each frozen neighbour of a cell: the heat
    // `e_ij (θ_j − θ_i)` with `θ = T_fz` under ice.
    let g = grid_1k();
    let n = g.len();
    let ocean = ocean_of(g);
    let with = still_model(g, &ocean, &one_layer(), &EnergyBalanceParams::earth());
    let without = still_model(
        g,
        &ocean,
        &SeaSurfaceParams::single_layer(),
        &EnergyBalanceParams::earth(),
    );
    let t_fz = with.params().freezing_temperature_k;
    let frozen: Vec<bool> = (0..n)
        .map(|i| ocean[i] && coords::lat_lon(g.position(i as u32)).0.abs() > 55.0 * DEG)
        .collect();
    let a = with.operator_with(0, &frozen, None);
    let b = without.operator_with(0, &frozen, None);
    let (mut edge, mut both) = (0, 0);
    for i in 0..n {
        let entries = with.offsets[i] as usize..with.offsets[i + 1] as usize;
        let (mut diagonal, mut inflow) = (0.0, 0.0);
        for k in entries.clone() {
            let j = with.neighbors[k] as usize;
            let e = with.exchange[k];
            if !frozen[i] {
                diagonal += e;
            } else {
                inflow -= e * t_fz;
            }
            if frozen[j] {
                inflow += e * t_fz;
            }
            let (ca, va) = a.row(i);
            let (cb, vb) = b.row(i);
            let at = |c: &[u32], v: &[f64]| {
                c.iter()
                    .position(|&x| x as usize == j)
                    .map_or(0.0, |p| v[p])
            };
            let off = at(ca, va) - at(cb, vb);
            let expected = if frozen[j] { 0.0 } else { -e };
            assert!(
                (off - expected).abs() <= 1e-12 * e.abs().max(1e-300),
                "{i}–{j}"
            );
            if e != 0.0 && frozen[i] != frozen[j] {
                edge += 1;
            }
            if e != 0.0 && frozen[i] && frozen[j] {
                both += 1;
            }
        }
        let gained = a.diagonal()[i] - b.diagonal()[i];
        assert!(
            (gained - diagonal).abs() <= 1e-12 * a.diagonal()[i],
            "{i}: {gained} {diagonal}"
        );
        let rhs = with.frozen_inflow(0, i, &frozen) - without.frozen_inflow(0, i, &frozen);
        assert!(
            (rhs - inflow).abs() <= 1e-12 * (inflow.abs() + 1.0),
            "{i}: {rhs} {inflow}"
        );
    }
    println!("{edge} exchanges across the ice edge, {both} under ice on both sides");
    assert!(edge > 20 && both > 20);
}

#[test]
fn the_ocean_s_heat_convergence_takes_the_mixing() {
    // Review of ticket M4-54: on a planet without currents or upwelling the
    // ocean's heat convergence of a cell (`SeaSurfaceModel::
    // ocean_heat_convergence_w`, W) is the lateral mixing's alone,
    // `R² Σ_j e_ij (θ_j − θ_i)` with the water temperatures `θ = max(T,
    // T_fz)` (by hand), 0 on land, and it sums to zero over the planet;
    // without the mixing it is 0 everywhere. A random sea of 265–300 K, some
    // of it under ice, the same in every month.
    let g = grid_1k();
    let n = g.len();
    let ocean = ocean_of(g);
    let model = still_model(g, &ocean, &two_layers(), &EnergyBalanceParams::earth());
    let t_fz = model.params().freezing_temperature_k;
    let r = PlanetParams::earth().radius_m;
    let mut rng = Rng::for_stream(1, "test/sea_surface/mixing/convergence");
    let cells: Vec<f64> = (0..n)
        .map(|i| {
            if ocean[i] {
                rng.range_f64(265.0, 300.0)
            } else {
                280.0
            }
        })
        .collect();
    let water = |t: f64| if t < t_fz { t_fz } else { t };
    let months: [Vec<f64>; MONTHS] = core::array::from_fn(|_| cells.clone());
    let convergence = model.ocean_heat_convergence_w(&months);
    let (mut sum, mut magnitude, mut iced) = (0.0, 0.0, 0);
    for i in 0..n {
        let mut expected = 0.0;
        for k in model.offsets[i] as usize..model.offsets[i + 1] as usize {
            let j = model.neighbors[k] as usize;
            expected += model.exchange[k] * (water(cells[j]) - water(cells[i])) * r * r;
        }
        let scale = expected.abs().max(1e6);
        assert!(
            (convergence[i] - expected).abs() <= 1e-9 * scale,
            "{i}: {} {expected}",
            convergence[i]
        );
        if !ocean[i] {
            assert_eq!(convergence[i].to_bits(), 0.0_f64.to_bits(), "land {i}");
        }
        sum += convergence[i];
        magnitude += convergence[i].abs();
        iced += usize::from(ocean[i] && cells[i] < t_fz);
    }
    println!("Σ {sum:e} W of Σ |·| {magnitude:e} W, {iced} cells under ice");
    assert!(magnitude > 1e12 && iced > 50);
    assert!(sum.abs() <= 1e-12 * magnitude);
    let none = still_model(
        g,
        &ocean,
        &SeaSurfaceParams {
            lateral_mixing_m2_s: 0.0,
            ..two_layers()
        },
        &EnergyBalanceParams::earth(),
    );
    assert!(
        none.ocean_heat_convergence_w(&months)
            .iter()
            .all(|&x| x == 0.0)
    );
}
