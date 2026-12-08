//! Tests of the shared scales of the climate fields' maps (ticket M4-18):
//!
//! - `the_months_of_a_quantity_share_one_scale` (the four families on a
//!   synthetic world, against a reference of the quantile's definition,
//!   and the maps written on their ranges);
//! - `area_quantile_by_hand`;
//! - `the_shared_scales_fall_back`;
//! - `world_map_colours_is_map_colours_of_each_field`.
#![allow(clippy::disallowed_methods)]

use kuniumi_sim::stages::climate::{
    CURRENT_EAST, CURRENT_NORTH, PRECIPITATION_ANNUAL, PRECIPITATION_MONTHS, TEMPERATURE_ANNUAL,
    TEMPERATURE_MONTHS, WIND_EAST, WIND_NORTH,
};
use kuniumi_world::World;

use super::tests::{decode_png, remove, scratch, world, world_with_relief};
use super::*;
use crate::colormap::{Colormap, NO_DATA, Range, diverging};
use crate::render;

/// The cell that keeps 280 K in every month of [`climate_world`].
const STEADY_CELL: usize = 0;

/// The cells of [`climate_world`] with the heavy tails: five cells of 10⁻⁵
/// m/s of rain in March (5 of the precipitation's 13,000 values, under its
/// 0.1 %), one cell of 40 m/s of east wind and one of 0.5 m/s of east
/// current (1 of their 2,000 values each, under 0.1 %).
const RAIN_TAIL_CELLS: core::ops::Range<usize> = 10..15;
const WIND_TAIL_CELL: usize = 7;
const CURRENT_TAIL_CELL: usize = 30;

/// [`world`] (1,000 cells, a quantity `height` and a class `zone`) with the
/// 30 climate fields in the Climate stage's order, by formula of the cell's
/// position `(x, y, z)` and the month `k` = 0 … 11, `s_k = (k − 5.5)/5.5`:
///
/// - `temperature_mNN`: `260 + 40 (1 − z²) + 15 z s_k` K, so each month has
///   its own range; [`STEADY_CELL`] 280 K in every month; the annual mean
///   the months' sum divided by 12;
/// - `precipitation_mNN`: `10⁻⁸ (1 + k/12) (1 + x)²` m/s where `x > −0.5`,
///   none elsewhere, and 10⁻⁵ m/s at [`RAIN_TAIL_CELLS`] in March; the
///   annual mean likewise;
/// - `wind_east` `8 z (1 − z²)` m/s, 40 m/s at [`WIND_TAIL_CELL`];
///   `wind_north` `3 x` m/s;
/// - `current_east` `0.02 y`, `current_north` `−0.01 x` m/s, both 0 where
///   `z > 0.8` (land), and `current_east` 0.5 m/s at [`CURRENT_TAIL_CELL`].
pub(super) fn climate_world() -> World {
    let mut world = world();
    let positions = world.grid.positions().to_vec();
    let shift = |k: usize| (k as f64 - 5.5) / 5.5;
    let temperatures: Vec<Vec<f64>> = (0..12)
        .map(|k| {
            positions
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if i == STEADY_CELL {
                        280.0
                    } else {
                        260.0 + 40.0 * (1.0 - p.z * p.z) + 15.0 * p.z * shift(k)
                    }
                })
                .collect()
        })
        .collect();
    let rain: Vec<Vec<f64>> = (0..12)
        .map(|k| {
            positions
                .iter()
                .enumerate()
                .map(|(i, p)| {
                    if k == 2 && RAIN_TAIL_CELLS.contains(&i) {
                        1e-5
                    } else if p.x > -0.5 {
                        1e-8 * (1.0 + k as f64 / 12.0) * (1.0 + p.x) * (1.0 + p.x)
                    } else {
                        0.0
                    }
                })
                .collect()
        })
        .collect();
    let annual = |months: &[Vec<f64>]| -> Vec<f64> {
        (0..positions.len())
            .map(|i| months.iter().map(|m| m[i]).sum::<f64>() / 12.0)
            .collect()
    };
    world
        .add_field(TEMPERATURE_ANNUAL, "K", annual(&temperatures))
        .unwrap();
    for (name, values) in TEMPERATURE_MONTHS.iter().zip(&temperatures) {
        world.add_field(name, "K", values.clone()).unwrap();
    }
    world
        .add_field(PRECIPITATION_ANNUAL, "m/s", annual(&rain))
        .unwrap();
    for (name, values) in PRECIPITATION_MONTHS.iter().zip(&rain) {
        world.add_field(name, "m/s", values.clone()).unwrap();
    }
    let by_cell = |f: &dyn Fn(usize, kuniumi_math::Vec3) -> f64| -> Vec<f64> {
        positions
            .iter()
            .enumerate()
            .map(|(i, &p)| f(i, p))
            .collect()
    };
    let wind_east = by_cell(&|i, p| {
        if i == WIND_TAIL_CELL {
            40.0
        } else {
            8.0 * p.z * (1.0 - p.z * p.z)
        }
    });
    let wind_north = by_cell(&|_, p| 3.0 * p.x);
    let current_east = by_cell(&|i, p| {
        if i == CURRENT_TAIL_CELL {
            0.5
        } else if p.z > 0.8 {
            0.0
        } else {
            0.02 * p.y
        }
    });
    let current_north = by_cell(&|_, p| if p.z > 0.8 { 0.0 } else { -0.01 * p.x });
    world.add_field(WIND_EAST, "m/s", wind_east).unwrap();
    world.add_field(WIND_NORTH, "m/s", wind_north).unwrap();
    world.add_field(CURRENT_EAST, "m/s", current_east).unwrap();
    world
        .add_field(CURRENT_NORTH, "m/s", current_north)
        .unwrap();
    world
}

/// The fields of a family, as named in the Climate stage.
fn family_names(family: &str) -> Vec<&'static str> {
    match family {
        "temperature" => [TEMPERATURE_ANNUAL]
            .into_iter()
            .chain(TEMPERATURE_MONTHS)
            .collect(),
        "precipitation" => [PRECIPITATION_ANNUAL]
            .into_iter()
            .chain(PRECIPITATION_MONTHS)
            .collect(),
        "wind" => vec![WIND_EAST, WIND_NORTH],
        "current" => vec![CURRENT_EAST, CURRENT_NORTH],
        _ => unreachable!(),
    }
}

/// The values of the fields `names` of `world` with the areas of their
/// cells, `|v|` if `magnitude`, finite values only.
fn pooled(world: &World, names: &[&str], magnitude: bool) -> Vec<(f64, f64)> {
    let mut pairs = Vec::new();
    for name in names {
        for (i, &v) in world.field(name).unwrap().values.iter().enumerate() {
            if v.is_finite() {
                let v = if magnitude { v.abs() } else { v };
                pairs.push((v, world.grid.area_sr(i as u32)));
            }
        }
    }
    pairs
}

/// Checks that `q` is the area-weighted quantile [`SHARED_SCALE_QUANTILE`]
/// of `pairs` by its definition, independently of a sort: `q` is one of
/// the values, the area of the values at most `q` reaches `p · A` and the
/// area of those below `q` does not (each sum over the pairs in their
/// order, with a margin far above the rounding of the sums).
fn assert_is_the_quantile(pairs: &[(f64, f64)], q: f64) {
    let p = SHARED_SCALE_QUANTILE;
    let total: f64 = pairs.iter().map(|&(_, a)| a).sum();
    let at_most: f64 = pairs
        .iter()
        .filter(|&&(v, _)| v <= q)
        .map(|&(_, a)| a)
        .sum();
    let below: f64 = pairs.iter().filter(|&&(v, _)| v < q).map(|&(_, a)| a).sum();
    assert!(
        pairs.iter().any(|&(v, _)| v.to_bits() == q.to_bits()),
        "{q} is not a value"
    );
    let margin = 1e-9 * total;
    assert!(
        at_most >= p * total + margin,
        "{at_most} of {total} at most {q}"
    );
    assert!(below < p * total - margin, "{below} of {total} below {q}");
}

#[test]
fn the_months_of_a_quantity_share_one_scale() {
    let world = climate_world();
    let field = |name: &str| world.field(name).unwrap();

    // Temperature: viridis over the smallest and largest of the 13 fields.
    let names = family_names("temperature");
    let all: Vec<f64> = names
        .iter()
        .flat_map(|n| field(n).values.iter().copied())
        .collect();
    let (t_lo, t_hi) = (
        all.iter().copied().fold(f64::INFINITY, f64::min),
        all.iter().copied().fold(f64::NEG_INFINITY, f64::max),
    );
    let temperature = (
        Colormap::Viridis,
        Range::Fixed {
            min: t_lo,
            max: t_hi,
        },
    );
    // Each month's own range is narrower than the family's.
    let january = Range::Auto.resolve(&field(TEMPERATURE_MONTHS[0]).values);
    let july = Range::Auto.resolve(&field(TEMPERATURE_MONTHS[6]).values);
    assert!(january != (t_lo, t_hi) && july != (t_lo, t_hi) && january != july);

    // Precipitation: the square root over the smallest value and the
    // quantile, which leaves out the five cells of the tail.
    let names_p = family_names("precipitation");
    let pairs = pooled(&world, &names_p, false);
    assert_eq!(pairs.len(), 13_000);
    let (
        Colormap::ViridisSqrt,
        Range::Fixed {
            min: p_lo,
            max: p_q,
        },
    ) = map_colours(field(PRECIPITATION_ANNUAL), &world, None)
    else {
        panic!("the precipitation's map");
    };
    assert_eq!(p_lo.to_bits(), 0.0f64.to_bits());
    assert_is_the_quantile(&pairs, p_q);
    assert!(p_q > 1e-8 && p_q < 1e-7, "{p_q}: below the tail of 1e-5");
    let precipitation = (
        Colormap::ViridisSqrt,
        Range::Fixed {
            min: p_lo,
            max: p_q,
        },
    );

    // Wind and currents: diverging around 0 over ± the quantile of |v|.
    let diverging_family = |family: &str, tail: f64| {
        let names = family_names(family);
        let pairs = pooled(&world, &names, true);
        assert_eq!(pairs.len(), 2_000);
        let (Colormap::Diverging { centre }, Range::Fixed { min, max }) =
            map_colours(field(names[0]), &world, None)
        else {
            panic!("the {family}'s map");
        };
        assert_eq!(centre.to_bits(), 0.0f64.to_bits());
        assert_eq!(min.to_bits(), (-max).to_bits());
        assert_is_the_quantile(&pairs, max);
        assert!(max < tail, "{family}: {max} below the tail of {tail}");
        (
            Colormap::Diverging { centre: 0.0 },
            Range::Fixed { min, max },
        )
    };
    let wind = diverging_family("wind", 40.0);
    let current = diverging_family("current", 0.5);
    assert!(
        matches!(wind.1, Range::Fixed { max, .. } if max > 2.5 && max < 3.1),
        "{wind:?}"
    );
    assert!(
        matches!(current.1, Range::Fixed { max, .. } if max > 0.015 && max < 0.021),
        "{current:?}"
    );

    // Every field of a family has the family's map and range.
    for (family, expected) in [
        ("temperature", temperature),
        ("precipitation", precipitation),
        ("wind", wind),
        ("current", current),
    ] {
        for name in family_names(family) {
            assert_eq!(map_colours(field(name), &world, None), expected, "{name}");
        }
    }

    // The maps written are drawn on them.
    let dir = scratch("shared-scales");
    write_maps_of_width(&dir, &world, 64).unwrap();
    for (name, (colormap, range)) in [
        (TEMPERATURE_MONTHS[0], temperature),
        (TEMPERATURE_MONTHS[6], temperature),
        (TEMPERATURE_ANNUAL, temperature),
        (PRECIPITATION_MONTHS[0], precipitation),
        (PRECIPITATION_MONTHS[6], precipitation),
        (WIND_NORTH, wind),
        (CURRENT_EAST, current),
    ] {
        let (width, height, pixels) = decode_png(&dir.join(format!("{name}.png")));
        assert_eq!((width, height), (64, 32));
        let reference = render::equirect(&world.grid, &field(name).values, colormap, range, 64);
        assert_eq!(pixels, reference, "{name}");
    }
    remove(&dir);

    // One temperature, one colour in every month: the steady cell's 280 K
    // has one colour in January and July, which their own ranges would
    // have drawn differently.
    let (map, range) = temperature;
    let colour_of = |name: &str, range: Range| map.colours(&field(name).values, range)[STEADY_CELL];
    let (jan, jul) = (TEMPERATURE_MONTHS[0], TEMPERATURE_MONTHS[6]);
    assert_eq!(colour_of(jan, range), colour_of(jul, range));
    assert_ne!(colour_of(jan, Range::Auto), colour_of(jul, Range::Auto));
}

#[test]
fn area_quantile_by_hand() {
    // Running sums over the sorted values 1, 2, 3, 5: 1, 998.5, 999.5,
    // 1,000; 0.999 of 1,000 is first reached at 3.
    let pairs = vec![(5.0, 0.5), (1.0, 1.0), (3.0, 1.0), (2.0, 997.5)];
    assert_eq!(area_quantile(pairs.clone(), 0.999), Some(3.0));
    assert_eq!(area_quantile(pairs.clone(), 0.998), Some(2.0));
    assert_eq!(area_quantile(pairs.clone(), 1.0), Some(5.0));
    assert_eq!(area_quantile(pairs, 0.0), Some(1.0));
    // Ties: the sorted values 1, 2, 2, 3 of equal areas, running sums 1, 2,
    // 3, 4.
    let ties = vec![(2.0, 1.0), (1.0, 1.0), (2.0, 1.0), (3.0, 1.0)];
    assert_eq!(area_quantile(ties.clone(), 0.5), Some(2.0));
    assert_eq!(area_quantile(ties.clone(), 0.75), Some(2.0));
    assert_eq!(area_quantile(ties.clone(), 0.76), Some(3.0));
    assert_eq!(area_quantile(ties, 1.0), Some(3.0));
    // Zeros of both signs are ordered as `total_cmp` orders them.
    let zeros = vec![(0.0, 1.0), (-0.0, 1.0)];
    let first = area_quantile(zeros, 0.5).unwrap();
    assert_eq!(first.to_bits(), (-0.0f64).to_bits());
    assert_eq!(area_quantile(Vec::new(), 0.999), None);
}

#[test]
fn the_shared_scales_fall_back() {
    let base = world();
    let n = base.grid.len();
    let with = |fields: &[(&str, Vec<f64>)]| -> World {
        let mut world = base.clone();
        for (name, values) in fields {
            world.add_field(name, "", values.clone()).unwrap();
        }
        world
    };
    let field_of = |world: &World, name: &str| world.field(name).unwrap().clone();

    // A family without a finite value: the field's own range, as any field.
    let world = with(&[
        (PRECIPITATION_ANNUAL, vec![f64::NAN; n]),
        (PRECIPITATION_MONTHS[0], vec![f64::INFINITY; n]),
    ]);
    for name in [PRECIPITATION_ANNUAL, PRECIPITATION_MONTHS[0]] {
        assert_eq!(
            map_colours(&field_of(&world, name), &world, None),
            (Colormap::ViridisSqrt, Range::Auto),
            "{name}"
        );
    }

    // Rain on one cell only, under 0.1 % of the area: the quantile is the
    // smallest value, so the range runs to the largest.
    let mut rain = vec![0.0; n];
    rain[3] = 2e-7;
    let world = with(&[(PRECIPITATION_ANNUAL, rain)]);
    assert_eq!(
        map_colours(&field_of(&world, PRECIPITATION_ANNUAL), &world, None),
        (
            Colormap::ViridisSqrt,
            Range::Fixed {
                min: 0.0,
                max: 2e-7
            }
        )
    );

    // Rain everywhere (a water world): the scale starts at the smallest
    // rain, not at 0.
    let everywhere: Vec<f64> = (0..n).map(|i| 1e-8 + 1e-10 * i as f64).collect();
    let world = with(&[(PRECIPITATION_ANNUAL, everywhere)]);
    let (map, range) = map_colours(&field_of(&world, PRECIPITATION_ANNUAL), &world, None);
    assert_eq!(map, Colormap::ViridisSqrt);
    let Range::Fixed { min, max } = range else {
        panic!("{range:?}");
    };
    assert_eq!(min.to_bits(), 1e-8f64.to_bits());
    let pairs = pooled(&world, &[PRECIPITATION_ANNUAL], false);
    assert_is_the_quantile(&pairs, max);
    assert!(max > min, "{max}");

    // Currents on one cell only, under 0.1 % of the area of the two
    // components: the quantile of |v| is 0, so the half-width is the
    // largest |v|.
    let mut east = vec![0.0; n];
    east[4] = 0.3;
    let world = with(&[(CURRENT_EAST, east), (CURRENT_NORTH, vec![0.0; n])]);
    assert_eq!(
        map_colours(&field_of(&world, CURRENT_NORTH), &world, None),
        (
            Colormap::Diverging { centre: 0.0 },
            Range::Fixed {
                min: -0.3,
                max: 0.3
            }
        )
    );

    // Calm: a zero half-width, every cell white.
    let world = with(&[(WIND_EAST, vec![0.0; n]), (WIND_NORTH, vec![0.0; n])]);
    let (map, range) = map_colours(&field_of(&world, WIND_NORTH), &world, None);
    assert_eq!(
        (map, range),
        (
            Colormap::Diverging { centre: 0.0 },
            Range::Fixed { min: 0.0, max: 0.0 }
        )
    );
    assert_eq!(
        map.colours(&field_of(&world, WIND_NORTH).values, range),
        vec![diverging(0.5); n]
    );

    // Currents all westward: the range is still symmetric around 0.
    let world = with(&[(CURRENT_EAST, vec![-0.25; n])]);
    let (map, range) = map_colours(&field_of(&world, CURRENT_EAST), &world, None);
    assert_eq!(
        range,
        Range::Fixed {
            min: -0.25,
            max: 0.25
        }
    );
    assert_eq!(map.colour(-0.25, -0.25, 0.25), diverging(0.0));

    // A world with January only: January's own range.
    let january: Vec<f64> = (0..n).map(|i| 250.0 + i as f64 / 10.0).collect();
    let world = with(&[(TEMPERATURE_MONTHS[0], january.clone())]);
    assert_eq!(
        map_colours(&field_of(&world, TEMPERATURE_MONTHS[0]), &world, None),
        (
            Colormap::Viridis,
            Range::Fixed {
                min: 250.0,
                max: 250.0 + (n - 1) as f64 / 10.0
            }
        )
    );

    // A class field takes the categorical palette whatever its name, and is
    // left out of its namesake's family; non-finite values are left out of
    // the range and drawn NO_DATA.
    let mut world = base.clone();
    world
        .add_class_field(TEMPERATURE_MONTHS[0], vec![1.0; n])
        .unwrap();
    let mut february = january.clone();
    february[5] = f64::NAN;
    february[6] = f64::NEG_INFINITY;
    world
        .add_field(TEMPERATURE_MONTHS[1], "K", february.clone())
        .unwrap();
    let mut march = vec![400.0; n];
    march[8] = f64::INFINITY;
    world.add_field(TEMPERATURE_MONTHS[2], "K", march).unwrap();
    assert_eq!(
        map_colours(&field_of(&world, TEMPERATURE_MONTHS[0]), &world, None),
        (Colormap::Categorical, Range::Auto)
    );
    let (map, range) = map_colours(&field_of(&world, TEMPERATURE_MONTHS[1]), &world, None);
    assert_eq!(
        (map, range),
        (
            Colormap::Viridis,
            Range::Fixed {
                min: 250.0,
                max: 400.0
            }
        )
    );
    let colours = map.colours(&february, range);
    assert_eq!((colours[5], colours[6]), (NO_DATA, NO_DATA));
}

#[test]
fn world_map_colours_is_map_colours_of_each_field() {
    let mut climate_with_relief = climate_world();
    for field in &world_with_relief().fields {
        if climate_with_relief.field(&field.name).is_none() {
            climate_with_relief.fields.push(field.clone());
        }
    }
    for world in [
        world(),
        world_with_relief(),
        climate_world(),
        climate_with_relief,
    ] {
        let metrics = ElevationMetrics::of_world(&world);
        let each: Vec<(Colormap, Range)> = world
            .fields
            .iter()
            .map(|field| map_colours(field, &world, metrics.as_ref()))
            .collect();
        assert_eq!(world_map_colours(&world, metrics.as_ref()), each);
        // The fields of no family keep their maps.
        for (field, (map, range)) in world.fields.iter().zip(&each) {
            match field.name.as_str() {
                "height" => assert_eq!((*map, *range), (Colormap::Viridis, Range::Auto)),
                "zone" => assert_eq!((*map, *range), (Colormap::Categorical, Range::Auto)),
                SURFACE_HEIGHT => {
                    assert!(matches!(map, Colormap::Elevation { .. }));
                }
                _ => {}
            }
        }
    }
}
