//! Tests of the calibration's relief, zonal means and scores, on hand-made
//! rasters and fields whose results are known by hand.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kuniumi_math::units::deg_to_rad;

use super::*;

/// Whether two numbers are the same double.
fn same(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits()
}

/// A change to the three relief rasters.
type Change = Box<dyn Fn(&mut [Raster; 3])>;

/// A regular raster of `rows × columns` pixels covering the sphere, named
/// `name`, its single layer `f(lat, lon)`.
fn regular(name: &str, rows: usize, columns: usize, f: impl Fn(f64, f64) -> f64) -> Raster {
    let lat: Vec<f64> = (0..rows)
        .map(|r| FRAC_PI_2 - (r as f64 + 0.5) * PI / rows as f64)
        .collect();
    let lon: Vec<f64> = (0..columns)
        .map(|c| -PI + (c as f64 + 0.5) * TAU / columns as f64)
        .collect();
    let mut values = Vec::with_capacity(rows * columns);
    for &a in &lat {
        for &b in &lon {
            values.push(f(a, b));
        }
    }
    Raster {
        name: name.into(),
        unit: "1".into(),
        latitudes_rad: lat,
        longitudes_rad: lon,
        layers: vec![values],
    }
}

/// The three relief rasters of `f(lat, lon) → (f, h_l, h_o)` on a regular
/// raster of `rows × columns`.
fn relief_rasters(
    rows: usize,
    columns: usize,
    f: impl Fn(f64, f64) -> (f64, f64, f64),
) -> [Raster; 3] {
    [
        regular("land_fraction", rows, columns, |a, b| f(a, b).0),
        regular("land_height", rows, columns, |a, b| f(a, b).1),
        regular("ocean_height", rows, columns, |a, b| f(a, b).2),
    ]
}

fn grid() -> SphereGrid {
    SphereGrid::fibonacci(1_000, 5).unwrap()
}

fn relief_of(grid: &SphereGrid, rasters: &[Raster; 3]) -> Result<Relief, String> {
    earth_relief(grid, &rasters[0], &rasters[1], &rasters[2])
}

#[test]
fn an_all_land_or_all_sea_raster_gives_its_heights() {
    let grid = grid();
    let land = relief_of(&grid, &relief_rasters(90, 180, |_, _| (1.0, 500.0, 0.0))).unwrap();
    assert_eq!(land.fallback_cells, 0);
    for (&h, &f) in land.heights_m.iter().zip(&land.land_fraction) {
        assert!((h - 500.0).abs() < 1e-9, "{h}");
        assert!(same(f, 1.0), "{f}");
    }
    assert!((land.land_area_sr - 4.0 * PI).abs() < 1e-11);
    assert!((land.area_sr - 4.0 * PI).abs() < 1e-11);

    let sea = relief_of(&grid, &relief_rasters(90, 180, |_, _| (0.0, 0.0, -4_000.0))).unwrap();
    for (&h, &f) in sea.heights_m.iter().zip(&sea.land_fraction) {
        assert!((h + 4_000.0).abs() < 1e-9, "{h}");
        assert!(same(f, 0.0), "{f}");
    }
    assert!(same(sea.land_area_sr, 0.0));
}

#[test]
fn a_land_hemisphere_keeps_its_area_and_signs() {
    let grid = grid();
    // North of the equator land at 1,000 m, south sea at −3,000 m; a band of
    // mixed pixels between 10° S and 10° N (land fraction rising linearly
    // with latitude), with land heights and sea depths of their own.
    let ten = deg_to_rad(10.0);
    let rasters = relief_rasters(180, 360, |lat, lon| {
        if lat > ten {
            (1.0, 1_000.0, 0.0)
        } else if lat < -ten {
            (0.0, 0.0, -3_000.0)
        } else {
            (0.5 + 0.5 * lat / ten, 50.0 + lon.abs(), -20.0 - lon.abs())
        }
    });
    let relief = relief_of(&grid, &rasters).unwrap();
    // The land area of the pixels, summed independently.
    let mut pixel_land = 0.0;
    for r in 0..180 {
        for c in 0..360 {
            pixel_land += rasters[0].pixel_area_sr(r, c) * rasters[0].layers[0][r * 360 + c];
        }
    }
    assert!(
        (relief.land_area_sr - pixel_land).abs() <= 1e-12 * pixel_land,
        "{} against {pixel_land}",
        relief.land_area_sr
    );
    assert!((pixel_land - 2.0 * PI).abs() < 1e-3, "{pixel_land}");
    for (i, (&h, &f)) in relief
        .heights_m
        .iter()
        .zip(&relief.land_fraction)
        .enumerate()
    {
        let (lat, _) = coords::lat_lon(grid.position(i as u32));
        // Land where most of the cell is land, above 0 m; sea at most 0 m.
        assert_eq!(h > 0.0, f > 0.5, "cell {i}: {h} {f}");
        if lat > deg_to_rad(20.0) {
            assert!(
                (h - 1_000.0).abs() < 1e-9 && same(f, 1.0),
                "cell {i}: {h} {f}"
            );
        }
        if lat < deg_to_rad(-20.0) {
            assert!(
                (h + 3_000.0).abs() < 1e-9 && same(f, 0.0),
                "cell {i}: {h} {f}"
            );
        }
    }
}

#[test]
fn half_land_cells_are_sea() {
    // `L = O` exactly in every cell: sea, at the sea height.
    let grid = grid();
    let relief = relief_of(&grid, &relief_rasters(90, 180, |_, _| (0.5, 300.0, -10.0))).unwrap();
    for (&h, &f) in relief.heights_m.iter().zip(&relief.land_fraction) {
        assert!((h + 10.0).abs() < 1e-12, "{h}");
        assert!((f - 0.5).abs() < 1e-15, "{f}");
    }
}

#[test]
fn cells_without_a_pixel_take_the_pixel_under_their_centre() {
    // 3 × 4 pixels on 1,000 cells: at most 12 cells receive a pixel centre.
    let grid = grid();
    let rasters = relief_rasters(3, 4, |lat, lon| {
        if lat > 0.5 || lon > 2.0 {
            (0.75, 200.0, -1.0)
        } else {
            (0.25, 100.0, -500.0)
        }
    });
    let relief = relief_of(&grid, &rasters).unwrap();
    assert!(
        relief.fallback_cells >= 1_000 - 12,
        "{}",
        relief.fallback_cells
    );
    // Every cell, with a pixel or not, has the pixel under its centre: the
    // pixel centres are 45° apart or more, the cells about 6°.
    for (i, (&h, &share)) in relief
        .heights_m
        .iter()
        .zip(&relief.land_fraction)
        .enumerate()
    {
        let (lat, lon) = coords::lat_lon(grid.position(i as u32));
        let (r, c) = rasters[0].pixel_at(lat, lon);
        let f = rasters[0].layers[0][r * 4 + c];
        let want = if f > 0.5 { 200.0 } else { -500.0 };
        assert!(
            (h - want).abs() < 1e-12 && (share - f).abs() < 1e-15,
            "cell {i}: {h} {share}"
        );
    }
}

#[test]
fn bad_relief_rasters_are_rejected() {
    let grid = grid();
    let good = || relief_rasters(18, 36, |_, _| (0.5, 10.0, -10.0));
    let cases: Vec<(Change, &str)> = vec![
        (
            Box::new(|r: &mut [Raster; 3]| r[0].layers[0][3] = 1.5),
            "outside [0, 1]",
        ),
        (
            Box::new(|r: &mut [Raster; 3]| r[1].layers[0][4] = 0.0),
            "not above 0 m",
        ),
        (
            Box::new(|r: &mut [Raster; 3]| r[2].layers[0][5] = 1.0),
            "above 0 m",
        ),
        (
            Box::new(|r: &mut [Raster; 3]| r[2].layers.push(r[2].layers[0].clone())),
            "has 2 layers",
        ),
        (
            Box::new(|r: &mut [Raster; 3]| r[1] = regular("land_height", 18, 35, |_, _| 10.0)),
            "does not have the pixels",
        ),
    ];
    for (change, message) in cases {
        let mut rasters = good();
        change(&mut rasters);
        let err = relief_of(&grid, &rasters).unwrap_err();
        assert!(err.contains(message), "{err} lacks {message}");
    }
    // Land heights of pixels without land and sea heights of pixels without
    // sea are not used.
    let mut rasters = relief_rasters(18, 36, |lat, _| {
        if lat > 0.0 {
            (1.0, 10.0, 99.0)
        } else {
            (0.0, -99.0, -10.0)
        }
    });
    relief_of(&grid, &rasters).unwrap();
    rasters[0].layers[0][0] = 0.999;
    assert!(
        relief_of(&grid, &rasters)
            .unwrap_err()
            .contains("above 0 m")
    );
}

#[test]
fn bands_are_five_degrees_from_the_south() {
    assert_eq!(band_of(-FRAC_PI_2), 0);
    assert_eq!(band_of(deg_to_rad(-85.0) - 1e-12), 0);
    assert_eq!(band_of(deg_to_rad(-85.0) + 1e-12), 1);
    assert_eq!(band_of(-1e-12), 17);
    assert_eq!(band_of(0.0), 18);
    assert_eq!(band_of(deg_to_rad(89.0)), 35);
    assert_eq!(band_of(FRAC_PI_2), 35);
    assert!(same(band_centre_deg(0), -87.5));
    assert!(same(band_centre_deg(18), 2.5));
    assert!(same(band_centre_deg(35), 87.5));
}

/// The band of each cell of `grid`.
fn bands(grid: &SphereGrid) -> Vec<usize> {
    grid.positions()
        .iter()
        .map(|&p| band_of(coords::lat_lon(p).0))
        .collect()
}

#[test]
fn zonal_means_and_scores_are_those_of_the_definitions() {
    let grid = grid();
    let bands = bands(&grid);
    let n = grid.len();
    // Constant in each band: the zonal means are the constants. The errors
    // are −1 in the south and +2 in the north.
    let model: Vec<f64> = bands.iter().map(|&b| 10.0 + b as f64).collect();
    let observed: Vec<f64> = bands
        .iter()
        .map(|&b| 10.0 + b as f64 + if b < 18 { 1.0 } else { -2.0 })
        .collect();
    let all = vec![true; n];
    let zm = zonal_means(&grid, &bands, &model, &all);
    let (mut south, mut north) = (0.0, 0.0);
    for (i, &b) in bands.iter().enumerate() {
        let a = grid.area_sr(i as u32);
        if b < 18 {
            south += a;
        } else {
            north += a;
        }
    }
    for (b, z) in zm.iter().enumerate() {
        let z = z.expect("1,000 cells fill every band");
        assert!((z.mean - (10.0 + b as f64)).abs() < 1e-12, "{b}");
    }
    let total: f64 = zm.iter().map(|z| z.unwrap().area_sr).sum();
    assert!((total - 4.0 * PI).abs() < 1e-12);

    let s = score(&grid, &bands, &model, &observed, &all).unwrap();
    let rms = ((south * 1.0 + north * 4.0) / (south + north)).sqrt();
    assert!((s.rms - rms).abs() < 1e-12, "{} {rms}", s.rms);
    // The largest error: +2 in a northern band (which one is decided by
    // rounding; ties are tested below).
    assert!((s.largest - 2.0).abs() < 1e-12);
    assert!(s.largest_band >= 18, "{}", s.largest_band);
    let mean = |v: &[f64]| {
        let mut sum = 0.0;
        for (i, x) in v.iter().enumerate() {
            sum += grid.area_sr(i as u32) * x;
        }
        sum / (south + north)
    };
    assert!((s.model_mean - mean(&model)).abs() < 1e-12);
    assert!((s.observed_mean - mean(&observed)).abs() < 1e-12);
    assert!(
        (s.observed_mean - s.model_mean - (south - 2.0 * north) / (south + north)).abs() < 1e-12
    );
}

#[test]
fn scores_over_a_mask_leave_out_the_empty_bands() {
    let grid = grid();
    let bands = bands(&grid);
    let n = grid.len();
    // Only the cells of bands 5 and 30; errors 4 and −1 there. Multiples
    // of the areas by powers of two are exact, so the zonal means are too.
    let mask: Vec<bool> = bands.iter().map(|&b| b == 5 || b == 30).collect();
    let model = vec![0.0; n];
    let observed: Vec<f64> = bands
        .iter()
        .map(|&b| if b == 5 { -4.0 } else { 1.0 })
        .collect();
    let zm = zonal_means(&grid, &bands, &model, &mask);
    assert_eq!(zm.iter().filter(|z| z.is_some()).count(), 2);
    let (mut w5, mut w30) = (0.0, 0.0);
    for (i, &b) in bands.iter().enumerate() {
        match b {
            5 => w5 += grid.area_sr(i as u32),
            30 => w30 += grid.area_sr(i as u32),
            _ => {}
        }
    }
    let s = score(&grid, &bands, &model, &observed, &mask).unwrap();
    assert!((s.rms - ((16.0 * w5 + w30) / (w5 + w30)).sqrt()).abs() < 1e-12);
    assert!(same(s.largest, 4.0) && s.largest_band == 5, "{s:?}");
    // No cell: no score.
    assert_eq!(
        score(&grid, &bands, &model, &observed, &vec![false; n]),
        None
    );
}

#[test]
fn the_largest_error_is_the_first_of_equal_ones() {
    let grid = grid();
    let bands = bands(&grid);
    let n = grid.len();
    // Errors exactly 2 in bands 3 and 20, −1 elsewhere (exact means, as
    // above): the largest is band 3's.
    let model = vec![0.0; n];
    let observed: Vec<f64> = bands
        .iter()
        .map(|&b| if b == 3 || b == 20 { -2.0 } else { 1.0 })
        .collect();
    let s = score(&grid, &bands, &model, &observed, &vec![true; n]).unwrap();
    assert!(same(s.largest, 2.0) && s.largest_band == 3, "{s:?}");
}

#[test]
fn annual_means_and_runs() {
    let months: Vec<Vec<f64>> = (0..12).map(|m| vec![f64::from(m), 2.0]).collect();
    assert_eq!(annual_mean(&months), vec![5.5, 2.0]);

    let mut zonal = [None; BANDS];
    for b in [0, 1, 2, 5, 35] {
        zonal[b] = Some(ZonalMean {
            mean: b as f64,
            area_sr: 1.0,
        });
    }
    assert_eq!(
        runs(&zonal, 2.0),
        vec![
            vec![(-87.5, 0.0), (-82.5, 2.0), (-77.5, 4.0)],
            vec![(-62.5, 10.0)],
            vec![(87.5, 70.0)],
        ]
    );
}
