//! Tests of the `.kraster` format and of its sampling onto a grid. The
//! reference values are hand calculations; positions for the nearest cell
//! are checked against a brute-force search.

use core::f64::consts::{FRAC_PI_2, PI, TAU};

use kuniumi_math::Vec3;
use kuniumi_sphere::SphereGrid;

use super::*;

/// Asserts that two numbers are the same double.
fn assert_same(a: f64, b: f64) {
    assert_eq!(a.to_bits(), b.to_bits(), "{a} against {b}");
}

/// A change to a raster.
type Change = Box<dyn Fn(&mut Raster)>;

/// A raster of 3 rows and 4 columns (centres at 60°, 0°, −60° and 0°, 90°,
/// 180°, 270°) with two layers.
fn sample() -> Raster {
    let deg = PI / 180.0;
    Raster {
        name: "temperature".into(),
        unit: "K".into(),
        latitudes_rad: vec![60.0 * deg, 0.0, -60.0 * deg],
        longitudes_rad: vec![0.0, 90.0 * deg, 180.0 * deg, 270.0 * deg],
        layers: vec![
            (0..12).map(|i| 250.0 + f64::from(i)).collect(),
            vec![
                -0.0,
                1.5,
                f64::MIN_POSITIVE,
                3.0,
                4.0,
                5.0,
                6.0,
                7.0,
                8.0,
                9.0,
                10.0,
                1e300,
            ],
        ],
    }
}

fn encode(raster: &Raster) -> Vec<u8> {
    let mut buf = Vec::new();
    write_raster(&mut buf, raster).unwrap();
    buf
}

fn bits(values: &[f64]) -> Vec<u64> {
    values.iter().map(|v| v.to_bits()).collect()
}

#[test]
fn round_trips_bit_exactly() {
    let raster = sample();
    let back = read_raster(encode(&raster).as_slice()).unwrap();
    assert_eq!(back.name, raster.name);
    assert_eq!(back.unit, raster.unit);
    assert_eq!(bits(&back.latitudes_rad), bits(&raster.latitudes_rad));
    assert_eq!(bits(&back.longitudes_rad), bits(&raster.longitudes_rad));
    assert_eq!(back.layers.len(), 2);
    for (a, b) in back.layers.iter().zip(&raster.layers) {
        assert_eq!(bits(a), bits(b));
    }
}

#[test]
fn the_layout_is_the_documented_one() {
    let raster = sample();
    let bytes = encode(&raster);
    assert_eq!(&bytes[..8], b"KUNIRST\0");
    assert_eq!(bytes[8..12], 1u32.to_le_bytes());
    // name: 11 bytes, unit: 1 byte.
    assert_eq!(bytes[12..16], 11u32.to_le_bytes());
    assert_eq!(&bytes[16..27], b"temperature");
    assert_eq!(bytes[27..31], 1u32.to_le_bytes());
    assert_eq!(&bytes[31..32], b"K");
    assert_eq!(bytes[32..36], 3u32.to_le_bytes());
    assert_eq!(bytes[36..40], 4u32.to_le_bytes());
    assert_eq!(bytes[40..44], 2u32.to_le_bytes());
    let f = |at: usize| f64::from_bits(u64::from_le_bytes(bytes[at..at + 8].try_into().unwrap()));
    assert_same(f(44), raster.latitudes_rad[0]);
    assert_same(f(44 + 3 * 8), 0.0); // the first longitude
    let values = 44 + 7 * 8;
    assert_same(f(values), 250.0);
    assert_same(f(values + 12 * 8 + 8), 1.5); // layer 1, pixel 1
    assert_eq!(bytes.len(), values + 24 * 8);
}

#[test]
fn rejects_files_that_are_not_rasters() {
    let mut bytes = encode(&sample());
    bytes[0] = b'X';
    let err = read_raster(bytes.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("not a .kraster file"), "{err}");

    let mut bytes = encode(&sample());
    bytes[8] = 2;
    let err = read_raster(bytes.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Unsupported);

    let bytes = encode(&sample());
    let err = read_raster(&bytes[..bytes.len() - 1]).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    assert!(err.to_string().contains("values of layer 1"), "{err}");
    let err = read_raster(&bytes[..50]).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    assert!(err.to_string().contains("latitudes"), "{err}");

    // No layers (or rows, or columns): rejected before reading the arrays.
    for at in [32, 36, 40] {
        let mut bytes = encode(&sample());
        bytes[at..at + 4].copy_from_slice(&0u32.to_le_bytes());
        let err = read_raster(bytes.as_slice()).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("at least one row"), "{err}");
    }
}

#[test]
fn rejects_rasters_that_break_the_format() {
    let deg = PI / 180.0;
    let cases: Vec<(Change, &str)> = vec![
        (
            Box::new(move |r: &mut Raster| r.layers.clear()),
            "at least one row",
        ),
        (
            Box::new(move |r: &mut Raster| r.latitudes_rad[1] = 60.0 * deg),
            "strictly decreasing",
        ),
        (
            Box::new(move |r: &mut Raster| r.latitudes_rad[0] = 2.0),
            "within [-pi/2, pi/2]",
        ),
        (
            Box::new(move |r: &mut Raster| r.latitudes_rad[2] = f64::NAN),
            "within [-pi/2, pi/2]",
        ),
        (
            Box::new(move |r: &mut Raster| r.longitudes_rad[2] = 0.5),
            "strictly increasing",
        ),
        (
            Box::new(move |r: &mut Raster| r.longitudes_rad[3] = TAU),
            "one turn",
        ),
        (
            Box::new(move |r: &mut Raster| r.longitudes_rad[3] = f64::INFINITY),
            "not finite",
        ),
        (
            Box::new(move |r: &mut Raster| r.layers[1].pop().map(drop).unwrap()),
            "layer 1 holds 11 values",
        ),
        (
            Box::new(move |r: &mut Raster| r.layers[0][5] = f64::NAN),
            "value 5 of layer 0",
        ),
        (
            Box::new(move |r: &mut Raster| r.layers[1][0] = f64::NEG_INFINITY),
            "value 0 of layer 1",
        ),
    ];
    for (change, message) in cases {
        let mut raster = sample();
        change(&mut raster);
        let err = raster.check().unwrap_err();
        assert!(err.contains(message), "{err} lacks {message}");
        // Neither written nor read.
        let mut buf = Vec::new();
        let err = write_raster(&mut buf, &raster).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
        assert!(buf.is_empty());
    }
    // A file whose coordinates break the format, written by hand.
    let mut bytes = encode(&sample());
    let second_latitude = 44 + 8;
    bytes[second_latitude..second_latitude + 8].copy_from_slice(&(1.5f64).to_le_bytes());
    let err = read_raster(bytes.as_slice()).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(err.to_string().contains("strictly decreasing"), "{err}");
}

#[test]
fn a_single_row_column_and_layer_is_a_raster() {
    let raster = Raster {
        name: String::new(),
        unit: String::new(),
        latitudes_rad: vec![0.25],
        longitudes_rad: vec![-3.0],
        layers: vec![vec![7.0]],
    };
    assert_eq!(read_raster(encode(&raster).as_slice()).unwrap(), raster);
    // One pixel covering the sphere; constant everywhere.
    assert!((raster.pixel_area_sr(0, 0) - 4.0 * PI).abs() < 1e-14);
    for (lat, lon) in [(1.5, 3.0), (-1.5, -3.1), (0.25, -3.0), (0.0, 100.0)] {
        assert_same(raster.bilinear(0, lat, lon), 7.0);
    }
}

#[test]
fn pixel_areas_are_those_between_the_midway_edges() {
    let raster = sample();
    // Row 0 from 90° to 30°, row 1 from 30° to −30°, row 2 from −30° to
    // −90°: sin φ_n − sin φ_s = 0.5, 1 and 0.5. Every column is 90° wide,
    // the first from −45° to 45° across the wrap.
    let expected = [FRAC_PI_2 * 0.5, FRAC_PI_2, FRAC_PI_2 * 0.5];
    let mut total = 0.0;
    for (r, &want) in expected.iter().enumerate() {
        for c in 0..4 {
            let area = raster.pixel_area_sr(r, c);
            assert!((area - want).abs() < 1e-15, "{r} {c}: {area} {want}");
            total += area;
        }
    }
    assert!((total - 4.0 * PI).abs() < 1e-14, "{total}");
}

/// A regular raster of `rows × columns` pixels covering the sphere (pixel
/// centres at the middle of equal steps), its values `f(lat, lon)` in one
/// layer.
fn regular(rows: usize, columns: usize, f: impl Fn(f64, f64) -> f64) -> Raster {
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
        name: "f".into(),
        unit: "1".into(),
        latitudes_rad: lat,
        longitudes_rad: lon,
        layers: vec![values],
    }
}

#[test]
fn the_areas_of_a_regular_raster_sum_to_the_sphere() {
    let raster = regular(180, 360, |_, _| 0.0);
    let mut total = 0.0;
    for r in 0..180 {
        for c in 0..360 {
            total += raster.pixel_area_sr(r, c);
        }
    }
    assert!((total - 4.0 * PI).abs() < 1e-11, "{total}");
}

#[test]
fn bilinear_reproduces_bilinear_fields() {
    // f = a + b φ + c λ + d φ λ on the nodes: exact between the centres of
    // rows and columns, away from the wrap.
    let f = |lat: f64, lon: f64| 3.0 + 2.0 * lat - 0.5 * lon + 0.25 * lat * lon;
    let raster = regular(18, 36, f);
    let mut worst: f64 = 0.0;
    for i in 0..200 {
        let lat = -1.4 + 2.8 * f64::from(i) / 199.0;
        for j in 0..50 {
            // Between the first and last column centres (−175° and 175°).
            let lon = -3.0 + 6.0 * f64::from(j) / 49.0;
            let got = raster.bilinear(0, lat, lon);
            worst = worst.max((got - f(lat, lon)).abs());
        }
    }
    assert!(worst < 1e-12, "{worst}");
    // At the nodes, the node values themselves.
    for r in [0, 7, 17] {
        for c in [0, 20, 35] {
            let (lat, lon) = (raster.latitudes_rad[r], raster.longitudes_rad[c]);
            assert_same(raster.bilinear(0, lat, lon), raster.layers[0][r * 36 + c]);
        }
    }
}

#[test]
fn bilinear_wraps_across_the_antimeridian_and_holds_beyond_the_outer_rows() {
    let raster = sample();
    let deg = PI / 180.0;
    // Row 1 (the equator) of layer 0: 254, 255, 256, 257 at 0°, 90°, 180°,
    // 270°. Halfway from 270° to 360° (= 0°): (257 + 254) / 2.
    for lon in [315.0 * deg, -45.0 * deg, 675.0 * deg] {
        let got = raster.bilinear(0, 0.0, lon);
        assert!((got - 255.5).abs() < 1e-12, "{lon}: {got}");
    }
    // A quarter of the way from 90° to 180°.
    assert!((raster.bilinear(0, 0.0, 112.5 * deg) - 255.25).abs() < 1e-12);
    // North of the first row (60°) and south of the last (−60°): those rows.
    assert_same(raster.bilinear(0, FRAC_PI_2, 90.0 * deg), 251.0);
    assert_same(raster.bilinear(0, 75.0 * deg, 0.0), 250.0);
    assert_same(raster.bilinear(0, -FRAC_PI_2, 180.0 * deg), 260.0);
    // Halfway between rows 0 and 1 at 270°: (253 + 257) / 2.
    assert!((raster.bilinear(0, 30.0 * deg, 270.0 * deg) - 255.0).abs() < 1e-12);
    // The second layer.
    assert!((raster.bilinear(1, 0.0, 0.0) - 4.0).abs() < 1e-12);
}

/// The cell with the largest `p · c`, ties to the lower index.
fn brute_nearest(grid: &SphereGrid, p: Vec3) -> u32 {
    let mut best = 0;
    let mut best_dot = f64::NEG_INFINITY;
    for (i, &c) in grid.positions().iter().enumerate() {
        let d = p.dot(c);
        if d > best_dot {
            best = i as u32;
            best_dot = d;
        }
    }
    best
}

#[test]
fn pixel_cells_are_the_cells_nearest_the_centres() {
    let grid = SphereGrid::fibonacci(1_000, 7).unwrap();
    let raster = regular(45, 90, |_, _| 0.0);
    let cells = raster.pixel_cells(&grid);
    assert_eq!(cells.len(), 45 * 90);
    for r in 0..45 {
        for c in 0..90 {
            let p = coords::from_lat_lon(raster.latitudes_rad[r], raster.longitudes_rad[c]);
            let cell = cells[r * 90 + c];
            let best = brute_nearest(&grid, p);
            assert!(
                cell == best || p.dot(grid.position(best)) - p.dot(grid.position(cell)) <= 1e-12,
                "pixel {r} {c}: {cell} against {best}"
            );
        }
    }
}

#[test]
fn on_grid_samples_each_cell_centre() {
    let grid = SphereGrid::fibonacci(1_000, 3).unwrap();
    let f = |lat: f64, lon: f64| 280.0 + 10.0 * lat + lon;
    let raster = regular(90, 180, f);
    let values = raster.on_grid(0, &grid);
    assert_eq!(values.len(), grid.len());
    for (i, &v) in values.iter().enumerate() {
        let (lat, lon) = coords::lat_lon(grid.position(i as u32));
        assert_same(v, raster.bilinear(0, lat, lon));
        // Away from the wrap and the outer rows, the linear field itself.
        if lon.abs() < 3.1 && lat.abs() < 1.55 {
            assert!((v - f(lat, lon)).abs() < 1e-11, "cell {i}: {v}");
        }
    }
}

#[test]
fn pixel_areas_are_those_of_each_pixel() {
    let raster = regular(7, 5, |_, _| 0.0);
    let areas = raster.pixel_areas_sr();
    assert_eq!(areas.len(), 35);
    for r in 0..7 {
        for c in 0..5 {
            assert_eq!(
                areas[r * 5 + c].to_bits(),
                raster.pixel_area_sr(r, c).to_bits()
            );
        }
    }
}

#[test]
fn pixel_at_is_the_nearest_centre() {
    let raster = sample();
    let deg = PI / 180.0;
    // Rows at 60°, 0°, −60°; columns at 0°, 90°, 180°, 270°.
    assert_eq!(raster.pixel_at(80.0 * deg, 10.0 * deg), (0, 0));
    assert_eq!(raster.pixel_at(31.0 * deg, 44.0 * deg), (0, 0));
    assert_eq!(raster.pixel_at(29.0 * deg, 46.0 * deg), (1, 1));
    // On a tie, the first: 30° is between rows 0 and 1, 45° between
    // columns 0 and 1.
    assert_eq!(raster.pixel_at(30.0 * deg, 45.0 * deg), (0, 0));
    // Across the wrap: 350° is nearest 0°, 300° nearest 270°.
    assert_eq!(raster.pixel_at(-70.0 * deg, 350.0 * deg), (2, 0));
    assert_eq!(raster.pixel_at(-70.0 * deg, -60.0 * deg), (2, 3));
}

#[test]
fn area_means_keep_the_integral_and_the_constants() {
    let grid = SphereGrid::fibonacci(1_000, 11).unwrap();
    // 10° pixels, values varying with latitude and longitude, in 1°
    // sub-pixels.
    let raster = regular(18, 36, |lat, lon| 3.0 + lat + 0.25 * lon);
    let means = raster.area_means(&grid, 10);
    assert_eq!(means.fallback_cells, 0);
    let total: f64 = means.area_sr.iter().sum();
    assert!((total - 4.0 * PI).abs() < 1e-12, "{total}");
    // The integral over the sphere: the pixels' against the cells'.
    let mut pixels = 0.0;
    for r in 0..18 {
        for c in 0..36 {
            pixels += raster.pixel_area_sr(r, c) * raster.layers[0][r * 36 + c];
        }
    }
    let cells: f64 = means
        .area_sr
        .iter()
        .zip(&means.layers[0])
        .map(|(a, v)| a * v)
        .sum();
    assert!(
        (cells - pixels).abs() <= 1e-12 * pixels.abs(),
        "{cells} {pixels}"
    );
    // A constant raster gives the constant.
    let flat = regular(18, 36, |_, _| 2.5);
    for v in &flat.area_means(&grid, 10).layers[0] {
        assert!((v - 2.5).abs() < 1e-12, "{v}");
    }
}

#[test]
fn area_means_of_a_cell_inside_one_pixel_are_its_values() {
    // 4 × 8 pixels of 45°; 1,000 cells about 6.4° apart: the cells whose
    // centre lies more than 8° of arc from every pixel edge lie inside one
    // pixel.
    let grid = SphereGrid::fibonacci(1_000, 2).unwrap();
    let raster = regular(4, 8, |lat, lon| 10.0 * lat + lon);
    let means = raster.area_means(&grid, 30);
    let deg = PI / 180.0;
    let mut inside = 0;
    for (i, &v) in means.layers[0].iter().enumerate() {
        let (lat, lon) = coords::lat_lon(grid.position(i as u32));
        let from_edge = |x: f64, step: f64, origin: f64| {
            let t = (x - origin) / step;
            (t - t.round()).abs() * step
        };
        // Distances along the sphere: a degree of longitude is cos φ of one.
        if from_edge(lat, 45.0 * deg, 0.0) > 8.0 * deg
            && from_edge(lon, 45.0 * deg, 0.0) * det::cos(lat) > 8.0 * deg
        {
            let (r, c) = raster.pixel_at(lat, lon);
            let want = raster.layers[0][r * 8 + c];
            assert!(
                (v - want).abs() <= 1e-12 * want.abs(),
                "cell {i}: {v} {want}"
            );
            inside += 1;
        }
    }
    assert!(inside > 100, "{inside}");
}

#[test]
fn cells_without_a_sub_pixel_take_the_pixel_under_their_centre() {
    let grid = SphereGrid::fibonacci(1_000, 2).unwrap();
    let raster = sample();
    let means = raster.area_means(&grid, 1);
    assert!(
        means.fallback_cells >= 1_000 - 12,
        "{}",
        means.fallback_cells
    );
    for (i, (&a, &v)) in means.area_sr.iter().zip(&means.layers[1]).enumerate() {
        let (lat, lon) = coords::lat_lon(grid.position(i as u32));
        let (r, c) = raster.pixel_at(lat, lon);
        if a == 0.0 {
            assert_same(v, raster.layers[1][r * 4 + c]);
        }
    }
}
