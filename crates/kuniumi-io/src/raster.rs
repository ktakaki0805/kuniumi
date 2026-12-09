//! The `.kraster` binary format: a quantity on a rectilinear
//! latitude–longitude grid, with one or more layers (such as the twelve
//! months of a climatology), and its sampling onto the cells of a
//! [`SphereGrid`] (ticket M4-08).
//!
//! Reference data (Earth's relief, observed climate; D-16) are converted
//! into this format by `tools/earth_data.py` (D-11), so that the Rust code
//! never reads NetCDF or GeoTIFF.
//!
//! # Layout
//!
//! All integers little-endian:
//!
//! | bytes            | content                                              |
//! | ---------------- | ---------------------------------------------------- |
//! | 8                | magic `b"KUNIRST\0"`                                 |
//! | 4                | format version (`u32`, currently 1)                  |
//! | 4 + n            | name: length (`u32`) + UTF-8 bytes                   |
//! | 4 + n            | SI unit: length (`u32`) + UTF-8 bytes                |
//! | 4                | rows `R` (`u32`, at least 1)                         |
//! | 4                | columns `C` (`u32`, at least 1)                      |
//! | 4                | layers `L` (`u32`, at least 1)                       |
//! | 8 × R            | latitude of each row's centre (`f64`, rad)           |
//! | 8 × C            | longitude of each column's centre (`f64`, rad)       |
//! | 8 × R × C × L    | values (`f64`), layer by layer, row by row           |
//!
//! The rows run from north to south: their latitudes are strictly
//! decreasing, within [−π/2, π/2]. The columns run from west to east: their
//! longitudes are strictly increasing, the last less than 2π east of the
//! first, and they wrap around the globe (the column after the last is the
//! first, 2π further east). Within a layer, the value of row `r` and column
//! `c` is at `r · C + c`. Every coordinate and value is finite.
//!
//! # Pixels
//!
//! The pixel of row `r` and column `c` is bounded by the latitudes and
//! longitudes midway between its centre and its neighbours' centres; the
//! first row reaches the north pole, the last the south pole, and the first
//! and last columns meet midway across the wrap. Its area on the unit
//! sphere is `Δλ (sin φ_n − sin φ_s)` ([`Raster::pixel_area_sr`]), so the
//! areas of all pixels sum to 4π up to rounding.
//!
//! # Sampling onto a grid
//!
//! - [`Raster::pixel_cells`]: the cell nearest each pixel's centre (the
//!   Voronoi cell that holds it), for sums over the pixels of a cell.
//! - [`Raster::area_means`]: the area-weighted mean of the raster over each
//!   cell, the raster taken as constant over each pixel (for data that are
//!   means over their pixels, such as GPCP's precipitation): every pixel cut
//!   into sub-pixels that go to the cell nearest their centre. It keeps the
//!   raster's integral over the sphere and over any band of cells to the
//!   resolution of the sub-pixels.
//! - [`Raster::bilinear`] and [`Raster::on_grid`]: the value at a point,
//!   interpolated linearly in longitude between the two columns around it
//!   (across the wrap too) and linearly in latitude between the two rows
//!   around it; beyond the first or last row, that row's values. A field
//!   bilinear in latitude and longitude between the centres is reproduced
//!   up to rounding.
//!
//! Positions come from [`coords`] (built on `kuniumi_math::det`) and the
//! rest is `+ − × ÷`, `%` and comparisons, so the results are the same on
//! every platform.

use core::f64::consts::{FRAC_PI_2, TAU};
use std::io::{self, Read, Write};

use kuniumi_math::det;
use kuniumi_sphere::SphereGrid;
use kuniumi_sphere::coords;

use crate::binary::Reader;

/// File magic.
pub const MAGIC: [u8; 8] = *b"KUNIRST\0";
/// Current format version.
pub const FORMAT_VERSION: u32 = 1;

/// The name of the format in messages.
const FORMAT: &str = ".kraster";

/// A quantity on a rectilinear latitude–longitude grid (module
/// documentation): rows from north to south, columns from west to east,
/// one or more layers.
#[derive(Clone, Debug, PartialEq)]
pub struct Raster {
    /// The quantity, such as `"temperature"`.
    pub name: String,
    /// The SI unit of the values, such as `"K"`.
    pub unit: String,
    /// The latitude of each row's centre (rad), strictly decreasing, within
    /// [−π/2, π/2].
    pub latitudes_rad: Vec<f64>,
    /// The longitude of each column's centre (rad), strictly increasing, the
    /// last less than 2π east of the first.
    pub longitudes_rad: Vec<f64>,
    /// The layers, each with one value per pixel, row by row.
    pub layers: Vec<Vec<f64>>,
}

impl Raster {
    /// The number of rows.
    pub fn rows(&self) -> usize {
        self.latitudes_rad.len()
    }

    /// The number of columns.
    pub fn columns(&self) -> usize {
        self.longitudes_rad.len()
    }

    /// Checks the raster against the format (module documentation): at
    /// least one row, column and layer; coordinates in order and range;
    /// every layer of `rows × columns` finite values. The message names the
    /// first problem.
    pub fn check(&self) -> Result<(), String> {
        let (rows, columns) = (self.rows(), self.columns());
        if rows == 0 || columns == 0 || self.layers.is_empty() {
            return Err(format!(
                "a raster needs at least one row, column and layer, not {rows}, {columns} and {}",
                self.layers.len()
            ));
        }
        for (r, &lat) in self.latitudes_rad.iter().enumerate() {
            if !(lat.is_finite() && (-FRAC_PI_2..=FRAC_PI_2).contains(&lat)) {
                return Err(format!(
                    "the latitude of row {r}, {lat}, is not within [-pi/2, pi/2]"
                ));
            }
            if r > 0 && lat >= self.latitudes_rad[r - 1] {
                return Err(format!(
                    "the latitudes are not strictly decreasing at row {r}"
                ));
            }
        }
        for (c, &lon) in self.longitudes_rad.iter().enumerate() {
            if !lon.is_finite() {
                return Err(format!("the longitude of column {c} is not finite"));
            }
            if c > 0 && lon <= self.longitudes_rad[c - 1] {
                return Err(format!(
                    "the longitudes are not strictly increasing at column {c}"
                ));
            }
        }
        let span = self.longitudes_rad[columns - 1] - self.longitudes_rad[0];
        if span >= TAU {
            return Err(format!(
                "the columns span {span} rad, not less than one turn"
            ));
        }
        let pixels = rows
            .checked_mul(columns)
            .ok_or_else(|| format!("{rows} x {columns} pixels are more than can be addressed"))?;
        for (l, layer) in self.layers.iter().enumerate() {
            if layer.len() != pixels {
                return Err(format!(
                    "layer {l} holds {} values, not {rows} x {columns}",
                    layer.len()
                ));
            }
            if let Some(i) = layer.iter().position(|v| !v.is_finite()) {
                return Err(format!("value {i} of layer {l} is not finite"));
            }
        }
        Ok(())
    }

    /// The area of the pixel of `row` and `column` on the unit sphere (sr):
    /// `Δλ (sin φ_n − sin φ_s)` between its edges (module documentation,
    /// "Pixels").
    ///
    /// # Panics
    ///
    /// If `row` or `column` is out of range.
    pub fn pixel_area_sr(&self, row: usize, column: usize) -> f64 {
        let (north, south) = self.row_edges_rad(row);
        let (west, east) = self.column_edges_rad(column);
        (east - west) * (det::sin(north) - det::sin(south))
    }

    /// The area of every pixel on the unit sphere (sr), row by row: the
    /// values of [`pixel_area_sr`](Self::pixel_area_sr), bit for bit, with
    /// the sines of the row edges computed once per row.
    pub fn pixel_areas_sr(&self) -> Vec<f64> {
        let widths: Vec<f64> = (0..self.columns())
            .map(|c| {
                let (west, east) = self.column_edges_rad(c);
                east - west
            })
            .collect();
        let mut areas = Vec::with_capacity(self.rows() * self.columns());
        for r in 0..self.rows() {
            let (north, south) = self.row_edges_rad(r);
            let span = det::sin(north) - det::sin(south);
            areas.extend(widths.iter().map(|w| w * span));
        }
        areas
    }

    /// The row and column of the pixel whose centre is nearest in latitude
    /// and in longitude to `lat_rad`, `lon_rad`: of the two rows and the two
    /// columns around it ([`bilinear`](Self::bilinear)), the one of the
    /// larger weight, the first on a tie.
    ///
    /// # Panics
    ///
    /// If an angle is not finite.
    pub fn pixel_at(&self, lat_rad: f64, lon_rad: f64) -> (usize, usize) {
        assert!(
            lat_rad.is_finite() && lon_rad.is_finite(),
            "pixel_at needs a finite position, got {lat_rad}, {lon_rad}"
        );
        let (r0, r1, s) = self.row_weight(lat_rad);
        let (c0, c1, t) = self.column_weight(lon_rad);
        (if s > 0.5 { r1 } else { r0 }, if t > 0.5 { c1 } else { c0 })
    }

    /// The latitudes of the northern and southern edges of `row` (rad).
    fn row_edges_rad(&self, row: usize) -> (f64, f64) {
        let lat = &self.latitudes_rad;
        let north = if row == 0 {
            FRAC_PI_2
        } else {
            0.5 * (lat[row - 1] + lat[row])
        };
        let south = if row + 1 == lat.len() {
            -FRAC_PI_2
        } else {
            0.5 * (lat[row] + lat[row + 1])
        };
        (north, south)
    }

    /// The longitudes of the western and eastern edges of `column` (rad):
    /// the edges across the wrap are midway between the last column and the
    /// first one 2π further east.
    fn column_edges_rad(&self, column: usize) -> (f64, f64) {
        let lon = &self.longitudes_rad;
        let last = lon.len() - 1;
        let west = if column == 0 {
            0.5 * (lon[last] - TAU + lon[0])
        } else {
            0.5 * (lon[column - 1] + lon[column])
        };
        let east = if column == last {
            0.5 * (lon[last] + lon[0] + TAU)
        } else {
            0.5 * (lon[column] + lon[column + 1])
        };
        (west, east)
    }

    /// The cell of `grid` nearest the centre of each pixel, row by row (the
    /// pixel index `r · C + c`): [`SphereGrid::nearest`], each search
    /// started from the previous pixel's cell, and at the start of a row
    /// from the first cell of the row before (the result does not depend on
    /// the start).
    pub fn pixel_cells(&self, grid: &SphereGrid) -> Vec<u32> {
        let mut cells = Vec::with_capacity(self.rows() * self.columns());
        let mut row_start = 0;
        for &lat in &self.latitudes_rad {
            let mut hint = row_start;
            for (c, &lon) in self.longitudes_rad.iter().enumerate() {
                hint = grid.nearest(coords::from_lat_lon(lat, lon), hint);
                if c == 0 {
                    row_start = hint;
                }
                cells.push(hint);
            }
        }
        cells
    }

    /// The area-weighted mean of every layer over each cell of `grid`, the
    /// raster taken as constant over each pixel (module documentation,
    /// "Sampling onto a grid"): each pixel is cut into `subdivisions ×
    /// subdivisions` sub-pixels, equal steps of latitude and of longitude
    /// between its edges; each sub-pixel, with its area `Δλ (sin φ_n − sin
    /// φ_s)` and its pixel's values, goes to the cell nearest its centre
    /// (searched as in [`pixel_cells`](Self::pixel_cells), sub-row by
    /// sub-row from the north); a cell's mean is `Σ a v / Σ a` over its
    /// sub-pixels. A cell that receives no sub-pixel centre takes the
    /// values of the pixel under its own centre
    /// ([`pixel_at`](Self::pixel_at)). Sums in sub-pixel order. The
    /// integral of a layer over the sphere is kept up to rounding when no
    /// cell is left without a sub-pixel.
    ///
    /// # Panics
    ///
    /// If `subdivisions` is 0.
    pub fn area_means(&self, grid: &SphereGrid, subdivisions: usize) -> AreaMeans {
        assert!(
            subdivisions > 0,
            "area_means needs at least one subdivision"
        );
        let (rows, columns, n) = (self.rows(), self.columns(), grid.len());
        let s = subdivisions as f64;
        // The sub-columns of every column: (centre longitude, width).
        let mut sub_columns = Vec::with_capacity(columns * subdivisions);
        for c in 0..columns {
            let (west, east) = self.column_edges_rad(c);
            let step = (east - west) / s;
            for j in 0..subdivisions {
                sub_columns.push((c, west + (j as f64 + 0.5) * step, step));
            }
        }
        let mut area = vec![0.0; n];
        let mut sums = vec![vec![0.0; n]; self.layers.len()];
        let mut row_start = 0;
        for r in 0..rows {
            let (north, south) = self.row_edges_rad(r);
            let step = (north - south) / s;
            for k in 0..subdivisions {
                let upper = north - k as f64 * step;
                let lower = if k + 1 == subdivisions {
                    south
                } else {
                    north - (k + 1) as f64 * step
                };
                let lat = 0.5 * (upper + lower);
                let span = det::sin(upper) - det::sin(lower);
                let mut hint = row_start;
                for (j, &(c, lon, width)) in sub_columns.iter().enumerate() {
                    hint = grid.nearest(coords::from_lat_lon(lat, lon), hint);
                    if j == 0 {
                        row_start = hint;
                    }
                    let (cell, a) = (hint as usize, width * span);
                    area[cell] += a;
                    for (sum, layer) in sums.iter_mut().zip(&self.layers) {
                        sum[cell] += a * layer[r * columns + c];
                    }
                }
            }
        }
        let mut fallback_cells = 0;
        for (cell, &a) in area.iter().enumerate() {
            if a > 0.0 {
                for sum in &mut sums {
                    sum[cell] /= a;
                }
            } else {
                fallback_cells += 1;
                let (lat, lon) = coords::lat_lon(grid.position(cell as u32));
                let (r, c) = self.pixel_at(lat, lon);
                for (sum, layer) in sums.iter_mut().zip(&self.layers) {
                    sum[cell] = layer[r * columns + c];
                }
            }
        }
        AreaMeans {
            layers: sums,
            area_sr: area,
            fallback_cells,
        }
    }

    /// The value of `layer` at latitude `lat_rad` and longitude `lon_rad`,
    /// interpolated bilinearly (module documentation, "Sampling onto a
    /// grid").
    ///
    /// # Panics
    ///
    /// If `layer` is out of range or an angle is not finite.
    pub fn bilinear(&self, layer: usize, lat_rad: f64, lon_rad: f64) -> f64 {
        assert!(
            lat_rad.is_finite() && lon_rad.is_finite(),
            "bilinear needs a finite position, got {lat_rad}, {lon_rad}"
        );
        let values = &self.layers[layer];
        let columns = self.columns();
        let (c0, c1, t) = self.column_weight(lon_rad);
        let (r0, r1, s) = self.row_weight(lat_rad);
        let along = |r: usize| {
            let (a, b) = (values[r * columns + c0], values[r * columns + c1]);
            a + t * (b - a)
        };
        let (north, south) = (along(r0), along(r1));
        north + s * (south - north)
    }

    /// The columns around `lon_rad` and the weight of the second: `(c0,
    /// c1, t)` with the value `v₀ + t (v₁ − v₀)`.
    fn column_weight(&self, lon_rad: f64) -> (usize, usize, f64) {
        let lon = &self.longitudes_rad;
        let first = lon[0];
        // The offset east of the first column, in [0, 2π).
        let mut d = (lon_rad - first) % TAU;
        if d < 0.0 {
            d += TAU;
        }
        if d >= TAU {
            d -= TAU;
        }
        // The last column whose offset is at most `d`.
        let c0 = lon.partition_point(|&l| l - first <= d) - 1;
        let (c1, next) = if c0 + 1 < lon.len() {
            (c0 + 1, lon[c0 + 1] - first)
        } else {
            (0, TAU)
        };
        let here = lon[c0] - first;
        if c1 == c0 {
            // A single column: constant in longitude.
            return (c0, c1, 0.0);
        }
        (c0, c1, (d - here) / (next - here))
    }

    /// The rows around `lat_rad` and the weight of the second (southern):
    /// beyond the outer rows, that row alone.
    fn row_weight(&self, lat_rad: f64) -> (usize, usize, f64) {
        let lat = &self.latitudes_rad;
        let last = lat.len() - 1;
        if lat_rad >= lat[0] {
            return (0, 0, 0.0);
        }
        if lat_rad <= lat[last] {
            return (last, last, 0.0);
        }
        // The last row at or north of `lat_rad`; it is not the last row.
        let r0 = lat.partition_point(|&l| l >= lat_rad) - 1;
        (r0, r0 + 1, (lat[r0] - lat_rad) / (lat[r0] - lat[r0 + 1]))
    }

    /// The value of `layer` at the centre of each cell of `grid`
    /// ([`bilinear`](Self::bilinear) at its latitude and longitude,
    /// [`coords::lat_lon`]).
    ///
    /// # Panics
    ///
    /// If `layer` is out of range.
    pub fn on_grid(&self, layer: usize, grid: &SphereGrid) -> Vec<f64> {
        grid.positions()
            .iter()
            .map(|&p| {
                let (lat, lon) = coords::lat_lon(p);
                self.bilinear(layer, lat, lon)
            })
            .collect()
    }
}

/// The area-weighted means of a raster's layers over the cells of a grid
/// ([`Raster::area_means`]).
#[derive(Clone, Debug, PartialEq)]
pub struct AreaMeans {
    /// For each layer, the mean over each cell.
    pub layers: Vec<Vec<f64>>,
    /// The area of the sub-pixels each cell received (sr; 0 for a fallback
    /// cell). They sum to 4π up to rounding.
    pub area_sr: Vec<f64>,
    /// The cells that received no sub-pixel centre and took the pixel under
    /// their own centre.
    pub fallback_cells: u32,
}

/// Writes `raster` in `.kraster` format.
///
/// # Errors
///
/// [`io::ErrorKind::InvalidInput`] if the raster does not pass
/// [`Raster::check`] (nothing is written), or a name, unit or dimension does
/// not fit its `u32`; any error of `w`.
pub fn write_raster(mut w: impl Write, raster: &Raster) -> io::Result<()> {
    raster
        .check()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    let too_long = |what: &str| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("the {what} of the raster does not fit the {FORMAT} format"),
        )
    };
    let mut head = Vec::new();
    head.extend_from_slice(&MAGIC);
    head.extend_from_slice(&FORMAT_VERSION.to_le_bytes());
    for (s, what) in [(&raster.name, "name"), (&raster.unit, "unit")] {
        let len = u32::try_from(s.len()).map_err(|_| too_long(what))?;
        head.extend_from_slice(&len.to_le_bytes());
        head.extend_from_slice(s.as_bytes());
    }
    for (n, what) in [
        (raster.rows(), "rows"),
        (raster.columns(), "columns"),
        (raster.layers.len(), "layers"),
    ] {
        let n = u32::try_from(n).map_err(|_| too_long(what))?;
        head.extend_from_slice(&n.to_le_bytes());
    }
    w.write_all(&head)?;
    let mut buf = Vec::with_capacity(1 << 16);
    let values = raster
        .latitudes_rad
        .iter()
        .chain(&raster.longitudes_rad)
        .chain(raster.layers.iter().flatten());
    for v in values {
        buf.extend_from_slice(&v.to_bits().to_le_bytes());
        if buf.len() >= 1 << 16 {
            w.write_all(&buf)?;
            buf.clear();
        }
    }
    w.write_all(&buf)
}

/// Reads a raster written by [`write_raster`].
///
/// # Errors
///
/// [`io::ErrorKind::InvalidData`] if the input does not start with
/// [`MAGIC`], a string is not UTF-8 or the raster does not pass
/// [`Raster::check`]; [`io::ErrorKind::Unsupported`] for a format version
/// other than [`FORMAT_VERSION`]; [`io::ErrorKind::UnexpectedEof`] if the
/// input ends early, naming the part of the file. Arrays are read in chunks,
/// so dimensions that claim more than the input holds allocate no more than
/// about twice the input plus 64 KiB. Bytes after the last value are not
/// read.
pub fn read_raster(r: impl Read) -> io::Result<Raster> {
    let mut r = Reader::new(r, FORMAT);
    r.header(&MAGIC, FORMAT_VERSION)?;
    let name = read_string(&mut r, "name")?;
    let unit = read_string(&mut r, "unit")?;
    let rows = r.u32("number of rows")? as usize;
    let columns = r.u32("number of columns")? as usize;
    let layer_count = r.u32("number of layers")? as usize;
    if rows == 0 || columns == 0 || layer_count == 0 {
        return Err(r.invalid(format!(
            "invalid {FORMAT} file: a raster needs at least one row, column and layer, not \
             {rows}, {columns} and {layer_count}"
        )));
    }
    let latitudes_rad = r.f64s(rows, "latitudes")?;
    let longitudes_rad = r.f64s(columns, "longitudes")?;
    let pixels = rows.checked_mul(columns).ok_or_else(|| {
        r.invalid(format!(
            "the {FORMAT} file gives {rows} x {columns} pixels, more than this platform can \
             address"
        ))
    })?;
    let mut layers = Vec::with_capacity(layer_count.min(1 << 10));
    for l in 0..layer_count {
        layers.push(r.f64s(pixels, &format!("values of layer {l}"))?);
    }
    let raster = Raster {
        name,
        unit,
        latitudes_rad,
        longitudes_rad,
        layers,
    };
    raster
        .check()
        .map_err(|e| r.invalid(format!("invalid {FORMAT} file: {e}")))?;
    Ok(raster)
}

/// A string: its length (`u32`) and its UTF-8 bytes, the `part` of the
/// file.
fn read_string(r: &mut Reader<impl Read>, part: &str) -> io::Result<String> {
    let len = r.u32(&format!("length of the {part}"))?;
    let bytes = r.bytes(len as usize, part)?;
    String::from_utf8(bytes)
        .map_err(|_| r.invalid(format!("the {part} of the {FORMAT} file is not UTF-8")))
}

#[cfg(test)]
mod tests;
