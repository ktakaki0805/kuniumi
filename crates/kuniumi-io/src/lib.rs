//! File formats and image output.
//!
//! - [`colormap`]: colour maps from values to 8-bit sRGB ([`Rgb8`]):
//!   viridis (also on a square-root scale), a diverging map, an elevation
//!   map with a break at sea level and a categorical palette.
//! - [`render`]: equirectangular and orthographic (globe) maps of per-cell
//!   fields on a [`kuniumi_sphere::SphereGrid`].
//! - [`chart`]: bar charts of histograms and line charts, without text.
//! - [`png`]: compressed PNG encoding (8-bit RGB and 16-bit grey), through
//!   the `png` crate, for images that both humans and Claude Code look at.
//! - [`field_file`]: the `.kfield` binary format for one per-cell field, and a
//!   bit-exact fingerprint used by reproducibility tests.
//! - [`grid_file`]: the `.kgrid` binary format for the cell grid, every
//!   array bit for bit.
//! - [`raster`]: the `.kraster` binary format for reference data on a
//!   latitude–longitude grid, and its sampling onto the cells (ticket
//!   M4-08).
//! - [`world_dir`]: a world as a directory, written and read back: the grid
//!   (`grid.kgrid`), a `.kfield` file and a PNG map per field, the
//!   validation metrics (`metrics.txt` and `hypsometry.png`, from
//!   `kuniumi_sim::metrics`), the river map (`rivers.png`), and
//!   `world.json` with the metadata (through `serde_json`).
//!
//! Everything that touches the file system lives in this crate (and the CLI),
//! never in `kuniumi-sim`.

mod binary;
pub mod chart;
pub mod colormap;
pub mod field_file;
pub mod grid_file;
pub mod png;
pub mod raster;
pub mod render;
pub mod world_dir;

pub use colormap::Rgb8;
