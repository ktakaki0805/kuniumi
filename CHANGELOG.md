# Changelog

All notable changes to kuniumi are recorded here, following
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/). Nothing is released
before 1.0, so everything sits under *Unreleased*.

Besides Added, Changed, Fixed and Removed, each version has a **World-breaking**
section: every change after which an existing seed produces a different world
(`docs/conventions.md`, "World-breaking changes").

## [Unreleased]

### Added

- Cargo workspace: `kuniumi-math`, `kuniumi-sphere`, `kuniumi-world`,
  `kuniumi-sim`, `kuniumi-io`, `kuniumi-cli`.
- Deterministic random numbers (xoshiro256\*\* with named streams), `Vec3`, SI
  unit helpers.
- `SphereGrid` data structure with full validation and an octahedron test grid.
- `PlanetParams` with Earth defaults; tidally locked and stagnant-lid regimes
  reserved for v2.
- PNG writer and the `.kfield` field format with fingerprints.
- CLI commands `version`, `params`, `generate` (stub) and `test-image`.
- Determinism lints (`clippy.toml`) and cargo-deny configuration.
- Development environment in `mise.toml`: pinned Rust toolchains (development
  and MSRV 1.85.0), cargo-deny, and the tasks `format`, `check` and `ci`.
- CI workflow running the same mise tasks, with a weekly cross-platform
  determinism check.
- Design document, conventions, decisions, roadmap and tickets.
- Claude Code skills `implement-ticket` and `implement-all-tickets`, and the
  subagents `ticket-reviewer` and `ticket-implementer`.
- `kuniumi_math::det`: deterministic `sin`, `cos`, `sin_cos`, `tan`, `atan`,
  `atan2`, `asin`, `acos`, `exp`, `ln` and `pow` over the pure-Rust `libm`
  0.2.16 (pinned exactly), with accuracy, reference golden, special-value and
  output-fingerprint tests (M1-01).
- `tools/det_reference.py` and `tools/det_error.py`, the first development
  scripts (mpmath reference values and error measurement of `det`); Python
  3.14.10 pinned in `mise.toml`, packages in `tools/requirements.txt` (M1-01).
- `kuniumi_sphere::coords`: `from_lat_lon`, `lat_lon` (longitude in (−π, π],
  0 at the poles), the local frame `east` and `north` (defined at the poles as
  the limit along longitude 0), and `great_circle_rad`; and
  `Vec3::rotate_about` (Rodrigues' formula, right-hand rule, length kept
  within 1e-15 relative), all built on `det` and checked by output
  fingerprints; the example `rotate_length` measures the rotation's length
  change (M1-02).
- `kuniumi_sphere::predicates::orient3d` and `Orientation`: the exact sign of
  `det[b − a; c − a; d − a]` (`Positive` for a right-handed tetrahedron, the
  opposite of Shewchuk's sign), over Shewchuk's adaptive predicates from the
  `robust` crate 1.2.0 (pinned exactly); exact for coordinates that are zero or
  of magnitude in [2⁻²⁰⁰, 2²⁰⁰], checked against exact integer evaluations
  (M1-03).
- `kuniumi_sphere::points::fibonacci`: `n` jittered Fibonacci points on the
  unit sphere, the cell centres of the global grid: the golden-angle spiral
  `z = 1 − (2i + 1)/n`, `λ = i · π(3 − √5)`, each point moved in its tangent
  plane by an offset uniform over a disc of radius `jitter × √(4π/n)` and
  normalised; default jitter 0.35, clamped to [0, 0.45]; random numbers from
  the stream `grid/points` (two per point); `jitter = 0` gives the plain
  spiral bit for bit. Also `mean_spacing_rad`, and the example
  `point_spacing`, which measures the closest pair over many seeds (M1-04).
- `kuniumi_sphere::delaunay::triangulate`: the spherical Delaunay
  triangulation of unit vectors as their 3D convex hull, built in-house by
  randomised incremental construction with conflict lists (insertion order from
  the stream `grid/insertion`, Fisher–Yates). Returns `Triangulation`:
  `2n − 4` triangles counter-clockwise from outside and the triangle across
  each edge, in a canonical order (smallest index first, sorted), so the result
  depends only on the points, not on the seed. Every decision uses the exact
  `orient3d`; exact ties (co-circular points) are broken by the point indices
  with Simulation of Simplicity (Edelsbrunner and Mücke 1990), so degenerate
  inputs such as the cube give a valid triangulation. Rejects too few or too
  many points, non-unit points, duplicates, points that are not hull vertices,
  points closer than 1e-12 and points within a closed hemisphere
  (`DelaunayError`). 650,000 points take about 2.5 s in release (M1-05).
- `SphereGrid::fibonacci(cells, seed)`, the global grid: the jittered
  Fibonacci points (stream `grid/points`) and their Voronoi cells; and
  `SphereGrid::from_points(points, seed)` for any point set: the dual of the
  Delaunay triangulation, with circumcentres `normalize((b − a) × (c − a))` as
  Voronoi vertices, neighbour rings from walking the triangle fan around each
  centre (counter-clockwise, no angles), cell areas as sums of signed solid
  angles (Van Oosterom and Strackee 1983) of the fan triangles split at the
  midpoints of the Voronoi edges, and per neighbour pair the Voronoi edge
  length and the centre distance in radians, bitwise symmetric
  (`SphereGrid::edge_lengths_rad`, `SphereGrid::centre_distances_rad`).
  `BuildError` (including `Degenerate` for a cell without positive area and
  `Invalid` should a built grid fail `validate()`, which `from_points` always
  runs) and `MAX_CELLS` (CSR offsets in `u32`). 650,000 cells take about
  2.8 s in release; their areas sum to 4π within 1.5e-14 relative (M1-06).
- `SphereGrid::nearest(p, hint)`: the cell nearest to a point, the one with
  the largest computed `p · c`, ties to the lower index (the brute-force
  answer, whatever the hint), by a steepest-ascent walk on the neighbour
  graph from the hint and a search through near ties (within 1e-12
  relative) around its end, which also settles ties between co-circular
  cells that are not neighbours. `SphereGrid::locator()` builds a `Locator`
  of about `n/4` latitude/longitude buckets that supplies start cells for
  queries without a hint (`Locator::start`, `Locator::nearest`). A 2048 ×
  1024 map queried row by row on 650,000 cells takes about 0.09 s in
  release (M1-07).
- `kuniumi_io::colormap`: `Colormap::{Viridis, Diverging { centre },
  Elevation { sea_level }, Categorical}` and `Range::{Auto, Fixed}` (auto:
  the finite minimum and maximum). Viridis from 52 control points of the CC0
  table (within 0.62 of an 8-bit unit of the full table); diverging
  ColorBrewer RdBu (11 classes, blue low, white at the centre, the same scale
  on both sides); elevation with a hard break at sea level (blues below,
  greens and browns above, each side scaled separately); categorical
  ColorBrewer Paired (12 classes). Non-finite values are magenta
  (`NO_DATA`). Linear interpolation in `f64`, rounded half away from zero
  (M1-08).
- `kuniumi_io::render`: `equirect` and `orthographic` (globe) maps of a
  per-cell field, and `equirect_cells` and `orthographic_cells`, the cell
  under each pixel; one `SphereGrid::nearest` query per pixel from the
  previous pixel's cell. A 2048 × 1024 map of 650,000 cells renders in about
  0.1 s in release. The example `render_maps` writes test maps of every
  colour map (M1-08).
- `tools/colormap_tables.py` (the colour tables from their sources and test
  reference values) and `THIRD_PARTY.md` (M1-08).
- `kuniumi_world::Settings { cells }`, the generation settings, separate from
  the planet parameters: 650,000 cells by default, 1,000 to 715,827,884
  (`MAX_CELLS` of the grid); `Settings::validate` names an out-of-range
  setting with `ParamError::OutOfRange` (M1-09).
- The Grid stage, `kuniumi_sim::stages::grid::run`: `SphereGrid::fibonacci`
  with the settings' number of cells, random streams `grid/points` and
  `grid/insertion`; a golden test checks that 10,000 cells, seed 1 give
  exactly the fingerprints recorded in M1-06 (M1-09).
- `kuniumi grid --seed N --out DIR [--cells N] [--width PX]`: builds the
  grid and writes `cell_area.png` (equirectangular, area relative to the
  mean, diverging map), `cell_area_globe.png` (the same on a globe centred
  on 45° N, 180° E), `neighbors.png` (ring size, categorical) and
  `stats.txt` (cell count, area sum and its error against 4π, smallest,
  mean and largest area and their ratio, mean spacing, ring-size histogram,
  neighbour entries against `6n − 12`, build time) (M1-09).
- Conformance tests of the floating-point operations that rule 2 of the
  determinism conventions allows directly (`kuniumi-math/src/exact_tests.rs`:
  rounding, `%`, sign operations, comparisons, `min`/`max`/`clamp`, `sqrt`,
  `mul_add`, integer conversions, decimal formatting, at their hard cases
  with hand values), and a check that the reduction `(i · g) % 2π` in
  `points` is exact for every point of a 650,000-point spiral (M1-10).
- Example `jitter_survey` in `kuniumi-sphere`: for a grid size, a seed and
  a list of jitters, the spread of cell areas, the closest centres, the
  explicit diffusion limit, the ring sizes and hexagon shares by latitude,
  and the path bias of steepest-descent drainage on a uniform slope, with
  tests of the path bias against hand values (M1-11).
- A test of the example `jitter_survey`: its steepest-descent receiver takes
  the longer of two steps when that step is the steeper, which a receiver
  chosen by the drop over the squared step length fails; the example's
  documentation lists all six of its tests (M1-12).
- The stage runner `kuniumi_sim::pipeline::run`: validates the inputs, runs
  the Grid stage, then every later stage of `StageId::PIPELINE` in order from
  a table of implementations (`pipeline::implementation`, `StageFn`), with
  progress 0, the stage's own reports and 1 per stage, a debug check that
  every output is finite and every class field holds class ids, and the
  stage's name appended to `World::stages`;
  it stops at the first missing stage with `SimError::NotImplemented`, or
  with `Settings::allow_partial` returns the world built so far.
  `kuniumi_sim::next_stage` names the stage a partial world stopped at;
  `SimError::Field` reports a stage output the world rejects (M2-01).
- `World::add_field`, `World::add_class_field` and `World::field_mut`;
  `FieldKind::{Quantity, Class}` and `Field::kind`; `FieldError` (invalid
  name, duplicate, wrong length, a class value that is not an integer in
  [0, 2⁵³)); field names are `[a-z][a-z0-9_]*` and not a Windows device
  name (`con`, `nul`, `com1`, …). `World` records its
  `settings` and the `stages` that have run (M2-01).
- The Grid stage adds the fields `cell_area` (sr) and `neighbor_count`
  (class) (`stages::grid::add_fields`) (M2-01).
- `kuniumi_io::world_dir::write(dir, &world)`: a `.kfield` file and a
  2048 × 1024 equirectangular PNG per field (categorical palette for class
  fields, viridis otherwise), then `world.json` (format version 1: generator
  version, seed, settings, planet parameters, sea level, stages, fields with
  units and kinds), through serde mirror structs (`WorldJson`) with `serde`
  1.0 and `serde_json` 1.0 (feature `float_roundtrip`, so every `f64` parses
  back bit for bit); the same world gives the same bytes; an existing
  `world.json` is removed before the fields are written, so a failed rewrite
  leaves none behind (M2-01).
- The Tectonics stage (one-shot plates), `kuniumi_sim::stages::tectonics`:
  `partition` divides the cells into `Settings::plate_count` connected
  plates by growth from seed cells at least `0.4 √(4π/K)` rad apart, with a
  growth rate per plate uniform in [1, 3) and a slowness per cell
  `exp(3 (u − ½))` (multi-source Dijkstra, heap ordered by priority, cell
  and plate; stream `tectonics/partition`); `euler_poles` gives each plate a
  uniformly random axis and an angular speed at which its fastest cell
  moves at a log-uniform 1 to 10 cm/yr (stream `tectonics/poles`);
  `EulerPole::velocity_m_s` is `ω × r`. The stage adds the fields
  `plate_id` (class), `plate_velocity_east` and `plate_velocity_north`
  (m/s) (M2-02).
- `Settings::plate_count` (default 12, valid 2 to 64, rejected by name
  otherwise), recorded in `world.json` as `settings.plate_count` (M2-02).
- Continents and plate boundaries in the Tectonics stage
  (`kuniumi_sim::stages::tectonics`): `continents` grows one continental
  blob per plate (random seed cell, growth rate uniform in [1, 3), slowness
  per cell `exp(3 (u − ½))`, confined to its plate; stream
  `tectonics/continents`) on plates taken in random order until they cover
  twice the continental area, and stops when the area reaches
  `PlanetParams::continental_crust_fraction` (within one cell);
  `boundaries` classifies every cell next to another plate as convergent,
  divergent or transform (`BoundaryType`) from the relative velocity of the
  two plates across a boundary normal summed along the boundary within
  0.08 rad (`NORMAL_WINDOW_RAD`), with a 45° threshold, and gives its
  convergence rate (m/s, positive when the plates approach) and the plate
  across. The stage adds the fields `crust_type` (class: 0 oceanic, 1
  continental), `boundary_type` (class: 0 none, 1 convergent, 2 divergent,
  3 transform) and `convergence_rate` (m/s) (M2-03).
- The one-shot crust in the Tectonics stage
  (`kuniumi_sim::stages::tectonics::crust`): `nearest_sources` (multi-source
  Dijkstra inside each plate, edges of centre distance × radius, heap
  ordered by distance, cell and source); ocean-floor age = distance to the
  nearest divergent cell of the plate ÷ its half spreading rate, capped at
  180 Myr (continental crust 180 Myr); oceanic crust 7 km; continental crust
  35 km, thickened at collisions by up to 35 km (`min(1, c / 5 cm/yr)`,
  full to 200 km from the front, cosine taper to 0 at 400 km, both plates)
  and into arcs of up to 50 km peaking 200 km inland of subduction fronts;
  rock uplift `0.1 c` (collisions) and `0.03 c` (arcs) times the same
  profiles, at most 10 mm/yr, on continental crust only; trenches on the
  oceanic side of subduction boundaries (the older floor where ocean meets
  ocean). The stage adds the fields `crust_thickness` (m), `crust_age` (s),
  `uplift_rate` (m/s) and `trench` (class) (M2-04).
- The Crust stage (`kuniumi_sim::stages::crust`), the first relief: ocean
  floor at the depth of its age after Parsons & Sclater (1977),
  `2500 + 350 √t` and `6400 − 3200 e^(−t/62.8)` m (`t` in Myr), switched
  where the two curves meet (26.27 Myr, 4,294 m; `OceanDepth`, found by
  bisection); trench cells at 8 km below the datum (`TRENCH_DEPTH_M`);
  continental crust by Airy isostasy, `(T − 35 km)(ρ_m − ρ_c)/ρ_m + 300 m`
  with 2,800 and 3,300 kg/m³ (`continental_height_m`; gravity cancels, so
  the surface gravity is not used); the sea level that holds
  `ocean_volume_m3` (`sea_level_m`, bisection on the volume
  `water_volume_m3`; with no water the lowest height, with more water
  than the basins hold a layer over the whole planet). The stage adds the
  field `surface_height` (m) and sets `World::sea_level_m`. With Earth's
  parameters the land fraction is 28.2–30.1 % at 10,000 cells (seeds
  1–10) and 28.7–31.4 % at 650,000 cells; it takes 0.03 s at 650,000
  cells (M2-05).
- `tools/crust_reference.py`: mpmath reference values of the depth curve
  and Airy isostasy for the tests of the Crust stage (M2-05).
- `kuniumi_sim::metrics`, the first validation metrics of the design
  (検証方法), area-weighted over the cells with heights relative to the
  sea level (a cell below it is ocean, every other cell land): the land
  fraction, the mean land elevation and ocean depth, the lowest and
  highest elevation, percentiles (`percentiles_m`, the lower quantile, at
  `PERCENTILES`), the elevation histogram in 100 m bins from the sea level
  (`Hypsometry`, `HYPSOMETRY_BIN_M`) with its land and ocean modes, the
  valley between them and whether the two peaks are separate (the valley
  holds at most `VALLEY_RATIO` = ½ of the smaller mode), all in
  `ElevationMetrics`, and Earth's approximate values (`metrics::earth`).
  With Earth's parameters at 650,000 cells (seeds 1–10) every histogram
  has two separate peaks: land modes +0.95 to +1.15 km (Earth about
  +0.1 km) and ocean modes −5.15 to −5.35 km (Earth about −4.5 km) (M2-06).
- `kuniumi_io::chart::histogram`: bar charts drawn into RGB pixel buffers,
  without text, with grid lines, axes and vertical markers (M2-06).
- `tools/hypsometry_reference.py`: the metrics of a world directory with
  exact rational arithmetic, for the tests of `metrics.txt` (M2-06).
- `kuniumi-config`: settings files in TOML (D-15), through `toml` 1.2.1 and
  `serde` (not pinned). `load` reads `[planet]` (`PlanetParams`) and
  `[generation]` (`Settings`): each quantity under its SI key or one
  human-unit key (`radius_km`, `rotation_period_h`, `obliquity_deg`,
  `orbital_period_days`, `ocean_volume_km3`, `surface_pressure_bar`), not
  both; missing keys take Earth's values and the default settings; values
  are checked by `validate`. `ConfigError` names the key and the number as
  written, or the line and column for malformed TOML, unknown tables and
  keys and wrong types. `write` writes every field with its SI key, and
  `load` reads it back bit for bit (M2-07).
- `kuniumi_math::units`: `hours_to_s`, `days_to_s`, `km_to_m`, `km3_to_m3`,
  `bar_to_pa` and their constants (M2-07).
- `kuniumi generate --planet FILE` reads a settings file; `--cells` replaces
  the file's `cells` and no longer has a default of its own (M2-07).
- The mise task `doc`: `cargo doc --workspace --no-deps --locked` with
  warnings as errors (`RUSTDOCFLAGS="-D warnings"`). `mise run check`, and
  so `mise run ci`, runs it, and so does the `lint` job of the CI workflow
  (M2-09).
- `kuniumi_io::world_dir::read` and `ReadError`: a world directory read
  back into the `World` that was written, bit for bit: the metadata from
  `world.json`, the grid from `grid.kgrid`, every listed field from its
  `.kfield` with the kind of `world.json`. Every file is checked, and each
  error names it: `Io` (missing or unreadable), `Version` (a format version
  this build does not read) or `Invalid` (`world.json` not JSON of the
  layout written, with an object for each struct, a string for each enum
  and no unknown keys, with serde_json's line and column; invalid or
  repeated field
  names; truncated files, naming the part; bytes after the end; a field
  file with another name, unit or number of values, or a class field with
  values that are not class ids; an invalid grid). Parameters, settings and
  the generator version are not checked. A 650,000-cell world reads in
  0.15 to 0.17 s (release, page cache warm), against 2.85 s to rebuild
  its grid (MV-01).
- `kuniumi_io::grid_file`: the `.kgrid` format (magic `KUNIGRD\0`, version
  1), every array of a `SphereGrid` bit for bit; `read_grid` validates the
  grid with `SphereGrid::from_parts` (MV-01).
- The example `read_world` of `kuniumi-io`: the load time of a world
  directory, and with a second directory the world written again and
  compared file by file (MV-01).
- `kuniumi-viewer`, a new crate and command: a world directory as an
  interactive 3D globe through `wgpu` 30 and `winit` 0.30. Each Voronoi cell
  is a fan of triangles from its centre to its Voronoi vertices (Voronoi
  vertices shared bit for bit, so the surface has no cracks; 3.9 million
  triangles for 650,000 cells), coloured as the field's PNG map
  (`world_dir::map_colours`). Drag to turn, wheel to zoom, Left/Right for
  the field, Up/Down for the relief exaggeration (0 to 100, default 20), S
  for the translucent sea-level surface, R to reset, Esc or Q to quit.
  `--screenshot` renders one frame into a PNG without a window and
  `--benchmark` times the frames, in the window or `--offscreen`. A
  650,000-cell world loads in 0.3 s and is drawn in 1.0 ms on an RTX 3060
  Ti, presented at the display's 60 Hz (MV-02).
- Cell picking in `kuniumi-viewer`: the cell under the cursor is found on
  the globe's triangles as they are drawn (relief and occlusion included,
  front faces only) and highlighted in inverted colours; a click prints its
  id, latitude and longitude, every field's value with its unit and the
  legend of the layer shown. `--screenshot` with `--cursor <x>,<y>` picks,
  highlights, marks and prints the cell under a pixel. A pick on a
  650,000-cell world takes under 0.5 ms (MV-04).
- A panel over the globe of `kuniumi-viewer`, at the top left on a
  translucent background: the text of the cell under the cursor (or "no
  cell under the cursor"), the layer shown with its legend, and the legend
  as a colour bar in the layer's colours with its range written under it.
  Text is drawn with an 8 × 8 bitmap font ported from the public-domain
  font8x8 (U+0020 to U+007E and the degree sign; other characters as `?`)
  by a second pipeline, at an integer scale following the window's scale
  factor; lines wrap at 64 columns or the window's width. P shows and
  hides it; `--screenshot` with `--cursor` draws it at scale 1, and
  screenshots without `--cursor` are unchanged. `tools/font8x8_table.py`
  prints the font's tables from their source (MV-06).
- `kuniumi-viewer` in the browser: built for `wasm32-unknown-unknown`
  (`mise run web`, with `wasm-bindgen-cli` 0.2.130 and the wasm32 target
  pinned in `mise.toml`) and served on `http://127.0.0.1:8000/` by
  `mise run web-serve`, a page opens the world directory the user picks or
  drops, read in the browser, and shows it with the native viewer's layers,
  relief, sea, picking and panel, through WebGPU or, where the browser has
  none, WebGL2 (`?backend=webgl` or `webgpu` forces one). A 650,000-cell
  world loads in 1.0–1.5 s and takes 0.54 GB (WebGPU) to 0.59 GB (WebGL2) of
  WebAssembly memory. `mise run web-check`, part of `mise run check`, lints
  and documents the browser build (MV-03).
- `world_dir::read_with`: reads a world directory through any reader of its
  files, such as the bytes a browser hands over; `world_dir::read` is
  `read_with` on the file system (MV-03).
- `kuniumi_sim::drainage::Drainage`, the drainage graph on the global grid:
  `build(grid, height_m, sea_level_m, radius_m)` sends each land cell to the
  lower neighbour of steepest slope `(h_i − h_j)/(d_ij R)` (ties to the lower
  index); ocean cells (`h ≤` sea level) are outlets and land cells without a
  lower neighbour pits, both their own receivers; donors in CSR form,
  ascending; a breadth-first stack from the base levels (in index order)
  through the donors, each cell after its receiver. `accumulate` sums a
  quantity per cell downstream in reverse stack order: drainage area (m²)
  from the cell areas, discharge (m³/s) from precipitation times area.
  O(n): 11 ms for an Earth world of 650,000 cells, 25 ms for random
  heights, in release (M3-01).
- `kuniumi_sim::drainage::fill_depressions`, depression routing by
  Priority-Flood (Barnes, Lehman & Mulla 2014) seeded from the ocean cells:
  a min-heap keyed by (height via `total_cmp`, cell index) raises every
  closed depression to its spill level plus a gradient of one ULP per step
  of the flood, so that `Drainage::build` on the filled surface leaves no
  pit and every land cell drains to the ocean; cells that already descend
  to the ocean keep their heights bit for bit, and on land without ocean
  the lowest cell is the one outlet. `depression_depth_m` gives
  `h_fill − h` (m) for the lakes. Fill plus routing: 56 ms for an Earth
  world of 650,000 cells, 220 ms for random heights, in release (M3-02).
- River incision against uplift, `∂h/∂t = U − K Qᵐ S` (n = 1), solved
  implicitly along the drainage stack after Braun & Willett (2013):
  `kuniumi_sim::stages::erosion::incise` (one step on a network given as
  slices), `receiver_distances_m` and the driver `erode`, which per step
  fills the depressions, routes on the filled surface, accumulates the
  discharge from the precipitation and erodes the original surface, and
  reports progress per step. Rivers grade to the water surface (the sea
  level, or a lake's surface), cells under a lake are only uplifted, and
  every eroded cell ends strictly above its receiver's water surface for
  any time step; ocean cells are fixed. `kuniumi_world::ErosionSettings`
  (erodibility K = 7.5 × 10⁻¹⁰ m^(1−3m) s^(m−1), discharge exponent
  m = 0.45, time step 10⁴ yr, 1,000 steps; `validate`) and the placeholder
  precipitation of 1 m/yr. About 90 ms per step for an Earth world of
  650,000 cells, in release. The Erosion stage is wired into the pipeline
  by M3-05 (M3-03).
- `kuniumi_sim::operators`: `Laplacian`, the finite-volume Laplacian of the
  spherical grid (flux `κ (u_j − u_i)/(d_ij R) · ℓ_ij R` across each
  Voronoi edge, the weights `ℓ/d` symmetric bit for bit; `apply` gives
  `∇²u` cell by cell, consistent only where the Hessian is isotropic: for
  `u = z` the largest error is 1.2 %, 0.40 % and 0.13 % of `2/R²` at 10⁴,
  10⁵ and 10⁶ cells, for degree-2 harmonics about 3 % RMS at every size,
  while the implicit step's solutions converge at second order in the
  spacing), and `implicit_step`, one backward-Euler step of `∂u/∂t = κ ∇²u`
  on the free cells with the others fixed (Dirichlet), solved by the
  conjugate gradient method preconditioned by the diagonal, dot products in
  index order, relative residual 1e-12 (`SOLVER_TOLERANCE`), at most
  10,000 iterations (`SOLVER_MAX_ITERATIONS`), reported in `Solve`; stable
  for any step (tested to 10⁸ times the explicit limit); on a closed domain
  `Σ a u` kept within rounding (M3-04).
- Hillslope diffusion `K_d ∇²h` in the erosion step:
  `kuniumi_sim::stages::erosion::diffuse` diffuses the land cells, the
  ocean a fixed boundary seen at the sea level, so land stays land;
  `kuniumi_world::ErosionSettings::diffusivity_m2_s` (`K_d`, default
  5 × 10⁻³ m²/yr, the mean of 34 sites of McKean et al. 1993, finite and
  not negative). About
  13 ms per step for an Earth world of 650,000 cells, in release (M3-04).
- `kuniumi_world::Settings::erosion`, the `ErosionSettings` of a world,
  defaulting to `ErosionSettings::default()`, checked by
  `Settings::validate` after the cells and the plate count and recorded in
  `world.json` (`settings.erosion`, `kuniumi_io::world_dir::ErosionJson`).
  Settings files have the table `[generation.erosion]`: `erodibility`,
  `discharge_exponent`, `diffusivity_m2_s` or `diffusivity_m2_yr`,
  `time_step_s` or `time_step_yr` (Julian years) and `steps`, each error
  naming its key; `kuniumi params` prints the table, and `kuniumi generate
  --planet` takes it from the file. `kuniumi_math::units::years_to_s` and
  `m2_per_year_to_m2_per_s` (M3-07).
- The Erosion stage in the pipeline: `kuniumi_sim::stages::erosion::run`
  erodes `surface_height` with the world's `Settings::erosion`, its
  `uplift_rate` and a uniform placeholder rain of 1 m/yr, and adds the
  rivers of the final surface, routed across its closed depressions
  (`routed_drainage`, `Rivers`): `drainage_area` (`m^2`), `discharge`
  (`m^3/s`) and `depression_depth` (`m`). The default 1,000 steps take
  about 107 s of the 112 s that `kuniumi generate` needs at 650,000 cells,
  in release (M3-05).
- `kuniumi_sim::pipeline::Implementation` (`Stage`, `Skipped`, `Missing`)
  and `pipeline::next_stage`: the runner passes over a skipped stage
  without a report or an entry in `World::stages`; the Climate stage is
  skipped until it exists (M3-05).
- `rivers.png` in world directories with `discharge`
  (`kuniumi_io::world_dir::river_colours`, `RIVERS_FILE`): the rivers over
  the elevation map, their colour mixed in by the logarithm of the
  discharge, from the larger of 10⁻³ of the largest discharge on land and
  five times the smallest up to the largest (M3-05).
- Drainage metrics, `kuniumi_sim::metrics::DrainageMetrics` (`new`,
  `with_min_cells`, `of_world`, `heights_in_limits`, `radius_in_limits`):
  on the drainage graph
  of the final surface routed across its depressions (land `h > z`), the
  main-stream lengths (`main_stream_lengths_m`, the longest flow path up to
  a source), the least-squares fit of Hack's law `L = c A^h` over the land
  cells draining at least `HACK_MIN_CELLS` = 100 mean cell areas
  (`HackFit`), the largest drainage area on land and the exceedance of the
  drainage areas at 1, 2 and 5 × 10^k m² (`exceedance`, `Exceedance`);
  `earth::HACK_EXPONENT` (0.6) and `earth::AREA_EXCEEDANCE_EXPONENT`
  (0.43). For Earth's defaults at 650,000 cells, `h` = 0.509–0.525 over
  9,000–10,000 basins for seeds 1–5 (M3-08).
- The initial roughness of the Erosion stage,
  `kuniumi_sim::stages::erosion::roughen`, `ROUGHNESS_STREAM`
  (`erosion/roughness`) and `INITIAL_ROUGHNESS_M` (1 m): every land cell
  raised by `A u`, `u` uniform in [0, 1) drawn per cell in index order,
  the ocean unchanged (M3-06).
- `PlanetParams::perihelion_longitude_rad`, the astronomical longitude of
  perihelion `ϖ` (Earth 102.94°, perihelion on about 3 January), checked
  in `[0, 2π]` by `validate`; in settings files as
  `perihelion_longitude_rad` or `perihelion_longitude_deg`, and in
  `world.json` (M4-01).
- `kuniumi_sim::stages::climate::insolation`: the daily-mean insolation at
  the top of the atmosphere (Berger 1978; `daily_mean_insolation_w_m2`,
  exactly 0 in polar night), the orbit (`Orbit`: the star's longitude at a
  time of year through Kepler's equation, `eccentric_anomaly_rad`, the
  declination and `(a/r)²`), and the monthly means of every cell
  (`MonthlyInsolation`, `monthly_insolation`): twelve months of equal
  length with the northern spring equinox at 79.5/365 of the year (PMIP),
  integrated over the star's longitude in sub-steps of at most 0.5°. For
  Earth the annual means are 415.59 W/m² at the equator and 172.35 W/m²
  at the poles, the global mean `S/4 (1 − e²)^−½`; 650,000 cells take
  about 2 s. Not yet used by the pipeline (M4-01).
- `tools/insolation_reference.py`: reference values of the insolation by
  integration in time (mpmath) (M4-01).
- `kuniumi_sim::operators::Laplacian::solve`: `(M + c L) u = b` with a
  positive mass per cell, by the preconditioned conjugate gradient method of
  `implicit_step`, whose loop both now share (its results are unchanged bit
  for bit) (M4-02).
- `kuniumi_sim::stages::climate::energy_balance`: the seasonal 2D energy
  balance of North, Cahalan & Coakley (1981) on the grid
  (`EnergyBalanceParams`, `EnergyBalance`, `monthly_temperature`): outgoing
  radiation `A + B (T − 273.15 K)`, heat diffusion `D` on the unit sphere
  scaled with pressure and rotation as Williams & Kasting (1997), the heat
  capacity of a column of air over land and of a 75 m mixed layer at sea,
  the albedo of ocean, land and snow or ice (a ramp from 0 to −10 °C at the
  surface), the lapse rate of 6.5 K/km on land, four backward-Euler
  sub-steps a month, run from the warmest annual-mean state with an annual
  correction to a periodic state (10⁻³ K a year; at most 100 years, after
  which a slow planet is returned unconverged). `A` = 202.7 W/m² and
  `D` = 0.583 W m⁻² K⁻¹ calibrated on the Earth-parameter world of seed 1
  (40,000 cells) against North & Coakley's observed sea-level temperature:
  every 10° band within 3.8 K, global mean surface temperature 287.96 K;
  about 45 s on 40,000 cells. Not yet used by the pipeline (M4-02).
- `kuniumi_sim::operators::Gradient`: the least-squares gradient of a cell
  field in each cell's east/north frame (weights `1/θ²`, first-order
  accurate on the jittered grid, a constant gives exactly 0) (M4-03).
- `kuniumi_sim::stages::climate::circulation`: monthly sea-level pressure
  and surface winds (`CirculationParams`, `Cells`, `ZonalFit`,
  `CirculationModel`, `surface_wind`, `monthly_circulation`). Pressure belts
  (equatorial low, subtropical highs, subpolar lows, polar highs; Earth
  1010, 1018, 1000 and 1015 hPa, provisional) whose Hadley edge and cell
  width scale as `30° / √(Ω a / Ω⊕ a⊕)` (Held 2000; Rhines 1975), an odd
  number of cells per hemisphere (8 h: 5, Earth: 3, 240 h: 1); the pattern
  follows the thermal equator, the warmest latitude of a Legendre fit of
  the month's sea-level temperature (within ±60°); thermal lows and highs
  from the hydrostatic factor `exp(h (T̄/T − 1))`, `h` = 0.36; the global
  mean kept at the surface pressure; winds from the balance of pressure
  gradient, Coriolis force and linear friction (`r` = 4.8 × 10⁻⁵ s⁻¹: 21–30°
  across the isobars at 35–60° on Earth, straight down the gradient at the
  equator). Earth's annual zonal mean: trades to 25°, westerlies at 35–60°.
  About 0.9 s for twelve months at 650,000 cells. Not yet used by the
  pipeline (M4-03).
- `kuniumi_sim::sparse`: a sparse matrix by rows (`SparseMatrix`) and
  BiCGSTAB with the Jacobi preconditioner (`bicgstab`, van der Vorst 1992),
  restarted on a breakdown, for non-symmetric systems (M4-04).
- `kuniumi_sim::stages::climate::ocean`: ocean basins and land masses
  (`OceanBasins`), the annual-mean wind stress of the bulk formula
  (`annual_wind_stress`, `C_D` = 1.2 × 10⁻³) and the wind-driven currents of
  a Stommel (1948) model per basin (`OceanParams`, `OceanModel`,
  `OceanCurrents`, `ocean_currents`): `r ∇²ψ + β ∂ψ/∂x = curl τ / (ρ₀ H)`
  by finite volumes with exact β fluxes through the Voronoi edges and
  Scharfetter–Gummel exponential fitting, `ψ` constant along each coast
  (one land mass of a basin at 0, the others by the island rule, so that
  circumpolar channels carry their current), `r` = 2 × 10⁻⁶ s⁻¹ (a 100 km
  Stommel layer), `H` = 1,000 m (provisional). Outputs the streamfunction,
  the transports through every Voronoi edge (exactly zero through coasts)
  and the currents east and north. Earth: clockwise subtropical gyres in
  the north and counter-clockwise ones in the south, with western boundary
  currents; about 0.7 s on 40,000 cells and 37 s on 650,000. Not yet used
  by the pipeline (M4-04).
- `kuniumi_sim::stages::climate::ocean::monthly_wind_stress`: the bulk
  formula's stress of each month; `annual_wind_stress` is now its mean, bit
  for bit as before. `kuniumi_sim::sparse::SparseMatrix::with_diagonal`
  (M4-05).
- `kuniumi_sim::stages::climate::sea_surface`: the monthly sea-surface
  temperature (`SeaSurfaceParams`, `ekman_transport_m2_s`,
  `coastal_upwelling_m3_s`, `SeaSurfaceModel`, `SeaSurfaceBudget`,
  `SeaSurface`, `monthly_sea_surface_temperature`): the energy balance of
  M4-02 with two source terms in its implicit sub-steps (no operator
  splitting, solved by BiCGSTAB): upwind advection of the temperature by
  the transports of the M4-04 currents in flux form (heat conserved edge
  by edge), and coastal upwelling, the Ekman transport
  `(r_E T − f k × T) / (r_E² + f²)` (`r_E` = (2 days)⁻¹, Zebiak & Cane
  1987) that leaves a coastal cell through its open edges, month by month,
  bringing water colder by `κ (T − T_fz)` (`κ` = 0.3, provisional;
  `T_fz` = −1.8 °C) whose heat is returned to the ocean by area (exactly,
  by the Sherman–Morrison formula). `A` = 202.6 W/m² and
  `D` = 0.508 W m⁻² K⁻¹ refitted for the model with currents on the
  Earth-parameter world of seed 1 (40,000 cells: `P₂` −27.97 K, mean
  surface temperature 287.99 K). Earth: the subtropical west coasts of the
  continents 0.8–1.3 K colder than the east coasts, the eastern sides of
  the oceans at 45–65° 2.0–3.7 K warmer than the western sides; periodic in
  12 years, about 61 s on 40,000 cells. Not yet used by the pipeline
  (M4-05).
- `kuniumi_sim::stages::climate::moisture`: the monthly precipitation,
  evaporation and column water vapour (`MoistureParams`, `MoistureModel`,
  `MoistureMonth`, `MoistureStep`, `WaterBudget`, `Moisture`,
  `monthly_moisture`; `saturation_vapour_pressure_pa`,
  `boiling_temperature_k`, `vapour_scale_height_m`). The column vapour is
  carried by the surface winds of M4-03 in upwind flux form (water
  conserved edge by edge), the divergent part of the wind carrying half the
  column (`δ` = 0.5, the vertical vapour contrast of the trade-wind
  boundary layer); the ocean evaporates by the bulk formula with the
  sea-surface temperature of M4-05 (`C_E` = 1.2 × 10⁻³, a gust speed of
  2 m/s, provisional), the land re-evaporates 60 % of its precipitation;
  it rains the excess over 85 % of the column's saturation (Clausius–
  Clapeyron at the surface temperature, so that high ground holds less) in
  4 hours, the vapour that the net convergence brings, and the vapour lifted
  by the upslope wind (`ε_o` = 0.75, provisional). Four implicit sub-steps a
  month, the threshold by the primal–dual active set method, BiCGSTAB.
  Earth's world (seed 1, 40,000 cells): 1.05 m/yr and 24.6 kg/m² of
  precipitable water; 10° S–10° N 3.9 times the global mean, 20–30° 0.03
  times; the west coasts of 40–60° 5.6–9.2 times the interior; windward
  slopes 7.1 times the lee; the year's budget closed within 10⁻¹³;
  periodic in 3 years. Not yet used by the pipeline (M4-06).
- `kuniumi_sim::multigrid`: smoothed-aggregation algebraic multigrid
  (Vaněk, Mandel & Brezina 1996) for the M-matrices of the climate model,
  deterministic (aggregation in index order, Gershgorin-damped prolongator
  smoothing, Galerkin coarse operators, Gauss–Seidel V-cycle, dense LU on
  the coarsest level): `Multigrid` (`new`, `with_prolongators_of` for a
  non-symmetric matrix with a symmetric one's prolongators, `apply`,
  `levels`, `level_sizes`, `operator_complexity`), `conjugate_gradient` and
  `bicgstab` preconditioned by one V-cycle; `Laplacian::matrix`, the matrix
  of `Laplacian::solve` as a `SparseMatrix`. Its iterations hardly grow with
  the grid (12, 14 and 15 for the energy balance's sub-step on 2,500,
  10,000 and 40,000 cells; 13–14 on 650,000, where the Jacobi
  preconditioner needed 662) (M4-09).
- `kuniumi_sim::sparse`: `downwind_order`, the order of the rows of an
  upwind matrix in which every cell follows the cells that flow into it
  (Kahn's topological sort, closed streamlines cut where the inflow left
  behind is the smallest share of the diagonal, ties by index);
  `SparseMatrix::permuted`, a matrix renumbered in an order; and
  `bicgstab_gauss_seidel`, BiCGSTAB preconditioned by one Gauss–Seidel
  sweep in row order, which solves an acyclic upwind system in one
  iteration. `moisture::NONLINEAR_SWEEPS` (40),
  `MoistureMonth::downwind_order` and `MoistureStep::active` (M4-14).
- The Climate stage (`kuniumi_sim::stages::climate::run`), in the pipeline
  after the Crust stage: the models of M4-02 to M4-06 composed once, in the
  order of the design and as they were calibrated (`climate`, `Climate`):
  the energy balance without currents, its winds, their currents, the sea
  surface with them, the moisture, each to its own periodic state. Its 30
  fields: `temperature_annual`, `temperature_m01` … `temperature_m12` (K,
  monthly-mean surface temperature; over the ocean the sea-surface
  temperature), `precipitation_annual`, `precipitation_m01` …
  `precipitation_m12` (m/s), the annual-mean surface wind `wind_east`,
  `wind_north` and the currents `current_east`, `current_north` (m/s); the
  constants of their names and `PROGRESS`. Earth (seed 1, 10,000 cells):
  288.98 K and 0.93 m/yr; on 650,000 cells the stage takes about 11
  minutes. The Erosion stage keeps its uniform 1 m/yr until M4-19 (M4-07).
- Warnings of the stages: `kuniumi_world::Warning` (the stage's stable
  name and a one-line message) and `World::warnings`, in the order raised;
  the pipeline starts a world without warnings and, in debug builds,
  checks that a stage's warnings name it. The Climate stage adds one for
  each model that did not settle (`Climate::warnings`): the energy balance
  without currents or the sea surface not periodic after its 100 years
  (with the last change, as a climate that may be in transition), a
  basin's currents not solved to the tolerance, the moisture not periodic
  after its 10 years, sub-steps of the moisture whose active set did not
  settle, and solves of the moisture that failed. Of the planets of the
  bounds tests (1,000 cells, seed 3), corners 56–59 warn of the energy
  balance, 57 and 59 of the sea surface, 11 dry corners at 13,000 km of the
  moisture; Earth has none. `kuniumi generate` prints each as
  `warning: <stage>: <message>` on the standard error (M4-16).
- `stages::climate::coupling` (M4-17): `coupled_sea_surface` and its
  result `Coupled`, the coupled periodic state of the sea surface, the
  winds and the currents, the design's loop (気候モデル / 計算の流れ):
  after each year of the sea surface with currents and upwelling, the
  circulation of that year's monthly temperatures, the currents of its
  annual stress and the upwelling of its monthly stress, until no monthly
  mean sea-level temperature changes by more than 10⁻³ K from the year
  before (at most 100 years), with the balance step of M4-15 after each
  year. Earth settles in 11 or 12 years on 10,000 to 650,000 cells.
- `CirculationParams::smoothing_length_m` and `SMOOTHING_LENGTH_M`
  (1,000 km for every planet), `circulation::SMOOTHING_TOLERANCE` and
  `SMOOTHING_MAX_ITERATIONS` (M4-17).
- `coupling::RELAXATION` (1/3) and `Coupled::relaxed_from_year`, the
  first year of the coupled loop driven by relaxed temperatures, none
  where the loop never oscillated, as on Earth (M4-20).
- `ZonalFit::warm_centre_rad` and `circulation::THERMAL_EQUATOR_BAND_K`
  (2 K), the thermal equator as the warm centre of a month's zonal-mean
  temperature, and `tools/thermal_equator_reference.py`, its mpmath
  reference values (M4-21).
- `moisture::BALANCE_MASS` (10⁻⁹), the mass of the year's operator of the
  moisture's balance step, and `tools/moisture_step_reference.py`, the
  mpmath reference values of the step on a cell alone (M4-22).
- `insolation::daily_zenith_cosine`, `MonthlyInsolation::zenith_cosines` and
  `insolation::monthly_zenith_cosine`: the insolation-weighted mean cosine
  of the sun's zenith angle by day, `∫ cos² z dh / ∫ cos z dh`, and by
  month, the days weighted by their insolation (Cronin 2014), 0 in polar
  night; `EnergyBalance::free_albedos`, the ice-free albedo of each cell
  in a month; and `tools/zenith_albedo_reference.py`, the mpmath reference
  values of the cosines and the constants of the zenith angle law (M4-10).
- `SparseMatrix::symmetric_part`, `(A + Aᵀ)/2` with the diagonal kept,
  bit for bit symmetric, for the ocean's multigrid (M4-25).
- `Multigrid::unsmoothed`: the hierarchy of unsmoothed (plain) aggregation,
  the aggregates of `Multigrid::new` with the tentative prolongators and
  their Galerkin coarse operators, cycled as a W-cycle (`multigrid`,
  "Unsmoothed aggregation and the W-cycle"); with
  `Multigrid::with_prolongators_of` the coarse levels of an M-matrix whose
  rows sum to at least zero stay such M-matrices, whose Gauss–Seidel sweeps
  converge however strongly an advection dominates. And
  `ocean::UNSMOOTHED_MAX_ITERATIONS`, 500 (M4-27).
- Sea ice in the energy balance (`energy_balance`, "Sea ice"; M4-11):
  `EnergyBalanceParams::sea_ice_latent_heat_j_m2` and
  `SEA_ICE_LATENT_HEAT_J_M2` (3.79 × 10⁸ J/m², the latent heat of 1.24 m of
  sea ice), `sea_ice_heat_capacity_j_m2_k` (`C_air + L_ice / 10 K`, Earth
  4.83 × 10⁷ J m⁻² K⁻¹, the `9.2 C_l` of North, Mengel & Short 1983),
  `ocean_heat_capacity_at_j_m2_k` and `ocean_enthalpy_j_m2`, the enthalpy
  of an ocean cell; `EnergyBalance::enthalpy_j_m2`;
  `energy_balance::ENTHALPY_ITERATIONS` (50); `Budget::iterations` and
  `Budget::settled`, `SeaSurfaceBudget::iterations` and
  `SeaSurfaceBudget::settled`, the Newton iterations of a sub-step.
- The sea's ice ramp and the winter inversion (`energy_balance`, "Sea ice"
  and "The winter inversion"; M4-28):
  `EnergyBalanceParams::sea_water_freezing_temperature_k` and
  `SEA_WATER_FREEZING_TEMPERATURE_K` (271.35 K, the freezing point of
  sea water of ticket M4-05, which `SeaSurfaceParams::FREEZING_TEMPERATURE_K`
  now names), `EnergyBalanceParams::inversion_transport_factor` and
  `INVERSION_TRANSPORT_FACTOR` (0.5, fitted; no published value),
  `EnergyBalanceParams::inversion_factor`; and
  `Laplacian::matrix_with_factors`, the matrix `M + c L` with each edge's
  weight scaled by the harmonic mean of its two cells' factors, symmetric
  bit for bit.
- `multigrid::bicgstab_rank_one`: BiCGSTAB for a sparse matrix with a
  rank-one term, `(A − s uᵀ) x = b`, its products `A x − s (u · x)`,
  preconditioned by the multigrid of `A` (M4-30).
- A mixed layer under the air for the sea surface (`sea_surface`, "The
  mixed layer"; M4-12): with a finite air–sea coupling each ocean cell has
  a surface node (the mixed layer or the ice's surface: sunlight, emission,
  the enthalpy less the column of air, advection, upwelling) and an air
  node (the column of air and the atmosphere's diffusion), coupled by
  `γ (T_o − T_a)`, so that the fronts of the currents and of upwelling stay
  sharp: on the Earth-parameter world (40,000 cells) the subtropical west
  coasts are 2.2 and 3.4 K colder than the east coasts (0.8 and 1.3 K with
  one layer) and the eastern sides of the oceans in 45–65° N 2.5 K warmer
  (0.7 K). `SeaSurfaceParams::air_sea_coupling_w_m2_k` (`f64::INFINITY`,
  the single layer, in `earth()`), `AIR_SEA_COUPLING_W_M2_K` (23.4 W m⁻² K⁻¹,
  Barsugli & Battisti 1998), `with_mixed_layer`, `has_mixed_layer`;
  `SeaSurfaceModel::state_len`, `air_node`, `state_of`;
  `SeaSurfaceBudget::exchanged_w_m2`. The Climate stage keeps the single
  layer (M4-37).
- The coupled loop on the mixed layer (`coupling`, "The drive"; M4-35):
  `Coupled::air_temperature_k`, the monthly sea-level air temperature of
  the coupled state (the air above each ocean cell with the mixed layer,
  the sea surface's sea-level temperature with a single layer), from which
  the loop makes its circulation, its currents' stress and its upwelling.
  With the mixed layer every planet of the bounds tests settles (1,000
  cells, seeds 1–3; 12 corners and an orbit planet of 10 bar did not with
  the circulation of the sea surface's temperature, and corner 112 ran away
  with the step of M4-12), Earth in 21 years on 40,000 cells with the
  fronts of M4-12. The Climate stage keeps the single layer (M4-37), whose
  loop is unchanged bit for bit.
- `SeaSurfaceParams::single_layer`: the sea surface's parameters with the
  single layer of M4-05 to M4-34 (`γ = ∞`), the limit of the mixed layer,
  for tests and comparisons (M4-37).
- The Ekman overturning of the sea surface, an option
  (`SeaSurfaceParams::ekman_overturning`, off in `earth()`; `sea_surface`,
  "The Ekman overturning"; M4-36): the month's Ekman transport of the
  surface layer through the cells' edges (`ekman_flux_m3_s`) carried with
  the currents, water rising at M4-05's `κ` where it diverges (the equator,
  the subpolar gyres and the coasts, M4-05's coastal upwelling being the
  coastal part) and sinking where it converges, the deep ocean's heat
  returned by area; `SeaSurfaceModel::with_overturning` and `from_stress`
  (the model of the coupled loop and of `monthly_sea_surface_temperature`,
  as before without the option), `ocean_heat_convergence_w` and
  `northward_heat_transport_w`. On the 40,000-cell Earth-parameter world the
  ocean's northward heat transport at 10–20° N rises from 0.16–0.31 PW to
  1.6–1.7 PW in the coupled loop with the option (observed about 1.5–2 PW)
  and the equator of the large ocean becomes a cold band 4–5 K colder than
  its 5–10°; the Climate stage takes it with `A` and `D` fitted again in
  M4-49 (below), after M4-42 (its solves), M4-44 and M4-45 made it settle on
  the hot, fast water worlds of the bounds tests (M4-40) and M4-48 made
  Earth's loop settle on finer grids (M4-43's finding), and the warm pool
  needs the equatorial easterlies of M4-41.
- The warm pool, two options off in the Climate stage until M4-52 (M4-41;
  the stage's since M4-52, below):
  the circulation's equatorial easterly
  (`CirculationParams::equatorial_easterly_width_rad`,
  `with_equatorial_easterly`; `circulation`, "The equatorial easterly"),
  the planet's strongest zonal-mean trades of each month carried into a
  Gaussian band of `φ_H / 6` (Earth 5°) about the equator, where the
  frictional balance has no Coriolis turning; and the sea surface's
  equatorial thermocline (`SeaSurfaceParams::thermocline`;
  `sea_surface`, "The thermocline"; `equatorial_thermocline`,
  `upwelled_contrast`, `warmest_water_temperature_k`,
  `thermocline_water_temperature_k`, `SeaSurfaceModel::with_thermocline`
  and `from_stress_with_waters`), whose depth follows the equator's
  annual-mean zonal stress (`c² ∂h/∂x = τ/ρ₀`, `c` = 1.73 m/s) and whose
  water bounds the cooling of the equatorial upwelling (the `tanh` of
  Timmermann, Jin & Abshagen 2003, `T_th` 20 °C on the calibration world);
  `OceanParams::surface_gravity_m_s2`. In the coupled loop with both on
  (the 40,000-cell Earth-parameter world) the large ocean's equator is at
  29.48 °C in its western third and 23.40 °C in its eastern third (24.79
  and 22.60 °C without), the coldest equatorial water at 17.74 °C instead
  of 11.05 °C, with the tropical heat transport of M4-36 kept (1.34–1.43 PW
  at 10–20° N).
- The lateral mixing of the sea surface's mixed layer (M4-54): the mesoscale
  eddies' exchange of heat between neighbouring ocean cells, `C_ml K
  (ℓ_ij/d_ij) (θ_j − θ_i)` across each Voronoi edge (`C_ml` the 75 m mixed
  layer's heat capacity, the water under ice at `T_fz`), in every operator of
  the sea surface and in its heat convergence, symmetric and implicit;
  `SeaSurfaceParams::lateral_mixing_m2_s` (`K_h`, `LATERAL_MIXING_M2_S` =
  3,000 m²/s on every grid, 0 in `single_layer`). New tests in
  `sea_surface::mixing::tests` and the frozen sub-steps with the mixing.
- The stable column of the sea surface (M4-58): the water that the Ekman
  overturning brings up rises from `min(T_ref,i, θ_i)`, never warmer than
  the mixed layer it rises into (neither the thermocline's water nor the
  deep water; under ice at `T_fz`), a mask of Newton's method in every
  sub-step of the months and of the partial years (not the warm start);
  `SeaSurfaceParams::stable_column` (on in `earth`, off in `single_layer`
  and in the machinery models `test_worlds::overturning`, `coastal` and
  the coupling tests' `unmixed`). New tests: the hand sub-steps of
  `one_flux` with a warmer deep water and under ice, the two layers'
  conservation, the thermocline's water at 330 K on Earth, the frozen
  sub-steps of one and two layers with the stable column and with capped
  thermocline water, a thermocline's dropped reference heat by hand, and
  Newton's iteration from a wrong guess of the upwelled water.

- Climate maps on shared scales (M4-18): `Colormap::ViridisSqrt`, viridis
  on a square-root scale; `world_dir::world_map_colours`, the colour maps
  of every field of a world with each family's range computed once;
  `world_dir::SHARED_SCALE_QUANTILE` (0.999). The viewer's legend names the
  square-root map; `examples/render_maps.rs` draws it, and the render
  golden test has its fingerprint.

- Earth calibration harness (M4-08): `kuniumi calibrate --data DIR --out
  DIR [--cells N] [--seed N]` runs the climate model on Earth's real relief
  (ETOPO 2022) and scores it against observed climate (NCEP/NCAR
  Reanalysis 1 2 m air temperature and GPCP v2.3 precipitation, 1991–2020
  climatologies): zonal-mean errors in 5° bands (root mean square, largest
  error, global means) for the annual mean, January and July, over all
  cells and over land, in `report.txt`, with maps of the relief and of the
  annual temperature and precipitation (model, observation, difference)
  and zonal-mean line charts. `tools/earth_data.py` downloads the data
  (SHA-256 checked) into the git-ignored `data/earth/`, converts it and
  prints the observations' reference means; `numpy` 2.5.5 and `h5py`
  3.16.0 in `tools/requirements.txt`. `kuniumi_io::raster`: the `.kraster`
  format for reference data on a latitude–longitude grid, its pixel areas,
  the cell of each pixel, bilinear sampling at the cells (the observed
  temperature) and area means over the cells (the observed precipitation,
  GPCP's box means).
  `kuniumi_io::chart::lines`: line charts. The licences and citations of
  the datasets in D-16. The parameters are not changed (M4-60 tunes them).

- The climate's parameters tuned on Earth's relief (M4-60), without
  changing any default: `kuniumi_sim::stages::climate::ClimateParams` and
  `climate_with` run the climate with the parameters of its models given
  (`monthly_temperature_with`, `coupled_sea_surface_with`,
  `monthly_moisture_with`, `evaporation_energy_with` below them; `climate`
  is `climate_with` of `ClimateParams::for_planet`, bit for bit);
  `kuniumi calibrate --set KEY=VALUE` (repeatable) overrides any of 39 of
  them for a run and records the overrides in `report.txt`;
  `tools/calibrate_search.py` searches them within the ranges of
  `tools/calibrate_search.json` (published where a source gives one,
  otherwise approved by the owner with M4-60's plan) towards the thresholds of "broadly
  match" agreed with the owner, which the tuned values meet on 40,000
  cells (M4-60's Result). M4-61 makes them the defaults.

- The observed top-of-atmosphere budget in the Earth calibration (M4-68).
  `tools/earth_data.py` downloads the NCEP/NCAR Reanalysis 1 monthly
  long-term means 1991–2020 of the downward and upward shortwave and the
  upward longwave fluxes at the nominal top of the atmosphere (PSL; size
  and SHA-256 checked; D-16), converts them into `toa_absorbed.kraster`
  and `toa_outgoing.kraster` (W/m2), and `summary` prints their global
  and annual zonal means from the source grid. `kuniumi calibrate` reports
  the model's budget beside it (`calibrate::model_budget` in
  `kuniumi-cli`: the coupled state's `Q (1 − α)` and `A + B (T − T₀)` at
  its monthly means), the scores of `absorbed`, `outgoing` and `transport` (OLR − ASR)
  for the year, January and July over all cells and land, the zonal
  means `budget_zonal`, `budget_zonal_january` and `budget_zonal_july`,
  and the charts `zonal_budget_{annual,january,july}.png` (16 images). The
  reanalysis's planet reflects too much (globally it absorbs 224.9 and
  emits 237.7 W/m², a planetary albedo of 0.342), which the report states.
  On Earth's relief (40,000 cells) the model's budget closes within
  0.24 W/m² globally; the Antarctic plateau absorbs within 1.2 W/m² of the
  reanalysis at 72.5–82.5° S since M4-62 (19–25 W/m² more before) but
  emits 13–21 W/m² more poleward of 70° S (follow-up M4-69).

- Sea ice with a thickness in the sea surface's two layers (M4-70), the
  thermodynamic sea ice of Wagner & Eisenman (2015): with
  `SeaSurfaceParams::sea_ice_conductivity_w_m_k` positive (2 W m⁻¹ K⁻¹,
  `SEA_ICE_CONDUCTIVITY_W_M_K`, with `SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3`,
  the values for pure ice, not tuned) each ocean cell has an ice node, the
  latent heat of its ice beyond the ramp's; under full ice the surface
  conducts through the ice to the water at its freezing point, whose ice
  grows at the base, the ocean's heat melts that ice from below as far as it
  takes it, a surface that reaches `T_fz` is held there and melts the ice
  from the top, and the cover stays full while that ice lasts. The periodic
  machinery carries the ice nodes (the partial years, the extrapolation, the
  coupled loop's acceleration), and a run settles only when the ice does.
  Off in the Climate stage (0 in `SeaSurfaceParams::earth()`), so no world
  changes; `kuniumi calibrate --set sea_surface.sea_ice_conductivity_w_m_k=2`
  switches it on. On Earth's relief (40,000 cells, nothing tuned) the Arctic
  keeps its ice through July and absorbs +6 to +22 W/m² against the
  reanalysis poleward of 70° N in July (+29 to +83 without), with every
  threshold of M4-60 met; M4-72 turns it on and tunes the climate (M4-71
  bounds it first).

### Changed

- `SphereGrid::from_parts` takes the edge lengths and centre distances as
  two more arrays; `validate()` checks them (lengths, ranges, bitwise
  symmetry, centre distances against the centres; `GridError::EdgeLength`,
  `GridError::CentreDistance`), rejects non-finite areas and positions and
  coordinates outside `orient3d`'s exact range, decides the counter-clockwise
  order of the rings exactly with `orient3d`, and checks the area sum
  against 4π within 1e-12 relative (was 1e-9), summed with Neumaier's
  compensation. `SphereGrid::octahedron()` gives each cell the double nearest
  to 2π/3 (one unit in the last place above `4.0 * PI / 6.0`) and the hand
  values of the new arrays (M1-06).
- `kuniumi_io::png` compresses through the `png` crate 0.18 (default
  deflate level, adaptive filters) instead of the in-house stored-deflate
  encoder: a 2048 × 1024 map takes 0.4–1.0 MB instead of 6.3 MB. The pixel
  type `png::Rgb8` is now `kuniumi_io::Rgb8` (M1-08).
- `kuniumi_sim::generate(params, &settings, seed, progress)` takes the
  settings, validates them before any stage, runs the Grid stage (progress
  0 and 1), and returns `SimError::NotImplemented { stage: Tectonics }`
  instead of stopping before the grid; new `SimError::Grid` for a grid that
  cannot be built, and `SimError` reports its source (M1-09).
- The CLI parses its arguments with `clap` 4.6 (derive, subcommands) instead
  of a hand-written parser; `version`, `params`, `generate`, `test-image`,
  `help`, `--help` and `--version` keep working, every subcommand has its own
  `--help`, and every error, usage errors included, exits with code 2.
  `generate` takes `--cells` (default 650,000) and now prints the Grid
  stage's progress before the error that the tectonics stage is not
  implemented yet (M1-09).
- Determinism rule 2 (`docs/conventions.md`) names every floating-point
  operation library code may use directly: those with a uniquely defined
  result (correctly rounded arithmetic, `sqrt`, `mul_add`, integer to
  `f64`; exact sign operations, comparisons, classifications, bit
  reinterpretation, rounding, `fract`, `%`, `f64` to integer; `min`, `max`
  and `clamp` only where the sign of a zero result cannot reach the output;
  decimal formatting for printed output), and that a NaN, whose sign and
  payload are not defined, must not reach an operation that exposes its
  bits or an output. `clippy.toml` also bans
  `f64::to_degrees`, `f64::to_radians` and `f64::abs_sub`, whose precision
  std leaves unspecified. No library code changes (M1-10).
- The documentation of `points::DEFAULT_JITTER` records the owner's
  decision to keep 0.35, with its measured effect on drainage, cell areas
  (largest to smallest area about 3.4, accepted), ring sizes and explicit
  time steps. No values change (M1-11).
- `kuniumi generate` writes the world built so far into `--out` (one
  `wrote` line per file) before it exits with code 2 naming the first stage
  that is not implemented yet; for now the grid's two fields and
  `world.json` (M2-01).
- `kuniumi_sim::generate` runs through the stage runner; `Settings` has the
  new flag `allow_partial` (default `false`, which keeps the old behaviour),
  `Field` the new member `kind`, and `World` the members `settings` and
  `stages`; `.kfield` files are unchanged and are read back as quantities
  (M2-01).
- `kuniumi_sim::generate` and `kuniumi generate` run the Tectonics stage
  after the Grid stage and now stop at the Crust stage
  (``stage `crust` is not implemented yet``); the world they write has the
  three plate fields too (M2-02).
- The world written by `kuniumi generate` has the three fields of the
  continents and boundaries after the plate fields; the plate fields and
  their golden values are unchanged (M2-03).
- The one-shot crust reaches Earth's land fraction (M2-11). Ocean-floor
  age: the first arrival of fronts that grow from every ridge cell at its
  own half spreading rate (`ridge_times`, which removes most of the seams
  where neighbouring ridge cells spread at very different rates; steps
  remain next to very slow ridge cells, M2-13), ranked onto Earth's
  triangular area–age distribution (`earth_area_age`, Parsons 1982: at
  most 180 Myr, mean 60 Myr; plates without a ridge stay at 180 Myr); the
  older side of an ocean–ocean subduction is decided by these times.
  Continental margins: crust thins linearly from 15 km at the coastline to
  35 km at 600 km inland (`margin_distances`, `MARGIN_COAST_THICKNESS_M`,
  `MARGIN_WIDTH_M`), from every coast on an ocean of at least 0.5 % of the
  surface (`MARGIN_MIN_OCEAN_FRACTION`) except at convergent fronts, and
  from continental rifts; continental crust is now 15–70 km thick. With
  the formulas of M2-05, without its deepened trenches, the land fraction
  for Earth's parameters is 27.9–29.7 % at 10,000 cells (seeds 1–10) and
  28.7–31.4 % at 650,000 cells, instead of 40.0 % (with the trenches:
  M2-05).
- `kuniumi_sim::generate` and `kuniumi generate` run the Crust stage after
  the Tectonics stage and now stop at the Climate stage
  (``stage `climate` is not implemented yet``); the world they write has
  the field `surface_height`, and `world.json` the solved sea level instead
  of 0 m. The earlier fields and their golden values are unchanged (M2-05).
- World directories (`world_dir::write`, `kuniumi generate`) of a world
  with `surface_height` hold `metrics.txt` (the metrics of
  `kuniumi_sim::metrics` with Earth's values, the axes of the chart and the
  histogram) and `hypsometry.png` (the histogram as a 1040 × 540 bar
  chart), written before `world.json`; existing ones are removed before
  the first field is written. A non-finite `surface_height` is rejected
  before anything is written. `kuniumi-io` now depends on `kuniumi-sim`
  (M2-06).
- `kuniumi params` prints the settings file of Earth with the default
  settings (TOML, SI keys) in place of its aligned listing (M2-07).
- `PlanetParams::validate` bounds the planet to the Earth-like range of
  D-12 instead of accepting any positive finite value (any non-negative
  ocean volume): radius 1,500 to 13,000 km, surface gravity 1 to 40 m/s²,
  rotation period 8 to 240 h, orbital period 90 to 3,650 days, stellar flux
  400 to 2,500 W/m², ocean volume 0 to 10¹¹ km³, surface pressure 0.1 to
  10 bar (the `MIN_` and `MAX_` constants of `PlanetParams`), and the bulk
  density of the radius and gravity (`PlanetParams::bulk_density_kg_m3`,
  `3g / (4πGR)`) 3,000 to 16,000 kg/m³, reported as the new
  `ParamError::Inconsistent` and, from settings files, the new
  `ConfigError::Inconsistent` naming both keys as written. Parameters
  outside these bounds that were accepted before, such as Mars's surface
  pressure (0.006 bar) or a 13,000 km planet with Earth's gravity, are now
  rejected; worlds within them are unchanged. A compile-time assertion
  keeps every planet within the bounds slower than break-up. New
  `kuniumi_math::constants::GRAVITATIONAL_CONSTANT_M3_KG_S2` (CODATA 2018)
  (M2-08).
- `continents` fills the oceanic pockets that its growth leaves inside the
  continents: every enclosed oceanic region smaller than 0.1 % of the
  surface (`MIN_ENCLOSED_OCEAN_FRACTION`), except the largest ocean, becomes
  continental, and as much area is trimmed from the coast that grew last
  (cells on a coast whose continental neighbours on their plate form one
  run), so the continental fraction stays within one cell above the
  target, each plate's continent stays connected and no two kept seas are
  joined (a trimmed cell's oceanic neighbours lie in one region). Mostly
  holes of one to a few cells, at ocean depth in M2-05: 12–42 cells at
  10,000 cells and 43–205 at 100,000 for Earth's 40 %. Larger enclosed seas
  are kept. The ocean regions of `margin_distances` come from the same
  helper, unchanged (M2-10).
- The ocean floor of a plate without a divergent cell is no longer
  180 Myr old everywhere: it is ranked after all floor that a ridge
  reaches, by its distance from its plate's boundary (the new
  `ridgeless_distances`; `earth_area_age` takes these distances as a fourth
  argument), so it takes the oldest part of Earth's area–age distribution,
  older away from the boundary; the trench rule is unchanged. No ocean
  floor is at 180 Myr any more and the mean age is 60 Myr in every world:
  at 650,000 cells (seeds 1–10) such plates hold 10.3–14.7 % of the ocean
  floor in seeds 3, 6, 9 and 10, now 111–122 Myr old at their boundary and
  close to 180 Myr inside; in these four worlds the mean ocean-floor age
  falls from 72–78 Myr to 60.0 Myr, the sea level rises from between −819
  and −892 m to between −689 and −726 m, and the land fraction falls from
  29.4–31.4 % to 28.5–30.8 % (M2-12).
- The fronts of `ridge_times` grow at least at the new
  `MIN_SPREADING_RATE_M_S`, 1 cm/yr of full spreading (0.5 cm/yr half
  rate), about the rate of Earth's ultraslow ridges: a ridge cell that
  spreads more slowly, as near the relative pole of its plates, no longer
  leaves a step of up to about 100 Myr in age (kilometres in the sea floor)
  next to it. At 100,000 cells, seed 1, the pairs of neighbouring oceanic
  cells of one plate more than 20 Myr apart fall from 81 to 0 and the
  largest step next to a ridge cell from 105.9 to 11.5 Myr; at 650,000
  cells (seeds 1–10) from 0–110 pairs to none, and from 1.7–57.1 Myr to
  1.6–4.9 Myr. The convergence rates and boundary types are unchanged; the
  land fraction changes by less than 0.01 points and the sea level by less
  than 1 m (M2-13).
- `surface_height.png` of a world directory shows land and sea: drawn with
  the elevation map at the world's sea level (blue below it, green to
  brown above it, a hard break at the coast) instead of viridis, over the
  x axis of `hypsometry.png` shifted by the sea level (−11 km to +9 km
  above it for Earth-like worlds; the field's own range only if a bound
  overflows), so the chart is the map's legend and an elevation has the
  same colour in every such world. `world_dir::colormap(field)` becomes
  `world_dir::map_colours(field, world, metrics)`, which returns the range
  too; the maps of the other fields, the fields themselves, `world.json`
  and `metrics.txt` are unchanged (M2-14).
- The functions of `kuniumi_sim::metrics` state their limits ("Limits" in
  the module documentation) and panic when the areas sum to 2¹⁰²³ or more
  (formerly a land fraction, shares or means of NaN) or an elevation
  `h − z` overflows, naming the cell (formerly a panic inside the
  histogram, or none); `world_dir::write` returns `InvalidInput` for such
  an elevation of `surface_height` before writing anything, and documents
  the one panic left, elevations spanning more than 2³¹ bins of 100 m
  (M2-18). Every output for an existing seed is unchanged (M2-15).
- The Crust stage holds the water of a water world (every cell under
  water) above its highest height in a spherical shell on the sphere of
  radius `R + h_max`, instead of a layer of the area at the datum:
  `stages::crust::sea_level_m` gives `h_max + d` with
  `(A/3)((R + h_max + d)³ − (R + h_max)³) = V − C`, and
  `stages::crust::water_volume_m3` above the brim the same shell, so it
  stays the inverse of the sea level. On the smallest planet with the most
  water (1,500 km, 10²⁰ m³, 20,000 cells, seed 1) the sea level falls from
  +3,533,312 m to +1,508,308 m, within a few metres of a model in which
  every cell's column is a spherical shell; at 13,000 km from +44,103 m to
  +43,957 m. Both functions panic for a water world whose highest height
  lies at or below the planet's centre, which `PlanetParams::validate`
  excludes; below the brim nothing changes (M2-17).

- World directories hold the grid, `grid.kgrid`, written first (101 MB,
  156 bytes per cell, for 650,000 cells, beside 5.2 MB per field), and
  `world.json` has `format_version` 2; `kuniumi generate` prints its
  `wrote` line too. The mirror structs of `world.json` reject unknown keys
  when parsed (writing is unchanged) and convert back
  (`PlanetJson::to_params`, `SettingsJson::to_settings`,
  `KindJson::to_kind`) (MV-01).
- `field_file::read_field` names the part of a truncated file and the
  version it does not read (`io::ErrorKind::Unsupported`), and reads strings
  and values in chunks, so a corrupt length no longer allocates up to
  4 GiB (MV-01).
- `mise run msrv` leaves out `kuniumi-viewer`, whose minimum Rust version
  follows `wgpu` (1.87); the library crates and the CLI keep 1.85 (D-24,
  MV-02).
- The legends of `kuniumi-viewer` write their numbers as the cell's text
  does, with six significant digits and class ids as integers: the sea
  level of an Earth-like world is `-698.709`, no longer
  `-698.7089569869918` (MV-06).
- The panel of `kuniumi-viewer` fits the window's height: in a window too
  short for every field it keeps the cell's line, the layer line, the
  colour bar and its labels, and shows the field lines around the one of
  the layer shown, with lines saying how many are hidden above and below
  (`... 4 fields above`), or `... 13 fields hidden` when not even that line
  fits. It ends at least 8 px (× the text scale) above the bottom edge
  whenever the kept lines fit, and shows the marker from one row more:
  104 px for an Earth-like world's elevation layer at 1280 px wide. Where
  every line fits it is unchanged (MV-07).
- `kuniumi_sim::stages::erosion::erode` diffuses the land after the
  incision in every step (step 5 of the design's erosion step); with
  `diffusivity_m2_s` 0 it is the incision of M3-03 bit for bit. The
  Erosion stage is not yet in the pipeline, so no world changes (M3-04).
- `world.json` has `format_version` 3, with the erosion settings under
  `settings`; a world directory of version 2 is refused
  (`ReadError::Version`) and must be generated again (M3-07).
- `ErosionSettings::validate` also rejects a diffusion step `K_d Δt` that
  overflows (above 1.8 × 10³⁰⁸ m², `ParamError::Inconsistent` named
  `diffusion_step_m2`), on which `erode` panicked; `Settings::validate`
  names the erosion settings by their path, `erosion.time_step_s`. The
  documentation of `ParamError::OutOfRange` and `Inconsistent` says so
  (M3-07).
- `kuniumi_sim::generate` runs Grid, Tectonics, Crust and Erosion, skipping
  Climate, and stops at Hydrology: without `allow_partial` it fails with
  `NotImplemented { stage: Hydrology }`, and `next_stage` of its worlds is
  Hydrology. `pipeline::implementation` returns an `Implementation` instead
  of `Option<StageFn>`, and `pipeline::run` takes such a table (M3-05).
- `kuniumi generate` prints each stage's progress once per whole percent
  (the erosion's 1,000 steps print 101 lines) and names `rivers.png` in
  its help; `rivers` is a reserved field name in world directories, like
  `hypsometry` (M3-05).
- `metrics.txt` of a world with `surface_height` and `drainage_area` (the
  Erosion stage has run) holds the drainage metrics before the histogram,
  which stays last: `hack_min_cells`, `hack_min_area_m2`, `hack_basins`,
  `hack_exponent`, `hack_coefficient`, `largest_drainage_area_m2` and the
  lines `exceedance_<m>e<k>_m2`; the file of other worlds is unchanged.
  `world_dir::metrics_txt` takes the drainage metrics as a third argument,
  and `world_dir::write` refuses such a world whose heights or radius are
  beyond the limits of the metrics (`DrainageMetrics::heights_in_limits`:
  a height above 10³⁰⁰ m; `radius_in_limits`: a surface above 10³⁰⁰ m², a
  cell below 10⁻³⁰⁰ m²) before writing anything (M3-08).
- The Erosion stage roughens the land of the Crust stage's surface by up
  to 1 m (`roughen`, the stream `erosion/roughness` of the world's seed)
  before the first step, and not at all with 0 steps: on exactly level
  land the routing of Priority-Flood+ε drew straight parallel rivers and
  pinnate tributaries, which the flat resolution of Barnes, Lehman & Mulla
  (2014b) does not remove on flats hundreds of cells wide. For Earth's
  defaults at 650,000 cells the networks of the interiors become
  dendritic and Hack's exponent rises from 0.51–0.52 to 0.58–0.61 for
  seeds 1–5 (M3-06; the design document, 侵食と地形発達 / 1ステップの処理).
- `world.json` has `format_version` 4, with
  `planet.perihelion_longitude_rad`; a world directory of version 3 is
  refused (`ReadError::Version`) and must be generated again. Settings
  files written by `kuniumi params` gain the key, and the stellar flux is
  documented as the flux at the semi-major axis (the annual mean is
  `S / √(1 − e²)`) (M4-01).
- The energy balance (sub-steps, warm start, annual correction), the sea
  surface with currents (sub-steps, return vectors, warm start,
  correction) and the moisture's potential of the divergent wind solve
  with the multigrid instead of the Jacobi preconditioner, to the same
  tolerances. Earth (seed 1) on 650,000 cells: the energy balance's
  periodic state in 4.3 minutes (11 years; about an hour before), the sea
  surface's in 5.3 minutes (12 years; about two hours before), the
  moisture's twelve months in 12 s (the potential in at most 29
  iterations); on 160,000 cells 39 s, 48 s and 2.5 s against 313 s, 433 s
  and 40 s (M4-09).
- The moisture's sub-steps first sweep their equations 40 times by
  nonlinear Gauss–Seidel in each month's downwind order, then run the
  active set method from the sweeps' result with every linear solve by
  `bicgstab_gauss_seidel` in that order, to the same tolerance and stops:
  one or two solves per sub-step instead of three to six, of up to about
  ten iterations instead of 35 to 305. Earth (seed 1) on 650,000 cells: the
  twelve months and the periodic state in 81 s (40 minutes before); on
  160,000 cells the periodic state in 8.2 s against 303 s.
  `MoistureModel::substep(month, vapour)` no longer takes the active set
  of the previous sub-step: the sweeps choose it, and the step returns the
  set of its last solve in `MoistureStep::active` (M4-14).
- `kuniumi_sim::generate` and `kuniumi generate` run the Climate stage, no
  longer skipped: a world has the stages `grid`, `tectonics`, `crust`,
  `climate` and `erosion`, and stops at Hydrology; `next_stage` of a world
  without its climate is Climate (M4-07).
- `world.json` has `format_version` 5, with the warnings of the stages
  under `warnings` (after `stages`; `WarningJson`, an object of `stage`
  and `message` each); a world directory of version 4 is refused
  (`ReadError::Version`) and must be generated again (M4-16).
- The periodic states of the energy balance and of the sea surface follow
  each year by the balance step instead of the annual correction of M4-02:
  the shift of the whole year, its seasonal cycle kept, that closes each
  cell's annual energy budget with the ice–albedo feedback, solved by the
  monotone iteration of the warm start (`B a + D L`, and for the sea
  surface `+ q + ū`, whose multigrid is built once for the warm start and
  every step), the year's drift weighted by the part of its start a cell
  remembers, `φ(z) = z / (e^z − 1)` with `z = B P / C`
  (`EnergyBalance::memory`), and each cell's shift halved while its drift
  swings from year to year (`STEP_DAMPING_HALVINGS`, 6).
  `energy_balance::BALANCE_TOLERANCE_K` (10⁻⁴ K) and `BALANCE_ITERATIONS`
  (200). The criterion (10⁻³ K, at most
  100 years) is unchanged. Earth is periodic in 7 years on 10,000 to
  160,000 cells (8 to 12 before), its energy balance within 10⁻⁴ K and its
  sea surface within 3 × 10⁻⁴ K of their states converged to 10⁻⁷ K on
  40,000 and 160,000 cells (the correction's up to 1.05 × 10⁻³ K), and
  faster on 650,000 cells. Planets with little heat transport (8 h,
  0.1 bar; 12 h, 0.3 bar) are periodic in 13 to 30 years on 10,000 cells
  (107 to 267 before) and 17 to 93 on 40,000 (53 to 988); planets near an
  ice–albedo bifurcation in 11 to 16 years (59 to 113): Earth at
  1,296 W/m² is periodic at its snowball in 16 years instead of being
  reported mid-way into it. Thin, fast planets with several stable
  periodic states may stop at another
  one than the years one after another, with less ice (decided with the
  owner); the slowest still need up to 93 years and may need more than
  100 on finer grids. The warning of a model that did not settle now
  names that case, an ice front still advancing on a planet with little
  heat transport, before a planet near an ice–albedo bifurcation (M4-15).
- The Climate stage runs the coupled loop of the sea surface, the winds
  and the currents (`stages::climate::climate`, M4-17) instead of
  composing the models once: the energy balance without currents, then
  `coupling::coupled_sea_surface` from it, then the moisture of its winds
  over its temperatures. The fields' winds, currents and temperatures are
  those of the coupled state; `Climate`'s `circulation`, `currents` and
  `sea_surface` hold it. `climate::PROGRESS` has two shares (after the
  energy balance and after the coupled sea surface) instead of three. The
  warning of the sea surface names "the sea surface coupled with its winds
  and currents" and, among its possible transitions, a coupling that does
  not settle; the energy balance's says that its temperatures are kept as
  the start of the coupled sea surface. The calibration of M4-05 and M4-06
  holds for the coupled state with the same `A`, `D` and `U_g` (the
  40,000-cell Earth-parameter world: 288.02 K, `P₂` −27.94 K, 1.09 m/yr,
  24.9 kg/m²). Of the 128 corners of the bounds tests, 23 do not settle
  within the 100 years (mostly 10-bar atmospheres, 8-hour days and worlds
  without water; follow-up M4-20) and are warned; so are three of the
  planets at the bounds of the orbit. The Climate stage takes about
  20 minutes at 650,000 cells instead of 9.
- The circulation's thermal anomaly is smoothed over 1,000 km
  (`circulation`, "The smoothing"; M4-17): the screened Poisson filter
  `x̃ − (ℓ/a)² ∇² x̃ = x`, solved by the multigrid's conjugate gradient, so
  that the cold spots of coastal upwelling at the scale of a cell do not
  drive the equatorial winds that move the upwelling. With `ℓ` = 0 the
  circulation is M4-03's bit for bit.
- The coupled loop of the sea surface, the winds and the currents is
  relaxed once it oscillates (`coupling`, "Relaxation"; M4-20): from the
  year after the first year whose largest residual (the year's monthly
  temperatures less those that drove its circulation) grows while the
  residual reverses that year or the year before, the temperatures that
  drive the circulation are `D + (T − D)/3` instead of the year's own,
  which keeps the loop's fixed points and damps its swings from year to
  year. The loop stops when both the change from the year before and the
  residual are at most 10⁻³ K. Earth's loop never oscillates and is
  M4-17's bit for bit. Of the planets of the bounds tests (1,000 cells,
  seed 3) 16 more settle, none fewer: 8 corners still do not (10-bar
  atmospheres whose thermal equator jumps between two latitudes from one
  year to the next; follow-up M4-21), nor do two of the planets at the
  bounds of the orbit instead of three.
- The thermal equator of the circulation is the warm centre of the
  month's zonal-mean sea-level temperature instead of its warmest latitude
  (`circulation`, "The thermal equator"; M4-21): the mean latitude of the
  latitudes within 2 K of the warmest within ±60°, weighted by their area
  and by how much warmer they are than the warmest less 2 K. It is a
  continuous function of the temperatures, so the coupled loop settles on
  the planets where two latitudes are almost equally warm: of the planets
  of the bounds tests (1,000 cells, seed 3) 134 of 135 settle instead of
  125, none fewer, all but Earth at e = 0.99 (`UNSETTLED_SEA_SURFACE`
  empty, `UNSETTLED_ORBITS` [3]); 133 instead of 122 at 10,000 cells.
  Earth's thermal equator stays within 0.085° of its warmest latitude on
  the energy balance's temperatures of the 40,000-cell world (0.61° on
  10,000 cells), its loop settles unrelaxed in the same years and the
  calibration of M4-05 and M4-06 holds (288.01 K, `P₂` −27.95 K,
  1.09 m/yr). Where two separated regions are within 2 K of the warmest,
  the thermal equator lies between them; where the fit is within 2 K over
  most of the cap (the 240-hour days with 10 bar), near the middle of the
  cap. The moisture of 4 more dry corners of the bounds tests (77, 79, 93
  and 95) is not periodic after its 10 years, of 16 in all (follow-up
  M4-22).
- The moisture's periodic state starts from no vapour instead of the
  threshold `r_c W_s`, and each year that is not periodic is followed by a
  balance step of the water budget (`moisture`, "The periodic state";
  M4-22): the shift of the whole year that closes each cell's annual
  budget under the year's operator, carried forward by half a year by the
  same operator, from which the next year starts. The periodic states are
  the model's own (a periodic year gives no step). Of the planets of the
  bounds tests (1,000 cells, seed 3) every moisture is periodic within its
  10 years instead of 119 of 135 (`UNSETTLED_MOISTURE` empty): the dry
  planets, whose vapour drained from its start for decades where the air
  hardly moves, settle in at most 10 years, where the years alone took up
  to 231 and more than 300. On 10,000 cells 6 dry planets are left
  instead of 20, and of 1,458 dry planets across the parameter range on
  1,000 cells 31 instead of 146, most of them with 240-hour days, 90-day
  years and eccentric or tilted orbits (follow-up M4-23); the CLI's test of
  the warnings takes such a planet instead of corner 85. Earth's moisture
  is periodic in the same 3 years and within 2 × 10⁻⁹ kg/m² of its
  periodic state before (seed 1, 10,000 to 650,000 cells); its cost rises
  from 1.7 to 2.4 s on 40,000 cells, from 8.3 to 15.7 s on 160,000 and
  from 61.5 to 106.8 s on 650,000 (two steps).
  `MoistureModel::initial_vapour_kg_m2` is
  renamed `threshold_kg_m2`, and the warning of the moisture's failed
  solves names its balance steps too.
- After each year that is not periodic the moisture takes a Newton–Krylov
  step of the year map (`moisture`, "The periodic state"; M4-23): GMRES on
  the Newton step of the periodic state, `(I − M) e = y − x`, each product
  a linearised year with the sets of raining cells of the year just run,
  preconditioned by M4-22's balance step, whose step it is where GMRES
  needs no iteration (Li & Primeau 2008; Khatiwala 2008). The balance step
  alone, built on the year's mean operator, missed the modes of winds that
  turn with the seasons, the slower the finer the grid (corner 21 of the
  bounds tests: 10, 18, 27 and 41 years on 1,000 to 160,000 cells); with
  the Newton–Krylov step every planet of the bounds tests is periodic
  within 7 years on 1,000 cells (seeds 1–3) and 8 on 10,000 (seed 3; 6
  were not after 10), the 64 dry ones within 7 on 40,000 cells, the
  slowest corners within 10 on 160,000 and 7 on 650,000, and the 1,458 dry
  planets of M4-22's search within 8 (32 were not). `moisture::MAX_YEARS`
  is raised from 10 to 20, for the margin of the first years' changing
  sets of raining cells (corners 85 and 93 settle in their tenth year on
  160,000 cells). Earth's moisture is the same bit for bit (10,000 to
  650,000 cells), and costs a linearised year more for each of its two
  steps: 26 to 38 % more (on 650,000 cells from 103.5 to 141.9 s). The CLI's
  test of the warnings takes Earth at e = 0.99, whose coupled sea surface
  does not settle, as no dry planet measured on 1,000 cells warns any more.
- The ice-free albedo of the energy balance rises with the sun's zenith
  angle of each latitude and month instead of with `P₂(sin φ)`
  (`energy_balance`, "The zenith angle law"; M4-10):
  `α_free = α_type + 0.338 (0.644 − μ̄)`, `μ̄` the month's
  insolation-weighted cosine, linear in the cosine as the two-stream
  reflectance of a thick cloud (Shettle & Weinman 1970; Meador & Weaver
  1980; Cess 1976 for Earth's clouds), so that the month's absorbed
  sunlight is exactly the mean of the instantaneous one. `b` and `μ_r`
  keep the global and `P₂` moments of Earth's annual ice-free absorbed
  sunlight of the `P₂` form (within 5 × 10⁻⁵); every 10° band is within
  0.0045 of it equatorward of 60°, the caps up to 0.028 brighter. At
  obliquity 90° the poles' ice-free ocean co-albedo is 0.785 instead of
  0.657 and the equator's 0.728 instead of 0.777: the poles absorb 1.69
  times the equator's sunlight, their insolation being 1.57 times (1.33
  with the `P₂` form). `EnergyBalance::new` takes the monthly cosines;
  `EnergyBalance::substep`, `month` and `albedos` take the month;
  `EnergyBalanceParams::albedo_p2` and `ALBEDO_P2` become
  `albedo_zenith_slope`, `reference_zenith_cosine`, `ALBEDO_ZENITH_SLOPE`
  and `REFERENCE_ZENITH_COSINE`; `free_albedo` and `albedo` take the
  cosine instead of the sine of the latitude.
- Earth's `A` and `D⊕` fitted again with the zenith angle law, on the same
  40,000-cell world and to the same targets (M4-10): the energy balance
  alone 202.8 W/m² and 0.579 W m⁻² K⁻¹ (202.7 and 0.583 before; 288.04 K,
  `P₂` −27.97 K, every band within 3.9 K), the sea surface with currents
  202.8 and 0.502 (202.6 and 0.508; its coupled state 287.99 K, −27.97 K,
  within 4.5 K, 1.096 m/yr of precipitation). With the old values the
  coupled state's worst band was 5.10 K, beyond the 5 K of M4-02.
- The bounds tests (`lib.rs`): corner 16 now warns of the energy balance
  without currents (its balance step cycles on mountains that enter the
  snow ramp in summer; follow-up M4-24), corner 105 of its currents (the
  unpreconditioned BiCGSTAB of its all-ocean basin stagnates at
  2.1 × 10⁻³; follow-up M4-25) and the orbit planet 0, at 14,000 K, of
  its coupled sea surface (follow-up M4-26); the check of the warnings
  knows the currents' warning (M4-10).
- The balance step of the energy balance, of the sea surface and of the
  coupled loop takes the year's absorbed sunlight `S(T + δ)` at the mean
  temperature of each of its 48 sub-steps (the trapezoid of its start and
  end, whose mean over a month is the monthly mean) instead of at the
  twelve monthly means (`energy_balance`, "The sub-steps' temperatures";
  M4-24). The months record the starts of their sub-steps
  (`EnergyBalance::month_recording`, `SeaSurfaceModel::month_recording`;
  `month` keeps its signature and its bits), held through the year: 384
  bytes a cell (250 MB on 650,000 cells). The bound of the slow-planet
  test of the 24-hour planets near a bifurcation is 30 years instead of
  25 (1,375 W/m²: 26 years, 25 before).
- The currents' systems are solved first by BiCGSTAB right-preconditioned
  by one V-cycle of the multigrid (`multigrid::bicgstab`), at most
  `ocean::MULTIGRID_MAX_ITERATIONS` (300) iterations, and only where that
  fails again from zero with the Jacobi preconditioner as before
  (`SOLVER_MAX_ITERATIONS`, 20,000): each basin's hierarchy is built in
  `OceanModel::new` from the aggregates and prolongators of the symmetric
  part of its matrix and the coarse operators of the matrix itself
  (`ocean`, "Solver"). Earth's world ocean (seed 1) takes 13, 24, 38 and
  37 iterations on 10,000 to 650,000 cells instead of 425, about 1,000,
  2,094 and 3,511; on 650,000 cells 1.7 s instead of 36.9 s, and 0.3 s
  once for the hierarchies; Earth's climate on 40,000 cells 38 s instead
  of 44. Every solve of every year of the 135 planets of the bounds tests
  (1,000 cells) converges with the multigrid within 13 iterations. On
  fast-rotating water worlds on finer grids the multigrid often fails and
  the basins fall back (measured: 8-hour days from 10,000 cells, the ten
  such corners on 10,000 cells in the same years, 5 to 36 % longer; 12-
  and 16-hour days at 13,000 km on 40,000 cells, about 18 % longer;
  follow-up M4-27) (M4-25).
- The circulation takes the monthly sea-level temperatures bounded above at
  `circulation::MAX_SEA_LEVEL_TEMPERATURE_K`, 647.096 K, the critical
  temperature of water (IAPWS-95, Wagner & Pruß 2002), for its zonal fit and
  thermal equator, its thermal anomaly and its air density (`circulation`,
  "The temperature bound"): a bound of the model's range, above which no
  surface holds liquid water. A month at or below it is used as given, bit
  for bit; a month entirely above it has the belts' circulation alone. The
  wind stress keeps the temperatures given (M4-26).
- The CLI's warnings test takes corner 64 of the bounds tests at seed 1,
  whose coupled sea surface does not settle (last change 2.0 K), instead of
  Earth at e = 0.99, which now settles (M4-26).
- A basin of the ocean whose BiCGSTAB with the smoothed aggregation does
  not converge is solved again from zero with the W-cycle of the
  unsmoothed aggregation of its matrix, and only then with the Jacobi
  preconditioner as before; the smoothed aggregation's
  `MULTIGRID_MAX_ITERATIONS` falls from 300 to 100 (`ocean`, "Solver").
  The ten water worlds of 8-hour days among the corners of the v1 range
  and corner 105 with 12- and 16-hour days (seed 3, the winds of the
  energy balance) converge without the Jacobi preconditioner on 10,000,
  40,000 and 160,000 cells, in 30–33, 44–56 and 59–67 iterations of the
  second solve after the first's 100 (corner 105 with 16-hour days on
  10,000 and 160,000 cells by the first, in 48 and 24), where the Jacobi
  preconditioner takes 1,345–1,560, 3,323–4,251 and 8,863–11,426: their
  currents in 0.11, 0.50–0.60 and 2.6–2.8 s instead of 0.18–0.51,
  3.7–4.7 and 36–47 s. Their coupled loops on 10,000 cells solve every
  year's basin by the first or second solve and settle in the same years
  without warnings, up to 45 % faster. Earth's basins and every basin of
  the bounds tests are still solved by the first, bit for bit (M4-27).
- A frozen ocean insulates its mixed layer (`energy_balance`, "Sea ice";
  `sea_surface`, "Sea ice"; M4-11): the heat stored by an ocean cell is an
  enthalpy of its temperature, with the heat capacity of open water from
  273.15 K up, the column of air and the latent heat of the ice over the ramp
  of the ice's albedo (to 263.15 K), and the column of air under full ice;
  each sub-step is solved by Newton's method on the pieces of the enthalpy
  (Brugnano & Casulli 2008), exactly, so the global budget, the latent heat
  included, closes in every sub-step. The currents and the coastal upwelling
  carry the water under the ice at the freezing point, 271.35 K (no upwelling
  under ice; the currents' heat melts it). The balance step holds the ocean
  cells whose year reaches full ice and solves the others with them held. On
  the Earth-parameter world of seed 1 (40,000 cells) the ocean poleward of 70°
  N under full ice in its coldest month swings by 28.4 K a year instead of
  4.5, the land there by 29.6 K instead of 9.2, the frozen ocean poleward of
  70° S by 22.3 K instead of 3.7 (observed over the central Arctic Ocean about
  30–35 K; follow-up M4-28). Earth's `A` and `D⊕` fitted again on the same
  world and to the same targets: the energy balance alone 204.0 W/m² and 0.543
  W m⁻² K⁻¹ (202.8 and 0.579 before; 288.01 K, `P₂` −28.01 K, every band
  within 3.2 K), the sea surface with currents 204.1 and 0.486 (202.8 and
  0.502; its coupled state 287.97 K, `P₂` −28.03 K, every band within 3.6 K).
  Earth's energy balance is periodic in 16 years instead of 7 and its coupled
  loop in 17 instead of 12 (40,000 cells), and the Climate stage takes about 6
  times as long (release: 10,000 cells 8.6 → 54 s, 40,000 cells 40 → 237 s,
  160,000 cells 215 → 1,124 s). Accepted as limits with the owner (follow-up
  M4-29): Earth's periodic states lie within 10⁻³ K of their states run to
  10⁻⁷ K (3 × 10⁻⁴ K before) and its coupled state within 1.5 × 10⁻³ K of its
  fixed point (10⁻³ K), the slow planets of M4-15 take up to 80 years instead
  of 40 on 10,000 cells, 8 h at 0.1 bar and 60° on 10,000 cells no longer
  settles within its 100 years, and in 45–65° N the eastern sides of the
  oceans are 0.53 K warmer than the western sides instead of 1.83 K (40,000
  cells; M4-05's bound lowered from 1 K to 0.5 K, follow-up M4-12) (M4-11).
- The polar winter (`energy_balance`, "Sea ice" and "The winter
  inversion"; `sea_surface`; M4-28): the sea's ice spreads between the
  freezing point of sea water, 271.35 K, and 273.15 K, for its albedo and
  for the latent heat of its enthalpy (Wagner & Eisenman 2015), instead of
  over the 10 K of land's snow, so that a melting sea stays near 0 °C under
  the ice left; and over snow and ice in the dark the atmosphere's
  diffusion across an edge is scaled by the harmonic mean of the two
  cells' shares `1 − (1 − g) f w` (`f` the cover, `w` the share of the
  emission that the sun does not supply, `g` = 0.5), the winter inversion
  that keeps the transport aloft. `EnergyBalanceParams::ice_fraction` takes
  whether the cell is ocean; `EnergyBalance::new` panics if the ramp's
  heat capacity exceeds open water's (a non-convex enthalpy) or the share
  is not in (0, 1], and `SeaSurfaceModel::new` if the energy balance's
  freezing point of sea water is not the water's. On the Earth-parameter world of seed 1
  (40,000 cells, the coupled state) the frozen ocean poleward of 70° N
  swings by 33.0 K a year instead of 28.4 (observed at the drifting
  stations NP-7 and NP-8 of the central Arctic Ocean about 33–34 K), its
  coldest month −32.9 °C instead of −27.3, its warmest +0.1 °C instead of
  +1.1, and a patch of ice about 10° across survives September near the
  pole; the land poleward of 70° N swings by 34.9 K, the frozen ocean
  poleward of 70° S by 25.6 K. Earth's `A` and `D⊕` fitted again on the
  same world and to the same targets: the energy balance alone 202.8 W/m²
  and 0.612 W m⁻² K⁻¹ (204.0 and 0.543 before; 288.01 K, `P₂` −28.00 K,
  every band within 3.7 K), the sea surface with currents 203.0 and 0.549
  (204.1 and 0.486; its coupled state 287.98 K, `P₂` −28.00 K, every band
  within 4.1 K, 1.08 m/yr of precipitation). The balance step still holds
  the cells whose year reaches 263.15 K. Earth's energy balance is
  periodic in 20 years instead of 16 and its coupled loop in 22 instead of
  17 (40,000 cells); the Climate stage takes 1.4 to 1.6 times as long
  (release: 10,000 cells 55 → 79 s, 40,000 cells 242 → 326 s, 160,000
  cells 1,124 → 1,785 s). Accepted as limits with the owner (follow-up
  M4-29), bounds of other
  tickets' tests raised: 12 h at 0.3 bar and 60° (M4-15) 57 years on
  10,000 cells against 40 (bound 60), the thermal equator within 1.02° of
  the warmest latitude (M4-21; bound 1.1°), Earth's periodic states from
  their states run to 10⁻⁷ K 9.1 × 10⁻⁴ K (energy balance) and 1.09 ×
  10⁻³ K (sea surface) on 40,000 cells, 1.19 × 10⁻³ and 1.50 × 10⁻³ K on
  10,000 (M4-11; bound 2 × 10⁻³ K instead of 10⁻³ K) (M4-28).
- The periodic state under sea ice (`energy_balance`, "The
  extrapolation"; `coupling`; M4-29): after the balance step and its
  damping, the change of the start of the year is extrapolated to its
  limit, `x + Δ λ / (1 − λ)`, where it and the year before's are parallel
  (cosine at least 0.99) with a steady ratio `λ` in (0, 0.9] (Aitken's Δ²
  process for vectors, the minimal polynomial extrapolation of one term);
  and the first year that settles is stepped once more and extrapolated,
  once a run, where its last two changes allow it (a cosine of at least
  0.9), the run going on for a year (and keeping the year that settled if
  it does not settle again within its years). The energy balance and the sea
  surface (one driver) and the coupled loop, whose oscillation test skips
  the years while an extrapolation is digested. The slow mode of the
  frozen seas that the balance step holds no longer keeps a settled state
  1.5 times the last change from its periodic state: Earth's periodic
  states lie 1.8 × 10⁻⁴ K (energy balance), 1.1 × 10⁻⁴ K (sea surface)
  and 8.9 × 10⁻⁵ K (coupled loop) from their fixed points on 40,000 cells
  (9.1 × 10⁻⁴, 1.09 × 10⁻³ and 9.5 × 10⁻⁴ K before), in 13, 16 and 18
  years (20, 21 and 22); the tests' bounds back to 3 × 10⁻⁴ K and
  10⁻³ K. The slow planets of M4-15 on 10,000 cells: 12 h at 0.3 bar and
  60° in 37 years (57; bound back to 40), 24 h at 0.5 atm and 90° in 20
  and 22 (33 and 31; bound back to 30), corner 16 in 12 (bound back to
  20); the 8-hour planets at 0.1 bar as before (45° 71, 90° 45, 60° not
  settling; follow-up M4-31). Every planet of the bounds tests settles at
  seeds 1 to 3 (corner 16's coupled loop at seed 1 did not); the CLI's
  warnings test takes corner 80 at seed 7. The cost of a year under ice is
  follow-up M4-30.
- The cost of the sea ice (`energy_balance` and `sea_surface`, "Time
  stepping"; M4-30). Under ice or the winter inversion each Newton iteration
  of a sub-step solves its own matrix with the coarse levels of the month's
  first such iteration, kept for the month (in Earth's energy balance of
  10,000 cells 180 hierarchies instead of 1,950); each sub-step's iteration
  starts from the year before's prediction `T + (T'_{s+1} − T'_s)`, read from
  the balance step's record of the sub-steps before the months overwrite it
  (1.88 Newton iterations a sub-step instead of 2.71 in the energy balance,
  1.79 instead of 2.72 in the coupled loop); the sea surface solves the return
  of the upwelled heat under ice inside BiCGSTAB, whose operator is
  `A − s uᵀ`, instead of Sherman–Morrison's second solve of `z = A⁻¹ s` in
  each iteration; and each month's open-water `z` is solved the first time it is
  used, not in `SeaSurfaceModel::new` (on Earth never).
  `sparse::bicgstab_with` takes the operator as a closure. The Climate stage
  (Earth, seed 1, release): 65.8 → 21.3 s on 10,000 cells, 253.5 → 93.1 s on
  40,000 and 1,339.8 → 505.0 s on 160,000 (2.48, 2.33 and 2.35 times M4-10's).
  The periodic states are those of before within the solvers' tolerance (the
  same years; Earth's monthly temperatures within 1.05 × 10⁻⁶ K in the energy
  balance and 6.2 × 10⁻⁶ K in the coupled sea surface on 2,000 to 40,000
  cells); the years' changes now stop at a floor of a few 10⁻⁷ K, and the
  tests' references with the balance step run to 10⁻⁶ K instead of 10⁻⁷ K (the
  owner's decision).
- The balance step adds no sea ice by its shift (`energy_balance`, "The
  step's sea ice"; M4-31): in the step's sunlight `S(T + δ)` the ice
  fraction of an ocean cell at each sub-step is that at the shifted mean
  temperature but at most that at the sub-step's own, so that a shift may
  melt a sea's ice but not add any (a shift down kept the sea's small
  seasonal cycle of open water, while a sea that freezes swings like land
  and melts in its summer); land keeps its snow both ways, and `S` still
  does not fall as the shift rises. The planets of 8-hour days and 0.1 bar
  (10,000 cells, seed 1): obliquity 45° in 65 years (71), 60° in 51 (not
  periodic within 100 before), 90° in 33 (45); the tests' bounds 80, 60
  and 40 (the owner's decision). The rest is the retreat of the ice edge
  from the warm start, a cell every two to three years as in the model's
  own years (follow-up M4-32); the sea surface's own run of 60° on 10,000
  cells (93 years from its own warm start) stays out of its test. Some
  planets of short years settle later, the years freezing what the step
  froze before: corner 48 of the bounds tests (1,000 cells, seeds 1 to 3)
  in 24, 22 and 22 years instead of 14, 10 and 12, the coupled loops of
  corners 49 and 51 relaxed at seeds 1 and 3 (32 to 38 years instead of 13
  or 14); every planet of the bounds tests still settles.
- The partial years of the frozen seas (`energy_balance`, "The partial
  years"; M4-32): after the balance step and its damping, the seas under
  full ice at some point of the year (below the freezing point of sea
  water, those the step holds among them) run up to `PARTIAL_YEARS` = 10
  years of their own, the other cells fixed on their stepped seasonal
  cycle (each sub-step the energy balance's restricted to the frozen seas'
  rows, `EnergyBalance::frozen_substep`), and after each the other cells
  answer the frozen seas' change of annual mean through the annual operator
  (`frozen_answer`); a partial year costs about the frozen seas' share of a
  year, and a periodic state is kept. The planets of 8-hour days and 0.1 bar
  (10,000 cells, seed 1) are periodic in 20, 17 and 16 years at obliquities
  45°, 60° and 90° (65, 51 and 33), the tests' bounds 40 again; 12 h at
  0.3 bar and 60° in 19 (37), Earth with a year of 90 days (2,000 cells) in
  17 (27), Earth's energy balance in 13 years on 40,000 cells, 3.2 × 10⁻⁵ K
  from its state (1.77 × 10⁻⁴ K). The sea surface runs no partial years
  until M4-33. Where the year that first settles is refused its final
  extrapolation, the run goes on and tries again at the next year that
  settles (`FINAL_EXTRAPOLATION_TRIES` = 2), in both drivers: with the
  partial years Earth's last two changes were less often parallel, and a run
  stopped at the tolerance lay up to 1.2 × 10⁻³ K from its state.
- The sea surface runs the partial years of its frozen seas too
  (`sea_surface`, "The periodic state"; M4-33), in its own periodic state and
  in the coupled loop of the Climate stage: each sub-step of a partial year
  is the sea surface's restricted to the frozen seas' rows
  (`SeaSurfaceModel::frozen_substep`: the other cells' values in the
  diffusion, in the water their currents bring in and in the return of
  their upwelled heat; the frozen seas' own currents and upwelling in the
  matrix, the return of their own heat as a rank-one term), and the other
  cells answer through the sea surface's annual operator. The 8-hour planet
  at 0.1 bar and 60° (10,000 cells, seed 1) has its sea surface periodic in
  33 years instead of 84, back in its test; Earth's sea surface in 15 years
  on 40,000 cells, 3.4 × 10⁻⁵ K from its state (16 and 1.05 × 10⁻⁴ K), and
  its coupled loop in 15 instead of 18, 5.8 × 10⁻⁴ K from its fixed point
  (9.5 × 10⁻⁵ K; bound 10⁻³ K); every loop of the bounds tests settles, in
  fewer years summed (corner 96 in 10 instead of 99). The Climate stage
  takes longer where the frozen seas are strongly coupled to the open sea:
  Earth on 40,000 cells 110.5 → 127.0 s, a snowball (Earth at 1,282 W/m²,
  10,000 cells) 16.6 → 28.2 s (follow-up M4-34).
- The partial years stop at their slow mode (`energy_balance`, "The slow
  mode"; M4-34): where the frozen seas' changes of annual mean in two
  successive partial years are parallel to within `PARTIAL_YEARS_COSINE` =
  0.999 at a ratio of at least `PARTIAL_YEARS_RATIO` = 0.9 (the frozen seas
  and the open sea around them answering each other, a mode whose limit is
  not the periodic state), the partial years left are taken at once along
  the last change, each `min(λ, 1)` times the one before, and the partial
  years stop; in both models, in their periodic states and in the coupled
  loop. A refused final extrapolation is tried again only where the year's
  change exceeds a ninth of the tolerance (`tolerance × (1 −
  EXTRAPOLATION_RATIO) / EXTRAPOLATION_RATIO`), both drivers. Earth's
  energy balance on 40,000 cells runs 36 partial years instead of 72 in the
  same 13 years (46.0 → 37.6 s), its Climate stage 126.6 → 107.0 s (108.3 s
  before M4-33); a snowball's (Earth at 1,282 W/m², 10,000 cells) Climate
  stage 29.7 → 15.6 s (16.6 s before M4-33); the thin, fast planets keep
  their years.
- The balance step of the sea surface's mixed layer takes the drift of each
  ocean cell's column, `a φ(z) [(C − C_air)(y_o − x_o) + C_air (y_a −
  x_a)] / P`, instead of its surface's drift times the cell's whole heat
  capacity (`sea_surface`, "The mixed layer"; M4-35), which ran away where
  the air holds much of the column and lags its sea (corner 112 of the
  bounds tests, 10 bar at 1.26 m/s²); a periodic state is still a fixed
  point. Earth's two-layer sea surface keeps its 18 years (its golden value
  recorded again; no world has the two layers yet).
- The Climate stage's sea surface has the mixed layer under the air
  (M4-37): `SeaSurfaceParams::earth()` takes `γ` = 23.4 W m⁻² K⁻¹, so the
  stage's coupled loop and `monthly_sea_surface_temperature` run on the two
  layers, with the circulation of the sea-level air temperature (M4-35).
  The two layers' diffusion takes the winter inversion's shares of M4-28
  on land only, 1 at the ocean cells, where `1/γ` already separates the
  ice's surface from the transport (the owner's choice; with the shares at
  sea the frozen ocean north of 70° N swung by 36.5 K). `A` and `D⊕` of the
  model with currents fitted again on the coupled state, 203.0 → 203.4 W/m²
  and 0.549 → 0.561 W m⁻² K⁻¹ (one pair for both layers), and the moisture's
  gust speed `U_g` 2 → 1.5 m/s, whose coupled state rained 1.104 m/yr:
  on the 40,000-cell Earth-parameter world 287.99 K, `P₂` −28.01 K, every
  10° band within 4.2 K, 1.079 m/yr and 24.6 kg/m²; the subtropical west
  coasts 2.2 and 3.3 K colder than the east coasts, the eastern sides of
  the oceans in 45–65° N and S 2.5 and 5.1 K warmer (0.8, 1.4, 0.8 and
  3.0 K in the stage's single layer before); the frozen ocean north of
  70° N 32.6 K, −31.7 °C and +1.0 °C (33.0 K, −32.9 °C and +0.1 °C
  before); land poleward of 70° N 3 to 4.5 K warmer over the year, the
  continents of 30–60° swinging about 3 K more through the year, the
  tropics' land 0.8 K colder and their sea 0.4–0.7 K warmer. Earth's loop
  settles in 23 years on 40,000 cells (16 before), every planet of the
  bounds tests at
  seeds 1–3 (corner 96, without the partial years, in 89–90 years;
  follow-up M4-38); the stage takes 29.9, 161.6 and 936.9 s on 10,000,
  40,000 and 160,000 cells (22.1, 105.7 and 523.0 s). M4-28's bound of the
  frozen ocean's warmest month is +1.5 °C (+0.5 °C); the tests of the
  single layer's machinery take `single_layer()`, and those of M4-05 and
  M4-12 on Earth's sea surface, now the same model, are merged.
- M4-38: the sea surface's mixed layer runs the partial years of its frozen
  seas (M4-32 to M4-34), which it did not since M4-12: each such sea's
  surface and the air above it run them together, the other nodes held on
  their stepped cycle, and after each the other cells answer the change of
  the frozen seas' air through the single layer's annual operator, each air
  node shifted with its cell (M4-12 had answered the change of their
  surfaces, which moved the ice edge a cell a partial year and left Earth
  unsettled). `run_partial_years` runs on the nodes of a model's state
  (`FrozenSeasons::frozen_nodes` and `answer`), the energy balance and the
  single layer unchanged bit for bit. 8-hour days at 0.1 bar and 60° on
  10,000 cells settle in 19 years from the sea surface's warm start (61),
  Earth's sea surface in 16 years on 40,000 cells (21) and the stage's
  coupled loop in 19 (23), within its tolerance of the same state; corner 96
  of the bounds tests in 8 to 10 years (89 to 90) and the bounds planets in
  about a tenth fewer years summed. Limitations, accepted with the owner: as
  the single layer's, the partial years may stop on another stable periodic
  state with a few more seas open along the ice edge (the 60° planet: 4 to
  15 of about 7,000 seas), and corner 48 at obliquity 0° (off the bounds
  tests), whose loop settled without them, no longer settles within 100
  years at 17 of 24 seeds and eccentricities (follow-up M4-39), while corner
  96 at obliquity 0° and e = 0.6, which settled at none of seeds 1 to 8,
  settles at all of them. The CLI's warnings test takes corner 48 at
  obliquity 90° (seed 7), whose loop does not settle before or after. The
  stage on Earth's world takes 28.6, 163.9 and 957.1 s on 10,000, 40,000 and
  160,000 cells (29.8, 160.4 and 927.6 s): the partial years cost about the
  years they save.
- M4-39: a run drops the partial years of its frozen seas once they swing:
  where those of two counted years in a row do not settle (all ten run
  without reaching the tolerance or the slow mode) and the second moves the
  cells against the first (a negative inner product) by at least as much
  (the 2-norm), the second is undone and the run takes no more
  (`PartialYearsHistory`, `swings`; the energy balance, the single layer and
  the mixed layer, in `periodic_run` and the coupled loop). Corner 48 at
  obliquity 0° (off the bounds tests), whose partial years swung its frozen
  seas between ice and open water, settles again in each of the 23 of its
  24 seeds and eccentricities that settled before M4-38 (35 to 69 years),
  with the single layer in 23 (seed 6 at e = 0.0167 ends with a residual
  from the drive of 1.5 × 10⁻³ K, its relaxed loop falling by 0.93 a year);
  of M4-38's 864-planet scan only corner 48's 24 runs
  at obliquity 0° swing.
  Earth, the bounds planets, the thin, fast planets and the snowball never
  swing and are the same bit for bit.
- M4-44: with the Ekman overturning (an option, off in the Climate stage
  until M4-49) the upwelled water rises from a deep water at the coldest
  annual-mean sea-level temperature of an ocean cell (under ice the ice's
  surface, so that a sea that freezes gives the freezing point), at least
  the freezing point and at most water's critical temperature 647.096 K,
  instead of the freezing point (`deep_water_temperature_k`,
  `SeaSurfaceModel::with_overturning_and_deep_water`,
  `from_stress_with_deep_water`, `deep_water_k`; `sea_surface`, "The deep
  water"): the coupled loop gives each year's model that of the year
  before's means, and a frozen cell takes the heat of the warmer water that
  rises into it. Once relaxed, the coupled loop with the overturning is
  Anderson's acceleration of its drive, its next start and its deep water
  (depth 5, mixing 0.5, restarted where the residual more than doubles;
  `coupling`, "Relaxation"; `Coupled::deep_water_k`). Of the 135 planets of
  the bounds tests (1,000 cells) 130, 134 and 135 settle at seeds 1 to 3
  with the stage's `A` and `D` (125, 125 and 127 before; the hot, fast
  water worlds, corners 48, 50, 112–115, 120 and 122 at seed 3 in 16 to 66
  years) and with M4-40's fit, none that settled before lost; the rest are
  M4-45's. Earth's polar seas freeze, so its deep water is the freezing
  point and its loop with the overturning the same bit for bit; without the
  overturning nothing changes.
- M4-45: with the Ekman overturning the Ekman transport of the surface
  layer takes the friction of the grid, `max(r_E, 2Ω sin Δ)` with `Δ` the
  mean spacing of the cells, so that its equatorial frictional layer is at
  least one cell wide on each side of the equator
  (`SeaSurfaceParams::ekman_layer_spacings`, 1;
  `overturning_friction_rate_per_s`; `sea_surface`, "The friction of the
  grid"): on fast rotators the layer of Zebiak & Cane's `r_E` (0.76° on an
  8-hour day) was narrower than the cells, and the hot water worlds'
  coupled loops did not settle. Every one of the 135 planets of the bounds
  tests (1,000 cells) now settles at seeds 1 to 3 with the stage's `A` and
  `D` and with M4-40's fit (130, 134 and 135 before), in about a fifth
  fewer years. The friction is `r_E` wherever the grid resolves the layer
  (Earth from 7,977 cells, so Earth on 10,000 and 40,000 cells is the same
  bit for bit); on coarser grids it weakens the equatorial upwelling (Earth
  on 1,000 cells: 12 Sv within 5° instead of 32, 0.55–0.78 PW across
  10–20° N instead of 1.07–1.17). The coastal upwelling keeps `r_E`. The
  coupled loop's acceleration refuses a step at or above twice the largest
  value, and with the overturning the loop settles only once the deep
  water's own residual is within the tolerance (`coupling`, "Relaxation";
  neither changes a loop of the bounds planets). The hot water worlds on
  10,000 cells were M4-46's: at seed 3 7 of the 11 settled (4 without the
  friction), but corner 122, which settled without it, did not end within
  30 minutes, and corners 57 and 59 swung by about 117 K a year; with the
  stage's models since M4-52, 27 of their 33 loops at seeds 1 to 3 settle,
  corners 57, 59 and 122 among them, and the six left, of corners 112–114,
  are M4-54's (M4-46). Without the overturning nothing changes.
- M4-48: with the Ekman overturning the coupled loop is relaxed, and so
  accelerated, also from the year after it stalls, a year whose largest
  residual exceeds half that of three years before (`STALL_YEARS`,
  `STALL_FRACTION`, `stalls`; `coupling`, "Relaxation"), besides M4-20's
  oscillation. Earth's loop with the overturning did not settle on the
  160,000-cell world of seed 1 (M4-43), nor on half of the 10,000-cell
  worlds of seeds 1 to 16: not because of the grid but of those worlds,
  whose equatorial sea surface and the circulation's thermal anomaly drive
  each other chaotically (the Bjerknes feedback), the residual never
  reversing. With M4-40's `A` and `D` the world of seed 1 now settles in 22,
  28, 28, 39 and 34 years on 10,000, 40,000, 80,000, 160,000 and 650,000
  cells (46 and 56 years on 10,000 and 40,000 before, the same state), and
  every 10,000-cell world of seeds 1 to 16 in 22 to 30 years; every planet
  of the bounds tests still settles at seeds 1 to 3, those whose residual
  halves within three years the same bit for bit. The stage does not take
  the overturning yet (M4-49), so no world changes.
- M4-49: the Climate stage takes the Ekman overturning of M4-36, with the
  deep water, the acceleration, the friction of the grid and the stall of
  M4-44, M4-45 and M4-48: `SeaSurfaceParams::earth()` has
  `ekman_overturning` on, and
  `single_layer()` keeps the coastal upwelling of M4-05. `A` and `D` of the
  model with currents are fitted again on the coupled state
  (`EARTH_OLR_AT_FREEZING_W_M2` 203.4 → 203.0 W/m²,
  `EARTH_DIFFUSION_W_M2_K` 0.561 → 0.400 W m⁻² K⁻¹, M4-40's fit): Earth's
  world of 40,000 cells gives 288.030 K, `P₂` −27.984 K, every 10° band
  within 4.70 K of North & Coakley's fit, 1.060 m/yr and 24.9 kg/m² at the
  same gust speed. Its ocean carries 1.90, 1.86 and 1.73 PW northwards at
  10–20° N (0.19–0.39 PW with the coastal upwelling) and the equator of
  its large ocean is 5.4–6.3 K colder than 5–10° N and S, its rain in two
  bands either side of it; the frozen Arctic swings by 35.5 K, and the
  northern land poleward of 50° N is 2–4 K colder. Earth's coupled loop
  stalls and is accelerated (M4-48): 28 years on 40,000 cells and 22 on
  10,000 (19 and 16 before; 56 and 46 without the stall, M4-43's
  implementation), and 39 on 160,000 (not periodic after 100 years without
  the stall, M4-43); the stage takes 1.4–1.5 times as long as before on
  10,000 to 160,000 cells. The tests' bounds on Earth's loop (35
  years), on the sea surface with the energy balance's winds alone (no
  longer near the calibration: −31.5 K) and on the slow sea surfaces (50
  years) are raised to what they measure, the owner's decisions (M4-43,
  M4-49); Earth's loop is relaxed by its stall only. Every planet of the
  bounds tests settles at seeds 1 to 3, every model, without a warning.
  Off their box, of M4-38's 864 planets 34 coupled loops do not settle
  (51 before): 28 newly settle (all 18 of corner 48's among them) and 11
  are newly unsettled, 8 of the dry corner 16's (the refit of `A` and `D`
  unsettling 7 of them) and 3 of hot water worlds (corner 48 at obliquity
  45°, orbit 0 at obliquity 0°; the overturning; follow-up M4-51); the
  CLI's warnings test takes orbit 0 at obliquity 0°, whose loop does not
  settle.
- M4-52: the Climate stage takes the warm pool of M4-41:
  `CirculationParams::for_planet` has the equatorial easterly (Earth's
  half-width 5°) and `SeaSurfaceParams::earth()` the equatorial thermocline;
  `single_layer()` and the model without the overturning have no
  thermocline. `A`, `D` and the gust speed are fitted again on the coupled
  state (`EARTH_OLR_AT_FREEZING_W_M2` 203.0 → 203.2 W/m²,
  `EARTH_DIFFUSION_W_M2_K` 0.400 → 0.455 W m⁻² K⁻¹,
  `MoistureParams::GUST_SPEED_M_S` 1.5 → 0.5 m/s): Earth's world of 40,000
  cells gives 288.023 K, `P₂` −27.984 K, every 10° band within 4.45 K,
  1.097 m/yr and 23.8 kg/m² (1.133 m/yr at 1.5 m/s). The equator of its
  large ocean is 29.18 °C in its western third and 23.36 °C in its eastern
  (24.79 and 22.60 °C before; the Pacific's warm pool about 29–30 °C, its
  cold tongue about 24–25 °C), its coldest equatorial water 17.61 °C
  instead of 11.05 °C, under an easterly along the whole equator (−3.19
  and −4.29 m/s in the western and eastern thirds); its ocean carries 1.35,
  1.35 and 1.26 PW northwards at 10–20° N (1.73–1.90 PW before), and the
  tests' bound on it is lowered from 1.3 to 1.2 PW (the owner's decision);
  the rain returns to the equator from the bands at 10–20°. Earth's loop
  settles in 25 years on 40,000 cells, 20 on 10,000 and 27 on 160,000,
  accelerated from its stall in years 20 and 14 on the first two. The sea
  surface alone (`monthly_sea_surface_temperature`, new
  `standalone_waters_k`) takes the thermocline's water of its energy
  balance's state, as the coupled loop's first year does; the moisture of
  the energy balance's winds over it rains 1.114 m/yr, and that test's
  bound is raised to 1.15 m/yr (the owner's decision). Every planet of
  the bounds tests settles at seed 3; at seeds 1 and 2 two hot water worlds
  of 10 bar and 8-hour days are chaotic under the easterly and not periodic
  after 100 years (corner 112 at seed 1, corner 123 at seed 2), and the
  thermocline's depth spans −2,199 to +2,126 m on the bounds planets, its
  water warming a colder mixed layer on hot water worlds (follow-up
  M4-53). Off the box, of M4-38's 864 planets 35 coupled loops do not
  settle (34 before); the CLI's warnings test takes corner 48 at obliquity
  45° and e = 0.3, orbit 0 at obliquity 0° now settling. The tests of the
  coupled loop's and the overturning's machinery run on the models of
  M4-49 (`test_worlds::m4_49_coupled_run`; `coupled_run_with` takes the
  energy balance's parameters too), their values unchanged. The stage takes
  0.86, 0.88 and 0.82 times as long as before on 10,000, 40,000 and
  160,000 cells (fewer years).
- M4-47: `earth_reaches_its_coupled_periodic_state`'s bound on Earth's
  coupled loop with the overturning is brought back from 35 to 30 years
  and checked on both the 10,000- and the 40,000-cell worlds (20 and 25
  years, accelerated from the stall of M4-48; 26 and 32 without it);
  M4-52's `earth_has_a_warm_pool` keeps its 35. The loop's slow mode is documented
  (`coupling`, "Relaxation"; the design document): the circulation's
  answer to the equatorial sea-surface temperatures, falling by about
  0.75 a year with the residual moving along the equator, not the deep
  water or the frozen seas. No world changes.
- M4-50: the Ekman overturning's strength on the Earth-parameter worlds of
  other seeds is measured and documented (`sea_surface`, "Limitations";
  the design document): on 41 worlds of 10,000 and 40,000 cells every
  coupled loop settles and the ocean carries 0.91 to 2.86 PW at 10–20° N
  and S (1.79 ± 0.36 PW in each hemisphere's mean; observed about 1.5–2),
  following the ocean's share of the band within 5° of the equator, with
  the large oceans' equators at 21.0 to 30.7 °C (M4-48's 160,000-cell
  world of seed 1 had 13 °C before the warm pool of M4-52, now 21.7 °C);
  finer grids carry 7–18 % more and cool the equator (the default grid's
  world of seed 1, 650,000 cells: 2.00–2.32 PW, its large ocean's equator
  at 19.6 °C). The transport is carried
  by the deep ocean's heat returned by area, not by the Ekman transport,
  which the weak trades keep small (follow-up M4-55). A new release test,
  `the_overturning_carries_heat_on_other_worlds`, holds three such worlds
  within 0.8–2.9 PW and their equators at 20–31 °C, colder than either
  side. No world changes.
- M4-51: the balance step's sunlight `S(T + δ)` keeps each land cell's snow
  at that of its own sub-steps: a shift neither adds snow to land nor takes
  any (a sea's ice as before: taken, never added). The step had cycled on
  the mountains of dry, fast planets in the ramp of the snow's albedo
  (corner 16 of the bounds tests, whose sea level lies 13.6 km below its
  highest land: shifts of +11 to +38 K on drifts of a tenth of a kelvin,
  undone by the next year), where the land forgets a shift of its start
  within the year. In M4-38's scan of 864 planets (1,000 cells) corner
  16's energy balance now settles in all of its 96 runs (25 did not) and
  10 coupled loops are not periodic after 100 years instead of 35 (corner
  16's 8 instead of 32; corner 48's two at obliquity 45° and e = 0.3,
  follow-up M4-56); the bounds planets as before (corner 16's energy
  balance in 19 years at seed 3 instead of 12); Earth's energy balance in
  the same 13 years on 10,000 and 40,000 cells, its mean within 10⁻⁶ K.
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point`: Earth's
  1,000-cell loop without the friction of the grid stalls again (year 12)
  and settles accelerated in 23 years, 7.7 × 10⁻⁴ K from the loop with
  `β` = 1 (27 years). New tests `a_dry_planet_s_mountains_settle` and
  `a_dry_planet_s_coupled_loop_settles`; `the_step_adds_no_sea_ice` is now
  `the_step_moves_no_snow_and_adds_no_sea_ice`.
- M4-56: once the coupled loop is accelerated, Anderson's acceleration takes
  the drive, the ocean's state (its cells and their air nodes) and the deep
  water, and a land cell's start is the year's own, after the balance step;
  and the step's damping is released, each node's factor doubling back to 1
  every year instead of halving and doubling with the drifts, which then run
  from the acceleration's start. On the dry corner 16 the acceleration had
  thrown the land's highlands back through the snow's ramp year after year,
  and on the hot water world corner 48 the damping's factors had changed
  the accelerated map every year. In M4-38's scan of 864 planets (1,000
  cells) 1 coupled loop is not periodic after 100 years instead of 10, the
  slow mode of corner 16's energy balance at seed 2, 90°, e = 0.3 (follow-up
  M4-57), and the loops take 15,176 years summed instead of 16,745; the
  bounds planets settle as before at seeds 1 to 3 (corner 114 at seed 1 in
  92 years instead of 48); on 10,000 cells 27 of the 33 loops of the hot
  water worlds, as before (corner 113 at seed 2 now, at seed 1 no longer);
  Earth's loop in the same 20 and 25 years on 10,000 and 40,000 cells. Some
  hot water worlds have several periodic states (corner 48 at 45°: a cold
  equatorial band or a warm equator, 5.7 K RMS apart at seed 4), which an
  accelerated loop reaches one or the other of. New tests
  `a_dry_planet_s_accelerated_loop_settles`,
  `a_hot_water_world_s_accelerated_loop_settles`,
  `the_acceleration_leaves_out_the_land` and `a_released_damping_doubles_back`;
  the CLI's warnings test takes corner 16 at 90°, e = 0.3, seed 2, since
  corner 48 at seed 4 settles.
- M4-57: the extrapolation of the year's change also takes a slow mode
  whose ratio lies above 0.9: where the year's change is parallel to the
  one before to within a cosine of 0.9999, their ratio `λ` lies in
  `(0.9, 0.98]` and within `0.05 (1 − λ)` of the ratio the year before, the
  next start moves on by `λ / (1 − λ)` times the change, in the energy
  balance's and the sea surface's periodic states and in the coupled loop
  (the ordinary extrapolation, the final extrapolation and its retry
  unchanged). On the dry corner 16 the model's own year has such a mode on
  highlands whose surface crosses the snow's ramp under a high sun (an
  eigenvalue of 0.973 of the year's Jacobian there), which the balance
  step, without the land's snow, could not speed up: its energy balance
  with the sea surface's `A` and `D` at seed 2, 90°, e = 0.3 and at seed 1,
  60°, e = 0.0167 was not periodic after 100 years (0.133 and 0.075 K from
  its periodic state) and settles in 38 and 45 years (2.7 × 10⁻³ and
  3.7 × 10⁻⁴ K from it), and the coupled loop at seed 2, 90°, e = 0.3 in
  50. In M4-38's scan of 864 planets (1,000 cells) every energy balance and
  every coupled loop settles (2 and 1 did not), in 7,333 and 15,092 years
  summed (7,413 and 15,176); the bounds planets' energy balances, the hot
  water worlds on 10,000 cells and Earth are the same bit for bit, the
  bounds planets' loops but corners 84 and 86 at seed 1 (a year or two
  sooner). New tests `the_extrapolation_takes_a_slow_steady_mode`,
  `a_dry_planet_s_slow_land_mode_settles` and
  `a_dry_planet_s_slow_land_mode_settles_in_the_loop`;
  `the_extrapolation_refuses_what_is_not_geometric` refuses a ratio of 0.99
  instead of 0.95, which the slow mode now takes; the CLI's warnings test
  takes corner 123 at seed 2, since corner 16 at seed 2, 90°, e = 0.3
  settles.
- M4-53: the equatorial thermocline's depth is bounded within the
  wind-driven layer, `0 ≤ h ≤ H_w` (`H_w` = `OceanParams::layer_depth_m`,
  1,000 m): the linear balance had lifted it above the surface on 41 of the
  381 planets of the bounds tests with an equatorial ocean (to −2,001 m) and
  pushed it to +1,796 m; at the surface the upwelled water's contrast is
  `κ(0)` = 0.893 instead of up to 0.972. A thermocline whose mean depth `H`
  lies below the layer panics. The equatorial easterly's band is at least a
  mean spacing of the grid wide
  (`CirculationParams::EQUATORIAL_EASTERLY_MIN_SPACINGS` = 1; Earth's 5°
  from 1,650 cells), so that a coarse grid resolves it: on the 1,000 cells
  of the bounds tests corner 123 at seed 2 (13,000 km, 8-hour days, its band
  2.0°) settles in 17 years instead of not after 100, and every coupled
  loop of the bounds planets settles at seeds 1 to 3 (1,511, 1,375 and 1,390
  years summed), and every one of M4-38's 864. The thermocline's water
  still warms colder mixed layers (stated in `sea_surface`'s "Limitations";
  follow-up M4-58). New tests `the_thermocline_lies_within_the_wind_driven_layer`,
  `the_mean_depth_lies_within_the_wind_driven_layer` and
  `the_equatorial_easterly_is_at_least_a_grid_spacing_wide`; the
  thermocline's tests of strong stresses expect the bounded depth; the
  CLI's warnings test takes corner 112 at seed 8, since corner 123 at seed 2
  settles.
- M4-54: the Climate stage's sea surface mixes laterally (Added): its
  subtropical fronts, one cell wide under the upwind advection, now span
  about a cell, and the coupled loops of the hot water worlds of 10 bar,
  8-hour days and a 90-day orbit (corners 112–114) settle: on 10,000 cells
  every one of the 33 loops of M4-46's 11 hot water worlds at seeds 1 to 3
  (27 before; 1,260 years summed against 1,614), corners 112–114 at seeds 4
  to 6, and at seed 1 on 40,000 cells. On 1,000 cells, whose fronts it
  leaves a cell wide, corner 114 at seeds 2 and 3 is not periodic after 100
  years (seed 3 is the bounds tests': their list of unsettled sea surfaces
  takes corner 114), nor are 3 loops of corners 112–127 at seeds 1 to 10
  (4 before) and 11 of M4-38's 864 (corner 48 at obliquity 0°; none
  before), accepted by the owner; a mixing of the grid that settled them
  was measured and left out. The mixing moves the sea surface of the small
  water worlds of thin air (1,500 km, 0.1 bar, all water) by 19–26 K RMS on
  every grid, the contrast of its zonal mean from about 130 K to 57–76 K
  (the largest change, orbit 0 at e = 0.99 and obliquity 90°, 16 K on 1,000
  cells and 58 K on 10,000 of a sea surface of 700–3,100 K).
  Earth's calibration stays within its
  bounds with `A` and `D` unchanged (288.135 K, `P₂` −27.534 K, the worst
  band 4.70 K); its coastal upwelling bands and equatorial cold band are
  warmer, and the debug builds' bound on the equator's coldness below its
  5–10° N and S is 1.5 K instead of M4-36's 2 K (measured 1.90 K). M4-49's
  machinery models (`test_worlds::overturning`, `coastal`) keep no mixing;
  the tests of M4-56 and M4-57 run the stage's sea surface without it
  (`unmixed`), whose planets settle otherwise; Earth's 10,000-cell loop no
  longer stalls (24 years) and its 40,000-cell loop is accelerated from
  year 22 (26 years); M4-46's release test takes corner 114 at seed 2 on
  10,000 cells.
- M4-58: the Climate stage's upwelled water is never warmer than its mixed
  layer (Added): the warming of colder seas by the thermocline's water and
  by the deep water, on 167 of the bounds tests' 405 planets at seeds 1 to
  3 (up to 2.5 × 10¹⁵ W) and 487 of the 864 off the box (more than the whole
  upwelling cooled on 139), is gone; a frozen sea no longer takes the heat
  of a warm deep water (M4-44's `c_i (T_d − T_fz)`). The coupled loops of
  the bounds planets take 4,031 years summed at seeds 1 to 3 (4,044), one
  not periodic after 100 years (corner 112 at seed 1; two before), so the
  bounds tests' list of unsettled sea surfaces is empty; the 864 keep their
  11; on 10,000 cells corners 112–114 leave 4 of their 18 loops at seeds 1
  to 6. Earth's calibration and warm pool stay within their bounds
  (288.136 K, `P₂` −27.531 K, 29.72 and 24.00 °C), their measured comments
  updated.
- M4-59: the documentation of the sea surface (`sea_surface`, "The stable
  column" and "Limitations"), of the coupled loop (`coupling`,
  "Convergence") and the design document's 計算の流れ record why the hot
  10-bar water worlds' loops are slower on 10,000 cells under the stable
  column (9 of the 36 loops of corners 112–114 at seeds 1 to 12 not
  periodic after 100 years, 1 without it): their equatorial band's
  upwelling out of the exchange, their equator against the extratropics a
  weakly damped mode with several periodic states; not the law's kink on
  corner 114 nor the acceleration's tuning; 7 of the 9 settle within 300 years. The owner
  accepted the remainder; no change to the model.
- M4-13: the moisture's evaporation is limited by the energy that pays for
  it (`moisture`, "The energy limit"; the design's 気候モデル / 構成要素,
  row 水蒸気; option 1, chosen by the owner): each cell evaporates at most
  the latent heat of the sunlight it absorbs, `E_max = G / L(T_s)` with `G`
  the energy balance's `Q (1 − α)`, its annual mean on the ocean (whose
  mixed layer stores the season's heat) and its month's on land; the ocean
  `min(C_E U (ρ_vs − W/H_w), E_max)`, land `min(β P, E_max)`. So no
  planet's latent heat flux exceeds its absorbed sunlight; the energy
  balance, which holds the latent heat implicitly in `A`, `B`, `D` and `γ`,
  and with it the temperatures, winds and currents are unchanged. New
  `moisture::evaporation_energy_w_m2`, `MoistureModel::month_limited`,
  `MoistureMonth::evaporation_limit_kg_m2_s` and `MoistureStep::limited`;
  `monthly_moisture`, and so the Climate stage, use the limit, while
  `MoistureModel::month` stays the unlimited model of M4-06 bit for bit.
  The sub-steps' rows have four pieces (raining or not, limited or not), the
  nonlinear sweeps take them in order and the active set method has two
  sets; the balance step's year operator and the Newton–Krylov step's
  linearised year take the limited sub-steps. Earth's calibration world
  rains 0.971 m/yr instead of 1.097 with 23.6 kg/m² of precipitable water
  (its land evaporating 1.89 mm/day instead of 3.12, its ocean unchanged,
  its wettest cell 49 mm/day instead of 84), within the targets with `U_g`
  unchanged; the 2,500 W/m² planet rains 12.5 mm/day instead of 110 (its
  latent heat flux 363 W/m² against 447 W/m² absorbed). The moisture's
  periodic state takes about 20 % longer (Earth 4.36 → 5.23 s on 40,000
  cells, 0.87 → 1.04 s on 10,000).

- M4-18: the maps of the climate fields share one scale per quantity, in
  the world directory and in the viewer (`world_dir::map_colours`, ticket
  M4-18, the owner's choice): the 13 temperature fields viridis from their
  smallest to their largest value; the 13 precipitation fields viridis on a
  square-root scale from their smallest value to their area-weighted 0.999
  quantile (the largest 0.1 % of the area drawn in the top colour); the
  wind's and the currents' east and north components the diverging map
  around 0 over ± the area-weighted 0.999 quantile of `|v|` over both. The
  scales come from the world, not from fixed SI bounds. M4-17's
  650,000-cell world of Earth, seed 1: 0 to 43 mm/day where the largest
  rain is 206, ±0.038 m/s where the largest current is 0.167, so the
  deserts, the rain bands and the gyres show; writing the world takes
  about 1 s longer (0.55 s for the ranges). Every other map is unchanged
  byte for byte.

- M4-61: the climate's parameters tuned on Earth's relief by M4-60 are the
  defaults. The coupled state's energy balance
  (`SeaSurfaceParams::energy_balance`) takes `A` = 209.5 W/m² and `D⊕` =
  0.475 W m⁻² K⁻¹ (203.2 and 0.455 before) and its own albedos and winter
  inversion's share, the new `SeaSurfaceParams::EARTH_OCEAN_ALBEDO` (0.283),
  `EARTH_LAND_ALBEDO` (0.28), `EARTH_ICE_ALBEDO` (0.55) and
  `EARTH_INVERSION_TRANSPORT_FACTOR` (0.7), in place of the energy balance
  alone's (0.263, 0.363, 0.6 and 0.5); the energy balance without currents,
  which starts the coupled loop, keeps its constants.
  `SeaSurfaceParams::AIR_SEA_COUPLING_W_M2_K` is 27.4 W m⁻² K⁻¹ (23.4), and
  `MoistureParams`' threshold 0.7 (0.85), gust speed 3.75 m/s (0.5),
  recycling 0.59 (0.6) and divergent fraction 0.15 (0.5). Each constant's
  documentation gives its range and source. `moisture::monthly_moisture`
  and `evaporation_energy_w_m2` limit the evaporation with the albedo of
  the coupled state's energy balance, as the Climate stage does (that of
  `EnergyBalanceParams::for_planet`, then the same, before).
  `kuniumi calibrate` without overrides meets every threshold of "broadly
  match" on 40,000 cells (M4 met in `docs/roadmap.md`).
  `tools/calibrate_search.py` prints every tuned parameter in its `--set`
  arguments (only those that differed from their `default` before), so
  that they reproduce the tuned run with the new defaults.
- M4-62: ice sheets in the coupled state's energy balance. Land whose
  warmest month leaves it under snow is an ice sheet, its share the snow
  cover of that month (`EnergyBalanceParams::ice_sheet_share`), which the
  coupled loop sets each year from the year before's monthly means
  (`EnergyBalance::ice_sheet_shares`, `set_ice_sheets`). Under snow it
  takes the albedo `α_sheet` (the new `ice_sheet_albedo`;
  `SeaSurfaceParams::EARTH_ICE_SHEET_ALBEDO` 0.72) in place of the zonal
  snow and sea ice's `α_ice` (`snow_albedo`, `albedo_with_ice_sheet`), and
  in the dark its reported surface temperature lies `min(k z, 25 K) s f w`
  below the column's (`ice_sheet_inversion_k_m`,
  `EARTH_ICE_SHEET_INVERSION_K_M` 4.5 K/km,
  `EnergyBalanceParams::ICE_SHEET_INVERSION_MAX_K` 25 K; `ice_sheet_inversion_k`,
  `EnergyBalance::month_surface_temperature_k`), the energy balance and
  the snow and the moisture keeping `T − Γ z`. The coupled state's `A`
  (`EARTH_OLR_AT_FREEZING_W_M2`) is 208.25 W/m² (209.5), tuned with them;
  the energy balance alone has no ice sheets (`α_sheet = α_ice`, `k = 0`).
  The moisture's energy limit takes the ice sheets' albedo.
  `kuniumi calibrate`: the `--set` keys
  `sea_surface_balance.ice_sheet_albedo` and
  `sea_surface_balance.ice_sheet_inversion_k_m` (41 keys), and the January
  and July zonal means in `report.txt` (`zonal_january`, `zonal_july`);
  `tools/calibrate_search.py --keys` tunes a subset of the configuration,
  which gains the two parameters. On Earth's relief (40,000 cells) the
  Antarctic bands from 67.5° S to 87.5° S are within −1.0 to +3.6 K of the
  reanalysis in the annual mean (+4.4 to +11.8 K before) and −3.4 to
  +3.1 K in July (+4.1 to +12.1 K); the temperature's RMS 1.525 / 1.839 /
  2.118 K (annual, January, July; 2.487 / 2.270 / 2.913 before), 2.775 K
  over land (4.502), the global mean +0.118 K (+0.091); Greenland's ice
  sheet 7–14 K too cold above 1.5 km (3–4 K before; follow-up M4-63), the
  observed budget a new draft (M4-68).
- `kuniumi calibrate` reads two more files from `--data`,
  `toa_absorbed.kraster` and `toa_outgoing.kraster` (M4-68): run
  `tools/earth_data.py download` and `convert` again on an existing data
  directory.
- M4-69: an ice sheet emits Budyko's law at the surface it reports,
  `A + B (T − I − T₀)` with `I` its surface inversion at the start of each
  sub-step (`EnergyBalance::inversion_emission_w_m2`, in the sub-steps of
  the energy balance and of both layers of the sea surface; their budgets
  emit the same): over the Antarctic plateau the emission follows the cold
  surface below the inversion (Schmithüsen et al. 2015), and the column
  keeps the heat that the transport brings above it. Within the linear
  law's fitted range only: the whole cut from a column's sea-level
  temperature of 240 K, none at and below 230 K, linear between
  (`EnergyBalanceParams::ice_sheet_emission_share`,
  `ICE_SHEET_EMISSION_FULL_K`, `ICE_SHEET_EMISSION_NONE_K`), so that the
  bounds tests' coldest corners settle. The coupled state's
  `k` (`EARTH_ICE_SHEET_INVERSION_K_M`) is 6.5 K/km (4.5) and its `A`
  (`EARTH_OLR_AT_FREEZING_W_M2`) 209.0 W/m² (208.25), tuned again on
  Earth's relief; `α_sheet` stays 0.72. `kuniumi calibrate`'s budget
  (`model_budget`, which takes the reported surface temperatures too)
  emits the same law. On Earth's relief (40,000 cells) the four bands
  poleward of 70° S emit +0.4 to +5.6 W/m² against the reanalysis in the
  annual mean (+12.7 to +21.1 before) and +0.5 to +8.6 in July (+17.3 to
  +27.5), and take +2.9 to +9.6 W/m² from the transport (+11.6 to +30.4);
  the five Antarctic bands' temperature is −2.4 to +3.1 K off in the
  annual mean and −4.9 to +3.1 K in July (−1.0 to +3.6 and −3.4 to +3.1);
  the temperature's RMS 1.685 / 2.011 / 2.265 K (annual, January, July)
  and 2.998 K over land (1.525 / 1.839 / 2.118 / 2.775 K), the global mean
  −0.037 K (+0.118). Greenland's ice sheet, already too cold, cools
  further (follow-up M4-63); the Arctic's summer sea ice is a new draft,
  M4-70.
- M4-71: the sea ice's thickness stops at a cap, `h_max` = 5 m
  (`SeaSurfaceParams::sea_ice_max_thickness_m`, `SEA_ICE_MAX_THICKNESS_M`;
  infinite for none), so that a sea under perennial ice without a summer
  reaches a periodic state: a row's conduction over a sub-step is at most
  what freezes its ice up to the cap at the start's surface, and none
  through ice at the cap, which insulates the sea below it. With the
  thickness switched on (`kuniumi calibrate --set
  sea_surface.sea_ice_conductivity_w_m_k=2`, or the stage's models with
  `k_i` = 2 W m⁻¹ K⁻¹) the coupled loops of the bounds tests' planets at
  seeds 1 to 3 settle but two (accepted by the owner: corner 16 at seed 3
  and orbit 4 at seed 1), against 94 unsettled without the cap, in 1.05 to
  1.10 times the years they take without the thickness; Earth's relief is
  the same within the report's printed digits (its ice stays below 5 m).
  Still off in the Climate stage, so no world changes.

### Removed

- The hand-written argument parser and usage text of the CLI (M1-09).
- `SeaSurfaceParams::with_mixed_layer`: `earth()` has the mixed layer
  (M4-37).

### Fixed

- The coupled loop's acceleration leaves out the ice nodes of the sea
  ice's thickness (M4-71): their 0 where there was no ice beyond the ramp's
  lowered the guard of Anderson's step (every proposed value above half the
  smallest) to 0, so that with the thickness switched on a planet without
  any ice took other steps (corner 113 of the bounds tests did not settle
  at seeds 2 and 3); they now keep the year's own end. No world changes
  (the thickness is off in the Climate stage).
- The two rustdoc warnings of the workspace: the public documentation of
  `kuniumi_io::colormap` no longer links to the private `VIRIDIS`, and that
  of `kuniumi_sphere::points` no longer spells out the target of its `TAU`
  link, which resolves to `core::f64::consts::TAU` as before (M2-09).
- `kuniumi_io::chart::histogram` no longer loops forever on an x axis more
  than 2⁵³ steps from 0, where `k + 1` rounds to `k`: the vertical lines
  are counted, at most one more than the lines the axes may hold, and fall
  on the columns of the nearest doubles; every chart drawn before is the
  same pixel for pixel. The mean land elevation and mean ocean depth of
  `kuniumi_sim::metrics` no longer overflow to infinity when `Σ a_i v_i`
  does (a sea level of 1.7e308 m on a grid in sr), but fall back to the
  weights `a_i / Σ a_i`; the bits are unchanged wherever the old result
  was finite (M2-15).
- D-06 (`docs/decisions.md`) and the project table of the design list
  `kuniumi-config` as an existing crate, no longer as planned (M2-16).
- `kuniumi_io::world_dir::write` returns `InvalidInput`, before writing
  anything, for a `surface_height` whose elevations need more than 10⁶
  bins of 100 m (a relief of about 100,000 km) for the histogram of
  `metrics.txt`, instead of panicking above 2³¹ bins and needing up to
  17 GB for the shares below that (and a line of `metrics.txt` per bin).
  `kuniumi_sim::metrics::Hypsometry::new` holds at most
  `MAX_HYPSOMETRY_BINS` = 10⁶ bins (8 MB; formerly 2³¹), and the new
  `Hypsometry::bins_needed` counts them beforehand with the histogram's
  own arithmetic. Every output for an existing seed is unchanged (M2-18).
- `SphereGrid::validate`, and with it `SphereGrid::from_parts`,
  `kuniumi_io::grid_file::read_grid` and `world_dir::read`, takes time
  linear in the size of the grid for every input. A crafted grid whose
  hub lists every other cell (a wheel) took time quadratic in the cells,
  1.14 s for 100,000 cells and about 56 s for 650,000 (release), because
  each neighbour's ring was searched for the reverse entry; the entries
  are now grouped by the cell they list with a counting sort (8 bytes per
  entry and 12 per cell while validating, 39 MB for 650,000 cells), and
  the wheels take 0.009 s and 0.11 s. Results and the first error are the
  same for every input; the 650,000-cell Fibonacci grid validates in 0.08
  to 0.09 s instead of 0.10 s (M1-13).
- `SphereGrid::validate`, and with it `SphereGrid::from_parts`,
  `kuniumi_io::grid_file::read_grid` and `world_dir::read`, rejects a ring
  that does not go around its cell exactly once, with the new
  `GridError::Winding { cell, turns }` ("cell N has no neighbours", or
  "neighbours of cell N go around it K times, not once"). Before, the
  octahedron with the ring of +Z listed twice, a hub whose five neighbours
  form a pentagram, a cell without neighbours and a grid without any
  adjacency were accepted. The turns are counted exactly with `orient3d`,
  in `d − 1` predicates per ring of `d` entries and no memory; a ring that
  lists a neighbour twice always turns at least twice. Every grid
  `SphereGrid::from_points` builds is unchanged and passes; the
  650,000-cell Fibonacci grid validates in 0.12 s instead of 0.08 to
  0.09 s, and the 100,000-cell wheel of M1-13 in 0.012 s (M1-14).
- `SphereGrid::validate`, and with it `SphereGrid::from_parts`,
  `kuniumi_io::grid_file::read_grid` and `world_dir::read`, rejects a grid
  whose rings each go once around their cell but whose triangles do not
  fit together into one tiling of the sphere, with the new
  `GridError::Fan { cell, neighbor }` ("neighbours of cells A and B do not
  fit together") and `GridError::Covering { times }` ("the cells cover the
  sphere K times, not once", or "the grid has no cells"). Before, two
  octahedra side by side as one grid of 12 cells, and the wheels of M1-13
  with five or more cells, whose rim cells close their rings with
  triangles across the base that no neighbour shares, were accepted. After
  every ring has passed its own checks, each neighbour entry is compared
  once with the ring of that neighbour, and the coverings are counted by
  Euler's formula (`m = 6n − 12` entries for one sphere); no memory is
  added. The grid without cells now gives `Covering` instead of `Area`.
  Every grid `SphereGrid::from_points` builds is unchanged and passes; the
  650,000-cell Fibonacci grid validates in 0.13 s instead of 0.12 s
  (M1-15).
- `kuniumi_io::world_dir::write` returns `InvalidInput`, before writing
  anything, for a field named `hypsometry`, instead of writing its map as
  `hypsometry.png` and then overwriting it with the chart of the metrics
  (in a world with a `surface_height`); `world_dir::read` returns
  `ReadError::Invalid` for a `world.json` that lists such a field. The
  reserved names are those whose `<name>.kfield` or `<name>.png` would be
  one of the directory's own files, listed in the new
  `world_dir::FIXED_FILES` (`world.json`, `grid.kgrid`, `metrics.txt`,
  `hypsometry.png`): only `hypsometry` today. No stage uses the name;
  every output for an existing seed is unchanged (M2-19).
- `kuniumi-viewer` no longer turns a small world inside out at a high relief
  exaggeration: each world caps it so that its deepest point is drawn at
  half the radius or above (`--relief`, the start view and Up; a line on
  the terminal says when the relief asked for is lowered). On a 1,500 km
  world with Earth's ocean, whose sea floor lies up to 50.7 km deep, the
  most is ×14.8 instead of ×100 (the drawn radius fell below 0 above
  ×29.6); Earth keeps ×100. The window title shows the relief with at most
  two decimals, and the comment of `MAX_RELIEF` gives Earth's deepest point
  as about 11 km below the sea level instead of 7 km (MV-05).
- The energy balance and the sea surface of the planets of 3,650-day years
  at 8 h, 0.1 bar and 2,500 W/m² with the most water (corners 56–59 of the
  bounds tests) no longer alternate between two years, by up to 14.6 K at
  the polar sea: the annual correction of M4-02 overshot where the ocean
  forgets its start within a long year, while the model's own years have a
  stable periodic state, which the balance step reaches in 10 years. No
  energy balance or sea surface of the 128 corners is reported unconverged
  any more (M4-15).
- The energy balance of corner 16 of the bounds tests (1,500 km, 8 h, a
  90-day year, 2,500 W/m², no ocean, 0.1 bar) reaches its periodic state
  in 10 years and no longer warns: with the step's sunlight at the monthly
  means, a month of 7.5 days went into or out of the snow's ramp at once
  on its mountains, and the step cycled (a monthly mean changing by 0.37
  to 1.43 K a year for 400 years) while the model's own years settle in
  207; the step now lands on the years' own state (M4-24).
- The currents of corner 105 of the bounds tests (13,000 km, 8-hour days,
  all ocean, 10 bar; 1,000 cells) reach the solver's tolerance and no
  longer warn: the Jacobi-preconditioned BiCGSTAB of its basin over the
  whole sphere stagnated at a relative residual of 2.1 × 10⁻³ after 20,000
  iterations, where the multigrid-preconditioned one converges in 11
  (M4-25).
- The coupled sea surface of the two orbit planets of the bounds tests that
  did not settle (1,000 cells, seed 3) reaches its periodic state and no
  longer warns: the thin, fast planet at obliquity 90° and e = 0.99 under
  2,500 W/m² (monthly means up to 14,000 K, winds of up to 13,000 m/s, the
  coastal upwelling of those winds driving the loop with a gain above 1;
  74 K after 400 years) in 18 years (59 and 64 at seeds 1 and 2, 79 on
  10,000 cells), and Earth at e = 0.99 (winds of about 700 m/s; 154 K
  after 100 years) in 10 or 11 at each seed and on 10,000 cells (M4-26).
- The currents of corner 105 of the bounds tests on 650,000 cells (the
  winds of its energy balance) reach the solver's tolerance, in 106
  iterations of the unsmoothed aggregation's W-cycle (6.3 s): the Jacobi
  preconditioner of the fallback stopped at a relative residual of
  4.8 × 10⁻⁶ after its 20,000 iterations (296 s) (M4-27).
- The sea surface's solves and hierarchies no longer panic or use an
  unconverged solve on the hot, fast water worlds with the Ekman overturning
  of M4-36 (corners 120 and 122 of the bounds tests: 1,500 km, 8-hour days,
  a 10-year orbit, 2,500 W/m², the most water, 10 bar): a coarse level of a
  sub-step's multigrid without a positive diagonal falls back to the
  unsmoothed aggregation of the same symmetric matrix, or to the matrix's
  single level (`Multigrid::with_fallbacks`, `Multigrid::single_level`,
  `Multigrid::try_with_prolongators_of`, `CoarseFailure`), and a solve that
  has not converged within its 20,000 iterations is solved again from its
  start with the W-cycle of the unsmoothed aggregation, then with the
  single level, and keeps its start where none converges
  (`multigrid::bicgstab_with_fallbacks`). With the overturning every planet
  of the bounds tests stays finite at seeds 1 to 3 (corner 122 panicked at
  seed 1, corner 120 at seeds 2 and 3, and at seed 1 ran on solves stopped
  at relative residuals up to 4.6 × 10³); 125, 125 and 127 of the 135
  settle, the rest are M4-44's. Where no fallback is taken every result is
  the one before, bit for bit; without the overturning no planet of the
  bounds tests (1,000 cells, seeds 1 to 3) and no golden world takes one,
  so only a world whose sea surface used an unconverged solve before could
  change (M4-42).

- `serde_json` 1.0.157 (at least, in `kuniumi-io`; `Cargo.lock` from
  1.0.154): the RustSec advisories RUSTSEC-2026-0649, RUSTSEC-2026-0650 and
  RUSTSEC-2026-0659, published against earlier releases, failed
  `cargo-deny`. The bytes of `world.json` are unchanged (the byte-exact
  layout tests of `world_dir` pass).

### World-breaking

- M4-69: every climate changes (the coupled state's `A` 209.0 W/m², and
  the emission and `k` of its ice sheets wherever land keeps its snow the
  whole year; Changed): the temperatures, winds, currents and
  precipitation of every world's Climate stage and of the Earth
  calibration. The Earth-parameter world of seed 1 on 40,000 cells: the
  coupled state's mean surface temperature 287.185 → 286.827 K, `P₂`
  −28.295 → −28.423 K, the precipitation 0.965 → 0.947 m/yr. The golden
  values of the Climate stage, of Earth's sea surface, of its coupled
  mixed layer and of its moisture, and the CLI's climate fields, recorded
  again; the generated world's calibration bounds follow its measured
  values with the margins of before, and the finer-grid test of the hot
  water worlds takes corner 112 at seed 12 in place of corner 113 at
  seed 4.
- M4-62: every climate changes (the coupled state's `A` 208.25 W/m², and
  its ice sheets wherever land keeps its snow the whole year; Changed):
  the temperatures, winds, currents and precipitation of every world's
  Climate stage and of the Earth calibration. The Earth-parameter world of
  seed 1 on 40,000 cells: the coupled state's mean surface temperature
  286.708 → 287.185 K, `P₂` −28.507 → −28.295 K, the precipitation
  0.937 → 0.965 m/yr. The golden values of the Climate stage, of Earth's
  sea surface, of its coupled mixed layer and of its moisture, and the
  CLI's climate fields, recorded again; the generated world's calibration
  bounds follow its measured values with the margins of before, and the
  finer-grid test of the hot water worlds and the CLI's warnings test take
  other planets (corner 113 at seed 4, corner 112 at seed 8).
- M4-61: every climate changes (the coupled state's energy balance, the
  sea surface's `γ` and the moisture take the values tuned on Earth's
  relief; Changed): the temperatures, winds, currents and precipitation of
  every world's Climate stage and of the Earth calibration without
  overrides (which gives M4-60's tuned report). The Earth-parameter world
  of seed 1 on 40,000 cells: the coupled state's mean surface temperature
  288.136 → 286.708 K, `P₂` −27.531 → −28.507 K, the precipitation 0.971 →
  0.937 m/yr; its tropical ocean carries 0.89–0.97 PW at 10–20° N (1.29–1.33
  before) and its warm pool is weaker (follow-ups M4-55 and M4-66). The
  golden values of the Climate stage, of Earth's sea surface, of its
  coupled mixed layer and of its moisture, and the CLI's climate fields,
  recorded again; the tests of the loop's machinery and of the moisture's
  hand-solved months keep their models (the stage's of M4-60, M4-06's
  moisture) and their golden values.
- M4-13: the precipitation changes on every planet where the energy limit
  of the evaporation binds (Changed): Earth's (the global mean 0.908 →
  0.833 m/yr on 10,000 cells, 1.097 → 0.971 on 40,000; the wet windward
  slopes and coasts most, the ocean hardly), the hot planets (the 2,500
  W/m² planet 110 → 12.5 mm/day, the 10 bar water worlds of the bounds
  tests from up to 66 times their sunlight to at most once), and 95 of the
  129 bounds planets at seed 3 (all but the cold water worlds). The
  temperatures, winds and currents are unchanged bit for bit. The golden
  values of the moisture, of the Climate stage's thirteen precipitation
  fields and of the CLI's recorded again.
- M4-58: the Climate stage changes wherever the overturning's upwelled
  water was warmer than its mixed layer (the stable column; Added): the hot
  worlds whose thermocline's water lay above their coupled equator (orbit 0
  at seed 4, obliquity 90°, e = 0.6: 9.1 K RMS over its ocean on 1,000
  cells, its equatorial basins up to 37 K colder), the winter seas of slow
  orbits below the deep water (orbit 1: 0.29 K RMS), seas under ice over a
  warm deep water; on 1,000 cells 161 of the bounds tests' 405 coupled loops
  at seeds 1 to 3 end otherwise; Earth's calibration world by 0.001 K, its
  10,000-cell world by at most 4 × 10⁻¹² K (Newton's path). The golden
  values of the Climate stage, of Earth's sea surface, of its coupled mixed
  layer and of its moisture, and the CLI's climate fields, recorded again.
  The bounds tests' list of unsettled sea surfaces is empty again (corner
  114 at seed 3 settles in 69 years); on 10,000 cells 4 of the 18 loops of
  corners 112–114 at seeds 1 to 6 are not periodic after 100 years (none
  before), accepted by the owner (follow-up M4-59).
- M4-54: every world with ocean cells changes, those without water too,
  whose lowest basin cells are their seas (the lateral mixing of the mixed
  layer; Changed): Earth's on 10,000 and 40,000 cells (its annual sea
  surface by 0.45 K RMS over the ocean on 40,000 cells, up to 5.9 K in its
  coastal upwelling bands) and the planets of the bounds tests (on 1,000
  cells 345 of the 405 coupled loops at seeds 1 to 3 end in another year or
  with another last change; the small water worlds of thin air by 19–26 K
  RMS) and their hot water worlds on finer grids. The
  golden values of the Climate stage, of Earth's sea surface, of its
  coupled mixed layer and of its moisture, and the CLI's golden world's
  climate fields, are recorded again; those of M4-49's machinery models are
  unchanged.
- M4-53: every world whose equatorial thermocline would leave the
  wind-driven layer, and every world on a grid whose mean spacing is wider
  than its equatorial easterly's band (Earth below 1,650 cells, a planet of
  8-hour days and Earth's radius below 4,900), changes (Changed). Of the
  bounds planets (1,000 cells, seeds 1 to 3) 203 of the 405 climates change,
  Earth's among them (its loop in 17, 15 and 17 years instead of 16, 15 and
  17); of M4-38's 864, 826; of M4-46's hot water worlds on 10,000 cells, 21
  of 33. Earth on 10,000 and 40,000 cells and every golden value of the
  tests are unchanged.
- M4-57: every world whose energy balance or coupled loop shows a slow mode
  that the extrapolation now takes changes (the extrapolation's slow mode;
  Changed). Of M4-38's 864 planets 19 climates change: corner 16's coupled
  loop at seed 2, 90°, e = 0.3 (now settled; its state moves by up to
  0.098 K, at the highland of its slow mode) and at seed 1, 0°, e = 0.3
  (2.5 × 10⁻³ K); the energy balance of corner 96 (1,500 km, 8-hour days,
  a 90-day year, 400 W/m², the most water, 10 bar) at 45°, e = 0.3 and at
  60°, e = 0.6 at its 8 seeds, closer to its periodic state (by up to
  2.0 × 10⁻² K), and so its coupled loops, and the loop at 0°, e = 0.6,
  seed 7 (by 7.6 × 10⁻⁵ to 1.25 × 10⁻³ K). Of the bounds planets the
  coupled loops of corners 84 and 86 at seed 1 (by 1.1 × 10⁻⁵ and
  2.5 × 10⁻⁵ K). Earth, the hot water worlds on 10,000 cells and every
  golden value of the tests are unchanged.
- M4-56: every world whose coupled loop is accelerated changes (the land
  left out of the acceleration and the step's damping released once
  accelerated; Changed): Earth's loop moves within its tolerance; of M4-38's
  864 planets the loops that settled before end within 0.01 K of their
  states before but 3 (corner 48 at 45°, e = 0.3, seed 8 and at 0°,
  e = 0.0167, seed 2, now at another of their periodic states, 5.8 and 18.4 K
  RMS apart; orbit 0 at seed 5 within 1.05 K), of the bounds planets but 2
  (corners 113 and 114 at seed 1, 3.4 and 3.0 K RMS). The golden values of
  the relaxed loop (corner 121), the hottest orbit, the coupled loop on the
  mixed layer, the Climate stage's 30 fields and the CLI's world's 30
  climate fields are recorded again; the 16 other fields of the CLI's world
  are unchanged.
- M4-51: every world with land in the ramp of the snow's albedo during the
  balance step changes (the step's sunlight without the land's snow
  feedback; Changed): Earth's energy balance moves within its tolerance
  (its mean within 10⁻⁶ K), the dry, fast planets' mountains settle on
  states the step no longer jumps away from. The golden values of the
  energy balance, the circulation of its temperatures (smoothed and not),
  the currents of its winds, the sea surface, the moisture, the coupled
  loop on the mixed layer, the hottest orbit, Earth's 1,000-cell loops with
  the overturning, the stall's guard (corner 88), the Climate stage's 30
  fields and the CLI's world's 30 climate fields are recorded again; the
  relaxed loop (corner 121), the 16 other fields of the CLI's world, its
  sea level and its erosion are unchanged.
- M4-52: every world's climate changes: the Climate stage's circulation
  has the equatorial easterly and its sea surface the equatorial
  thermocline, with `A`, `D` and the gust speed fitted again (Changed). The
  golden values of the circulation of the energy balance's temperatures,
  the currents of its winds, the sea surface, the moisture, the coupled
  loop on the mixed layer, the Climate stage's 30 fields and the CLI's
  world's 30 climate fields are recorded again; the energy balance, the
  unsmoothed circulation without the easterly, the relaxed loop and the
  hottest orbit (the machinery's tests on M4-49's models), the 16 other
  fields of the CLI's world, its sea level and its erosion are unchanged.
- M4-49: every world's climate changes: the Climate stage's sea surface
  takes the Ekman overturning and `A` and `D` are fitted again (Changed).
  The golden values of the sea surface (merged with the overturning's of
  M4-36, now the same model), the moisture, the coupled loop on the mixed
  layer, the relaxed loop (now on corner 121), the hottest orbit, Earth's
  1,000-cell loops with the overturning, the stall's guard (corner 88
  without the overturning, at the new `A` and `D`), the Climate stage's 30
  fields and the CLI's world's 30 climate fields are recorded again; the
  energy balance, the circulation of its temperatures, the currents of its
  winds, the 16 other fields of the CLI's world, its sea level and its
  erosion are unchanged.
- M4-39: the worlds whose partial years swing (corner 48 at obliquity 0°,
  off the bounds tests) end their climate elsewhere: their coupled loop
  drops the partial years and settles. No golden value changes: Earth's
  worlds, the bounds planets at seeds 1 to 3, the thin, fast planets and
  the snowball never swing.
- M4-38: every world with a sea under full ice in a year of its sea
  surface (the partial years of the mixed layer's frozen seas, in the
  coupled loop of the Climate stage) ends its climate elsewhere within the
  loop's tolerance: Earth's world of 40,000 cells (the CLI's, seed 1, no
  erosion) moves by at most 3.8 × 10⁻⁵ K in its monthly temperatures,
  5.5 × 10⁻⁶ m/s in its winds, 5.1 × 10⁻⁸ m/s in its currents and
  2.5 × 10⁻⁶ of its monthly precipitation; planets of little heat
  transport may settle on another stable state with a few more seas open
  along the ice edge. The golden values of the sea surface, the moisture,
  the coupled loop on the mixed layer, the relaxed loop, the Climate
  stage's 30 fields and the CLI's world's 30 climate fields are recorded
  again; the energy balance, the circulation of its temperatures, the
  currents of its winds, the hottest orbit (no sea freezes), the other 16
  fields, the sea level and the erosion's are unchanged.
- M4-37: every world's climate changes: the sea surface of the Climate
  stage has the mixed layer under the air, with the winter inversion on
  land only, `A` and `D` fitted again and the gust speed of the moisture
  lowered. The golden values of the sea surface, the moisture, the coupled
  loop on the mixed layer, the relaxed loop (now corner 27 of the bounds
  tests, whose loop needs the relaxation with the mixed layer, instead of
  corner 83), the hottest orbit, the Climate stage's 30 fields and the
  CLI's world's 30 climate fields are recorded again; the energy balance,
  the circulation of its temperatures, the currents of its winds, the
  other 16 fields, the sea level and the erosion's are unchanged.
- M4-34: every world whose partial years reach their slow mode (Earth's
  among them), and every world whose final extrapolation was refused at a
  change of at most a ninth of the tolerance (no longer tried again), ends
  its periodic states elsewhere within their tolerance: Earth's world of
  10,000 cells moves by at most 1.3 × 10⁻⁴ K in its monthly temperatures,
  3.0 × 10⁻⁵ m/s in its winds, 1.1 × 10⁻⁷ m/s in its currents and
  1.7 × 10⁻⁵ of its monthly precipitation. The golden values of the energy
  balance, the circulation of its temperatures (smoothed and not), the
  currents, the sea surface, the moisture, the Climate stage's 30 fields
  and the CLI's world's 30 climate fields are recorded again; the relaxed
  loop, the hottest orbit, the other 16 fields, the sea level and the
  erosion's are unchanged.
- M4-33: every world with a sea under full ice in its sea surface's year
  (the partial years of the sea surface's frozen seas, in its periodic state
  and in the coupled loop) ends its coupled climate elsewhere within its
  tolerance: Earth's world of 10,000 cells
  moves by at most 2.2 × 10⁻⁴ K in its monthly temperatures,
  3.7 × 10⁻⁵ m/s in its winds, 1.1 × 10⁻⁷ m/s in its currents and
  2 × 10⁻⁵ of its monthly precipitation. Where a planet has several stable
  periodic states its sea surface may settle on another: the 8-hour planet
  at 0.1 bar and 60° (10,000 cells, seed 1) on the classes of seas of the
  step alone but for a spot at the edge of its frozen band (4 cells' annual
  means more than 1 K warmer, up to 1.45 K). The golden values of the sea
  surface, the moisture, the Climate stage's 30 fields and the CLI's
  world's 30 climate fields are recorded again; the energy balance, the
  circulation and the currents of its state, the relaxed loop, the hottest
  orbit, the other 16 fields, the sea level and the erosion's are
  unchanged.
- M4-32: every world with a sea under full ice in its energy balance's
  year (the partial years of its frozen seas), and every world whose final
  extrapolation of a periodic state was refused (tried again a year later),
  ends its periodic states elsewhere within their tolerance: Earth's world
  of 10,000 cells, whose climate is the coupled sea surface's, moves by at
  most 1.0 × 10⁻¹¹ K in its monthly temperatures, 1.7 × 10⁻¹² m/s in its
  winds, 6 × 10⁻¹⁵ m/s in its currents and 8 × 10⁻¹³ of its
  precipitation. Where a planet has several stable
  periodic states it may settle on another: the 8-hour planets at 0.1 bar
  (10,000 cells, seed 1) now end with a few seas fewer under ice at their
  ice edges (at 60° four held seas fewer, 98 cells' annual means more than
  1 K warmer, up to 7.2 K; at 45° and 90° 20 and 14 cells), each state
  stable under 30 years without the step. The golden values of the energy
  balance, the circulation of its temperatures (smoothed and not), the
  currents, the sea surface, the moisture, the relaxed loop, the hottest
  orbit, the Climate stage's 30 fields and the CLI's world's 30 climate
  fields are recorded again; the other 16 fields, the sea level and the
  erosion's are unchanged.
- M4-31: every world whose balance step shifted a sea into its ice (Earth's
  among them) ends its periodic states elsewhere within their tolerance:
  the climate's temperatures, winds, currents and precipitation (Earth's
  world of 10,000 cells: its monthly temperatures by at most 7.3 ×
  10⁻⁶ K, in the same years). Where a planet has several stable periodic
  states it may settle on another: the 8-hour planet at 0.1 bar and
  obliquity 90° now ends on the state of its own years, one sea (27° S)
  briefly frozen where it stayed open (its annual mean 2.1 K lower, 174
  cells around it by more than 0.01 K). The golden values of the energy balance, the
  circulation of its temperatures (smoothed and not), the currents, the sea
  surface, the moisture, the Climate stage's 30 fields and the CLI's
  world's 30 climate fields are recorded again; the relaxed loop's, the
  hottest orbit's, the other 16 fields, the sea level and the erosion's are
  unchanged.

- M4-30: every world with sea ice or snow and ice in the dark (Earth's
  among them) changes within the solvers' tolerance (the month's
  hierarchy, the year before's prediction, the return inside BiCGSTAB):
  the climate's temperatures, winds, currents and precipitation (Earth's
  world of 10,000 cells: its monthly temperatures by at most 1.5 ×
  10⁻⁶ K). The golden values of the energy balance, the circulation of
  its temperatures (smoothed and not), the currents, the sea surface, the
  moisture, the relaxed loop, the hottest orbit, the Climate stage's 30
  fields and the CLI's world's 30 climate fields are recorded again; the
  other 16 fields, the sea level and the erosion's are unchanged.

- M4-29: every world whose energy balance, sea surface or coupled loop
  extrapolates the change of its years (Earth's among them) ends its
  periodic states in another year, within their tolerance of the states
  before (Earth's monthly temperatures on 10,000 cells move by at most
  1.1 × 10⁻³ K): the climate's temperatures, winds, currents and
  precipitation. The golden values of the energy balance, the circulation
  of its temperatures (smoothed and not), the currents, the sea surface,
  the moisture, the relaxed loop, the hottest orbit, the Climate stage's
  30 fields and the CLI's world's 30 climate fields are recorded again;
  the other 16 fields, the sea level and the erosion's are unchanged.

- M4-28: every world with sea ice or with snow or ice in the dark changes
  (the sea's ramp from its freezing point and the winter inversion), and
  through `A` and `D⊕` of both models, fitted again, every other world with
  an ocean or land: the climate's temperatures, winds, currents and
  precipitation. The golden values of the energy balance, the circulation,
  the currents, the sea surface, the moisture, the coupled loops, the
  Climate stage and the CLI's world's 30 climate fields are recorded again;
  the insolation's, the other fields, the sea level and the erosion's are
  unchanged.

- M4-11: every world whose ocean cools below 273.15 K changes (sea ice in
  the energy balance and the sea surface, with `A` and `D⊕` of both fitted
  again), and through `A` and `D⊕` every other world with an ocean or
  land: the climate's temperatures, winds, currents and precipitation.
  The golden values of the energy balance, the circulation, the currents,
  the sea surface, the moisture, the coupled loops, the Climate stage and
  the CLI's world's 30 climate fields are recorded again; the
  insolation's, the other fields, the sea level and the erosion's are
  unchanged.

- M4-27: the currents of every basin that the smoothed aggregation does not
  solve within 100 iterations change within the solver's tolerance, and
  with them the sea surface, the moisture and the climate of those worlds:
  fast-rotating water worlds on grids of about 4,000 cells and more (on
  10,000 cells the ten water worlds of 8-hour days among the corners of
  the v1 range, whose first solve converged in 220–299 iterations, corners
  40, 56, 104 and 120, or fell back to the Jacobi preconditioner, the
  others; and corner 105 with 12-hour days, 150). Their streamfunctions
  lie within 2.2 × 10⁻⁸ of the largest value of the Jacobi solve on
  10,000 and 40,000 cells. Earth, every planet of the bounds tests and
  every golden value are unchanged bit for bit.

- M4-26: the climate of every planet whose monthly sea-level temperatures
  exceed 647.096 K somewhere changes (the circulation takes them bounded):
  of the bounds tests the thin, fast planet at obliquity 90° and e = 0.99
  under 2,500 W/m² and Earth at e = 0.99, whose coupled states now settle.
  Every other planet of the bounds tests (no month above the bound reaches
  their circulation in any year at seeds 1–3; at most 572 K) and Earth are
  unchanged bit for bit; no golden value changes (a new one,
  `golden_fingerprint_of_the_hottest_orbit`, covers the bound).

- M4-25: the currents of every world with an ocean whose basins the
  multigrid solves change within the solver's tolerance (those that fall
  back to the Jacobi preconditioner keep their bits): on
  Earth (seed 1) the streamfunction by at most 2.8 × 10⁻⁹ of its largest
  value (40,000 cells, the coupled state; 2.1 × 10⁻⁸ on 650,000 cells
  with the winds of the energy balance), the coupled sea-level
  temperature by at most 9.0 × 10⁻⁹ K (40,000 cells), in the same 12
  years; corner 105 of the bounds tests gets currents that meet the
  tolerance. The golden values of the currents, the sea surface, the
  moisture, the relaxed loop (and its last change), the Climate stage and
  the CLI's world's 30 climate fields are recorded again; the other fields
  and the sea level are unchanged.

- M4-24: every world's climate changes within the tolerance of its
  periodic state, the balance step taking its sunlight at the sub-steps'
  mean temperatures: on Earth (seed 1) the energy balance by at most
  7.5 × 10⁻⁶ K (10,000 cells) and 8.8 × 10⁻⁶ K (40,000), the coupled sea
  surface by 1.7 × 10⁻⁵ and 2.8 × 10⁻⁵ K, in the same years; corner 16 of
  the bounds tests reaches its periodic state, and thin, fast planets whose
  ice edge has several stable states may stop at another one (on 10,000
  cells, 8 h, 0.1 bar, 60°, seeds 2 and 3, again with less ice than the
  years' own). The golden values of the energy balance, the circulation
  (with and without the smoothing), the currents, the sea surface, the
  moisture, the relaxed loop (and its last change), the Climate stage and
  the CLI's world's 30 climate fields are recorded again.

- M4-10: every world's climate changes, its ice-free albedo following the
  zenith angle of the sun, with `A` and `D⊕` fitted again: on Earth
  (seed 1, 40,000 cells) the coupled state's zonal annual surface
  temperature by −0.45 to +0.15 K, its global mean from 288.01 to
  287.99 K and its planetary albedo from 0.3006 to 0.3001; at obliquity
  90° the poles warm by about 11 K and the equator cools by about 2 K, at
  60° by about 7 and 2 K. The golden values of the energy balance, the
  circulation (with and without the smoothing), the currents, the sea
  surface, the moisture, the relaxed loop, the Climate stage and the CLI's
  world's 30 climate fields are recorded again; the insolation's, the
  other fields, the sea level and the erosion's are unchanged.

- M4-23: the moisture and precipitation of the planets on which the
  Newton–Krylov step iterates change: those that did not settle before
  (on 10,000 cells, seed 3, corners 21, 23, 85, 87, 93 and 95, which kept
  their tenth year: by up to 2.3 × 10⁻³ kg/m² of monthly vapour, at the
  south polar cap of corners 21 and 23; more on finer grids) reach their
  periodic state, and the others reach the same periodic state another
  way (on 1,000 cells, seed 3, 28 of the 135 planets of the bounds tests,
  within 5.3 × 10⁻⁸ kg/m², the other 107 the same bit for bit; on 10,000
  cells 24 within 1.8 × 10⁻⁷, 105 the same). Earth's moisture and every
  golden value are unchanged.

- M4-22: the moisture and precipitation of a planet whose vapour does not
  forget its start within its first years change: they are those of its
  periodic state instead of its tenth year (in the bounds tests the 16
  corners of `UNSETTLED_MOISTURE`, by up to 1,264 kg/m² of monthly
  vapour), or of the same periodic state reached another way (the other
  planets of the bounds tests that settled before, within
  2.7 × 10⁻⁷ kg/m²). Earth's moisture moves by at most 2 × 10⁻⁹ kg/m²
  (seed 1: 0 on 40,000 cells, 1.1 × 10⁻¹³ on 160,000, 1.7 × 10⁻⁹ on
  650,000) and no golden value changes.

- M4-21: every world's climate changes: the thermal equator of every
  month, and with it the pressure, the winds, the currents, the sea
  surface, the moisture and the precipitation (Earth, seed 1, 40,000
  cells: the coupled state's thermal equators by up to 0.47°, its monthly
  winds by up to 0.41 m/s, RMS 0.09 m/s, its pressure by up to 24 Pa).
  The golden values of the circulation (with and without the smoothing),
  the currents, the sea surface and the moisture (of the winds of the
  energy balance), of the relaxed loop, of the Climate stage and of the
  CLI's world's 30 climate fields are recorded again. The other fields,
  the sea level, the energy balance's and the erosion's (on the uniform
  precipitation) are unchanged.

- M4-20: the climate of a planet whose coupled loop oscillates changes:
  its 30 fields of the Climate stage are those of the relaxed loop (in the
  bounds tests 38 of the 135 planets at seed 3, among them the 16 that
  now settle). Every planet whose loop does not oscillate keeps its world
  bit for bit, Earth among them: no golden value changes.

- M4-17: every world's climate changes: the 30 fields of the Climate
  stage are those of the coupled state of the sea surface, the winds and
  the currents, with the thermal anomaly of the circulation smoothed over
  1,000 km (Earth, seed 1, 10,000 cells: a mean surface temperature of
  289.02 K instead of 288.98 K, a precipitation of 0.958 m/yr instead of
  0.926). The golden values of the circulation, the currents, the sea
  surface and the moisture (of the winds of the energy balance, now
  smoothed), of the Climate stage and of the CLI's world are recorded
  again. The other fields and the sea level are unchanged.

- M4-15: every world's climate changes: the 30 fields of the Climate
  stage, from the periodic states of the balance step (Earth, seed 1:
  every monthly temperature within 6.4 × 10⁻⁴ K of the old one on 10,000
  cells, 1.03 × 10⁻³ K on 40,000 and 4.1 × 10⁻⁴ K on 160,000, about the
  old ones' own distance from the periodic state; the winds, currents and
  precipitation with them), and more for planets that were slow, which
  reach their periodic state, or that alternated between two years; the
  golden values of M4-02 to M4-07 and the CLI's are recorded again. The
  other fields and the sea level are unchanged.
- M4-07: every world gains the Climate stage and its 30 fields (a world
  directory 60 files more); every field that existed before keeps its
  values bit for bit, as erosion keeps its uniform 1 m/yr.
- M4-14: the moisture of `moisture::monthly_moisture` changes within the
  solver's tolerance (the downwind sweeps and solves stop at the same
  relative residual as the Jacobi-preconditioned BiCGSTAB did, from
  another start; Earth on 160,000 cells: every monthly-mean vapour within
  5.0 × 10⁻⁹ kg/m², every monthly precipitation within 8.6 × 10⁻⁹ mm/day,
  in the same 3 years): the golden value of ticket M4-06 is recorded
  again. No world of the pipeline changes, as the Climate stage is not
  wired yet.
- M4-09: the monthly temperatures of `energy_balance::monthly_temperature`,
  and with them the circulation, the currents, the sea surface of
  `sea_surface::monthly_sea_surface_temperature` and the moisture of
  `moisture::monthly_moisture`, change within the solvers' tolerances (the
  multigrid stops at the same relative residual as the Jacobi
  preconditioner did, at a different point; Earth on 160,000 cells: every
  monthly mean within 3.7 × 10⁻⁷ K, the sea surface within 3.9 × 10⁻⁶ K,
  in the same number of years): the golden values of tickets M4-02 to
  M4-06 are recorded again. No world of the pipeline changes, as the
  Climate stage is not wired yet.
- M3-06: every world generated with erosion steps changes:
  `surface_height` (its land roughened by up to 1 m before the first step),
  `drainage_area`, `discharge`, `depression_depth`, their maps,
  `rivers.png`, `metrics.txt` and `hypsometry.png`. For Earth's defaults at
  650,000 cells the highest peaks of seeds 1–5 become 14.1, 8.0, 12.6, 5.6
  and 8.9 km (were 15.0, 7.9, 12.5, 5.2 and 8.6 km). The fields of the
  earlier stages and the sea level are unchanged, and so is every world
  with 0 erosion steps.
- M3-05: `kuniumi generate` erodes `surface_height` (the default 10 Myr of
  erosion under 1 m/yr of rain) and adds `drainage_area`, `discharge` and
  `depression_depth`, so every world's `surface_height`, its map,
  `metrics.txt` and `hypsometry.png` change; with the default settings the
  continental interiors are planed to within 1 m of the sea level and the
  highest peaks reach 5.2–15.0 km at 650,000 cells (calibration: M7-03,
  M7-05). The fields of the earlier stages and the sea level are unchanged,
  and with 0 erosion steps so is `surface_height`.
- M2-17: the sea level of every water world (`ocean_volume_m3` at least
  the water the basins hold when filled to the highest height) is lower:
  by 0.33 % at 13,000 km with the most water and by a factor of 2.3 at
  1,500 km, and with it its `metrics.txt`, `hypsometry.png` and
  `surface_height.png`; its fields are unchanged. Every world with land,
  the golden world among them, is unchanged bit for bit.
- M2-13: `crust_age` changes in every world where a ridge cell spreading
  more slowly than 1 cm/yr is the first to reach one of its neighbours
  (seeds 1–8 at 650,000 cells; not seed 9, which has no such ridge cell,
  nor seed 10, where faster fronts reach every neighbour of its slow ridge
  cells first; the golden world, 9 of whose 413 ridge cells are below the
  floor), and with it `surface_height`, the sea level and, in some worlds,
  `trench` (the side that sinks where ocean meets ocean follows the times:
  for example 112, 72 and 66 cells in seeds 3, 5 and 6 at 650,000 cells,
  12, 15 and 2 cells in seeds 1, 3 and 5 at 100,000 cells; none in the
  golden world); the plates, continents, boundaries, thickness and uplift
  are unchanged.
- M2-12: `crust_age` changes in every world with a plate without a
  divergent cell (4 of seeds 1–10 at 650,000 cells, 4 at 10,000 cells, the
  golden world among them), and with it `surface_height` and the sea
  level; the ages of the other worlds, the plates, continents, boundaries,
  thickness, uplift and `trench` are unchanged.
- M2-11: `crust_thickness`, `crust_age` and `trench` change for every seed
  (thinned margins, the time-nearest ridge and Earth's area–age
  distribution); the plates, continents, boundaries and `uplift_rate` are
  unchanged.
- M2-10: `crust_type` changes for nearly every seed (the oceanic pockets
  filled, the coast that grew last trimmed), and with it `crust_thickness`,
  `crust_age`, `uplift_rate`, `surface_height` and the sea level, and
  `trench` for some seeds (12 of seeds 1–20 at 10,000 cells, up to 13
  cells); the plates, poles and boundaries are unchanged. For Earth's
  water the land fraction falls by up to 0.2 percentage points and the sea
  level moves by a few metres.
