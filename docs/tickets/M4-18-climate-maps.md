# M4-18 Climate maps on shared scales

- Status: done
- Milestone: M4
- Depends on: M4-07
- Crates: kuniumi-io, kuniumi-viewer
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The maps of the climate fields compare across months: the twelve months and
the annual mean of a quantity share one colour scale, and the precipitation
is drawn on a scale that shows deserts and rain bands alike.

## Scope

In:
- Since M4-07 the world directory draws every field with viridis over its
  own range, so January and July of the temperature or the precipitation
  have different scales, and the precipitation's heavy tail (windward
  slopes up to about 70 mm/day against a mean near 3) leaves most of the
  map dark.
- One range for `temperature_annual` and `temperature_m01` …
  `temperature_m12`, and one for the precipitation fields, in
  `world_dir::map_colours` (so the viewer follows); a square-root (or
  similar) scale for the precipitation, as M4-06's maps; a diverging map
  for the east and north components of the wind and the currents.
- Refined (below): the four families of climate fields and their scales, a
  colour map `Colormap::ViridisSqrt`, `world_dir::world_map_colours` (the
  colour maps of every field of a world, each family's range computed
  once) used by `world_dir::write` and the viewer's layers, the viewer's
  legend of the new map.

Out:
- Legends and colour bars on the maps (later, if wanted).
- Shared scales for other fields (the plates' velocity components, the
  erosion's fields): not climate fields; a later ticket if wanted.
- Fixed scales in SI units shared between worlds (below, "Not chosen").

## Implementation notes

Refined from the draft, which left open the scales, whether the range comes
from the world or is fixed in SI units, and the colour maps.

### Measurements of the refinement

A scratch tool outside the repository (`<scratchpad>/m4_18_tool`, a Cargo
package with path dependencies, reading world directories with
`world_dir::read`) measured the climate fields of Earth, seed 1: a world of
40,000 cells generated with `main` at the start of this ticket
(`out/M4-18/world_40k`, 3 min 53 s in release), and the 650,000-cell world
of M4-17 (`out/M4-17`, an older climate, the latest at that resolution).
Area-weighted, over all cells; "q" is the 0.999 quantile pooled over the
family's fields (below):

| | 40,000 cells | 650,000 cells (M4-17) |
| --- | --- | --- |
| temperature, 13 fields | 217.6 to 306.5 K (annual 237.7–305.6, January 218.0–305.8, July 235.0–305.3) | 234.4 to 306.5 K (annual 243.0–306.3, January 244.6–306.2, July 235.1–306.2) |
| precipitation, 13 fields | mean 2.66 mm/day, 0.99 quantile 23.8, q 38.1, max 65.8 | mean 2.73 (annual), 0.99 quantile 27.6, q 43.2, max 206.3 |
| precipitation, median of a month | 0.04–0.07 mm/day | 0.01–0.02 mm/day |
| wind, \|v\| of both components | q 6.06 m/s, max 6.20 | q 6.07 m/s, max 6.11 |
| currents, \|v\| of both components | q 0.037 m/s, max 0.079 | q 0.038 m/s, max 0.167 |

Candidate maps drawn by the scratch tool (`out/M4-18/candidates_40k/`,
`out/M4-18/candidates_m4_17_650k/`), viewed:

- Precipitation, linear over the maximum (today's map, 650,000 cells):
  nearly uniformly dark, a faint equatorial band.
- √ over the maximum: the equatorial band and the windward coasts teal,
  the storm tracks only a little lighter than the deserts; the global mean
  at `t = √(2.7/206) = 0.11`.
- √ over q: dark deserts in the subtropics, the equatorial band green to
  yellow, the storm tracks blue-green, the wettest windward coasts yellow
  (saturated above q, 0.1 % of the area); the mean at `t = 0.25`.
- √ over the 0.99 quantile: the equatorial band saturates over much of
  its width.
- Currents, diverging over ±max: white but for the western boundary
  currents; over ±q: the gyres, the eastward drift under the westerlies and
  the westward flow under the trades, the boundary currents dark.
- Temperature on one range for the 13 fields: January and July directly
  comparable, the winter continents darker.

So the heavy tails of the precipitation and the currents (the maximum 4.4
to 4.8 times q at 650,000 cells) call for a scale that ignores the largest
0.1 % of the area; the temperature and the wind have no such tail.

### Families and their scales

A *family* is a set of climate fields drawn on one scale. A quantity field
(`FieldKind::Quantity`) whose name is one of a family's belongs to it; the
family's range is computed over its fields present in the world (all of
them in a generated world; a hand-made world may hold only some):

| Family | Fields (`kuniumi_sim::stages::climate`) | Colour map | Range |
| --- | --- | --- | --- |
| temperature | `TEMPERATURE_ANNUAL`, `TEMPERATURE_MONTHS` | `Viridis` | `[T_lo, T_hi]`: the smallest and largest finite value of the family |
| precipitation | `PRECIPITATION_ANNUAL`, `PRECIPITATION_MONTHS` | `ViridisSqrt` | `[P_lo, P_q]`: the smallest finite value, and the area-weighted quantile `p` of the family's finite values (its largest value if `P_q = P_lo`) |
| wind | `WIND_EAST`, `WIND_NORTH` | `Diverging { centre: 0 }` | `[−U_q, U_q]`: `U_q` the area-weighted quantile `p` of `\|v\|` over the family's finite values (the largest `\|v\|` if `U_q = 0`) |
| currents | `CURRENT_EAST`, `CURRENT_NORTH` | `Diverging { centre: 0 }` | `[−C_q, C_q]`, as the wind |

- `p` = `SHARED_SCALE_QUANTILE` = 0.999: values above the bound (0.1 % of
  the area, pooled over the family) take the colour of the bound, as any
  `Range::Fixed` clamps. A visual choice (measurements above), not physics.
- A family without a finite value: `Range::Auto`, as any field (it resolves
  to `(0, 0)`).
- Class fields keep the categorical palette whatever their name, and
  `surface_height` its elevation map, as today; every other field keeps
  viridis over its own range.
- From the world, not fixed in SI units: the v1 range of planets spans
  monthly temperatures from about 95 K to about 11,600 K (M4-02) and
  precipitation from none to the hot water worlds' rain, which no fixed
  scale covers.
- The wind's and the currents' east and north components share one scale,
  so a colour is the same speed in both.

**Area-weighted quantile** of a family: the pairs `(x, a)` of every finite
value `x` of the family's fields (`|x|` for the wind and the currents) with
the area `a` of its cell (`SphereGrid::area_sr`), in field order then cell
order, sorted stably by `x` (`f64::total_cmp`); `A` the sum of the areas in
that order; `x_q` the first `x` of the sorted pairs at which the running sum
of the areas reaches `p · A`. The sort is stable and the sums run in a fixed
order, so the bound is the same on every platform (D-08: the maps are
fingerprinted by the tests).

### Colour map

```rust
pub enum Colormap {
    Viridis,
    /// Viridis on a square-root scale: the value placed at
    /// `t = √((value − min)/(max − min))`, clamped to [0, 1] before the
    /// root, and at `t = 0.5` when `max = min` (as viridis). Half of the
    /// colours lie in the lowest quarter of the range, so small values
    /// (a desert's rain against a rain band's) stay apart.
    ViridisSqrt,
    Diverging { centre: f64 },
    Elevation { sea_level: f64 },
    Categorical,
}
```

`sqrt` is correctly rounded (`docs/conventions.md`, Determinism), so the
colours are the same on every platform; a NaN `t` (overflow, as for
viridis) gives `NO_DATA`. The module documentation lists the fifth map.

### World directory

```rust
/// The area-weighted quantile that bounds the shared scales of the
/// precipitation, the wind and the currents.
pub const SHARED_SCALE_QUANTILE: f64 = 0.999;

/// (unchanged signature) The colour map of `field`'s map in `world` and
/// its range: the families above, then as today. For a field of a family
/// it computes the family's range (a sort of the family's values: about
/// 1 s at 650,000 cells for the precipitation); `world_map_colours` does
/// it once for every field.
pub fn map_colours(field: &Field, world: &World, metrics: Option<&ElevationMetrics>)
    -> (Colormap, Range);

/// `map_colours` of every field of `world`, in the world's order, each
/// family's range computed once.
pub fn world_map_colours(world: &World, metrics: Option<&ElevationMetrics>)
    -> Vec<(Colormap, Range)>;
```

- `write()` (`write_maps_of_width`) draws every field's map with
  `world_map_colours` (once per world); `river_colours` keeps
  `map_colours` of `surface_height` (no family).
- The module documentation's list of the maps and `map_colours`' document
  the families.
- Cost at 650,000 cells: the precipitation's 13 fields are 8.45 million
  pairs (135 MB while sorted), the wind's and the currents' 1.3 million
  each; measured in release (below, "Images and timing").

### Viewer

- `Layers::new` takes the colour maps from `world_map_colours` (one sort
  per family per world, not per layer); a layer's `min` and `max` are its
  range resolved as today, so the panel's colour bar and labels show the
  shared range.
- `Layer::legend` of `ViridisSqrt`: `"{name} ({unit}): viridis on a
  square-root scale from {min} to {max}"`.
- `panel::bar_colours` is unchanged: its columns are equally spaced in
  value, so the bar of a square-root layer shows the curve of its scale.
- The module documentation of `layers.rs` lists the families.

### Tests

`kuniumi-io`, `colormap/tests.rs`:
- `viridis_sqrt_by_hand`: over [2, 6], the values 2, 2.04, 3, 4, 6 at
  `t` = 0, 0.1, 0.5, √0.5, 1 (`viridis` there); −9 and 9 clamped; a
  constant field at `viridis(0.5)`; NaN and ±∞ `NO_DATA` (and the new map
  in `non_finite_values_have_no_data_colour`).
- `render/tests.rs`, `golden_fingerprints`: one map more, `ViridisSqrt`
  (the existing fingerprints unchanged), recorded after the tests above
  pass.

`kuniumi-io`, `world_dir/tests.rs`, on a 1,000-cell synthetic world with the
30 climate fields (values by formula, each field's own range different from
its family's, a heavy tail in the precipitation and the currents):
- `the_months_of_a_quantity_share_one_scale`: every field of a family gets
  the same `(Colormap, Range)`, with the bounds of a reference computed in
  the test by brute force (for each candidate value, the area of the values
  at most it; the smallest candidate reaching `p · A`), independently of
  the sort; the written maps of `temperature_m01`, `temperature_m07`,
  `precipitation_m01`, `precipitation_m07`, `wind_north` and
  `current_east` equal `render::equirect` on that range; one temperature
  has the same colour in January's and July's maps.
- `area_quantile_by_hand`: pairs with explicit areas (values 5, 1, 3, 2
  with areas 0.5, 1, 1, 997.5: running sums 1, 998.5, 999.5, 1,000, so 3
  at `p` = 0.999; a tie; the last value at `p` = 1).
- `the_shared_scales_fall_back`: a family without a finite value
  (`Range::Auto`); a precipitation zero but on less than 0.1 % of the area
  (the bound is its largest value); calm wind (zero half-width, white);
  a world with only `temperature_m01` (its own range); a class field named
  `temperature_m01` (categorical); a non-finite value ignored by the range
  and drawn `NO_DATA`.
- `world_map_colours_is_map_colours_of_each_field`: on the synthetic world
  and on `world_with_relief` (unchanged maps for the other fields:
  `maps_use_the_categorical_palette_for_classes` and the elevation tests
  pass unchanged).

`kuniumi-viewer`, `layers.rs`:
- `every_field_is_a_layer_in_the_colours_of_its_map` (the generated
  1,000-cell world): the climate families as above (the 13 temperature
  layers with one `(min, max)`, the 13 precipitation layers `ViridisSqrt`
  with one range, the wind and the currents `Diverging { centre: 0 }`
  with `min = −max`), the other quantities viridis.
- `legends`: the square-root map's line.

### Images and timing

`cargo run --release -p kuniumi-cli -- generate --seed 1 --out out/M4-18`
(650,000 cells; run in the background during the implementation, expected
to take about 1–2 hours with today's climate) and the 40,000-cell world of
seed 1 (`--cells 40000`): the maps of `temperature_annual`,
`temperature_m01`, `temperature_m07`, `precipitation_annual`,
`precipitation_m01`, `precipitation_m07`, `wind_east`, `wind_north`,
`current_east` and `current_north` viewed and described, with their shared
ranges. If the 650,000-cell generation is not done in time, the 650,000-cell
world of M4-17 written again by the new code (`read_world` example's copy)
stands in, said so in the Result. Timing (release): `world_map_colours` and
`world_dir::write` of a 650,000-cell world before and after.

### World-breaking

No: no field changes; only the PNG maps of the climate fields (as M2-14
changed the elevation maps).

### Size

About 600 changed lines: the colour map 30 and its tests 40, the world
directory's families, quantile and documentation 150 and tests 250, the
viewer 30 and tests 40, documents (`CHANGELOG.md`, this ticket) the rest.

### Not chosen

- **Fixed scales in SI units** (for example 200–320 K, √ over 0–16 mm/day
  as M4-06's maps, ±10 m/s, ±0.1 m/s): the same colour in every world, but
  the v1 planets lie far outside Earth's ranges.
- **√ over the largest value**, no quantile: simpler, but at 650,000 cells
  the mean rain sits at `t = 0.11` and the currents' maps are nearly white.
- **A logarithmic precipitation scale** (three decades below the largest
  value, as `rivers.png`): the clearest structure in the candidates, but
  no rain and 0.2 mm/day look the same, and the ticket asked for a
  square-root scale as M4-06's maps.

## Acceptance criteria

- [x] The months of a quantity share one scale
      (`the_months_of_a_quantity_share_one_scale`): the 13 temperature
      fields one viridis range, the 13 precipitation fields one square-root
      range, the wind's and the currents' components one diverging range
      each around 0, with the bounds of the brute-force reference; the
      written maps drawn on them.
- [x] `ViridisSqrt` by hand (`viridis_sqrt_by_hand`), its golden map
      fingerprint, the area-weighted quantile by hand and the fallbacks
      (`area_quantile_by_hand`, `the_shared_scales_fall_back`);
      `world_map_colours` equals `map_colours` field by field; the other
      fields' maps unchanged (the existing tests pass unchanged).
- [x] The viewer's layers follow (`every_field_is_a_layer_in_the_colours_of_its_map`,
      `legends`).
- [x] The maps of "Images and timing" viewed and described; the time of
      `world_map_colours` and of writing a 650,000-cell world recorded
      (release).
- [x] `mise run ci` passes.

## Verification

```sh
cargo test -p kuniumi-io -- colormap world_dir render
cargo test -p kuniumi-viewer -- layers
cargo run --release -p kuniumi-cli -- generate --seed 1 --cells 40000 --out out/M4-18/world_40k
cargo run --release -p kuniumi-cli -- generate --seed 1 --out out/M4-18
```

## Result

What was done:
- `kuniumi-io::colormap`: `Colormap::ViridisSqrt`, viridis at
  `t = √((v − min)/(max − min))` (the fraction clamped before the root,
  `t = 0.5` for a constant field, `NO_DATA` for a non-finite value or an
  overflowing range), in the module documentation and its arithmetic.
- `kuniumi-io::world_dir`: the four families of climate fields and their
  scales as planned (`map_colours`, whose signature is unchanged), the
  private `Family` and `area_quantile`, `SHARED_SCALE_QUANTILE` = 0.999,
  `world_map_colours` (each family's range computed once), used by
  `write()`; the module documentation's list of the maps.
- `kuniumi-viewer`: `Layers::new` takes `world_map_colours`, the legend of
  `ViridisSqrt`, the documentation of `layers.rs` and of
  `panel::bar_colours` (equally spaced in value, so the bar of the
  square-root map shows its curve).
- `examples/render_maps.rs` draws `z` on the square-root map too; the crate
  documentation of `kuniumi-io` names it.
- Tests: `colormap::tests::viridis_sqrt_by_hand` (and the new map in
  `non_finite_values_have_no_data_colour`, `overflowing_ranges_give_no_data`);
  `render::tests::golden_fingerprints` with a fifth map; a new
  `world_dir/scale_tests.rs` (`the_months_of_a_quantity_share_one_scale`,
  `area_quantile_by_hand`, `the_shared_scales_fall_back`,
  `world_map_colours_is_map_colours_of_each_field`, on `climate_world`, a
  1,000-cell world with the 30 climate fields by formula and heavy tails);
  in the viewer `every_field_is_a_layer_in_the_colours_of_its_map` (the
  families), `legends` and `panel::tests::the_colour_bar_by_hand` (a
  square-root bar by hand).
- `CHANGELOG.md`: Added and Changed.

Deviations from the plan:
- The reference of the quantile in `the_months_of_a_quantity_share_one_scale`
  checks the definition directly instead of trying every candidate: the
  bound is one of the values, the area of the values at most it reaches
  `p · A` and the area of those below it does not, each summed in cell
  order with a margin of 10⁻⁹ `A` (`assert_is_the_quantile`). The same
  property as the brute force, in O(n) instead of O(n²).
- The diverging families fall back to the largest `|v|` when their
  quantile is 0 (the plan's wording); the floor of the precipitation's
  fallback is its smallest value. Written so in `map_colours`.
- `panel::bar_colours` gained a sentence and a test (the plan kept it
  unchanged): the behaviour is unchanged.
- Size: about 1,190 changed lines, more than the planned 600: the tests
  (`scale_tests.rs` 490 lines with the synthetic world) and the
  documentation.

Evidence:

1. The months of a quantity share one scale:
   `the_months_of_a_quantity_share_one_scale` (debug and release,
   `out/M4-18/ci1.log`): on `climate_world` the 13 temperature fields have
   `(Viridis, Fixed { min, max })` with the smallest and largest of their
   13,000 values, while January's and July's own ranges differ from it and
   from each other; the 13 precipitation fields `(ViridisSqrt, Fixed {
   min: +0, max: q })` with `q` the quantile by its definition, between
   10⁻⁸ and 10⁻⁷ m/s, below the 10⁻⁵ m/s tail of 5 cells; the wind's and
   the currents' two components `(Diverging { centre: 0 }, Fixed { −q, q })`
   with `q` the quantile of `|v|` by its definition (wind 2.5–3.1 m/s,
   below the 40 m/s cell; currents 0.015–0.021 m/s, below the 0.5 m/s
   cell); the written 64-pixel maps of `temperature_m01`, `_m07`,
   `_annual`, `precipitation_m01`, `_m07`, `wind_north` and
   `current_east` equal `render::equirect` on these ranges; the steady
   cell's 280 K has one colour in January and July (different colours on
   their own ranges).
2. The square-root map, the quantile and the fallbacks:
   `viridis_sqrt_by_hand` (2, 2.25, 3, 4, 4.25, 6 over [2, 6] at `t` = 0,
   1/4, 1/2, 1/√2, 3/4, 1; clamping; a constant field; over [0, 16] the
   colours of `√v/4`); the golden map fingerprint `0x153f_f84a_8d5b_edc9`
   recorded after `out/M4-18/render_maps/z_sqrt_equirect.png` was viewed
   (`z` from −1 at the bottom to 1 at the top: purple only near the south
   pole, viridis' middle at `z = −0.5`, the northern half yellow-green;
   `classes_north_pole.png` unchanged), the other four fingerprints
   unchanged; `area_quantile_by_hand` (3 at 0.999 from the running sums
   1, 998.5, 999.5, 1,000; 2 at 0.998; ties; −0 before +0; none for no
   pairs); `the_shared_scales_fall_back` (a family of NaN and ∞ →
   `Range::Auto`; rain on one cell → up to its value; calm wind → white;
   westward currents → ±0.25; currents on one cell only (0.3 m/s, under
   0.1 % of the two components' area) → ±0.3, the largest `|v|`; rain
   everywhere (a water world) → the scale from its smallest rain bit for
   bit, up to the quantile by its definition; January alone → its own range; a class
   field named `temperature_m01` → categorical and outside the family;
   NaN and ±∞ outside the range and `NO_DATA`);
   `world_map_colours_is_map_colours_of_each_field` (four worlds, with and
   without relief and climate). The existing map tests pass unchanged
   (`maps_use_the_categorical_palette_for_classes`, the elevation and
   river tests, the CLI's).
3. The viewer: `every_field_is_a_layer_in_the_colours_of_its_map` (the
   generated 1,000-cell world of seed 3: the 30 climate layers in their
   families, each family with one `(min, max)`, `min < max`, the diverging
   ones with `min = −max` bit for bit, January's range not its own; every
   other quantity viridis over its own range), `legends` (`"f (m/s):
   viridis on a square-root scale from 0 to 4.5e-7"`),
   `the_colour_bar_by_hand` (the square-root bar over [0, 64]: the values
   8, 24, 40, 56 at `t = √(1/8)`, `√(3/8)`, `√(5/8)`, `√(7/8)`).
4. Maps viewed (Earth, seed 1):
   - 40,000 cells: `generate --seed 1 --cells 40000 --out
     out/M4-18/world_40k_branch` (the branch's binary, 4 min 13 s) writes
     the 97 files byte for byte as `out/M4-18/world_40k` (generated by
     `main`) written again by the branch (`read_world` example,
     `out/M4-18/world_40k_maps`); against `main`'s directory 67 files are
     identical and the 30 climate maps differ. Ranges: temperature
     217.60–306.49 K; precipitation 0 to 38.10 mm/day (largest 65.84);
     wind ±6.058 m/s (largest `|v|` 6.196); currents ±0.0374 m/s (largest
     0.0790). Viewed: `temperature_m01.png` and `temperature_m07.png` on
     the one range: the equatorial belt the same yellow in both; in
     January the northern continents and the Arctic dark blue, the
     northern range (about 218 K) the darkest purple, the southern
     continents green; in July the northern continents green and the
     southern continents and the Antarctic ocean dark blue-teal.
     `precipitation_m01.png` and `_m07.png`: dark subtropical belts and
     dry continental interiors, the equatorial band green to yellow south
     of the equator over the continents in January and north of it in
     July, storm tracks blue-green at 35–65°, the wettest windward coasts
     and ranges yellow. `wind_east.png`: westerlies red at 35–60° in both
     hemispheres, easterlies blue within about 25° and near the poles;
     `wind_north.png`: equatorward trades (blue at 5–25° N, red at 5–25°
     S) and poleward flow in the westerlies, on the same scale, weaker
     than the east component. `current_east.png`: eastward drift under the
     westerlies, westward flow in the tropics and near the poles, the
     strongest currents dark along the coasts, land white.
   - 650,000 cells, M4-17's world (`out/M4-17`) written again by the branch
     (`out/M4-18/m4_17_650k_branch`): the 30 climate maps differ, the 67
     other files are byte-identical to M4-17's. Ranges: temperature
     234.38–306.52 K; precipitation 0 to 43.23 mm/day (largest 206.27);
     wind ±6.071 m/s (largest 6.114); currents ±0.0378 m/s (largest
     0.1669) — the bounds the scratch tool of the refinement computed by
     its own sort. `precipitation_annual.png`: deserts dark, the equatorial
     band green with yellow cores, the storm tracks blue to teal, the
     windward coasts yellow (against today's nearly uniform dark map);
     `current_north.png`: the boundary currents dark red and blue, the
     interior's weak meridional flow faint on the scale it shares with the
     stronger east component.
   - 650,000 cells generated by today's code: not available.
     `generate --seed 1 --out out/M4-18/world_650k` (`main`'s binary) ran
     2 h 07 min and was killed by the kernel's OOM killer in the Climate
     stage's coupled loop (`[climate] 16%`, 4.8 GB resident, the machine's
     memory and swap full with other projects' processes), together with a
     `mise run ci` running beside it. As the plan allows, M4-17's
     650,000-cell world written again by the branch (above) stands in: the
     maps are a function of the fields only, and the 40,000-cell world
     shows that `generate` on the branch writes exactly what the branch's
     `world_dir::write` writes for `main`'s world.
5. Timing (release, this machine, shared with other jobs): `world_map_colours`
   of the 650,000-cell world 0.55 s (three runs 0.552–0.556 s), against
   5.96 s for `map_colours` of each of its 46 fields; 0.02 s at 40,000
   cells. `world_dir::write` of the 650,000-cell world (`read_world`
   example, two runs each): `main` 5.64 and 6.02 s, the branch 6.82 and
   7.04 s.
6. `mise run ci` passed at 3462a1e (`out/M4-18/ci1.log`, 37 min 30 s):
   fmt, clippy `-D warnings`, rustdoc, the browser build's lints, 2,571
   tests summed over debug and release, MSRV 1.85.0, cargo-deny
   (advisories, bans, licences, sources ok). After review round 1, at
   2619c8b (`out/M4-18/ci3.log`, 32 min 54 s; a run at 2156548 was killed
   with the OOM kill of the 650,000-cell generation): fmt, clippy, rustdoc,
   the browser build's lints, the 2,571 tests and MSRV pass, but
   cargo-deny's advisories fail: RUSTSEC-2026-0649 and RUSTSEC-2026-0650,
   published since, against `serde_json` 1.0.154 in `Cargo.lock` (fixed in
   1.0.157; and RUSTSEC-2026-0659, fixed in 1.0.156). The branch changed
   no manifest and no lock file, so `main` failed the same way. Chosen by
   the owner: a separate commit on `main` first (5a71a46, `fix: serde_json
   1.0.157 …`: `cargo update -p serde_json`, `kuniumi-io` requiring at
   least 1.0.157, `CHANGELOG.md`; `world.json`'s byte-exact layout tests
   unchanged; its own `mise run ci` passed, `out/M4-18/ci_fix.log`,
   advisories ok), then this branch rebased onto it. On the rebased branch
   `mise run ci` passes (`out/M4-18/ci4.log`, 32 min 30 s): fmt, clippy,
   rustdoc, the browser build's lints, 2,571 tests summed over debug and
   release, MSRV 1.85.0, cargo-deny (advisories, bans, licences and
   sources ok).

Review:
- Round 1 (APPROVE; the reviewer re-ran `mise run ci`, 40 min 15 s, 2,571
  tests; checked the shared ranges of the 40,000-cell world and of M4-17's
  650,000-cell world with an independent Python reader of the `.kfield`
  and `.kgrid` files, bit-identical to `world_map_colours` at 650,000
  cells; re-rendered the square-root test map byte for byte; ran mutations
  of the code in a copy). R1-1 minor: no test told the wind's and the
  currents' fallback to the largest `|v|` from the quantile (a mutation
  skipping it passed): the case of currents on one cell only added to
  `the_shared_scales_fall_back`. R1-2 minor: no test showed that the
  precipitation's scale starts at its smallest value rather than 0 (the
  mutation `min: 0` passed): the case of rain everywhere added. Both
  mutations now fail the test. R1-3 minor: the 650,000-cell generation was
  pending in the Result: it was killed by the OOM killer, and M4-17's
  re-written world stands in, as the plan allows (evidence 4). R1-4 nit: the documentation of
  `Range::Fixed` re-wrapped. R1-5 nit: `Family::range` reserved its pairs
  with `Vec::with_capacity` (the doubling of `push` reserved 2²⁴ pairs,
  268 MB, for the 8.45 million of the precipitation at 650,000 cells).
  `mise run ci` again after the fixes (below).

Follow-ups: none.
