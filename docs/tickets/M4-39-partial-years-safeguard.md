# M4-39 Partial years that do not settle

- Status: done
- Milestone: M4
- Depends on: M4-38
- Crates: kuniumi-sim (stages/climate: energy_balance (the partial years' driver, `periodic_run`), coupling (`coupled_run`), sea_surface (the dispatch, documentation), the tests of energy_balance, sea_surface, two_layer and coupling; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: a comment of the warnings test)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The partial years of the frozen seas (M4-32 to M4-34, the two layers' since
M4-38) never keep a coupled loop from settling that settles without them.

## Scope

Found in M4-38 (its Result; the owner accepted the limit there):
- A scratch scan of 864 planets off the bounds tests' box (corners 16, 17,
  19, 48, 49, 51, 64 and 96 and orbit 0 at obliquities of 0, 45, 60 and
  90° and eccentricities of 0.0167, 0.3 and 0.6, seeds 1 to 8, 1,000
  cells): with the two layers' partial years 17 coupled loops no longer
  settle within 100 years, all of them corner 48 (1,500 km, 8-hour days, a
  90-day year, 2,500 W/m², the most water, 0.1 bar) at obliquity 0° (2, 8
  and 7 of 8 seeds at e = 0.0167, 0.3 and 0.6), whose loops settled without
  them (relaxed, in 37 to 69 years), with last changes of 0.08 to 68 K.
- Each counted year runs all ten partial years, whose changes stay at
  several kelvins (they do not fall), and the frozen seas jump between 39
  and 86 cells from one counted year to the next: the seas flip between ice
  and open water under the held boundary. The single layer's partial years
  fail on the same planet (18 of the 24), so the weakness is the method's.
- At most one partial year a counted year settles corner 48 at seeds 1 and
  7 (49 and 40 years); at most two leaves 9 of the 24 unsettled. A cap
  alone is not the answer.

In:
- **The swing** (below, "The plan"): where the partial years of two
  counted years in a row did not settle and the second's displacement of
  the cells turns against the first's and is at least as large, the second
  is undone and the run takes no partial years after it; for both layers
  and the energy balance (one driver).
- Its tests (the rule, the driver, corner 48 at obliquity 0° in both
  layers); the documents; the scans of M4-38 measured again with the
  implementation.

Out:
- Planets whose loops did not settle before the partial years either (51
  of the 864: corner 48 at obliquity 90°, the CLI's warnings planet, and
  others).
- A faster relaxed loop: the single layer's corner 48 at e = 0.0167, seed 6
  (below) ends with a change of 4.3 × 10⁻⁴ K in its last year but a
  residual from the drive of 1.5 × 10⁻³ K (the change it reports), its
  relaxed loop falling by 0.93 a year; the two layers' loop is the
  stage's.

## Implementation notes

The ticket was `draft` ("prototype first, the scan of M4-38 as the
measure"). Refined from a prototype on the ticket's branch (environment
hooks `PROBE_V=<variant>` in `run_partial_years` and the two drivers, probe
tests; not committed: the patch, its `README.txt`, the scripts and the logs
in the git-ignored `out/M4-39/probe/`; release, this machine, several runs
at a time). The prototype's variant 0 reproduces M4-38 exactly (corner 48,
the 135 bounds planets at seeds 1 to 3: 1,479, 1,239 and 1,492 years
summed, the thin, fast planets, Earth).

### What the partial years do on corner 48

Traced at obliquity 0°, e = 0.3, seed 7 (1,000 cells, two layers; its loop
100 years unsettled, 35 K): from the second counted year on every counted
year runs all ten partial years, their largest changes falling from 10–30 K
to 2–8 K without reaching the tolerance (ratios 0.5–1.0, cosines 0.6–0.98,
never parallel enough for the slow mode), and they move the cells by 25–46 K
(the largest change of the next start). The frozen seas count 86, 54, 41,
66, 45, 55, 44, 56, 43, 63, … from one counted year to the next, and the
displacement of each counted year's partial years (the next start after
them less before them, over the cells) points against the one before:
cosines of −0.6 to −0.92 from the third counted year on, the displacements
not shrinking (40, 35, 46, 40, 29, 40, 28, 32, 35, 31 K). The partial years
swing the frozen seas between two states, a set of seas pushed open and
then frozen again, and the counted years change by 35–58 K throughout.

Where the partial years help, their displacements keep their direction or
die down. The 60° planet's energy balance and sea surface (8 h, 0.1 bar,
10,000 cells, seed 1) run all ten unsettled in their first 8 to 10 counted
years, the ice edge retreating, their displacements of 8–79 K at cosines of
+0.1 to +0.47 with the one before; the first negative cosine (−0.37, the
energy balance's ninth year) comes with a displacement a twelfth of the one
before, the later ones (−0.5 to −0.86) with partial years that settled. On
Earth (1,000 cells), ten corners (65–67, 72–75, 89–91) and orbits 2 and 5
of the bounds tests successive displacements alternate (cosines −0.5 to
−1.0) but fall by a factor of 2 to 10 a counted year: an overshoot that
dies down. Earth's
coupled loop on 40,000 cells runs one unsettled counted year (its first),
then settles its partial years in each.

### The variants measured

Corner 48 at obliquity 0° (two layers, the 24 runs of M4-38's scan: e =
0.0167, 0.3 and 0.6, seeds 1 to 8; settled of 24 and years summed; before
M4-38 23, 1,197 years; M4-38 6, 2,130):

| variant | corner 48 | elsewhere |
| --- | --- | --- |
| 1: a partial year whose largest change exceeds the one before's is not taken, the partial years stop | 14 | |
| 5: as 1, and the run takes none after a refusal | 21 | |
| 2: the partial years of a counted year that did not settle are undone | 21 | undoes nearly all of the thin, fast planets' (their first counted years never settle) |
| 3: as 2, and the run takes none after that (the ticket's second example) | 23, 1,197 (bit for bit before M4-38) | Earth's coupled loop on 40,000 cells 23 years (19), the 60° planet's energy balance 51 (17) and sea surface 61 (19): their partial years stop after the first counted year |
| 6: two counted years in a row unsettled, their displacements' cosine below 0: the second undone, none after it | 23, 1,234 | the 60° sea surfaces at seeds 1 to 3 23, 26 and 26 years (19, 20, 19); 29 coupled loops of the bounds planets at seeds 1 to 3 changed, Earth's on 1,000 cells 17 and 17 years at seeds 1 and 3 (15, 16) |
| **8: as 6, the second at least as large (`‖d_y‖ ≥ ‖d_{y−1}‖`)** (the plan) | **23, 1,267** | **none changed** (below) |
| 8 with `‖d_y‖ ≥ 0.5 ‖d_{y−1}‖` | 23, 1,231 | of the bounds planets, orbit 2 at seeds 1 and 2 (18 → 19, 27 → 27 years) |
| 9: `⟨d_y, d_{y−1}⟩ / ‖d_{y−1}‖² ≤ −0.5` | 23, 1,249 | of the bounds planets, orbit 2 at seeds 1 and 2 (18 → 17, 27 → 27) |

Undoing the second displacement and then stopping beats keeping it (variant
6: 1,234 years against 1,294) and beats undoing it alone and going on
(variant 7: 8 of 24, the swing coming back).

**Variant 8, the plan** (`ρ` = 1, no new number: the swing that does not die
down, as the step's damping recognises one cell by cell, M4-15):
- Corner 48 at obliquity 0°, years (before M4-38 | M4-38 | variant 8):
  e = 0.0167, seeds 1 to 8: 38 | 100 ✗ | 35, 46 | 100 ✗ | 56, 59 | 38 | 56,
  44 | 52 | 51, 48 | 46 | 44, 45 | 46 | 55, 40 | 98 | 48, 35 | 50 | 51;
  e = 0.3: 48 | 100 ✗ | 46, 69 | 100 ✗ | 55, 56 | 100 ✗ | 54, 57 | 100 ✗ | 52,
  51 | 100 ✗ | 52, 49 | 100 ✗ | 62, 49 | 100 ✗ | 50, 64 | 100 ✗ | 69;
  e = 0.6: 39 | 100 ✗ | 46, 46 | 100 ✗ | 52, 45 | 100 ✗ | 50,
  44 | 100 ✗ | 51, 45 | 100 ✗ | 46, 43 | 100 ✗ | 41, 100 ✗ (all three),
  37 | 100 ✗ | 45. Every loop that settled before M4-38 settles (23 of
  24; seed 7 at e = 0.6 settles in none), all relaxed (from the fourth to
  the seventeenth year), in 35 to 69 years, after 20 to 90 partial years
  (the swing caught in the second to the ninth counted year).
- M4-38's scan of 864 planets: only corner 48 at obliquity 0° changes (23
  runs); the other 841 settle in the same years with the same changes as in
  M4-38; every planet that settled before M4-38 or in M4-38 settles (813),
  51 in neither; 21,748 years summed (M4-38 22,611, before 32,353).
- The bounds planets (Earth, the 128 corners and the 6 orbits, 1,000
  cells) at seeds 1 to 3: every coupled loop the same as in M4-38 (years,
  partial years, last change; 1,479, 1,239 and 1,492 years summed).
- The thin, fast planets and Earth (their energy balances and sea surfaces
  alone from the warm start, 10,000 cells unless said): 8 h at 0.1 bar and
  60° at seeds 1, 2 and 3 19, 20 and 19 years, 45° 18 and 90° 17, 60° on
  2,000 cells 10, 12 h at 0.3 bar and 60° 21, Earth at 1,282 W/m² 6 (and 6
  on 2,000 cells), Earth 16; their energy balances 17, 15, 23, 20, 16, 12,
  19, 7, 6 and 13 years; their partial years, last changes and 30 bare
  years all as in M4-38. Earth's coupled loop on 40,000 cells 19 years, 58
  partial years, 8.386 × 10⁻⁴ K, as in M4-38.
- The single layer on corner 48 at obliquity 0° (its coupled loop with
  `SeaSurfaceParams::single_layer`): 23 of 24 settle (1,305 years summed;
  without its partial years 24, 1,207; with them, M4-38, 6); e = 0.0167 at
  seed 6, which settles without them (44 years), stops its partial years
  in the eleventh counted year and is not periodic after 100 years (its
  last change 4.3 × 10⁻⁴ K, its residual from the drive 1.5 × 10⁻³ K), its
  relaxed loop falling by 0.93 a year (the same with
  `ρ` = 0.5 or variant 9; Out).

### The plan

**1. The rule** (`energy_balance.rs`, "The partial years"):
- `pub(crate) struct PartialYearsHistory { unsettled: Option<Vec<f64>>,
  stopped: bool }`: what a run remembers of its partial years from one
  counted year to the next, the displacement of the cells (K, one per cell)
  by the last counted year's partial years where they did not settle, and
  whether it takes none any more. `new()`; `after(&mut self, settled: bool,
  moved: Vec<f64>) -> bool`: true where the year's partial years swing
  (undo them; `stopped` then true), else keeps `moved` where they did not
  settle and forgets where they did.
- `pub(crate) fn swings(moved: &[f64], before: &[f64]) -> bool`:
  `⟨moved, before⟩ < 0` and `⟨moved, moved⟩ ≥ ⟨before, before⟩`, the plain
  sums over the cells in index order (D-08); false where `before` is 0.
- "Did not settle": all [`PARTIAL_YEARS`] ran without a change of at most
  the tolerance and without the slow mode (M4-34).

**2. The driver**: `run_partial_years(model, annual, record, next,
insolation, history: &mut PartialYearsHistory) -> u32`:
- a stopped history: 0, `next` unchanged; no sea under full ice: 0, the
  displacement forgotten (the row broken);
- otherwise as now, then the displacement of the cells (`next − start`
  over the first `n` nodes: the sea-level temperatures, the mixed layer's
  surfaces) to `history.after`; where it swings, `next` back to its start,
  bit for bit (the year's balance step and damping). Returns the partial
  years run, undone or not.
- `Seasons::partial_years` takes the history; `periodic_run` and
  `coupled_run` hold one each for the run. The energy balance, the single
  layer and the two layers share it.
- Where no swing occurs (Earth, the thin, fast planets, the bounds planets
  at seeds 1 to 3) every run is the same bit for bit: their golden values
  stay.

**3. Tests**:
- `energy_balance/tests.rs`, `a_swing_of_the_partial_years_stops_them`:
  `swings` and `after` on hand-made vectors (against the one before by −1
  and −1.5 times: swings; −0.9 times, +1.5 times, orthogonal or 0: not; a
  settled year in between forgets; a stopped history stays stopped).
- `energy_balance/tests.rs`, `partial_years_that_swing_back_are_undone`:
  the 60° planet's energy balance on 2,000 cells (seed 1), its first year
  from the warm start and its balance step: the partial years from a new
  history do not settle and move the cells by `d`; with a history holding
  `−d/2` they are undone (`next` the stepped start bit for bit, the history
  stopped), holding `−2d` they are kept (`next` that of the new history,
  bit for bit), and a stopped history runs none.
- `coupling/tests.rs`, `a_flipping_frozen_sea_settles_without_its_partial_
  years`: corner 48 at obliquity 0° and e = 0.3 (seed 3, the bounds tests'
  1,000 cells; M4-38 100 years unsettled, 34 K; before M4-38 56), with the
  two layers and the single layer: settled within 70 years (prototype 54
  and 48), every value finite.
- Every other test and golden value unchanged; the call sites of
  `run_partial_years` in the tests pass a new history.

**4. Documents**: `energy_balance` ("The partial years": "The swing", the
measurements above), `sea_surface` ("The mixed layer" and "Limitations":
corner 48 removed, the single layer's seed 6), `coupling` ("The drive",
"Convergence"), `lib.rs` (the bounds' lists: the scan again), the design
document's 計算の流れ (item 3: the swing, corner 48), `CHANGELOG.md`
(Changed; World-breaking: the worlds whose partial years swing).

**5. Measured again with the implementation** (scratch tools, not the
prototype's hooks): M4-38's 864-planet scan, the bounds planets at seeds 1
to 3, the thin, fast planets' sea surfaces and energy balances, Earth's
coupled loop on 40,000 cells; the annual temperature of corner 48 at
obliquity 0° (e = 0.3, seed 3, 1,000 cells) from the CLI against `main`
and the world before M4-38, viewed.

Size: the code about 120 lines, the tests about 180, the documents about
150.

## Acceptance criteria

- [x] Corner 48 at obliquity 0° (two layers, 1,000 cells; M4-38's scan: e =
      0.0167, 0.3 and 0.6, seeds 1 to 8) settles in each of the 23 runs that
      settled before M4-38 (prototype 35 to 69 years);
      `a_flipping_frozen_sea_settles_without_its_partial_years` (e = 0.3,
      seed 3) within 70 years with the two layers and the single layer.
- [x] The years of the thin, fast planets and of Earth within those of
      M4-38 (60° on 10,000 cells: 19 years in
      `slow_sea_surfaces_reach_a_stable_periodic_state`; Earth's coupled
      loop on 40,000 cells: 19), every golden value unchanged; the bounds
      tests pass and the bounds planets' coupled loops at seeds 1 to 3 run
      as in M4-38 (a scan); M4-38's 864-planet scan recorded, every planet
      that settled before M4-38 or in M4-38 settled.
- [x] The rule and the driver's undoing tested (plan step 3).
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim partial_years
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
```

The prototype in `out/M4-39/probe/`; the scans and maps in `out/M4-39/`.

## Result

What was done:
- `energy_balance`: `PartialYearsHistory` (the displacement of the cells
  by the last counted year's partial years where they did not settle, and
  whether the run has stopped them; `new`, `stopped`, `forget`, `after`)
  and `swings` (`⟨moved, before⟩ < 0` and `⟨moved, moved⟩ ≥ ⟨before,
  before⟩`, plain sums in index order, never against 0);
  `run_partial_years` takes the run's history: a stopped history runs
  none, a year without frozen seas forgets, and a swing restores the next
  start the step and its damping gave, bit for bit, and stops the run's
  partial years; `Seasons::partial_years` passes the history, which
  `periodic_run` and `coupling::coupled_run` hold for their run (the energy
  balance, the single layer and the two layers alike).
- Tests: `a_swing_of_the_partial_years_stops_them`,
  `partial_years_that_swing_back_are_undone` and
  `partial_years_that_reach_their_slow_mode_never_swing`, and
  `partial_years_keep_a_periodic_state` extended (review R1-2;
  `energy_balance/tests.rs`),
  `a_flipping_frozen_sea_settles_without_its_partial_years`
  (`coupling/tests.rs`); the tests that call `run_partial_years` or
  `Seasons::partial_years` pass a new history (the hand-made run of three
  years one history for the run, as the driver).
- Documents: `energy_balance` ("The swing"), `sea_surface`
  ("Limitations"), `coupling` ("The drive"), `lib.rs` (the bounds' lists),
  the CLI's warnings test (the count of the 864-planet scan), the design
  document's 計算の流れ (item 3), `CHANGELOG.md` (Changed, World-breaking).

Deviations from the plan:
- `PartialYearsHistory` gained `forget` (a counted year without a sea under
  full ice breaks the row), which the plan described in words; the
  prototype left the displacement in place there, which made no difference
  in any scan (the implementation reproduces the prototype's numbers
  exactly, below).
- The CLI's warnings test is touched for one comment (the scan's count of
  unsettled loops), added to the Crates line.

Evidence (release, this machine; the scans with a scratch binary of the
implementation plus two counters, `out/M4-39/probe/impl_counters.patch`
and `probe_tests_impl.rs`, never committed):

1. Criterion 1. Corner 48 at obliquity 0° (two layers, 1,000 cells, seeds
   1 to 8 at e = 0.0167, 0.3 and 0.6; `out/M4-39/probe/scan_c48/impl/`):
   23 of 24 settle, every run that settled before M4-38 (seed 7 at e = 0.6
   in neither), relaxed, in 35 to 69 years, 1,267 summed (before M4-38
   1,197; M4-38 6 settled, 2,130 years); each run swings once, after 20 to
   90 partial years; the same numbers as the prototype's variant 8. The
   single layer: 23 of 24 (1,305 years; seed 6 at e = 0.0167 ends with a
   residual from the drive of 1.517 × 10⁻³ K, its year's change
   4.3 × 10⁻⁴ K, Out). `a_flipping_frozen_sea_settles_without_its_partial_
   years` (e = 0.3, seed 3): 54 years with the two layers (last change
   8.06 × 10⁻⁴ K, relaxed from year 5) and 48 with the single layer
   (5.00 × 10⁻⁴ K, from year 6), bound 70, in release and debug builds.
   The CLI's world of that planet (seed 3, 1,000 cells, one erosion step;
   `out/M4-39/cli/`): no warning on the branch nor before M4-38, on `main`
   the sea surface's warning (34.069 K); annual temperature
   (`w_branch/temperature_annual.png`, viewed): zonal bands from 194 K at
   the poles to 479 K at the equator, as `main`'s and as before M4-38;
   `temperature_annual_branch_less_main.png` (viewed, ±20 K): differences
   mainly in the two polar bands of frozen seas, patches of ±20 K of
   alternating sign along longitude (101 cells beyond 1 K, at most
   19.85 K: 71 poleward of 65°, 21 at 60–65° up to 4.6 K, 9 equatorward
   of 60° up to 1.9 K), `main`'s last year caught in the swing;
   `temperature_annual_
   branch_less_pre.png` (viewed, ±2 × 10⁻³ K): a faint smooth pattern
   within 5.1 × 10⁻⁴ K, the same periodic state within the tolerance.
2. Criterion 2. The thin, fast planets, the snowball and Earth (energy
   balance and sea surface from the warm start; `scan_sea/impl/`): 8 h at
   0.1 bar and 60° 19, 20 and 19 years at seeds 1 to 3, 45° 18, 90° 17, on
   2,000 cells 10, 12 h at 0.3 bar and 60° 21, Earth at 1,282 W/m² 6 (6 on
   2,000 cells), Earth 16, their energy balances 17, 15, 23, 20, 16, 12, 19,
   7, 6 and 13: the same years, partial years, last changes and 30 bare
   years as M4-38, no swing. Earth's coupled loop on 40,000 cells: 19
   years, 58 partial years, 8.386 × 10⁻⁴ K, no swing (its energy balance 13
   years, 36 partial years), as M4-38. The bounds planets at seeds 1 to 3
   (`scan_bounds/impl/`): every coupled loop and energy balance the same
   as M4-38 (1,479, 1,239 and 1,492 years summed), no swing. M4-38's
   864-planet scan (`scan_864/impl/`): 813 settle, every planet that
   settled before M4-38 or in M4-38 among them, 51 in neither; 21,748 years
   summed (M4-38 22,611, before 32,353); only corner 48's 24 runs at
   obliquity 0° swing, the other 840 the same years as in M4-38.
   `slow_sea_surfaces_reach_a_stable_periodic_state`,
   `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`, the
   bounds tests and every golden value pass unchanged (`mise run ci`).
3. Criterion 3. `a_swing_of_the_partial_years_stops_them` (hand values:
   −1 and −1.5 times swing, −0.9, +1.5, orthogonal and 0 do not; a settled
   year and a year without partial years forget; a stopped history stays);
   `partial_years_that_swing_back_are_undone` (the 60° planet's energy
   balance on 2,000 cells: 10 unsettled partial years moving the cells by
   up to 19.8 K; with −d/2 undone bit for bit and stopped, then none run;
   with −2d kept bit for bit); partial years that settle never swing and
   leave the history empty, against −d/2 the next start the same bit for
   bit: at their slow mode
   (`partial_years_that_reach_their_slow_mode_never_swing`, Earth's 2,000
   cells, 5 partial years) and at the tolerance
   (`partial_years_keep_a_periodic_state`, one partial year); the mutants
   `settled = largest <= PERIODIC_TOLERANCE_K` and `settled =
   step.is_some()` fail the first and the second.
4. Criterion 4. `mise run ci` passes after the review's fixes (23 min
   24 s): fmt, clippy `-D warnings`, rustdoc, the browser build's lints,
   2,313 tests summed over debug and release (kuniumi-sim 660 in debug,
   597 s, and 654 in release, 316 s), MSRV 1.85.0, cargo-deny (advisories,
   bans, licences and sources ok); before them 23 min 41 s, 2,311 tests.

Review: 1 round, approved. The reviewer re-ran `mise run ci` (24 min 24
s, 2,311 tests), its own scans of corner 48 at obliquity 0° from archives
of the branch and of `main` (both layers; the same numbers as above), the
CLI worlds of that planet from the branch, `main` and 111fa79 (the branch's
`temperature_annual.kfield` byte-identical to the implementer's) and its own
difference maps (viewed), recomputed the summaries of the large scans from
their raw outputs, checked that the scan binary was the branch's code plus
counters, and ran the new corner-48 test on `main` (it fails there).
Findings, all fixed before landing: R1-1 minor, the single layer's seed 6
was said to end "4.3 × 10⁻⁴ K a year from settling", its year's change,
while its residual from the drive, the change it reports, was
1.5 × 10⁻³ K (reworded in `sea_surface`, `energy_balance`, `CHANGELOG.md`
and this ticket); R1-2 minor, no test held the driver's `settled` flag (a
mutant counting the slow mode as unsettled passed every climate test;
added `partial_years_that_reach_their_slow_mode_never_swing` and extended
`partial_years_keep_a_periodic_state`, each failing its mutant); R1-3 nit,
the map's differences are mainly, not only, poleward of 65° (counted by
band); R1-4 nit, `swings` debug-asserts equal lengths. `mise run ci` again
after the fixes: passes (criterion 4).

Follow-ups: none.
