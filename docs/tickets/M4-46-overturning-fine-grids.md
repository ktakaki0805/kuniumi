# M4-46 The Ekman overturning on the hot, fast water worlds: finer grids

- Status: done
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (stages/climate: the documentation of sea_surface and coupling, coupling's tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loop with the Ekman overturning settles on the hot, fast water
worlds of the bounds tests on finer grids than the bounds tests' 1,000
cells, as M4-45 made it settle on those.

## Scope

Split from M4-45 by the owner (2026-11-30; M4-45's "The refinement", "On
10,000 cells", gives the prototype's numbers): M4-45 raises the friction of
the overturning's Ekman transport where the grid does not resolve the
equatorial frictional layer (`r = max(r_E, 2Ω sin Δ)`, `Δ = √(4π/n)`), so
that every planet of the bounds tests settles on 1,000 cells; on 10,000
cells (seed 3, the stage's `A` and `D`, M4-45's prototype) 7 of the 11 hot
water worlds settle with it (corners 48, 50, 113–115, 120 and orbit 0;
without it 4: corners 115, 120, 122 and orbit 0). Two regressions: corner
122, which settles without the friction in 23 years (514 s), did not end
with it within the 30 minutes its run was given; and corners 57 and 59 (13,000 km,
8-hour days, a 10-year orbit, 0.1 bar, frozen seas), 0.75 and 0.46 K from
settling without it, become chaotic, their equatorial cells swinging by
about 117 K a year, never relaxed (their residuals never reverse over the
area); relaxed from year 5 whatever, they are left at 1.4 and 4.5 K.
Corner 112 is left at 0.34 K (2.5 K without).

In:
- The hot water worlds of the bounds tests (corners 48, 50, 57, 59,
  112–115, 120, 122 and orbit 0) on 10,000 cells and more, at seeds 1 to
  3, with the stage's `A` and `D` and with the `A` and `D` that M4-49
  fits (M4-40's 203.0 W/m² and 0.400 W m⁻² K⁻¹ in M4-43's
  implementation).
- Corner 49 at seed 4 at the stage on 1,000 cells (7.3 × 10⁻² K after 100
  years with M4-45's friction; it settles without it).

Out:
- The Climate stage with the overturning (M4-49 does not wait for this
  ticket; the planets it leaves are the stage's warnings meanwhile).
  Earth's own loop on finer grids is M4-48's (M4-43's finding: not
  periodic on 160,000 cells); the two may share a cause.

## Implementation notes

### The refinement (2026-12-02): a prototype on `main`

The ticket was written on M4-45; since then M4-48 relaxes, and so
accelerates, a loop with the overturning once it stalls, M4-49 put the
overturning into the Climate stage (`A` = 203.0 W/m², `D⊕` = 0.400
W m⁻² K⁻¹), and M4-52 added the equatorial easterly and the thermocline
with `A` = 203.2 W/m², `D⊕` = 0.455 W m⁻² K⁻¹ (M4-53, still a draft, takes
the two bounds planets the easterly leaves on 1,000 cells). So the
refinement measured `main` (7289423) again with two sets of models: **the
stage's** (`SeaSurfaceParams::earth()`, `CirculationParams::for_planet`,
`SeaSurfaceParams::energy_balance`: what generated worlds run) and **M4-49's**
(`test_worlds::overturning()`, `without_easterly`, 203.0 and 0.400: the
models of the coupled loop's machinery tests, the ticket's "the `A` and `D`
that M4-49 fits").

The prototype is a patched copy of the branch under the git-ignored
`out/M4-46/proto/` (`sync.sh <bin>`: `git archive` with the probes
`extra/proto_m4_46.rs` (`proto_loop`: the coupled loop of a bounds planet
from its energy balance, `PROTO_MODELS=stage|m449`, `PROTO_SPACINGS` for
`s`; `proto_render`: maps and zonal profiles of the trace's dumps),
`extra/proto_trace.rs` (M4-48's trace), `extra/proto_fit46.rs` (M4-52's
Earth probe with `PROTO_SPACINGS`) and the hooks of `extra/hooks.py` (the
trace, M4-48's freeze of the circulation, `PROTO_AA_DEPTH` and the other
settings of the acceleration); `scan.sh`, `summarize.sh`; scans in `scan/`,
logs in `logs/`, dumps in `dump/`, maps in `out/M4-46/maps/`; release, this
machine, up to 24 runs at a time, so the times below are inflated). With no
hook set its loops are `main`'s: on 1,000 cells `scan/b1k_s1_stage` gives
M4-52's scan of the stage to the digit (403 of the 405 loops of seeds 1 to 3
settle, 4,351 years summed; corner 112 at seed 1, 0.561 K, and corner 123 at
seed 2, 0.083 K, left: M4-53's).

#### A. `main` on 10,000 cells

The 11 hot water worlds at seeds 1 to 3 (`scan/base_stage`,
`scan/base_m449`; years, last change if not periodic after 100 years; every
loop relaxed, and so accelerated, from year 4 to 13 but corner 59's with the
stage's models, every value finite, no panic):

| planet | the stage's models, seeds 1 / 2 / 3 | M4-49's models |
| --- | --- | --- |
| corner 48 (1,500 km, 0.1 bar) | 28 / 30 / 27 | 57 / 0.18 K / 0.063 K |
| corner 50 | 29 / 28 / 28 | 0.12 K / 49 / 47 |
| corner 57 (13,000 km, 10-year orbit, 0.1 bar, frozen seas) | 25 / 24 / 23 | 5.6 K / 33 K / 69 K |
| corner 59 | 21 / 21 / 20 (never relaxed) | 8.3 K / 18 K / 18 K |
| corner 112 (1,500 km, 10 bar) | **0.54 K** / **3.6 × 10⁻³ K** / 92 | 0.48 K / 0.073 K / 0.096 K |
| corner 113 (13,000 km, 10 bar) | 100 / **2.3 K** / 72 | 0.016 K / 79 / 86 |
| corner 114 | **1.25 K** / **0.86 K** / **0.39 K** | 87 / 3.2 K / 0.096 K |
| corner 115 | 65 / 66 / 50 | 0.76 K / 51 / 1.3 × 10⁻³ K |
| corner 120 (10 bar, 10-year orbit) | 31 / 33 / 33 | 1.3 K / 3.9 K / 99 |
| corner 122 | 18 / 19 / 19 | 19 / 17 / 18 |
| orbit 0 | 25 / 42 / 26 | 26 / 37 / 26 |
| settled | **27 of 33** (1,595 years summed) | 14 of 33 (2,598) |

So on `main` the stage settles M4-45's regressions on 10,000 cells
(corners 57 and 59 in 20–25 years, corner 122 in 18–19) and every hot water
world but six loops of the water worlds of 10 bar, 8-hour days and a
90-day orbit (corners 112–114); the easterly and the thermocline of M4-52
settle most of what M4-49's models leave (14 of 33). **Corner 49 at seed 4**
(the ticket's second item) settles on 1,000 cells with both: 27 years at
the stage (relaxed from year 10), 15 with M4-49's models.

On 40,000 cells (seed 1, the stage's models, `scan/k40_s1_stage`,
`scan/k40b_s1_stage`): corners 48, 50, 57 and 59 settle in 30, 27, 26
and 25 years, orbit 0 in 27, corner 115 in 50 (each relaxed from year 4 to
7); corners 112, 113 and 114 are not periodic after 100 years (4.8, 0.012
and 0.36 K; corners 112 and 114 about 7,500 s each). So 40,000 cells leave
the same family: the 10-bar water worlds of 8-hour days and a 90-day
orbit.

#### B. Where the six loops do not settle

- **Corners 112 and 114** (1,500 km): the changes lie at sharp fronts of
  the sea surface at the subtropical convergences of the Ekman transport,
  where the zonal wind changes sign (`maps/c112s1/`, corner 112 at seed 1,
  years 27 and 28, viewed): the annual sea surface lies in zonal bands
  with steps of 6.5 K across about 4° at 37–41° S (390.7 to 397.2 K) and
  4 K at 29–31° N, the poleward Ekman transport under the trades meeting
  the equatorward one under the westerlies; the cells changing by more
  than 1 K a year are one or two rows along those fronts (30 to 140
  cells in each of 40–50° S, 30–40° S and 20–30° N, of the 10,000), by up
  to 5.7 K in single months (10, 11 and 0), while the equatorial band,
  whose upwelling of up to about 400 m/day rises in a single row of
  cells, changes by less than 0.1 K in the zonal mean (`maps/c112s1/
  y28_dmax.png`, `diff_sst_28_27.png`, `y28_up.png`). The accelerated loop
  of corner 112 at seed 1 goes on at 0.5–7 K a year for 100 years, its
  residual 0.4–2 K.
- **Corner 113** (13,000 km): a planet-wide mode, the annual equatorial
  band cooling by up to 3 K from one year to the next (single months by up
  to 5.6 K) while the rest of the ocean warms by about 1 K (`maps/c113s2/`,
  seed 2, years 40 and 41, viewed), with 39–73 % of the year's squared
  change poleward of 30° and the upwelling within 2.5° of the equator
  swinging between 230 and 2,600 Sv in the first 20 years; the loop has
  at least two periodic states, its deep water at 369.72 K (reached in 72
  years with the acceleration's depth 10 and in 158 with `main`'s loop run
  on) and at 359.58 K (88 years with depth 20).
- **Longer loops.** Run on to 300 years (`logs/
  trace_c112s1_stage_300.log`, `logs/trace_c113s2_stage_300.log`,
  `scan/long300_stage`): corner 113 at seed 2 settles in 158 years, corner
  112 at seed 1 in 216 and at seed 2 in 114, so their periodic states
  exist; corner 114 is still not periodic at seeds 1 to 3 (0.88, 0.72 and
  0.11 K in the 300th year). Every value finite throughout.

#### C. The remedies measured

On the six loops (the stage's models, 10,000 cells; `scan/v_*_stage`):

| remedy | settled of the six | |
| --- | --- | --- |
| Anderson's depth 10 (5 on `main`) | 1 of 5 (corner 113 at seed 2 in 72 years) | 114 at seed 3 not run |
| Anderson's depth 20 | 1 of 6 (corner 113 at seed 2 in 88, the other periodic state) | |
| `s` = 1.5 (the friction's layer 1.5 spacings) | 6 of 6 (61–99 years; corner 114 in 91–99) | |
| `s` = 2 | 3 of 6 (corners 112 at seeds 1, 2 and 114 at seed 1; 113 at seed 2 4.6 K) | |
| 300 years instead of 100 | 3 of 6 (114, 158, 216 years) | corner 114 at seeds 1–3 not |

None settles every hot water world: on the full 33 (`scan/s15_stage`)
`s` = 1.5 settles 30, unsettling three loops that settle on `main` (corner
113 at seed 3, 0.22 K; corner 115 at seed 2, 0.35 K; corner 120 at seed 2,
2.5 × 10⁻³ K), and on the bounds tests' 1,000 cells
(`scan/b1k_s15_stage`) it settles M4-53's two loops but not corner 114 at
seed 2 (0.10 K): 404 of 405. A wider layer moves which of these planets
settle, as M4-52 found for a wider easterly on 1,000 cells; the two
mechanisms of B are not the equatorial layer's: the fronts lie at
30–40°, where `r` is at most 11 % of `f`, and `s` changes them only
through the whole climate (corner 112 at seed 1 settles with `s` = 1.5
in another state, its northern westerlies at 21–53° N instead of 31–59° N
and westerlies of up to 8 m/s at 3–25° S, where `main`'s loop has the
trades; `maps/c112s1_s15/`). The freeze of the circulation (M4-48's test)
does not isolate the coupling here: frozen from year 20 in the accelerated
loop it leaves the acceleration's iterate inconsistent, and without the
relaxation (`β` = 1) the loop swings by 10–50 K a year at the poles,
mostly in the year's first month, another mode, whatever is frozen.

**Earth's cost of `s` = 1.5.** `r = r_E` on Earth from 17,949 cells, so the
stage's calibration world (40,000 cells) is unchanged; the debug world
(10,000 cells, seed 1, `logs/earth10k_s*.log`) loses part of its
overturning: within 5° of the equator 74.6 Sv instead of 106.4, the large
ocean's equator 1.20 and 4.13 K below its 5–10° N and S instead of 2.37 and
5.03 (M4-36's bound 2 K), the ocean carrying 0.98, 1.03 and 0.97 PW
northwards at 10°, 15° and 20° N instead of 1.15, 1.16 and 1.10 (the debug
bound 1.0 PW), 288.074 K and `P₂` −26.282 K instead of 288.184 and
−25.648 K; on 1,000 cells (seed 3) 4.5 Sv instead of 10.9 within 5°, 0.39–
0.65 PW instead of 0.55–0.73.

### The question to the owner

No change tried settles every hot water world on 10,000 cells: the one
that settles most (`s` = 1.5) trades loops, costs Earth's 10,000-cell
overturning its debug bounds and changes every world below 17,949 cells,
and 300 years instead of 100 settle three of the six (not corner 114),
while every loop that never settles would run three times as long. On
`main` the stage leaves six loops of corners 112–114 (10 bar,
8-hour days) on 10,000 cells, and the same three corners at seed 1 on
40,000, which the stage reports as warnings; M4-45's regressions (corners
57, 59, 122) and corner 49 at seed 4 settle. Options (the recommended
first):

1. **The criterion narrowed, no change to the model** (not world-breaking):
   the scans above recorded in the Result; a committed release test on
   M4-45's 10,000-cell regressions (corners 57 and 59 at seed 3 with the
   stage's models, settled within 40 years, every value finite), and on
   the stage's planets the documentation brought up to date (`sea_surface`
   "Limitations" and "The friction of the grid", `coupling`
   "Convergence", `docs/design-ja.md` 計算の流れ: the six loops of corners
   112–114, their fronts and their several periodic states, corner 49);
   the six loops to a new draft ticket M4-54 (the hot 10-bar water worlds
   on finer grids: their fronts and periodic states; depends on M4-53,
   whose thermocline bounds may change them), listed after M4-53.
2. **As 1, but the six loops added to M4-53's scope** instead of a new
   ticket (M4-53 takes the same hot 10-bar water worlds on 1,000 cells under
   the easterly).
3. **`s` = 1.5** (world-breaking below 17,949 cells): Earth's debug bounds
   lowered to what the debug world measures (0.9 PW, 1 K), M4-53's two
   1,000-cell loops settled and corner 114 at seed 2 left there (404 of
   405), on 10,000 cells 30 of 33 (`main`'s six settled, corners 113 at
   seed 3, 115 at seed 2 and 120 at seed 2 left); the machinery tests kept
   on `s` = 1 through `test_worlds::overturning()`.
4. **Keep researching in this ticket**: the fronts (for example a lateral
   mixing of the mixed layer, a change of the model the design does not
   give) and the several periodic states.

### The owner's decision (2026-12-02)

**Option 1** ("基準を狭め、モデルは変えない"): the criterion narrowed, no
change to the model (not world-breaking); the measurements recorded; the
release test on corners 57 and 59 (seed 3, 10,000 cells); `sea_surface`,
`coupling` and `docs/design-ja.md` brought up to date; the six loops to a
new draft M4-54 depending on M4-53. The plan below, approved with it.

### The plan (option 1, the recommended)

No change to the model or the loop, so every world and golden value stays
bit for bit (not world-breaking).

**Tests** (`coupling/tests.rs`; reference values: the prototype's scans,
then the branch's):

- `the_hot_water_worlds_settle_on_finer_grids` (release; in debug builds
  it returns at once, as `a_stalled_earth_loop_is_accelerated`, a
  10,000-cell loop being about ten times slower there): corners 57 and 59
  at seed 3 (M4-45's 10,000-cell scan) on 10,000 cells, the loop of the
  Climate stage (`coupled_sea_surface`), each settled within 40 years (the
  prototype: 23, relaxed from year 6, and 20, never relaxed), every value
  finite, the monthly sea-level temperatures within 150–650 K (the
  prototype: 177.7–466.0 and 177.6–466.0 K); 59 and 46 s with the world
  and the energy balance (release, this machine, five other runs); the
  comment records M4-45's chaos of the two planets, the scans of A and why
  corners 112–114 are not in the test (their loops do not settle, about
  1,000 s each).

**Documents**:

- `sea_surface` "Limitations": M4-45's 10,000-cell sentence replaced by
  `main`'s scan (27 of 33 with the stage's models, 14 of 33 with M4-49's;
  the six loops of corners 112–114, their fronts and several periodic
  states, the 300-year runs, the 40,000-cell sample; follow-up M4-54);
  "The friction of the grid", "Measured": corner 49 at seed 4 settles since
  the stall and the stage's models (27 years), the remedies of C on 10,000
  cells (`s` = 1.5 and 2 move which planets settle; Earth's 10,000-cell
  cost of `s` = 1.5).
- `coupling` "Convergence": the same in a sentence, replacing M4-45's.
- `docs/design-ja.md` 計算の流れ: "1万セルの高温で自転の速い水の惑星は 11 の
  うち 7 つしか収束せず、M4-46 で扱います。" replaced by the stage's result
  (33 のうち 27; 10 bar・8時間自転の 6 つのループは亜熱帯の前線と複数の周期解
  で収束せず、M4-54).
- No `CHANGELOG.md` entry of its own: no behaviour changes.

**Follow-up** (in the refine commit, the owner's decision): M4-54, "The
hot 10-bar water worlds on finer grids: fronts and several periodic
states" (draft; depends on M4-53; the six loops of A, the mechanisms of B
and the remedies of C as its starting point), listed after M4-53 in
`docs/tickets/README.md`.

Size: about 250 changed lines (the test 60, the documents 50, this ticket
and M4-54 140).

## Acceptance criteria

The criteria of option 1 (the first narrowed as the ticket allows; the
owner's decision of 2026-12-02):

- [x] The 11 hot water worlds of the bounds tests on 10,000 cells at seeds
      1 to 3 measured with the overturning, with the stage's models and
      with M4-49's (scans recorded in the Result: on `main` 27 and 14 of
      33 settle), every value finite, no panic; the six loops the stage
      leaves (corners 112 at seeds 1 and 2, 113 at seed 2, 114 at seeds 1
      to 3) named in `sea_surface` "Limitations" with their mechanisms; the
      40,000-cell sample recorded.
- [x] `the_hot_water_worlds_settle_on_finer_grids` passes in release
      (corners 57 and 59 at seed 3 on 10,000 cells settled within 40 years,
      every value finite, within 150–650 K).
- [x] Corner 49 at seed 4 on 1,000 cells recorded (settled with the stage's
      models).
- [x] The bounds tests on 1,000 cells keep `main`'s result, bit for bit (no
      change to the model): every planet settles at seed 3; at seeds 1 and
      2 corner 112 at seed 1 and corner 123 at seed 2 are left to M4-53 (the
      branch's scan of the 405 loops).
- [x] The documents of the plan updated; M4-54 exists as a draft depending
      on M4-53.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

What was done (option 1, the owner's decision; no change to the model):
- The refinement's prototype on `main` (above, A to C): the scans of the
  11 hot water worlds on 10,000 cells at seeds 1 to 3 with the stage's and
  M4-49's models, the 40,000-cell sample, the 300-year runs, the remedies
  and Earth's cost of `s` = 1.5, the maps.
- Test (`coupling/tests.rs`): `the_hot_water_worlds_settle_on_finer_grids`
  (release; corners 57 and 59 at seed 3 on 10,000 cells through the
  Climate stage's loop, `coupled_sea_surface`, with the helper
  `stage_run_on`).
- Documentation: `sea_surface` ("The friction of the grid", "Measured":
  corner 49 at seed 4, the wider layers on 10,000 cells, Earth's
  10,000-cell cost of `s` = 1.5; "Limitations": the 10,000-cell scan, the
  six loops, their fronts and periodic states, the 40,000-cell sample, the
  300-year runs, M4-54), `coupling` ("Convergence"), `docs/design-ja.md`
  (計算の流れ: the stage's 27 of 33, the six loops, M4-54).
- M4-54 (draft, depends on M4-53; the owner's decision) and its row in
  `docs/tickets/README.md`.

Deviations from the plan:
- `CHANGELOG.md`: no entry of its own (no behaviour changes), but M4-45's
  entry, which sent the 10,000-cell hot water worlds to M4-46, now gives
  this ticket's result and sends the six loops left to M4-54, as M4-43
  updated the entries' pointers (the review's R1-1; D-22: each ticket's
  commit updates the changelog). The plan's "as M4-43" was wrong: M4-43
  did update the changelog.

Evidence (release, this machine; the prototype `out/M4-46/proto/`, whose
probe without hooks gives `main`'s loops):

1. Criterion 1. `scan/base_stage`: 27 of the 33 loops settle with the
   stage's models (1,595 years summed), `scan/base_m449`: 14 of 33 with
   M4-49's (2,598), every value finite, no panic, no timeout (the table of
   A). The six left (corners 112 at seeds 1 and 2, 113 at seed 2, 114 at
   seeds 1 to 3) are named with their mechanisms in `sea_surface`
   "Limitations"; on 40,000 cells at seed 1 (`scan/k40_s1_stage`,
   `scan/k40b_s1_stage`) 6 of the 9 run settle (corners 48, 50, 57, 59,
   115, orbit 0), corners 112, 113 and 114 do not (4.8, 0.012, 0.36 K).
2. Criterion 2. `the_hot_water_worlds_settle_on_finer_grids` passes
   (release, 87.7 s): corner 57 in 23 years (relaxed from year 6), corner
   59 in 20 (never relaxed), 177.7–466.0 and 177.6–466.0 K, every value
   finite; the prototype's runs the same (last changes 5.343 × 10⁻⁴ and
   4.467 × 10⁻⁴ K). Its scenario: with M4-49's models (the loop of
   `test_worlds::m4_49_coupled_run`, `scan/base_m449`) the two are not
   periodic after 100 years (69 and 18 K), so the test fails on them.
3. Criterion 3. Corner 49 at seed 4 on 1,000 cells settles in 27 years
   with the stage's models (relaxed from year 10) and in 15 with M4-49's.
4. Criterion 4. `scan/b1k_branch` (the probe rebuilt from the branch at
   e6b2459) against `scan/b1k_s1_stage` (`main`): every one of the 405
   state hashes the same; 403 of 405 settle (4,351 years), corner 112 at
   seed 1 (0.561 K) and corner 123 at seed 2 (0.083 K) left, M4-52's scan
   to the digit.
5. Criterion 5. The documents of the plan;
   `docs/tickets/M4-54-hot-thick-water-worlds-fine-grids.md` and its row
   after M4-53.
6. Criterion 6. `mise run ci` passes on the final tree, after the second
   review's nit (30 min 21 s, `out/M4-46/ci3.log`), and after the first
   review's fixes (30 min 37 s, `out/M4-46/ci2.log`): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,479 tests summed
   over debug and release, 0 failed (the new test returns at once in debug
   and passes in release), MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok); before them the same (30 min 4 s,
   `ci1.log`).

Maps (viewed): `out/M4-46/maps/c112s1/` (corner 112 at seed 1, years 27
and 28: the zonal bands of the sea surface with their fronts at 37–41° S
and 29–31° N, the year's largest changes in one or two rows of cells along
them, the equatorial upwelling in a single row and the weaker bands at
about 10° S and 45–75°), `maps/c113s2/` (corner 113 at seed 2, years 40 and 41:
smooth zonal bands, the equatorial band cooling by up to 3 K while the rest
warms by about 1 K), `maps/c112s1_s15/` (corner 112 at seed 1 settled with
`s` = 1.5: another circulation, its fronts at about 51° S and 55° N).

Review: 2 rounds. Round 1 (the reviewer re-ran `mise run ci`, the
prototype's summaries, its own probe of corner 112's fronts at seed 1, the
test's planets with M4-49's models, `β` = 1 and without the friction of the
grid, corner 49 at seed 4 and the 405 hashes): changes requested, one major
and two minors fixed, two nits: R1-1 (major: `CHANGELOG.md` untouched on
the strength of a wrong precedent; M4-45's entry now gives this ticket's
result and M4-54, the plan corrected), R1-2 (the test's comment said
corners 57 and 59 settled without the friction on M4-45's loop; they ended
0.75 and 0.46 K from it; the frictionless runs of the stage, 35 and 27
years, added), R1-3 (`coupling` and the design document said a wider layer
settles none of the six; 1.5 spacings settles the six and unsettles three
others), R1-4 (the `Crates:` line), R1-5 (the test's name claims more than
its two planets: not changed, the name the owner approved, its comment
stating its scope; accepted). Round 2 (its own `mise run ci` on 1b8d946,
2,479 tests, 0 failed): approved, every round-1 finding resolved, one nit,
R2-1 (an orphan line in the test's comment), fixed.

Follow-ups: M4-54 (draft; the owner's decision).
