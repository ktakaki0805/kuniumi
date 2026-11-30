# M4-45 The Ekman overturning on the hot, fast water worlds: the planets left

- Status: done
- Milestone: M4
- Depends on: M4-44
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, coupling, coupling/anderson)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

With the Ekman overturning of M4-36, the deep water of M4-44 and its
acceleration of the coupled loop, the coupled loop of every planet of the
bounds tests settles, so that the Climate stage can take the overturning
(M4-43).

## Scope

Split from M4-44 by the owner (2026-11-30; M4-44's "The refinement" gives
the prototype's numbers, its "The owner's decision" the split): M4-44
lands the deep water `T_d` (the coldest annual-mean water, at least `T_fz`
and at most 647.096 K) and the guarded Anderson acceleration of the relaxed
loop with the overturning; this ticket the planets those leave unsettled.

In:
- **The hot water worlds of 10 bar and 8-hour days**, corners 112–115 of
  the bounds tests, which settle at seed 3 but not at every seed (M4-44's
  prototype at the fit: corners 112, 113, 114 at seed 1 and 112 at seed 2;
  at the stage: 112, 113, 115 and 122 at seed 1 and 112 at seed 2). Held at
  its own fixed point the deep water settles corner 112 (M4-44, "The
  reference's slow mode"): `T_d` solved with the year (for example in the
  balance step, whose annual operator would take the coldest cell's shift
  as a rank-one column) and a more robust accelerator are the directions
  M4-44 left open.
- **The slow monotone mode of corners 57 and 59 at seed 1** (13,000 km,
  8-hour days, a 10-year orbit, 0.1 bar, frozen seas): never relaxed, their
  change falls by about 4 % a year; the acceleration started late settles
  them there but costs them seed 3 (M4-44, A3).
- The guards of M4-44's acceleration that its review left (`coupling`,
  "Relaxation"): a step bounded from above (a refusal above a multiple of
  the largest value of the iterate and its image; none of the 3,482 steps
  of the review's scans came near 2×), and the deep water's own residual
  in the loop's stopping test once accelerated.
- The coupled loops of the bounds planets measured with the stage's `A`
  and `D` and with those of M4-40's fit (203.0 W/m², 0.400 W m⁻² K⁻¹).
- Added by the refinement (below; the owner's decision): the Rayleigh
  friction of the overturning's Ekman transport raised where the grid
  does not resolve the equatorial frictional layer, written into the
  design document.

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.
- The coastal upwelling of M4-05 (the stage's sea surface without the
  overturning) keeps its friction `r_E` on every grid.
- The hot water worlds on finer grids (10,000 cells) and corner 49 at seed
  4: M4-46 (the owner's decision; M4-43 does not wait for it).

## Implementation notes

The stage keeps the overturning off until M4-43, so its worlds are
unchanged unless a fix also touches the path without the option (none
below does).

### The refinement (2026-11-30): a prototype

A patched copy of `main` at 265b3a2 under the git-ignored
`out/M4-45/proto/` (`README.txt`: the hooks; `build.sh`; the binaries in
`bin/`; the scans in `scan/<tag>_{fit,stage}/s<seed>/all.txt`, by
`full.sh` for the 135 planets and `probs.sh` for 18 problem planets; the
traces in `traces/`; Earth's runs in `logs/`; release, this machine, 20
runs at a time). Its probe `proto_loop` (M4-44's) with no hook set
reproduces M4-44's scans `br3_fit` and `br3_stage` bit for bit (the state
hashes of all 135 planets at seeds 1 to 3). "The fit" is M4-40's `A` and
`D`, "the stage" the stage's 203.4 W/m² and 0.561 W m⁻² K⁻¹; "settled"
counts the loops periodic within `MAX_YEARS` of the 135 planets of the
bounds tests (1,000 cells), and a planet's number in brackets is its last
change.

`main` (M4-44): the fit 130, 134, 135 at seeds 1 to 3 (2,034, 1,871 and
1,836 years summed), the stage 130, 134, 135 (2,038, 1,760, 1,731); at
seeds 4 to 6 the fit 130, 131, 133 and the stage 131, 134, 132 (corners
112–115, 122, 57, 59 and 16 left). The 18 problem planets (corners 48, 50,
57, 59, 112–115, 120, 122, orbit 0, corners 17, 19, 49, 51, 80, 82, 88):
13, 17, 18 at the fit and 13, 17, 18 at the stage.

#### A. The directions M4-44 left: none settles them

- **The deep water in the balance step.** With the mixed layer the step
  solves `K δ = d` on the cells (`K = B a + D L + q + ū`, the annual
  operator); `T_d` adds `v_i T_d` to each row (`v = c̄ + δ̄`, the annual
  coupling of the upwelled water), and `T_d` of the next year is the
  coldest annual mean, so the step with `T_d` is `K δ − v δ_c = d + v ΔT`
  (`c` the coldest ocean cell, `ΔT` the change of `T_d` the year's means
  already give), solved by Sherman–Morrison with a second solve `K w = v`:
  `T_d' = T_d(means) + δ_c`, `δ_c = (K⁻¹ d')_c / (1 − w_c)`. On corner 112
  `w_c` is 0.74 to 0.97 (the coldest water follows `T_d` almost one to
  one: the slow mode), the factor `1/(1 − w_c)` 4 to 35. At seed 1 (the
  fit) the loop settles in 92 years at `T_d` = 395.215 K (100 unsettled
  on `main`), but its first years move `T_d` by +272 and −349 K (to `T_c`
  and `T_fz`), and over the problem planets it settles 15 of 18 at the fit
  at seed 1, while corner 122's loop there takes 312 s for its 31 years
  (3 s for 17 on `main`) and at the stage was stopped after minutes (17 s
  for its 100 years on `main`). With the factor at most 10: 11, 15, 14 of
  18 at the fit and 14, 15, 16 at the stage, a circulation's panic (corner
  122 at seed 2) and runs of corners 120 and 122 stopped after 300 s; only
  once relaxed, the factor at most 10 and the shift at most 2 K: 13, 15, 16
  and 12, 15, 15.
- **The acceleration's settings** (the problem planets, the fit and the
  stage at seeds 1 to 3, against 13, 17, 18 and 13, 17, 18): depth 10:
  14, 16, 18 and 14, 16, 17; depth 10 without restarts: 13, 16, 18 and 13,
  16, 16; mixing 0.3: 13, 16, 17 and 12, 17, 17; the balance step left out
  while accelerated: 13, 16, 17 and 13, 16, 17 (corners 49 and 51 lost);
  its damping left out: 13, 18, 18 and 14, 18, 16 (corner 115 at seed 3,
  29 K); the extrapolation left out: 13, 17, 18 and 13, 18, 18. Corner 57
  at seed 1 never relaxes (its residuals never reverse: a monotone mode
  behind state changes that are not parallel, their cosines 0.0 to 0.5, so
  the extrapolation never acts); accelerated from year 20 it settles in 51
  years, but at seed 3 the acceleration stalls (its residual 0.6 K for 80
  years), which settles in 84 without it.
- **Longer loops.** Of the 12 loops `main` leaves (planet, seed and
  setting), 300 years settle 10 (in 107 to 254 years), not corner 112 at
  seed 1 at the stage (2.6 × 10⁻² K) nor 114 at seed 1 at the fit (2.9 K).

#### B. The cause: an equatorial layer narrower than a cell

Zebiak & Cane's friction `r_E` = (2 days)⁻¹ regularises the Ekman
transport `M = (r_E T − f k × T)/(r_E² + f²)` where `|f| < r_E`: within
2.3° of the equator on Earth, but within 0.76° on a planet of 8-hour days
(`2Ω` = 4.36 × 10⁻⁴ s⁻¹), where the 1,000 cells of the bounds tests lie
6.4° apart (`Δ = √(4π/n)`). Each equatorial cell's transport is sampled at
its centre: on an 8-hour day the downwind transport of a cell 0.3° from
the equator is 14 times that of one 3° away, so the divergence of the
equatorial cells, and of their neighbours through the edges' mean
transports, depends on where the centres fall. Every planet the loops
leave has 8-hour days. Corner 113 at seed 1 (the stage, `main`) upwells
1,690 to 3,680 Sv (Earth on the same grid: 92 Sv), 51 to 85 % of it in
cells of more than 10 Sv a month; from one year to the next 40 to 2,125 of
its about 6,300 upwelling cell-months turn to sinking or back, single
cells change by up to 108 Sv, and 12 to 59 % of the change lies within 5°
of the equator (9 % of the sphere). Corner 115's largest cell upwells
710 Sv (at seed 3, settled).

#### C. The friction of the grid

The overturning's Ekman transport with the friction raised to

```text
r = max(r_E, 2Ω sin(s Δ)),   Δ = √(4π / n)
```

(the equatorial layer `|f| < r` at least `s` mean cell spacings wide on
each side of the equator; `r_E` wherever the grid resolves it), the
coastal upwelling keeping `r_E`:

| `s` | the fit, seeds 1 / 2 / 3 | the stage | seeds 4 / 5 / 6 (fit; stage) |
| --- | --- | --- | --- |
| 0 (`main`) | 130 / 134 / 135 | 130 / 134 / 135 | 130 / 131 / 133; 131 / 134 / 132 |
| 0.32 (problem planets) | 17 / 18 / 18 of 18 | 17 / 18 / 17 | |
| 0.5 (problem planets) | 18 / 18 / 15 of 18 | 17 / 18 / 18 | |
| 0.75 | 135 / 135 / 135 | 135 / 135 / 134 (corner 50, 5.5 × 10⁻³ K) | 134 / 135 / 135 (corner 49); 135 / 135 / 135 |
| **1** | **135 / 135 / 135** (1,591 / 1,458 / 1,433 years) | **135 / 135 / 135** (1,558 / 1,425 / 1,415) | 135 / 135 / 135; 134 / 135 / 135 (corner 49 at seed 4, 7.3 × 10⁻² K) |
| 1.5 | 135 / 135 / 135 (1,512 / 1,355 / 1,453) | 135 / 135 / 135 (1,551 / 1,486 / 1,355) | 135 / 135 / 135; 135 / 135 / 135 |
| 2 | 135 / 135 / 135 (1,479 / 1,383 / 1,356) | 135 / 135 / 135 (1,584 / 1,448 / 1,346) | 135 / 135 / 135; 135 / 135 / 135 |

Every value finite, no panic. With `s` = 1 and the
loop of M4-42 (`Control::stabilised` off: `T_fz` and the relaxation by
`β`) 129, 127, 127 and 129, 128, 128 settle: the deep water and the
acceleration are still needed. The cell's own mean transport instead
(over the band of `sin φ` of the cell's half-width, closed forms with
`atan` and `ln`) settles 134, 133, 131 and 134, 133, 135 and loses corners
49 and 51 at seed 3, which settle on `main`. The largest cell's upwelling
falls (seed 3, the stage, `s` = 1): corner 112 from 172 to 21 Sv, 115 from
710 to 22, 120 from 106 to 20, orbit 0 from 168 to 100; corner 57 settles
in 10 years (63).

**What it changes.** `r = r_E` where `Δ ≤ asin(r_E / 2Ω) / s`: with `s` =
1 on Earth from 7,977 cells (bit for bit on 10,000 and 40,000 cells, so
M4-36's criteria hold as measured), on 8-hour days from 71,435; with `s` =
1.5 from 17,949 and 160,728. Earth's loop on 10,000 cells (seed 1, the
stage, `logs/earth_10000_*.log`): with `s` = 1 the same bit for bit (19
years, 288.936 K, 1.33, 1.37 and 1.28 PW at 10–20° N, 73.0 Sv within 5°,
the large ocean's equator 19.65 °C, 3.93 K below its 5–10° N); with `s` =
1.5 (`r` = 1.34 `r_E`) 46.6 Sv, 1.04, 1.14 and 1.07 PW, 22.73 °C and 1.50
K. On 1,000 cells (`r` = 2.8 `r_E` with `s` = 1) the overturning weakens
where the grid cannot hold the layer: 32.2 → 11.9 Sv within 5°, 1.07,
1.15 and 1.17 → 0.55, 0.70 and 0.78 PW, the equator 3.14 → 0.87 K below
5–10° N (`s` = 1.5: 7.3 Sv, 0.38–0.65 PW, 0.27 K), where 40,000 cells
give 1.58 to 1.90 PW (M4-36, M4-44). The guards of the scope (a step at or
above twice the largest value refused; the deep water's own residual in
the stopping test) change no loop of the scans with `s` = 1 at seeds 1 to
3 (every state hash the same).

**On 10,000 cells** (seed 3, the stage; corners 48, 50, 57, 59, 112–115,
120, 122 and orbit 0, the hot water worlds; `scan/*_10k/`), outside the
criteria (1,000 cells), which nothing tried settles there: `main` settles
4 of the 11 (corners 115, 120, 122, orbit 0; 112 2.5 K, 113 1.5 × 10⁻³ K,
114 0.57 K, 48 1.3 K, 50 9.7 K, 57 0.75 K, 59 0.46 K); with `s` = 1 7 of
11 (112 0.34 K; corner 122 stopped after 30 minutes, which `main` settles
in 23 years, 514 s; corners 57 and 59, 13,000 km with frozen seas, become
chaotic: equatorial cells swinging by about 117 K a year, never relaxed,
their residuals never reversing over the area; relaxed from year 5
whatever, so accelerated, 1.4 and 4.5 K); of the seven run with `s` =
1.5 (corners 48, 50, 57, 59, 112–114) 112, 57 and 59 left (4.4, 6.2 and
11 K, relaxed), with `s` = 2 57 and 59 (120 and 114 K). Maps
(`out/M4-45/maps/`, 1,000 cells, viewed): corner 112's upwelling, a
ragged band of single cells, many above 30 m/day, scattered on either
side of the equator on `main`, is with `s` = 1 a narrower, continuous band
at the equator; corner 113 at seed 1, unsettled on `main` with a speckled
cool equator under its warmest band at 10–25° N, settles with `s` = 1 in
zonal bands warmest at the equator; Earth's sea surface keeps its
pattern, its equatorial upwelling weaker and spread (largest 0.67 →
0.29 m/day).

### The question to the owner

The friction of the grid is a modelling choice the design and the
decisions do not give: a numerical friction where the grid cannot resolve
a layer, as ocean models widen their frictional boundary layers to their
grids (S. M. Griffies 2004, *Fundamentals of Ocean Climate Models*,
Princeton University Press). It settles the 1,000-cell bounds tests but
weakens the overturning of coarse grids, and on 10,000 cells it leaves the
hot water worlds unsettled in another way. Options (the recommended
first):

1. **`s` = 1 and the two guards**, the criteria as below: every planet of
   the bounds tests settles at seeds 1 to 3 with both `A` and `D`; Earth
   unchanged from 7,977 cells; corner 49 at seed 4 at the stage left
   (outside the criteria). The hot water worlds on finer grids (10,000
   cells: 7 of 11 settle, 4 on `main`; corners 57 and 59 chaotic) go to a
   new draft ticket (M4-46, depending on this one), which M4-43 does not
   wait for.
2. **`s` = 1.5**, otherwise as 1: all 810 loops of seeds 1 to 6 settle,
   but Earth on 10,000 cells changes (the cold tongue 3 K warmer, 0.3 PW
   less).
3. **No change to the model**: the guards only, the first criterion
   narrowed to M4-44's counts, the planets left recorded as limitations
   (the stage's warnings once M4-43 takes the overturning).
4. **Keep researching in this ticket**, the finer grids included (the
   remedies of A did not settle every planet; none tried settles every
   hot water world on 10,000 cells).

### The owner's decision (2026-11-30)

**Option 1**: `s` = 1 and the two guards; the first criterion as written
(every planet of the bounds tests settles on 1,000 cells at seeds 1 to 3,
the fit and the stage); the costs recorded (the 1,000-cell Earth's weaker
equatorial upwelling and tropical transport, corner 49 at seed 4); the
hot water worlds on 10,000 cells to a new draft M4-46 (depends on M4-45),
which M4-43 does not wait for (M4-46 in the refine commit). The friction
is a model choice outside the design, so it is written into
`docs/design-ja.md` with this ticket.

### The plan (option 1)

**The friction** (`sea_surface.rs`, `sea_surface/overturning.rs`):

```rust
pub struct SeaSurfaceParams {
    // …
    /// `s`, the least half-width of the equatorial frictional layer of the
    /// Ekman overturning's transport in mean spacings of the grid's cells:
    /// 1; 0 keeps `r_E` on every grid.
    pub ekman_layer_spacings: f64,
}
/// `max(r_E, 2Ω sin(s √(4π/n)))` (1/s) of the grid `grid`.
pub fn overturning_friction_rate_per_s(params: &SeaSurfaceParams,
    ocean: &OceanParams, grid: &SphereGrid) -> f64;
```

- `ekman_transport_m2_s` keeps `r_E` (the coastal upwelling, bit for bit);
  its formula with a given friction is shared, and `ekman_flux_m3_s` takes
  `overturning_friction_rate_per_s`. `sin` from `kuniumi_math::det`.
- Documentation: "The Ekman overturning" (the Ekman flux: the friction of
  the grid, why, what it changes), "Limitations" (the planets now settled;
  the weaker overturning of coarse grids), the parameter's.

**The guards** (`coupling.rs`, `coupling/anderson.rs`):

- `in_range` also refuses a value at or above `ANDERSON_UPPER_FACTOR` (2)
  times the largest of `x` and `g`.
- With the overturning the stopping test asks `|T_d(means) − T_d| ≤`
  [`PERIODIC_TOLERANCE_K`] besides the change and the residual (a small
  function, `settled`, tested by hand); the year's reported change stays
  the larger of the change and the residual.
- Documentation: `coupling` "Relaxation" (the guards; the sentence on the
  two unguarded things replaced), "Convergence" (the scans).

**Tests** (reference values: hand calculations; the scans' counts from the
prototype, then the branch's):

- `sea_surface` tests: `the_overturning_friction_resolves_the_equatorial_layer`
  (`r_E` on Earth's 10,000 and 40,000 cells and with `s` = 0, `2Ω sin Δ` by
  hand on 1,000 cells and on 8-hour days at 40,000); the Ekman flux of one
  edge under a uniform stress with that friction by hand; the coastal
  upwelling unchanged (`r_E`, bit for bit).
- `anderson` tests: a step at twice the largest value refused (hand).
- `coupling` tests: `settled` by hand; release:
  `the_planets_left_settle_with_the_friction_of_the_grid` (corners 112,
  113, 115, 122 and 57 at seed 1 and 112 at seed 2 at the stage's `A` and
  `D`, every value finite); `the_hot_water_worlds_settle_with_their_deep_water`
  and `earth_s_loop_with_the_overturning_keeps_the_freezing_point`
  measured again (Earth's 1,000-cell hash recorded again after the
  invariant tests and the maps); M4-42's two fallback tests with `s` = 0,
  their loops bit for bit.

**Documents**: `CHANGELOG.md` (Changed: the overturning's friction of the
grid and the guards; not world-breaking: the stage does not take the
overturning); `docs/design-ja.md`, 気候モデル / 計算の流れ (the
overturning's friction of the grid: why, the rule, what it changes, its
costs on coarse grids); M4-46 (draft: the hot water worlds on finer
grids, from the 10,000-cell measurements above; depends on M4-45) in
`docs/tickets/README.md` (the refine commit, after M4-41: M4-43 does not
wait for it); maps of a hot water world and of Earth on 1,000 cells with
and without the friction in `out/M4-45/`.

## Acceptance criteria

- [ ] Every planet of the bounds tests (Earth, the 128 corners and the 6
      orbit planets; 1,000 cells, seeds 1 to 3) settles in the coupled loop
      with the overturning with the stage's `A` and `D` and with M4-40's
      fit, every value finite (scans recorded in the Result; a committed
      release test on corners 112, 113, 115, 122 and 57 at seed 1 and 112
      at seed 2).
- [ ] Earth's coupled loop with the overturning keeps M4-36's criteria:
      bit for bit on 10,000 and 40,000 cells (the friction there is
      `r_E`); its 1,000-cell numbers and state hash recorded again as
      stated.
- [ ] Without the overturning nothing changes: every golden value, the
      coastal upwelling, and the bounds planets' loops bit for bit (a
      scan).
- [ ] The guards: a step at or above twice the largest value refused (a
      hand test), the loop settled only with the deep water's own residual
      within the tolerance (a hand test), and neither changes a loop of the
      scans at seeds 1 to 3 (state hashes).
- [ ] M4-42's fallback tests run their loops as before (`s` = 0); the
      tests of the plan pass.
- [ ] The friction written into `docs/design-ja.md`; M4-46 exists as a
      draft depending on M4-45 in `docs/tickets/README.md`.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

## Result

What was done:
- The friction of the grid (`sea_surface.rs`, `sea_surface/overturning.rs`;
  module documentation "The friction of the grid", "The Ekman overturning",
  "Limitations"): `SeaSurfaceParams::ekman_layer_spacings` (`s`,
  `EKMAN_LAYER_SPACINGS` = 1 in `earth()`; finite and at least 0 to be
  valid), `overturning_friction_rate_per_s` (`max(r_E, 2Ω sin(s Δ))`,
  `Δ = √(4π/n)`, `sin` from `kuniumi_math::det`); `ekman_flux_m3_s` takes
  the Ekman transport with it (the formula shared with
  `ekman_transport_m2_s`, which keeps `r_E` for the coastal upwelling).
- The guards (`coupling/anderson.rs`, `coupling.rs`): `in_range` refuses a
  value at or above `ANDERSON_UPPER_FACTOR` (2) times the largest of the
  iterate and its image; `year_settles` asks the deep water's own residual
  (the deep water of the year's means less the one the year ran with, 0
  without the overturning) within the tolerance besides the change and the
  residual, the deep water of the means computed once and kept as the next
  year's. Documentation: `coupling` "The loop" (step 4), "Relaxation",
  "Convergence", `Control::stabilised`, `Coupled::sea_surface`; `anderson`.
- Documents: `docs/design-ja.md` (気候モデル / 計算の流れ: the overturning's
  friction of the grid, why, the rule, where it is `r_E`, its costs on
  coarse grids, M4-46), `CHANGELOG.md` (Changed), M4-46 (draft, the refine
  commit).
- Tests: `sea_surface/overturning/tests.rs`
  (`the_overturning_friction_resolves_the_equatorial_layer`,
  `a_fast_planet_s_equator_upwells_through_the_friction_of_the_grid`,
  `the_coastal_upwelling_keeps_its_friction`); `coupling/anderson/tests.rs`
  (`a_step_at_twice_the_largest_value_is_refused`);
  `coupling/tests.rs` (`the_loop_settles_only_with_the_deep_water_s_own_residual`,
  `the_planets_left_settle_with_the_friction_of_the_grid`). Each failed
  before the implementation (a commit with stubs: the friction `r_E`, the
  stopping test without the deep water, the step unbounded above).

Deviations from the plan:
- The stopping test is `year_settles` (the plan's `settled` is a local of
  the loop).
- M4-44's `the_hot_water_worlds_settle_with_their_deep_water` runs on its
  own Ekman transport (`ekman_layer_spacings` 0), its numbers unchanged
  (corners 48, 50, 112–115, 120, 122 at seed 3 in 50, 50, 54, 33, 58, 66,
  41 and 16 years, corner 120 never relaxed; orbit 0 at seed 2 in 39), so
  that it keeps testing the deep water alone, as M4-42's fallback tests
  keep theirs (`overturning_corner_run`, `s` = 0, bit for bit); with the
  friction those planets settle in 76, 34, 47, 27, 31, 29, 25 and 49 years
  and orbit 0 in 47 (its comment). Earth's test checks both: with the
  friction the hash of the prototype, 0xA5FF_2ECE_66BE_596B, and without it
  (release) M4-44's 0xEB12_E423_6CE8_DC2B.
- `the_weights_choose_the_least_squares` (M4-44) takes a second residual
  line whose secant root (2.67) lies below twice the largest value: its old
  root 6 is now refused.
- The flux's test is the band integral of an 8-hour water world against
  its closed form (the plan's "one edge by hand" would have repeated the
  code's formula).
- The friction is written into the design document (the owner's decision),
  not left to M4-43; M4-46 is listed after M4-41 (M4-43 and M4-41 do not
  wait for it).

Evidence (release, this machine; the scans by the branch's probe,
`out/M4-45/branch/` (`sync.sh`: `git archive` of the branch with the
probe's hooks, `bin/b1`), in `out/M4-45/proto/scan/`):

1. Criterion 1. `br1_fit` and `br1_stage`: 135 of 135 settle at each of
   seeds 1 to 3 with the fit's and the stage's `A` and `D`, in 1,591, 1,458
   and 1,433 and in 1,558, 1,425 and 1,415 years summed (`main`: 130, 134,
   135 in 2,034, 1,871, 1,836 and 130, 134, 135 in 2,038, 1,760, 1,731), no
   panic, every value finite; every final state bit for bit the
   prototype's (`cmp.sh` against `Freff2_*`: none differs).
   `the_planets_left_settle_with_the_friction_of_the_grid`: corners 112,
   113, 115, 122 and 57 at seed 1 and 112 at seed 2 settle in 41, 61, 31,
   43, 9 and 45 years, their monthly sea-level temperatures within
   176.9–466.9 K (corner 57) and 355–419 K (the others), every value
   finite. At seeds 4 to 6 (the prototype, outside the criterion) all
   settle but corner 49 at seed 4 at the stage (7.3 × 10⁻² K).
2. Criterion 2. On 10,000 and 40,000 cells the friction is `r_E` bit for
   bit (`the_overturning_friction_resolves_the_equatorial_layer`), so
   Earth's loops there, and M4-36's criteria, are as measured (the
   prototype on 10,000 cells: the same 19 years, 288.936 K, 1.33, 1.37,
   1.28 PW, 73.0 Sv); on 1,000 cells (seed 3) the loop with the overturning
   is the loop with `stabilised` off bit for bit, 18 years, never relaxed,
   `T_d` = `T_fz`, its hash recorded again (0xA5FF_2ECE_66BE_596B, that of
   the prototype; without the friction M4-44's 0xEB12_E423_6CE8_DC2B);
   its costs (seed 1, the prototype): 12 Sv within 5° instead of 32, 0.55,
   0.70, 0.78 PW at 10–20° N instead of 1.07, 1.15, 1.17, the equator
   0.87 K below 5–10° N instead of 3.14 K.
3. Criterion 3. `br1_noekman_stage` against `base_noekman_stage` (`main`'s
   code, the overturning off): 135 of 135 at seeds 1 to 3 in 1,479, 1,239
   and 1,492 years, every final state bit for bit; the coastal upwelling
   the same whatever `s` (`the_coastal_upwelling_keeps_its_friction`);
   every golden value unchanged (`mise run ci`).
4. Criterion 4. `a_step_at_twice_the_largest_value_is_refused` (the secant
   to 10,000 K from 305 K refused, the step to 500 K from 310 K
   accepted), `the_loop_settles_only_with_the_deep_water_s_own_residual`;
   the branch's scans (with the guards) bit for bit the prototype's
   without them at seeds 1 to 3.
5. Criterion 5. M4-42's `a_hot_water_world_s_unconverged_solves_are_solved_again`
   and `a_hot_water_world_s_coarse_levels_fall_back` pass with `s` = 0
   (their loops as before); every test of the plan passes.
6. Criterion 6. `docs/design-ja.md` (気候モデル / 計算の流れ),
   `docs/tickets/M4-46-overturning-fine-grids.md` (draft, depends on M4-45)
   and its row in `docs/tickets/README.md`.
7. Criterion 7. `mise run ci` passes on the final tree, after the first
   review's fixes (24 min 49 s, `out/M4-45/ci3.log`): fmt, clippy `-D
   warnings`, rustdoc, the browser build's lints, 2,441 tests summed over
   debug and release, 0 failed, MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok); before them the same (`ci2.log`, 26 min 44
   s). The first run (`ci1.log`) stopped on clippy (an exact float
   comparison in the new Anderson test; fixed).
8. Maps (`out/M4-45/maps/`, by the prototype, whose states the branch
   reproduces bit for bit; viewed): see "On 10,000 cells" above (corner
   112's upwelling from scattered single cells to a band at the equator,
   corner 113 settled in zonal bands, Earth's pattern kept with a weaker,
   spread equatorial upwelling).

Review: round 1 approved, with four minor findings and a nit, all fixed:
R1-1 (no test of the deep water's residual reaching the stopping test:
`the_planets_left_settle_with_the_friction_of_the_grid` now checks that
each settled loop's deep water of its means lies within the tolerance of
the one it ran with); R1-2 (the 8-hour threshold is 71,435 cells, not
71,400; Earth's exact 7,977; the ticket's 1.5-spacing numbers 17,949 and
160,728); R1-3 (a large `s` made the sine fall: `s Δ` is bounded by π/2,
the friction then `2Ω`, tested with `s` = 20; no current value changes);
R1-4 (corner 122's regression on 10,000 cells named in "Limitations",
`coupling` "Convergence", the changelog and M4-46's Scope, with corners 57
and 59's distance from settling without the friction); R1-5 (corner 57's
minimum 177 K, not 184). The reviewer rebuilt the probe from `git archive`
of the branch and of `main`, re-ran the 810 loops (the same hashes; a
variant with both guards off the same too; with `s` = 0 the branch equals
`main` with the overturning), the scans without the overturning, the hand
values, the stub commit's failures, the maps (byte-identical) and `mise run
ci`. Round 2 approved: every round-1 finding resolved (the reviewer
rebuilt the probe from the final branch and re-ran the 810 loops, the scans
without the overturning, a build with both guards removed, the maps and
`mise run ci`, every hash and count as recorded), with one nit (R2-1: this
item 7 cited the run before the fixes; fixed). Two rounds in all.

Follow-ups: M4-46 (draft; the owner's decision, in the refine commit).
