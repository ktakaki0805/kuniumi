# M4-48 Earth's coupled loop with the Ekman overturning on finer grids

- Status: done
- Milestone: M4
- Depends on: M4-45
- Crates: kuniumi-sim (stages/climate: coupling and its tests; the documentation of sea_surface)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

Earth's coupled loop with the Ekman overturning settles on the finer grids
of generated worlds (160,000 cells and the default 650,000), as it does on
10,000 and 40,000, so that the Climate stage can take the overturning
(M4-49).

## Scope

Found by M4-43's implementation (the owner's decisions, 2026-11-30; M4-43's
"The finding on finer grids" and Result give the numbers): with the
overturning in the stage's sea surface (`SeaSurfaceParams::earth()` with
`ekman_overturning` on, M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400
W m⁻² K⁻¹), Earth's coupled loop (seed 1) settles in 46 years on 10,000
cells and 56 on 40,000, never relaxed, but on 160,000 cells it is not
periodic after its 100 years (5,854 s against 994 s and 19 years without
the overturning): its largest change stays at 15–26 K a year and its
residual at 7–12 K from year 3 to year 100 (23.9 and 10.2 K in the last),
the residual never reversing after year 2, so the loop is never relaxed or
accelerated, while its upwelling rises from 169 Sv in year 1 to
456–524 Sv in years 3 to 100 (on 40,000 cells 108 to 182 Sv, the residual
falling overall, with single-year rises, to 0.11 K in year 19). The trace
is `out/M4-43/branch/logs/trace_earth160k.txt` (M4-45's probe with its
hooks, the same loop). On 160,000 cells Earth's grid
resolves the equatorial frictional layer (`r = r_E`, M4-45), as it does on
40,000; the same behaviour as corners 57 and 59 on 10,000 cells (M4-46).

In:
- Why Earth's loop does not settle on finer grids: where its changes lie
  (the equator, the coasts, the frozen seas), how the upwelling grows with
  the resolution (10,000, 40,000, 80,000, 160,000 cells), whether `A` and
  `D` matter (M4-37's against M4-40's), and the coupling's modes
  (circulation, upwelling, deep water).
- A remedy within the design (for example in the overturning's transport
  on fine grids, in the drive's smoothing, or in the loop's relaxation and
  acceleration of a loop whose residual does not reverse), measured on
  Earth on 10,000 to 160,000 cells (650,000 once at least), and on the
  bounds tests' planets at seeds 1 to 3, which must keep settling.
- The model with the overturning as an option, as now: the Climate stage
  takes it in M4-49.

Out:
- The Climate stage with the overturning, `A` and `D` fitted again: M4-49.
- The hot water worlds on finer grids: M4-46 (the two may share a cause).
- The slow mode of Earth's loop on 10,000 and 40,000 cells: M4-47.

## Implementation notes

### The refinement (2026-11-30): a prototype

A patched copy of `main` at f8fc12d under the git-ignored
`out/M4-48/proto/` (`sync.sh <bin>`: `git archive` with the probe
`extra/proto_m4_48.rs`, the trace `extra/proto_trace.rs` and the hooks of
`extra/hooks.py`; `run.sh`, `scan.sh` (Earth's worlds by seed), `full.sh`
(the 135 bounds planets at seeds 1 to 3, M4-45's `proto_loop`),
`cmpyears.py`, `seeds.sh`; logs in `logs/`, scans in `scan/`, dumps in
`dump/`, maps in `maps/`; release, this machine, up to 20 runs at a time).
The probe's `proto_earth` runs the coupled loop on the Earth-parameter
world of a seed with `earth()` and the overturning, M4-40's `A` and `D`
unless `PROTO_A`/`PROTO_D` say otherwise; `PROTO_FROM=m` resamples the
world of `m` cells onto the grid by the nearest cell; `PROTO_TRACE` prints
each year's change and residual by class of cell (frozen seas, coasts, the
open ocean within 10° of the equator, 10–30°, the rest of the ocean, land),
their cosines with the year before's and the upwelling by band. Without
the hooks its loops are `main`'s: Earth on 10,000 cells is M4-43's (46
years, 288.074 K, −26.269 K, 1.49–1.52 PW), and the 810 loops of the bounds
planets (1,000 cells, seeds 1 to 3, M4-40's and the stage's `A` and `D`)
are M4-45's scans `br1_fit` and `br1_stage` bit for bit (`scan/base_*`:
every state hash the same).

#### A. Not the grid: the world

The Earth-parameter world of a seed is made by plate tectonics on its own
grid, so seed 1 on 10,000, 40,000 and 160,000 cells is three planets with
other continents (`maps/e40k/y6_sst.png`, `maps/e40kf160k/y6_sst.png`).
Resampled by the nearest cell:

- the 160,000-cell world on 40,000 cells behaves as on 160,000: 161, 299,
  406 and 478 Sv in years 1 to 4 (169, 331, 456 and 524), its residual
  7–11 K from year 3, never reversing, and not periodic after 100 years
  (its last change 21.4 K, never relaxed; `logs/e40kf160k.log`);
- the 40,000-cell world on 160,000 cells behaves as on 40,000, a little
  more slowly: 115, 129, 155, 174 and 191 Sv in years 1 to 5 (108, 117,
  136, 148 and 160) and 213 Sv from year 10 (182), its residual 16.8, 9.4,
  6.5 and 5.2 K in years 2 to 5 (17.4, 9.7, 6.0 and 4.5 K), falling to
  0.17 K in year 30 (0.019 K; about 0.93 a year against 0.87), never
  relaxed, its cosines 0.31–0.52 (`logs/e160kf40k.log`, 30 years run).

So the finer grid adds about 7–17 % to a world's upwelling and slows its
loop, but whether the loop is chaotic is the world's. Seed 1 on 80,000 cells (another world)
oscillates, is relaxed from year 29 and settles in 35 years
(`logs/e80k.log`). Other worlds on 10,000 cells (seeds 1 to 16,
`scan/base10k`): 8 of the 16 loops are not periodic after `MAX_YEARS`,
seeds 3, 6, 8, 10, 15 and 16 changing by 4.6–17.7 K in their last year,
never relaxed (as the 160,000-cell world), seeds 2 and 5 falling by about
0.92 a year (1.9 × 10⁻³ and 0.41 K after 100 years); the others settle in
23 to 99 years (seed 1 in 46; seeds 4, 9, 12 and 14 relaxed). Without the
overturning all 16 settle in 18–22 years (`scan/noek10k`).

#### B. Where the changes lie, and the mode

The 160,000-cell world on 40,000 cells, years 10 to 60: 70–84 % of the
year's squared change (area-weighted, every month and cell; 77 % on
average) lies in the open ocean within 10° of the equator, 11 % of the
sphere, half of whose cells change by more than 1 K a year; 8–16 % in the
open ocean at 10–30°, 3–10 % over land, 1–6 % at the coasts, 0.2–2 % in the
frozen seas (on 160,000 cells, years 5 to 9: 40–80 %). From one year to the
next equatorial anomalies of the sea surface of up to ±9 K and 3,000–5,000
km trade places along the equator of the ocean between the two eastern
continents (60° E–180°), with changes of the annual zonal wind of −2.6 to
+4.3 m/s over them (`maps/e40kf160k/diff_sst_21_20.png`,
`diff_ue_21_20.png`, `y21_dmax.png`).
The residual's cosine with the year before's stays at 0.14–0.58 (so M4-20's
test, a growth with a reversal, never fires), no mode of one ratio. The
upwelling is in the equatorial band: 241 Sv within 2.5° of the equator and
319 Sv within 5° in year 100 (40,000-cell world: 109 Sv within 5°).

The coupling (`PROTO_FREEZE_FROM=10`, the drive of year 10 kept for the
later years; `logs/f160_frz_*.log`):

- the whole circulation held: the sea surface settles (its change
  1.5 × 10⁻⁵ K in year 29), so the sea surface under fixed winds is
  stable;
- the circulation's thermal anomaly held (its temperatures; the zonal fit
  and the thermal equator free): the loop settles in 24 years, never
  relaxed;
- the zonal fit held (the anomaly free): still not periodic (6.4–10.9 K
  for 40 years).

So the unstable feedback is that of the thermal anomaly: a warm (cold)
equatorial anomaly makes a low (high) whose winds, down the pressure
gradient near the equator, weaken (strengthen) the easterly stress and the
equatorial Ekman divergence that cool it, the Bjerknes feedback (J.
Bjerknes 1969, "Atmospheric teleconnections from the equatorial Pacific",
Mon. Wea. Rev. 97, 163–172) of the sea-surface temperature mode of an ocean
whose currents and winds follow its temperatures at once (J. D. Neelin
1991, "The slow sea surface temperature mode and the fast-wave limit:
analytic theory for tropical interannual oscillations and experiments in a
hybrid coupled model", J. Atmos. Sci. 48, 584–606), which with the annual
cycle becomes chaotic in intermediate coupled models (F.-F. Jin, J. D.
Neelin & M. Ghil 1994, "El Niño on the devil's staircase: annual
subharmonic steps to chaos", Science 264, 70–72; E. Tziperman, L. Stone,
M. A. Cane & H. Jarosh 1994, "El Niño chaos: overlapping of resonances
between the seasonal cycle and the Pacific ocean–atmosphere oscillator",
Science 264, 72–74). The deep water plays no part: Earth's coldest water
lies under ice, so `T_d = T_fz` in every year of every run.

**`A` and `D`.** With M4-37's (the stage's 203.4 W/m² and 0.561
W m⁻² K⁻¹, a stronger diffusion) the 160,000-cell world's loop is not
chaotic but slow (6.2 × 10⁻³ K after 100 years, on 40,000 cells;
`logs/f160_a37.log`), and Earth's 10,000- and 40,000-cell worlds settle in
19 and 23 years, never relaxed (M4-36's and M4-45's numbers;
`logs/e10k_stage.log`, `logs/e40k_stage.log`).

#### C. The remedies: the loop accelerated

The periodic state exists on these worlds, and Anderson's acceleration of
M4-44, which acts once the loop is relaxed, finds it. Two triggers, with
the overturning only:

- **T1, from year 3** (`PROTO_RELAX_FROM=3`): the loop relaxed, so
  accelerated, from its third year whatever its residuals.
- **T2, a stall** (`PROTO_STALL=3,0.5`): the loop relaxed, so accelerated,
  from the year after the first year `y` whose largest residual `R_y`
  exceeds half that of three years before, `R_y > ½ R_{y−3}` (a loop
  falling by less than `2^{−1/3}` ≈ 0.79 a year, or not at all), besides
  M4-20's oscillation.

| | `main` | T1 | T2 |
| --- | --- | --- | --- |
| Earth, 10,000 cells, seed 1 | 46 years | 25 | 22 (relaxed from 12) |
| Earth, 10,000 cells, seeds 1–16 | 8 not periodic | all, 23–30 years | all, 22–30 years |
| Earth, 40,000 cells, seed 1 | 56 | 30 | 28 (from 11) |
| Earth, 80,000 cells, seed 1 | 35 (relaxed from 29) | | 28 (from 12) |
| Earth, 160,000 cells, seed 1 | not periodic | | 39 (from 7) |
| Earth, 650,000 cells, seed 1 | (about 6–7 h for 100 years) | | running (`logs/e650k_st35.log`) |
| the 160,000-cell world on 40,000 cells | not periodic | 33 | 35 (from 7) |
| bounds planets, M4-40's `A`, `D`, seeds 1–3 | 135, 135, 135 (1,591, 1,458, 1,433 years) | 135, 135, 135 (1,602, 1,532, 1,506) | 135, 135, 135 (1,414, 1,408, 1,397) |
| bounds planets, the stage's `A`, `D`, seeds 1–3 | 135, 135, 135 (1,558, 1,425, 1,415) | 135, 135, 135 (1,563, 1,498, 1,469) | 135, 135, 135 (1,424, 1,374, 1,359) |

(`scan/r3_*`, `scan/st35_*`, `logs/*_r3.log`, `logs/*_st35.log`; every
value finite, no panic.) Each accelerated Earth reaches the state of its
unaccelerated loop where that settles: on 40,000 cells 288.030 K,
`P₂` −27.984 K, the worst band 4.70 K, the large ocean's equator 5.44 and
6.33 K colder than its 5–10° N and S, 1.90, 1.86, 1.73 PW at 10–20° N and
2.01–2.15 PW at 10–20° S, 109.2 Sv within 5°, with T1 and T2 as without
them to every digit printed; on 10,000 and 80,000 cells the same (80,000:
relaxed from year 29 without T2). The two triggers reach the same periodic
state of the 160,000-cell world on 40,000 cells to every digit printed.
Earth on 160,000 cells with T2 (39 years, 1,539 s with other runs on the
machine, at most 1.66 GB resident; `logs/e160k_st35.log`): 287.859 K,
`P₂` −20.584 K, its large ocean (120–165° E) at 13.15 °C on the equator,
10.35 and 12.33 K below its 5–10° N and S, the ocean carrying 4.28, 4.16
and 3.87 PW northwards at 10, 15 and 20° N and 2.47–3.16 PW southwards at
10–20° S, 340 Sv within 5° of the equator: M4-36's criteria (2 K, 1.3 PW)
hold, by far. Its maps (`maps/e160k_st35/final_sst.png`, `final_up.png`,
viewed): a smooth climate, a cold tongue along the equator of the oceans
west of the easternmost continent and of the ocean between the two eastern
ones, the warmest water in two bands at about 10–25° N and S; the
upwelling a narrow, continuous line on the equator (above 300 m/yr), weak
rising at 45–60°, no speckle.

T1 changes every loop with the overturning: on the bounds planets 90–96 of
the 135 a seed take longer (most a year or two), corner 113 at seed 1 up
to 71 years (28 before), corner 48 34 instead of 71. T2 leaves 116–124 of
the 135 bit for bit (the loops that never stall), its slowest corner 113
at seed 2 in 74 years (30 before), corner 48 in 31–33 instead of 71–79;
Earth's 1,000-cell loop of M4-45's test (seed 3, the stage's `A` and `D`,
0xA5FF_2ECE_66BE_596B) and Earth's 10,000- and 40,000-cell loops with the
stage's `A` and `D` (19 and 23 years) do not stall, so they are the same
bit for bit (40,000 cells: 23 years, the large ocean's equator 4.27 and
5.02 K below its 5–10° N and S, 1.74, 1.72, 1.58 PW at 10–20° N: M4-36's
numbers); Earth at seed 2 on 1,000 cells with the stage's `A` and `D`
stalls in year 14 near its tolerance and takes 17 years instead of 16.
With M4-40's `A` and `D` every Earth world on 10,000 cells and more stalls
(in years 5 to 13) and is accelerated.

**The accelerated state is the periodic state, also where it is unstable.**
On the chaotic worlds the periodic state that the acceleration finds is
not the attractor of the loop's own years, but it lies near their mean:
on the 160,000-cell world on 40,000 cells (`proto_mean`, the chaotic
loop's annual means of years 41 to 100 against the periodic state of
T2) the mean is 0.15 K warmer over the ocean, 0.56 K apart RMS (0.97 K
within 10° of the equator, at most 5.0 K, where the years vary by 3.6 K
RMS, 8.2 K at most; 0.43 K elsewhere, where they vary by 0.68 K), its
cold tongue broader and less deep: the large ocean's equator at 14.49 °C,
8.18 and 9.58 K below its 5–10° N and S, against 13.87 °C, 9.75 and
11.46 K (`maps/f160_mean/mean_less_periodic.png`, `interannual_sd.png`).
The design asks for the periodic state (計算の流れ:
"年ごとの差が十分小さくなるまで"), the climatology of a year that repeats, which the moisture's Newton–Krylov step finds the same
way (M4-23); the loop's own years would be one realisation of its
interannual variability.

**The overturning's strength on other worlds** (outside this ticket's
scope; a follow-up). The periodic states of the 10,000-cell worlds carry
1.4–4.2 PW northwards at 10–20° N (observed 1.5–2) with 82–234 Sv within
5° of the equator; seed 1, the calibration world, at the low end (1.42–1.52
PW, 82 Sv); the 160,000-cell world 3.9–4.3 PW on its own grid (above),
3.8–4.1 PW on 40,000 cells, its large ocean's equator at 13.2 and 13.9 °C,
its `P₂` coefficient −20.6 and −20.9 K. M4-49 fits `A` and `D` on seed 1
(40,000 cells) only.

### The question to the owner

The finding moves the ticket: the loops that do not settle are those of
worlds (geographies) with an unstable equatorial coupling, on any grid, not
a property of fine grids; on 10,000 cells half of the Earth worlds of
seeds 1 to 16 do not settle. A remedy in the overturning's transport on
fine grids (the ticket's first example) would not reach them, and the
drive's smoothing (its second) is the circulation's, which the model
without the overturning shares. Options (the recommended first):

1. **T2, the stall**: with the overturning the loop is relaxed, so
   accelerated, once its largest residual has not halved in three years
   (`R_y > ½ R_{y−3}`), besides M4-20's oscillation; the criteria below,
   which add Earth's worlds of seeds 1 to 16 on 10,000 cells; a new draft
   ticket M4-50 for the overturning's strength on other worlds (depends on
   M4-49). As a side effect Earth's loop on 10,000 and 40,000 cells takes
   22 and 28 years instead of 46 and 56, which is M4-47's goal (within 30
   years); M4-47 stays as it is and M4-49 measures it again.
2. **T1, from year 3**: as 1 with the loop accelerated from its third year
   whatever its residuals: simpler, every loop with the overturning
   changes, the bounds planets take 0.3–5 % more years in all.
3. **Keep looking for a physical remedy first** (a weaker feedback of the
   thermal anomaly with the overturning, for example its smoothing or the
   Ekman friction), in this ticket, before any change to the loop.
4. Something else.

### The owner's decision (2026-11-30)

**Option 1**, T2 (the stall), and with it the plan below, its acceptance
criteria (Earth's worlds of seeds 1 to 16 on 10,000 cells added) and the
new draft M4-50 (the Ekman overturning's strength on generated worlds;
depends on M4-49), listed after M4-47 in `docs/tickets/README.md`. M4-47
stays as it is; M4-49 measures Earth's loop again.

### The plan (option 1)

**The loop** (`coupling.rs`):

```rust
/// The years over which the coupled loop with the Ekman overturning must
/// halve its largest residual not to stall: 3 (ticket M4-48).
pub(crate) const STALL_YEARS: usize = 3;

/// The fraction of its largest residual of `STALL_YEARS` years before above
/// which the loop stalls: 1/2.
pub(crate) const STALL_FRACTION: f64 = 0.5;

/// Whether the loop stalls in its last year: the largest residuals
/// `residuals_k` of its years from the second, oldest first; the last above
/// `STALL_FRACTION` times the one `STALL_YEARS` before; false with fewer.
pub(crate) fn stalls(residuals_k: &[f64]) -> bool;
```

- In `coupled_run`, with the overturning (`stabilised` and
  `ekman_overturning`) and a relaxation below 1: the largest residual of
  every year from the second is kept (`STALL_YEARS + 1` of them), and a
  year that is not relaxed and not finishing (the final extrapolation)
  and stalls makes the next year relaxed (`relaxed_from_year`), as M4-20's
  oscillation does; the relaxed loop with the overturning is accelerated
  (M4-44). Without the overturning nothing changes (the trigger is not
  evaluated).
- Documentation: `coupling` "Relaxation" (the stall: why, the rule, what it
  does), "Convergence" (the refinement's findings above, the scans),
  `Coupled::relaxed_from_year`, `Control::stabilised`; `sea_surface`
  "Limitations" (Earth's loop on other worlds, replacing the 160,000-cell
  sentence) and "The Ekman overturning"'s first paragraph;
  `docs/design-ja.md` 計算の流れ (the overturning's paragraph: the finding
  and the acceleration of a stalled loop); `CHANGELOG.md` (Changed; not
  world-breaking: the stage does not take the overturning).

**Tests** (reference values: hand calculations; the scans' numbers from
the prototype, then from the branch's probe):

- `coupling` tests: `a_loop_stalls_when_its_residual_does_not_halve` (by
  hand: residuals halving or faster in three years do not stall, falling by
  0.8 a year, flat or growing do; fewer than four do not; the comparison
  strict); release: `earth_worlds_settle_with_the_overturning` (Earth's
  world of seed 3 on 10,000 cells with the overturning and M4-40's `A` and
  `D`: settles within `MAX_YEARS`, accelerated, every value finite; on
  `main` not periodic after 100 years, 12.3 K; the prototype 27 years); in
  debug builds its first five years finite.
- The tests whose loops run with the overturning measured again (M4-36's
  Earth on 40,000 cells, M4-44's and M4-45's planets, Earth's 1,000-cell
  hash): unchanged where the loop does not stall (the prototype: Earth's
  1,000-cell and 40,000-cell loops with the stage's `A` and `D`); where a
  test's scenario no longer shows (a loop that settled unrelaxed now
  accelerated), moved to a planet or seed where it does, checked by its
  mutant.

**Scans** (the branch's probe, `git archive` of the branch with the
prototype's probe): the bounds planets at seeds 1 to 3 with both pairs of
`A` and `D`; Earth's worlds of seeds 1 to 16 on 10,000 cells; Earth (seed
1) on 40,000, 160,000 and once 650,000 cells, with M4-36's criteria on
40,000 and 160,000; the bounds planets without the overturning bit for bit
(state hashes against `main`).

**Follow-up** (in the refine commit, the owner's decision): M4-50, the
Ekman overturning's strength on generated worlds (draft; depends on
M4-49), listed after M4-49 in `docs/tickets/README.md`.

## Acceptance criteria

- [x] Earth's coupled loop with the overturning (seed 1, M4-40's `A` and
      `D`) settles on 10,000, 40,000 and 160,000 cells within `MAX_YEARS`,
      and on 650,000 cells once (measured), every value finite (the years
      and the state recorded in the Result).
- [x] Earth's worlds of seeds 1 to 16 on 10,000 cells settle with the
      overturning (a scan recorded in the Result; the committed release
      test on seed 3).
- [x] Every planet of the bounds tests settles at seeds 1 to 3 with the
      overturning, with M4-40's and with the stage's `A` and `D` (scans
      recorded in the Result).
- [x] With the remedy, Earth's coupled state with the overturning still
      meets M4-36's criteria on 40,000 and 160,000 cells: the large ocean's
      equator at least 2 K colder than its 5–10° N and S, the ocean's
      northward transport at least 1.3 PW at 10°, 15° and 20° N and as large
      southwards at 10–20° S (M4-43's implementation on 40,000 cells: 5.44
      and 6.33 K, 1.73–1.90 and 2.01–2.15 PW).
- [x] Without the overturning nothing changes: every golden value, and the
      bounds planets' loops bit for bit (a scan).
- [x] The stall's hand test passes; the tests whose loops run with the
      overturning pass, each moved scenario checked by its mutant.
- [x] `docs/design-ja.md` (計算の流れ) and the modules' documentation
      record the finding and the stall; M4-50 exists as a draft depending
      on M4-49.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim overturning
```

The prototype's and the branch's logs, scans and maps in `out/M4-48/`.

## Result

What was done:
- The stall (`coupling.rs`): `STALL_YEARS` (3), `STALL_FRACTION` (1/2)
  and `stalls` (the last of the largest residuals of the years from the
  second above `STALL_FRACTION` times the one `STALL_YEARS` before); in
  `coupled_run`, with the overturning (`stabilised` and
  `ekman_overturning`), a relaxation below 1 and no year settled yet, the
  largest residual of each year from the second is kept (the last four)
  and a year that is not relaxed and stalls makes the next year relaxed,
  and so accelerated (M4-44), as M4-20's oscillation does. Without the
  overturning the trigger is not evaluated.
- Documentation: `coupling` ("Relaxation": the stall, the finding and the
  mode, the periodic state of a chaotic loop, what it leaves unchanged and
  the transport of M4-44; "Convergence": the finding and the scans;
  `Coupled::relaxed_from_year`, `Control::stabilised`); `sea_surface` ("The
  Ekman overturning"'s first paragraph, "Limitations": Earth's loop on other
  worlds, the overturning's strength there, M4-50); `docs/design-ja.md`
  (計算の流れ: the finding, the feedback, the stall, the results, M4-50);
  `CHANGELOG.md` (Changed; not world-breaking).
- Tests (`coupling/tests.rs`): `a_loop_stalls_when_its_residual_does_not_halve`
  (by hand) and `a_stalled_earth_loop_is_accelerated` (release: Earth's
  world of seed 3 on 10,000 cells with the overturning settles within 30
  years, accelerated; 20 years from year 10), both failing on the
  tests-first commit's stub (the second at 60 years, never relaxed);
  `overturning_run_on` (a grid and a relaxation of one's choice);
  `the_hot_water_worlds_settle_with_their_deep_water` and
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point` measured
  again (below).
- M4-50 (draft, the owner's decision): the Ekman overturning's strength on
  generated worlds, depending on M4-49, listed after M4-47.

Deviations from the plan:
- **A loop that has settled once does not stall.** The branch's first
  version kept the residual of every year from the second, so a year after
  the final extrapolation could be compared with the years before it:
  Earth's 1,000-cell loop of M4-45's test (seed 3, the stage's `A` and `D`)
  stalled in its last year and its hash changed (relaxed from year 18,
  0x528E_6754_99AA_4ED5). Its residuals after the final extrapolation are
  no longer compared (no year settled yet, `settled`), as they are not for
  the oscillation; the prototype skipped only the year of the final
  extrapolation. Three loops of the bounds scans differ from the
  prototype's for it (corner 64 at seed 1 with both pairs of `A` and `D`,
  corner 49 at seed 3 with the stage's: stalled after their final
  extrapolation there, never relaxed on the branch, as on `main`, in the
  same years); every other state of the scans is the prototype's bit for
  bit.
- **The committed Earth test uses the stage's `A` and `D`** (203.4 W/m²,
  0.561 W m⁻² K⁻¹), the only pair `coupled_run` takes until M4-49: with
  them Earth's world of seed 3 on 10,000 cells is slow, not chaotic (60
  years without the stall, never relaxed; 20 with it), so the test checks
  a slow loop accelerated; the chaotic worlds of M4-40's fit are the scans'
  (criteria 1 and 2). Its name is `a_stalled_earth_loop_is_accelerated`.
- **M4-44's hot water worlds** (`the_hot_water_worlds_settle_with_their_deep_water`)
  ran every planet on M4-44's Ekman transport (`r_E` on every grid,
  `ekman_layer_spacings` 0, not the model's since M4-45) with the
  relaxation: there, with the stall, corner 115 at seed 3 no longer settles
  (11.4 K after 100 years, accelerated from year 6; 66 years before),
  corners 120 and orbit 0 at seed 2 are now accelerated (24 and 30 years;
  41 and 39 before, never relaxed). The test now runs corners 48, 50,
  112–115, 120 and 122 at seed 3 on the model's transport (32, 33, 47, 27,
  31, 31, 22 and 16 years; 76, 34, 47, 27, 31, 29, 25 and 49 before; with
  `stabilised` off, its mutant, all but corner 50 not periodic after 100
  years) and the deep water alone on M4-44's transport with `β` = 1 (no
  relaxation, so no stall): corner 120 in 41 years and orbit 0 at seed 2 in
  39, their loops of `main` bit for bit (with the deep water at `T_fz`, its
  mutant, corner 120 does not settle, 150 K, and orbit 0's deep water is no
  longer `T_c`). The regression on M4-44's transport is recorded in
  `coupling` "Relaxation".
- **No debug run of the Earth test.** The plan asked for the first five
  years of `a_stalled_earth_loop_is_accelerated` in debug builds; its loop
  stalls only in year 9, so five years would check nothing that the hand
  test and the release test do not, at about a minute of the debug suite:
  it returns at once in debug builds.
- **A test of the guard** (the review's R1-4): `the_stall_needs_the_overturning`
  (release) runs corner 88 at seed 1 without the overturning (46 years,
  never relaxed, `main`'s state 0x3116_1D75_71D2_C44E); with the stall
  evaluated without the overturning (the guard removed, a mutant) it stalls
  in year 11 and, relaxed but not accelerated, takes 99 years, and the test
  fails.
- **Earth's 1,000-cell loop on M4-44's transport** (the second part of
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point`, release)
  stalls in year 18, its residual rising to 1.68 × 10⁻³ K against
  3.08 × 10⁻³ K three years before, and settles in the same 20 years: the
  test keeps M4-44's hash (0xEB12_E423_6CE8_DC2B) on the loop with `β` = 1
  and checks the relaxed loop settled at `T_fz`. Its first part (the
  friction of the grid, 0xA5FF_2ECE_66BE_596B) is unchanged.

Evidence (release, this machine; the prototype `out/M4-48/proto/` and the
branch's probe `out/M4-48/branch/` (`sync.sh`: `git archive` of the branch
with the prototype's probe and its hooks but the stall's; `bin/b2`, copied
to `proto/bin/b2` for the scan scripts), logs in `out/M4-48/proto/logs/br_*`,
scans in `out/M4-48/proto/scan/br*`):

1. Criterion 1. Earth (seed 1, M4-40's `A` and `D`, the overturning) on the
   branch: 10,000 cells 22 years (relaxed from 12), 40,000 cells 28 (11),
   80,000 cells 28 (12), 160,000 cells 39 (7; 1,617 s with other runs on
   the machine); every state the prototype's bit for bit (state hashes:
   40,000 cells 0xded1b27bd64cf4c8, 80,000 0xfbffc3fcd28b436c, 160,000
   0xcd5b638298bd3a27); 650,000 cells by the prototype: 34 years,
   accelerated from year 8, 3 h 11 min with other runs on the machine,
   0xa01291b97f1704af, at most 6.77 GB resident in the probe, which builds
   a second model for the heat transport; 288.349 K, the large ocean's
   equator 13.25 °C, 2.78–3.20 PW northwards. The branch gives the same
   loop bit for bit: its stall is the prototype's rule, which differs only
   once a year has settled (above), and this loop stalls in year 7, before
   any; the branch's own run on 650,000 cells gave the prototype's first
   two years (143.0 and 195.1 Sv) and was stopped in its third, after 1 h
   30 min with other heavy runs on the machine (`logs/br_e650k.log`).
   Every value finite.
2. Criterion 2. `scan/br10k`: the 16 worlds of seeds 1 to 16 on 10,000
   cells settle in 22 to 30 years (22, 28, 27, 23, 28, 30, 27, 30, 23, 30,
   24, 25, 27, 28, 27 and 27), each accelerated from year 6 to 14, the
   prototype's states bit for bit (on `main` 8 of them not periodic after
   100 years: seeds 2, 3, 5, 6, 8, 10, 15 and 16). With the stage's `A` and
   `D` (`scan/br_stage10k`) in 19 to 30 years (19 to 60 on `main`), seeds
   1, 2, 4, 10, 11, 12, 13 and 16 unchanged bit for bit (10 and 16 relaxed
   by their oscillation from year 4, as on `main`).
   `a_stalled_earth_loop_is_accelerated`: 20 years, relaxed from 10, `T_d`
   = `T_fz`.
3. Criterion 3. `scan/br_fit`, `scan/br_stage` (`full.sh b2 br`): 135 of
   135 settle at each of seeds 1 to 3 with M4-40's and with the stage's
   `A` and `D`, every value finite, no panic, in 1,414, 1,408 and 1,397 and
   1,424, 1,374 and 1,359 years summed (`main`: 1,591, 1,458, 1,433 and
   1,558, 1,425, 1,415); 117, 119, 124 and 117, 122, 120 of the 135 the
   same bit for bit as `main`; the slowest corner 113 at seed 2 with M4-40's
   (74 years, 30 on `main`), corner 48 in 31–33 years (71–79).
4. Criterion 4. 40,000 cells: the large ocean's equator 5.44 and 6.33 K
   below its 5–10° N and S, 1.90, 1.86, 1.73 PW at 10, 15, 20° N and 2.01,
   2.14, 2.15 PW southwards (`main`'s state to every digit printed);
   160,000 cells: 10.35 and 12.33 K, 4.28, 4.16, 3.87 and 2.47, 2.91,
   3.16 PW (bounds 2 K and 1.3 PW). With the stage's `A` and `D` Earth's
   40,000-cell loop does not stall (23 years, `main`'s state bit for bit,
   0x26c934c28bef2fd2), so M4-36's tests pass unchanged.
5. Criterion 5. `scan/brnoek_stage` (the overturning off, the stage's `A`
   and `D`): 135 of 135 at seeds 1 to 3 in 1,479, 1,239 and 1,492 years,
   every state bit for bit M4-45's `br1_noekman_stage` and
   `base_noekman_stage`; every golden value passes unchanged (`mise run
   ci`).
6. Criterion 6. `a_loop_stalls_when_its_residual_does_not_halve` and
   `a_stalled_earth_loop_is_accelerated` pass (both failed on the stub of
   9a34acd); the release suite of kuniumi-sim on the implementation found
   the two tests above (`out/M4-48/branch/rel1.log`: 718 passed, 2 failed),
   both measured again and their scenarios checked by their mutants (the
   deviations above).
7. Criterion 7. `docs/design-ja.md` (計算の流れ), `coupling`, `sea_surface`,
   `CHANGELOG.md`; `docs/tickets/M4-50-overturning-strength-other-worlds.md`
   (draft, depends on M4-49) and its row in `docs/tickets/README.md`.
8. Criterion 8. `mise run ci` passes on the branch after the first
   review's fixes (24 min 52 s, `out/M4-48/ci4.log`): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,447 tests summed
   over debug and release (kuniumi-sim 727 in debug, 663 s, and 721 in
   release, 337 s; `main` 2,441), 0 failed, MSRV 1.85.0, cargo-deny
   (advisories, bans, licences and sources ok); before them the same with
   2,445 tests (`ci3.log`, 31 min 52 s). Its first two runs stopped on
   clippy (an exact float comparison in the stall's test; `ci1.log`) and
   rustdoc (the module documentation linking the crate's items;
   `ci2.log`), both fixed.

Maps (viewed; the prototype, whose states the branch reproduces): see the
refinement above (`maps/e40kf160k/`, `maps/f160_mean/`,
`maps/e160k_st35/`).

Review: 2 rounds, both approved. Round 1 (the reviewer re-ran `mise run
ci`, rebuilt the branch with the probe and reproduced Earth on 10,000 and
40,000 cells and seed 3, recomputed the scans from their raw lines, viewed
the maps and checked mutants of the hand test, of the `settled` and `β`
guards and of the overturning's guard): four minor findings and a nit, all
fixed or recorded: R1-1 (the 650,000-cell evidence was a placeholder: the
prototype's run with the argument why the branch's is the same loop),
R1-2 (the stall stops for good once a year has settled and, unlike the
oscillation's test, compares across ordinary extrapolations: the
documentation and the comment said otherwise), R1-3 (the plan's debug run
of the Earth test: recorded as a deviation), R1-4 (no test of the guard
without the overturning, whose mutant passed every test:
`the_stall_needs_the_overturning`, which that mutant fails), R1-5 (the
residual's range and the sentence on the undamped coupling). Round 2 (its
own `mise run ci`, the mutant of the guard against the new test, the
650,000-cell trace): every round-1 finding resolved, one nit left open:
R2-1 (no test covers the `stabilised` half of the guard; a mutant that
evaluates the stall with `stabilised` off passes every test; the stage
always runs `stabilised`, so only the tests' reproductions of M4-42's loop
could drift), optional, not fixed.

Follow-ups: M4-50 (draft; the Ekman overturning's strength on generated
worlds; depends on M4-49). M4-47 stays as it is: with the stall Earth's
loop takes 22 and 28 years on 10,000 and 40,000 cells (its goal: 30), for
M4-49 to measure again.
