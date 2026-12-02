# M4-47 The slow mode of Earth's coupled loop with the Ekman overturning

- Status: done
- Milestone: M4
- Depends on: M4-49, M4-52
- Crates: kuniumi-sim (stages/climate: coupling and its tests)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

Earth's coupled loop with the Ekman overturning settles in about as many
years as it did without it, so that the Climate stage costs about what it
did before it took the overturning (ticket M4-49).

## Scope

Found in M4-43's refinement (the owner's decision, 2026-11-30; M4-43's
"The refinement" gives the prototype's numbers): with the overturning in
the stage, Earth's coupled loop, never relaxed, takes 56 years on 40,000
cells and 46 on 10,000 (19 and 16 without the overturning, ticket M4-38),
its slowest mode falling by about 0.87 a year (from 10⁻³ K to 10⁻⁵ K in 32
years on 40,000 cells, against 6 without it), so the stage takes about
2.5–3 times as long; M4-43's implementation, which M4-49 takes, raised
the tests' bounds to 70 years.

In (as drafted):
- Why the mode is slow (the deep ocean's heat returned by area, the
  upwelling's feedback on the circulation, the frozen seas' partial
  years).
- An acceleration of the loop that is never relaxed: for example
  Anderson's acceleration of M4-44 from the start, or an extrapolation of
  its slow mode as the extrapolation of the year's change of M4-29; its
  fixed points the loop's, Earth's state within the loop's tolerance of
  M4-49's, every planet of the bounds tests still settling at seeds 1 to 3.
- The bounds of M4-49 (Earth's loop within 70 years) brought back towards
  those before it, where they hold.

Out:
- Earth's loop on finer grids, which does not settle (M4-48).
- The hot water worlds on finer grids (M4-46).
- The warm pool (M4-41).

## Implementation notes

### The refinement (2026-12-02): the goal is met on `main`

Since this ticket was drafted, three tickets changed Earth's loop:

- **M4-48's stall** (the owner's option T2, 2026-11-30): with the
  overturning the loop is relaxed, and accelerated by Anderson's
  acceleration of M4-44, from the year after its largest residual has not
  halved in three years (`R_y > ½ R_{y−3}`). M4-48 recorded that, as a side
  effect, Earth's loop takes 22 and 28 years instead of 46 and 56 on
  10,000 and 40,000 cells, "which is M4-47's goal"; the owner kept M4-47
  as it was, for M4-49 to measure again.
- **M4-49** (the overturning in the stage) measured it: 28 years on
  40,000 cells (relaxed from year 11) and 22 on 10,000 (from year 12);
  without the stall 56 and 46, never relaxed, to the same state to every
  digit printed; the loop run on to 10⁻⁵ K 3.98 × 10⁻⁴ K and
  3.65 × 10⁻⁴ K away. It raised `earth_reaches_its_coupled_periodic_state`
  from 25 to 35 years (the owner's decision) and kept
  `earth_s_coupled_loop_on_the_mixed_layer`'s 40; its Result left to the
  owner "whether M4-47 stays, changes or closes".
- **M4-52** (the equatorial easterly and the thermocline in the stage, `A`,
  `D` and `U_g` fitted again): 25 years on 40,000 cells (relaxed from year
  20) and 20 on 10,000 (from year 14); without the stall (M4-52's mutant
  `MUT_NO_STALL`) 32 years never relaxed on 40,000 cells, and 26 on
  10,000, relaxed from year 21 by its oscillation. M4-46, the last commit,
  changes no world.

**Measured again on `main` at 1259afb** (release, this machine; a
temporary test, not committed; `out/M4-47/probe1.log`):

- `earth_reaches_its_coupled_periodic_state`, `earth_s_loop_is_accelerated_from_its_stall`
  and `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
  pass (393 s): Earth's loop settles in 25 years on 40,000 cells,
  relaxed from year 20 (last change 4.07 × 10⁻⁴ K), and in 20 on 10,000,
  from year 14; the 40,000-cell loop run on to 10⁻⁵ K takes 38 years,
  relaxed from year 20, the stage's state 3.75 × 10⁻⁴ K from it, the air
  6.4 × 10⁻⁵ K: M4-52's numbers.
- The 10,000-cell loop run on to 10⁻⁵ K: 29 years, relaxed from year 14
  as the stage's, the stage's state 3.80 × 10⁻⁴ K from it, the air
  9.1 × 10⁻⁵ K (bound 10⁻³ K; M4-49's models 31 years, 3.65 × 10⁻⁴ K).

So the first acceptance criterion as drafted (within 30 years on 10,000
and 40,000 cells, within 10⁻³ K of the loop run on to 10⁻⁵ K, the
calibration within its targets: M4-52's `earth_is_calibrated_with_its_coupled_climate`
288.023 K, `P₂` −27.984 K, the worst band 4.45 K, 1.0966 m/yr,
23.75 kg/m²) already holds on `main`, without a change to the loop.

The second as drafted (every planet of the bounds tests settles at seeds
1 to 3) does not hold on `main` since M4-52, for reasons outside this
ticket: corner 112 at seed 1 (0.561 K in its 100th year) and corner 123 at
seed 2 (0.083 K) are chaotic under the equatorial easterly (M4-52's scan;
follow-up M4-53, after this ticket in the order). At seed 3, the bounds
tests' seed, every planet settles.

**The slow mode.** In M4-43's trace of the loop without the stall
(`out/M4-43/branch/logs/trace_earth40k.txt`, 40,000 cells, M4-43's `A`
and `D`) the overturning's upwelling stops changing by year 14 (181.9 Sv)
and the deep water stays at the freezing point (271.350 K) throughout,
while the largest residual falls by about 0.85 a year from year 14 to 56,
in steps of three years (the extrapolation of the year's change of M4-29
and its two years' wait). So on Earth the slow mode is neither the deep
water nor the upwelling's volume: it is in the sea-surface temperatures
and the circulation made from them (the Bjerknes feedback that M4-48's
"The stall" describes), which the stall's acceleration takes.

### Options (the recommended first)

1. **Close the ticket with measurements and the bounds brought back** (no
   change to the loop; World-breaking: no): the ticket's goal is recorded
   as met by M4-48's stall, measured on `main`; the slow mode explained
   from traces (below); `earth_reaches_its_coupled_periodic_state`'s bound
   brought back from 35 to 30 years (the goal; measured 25 and 20) and
   checked on both the 10,000- and the 40,000-cell runs in release;
   `earth_s_coupled_loop_on_the_mixed_layer` keeps 40 (its bound before
   M4-43); the second criterion narrowed to "no world changes" (the bounds
   planets as M4-52 left them; M4-53 has the two chaotic corners).
2. **Close the ticket without changing anything but the ticket**: its
   status `done` and its Result recording that M4-48's stall met the goal,
   with the measurements above; the bounds stay 35 and 40.
3. **Keep the drafted scope**: accelerate Earth's loop further than the
   stall does (for example Anderson's acceleration from year 3, M4-48's
   option T1, or an extrapolation of the slow mode), World-breaking:
   every loop with the overturning changes (M4-48 measured T1: the bounds
   planets take 0.3–5 % more years in all), the golden values recorded
   again, the bounds planets scanned again.
4. Something else.

### The plan (option 1)

1. **Measurements** (a scratch probe `out/M4-47/branch/`, M4-52's
   `sync.sh` and `hooks.py` on this branch: `PROTO_TRACE` for each year's
   change and largest residual, `MUT_NO_STALL` for the loop without the
   stall): Earth's loop of seed 1 on 10,000 and 40,000 cells with and
   without the stall, each year's change and residual; the factor of the
   slow mode (the ratio of the largest residuals three years apart) before
   and after the stall; whether the deep water and the upwelling's volume
   still settle early (as in M4-43's trace) on M4-52's models.
2. **Tests** (`coupling/tests.rs`):
   - `earth_reaches_its_coupled_periodic_state`: within 30 years (35 →
     30; the goal of this ticket, the owner's rule of M4-43: what it
     measures, with a margin), on `earth_coupled_10k()` and
     `earth_coupled_reference()` (both computed by
     `earth_s_loop_is_accelerated_from_its_stall` in release builds), the
     measured years in its comment;
   - `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`: the
     10,000-cell numbers of `main` in its comment (the probe above; no new
     run in the test);
   - `earth_s_coupled_loop_on_the_mixed_layer`: unchanged (40 years).
3. **Documents**: `coupling`'s "The stall" and "Convergence" (the slow
   mode's cause and factor, the bound); `docs/design-ja.md` 計算の流れ only
   if the slow mode's account changes what it says; no `CHANGELOG.md`
   entry (no behaviour changes; no world changes).
4. **Evidence**: every golden value unchanged (the suites), the Earth
   tests in release on both grids, `mise run ci`.

The acceptance criteria below are those of option 1.

### The question to the owner (2026-12-02)

Which option for M4-47: its goal (Earth's loop within 30 years on 10,000
and 40,000 cells) is already met on `main` by M4-48's stall (25 and 20
years), and its second criterion as drafted fails on `main` for M4-53's
reasons.

### The owner's decision (2026-12-02)

**Option 1** ("測って上限を戻して閉じる", the recommended option), and with
it the plan above: the loop unchanged (World-breaking: no);
`earth_reaches_its_coupled_periodic_state` brought back from 35 to 30
years and checked on both the 10,000- and the 40,000-cell runs; the loop
traced with and without the stall, the slow mode's cause and factor
recorded in `coupling`'s documentation and the Result; the second
criterion narrowed to "no world changes" (every golden value unchanged).

## Acceptance criteria

- [x] Earth's coupled loop with the overturning settles within 30 years on
      10,000 and 40,000 cells (seed 1, release;
      `earth_reaches_its_coupled_periodic_state` with the bound 30 on both
      runs), relaxed only by its stall from the years `main` has (14 and
      20; `earth_s_loop_is_accelerated_from_its_stall`), within 10⁻³ K of
      the loop run on to 10⁻⁵ K on both grids (the test on 40,000 cells,
      the probe on 10,000), its calibration within its targets
      (`earth_is_calibrated_with_its_coupled_climate` unchanged).
- [x] The slow mode explained in the Result and in `coupling`'s
      documentation from the probe's traces with and without the stall
      (the residuals' factor; the deep water and the upwelling).
- [x] No world changes: every golden value unchanged, the bounds tests at
      seed 3 passing in release and debug builds (the bounds planets at
      seeds 1 to 3 as M4-52's scan left them).
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

What was done (option 1, the owner's decision; no change to the loop):
- `earth_reaches_its_coupled_periodic_state` within 30 years (35 before,
  M4-49), on both the 40,000-cell reference run and the 10,000-cell run in
  release builds (in debug builds both are the 10,000-cell run); the
  10,000-cell loop run on to 10⁻⁵ K recorded in
  `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`'s comment.
- The slow mode measured with a scratch probe (`out/M4-47/branch/`:
  `sync.sh` builds `git archive` of the branch with `extra/proto_slow.rs`
  and the hooks of `hooks.py`, `MUT_NO_STALL`, `PROTO_TRACE` (each year's
  change, residual, its shape, the upwelling, the deep water, the
  extrapolations), `PROTO_FREEZE_DRIVE` (the drive held from a year on)
  and `PROTO_DUMP` (the annual-mean residual of four years); `run.sh`,
  `factors.py`; logs in `logs/`, maps in `out/M4-47/maps/`) and documented
  in `coupling` ("Relaxation", after "The stall"; a pointer in
  "Convergence"), the design document's 計算の流れ and `CHANGELOG.md`
  (Changed).

Deviations from the plan:
- `CHANGELOG.md` has an entry (Changed) although the plan said none: the
  test bound and the documented slow mode follow M4-49's entry, which
  records the bound raised to 35 years. No behaviour or world changes.
- The design document's 計算の流れ takes the slow mode's account (one
  paragraph's sentences after M4-52's Earth loop), since it now says why
  Earth's loop stalls; the plan left it open.
- Only `earth_reaches_its_coupled_periodic_state`'s bound moves, as the
  owner decided: M4-52's `earth_has_a_warm_pool` (thermocline tests),
  which runs the same 40,000-cell loop, keeps its 35 years, and
  `earth_s_coupled_loop_on_the_mixed_layer` its 40 (the plan); stated in
  `CHANGELOG.md` since the review (R1-2).

Evidence (release, this machine, unless said):

1. Criterion 1 (Earth's loop within 30 years on both grids).
   `earth_reaches_its_coupled_periodic_state` on the branch
   (`out/M4-47/branch/logs/base_periodic.log`): 40,000 cells 25 years,
   last change 4.07 × 10⁻⁴ K, relaxed from year 20; 10,000 cells 20 years,
   5.14 × 10⁻⁴ K, relaxed from year 14 (bound 30). Against the mutant
   without the stall (`MUT_NO_STALL`, `logs/mut_nostall_periodic.log`) it
   fails: "40000 cells: 32 years". `earth_s_loop_is_accelerated_from_its_stall`
   (first relaxed years 14 and 20) and `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
   pass (`out/M4-47/probe1.log` on `main`, and the suites below): the
   40,000-cell loop run on to 10⁻⁵ K in 38 years, relaxed from year 20,
   3.75 × 10⁻⁴ K away, the air 6.4 × 10⁻⁵ K; the 10,000-cell one (the
   temporary probe test of the refinement) 29 years, relaxed from year 14,
   3.80 × 10⁻⁴ K away, the air 9.1 × 10⁻⁵ K (bound 10⁻³ K). The
   calibration (`earth_is_calibrated_with_its_coupled_climate`, unchanged
   code) as M4-52 measured it: 288.023 K, `P₂` −27.984 K, the worst band
   4.45 K, 1.0966 m/yr, 23.75 kg/m².
2. Criterion 2 (the slow mode). The probe's traces (`logs/*.log`; the
   probe reproduces the stage's loop: 25 years, 4.0727 × 10⁻⁴ K, relaxed
   from year 20, `A_stage40k.log`, as the test; without the stall 32 years
   never relaxed, `B2_nostall40k.log`, as M4-52's mutant):
   - Without the stall and the relaxation (40,000 cells `MUT_NO_STALL`,
     never relaxed; 10,000 cells `PROTO_BETA=1`), run on to 10⁻⁵ K
     (`H_nostall40k_tol5_x.log`, 48 years; `I_beta1_10k_tol5_x.log`, 43):
     the largest residual falls by 0.753 a year over years 12–46 on 40,000
     cells and 0.737 over 12–42 on 10,000 (the rms 0.752 and 0.733); the
     year's change from 10⁻³ K (years 31 and 27) to 10⁻⁵ K (47 and 42) in
     16 and 15 years (M4-43's implementation: 32 years, about 0.87; M4-38
     without the overturning: 6, about 0.46). No extrapolation of the
     year's change in either loop.
   - Its shape: 57–79 % of the residual's area-weighted square within 15°
     of the equator, at most 5 % (40,000 cells) and 12 % (10,000) poleward
     of 60°, its largest value within 3.4° of the equator, at 80–128° E on
     40,000 cells and 111–140° E on 10,000; the cosine of the residuals of
     two years running −0.21 to 0.47 (mean 0.16 and 0.15). The maps of the
     annual-mean residual in years 24–27 (`out/M4-47/maps/40000_nostall_y24.png`
     to `_y27.png`, ±3.5 × 10⁻³ K; `10000_beta1_y24.png` to `_y27.png`,
     ±1.3 × 10⁻³ K; viewed): on 40,000 cells a warm anomaly centred on the
     equator at about 80° E and a cold one at about 137° E in year 24, the
     cold one at about 112° E in year 25, 87° E in year 26 and fading near
     60° E in year 27, while a warm one rises at about 145° E in year 26
     and lies at about 119° E in year 27: anomalies about 55–60° apart
     drifting westwards by about 25° a year along the equator of the large
     ocean, each a few thousand kilometres wide, nothing elsewhere; on
     10,000 cells the same in the ocean between the continent's coast at
     about 95° E and the island at about 150° E (a cold anomaly at about
     125° E, then 108° E, a warm one rising at 145° E and lying at 130° E
     a year later: about 15–17° a year).
   - The deep water is 271.350 K (the freezing point) in every year of
     every run; the upwelling's volume 185.0–185.3 Sv on 40,000 cells from
     year 10 and 165.4–165.7 Sv on 10,000 from year 8.
   - With the drive held at year 12's (`PROTO_FREEZE_DRIVE=12`,
     `PROTO_BETA=1`; `J_freeze12_40k_x.log`, `K_freeze12_10k_x.log`): the
     year's change falls below 10⁻³ K in year 16 on 10,000 cells (by 0.2
     to 0.4 a year) and in year 21 on 40,000 (by 0.3 to 0.65, then the
     extrapolation of the year's change after year 19, 5.0 × 10⁻⁵ K in
     year 21).
   - The stall: the largest residual falls by 0.54 to 1.04 in single years
     from year 10 on 40,000 cells (0.43 to 1.23 on 10,000) and by 0.31 to
     0.57 in three years from year 12 (0.23 to 0.63); the stage's loop
     stalls in year 19 on 40,000 cells (0.504 of year 16's, after 0.18 to
     0.49) and year 13 on 10,000 (0.588, after 0.09 to 0.43), and is
     accelerated from the next year.
   So the slow mode is the circulation's answer to the equatorial
   sea-surface temperatures (the Bjerknes feedback of `coupling`'s "The
   stall"), a westward-drifting equatorial anomaly decaying by about 0.75
   a year, which the extrapolation of M4-29 cannot take (its changes do
   not keep their direction) and Anderson's acceleration from the stall
   does; not the deep water, the upwelling's volume or the frozen seas'
   partial years (the drafted candidates). Written in `coupling`
   ("Relaxation", the paragraph after "The stall") and 計算の流れ.
3. Criterion 3 (no world changes). Only a test's bound and comment and
   documentation change; every golden value passes unchanged in the
   suites (below), and the bounds tests at seed 3 pass in release and
   debug with every list empty. The bounds planets at seeds 1 to 3 are
   M4-52's (corner 112 at seed 1 and corner 123 at seed 2 not periodic
   after 100 years; M4-53).
4. Criterion 4. `mise run ci` passes on the branch (`out/M4-47/ci1.log`,
   started at 0d0f1da, 36 min 19 s; the comments and the Result edited
   while it ran): fmt, clippy `-D warnings`, rustdoc, the browser build's
   lints, 2,479 tests summed over debug and release (kuniumi-sim 743 in
   debug, 955 s, and 737 in release, 534 s), 0 failed, MSRV 1.85.0,
   cargo-deny (advisories, bans, licences and sources ok). After the
   review's fixes (documentation and comments only) again at fde193b
   (`out/M4-47/ci2.log`, 32 min 35 s): 2,479 tests (kuniumi-sim 743 in
   debug, 831 s, and 737 in release, 455 s), 0 failed, MSRV 1.85.0,
   cargo-deny ok.

Review: round 1 (APPROVE; the reviewer re-ran `mise run ci` on e824164,
34 min 17 s, the Earth tests in release on a copy of the branch, the
10,000-cell loop to 10⁻⁵ K (29 years, 3.7953 × 10⁻⁴ K), the mutant
without the stall (`earth_reaches_its_coupled_periodic_state` fails at
32 years on 40,000 cells, and `earth_s_loop_is_accelerated_from_its_stall`
fails on 10,000 cells, so debug builds catch it too), recomputed every
factor from the probe's logs and viewed the eight maps): no blocker or
major; R1-1 (minor) `docs/tickets/README.md`'s row still listed only
M4-49 as the dependency: "M4-49, M4-52"; R1-2 (minor) the changelog
said "the tests' bound" while `earth_has_a_warm_pool` keeps 35 on the
same loop: the entry names `earth_reaches_its_coupled_periodic_state`
and says the warm pool's test keeps 35 (the owner decided that one bound;
noted in the deviations); R1-3 (nit) the 10,000-cell factor of the
largest residual is 0.737, so 0.74 (the documentation and the design
document said 0.73, the rms); R1-4 (nit) "almost orthogonal" for cosines
up to 0.47: "far from parallel (cosine −0.21 to 0.47, about 0.15 on
average)"; R1-5 (nit) the frozen drive holds the thermocline too, the
10,000-cell factors under it 0.17 to 0.4, the upwelling constant from
about year 10 (40,000 cells) and 8 (10,000): all fixed in the
documentation and the design document.

Follow-ups: none.
