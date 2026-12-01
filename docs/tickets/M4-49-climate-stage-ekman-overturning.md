# M4-49 The Climate stage with the Ekman overturning

- Status: done
- Milestone: M4
- Depends on: M4-48
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, the stage's documentation, test_worlds and the tests of sea_surface, sea_surface/overturning, sea_surface/two_layer, coupling, moisture and the stage; the bounds tests' documentation in lib.rs), kuniumi-cli (tests: golden values, the warnings test's planet)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08, D-22

## Goal

The Climate stage runs the sea surface with the Ekman overturning of M4-36,
stabilised by M4-42, M4-44, M4-45 and M4-48, so that generated worlds have
its tropical ocean heat transport and cold equatorial band, with `A` and
`D` fitted again on its coupled state.

## Scope

M4-43's scope before the owner split it (2026-11-30; M4-43's "The owner's
decision on the mechanics"): M4-43 implemented it on a branch and found
Earth's coupled loop not periodic on 160,000 cells; the owner held the
integration until M4-48 makes that loop settle, and M4-43 landed as the
record of its findings. This ticket takes the overturning into the stage.

In: M4-43's "Scope" before the split (its implementation notes, "The plan
of the implementation (now M4-49's)", and its criteria before the split),
with the owner's decisions recorded in M4-43:
- the five bounds raised to what they measure, with a margin (Earth's loop
  within 70 years in both tests; the loop to 10⁻⁵ K relaxed only in the
  year it settles; the sea surface with the energy balance's winds within
  1 K of the mean, 4 K of `P₂` and 8 K in every band, debug 3 K and 1 K of
  the energy balance alone; the slow sea surfaces within 50 years; M4-44's
  hot water worlds within 95 years), and the frozen sub-step's precision
  bound 3 × 10⁻⁶ K; measured again on M4-48's loop (below, "The
  refinement"), with the changes the plan proposes;
- the stage's timing on 10,000, 40,000 and 160,000 cells, Earth's loop now
  settling on 160,000 (M4-48).

Out:
- The warm pool (M4-41), the hot water worlds on finer grids (M4-46), the
  slow mode of Earth's loop (M4-47), the overturning's strength on other
  worlds (M4-50).

## Implementation notes

**The implementation exists.** M4-43's branch at f092514 was kept as the
local branch `ticket/M4-49-climate-stage-ekman-overturning`: the
parameters (`earth()` with the overturning, `single_layer()` without it,
`A` = 203.0 W/m² and `D⊕` = 0.400 W m⁻² K⁻¹), the tests (`coastal()` and
its shared runs, the merges, the owner's bounds, the scenario tests moved
and each checked by its mutant), the golden values recorded on M4-45's
model, the documents (`sea_surface`, `coupling`, `climate.rs`, `lib.rs`,
`docs/design-ja.md`, `CHANGELOG.md`). The branch's references to "ticket
M4-43" as the ticket in which the Climate stage takes the overturning
become M4-49, M4-43 staying only where its findings are cited.

### The refinement (2026-12-01): the branch on M4-48

**The rebase.** The branch's seven implementation commits (0257078 to
9cf04ad) were rebased onto `main` at c6ce2c1 (M4-48); its four record
commits (M4-43's refinement, decision, finding and the owner's decisions,
all on `main` in M4-43's record) were dropped. The conflicts were all in
tests and documents that M4-48 had changed: `main`'s versions of
`the_hot_water_worlds_settle_with_their_deep_water` and
`earth_s_loop_with_the_overturning_keeps_the_freezing_point` (restructured
by M4-48) were kept, and the documents of both sides joined, to be
written again with the numbers below. The code is M4-43's: the parameters
above, nothing else.

**Measured on the rebased branch** (release, this machine; the scratch
probe `out/M4-49/branch/` (`sync.sh`: `git archive` of the branch with
M4-43's probes `proto_fit`, `proto_loop`, `proto_stage`, `proto_fixed`,
the renderer and the memory probe, the hook `PROTO_MAIN` for `main`'s sea
surface and env-controlled mutants, `hooks.py`); logs in `logs/`, scans in
`scan/`):

- **The fit holds, to every digit printed.** M4-48's stall makes Earth's
  loop stall and accelerates it (as M4-48 found with M4-40's `A` and `D`),
  and the accelerated loop reaches the state of M4-43's implementation:
  `earth_is_calibrated_with_its_coupled_climate` 288.030 K, `P₂`
  −27.984 K, the worst band 4.70 K, 1.0604 m/yr, 24.92 kg/m² (targets
  288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²); the
  frozen ocean north of 70° N 35.47 K, −34.93 °C, +0.53 °C; the fronts
  and M4-36's criteria as M4-43 measured them (the large ocean's equator
  24.29 °C, 5.44 and 6.33 K below its 5–10° N and S; 1.90, 1.86, 1.73 PW
  at 10, 15, 20° N and 2.15, 2.14, 2.01 PW southwards at 10–20° S;
  with the energy balance's winds 1.02, 1.25, 1.16 PW). No refit.
- **Earth's loop is faster, and accelerated.** 28 years on 40,000 cells,
  relaxed (so accelerated) from year 11; 22 on 10,000, from year 12
  (M4-43's implementation: 56 and 46, never relaxed). Its relaxation is
  the stall's: with the stall removed (a mutant, `MUT_NO_STALL`) the same
  loops take 56 and 46 years, never relaxed, to the same state to every
  digit printed (`logs/nostall_e40k.log`, `nostall_e10k.log`). The loop run on to 10⁻⁵ K
  (`proto_fixed`, the test's loop): 44 years, relaxed from year
  11 as the stage's, the stage's state 3.98 × 10⁻⁴ K from it, the air
  5.6 × 10⁻⁵ K (bound 10⁻³ K; M4-43's implementation 88 years, relaxed in
  its last, 5.9 × 10⁻⁴ K). On 10,000 cells 31
  years, relaxed from year 12, 3.65 × 10⁻⁴ K, the air 8.2 × 10⁻⁵ K (M4-43's
  70 years, never relaxed, 7.0 × 10⁻⁴ K).
- **The bounds planets through the stage** (`proto_stage`, the 135 planets
  at seeds 1 to 3, `scan/bounds.all`): all 405 settle every model, no
  warning, no panic, every value finite; the coupled loops in 1,414, 1,408
  and 1,397 years summed (M4-48's scan `br_fit` at these `A` and `D`, the
  same sums; M4-43's implementation 1,591, 1,458 and 1,433), the slowest
  corner 113 at seed 2 (74 years); every moisture within 7 years; Earth on
  1,000 cells 16, 17 and 18 years.
- **The CLI's warnings planet** (corner 48 at obliquity 0° at seed 7) now
  settles (45 years). The scan of M4-38's 864 planets (`scan/warn.all`):
  37 warn (41 on M4-43's implementation). (Corrected in the review, R1-1;
  the refinement first counted only four coupled loops.) 34 coupled loops
  are not periodic after 100 years: 30 of corner 16 (no water), 2 of
  corner 48 at obliquity 45° at seeds 4 (e = 0.0167; 0.029 K in its last
  year) and 6 (e = 0.3; 1.8 × 10⁻³ K), and 2 of orbit 0 at obliquity 0°
  (Earth under 2,500 W/m² with 8-hour days and 0.1 bar) at seeds 4
  (e = 0.0167; 4.41 K) and 6 (e = 0.6; 1.3 × 10⁻² K); corner 16's energy
  balance does not settle in 25 runs (3 of them with the coupled loop
  settled), and 8 of corner 16's warnings are of its coupled loop alone,
  the largest at 60°, e = 0.3, seed 5 (4.85 K).
- **The suites.** Release (`logs/rel1.log`): 710 passed, 9 failed. Debug
  (`logs/dbg1.log`): 720 passed, 5 failed (the 10,000-cell Earth the same
  state as M4-43's implementation: 288.074 K, −26.269 K, 0.893 m/yr; its
  equator 18.38 °C, 4.77 and 7.93 K colder; 1.49, 1.52, 1.42 PW). The
  failures:
  1. Golden values whose loop now stalls: the coupled mixed layer (10,000
     cells, 22 years), the stage's 30 fields (and the CLI's 30 climate
     fields, by the same loop). The sea surface's, the moisture's, the
     relaxed loop's (corner 121, 22 years from year 8) and the hottest
     orbit's (24 years from year 12) pass as M4-43 recorded them.
  2. "Never relaxed": `earth_s_loop_is_never_relaxed` and
     `earth_s_coupled_loop_on_the_mixed_layer` (Earth relaxed from years
     11 and 12, its stall), `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`
     (the loop to 10⁻⁵ K relaxed from year 11 of 44), and
     `a_frozen_thick_planet_settles_with_the_partial_years` (corner 96 at
     seed 3 in 16 years, relaxed from year 6 by its stall; without the
     stall 18 years, never relaxed; without the partial years 32, the
     scenario still showing against its bound of 20).
  3. M4-48's tests that took `earth()` as the stage's sea surface:
     `the_stall_needs_the_overturning` (corner 88 at seed 1 "without the
     overturning" now has it; with `coastal()` and these `A` and `D` it
     settles in 28 years, never relaxed, and with the stall evaluated
     without the overturning, the guard's mutant, it stalls and takes 48
     years, relaxed from year 15: the scenario still shows),
     `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (at these
     `A` and `D` Earth's 1,000-cell loop with the friction of the grid is
     M4-43's, 0xBD08_53F9_C7E5_6CC6, 18 years; without the friction it no
     longer stalls: 27 years, never relaxed, 0x94B4_21C6_50AB_244A, the
     same with `β` = 1), and `the_hot_water_worlds_settle_with_their_deep_water`
     (the eight planets on the model's transport settle in 33, 33, 38, 27,
     35, 35, 22 and 16 years, within its 70; with the deep water alone,
     `β` = 1 on M4-44's transport, corner 120 at seed 3 takes 95 years and
     orbit 0 at seed 2 32, never relaxed, its deep water at 647.096 K).
- **The scenario tests against their mutants** (`logs/m1_*.log`): every one
  of the 11 of M4-43's list fails against its mutant on the rebased branch
  (the digest pause on corner 22, the kept settled year on corner 70, the
  partial years on corner 96, the swing on corner 48 at 0°, the cell's
  drift on corner 112, the air temperature's drive on corners 112 and 114,
  the circulation's bound on the hottest orbit, the solves solved again on
  corner 120 at seed 2, the coarse levels' fallback on corner 120 at seed
  1, the deep water and the acceleration on corner 48, the friction of the
  grid on corner 112 at seed 1), and M4-48's
  `a_stalled_earth_loop_is_accelerated` (Earth's world of seed 3 on 10,000
  cells: 27 years, relaxed from year 6; without the stall not periodic
  after 100 years, 12.3 K).

**M4-47.** Its goal (Earth's loop within 30 years on 10,000 and 40,000
cells) is met by M4-48's stall (22 and 28 years); whether it stays, changes
or closes is the owner's to decide after this ticket (it depends on M4-49).

### The plan (M4-43's "plan of the implementation", with these changes)

1. **Parameters**: unchanged (M4-43's).
2. **The bounds on Earth's loop**, by the owner's rule of M4-43 (each bound
   raised to what it measures, with a margin) applied to M4-48's loop:
   `earth_reaches_its_coupled_periodic_state` 25 → 35 years (measured 28
   and 22; the only one that must be raised); `earth_s_coupled_loop_on_the_mixed_layer`
   keeps its 40 years (measured 28 and 22). (M4-43's 70 years were 56
   and 46 with a margin.)
3. **"Never relaxed" becomes "relaxed only by its stall"**: Earth's loop
   never oscillates; with the overturning it stalls and is accelerated
   from the year after (M4-48). `earth_s_loop_is_never_relaxed` becomes
   `earth_s_loop_is_accelerated_from_its_stall` (the first relaxed year
   exact, 11 on 40,000 cells and 12 on 10,000; without the stall, its
   mutant, never relaxed, 56 and 46 years); the mixed layer's Earth test
   the same; the loop to 10⁻⁵ K relaxed from the same year as the stage's
   loop (it is the same loop until it settles), its distance bound
   10⁻³ K kept; corner 96's partial-years test within 20 years, relaxed
   only by its stall (its first relaxed year exact), the partial years'
   scenario checked by their mutant (32 years).
4. **M4-48's tests on the stage's model**: `the_stall_needs_the_overturning`
   on `coastal()` (corner 88 at seed 1; its hash recorded again, checked
   against `main`'s code with these `A` and `D` and against the guard's
   mutant); `earth_s_loop_with_the_overturning_keeps_the_freezing_point`
   with the hashes at these `A` and `D` (the loop without the friction no
   longer stalls: the relaxed and the `β` = 1 loops the same, 27 years);
   `the_hot_water_worlds_settle_with_their_deep_water` with M4-48's bound
   of 70 years (the planets on the model's transport within 38), the deep
   water alone on orbit 0 at seed 2 (32 years; corner 120 at seed 3,
   95 years, recorded in the comment), so the 95 years M4-43's owner
   accepted for the old structure of the test are not needed;
   `a_stalled_earth_loop_is_accelerated` on the stage's `A` and `D`, now
   M4-40's (27 years, chaotic without the stall).
5. **The CLI's warnings test** on orbit 0 at obliquity 0° at seed 4 (the
   planet file: Earth's with 2,500 W/m², 8-hour days and 0.1 bar; its loop,
   relaxed from year 4, changes by 4.41 K in its 100th year), the larger of
   the scan's two coupled-loop warnings of orbit 0, a hot water world with
   the overturning.
6. **Unchanged from M4-43's plan**: the bounds of the sea surface alone
   (`earth_stays_calibrated`: 1 K, 4 K, 8 K; debug 3 K and 1 K) and of the
   slow sea surfaces (50 years), which M4-48 does not touch (measured
   287.499 K, −31.512 K, 7.26 K; 41 years); `FROZEN_STEP_BOUND_K`
   3 × 10⁻⁶ K; the scenario tests' planets of M4-43; the merges.
7. **Golden values** (world-breaking) recorded again after the tests pass
   and the maps are viewed: the coupled mixed layer, the stage's 30 fields,
   the CLI's 30 climate fields; the others as M4-43 recorded them.
8. **Documents**: M4-43's list, with M4-48's stall in the stage's loop
   (`coupling` "Relaxation", "Convergence", "Cost"; `sea_surface` "The
   Ekman overturning", "Limitations"; `climate.rs`; `lib.rs`; the design
   document's 計算の流れ and 較正; `CHANGELOG.md`).
9. **Maps, timing, memory**: as M4-43's plan (step 5), into `out/M4-49/`:
   the maps against `main`; the stage's time on 10,000, 40,000 and 160,000
   cells against `main`, one run at a time; the memory at 650,000 cells.

### The question to the owner (2026-12-01)

The plan above, in particular step 2 (the bounds on Earth's loop: 25 → 35
years and 40 kept, instead of M4-43's 70 in both) and step 3 (the Earth
tests' "never relaxed" replaced by "relaxed only by its stall", a
consequence of M4-48's decision).

### The owner's decision (2026-12-01)

**The plan as written** (the recommended option: "計画どおり承認"): (a)
`earth_reaches_its_coupled_periodic_state` within 35 years,
`earth_s_coupled_loop_on_the_mixed_layer` within its 40; (b) "never
relaxed" replaced by "relaxed only by its stall", the first relaxed year
exact and checked by the mutant without the stall; (c) M4-44's hot water
worlds within M4-48's 70 years, the deep water alone on orbit 0 at seed 2;
(d) the CLI's warnings test on orbit 0 at obliquity 0° at seed 4.

## Acceptance criteria

- [x] Earth's coupled state (the stage's loop, 40,000 cells, seed 1,
      release) with `A` = 203.0 W/m², `D⊕` = 0.400 W m⁻² K⁻¹ and `U_g` =
      1.5 m/s meets M4-17's targets: 288.0 ± 0.3 K, `P₂` −28.0 ± 0.5 K,
      every 10° band within 5 K, 1.0 ± 0.1 m/yr, 25 ± 3 kg/m²
      (`earth_is_calibrated_with_its_coupled_climate`); it settles within
      the bounds the owner decides, relaxed only by its stall (without the
      stall never relaxed: a mutant), within 10⁻³ K of the loop run on to
      10⁻⁵ K; M4-12's fronts and the frozen ocean's bounds of M4-37 hold in
      it.
- [x] M4-36's criteria hold in the stage: the large ocean's equator at
      least 2 K colder than its 5–10° N and S, the ocean's northward
      transport at least 1.3 PW at 10°, 15°, 20° N and as large southwards
      at 10–20° S (0.8 PW with the energy balance's winds), on 40,000 cells
      (debug: 10,000 cells, 1.0 and 0.6 PW), against the sea surface
      without the overturning.
- [x] Every planet of the bounds tests (Earth, the 128 corners, the 6 orbit
      planets; 1,000 cells) finite and settled or listed with its warning:
      the bounds tests at seed 3 in release and debug builds, a scan of the
      stage at seeds 1 to 3 recorded in the Result.
- [x] The machinery tests on `coastal()` or `single_layer()`; `earth()`
      has the overturning and `single_layer()` not; the duplicates merged;
      every scenario test checked by its mutant; the bounds that change
      those the owner decided, each with its measured value in its comment;
      the CLI's warnings test on a planet that warns.
- [x] Golden values recorded again after the tests and the maps, the others
      unchanged; the maps in `out/M4-49/` viewed and described; the design
      document's rows 海流 and 海面水温, 計算の流れ and 較正 updated.
- [x] Earth's coupled loop in the stage settles on 160,000 cells (seed 1)
      within `MAX_YEARS`; the stage's timing on 10,000, 40,000 and 160,000
      cells recorded against `main`; the memory at 650,000 cells recorded.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim climate
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli generate
```

The scratch probes, scans, mutants, maps and timing in `out/M4-49/`.

## Result

What was done:
- The implementation of M4-43's branch, rebased onto `main` after M4-48
  (above, "The refinement"): `SeaSurfaceParams::earth()` with
  `ekman_overturning` on (the Climate stage's sea surface: the
  overturning with the deep water, the acceleration, the friction of the
  grid and the stall of M4-44, M4-45 and M4-48); `single_layer()` with it
  off; `EARTH_OLR_AT_FREEZING_W_M2` 203.4 → 203.0 W/m² and
  `EARTH_DIFFUSION_W_M2_K` 0.561 → 0.400 W m⁻² K⁻¹ (M4-40's fit). No other
  code changes: the model and the loop are M4-48's.
- Tests: M4-43's (`coastal()` and its shared runs, the machinery on
  `coastal()`, the merges, the scenario tests moved), and on M4-48's loop
  the plan's changes (the owner's decision): `earth_reaches_its_coupled_periodic_state`
  within 35 years, `earth_s_coupled_loop_on_the_mixed_layer` within its
  40; `earth_s_loop_is_never_relaxed` → `earth_s_loop_is_accelerated_from_its_stall`
  (first relaxed year 12 on 10,000 cells, 11 on 40,000), the mixed layer's
  Earth test and the loop to 10⁻⁵ K relaxed from the stage's year, corner
  96 relaxed from year 6 by its stall; `the_stall_needs_the_overturning`
  on `coastal()` (corner 88 at seed 1, 0xC1C6_E616_5D78_A288);
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (without
  the friction 27 years, never relaxed, the relaxed and the `β` = 1 loops
  the same, 0x94B4_21C6_50AB_244A); `the_hot_water_worlds_settle_with_their_deep_water`
  (70 years; the deep water alone on orbit 0 at seed 2);
  `a_stalled_earth_loop_is_accelerated` on the stage's `A` and `D`; the
  CLI's warnings test on orbit 0 at obliquity 0° at seed 4; the golden
  values.
- Documents: `sea_surface` (the module's first paragraph, "The Ekman
  overturning" and its paragraph on the stage, "Calibration",
  "Limitations", the parameters' and constants' documentation,
  `monthly_sea_surface_temperature`), `coupling` ("The loop",
  "Relaxation", "Convergence", "Cost", `coupled_sea_surface`,
  `coupled_run`), `climate.rs` (the models, the stage, `Climate::sea_surface`,
  "Cost"), `lib.rs` (the bounds' lists, the debug corners), test
  documentation, `docs/design-ja.md` (構成要素 rows 海流 and 海面水温;
  計算の流れ: the deep water, the acceleration, the stage's loop; 較正: the
  fit), `CHANGELOG.md` (Changed, World-breaking).
- M4-51 (draft, the review's findings R1-1 and R2-1): the coupled loops
  newly unsettled off the bounds tests' box (corner 16's by the refit of
  `A` and `D`, three hot water worlds' by the overturning), listed after
  M4-50 in `docs/tickets/README.md`.

Deviations from the plan:
- **The deep water alone on orbit 0 does not show the deep water's
  scenario by itself**: with the deep water held at `T_fz` (a mutant)
  orbit 0 at seed 2 still settles (44 years, `logs/deep_alone.log`); the
  deep water's scenario shows on the eight planets on the model's
  transport, of which corners 112 to 115, 120 and 122 are not periodic
  after 100 years without it (12 to 74 K in their last year,
  `logs/deep_fz_corners.log`) and corners 48 and 50 settle (41 and 43
  years), recorded in the test's comment. Since the review (R1-3) the test
  runs corners 48 and 50 last, so that against that mutant it fails on
  corner 112's loop (100 years, 42.6 K; `logs/m3_MUT_DEEP_FZ_hot.log`; the
  test itself passes, `logs/m3_base_hot.log`).
- **The CLI's warnings planet** is relaxed from year 4 by its oscillation
  (the plan's first draft said "never relaxed"; corrected in the plan
  before the implementation); its warning is that of its coupled loop.
- `earth_s_loop_is_never_relaxed` is renamed
  `earth_s_loop_is_accelerated_from_its_stall`, its first relaxed year
  exact; the stall's guard's test is checked against `main`'s code with
  these `A` and `D` (a scratch build, `out/M4-49/main/`), not only by
  its mutant.

Evidence (release, this machine, unless said; the scratch probe
`out/M4-49/branch/` (`sync.sh`, `hooks.py`: `git archive` of the branch
with M4-43's probes, the renderer, the memory probe, `PROTO_MAIN` and
env-controlled mutants; `bin/b1` for the refinement's tree, `bin/b4` for
the final tests), its logs in `logs/`, scans in `scan/`, maps in
`out/M4-49/maps/`, suites in `out/M4-49/logs/`):

1. Criterion 1 (Earth's fit and loop). `earth_is_calibrated_with_its_coupled_climate`
   (`logs/rel2.log`): 288.030 K, `P₂` −27.984 K, the worst band 4.70 K,
   1.0604 m/yr, 24.92 kg/m² (targets 288.0 ± 0.3 K, −28.0 ± 0.5 K, 5 K,
   1.0 ± 0.1 m/yr, 25 ± 3 kg/m²); debug (10,000 cells, `logs/dbg1.log`)
   288.074 K and −26.269 K against the energy balance's 288.332 K and
   −26.182 K, 0.893 m/yr, 23.4 kg/m². The loop: 28 years on 40,000 cells,
   relaxed (accelerated) from year 11, and 22 on 10,000, from year 12
   (`earth_reaches_its_coupled_periodic_state`: bound 35;
   `earth_s_coupled_loop_on_the_mixed_layer`: bound 40;
   `earth_s_loop_is_accelerated_from_its_stall`); without the stall
   (`MUT_NO_STALL`) 56 and 46 years, never relaxed, the same state to
   every digit printed (`logs/nostall_e40k.log`, `nostall_e10k.log`), and
   `earth_s_loop_is_accelerated_from_its_stall` fails against that
   mutant (10,000 cells: 46 years, never relaxed; `logs/m2_MUT_NO_STALL_earth_s_loop_is_accelerated_from_its_stall.log`). `the_coupled_state_is_within_the_tolerance_of_its_fixed_point`:
   the loop to 10⁻⁵ K takes 44 years, relaxed from year 11 as the stage's,
   the stage's state 3.98 × 10⁻⁴ K from it, the air 5.6 × 10⁻⁵ K (bound
   10⁻³ K), the winds of its air 2.2 × 10⁻⁵ m/s from the returned ones
   (2 × 10⁻³), the currents and the overturning's upwelling made again
   2.6 × 10⁻⁸ and 5.6 × 10⁻⁸ of their largest (10⁻⁵); on 10,000 cells
   31 years, 3.65 × 10⁻⁴ K (`logs/fixed10k.log`). M4-12's fronts:
   −2.20, −3.17, +2.42, +5.62 K (bounds −1.5, −2.5, +1, +1), on 10,000
   cells −2.03, −3.04, +3.09, +8.82 K. `the_frozen_polar_ocean_swings_as_observed`:
   35.47 K, −34.93 °C, +0.53 °C, land 38.73 K, the south 24.82 K; debug
   33.29 K, −33.05 °C, +0.24 °C. On 40,000 cells the stage's annual
   sea-surface temperature lies within 4.9 × 10⁻⁴ K of that of M4-43's
   implementation (the maps' dumps), its winds within 1.6 × 10⁻⁴ m/s.
2. Criterion 2 (M4-36's criteria in the stage).
   `earth_s_equator_is_cold_in_the_coupled_loop`: the large ocean
   55–160° E, its equator 24.29 °C, 5.44 and 6.33 K colder than 5–10° N
   and S (bound 2 K); without the overturning (`coastal()`) 35.35 °C,
   warmer than both; debug 165° E–135° W, 18.38 °C, 4.77 and 7.93 K
   colder. `earth_s_ocean_carries_heat_through_the_tropics`: coupled
   1.90, 1.86, 1.73 PW at 10, 15, 20° N and −2.15, −2.14, −2.01 PW at
   10–20° S (bound 1.3; without 0.19, 0.30, 0.39), with the energy
   balance's winds 1.02, 1.25, 1.16 and −1.04, −1.34, −1.29 (0.8); debug
   coupled 1.49, 1.52, 1.42 and −1.87, −1.89, −1.84 (1.0), the energy
   balance's winds 0.88, 1.09, 1.04 and −1.11, −1.35, −1.34 (0.6); 109.2 Sv
   rise within 5° of the equator on 40,000 cells (`logs/fit40k.log`).
3. Criterion 3 (the bounds planets). The bounds tests (`lib.rs`, seed 3)
   pass in release (`logs/rel2.log`) and debug (`logs/dbg1.log`, CI)
   builds with every list empty. The stage's models of the 135 planets at
   seeds 1 to 3 (`proto_stage`, `scan/bounds.all`): all 405 settle every
   model with no warning, no panic, every value finite, the coupled loops
   in 1,414, 1,408 and 1,397 years summed (M4-48's `br_fit`: the same),
   the slowest corner 113 at seed 2 (74 years), every moisture within 7
   years, Earth in 16, 17 and 18. Off the box (`scan/warn.all`, M4-38's
   864 planets): 37 warn (54 in M4-39's scan,
   `out/M4-39/probe/scan_864/impl/all.txt`): 34 coupled loops are not
   periodic after 100 years (51 in M4-39's), 30 of corner 16 (24), 2 of
   corner 48 at 45° and 2 of orbit 0 at 0° (2); corner 16's energy
   balance does not settle in 25 runs (25). Against M4-39's scan 28 loops
   newly settle (among them all 18 of corner 48's, 16 at 90°, one at 0°
   and one at 60°) and 11 are newly unsettled: 8 of corner 16 and the
   hot water worlds corner 48 at 45° at seeds 4 (e = 0.0167) and 6
   (e = 0.3) and orbit 0 at 0° at seed 4 (e = 0.0167, the CLI's warnings
   planet), the latter three by the overturning: `main`'s code with
   M4-40's `A` and `D` alone settles them in 20, 23 and 67 years
   (`out/M4-49/main/logs/noncorner16_new_ad.log`; the review's finding
   R2-1). Corner 16's coupled loops: 8
   newly unsettled and 2 newly settled against M4-39's scan; with `main`'s
   code and M4-40's `A` and `D` alone (no overturning; `out/M4-49/main/`,
   `logs/corner16_new_ad.log`) 7 of the 8 do not settle either, nor do the
   2: the refit of `A` and `D` unsettles them (the review's finding R1-1,
   follow-up M4-51).
4. Criterion 4 (the tests). `earth()` has the overturning, `single_layer()`
   and `coastal()` not (`the_parameters`, `the_parameters_of_the_mixed_layer`,
   `without_the_option_the_model_is_m4_05_s`); the machinery on
   `coastal()`; the duplicates merged (M4-43's implementation). The bounds,
   each with its measured value in its comment: Earth's loop 28 and 22
   years (35 and 40, the owner's decision); the sea surface alone
   287.499 K, −31.512 K, 7.26 K (1 K, 4 K, 8 K; debug 0.62 K and 2.44 K
   from the energy balance alone, bounds 1 K and 3 K; M4-43's owner);
   the slow sea surfaces 41 years (50); M4-44's hot water worlds 16 to 38
   years and orbit 0 alone 32 (70, M4-48's); `FROZEN_STEP_BOUND_K`
   3 × 10⁻⁶ K (M4-43's owner). Every scenario test fails against its
   mutant (`bin/b4`, `logs/mutants_m2.log`, `logs/m2_*.log`): the kept
   settled year (corner 70 cut at 5 years, unconverged), the digest pause
   (corner 22 relaxed from year 10), the partial years (corner 96 32
   years) and the stall (corner 96 never relaxed, 18 years), the swing
   (corner 48 at 0° with one layer, 57.8 K after 100 years), the cell's
   drift (corner 112, 0.37 K), the air temperature's drive (corner 112,
   2.7 × 10⁻³ K), the circulation's bound (the hottest orbit 43 years under
   10,987 m/s winds), the solves solved again (corner 120 at seed 2 panics
   in the circulation), the coarse levels' fallback (corner 120 at seed 1
   panics in year 3, row 62 at −0.2769), the deep water and the
   acceleration (corner 112, 166 K; corner 48 before the review's
   reordering, 19 K; `logs/m3_MUT_UNSTABLE_hot.log`), the deep water
   (corner 112, 42.6 K; above, deviations), the friction of the grid (corner 112 at seed 1, 0.61 K),
   the stall on Earth's world of seed 3 (`a_stalled_earth_loop_is_accelerated`:
   not periodic after 100 years, 12.3 K, never relaxed), the stall's guard (corner 88 relaxed from year 15, 48
   years; `logs/stall_guard.log`, `main`'s code with these `A` and `D`
   0xC1C6_E616_5D78_A288 as the test's). The relaxed loop (corner 121) is
   checked in its test (without the relaxation 13.2 K after 100 years).
   The CLI's warnings test: orbit 0 at obliquity 0° at seed 4, its loop
   4.41 K in its 100th year (`proto_loop`; the CLI's run in CI).
5. Criterion 5 (golden values, maps, design). Recorded again after the
   tests above passed and the maps were viewed: the coupled mixed layer
   0x54B3_2149_AEFB_0CAF (10,000 cells, 22 years), the stage's 30 fields
   (`temperature_annual` 0xD14C_909B_3147_80BE), the CLI's 30 climate
   fields (`temperature_annual` 0xEDCE_5FD5_00B6_8DC3), each the same in
   debug and release (CI); the sea surface's (0xA37A_311A_A87C_E451, 18
   years), the moisture's (0x02F2_D049_F646_5E7A), the relaxed loop's
   (0xD1BA_1D01_12F2_325A, 22 years) and the hottest orbit's
   (0x7C45_71E4_4FEB_2964, 24 years) as M4-43's implementation recorded
   them, Earth's 1,000-cell hashes 0xBD08_53F9_C7E5_6CC6 and
   0x94B4_21C6_50AB_244A (M4-45's scans at this fit), the stall's guard
   0xC1C6_E616_5D78_A288; every other golden value unchanged. Maps
   (`out/M4-49/maps/`, 40,000 cells, the stage's climate against
   `main`'s, viewed): `sst_annual.png` (268–306 K): a cold band along the
   equator of the large ocean and of the narrow ocean west of it, between
   warm bands at about 5–15° N and S, the polar seas at freezing;
   `sst_less_main.png` (±10 K; −16.3 to +8.0 K): the equator 10–16 K
   colder, the subtropics and the southern ocean 1–3 K warmer;
   `sst_zonal_anomaly.png` (±6 K): cold subtropical west coasts, warm
   western boundary currents, the large ocean's warm equatorial anomaly
   of `main` narrowed to a warm line in its east; `vertical_m_yr.png`
   (±100 m/yr; −801 to +771 m/yr at single cells): upwelling just north
   of the equator over the east of the large ocean and just south of it
   in the west, a line of sinking water between, the coasts by their
   orientation, weak sinking at 20–35° and rising at 45–60°;
   `temperature_annual_less_main.png` (±6 K): the equatorial oceans about
   5 K colder in their 10° bands, the subtropical oceans 1–2 K warmer, the
   land poleward of 50° N 2–4 K colder (band means −2.3, −3.3, −4.0 and
   −4.0 K); `precipitation_annual_less_main.png` (±1 m/yr): the rain leaves
   the equatorial oceans (−2.1 and −2.3 m/yr in their 10° bands) for two
   bands at 10–20° N and S (+1.0 and +1.25 m/yr), a double ITCZ;
   `wind_east_less_main.png` (±3 m/s; −2.0 to +1.9 m/s): more westerly at
   5–10° N and S over the large ocean, more easterly over patches of the
   narrow ocean's equator. The same pictures as M4-43's implementation
   (its maps in `out/M4-43/maps/`). The design document's rows 海流 and
   海面水温, 計算の流れ (the deep water, the acceleration, the stage with
   its stall) and 較正 updated.
6. Criterion 6 (finer grids, timing, memory). The stage's time
   (`logs/timing.log`, release, this machine, one run at a time, the
   branch against `main` (`PROTO_MAIN`, `main`'s sea surface and `A` and
   `D`)): 10,000 cells 40.4 s (22 years) against 28.1 s (16), 40,000
   cells 232.9 s (28) against 165.2 s (19), 160,000 cells 1,455.2 s (39
   years, settled, no warning) against 966.3 s (19): 1.44, 1.41 and 1.51
   times (M4-43's implementation without the stall: 55.4 s, 314.8 s and,
   unsettled, 5,853.8 s). Memory at 650,000 cells (`logs/memory.log`):
   the months' Ekman fluxes 12 × 3,899,988 values, 374.4 MB; building the
   model with the overturning +1.25 GB (peak 2.40 GB with the world and
   its energy balance); the acceleration's history +834.8 MB (8.9 million
   values an iterate), as M4-43's implementation measured.
7. Criterion 7. `mise run ci` passes on the branch at 4994a7e (the code,
   tests and documents after the review's round 2; `out/M4-49/ci3.log`,
   33 min 14 s; before it at 7fcd2d7, `ci2.log`, 32 min 56 s, and at
   094d1a2, `ci1.log`, 33 min 52 s): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, 2,443 tests summed
   over debug and release (kuniumi-sim 725 in debug, 831 s, and 719 in
   release, 485 s; `main` 2,447: the two merged duplicates of M4-36 in
   each build), 0 failed, MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok).

Review: round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci`,
the Earth tests in release, the CLIs of both trees at 40,000 and 160,000
cells, recomputed the scans and the calibration from the CLI's world in
Python, and regenerated the maps, `out/review/M4-49/`): R1-1 (major) the
off-box scan described wrongly in `lib.rs`, `sea_surface`, the CLI's test
and this ticket (34 coupled loops unsettled, not 4; corner 16's 24 → 30
against M4-39's scan, by the refit of `A` and `D`): corrected everywhere,
the regression and its cause stated, follow-up M4-51 drafted; R1-2
(minor) corner 113's description: fixed; R1-3 (nit) the deep water's
mutant failing only on an assertion: corners 48 and 50 run last, the
mutant now fails on corner 112's loop; R1-4 (nit) corner 112's 38 years
against the 40 of `hot_thick_planets_settle_with_the_air_temperature`:
noted in its comment. Round 2 (APPROVE; the reviewer re-ran `mise run
ci` at 5fa852d, recounted the scans, re-ran the deep water's and the
stall's mutants and the hot thick planets, and ran `main`'s code with the
new `A` and `D` on three hot water worlds): every round-1 finding
resolved; R2-1 (minor) the corrected text still read as if corner 48 at
45° had improved from 18 unsettled loops and hid three newly unsettled
hot water worlds (corner 48 at 45° at seeds 4 and 6, orbit 0 at 0° at
seed 4, the CLI's planet), unsettled by the overturning, not the refit:
stated in `lib.rs`, `sea_surface`, the CLI's test, this ticket and
`CHANGELOG.md`, with the 28 newly settled loops, and M4-51 broadened to
them (renamed `M4-51-off-box-coupled-loops.md`); R2-2 (nit) this
paragraph's placeholder: replaced.

Follow-ups: M4-51 (draft; the coupled loops newly unsettled off the
bounds tests' box: 8 of the dry, fast corner 16's, 7 of them by the
refit of `A` and `D`, and 3 of hot water worlds by the overturning, in
M4-38's scan; listed after M4-50). M4-47's goal (Earth's loop within 30 years on 10,000
and 40,000 cells, its criteria) is met by M4-48's stall in the stage (22
and 28 years, 3.65 × 10⁻⁴ and 3.98 × 10⁻⁴ K from the loop run on to
10⁻⁵ K): whether M4-47 stays, changes or closes is the owner's to decide.
M4-41, M4-47 and M4-50 depend on this ticket, and M4-51.
