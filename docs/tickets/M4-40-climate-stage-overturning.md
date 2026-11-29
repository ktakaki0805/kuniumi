# M4-40 The Ekman overturning in the Climate stage: the fit and the bounds planets

- Status: done
- Milestone: M4
- Depends on: M4-36
- Crates: kuniumi-sim (the documentation comments of stages/climate/sea_surface.rs only); documents (tickets M4-40 to M4-43, docs/tickets/README.md, CHANGELOG.md)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: D-20, D-22

## Goal

The measurements of a prototype of the Climate stage with the Ekman
overturning of M4-36 are recorded: the calibration of `A` and `D` on its
coupled state, and the planets of the bounds tests whose coupled loop does
not settle, or panics, with it. The work they call for is in tickets M4-42
(the overturning made to settle on those planets) and M4-43 (the Climate
stage with the overturning, the scope of this ticket before the split).

## Scope

Refined from M4-36's Result and a prototype; the refinement found that the
overturning cannot enter the stage as planned (below, "The finding"), and
the owner decided (2026-11-29, below, "The owner's decisions") to
stabilise it first and to split this ticket.

In:
- The prototype's numbers (`out/M4-40/proto/`, git-ignored): the fit of
  `A` and `D` on the stage's coupled loop with the overturning, the coupled
  loops of the bounds planets at seeds 1 to 3, the panic of corner 120 and
  its cause, the swings of the water worlds, a variant of the upwelled
  water's temperature.
- The follow-ups the owner decided, as drafts in `docs/tickets/README.md`:
  M4-42 (the overturning on the hot, fast water worlds; depends on M4-36)
  and M4-43 (the Climate stage with the overturning and `A` and `D` fitted
  again; depends on M4-42; this ticket's scope before the split, with its
  plan); M4-41 (the warm pool) depends on M4-43 instead of M4-40.
- The documents that name M4-40 as the ticket in which the stage takes the
  overturning name M4-43: `sea_surface`'s module documentation and the
  documentation of `SeaSurfaceParams::ekman_overturning`, and the M4-36
  entry of `CHANGELOG.md`; `sea_surface`'s limitations record the finding.

Out:
- Any change of behaviour: no code, no golden value (not world-breaking).
- M4-42's and M4-43's work.

## Implementation notes

The prototype is a patched copy of `main` at bfcfea0 under the git-ignored
`out/M4-40/proto/` (`prototype.patch`, `README.txt`, the binaries in
`bin/`, the logs in `logs/`, the scans in `scan_bounds/` and the traces in
`traces/`; release, this machine, several runs at a time). Its hooks
(`PROTO_A`, `PROTO_D`, `PROTO_EKMAN`, `PROTO_TRACE`, `PROTO_SOLVES`,
`PROTO_DEEP`) and its probe tests (`proto_fit`, `proto_loop`) are in its
`README.txt`; nothing of it is committed.

### The fit (the Climate stage's coupled loop with the overturning)

The Earth-parameter world of seed 1 on 40,000 cells, the mixed layer,
`U_g` = 1.5 m/s; `A` in W/m², `D⊕` in W m⁻² K⁻¹; M4-17's targets 288.0 ±
0.3 K, `P₂` −28.0 ± 0.5 K, every 10° band within 5 K, 1.0 ± 0.1 m/yr,
25 ± 3 kg/m²:

| `A` | `D⊕` | years | mean | `P₂` | worst band | precipitation | vapour |
| --- | --- | --- | --- | --- | --- | --- | --- |
| 203.4 | 0.561 (now) | 23 | 288.849 K | −22.725 K | 8.23 K | 1.013 m/yr | 24.4 kg/m² |
| 203.0 | 0.42 | 45 | 288.202 | −27.163 | 5.10 | 1.056 | 24.9 |
| 202.8 | 0.40 | 56 | 288.188 | −27.816 | 4.86 | 1.067 | 25.1 |
| **203.0** | **0.40** | **56** | **288.030** | **−27.984** | **4.70** | **1.060** | **24.9** |
| 203.2 | 0.40 | 56 | 287.870 | −28.155 | 4.92 | 1.054 | 24.7 |
| 203.0 | 0.38 | 75 | 287.849 | −28.843 | 5.86 | 1.064 | 25.0 |

Sensitivities: `∂T̄/∂A` −0.80 K per W/m², `∂P₂/∂A` −0.85 K per W/m²,
`∂P₂/∂D` +0.41 K per 0.01, `∂T̄/∂D` +0.09 K per 0.01; the Newton step from
(203.0, 0.40) lands at (203.04, 0.4005), rounded as in M4-05 to M4-37:
**`A` = 203.0 W/m², `D⊕` = 0.400 W m⁻² K⁻¹** (29 % less atmospheric
diffusion than 0.561). The precipitation stays within its target, so `U_g`
stays 1.5 m/s. In that state (never relaxed): the frozen ocean north of
70° N swings by 35.47 K (bound 30–36 K; observed 33–34 K), coldest month
−34.93 °C, warmest +0.53 °C, land 38.73 K, the south 24.82 K; M4-12's
fronts −2.20, −3.17, +2.42 and +5.62 K; the large ocean's equator (55–160°
E) at 24.29 °C, 5.44 and 6.33 K colder than its 5–10° N and S; the ocean's
northward heat transport 1.90, 1.86 and 1.73 PW at 10, 15 and 20° N and
−2.15, −2.14 and −2.01 PW at 10–20° S; 109 Sv upwelling within 5° of the
equator. The loop takes **56 years** (19 on `main` without the
overturning; 346 s on 40,000 cells, six runs at a time, where the loop with
the overturning and M4-37's `A` and `D` took 23 years in 187 s); Earth on
the 1,000 cells of the bounds tests 21, 22 and 27 years at seeds 1 to 3,
never relaxed.

### The finding: the bounds planets with the overturning

The coupled loops of the 135 planets of the bounds tests (Earth, the 128
corners and the 6 orbit planets of `lib.rs`; 1,000 cells, `A` = 203.0,
`D⊕` = 0.400; `scan_bounds/fit_203.0_0.40/`):

| seed | settle | not periodic after 100 years (last change) | panics |
| --- | --- | --- | --- |
| 1 | 124 | corners 48 (27 K), 50 (15 K), 57 (3.0 K), 59 (3.0 K), 112 (112 K), 113 (6.6 × 10⁻³ K), 114 (239 K), 115 (25 K), 121 (1.8 × 10⁻³ K), 122 (92 K) | corner 120 |
| 2 | 124 | corners 48 (13 K), 50 (41 K), 57 (4.5 × 10⁻³ K), 59 (6.2 × 10⁻³ K), 112 (90 K), 113 (42 K), 114 (93 K), 115 (7.0 K), 122 (156 K); orbit 0 (1.2 × 10⁻³ K) | corner 120 |
| 3 | 127 | corners 48 (12 K), 50 (44 K), 112 (157 K), 113 (67 K), 114 (189 K), 115 (39 K), 122 (145 K) | corner 120 |

Without the overturning every one of them settles (`main`: every list of
the bounds tests empty, ticket M4-39; at the fit's `A` and `D` without the
overturning, `PROTO_EKMAN=0`, corner 112 settles at seed 3 in 17 years,
113 in 11 and 120 in 24). All the corners named are water worlds (the most
water) with 8-hour days under 2,500 W/m², at 0.1 bar (48–59) and at 10 bar
(112–123); years summed over the 134 planets that ran to the end (corner
120 panics) 2,595, 2,411 and 2,580 (over the 135 on `main` 1,479, 1,239 and
1,492).

- **The panic.** Corner 120 (1,500 km, the gravity of the smallest bulk
  density, 8-hour days, a 10-year orbit, 2,500 W/m², the most water,
  10 bar) panics at each seed, so the Climate stage, and with it
  `kuniumi generate`, would panic on a planet of the v1 range. At seed 3
  it changes by 90–160 K a year for 25 years (relaxed from year 7); in its
  26th year 25 BiCGSTAB solves of the two layers' sub-steps stop after
  their 20,000 iterations unconverged (relative residuals 2 × 10² to
  6 × 10¹¹), the months span −108,756 to +90,634 K, and the next year's
  circulation panics ("the circulation needs finite positive
  temperatures"). At seeds 1 and 2 it panics in its third year, when a
  coarse level of the multigrid of a sub-step's own matrix
  (`Multigrid::with_prolongators_of`) has a negative diagonal entry ("a
  coarse level of the multigrid needs a finite positive diagonal": row 62
  at −0.277 in a sub-step of the two layers at seed 1, row 59 at −0.272 in
  a frozen sub-step of the partial years at seed 2, after 53 unconverged
  solves that year). Nothing in the sea surface catches an unconverged
  solve; its 76-day sub-steps (a 10-year orbit) and those years'
  transports make the advection dominate the storage, and the coarse
  levels of the aggregates of the symmetric matrix, applied to that
  advection, lose their positive diagonal.
- **The swings.** On these planets the overturning upwells far more than
  on Earth: the annual-mean upwelling summed over the 1,000 cells of
  corner 112 (1,500 km, 10 bar) is 306 to 2,034 Sv from one year to the
  next, of corner 113 (13,000 km, 10 bar) 1,336 to 5,475 Sv, where the
  coastal upwelling of their coastless oceans was 0 (Earth's coupled loop
  on the same 1,000 cells 101.4 and 106.2 Sv at seeds 1 and 3; about
  180 Sv on 40,000 cells). The upwelled water is colder than the surface by `κ (θ − T_fz)`,
  so strong upwelling relaxes the sea towards `T_fz` (the limitation M4-36
  recorded): corner 112's ocean, at 388–404 K without the overturning, has
  its coldest monthly mean at 273–354 K from one year to the next, corner
  113's down to 286 K, and those contrasts drive the circulation's thermal
  highs and lows, which move the upwelling. Most of the loops above change
  by 3 to 239 K in their last year, relaxed from years 4 to 15 (corners 57
  and 59, at about 3 K at seed 1, never relaxed); a few miss the tolerance
  narrowly (corners 113 and 121 at seed 1, 57 and 59 and orbit 0 at seed 2:
  1.2 to 6.6 × 10⁻³ K).
- **A variant** (prototype only, `PROTO_DEEP`): the upwelled water's
  reference the coldest water of the planet, `max(T_fz, coldest monthly
  mean of an ocean cell of the year before)` in place of `T_fz` (on Earth
  `T_fz`, whose polar seas freeze; deep water forms from the coldest
  surface water). At the seeds tried, 1 and 3, it settles corners 120, 121
  and 122 (in 37 to 46 years, no unconverged solve) and brings 112 and 114
  to last changes of 0.2–4.1 K, but 48, 50, 113 and 115 still change by
  5.5–20.9 K in their last year (`traces/*_deep.txt`). Corners 57 and 59
  (13,000 km, 0.1 bar) it leaves bit for bit as they were (the same
  hashes, 2.96 and 3.02 K at seed 1): their seas freeze (coldest monthly
  mean 184.2 K), so the reference stays `T_fz`, and their swings are not
  the hot ocean's `T_sub`. It is a change of M4-05's `κ` law, which the
  owner kept in M4-36 (decision 4).

### The owner's decisions (2026-11-29)

1. **Stabilise first** (option (a) of three: the others were to land the
   stage with the unsettled planets listed and the least that removes the
   panic, with or without the variant above): a new ticket M4-42 (draft,
   depends on M4-36) catches an unconverged sea-surface solve with a
   fallback solver, gives the upwelled water a temperature for planets
   without polar sea ice (the variant above or the thermocline of
   M4-41), and stabilises the coupling of strong upwelling, so that every
   planet of the bounds tests settles with the overturning; `A` and `D` are
   fitted again after it.
2. **The split** (option 1 of three: the others were a `docs:` commit on
   `main` or the owner's own commit of M4-42's ticket): this ticket is
   narrowed to the record of the prototype's findings (documents only, the
   golden values unchanged) and lands; M4-42 and M4-43 (the Climate stage
   with the overturning, `A` and `D` fitted again: this ticket's content
   before the split, depending on M4-42) are added as drafts in its commit,
   and M4-41 depends on M4-43.

### The plan

- This ticket: the numbers above (from the logs, scans and traces of the
  prototype); the tickets M4-42 and M4-43 (from `TEMPLATE.md`; M4-43 takes
  this ticket's scope, acceptance criteria and plan before the split), the
  rows of `docs/tickets/README.md` (M4-40 renamed, M4-42 and M4-43 after
  it, before M4-41) and M4-41's `Depends on:`; in `sea_surface.rs` the three
  places that name M4-40 for the stage's overturning (the module
  documentation's "The Ekman overturning" twice, the field's
  documentation) name M4-43, and "Limitations" gains an item on the water
  worlds of the bounds tests (the swings and the panic, follow-up M4-42);
  the M4-36 entry of `CHANGELOG.md` names M4-43 (no entry of its own: no
  behaviour changes).
- The review re-runs the probes it wants from `out/M4-40/proto/`
  (`fit.sh`, `scan_bounds.sh`, `proto_loop` with `PROTO_TRACE`,
  `PROTO_SOLVES` and `PROTO_DEEP`) and checks the numbers against the logs.

## Acceptance criteria

- [x] The fit recorded (above, "The fit"): the six probes, the
      sensitivities, the Newton step and the rounded `A` = 203.0 W/m² and
      `D⊕` = 0.400 W m⁻² K⁻¹, and the numbers of its state, each as in
      `out/M4-40/proto/logs/fit_*.log`.
- [x] The bounds planets recorded (above, "The finding"): the scans at
      seeds 1 to 3 (the settled counts, the unsettled planets with their
      last changes, the panic, the years summed), corner 120's unconverged
      solves, the upwelling and the cooling of corners 112 and 113, and the
      variant's results, each as in `scan_bounds/fit_203.0_0.40/` and
      `traces/`.
- [x] M4-42 and M4-43 exist as drafts with the dependencies the owner
      decided and are listed in `docs/tickets/README.md` after M4-40 and
      before M4-41, which depends on M4-43; the documents that named M4-40
      for the stage's overturning name M4-43, and `sea_surface`'s
      limitations record the finding.
- [x] No behaviour changes: no code but documentation comments, every
      golden value unchanged.
- [x] `mise run ci` passes.

## Verification

```sh
cd out/M4-40/proto
./fit.sh "$PWD/bin/p6" 203.0 0.40          # logs/fit_203.0_0.40.log, about 6 minutes
RUST_BACKTRACE=1 PROTO_SOLVES=1 PROTO_TRACE=1 PROTO_A=203.0 PROTO_D=0.40 \
  PROBE_PLANET=corner120 PROBE_SEED=3 bin/p6 --exact stages::climate::proto_m4_40::proto_loop --nocapture
JOBS=16 ./scan_bounds.sh "$PWD/bin/p6" check 3 PROTO_A=203.0 PROTO_D=0.40
```

## Result

What was done:
- The prototype's findings recorded above ("The fit", "The finding"),
  from a patched copy of `main` at bfcfea0 under the git-ignored
  `out/M4-40/proto/` (its `README.txt`, `prototype.patch`, binaries,
  logs, scans and traces; nothing of it committed).
- The split the owner decided: this ticket renamed and narrowed; new
  drafts M4-42 (the overturning on the hot, fast water worlds; depends on
  M4-36) and M4-43 (the Climate stage with the overturning, this ticket's
  scope, criteria and plan before the split; depends on M4-42), listed in
  `docs/tickets/README.md` after M4-40 and before M4-41, which depends on
  M4-43.
- `sea_surface.rs` (documentation only): "The Ekman overturning" and the
  field `SeaSurfaceParams::ekman_overturning` name M4-43 (after M4-42) for
  the stage's overturning and quote the fit; "Limitations" gains the
  water worlds of the bounds tests with the option (the swings and the
  panic, follow-up M4-42). `CHANGELOG.md`: M4-36's entry names M4-43 and
  M4-42 (no entry of its own: no behaviour changes).

Deviations from the plan:
- The ticket was refined as the Climate stage with the overturning; the
  refinement's prototype found the unsettled water worlds and the panic,
  and the owner split it (above, "The owner's decisions").
- Corner 120's panic at seeds 1 and 2 (a coarse level of a sub-step's
  multigrid with a negative diagonal) was traced after the question had
  been put (with the unconverged solves of seed 3 alone); M4-42's scope
  names both.

Evidence:

1. Criterion 1 (the fit). `out/M4-40/proto/logs/fit_<A>_<D>.log`
   (`proto_fit`, 40,000 cells, seed 1, six runs at a time): 203.4/0.561 23
   years, 288.849 K, `P₂` −22.725 K, 8.23 K, 1.0134 m/yr, 24.43 kg/m²;
   203.0/0.42 45 years, 288.202, −27.163, 5.10, 1.0563, 24.89; 202.8/0.40
   56, 288.188, −27.816, 4.86, 1.0670, 25.10; 203.0/0.40 56, 288.030,
   −27.984, 4.70, 1.0604, 24.92; 203.2/0.40 56, 287.870, −28.155, 4.92,
   1.0536, 24.73; 203.0/0.38 75, 287.849, −28.843, 5.86, 1.0642, 24.95,
   none relaxed. The sensitivities are the differences of those runs
   (`A` ± 0.2 at 0.40; `D` 0.40 to 0.42 at 203.0) and the Newton step their
   2 × 2 solve for the targets 288.0 K and −28.0 K. The state of 203.0/0.40
   (the same log): the frozen ocean 35.47 K (972 cells), −34.93 °C,
   +0.53 °C, land 38.73 K (237), the south 24.82 K (1,205); the fronts
   −2.20, −3.17, +2.42, +5.62 K; the large ocean (55–160° E) 24.29 °C,
   +5.44 and +6.33 K at 5–10° N and S; the transport −2.01, −2.14, −2.15
   PW at 20, 15, 10° S and +1.90, +1.86, +1.73 PW at 10, 15, 20° N; the
   upwelling 109.2 Sv within 5°, 41.3 at 5–30°, 31.4 poleward; 345.9 s.
2. Criterion 2 (the bounds planets). `scan_bounds/fit_203.0_0.40/s<seed>/`
   (`proto_loop` on each of the 135 planets, `scan_bounds.sh`): seeds 1, 2,
   3 settle 124, 124 and 127 (the summary lines of `scan_bounds.sh`; years
   2,595, 2,411 and 2,580); the unsettled planets and their last changes as
   in the table (the `RESULT` lines); corner 120's file holds the panic at
   each seed. `traces/corner120_s3_solves.txt` (`PROTO_SOLVES`,
   `PROTO_TRACE`): years 1–25 changing by 90–160 K, relaxed from year 7,
   25 unconverged rank-one solves in year 26 (residuals 1.9 × 10² to
   5.8 × 10¹¹), the months −108,756.0 to 90,634.2 K, the circulation's
   panic; `corner120_s1_backtrace.txt` and `corner120_s2_backtrace.txt`
   (`RUST_BACKTRACE=1`): the coarse level's diagonal in year 3 (row 62
   −0.2769 under `with_prolongators_of` in `step_two_layer` at seed 1; row
   59 −0.2723 in `frozen_substep` of `run_partial_years` at seed 2, after
   53 unconverged solves). `traces/corner112_s3_ekman.txt` and
   `_coastal.txt`: 305.7 to 2,033.9 Sv, the coldest month 273.0 to
   353.7 K, against 0 Sv and 388.5–404.4 K settled in 17 years without the
   overturning; `corner113_s3_ekman.txt` 1,335.5 to 5,475.3 Sv, down to
   285.7 K (11 years without); `earth_s1_ekman.txt` and
   `earth_s3_ekman.txt`: Earth's 101.4 and 106.2 Sv on the same 1,000
   cells. The variant, `traces/*_s3_deep.txt` and
   `*_s1_deep.txt` (`PROTO_DEEP`): corners 120 and 122 settle at seed 3 in
   46 and 42 years, 120, 121 and 122 at seed 1 in 40, 44 and 37; 112 and
   114 end at 0.66 and 0.90 K (seed 3), 0.21 and 4.05 K (seed 1); 48, 50,
   113 and 115 at 11.3, 5.5, 17.4 and 20.9 K (seed 3), 48, 50, 113 and 115
   at 5.6, 12.3, 11.3 and 10.2 K (seed 1), 57 and 59 at seed 1 bit for bit
   the runs without it (the same state hashes, 47bdd3af327f1d09 and
   f54ba01fe2fd23d5, their coldest month 184.2 K); no unconverged solve.
3. Criterion 3. `docs/tickets/M4-42-overturning-water-worlds.md` and
   `docs/tickets/M4-43-climate-stage-ekman-overturning.md` (drafts;
   depending on M4-36 and M4-42), their rows in `docs/tickets/README.md`
   after M4-40 and before M4-41, whose `Depends on:` is M4-43; outside the
   done tickets' own history no file names M4-40 as the ticket of the
   stage's overturning (`grep -rn M4-40`: the M4-36 entry of `CHANGELOG.md`
   and `sea_surface.rs` now cite M4-40 for its findings only);
   `sea_surface`'s "Limitations" holds the new item.
4. Criterion 4. `git diff main -- crates`: 30 lines of `sea_surface.rs`,
   every added or removed line a documentation comment (`//!` or `///`);
   every golden value passes unchanged in `mise run ci`.
5. Criterion 5. `mise run ci` passes (23 min 53 s; `out/M4-40/ci2.log`):
   fmt, clippy `-D warnings`, rustdoc, the browser build's lints, 2,361
   tests summed over debug and release (kuniumi-sim 684 in debug, 619 s,
   and 678 in release, 340 s), MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok). The first run (`out/M4-40/ci.log`) stopped
   mid-line when the disk filled (the shell's `echo` of its exit status
   failed with "No space left on device"); the second ran with about
   210 GB free.

Review: 1 round, approved. The reviewer re-ran `mise run ci` (24 min
51 s, 2,361 tests), the fit at 203.0/0.40 (every printed value identical,
which also showed the hooks of `bin/p6` leave the default path alone), a
seed-3 scan (all 134 results bit for bit, by their state hashes), corner
120's traces at seeds 1 to 3, corners 112 and 113, the runs without the
overturning and every number of the variant; it recomputed the
sensitivities and the Newton step and checked the prototype's source
against `git archive bfcfea0` plus the patch. Findings, all fixed before
landing: R1-1 minor, the loops were relaxed from years 4 to 15, not 14,
and corners 57 and 59 never (corrected); R1-2 minor, corner 112's upwelling
on 1,000 cells was compared with Earth's on 40,000 (Earth on the same 1,000
cells measured, 101.4 and 106.2 Sv, and quoted here and in `sea_surface`);
R1-3 minor, the variant leaves corners 57 and 59 bit for bit as they were,
their seas freezing (stated here and in M4-42); R1-4 minor, the traces
cited for the coarse level's diagonal held no backtrace, and `ci.log` no
error message (traces with `RUST_BACKTRACE=1` kept as
`corner120_s{1,2}_backtrace.txt`, the Verification command and the CI
sentence corrected); R1-5 nit, the years summed cover the 134 planets that
ran to the end; R1-6 nit, two edited paragraphs of `sea_surface` re-wrapped;
R1-7 nit, the `Crates:` line names the documentation comments.
`mise run ci` again after the fixes: passes (24 min 38 s,
`out/M4-40/ci3.log`, 2,361 tests, 0 failed).

Follow-ups: M4-42 and M4-43 (drafts, the owner's split).
