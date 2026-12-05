# M4-59 The hot 10-bar water worlds on 10,000 cells under the stable column

- Status: done
- Milestone: M4
- Depends on: M4-58
- Crates: kuniumi-sim (stages/climate: the documentation of sea_surface and coupling, the measured comment of a coupling test)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The coupled loops of the hot water worlds of 10 bar and 8-hour days
(corners 112–114 of the bounds tests) settle on 10,000 cells with the
stable column of M4-58, as they did with M4-54's lateral mixing before it.

## Scope

Found by M4-58 (its "The refinement"; the owner's decision of 2026-12-05
accepts them and sends them here): with the stable column, of the 18 loops
of corners 112–114 at seeds 1 to 6 on 10,000 cells, which M4-54 settled,
4 are not periodic after 100 years: corner 114 at seed 1 (2.5 K in its last
year; it settles in 204 years when run on to 300), corner 113 at seed 5
(0.020 K), corner 114 at seeds 4 and 6 (0.13 and 0.096 K)
(`out/M4-58/probe/scan/t_f_nw`, `s_f_nw` and the branch's `br_hot10k`,
`br_s456`). Their thermocline's water had warmed their equator more than
their whole upwelling cooled it (corner 112 at seeds 1 to 3: 1.26 × 10¹⁶
against 9.95 × 10¹⁵ W), so the law takes a large term out of their
balance; corner 112's loops settle in about half the years they took.

In: these loops (and the 1,000-cell loops of the same class, which stay
chaotic), the mechanism of their slow or wandering modes under the stable
column, a remedy within the design, measured on the bounds planets at
seeds 1 to 3 on 1,000 and 10,000 cells and on Earth, and the owner's
choice.

Out:
- The stable column itself (M4-58).

## Implementation notes

### The refinement (2026-12-06): a probe

A scratch probe outside the repository (`out/M4-59/probe/`, M4-58's with
new hooks): `sync.sh` builds `main` at ec4e4cb with the hooks of
`hooks59.py`, each off by default, and the stage's probe
(`extra/proto_stage.rs`, the Climate stage's `climate` of a planet) and maps
(`extra/proto_render59.rs`): `PROTO_TRACE` (a line a year: the loop's
change, residual, deep water and acceleration step; the stable column's
masks, the ocean cells whose upwelled water rose at its own temperature in
some or all of the year's 48 month sub-steps and those whose count of such
sub-steps changed from the year before; where the largest change lies;
`PROTO_TRACE_HIST` the same by 10° bands), `PROTO_FIXMASK=Y` (from year `Y`
on every month sub-step takes the masks that the same sub-step ended with
in year `Y − 1`: the year's map without the law's kink), `PROTO_NOLAW` (the
stable column off: `main` before M4-58), `PROTO_AA_DEPTH`, `PROTO_AA_RHO`
(the acceleration's depth `m` and restart growth `ρ`), `PROTO_TW` (below),
`PROTO_MAXY` (the loop's years), `PROTO_DUMP`; `scan_stage.sh` runs a list
(`lists_hot18.txt` corners 112–114 at seeds 1 to 6, `lists_hot18b.txt` at
seeds 7 to 12, both on 10,000 cells; `lists_bounds*.txt`, `lists_hot1k.txt`,
`lists_warn.txt` as M4-58's), `summ.sh`, `cmp.sh`, `trace.py`,
`tstats.py`, `zonal.py` and `climate_change.py` summarise; `earth.sh` runs
Earth's calibration, warm pool and periodic-state tests (40,000 cells);
release, this machine, up to 30 runs at a time. Without a hook the probe is
`main` line for line (the 18 loops of corners 112–114 at seeds 1 to 6,
`scan/h18_base`, as M4-58's `br_hot10k` and `br_s456`; corner 113 at seed 5
at 1.999 × 10⁻² K in its 100th year), and `PROTO_NOLAW` is `main` before
M4-58 line for line (`scan/h18_nolaw` as M4-58's `t_base` and `s_base`).
M4-58's branch scans are copied as `scan/b_main`, `h_main`, `w_main`,
`t_main`, `s_main`.

**The class, with and without the law** (corners 112–114 on 10,000 cells,
the loops not periodic after 100 years; years summed):

| | seeds 1–6 | seeds 7–12 |
| --- | --- | --- |
| `main` (the stable column) | 4: 113 s5 (0.020 K), 114 s1 (2.5 K), s4 (0.13 K), s6 (0.096 K); 1,045 | 5: 112 s10 (0.44 K), 113 s11 (4.1 K), 114 s8 (0.17 K), s10 (0.69 K), s11 (0.40 K); 1,063 |
| without it (`PROTO_NOLAW`) | none; 1,114 | 1: 112 s8 (0.40 K); 1,087 |

So the law leaves 9 of these 36 loops unsettled where M4-54's mixing alone
leaves 1: not a reshuffle of a few chaotic seeds (as every change of the
model was on 1,000 cells, M4-53 and M4-54) but a class made slower.

**Where the law acts on these worlds** (`PROTO_TRACE`, years 30–100 of the
four loops; `PROTO_TRACE_HIST` on corner 114 at seed 4). Their thermocline's
water `T_th` = 408.4–409.8 K (corner 114; 395.6–403.9 K on corner 113),
made of the energy balance's warmest water `T_w`, lies 6–16 K above their
coupled equator (corner 114 at seed 1 within 5° of the equator: 399.4 K in
its periodic state, 402.9 K without the law; corner 113 at seed 5:
385.4 K), so every upwelling cell of the equatorial band (273–312 of
corner 114's 10,000 cells, `|φ| < 10°`; 58–204 of corner 113's) takes its
water at its own temperature all year, and 100–600 more at 60–80° in the
months their sea lies below `T_d` = 389.4–392.7 K, the coldest annual mean;
6–553 cells a year (medians 215–311) change their count of such sub-steps,
mostly at 60–80°. Without the law the thermocline's water held the equator
towards `T_th` from both sides (and warmed it, M4-58: by 1.26 × 10¹⁶ W on
corner 112); with it the equatorial upwelling exchanges nothing, and the
deep ocean's heat that warmed the equator is returned by area: corner 114
at seed 1's periodic state lies 2.99 K RMS from its state without the law
(the global mean within 0.002 K), the tropics up to 3.9 K colder and the
extratropics up to 5.8 K warmer, the contrast of its annual zonal sea
surface 10.2 K instead of 15.6 K (`maps/c114s1_lawoff_vs_settled_*`,
viewed); corner 114 at seed 6 1.30 K RMS, corner 113 at seed 5 0.72 K RMS.

**Where the loops wander.** In years 30–100 the largest change lies at the
subtropical fronts (`|φ|` 30–40° in 59–68 of the 71 years of corner 114's
loops, the median 36.6–37.0°; at seeds 8, 10 and 11 the same), the
subpolar fronts (60–65°) and the poles, never in a cell whose water rose at
its own temperature; on corner 113 at seed 5 at 8–10° (69 of 71). The air's
residual stays at 0.04–0.55 K (medians 0.057–0.098 K) while the sea
surface's monthly means change by 0.01–2.5 K (medians 0.21–0.29 K), the
acceleration restarting in 10–11 of the 71 years; on corner 113 at seed 5
0.003–15 K (median 2.3 K), the residual's median 0.3 K, 19 restarts. The
cells whose masks change carry a median 4–6 % of the change's area-weighted
square on corner 114 and 0.2 % on corner 113.

**Not the kink.** With every month sub-step's masks held from year 30
(`PROTO_FIXMASK=30`: the year's map then smooth in the law) corner 114 at
seeds 1, 4 and 6 still change by 0.006–1.5 K a year (medians 0.15–0.23 K)
at the same fronts after 117–132 years (stopped there), and corner 113 at
seed 5 settles in 82 years instead of 118. The kink of `min(T_ref, θ)`,
which M4-58's Newton iteration resolves in each sub-step, is not what keeps
these loops from settling.

**Several periodic states, a long transient.** Run on to 300 years the four
loops settle: corner 113 at seed 5 in 118 years, corner 114 at seeds 6, 1
and 4 in 145, 204 and 219, each after wandering at the fronts until, within
15–30 years, it lands on a periodic state; of the five at seeds 7 to 12
(`scan/h18b_un300`) corner 112 at seed 10, corner 113 at seed 11 and corner
114 at seed 8 settle in 129, 131 and 259 years, corner 114 at seeds 10 and
11 not in 300 (0.44 and 0.36 K in the 300th year). Those states differ:
corner 114 at seeds 4 and 6 settle with the equator at 403.0–403.1 K and
`T_d` at 388.8 K, 364–369 cells of the equatorial band capped (as without
the law, 402.9 K), corner 114 at seed 1 with the equator at 399.4 K and
`T_d` at 391.8 K, 321 capped; while they wander, the equator lies at
400–402 K and `T_d` at 389.4–392.7 K. With the equatorial band free of the
upwelling's restoring, the equator against the extratropics is a weakly
damped mode with several periodic states, and the steep fronts (M4-54)
follow it. The 100th year's annual sea surface lies 0.001, 1.01, 0.62 and
1.62 K RMS from the periodic state each reaches (corner 113 at seed 5;
corner 114 at seeds 1, 6 and 4), corner 114 at seed 1's northern
subtropical front at about 39° N instead of 45° N, up to 2.9 K
(`maps/c114s1_y100_vs_settled_*`, viewed; corner 114 at seed 4 its equator
2.1 K colder, its poles 2 K warmer; `dump/y100`, `dump/y300`). On 1,000
cells the three hot 10-bar loops of the bounds tests and of corners 112–127
at seeds 1 to 10 that `main` leaves (corner 112 at seeds 1 and 8, corner
114 at seed 8) settle in 115, 164 and 127 years, while the 11 of corner 48
at obliquity 0° off the box (M4-54's) do not in 300 (0.026–0.59 K in the
300th year).

**The remedies measured** (`scan/h18_*`, `h18b_*`; the loops not periodic
after 100 years):

- **The acceleration** (each loop's fixed point the same): restart growth
  `ρ` = 10 leaves 5 of the 18 (corner 113 at seeds 2, 3 and 6, corner 114 at
  seeds 1 and 6); depth `m` = 10 leaves 3 (corner 114 at seeds 1, 4 and 6) but
  on 1,000 cells 2 of the bounds planets (corner 112 at seeds 1 and 2), 4 of
  corners 112–127 at seeds 1 to 10 and 12 of the 864 (the dry corner 16 at
  seed 8, obliquity 0°, e = 0.0167, by 57 K, among them) against `main`'s
  1, 3 and 11: each moves which loops take more than 100 years, as M4-46's
  deeper acceleration did.
- **The warmest water of the coupled state** (`PROTO_TW`; M4-41 fixed `T_w`
  through the loop, "no new feedback"): `T_w` of the year before's means,
  accelerated with the deep water, so that `T_th` stays below the warmest
  coupled water: of the 18 loops at seeds 1 to 6 corner 113 at seeds 5 and
  6 are not periodic (3.1 and 0.014 K; seed 3 settles in exactly 100
  years), corner 114's six settle in 21–32 years (24–219 with `main`), 935
  years summed (1,045). Corner 113 (13,000 km) is warmest in its
  subtropics (412.9 K at 30°), so its `T_th` stays above its equator
  (385 K) and the law still binds there. On Earth's calibration world `T_th`
  moves with the coupled warm water and the calibration leaves its bounds:
  288.155 K, `P₂` −27.413 K (the bound −28.0 ± 0.5 K; `main` 288.136 K,
  −27.531 K), the worst band 4.78 K; the warm pool 29.55 and 23.79 °C
  (+5.75 K); 24 years accelerated from year 15 (`logs/earth_tw.log`,
  `earth_base.log`). It would need `λ` (or `A` and `D`) fitted again, and
  it gives the loop the feedback M4-41 kept out.
- **More years** (`PROTO_MAXY`): every loop that settles within 100 years
  is the same, bit for bit; with 300, 7 of the class's 9 slow loops at
  seeds 1 to 12 settle (118–259 years; corner 114 at seeds 10 and 11 not),
  the three on 1,000 cells (115–164), not the 11 of corner 48 at obliquity
  0° (above).

**Findings.**
- The stable column makes this class slower on 10,000 cells: 9 of the 36
  loops of corners 112–114 at seeds 1 to 12 are not periodic after 100
  years with it, 1 without it. Their thermocline's water lies above their
  coupled equator, so the law shuts the whole equatorial band's upwelling
  out of the exchange; without that restoring the equator against the
  extratropics is a weakly damped mode with several periodic states, and
  the loops wander for 100 years or more before landing on one (corner
  112's and 114's at the steep subtropical and subpolar fronts of M4-54,
  corner 113's near the equator).
- The law's kink is not the cause (the masks held from year 30 do not
  settle corner 114; corner 113 at seed 5 settles with them in 82 years
  instead of 118), nor is the acceleration's tuning (each variant moves
  which loops take more than 100 years).
- Most of these loops settle when run on: 7 of the 9 within 300 years
  (118–259) on 10,000 cells, the three on 1,000 cells (115–164); the four
  loops' 100th years lie up to 1.6 K RMS from the periodic state each
  reaches (corner 114 at seed 4), a front up to 6° from its place.
- A coupled `T_w` removes the cause on corner 114 but not on corner 113,
  and it moves Earth's calibration out of its bounds.
- The bounds planets at seeds 1 to 3 on 10,000 cells (the stage, `main`;
  `scan/k3_300`, `k12_300`, run to 300 years): every coupled loop settles
  within 100 years but corner 114 at seed 1 (the class above; 204 years),
  1,470, 1,471 and 1,398 years summed at seeds 1 to 3 (with its 100), every
  value finite, the only warning corner 48 at seed 2's energy balance (as
  since M4-54), Earth in 24, 20 and 27 years; on 1,000 cells as M4-58 (one
  loop not periodic, corner 112 at seed 1).

### The plan (option 1, recommended: accept the remainder)

No change to the model, so not world-breaking: every golden value and
every loop stays bit for bit.

1. **Documents**: `sea_surface` ("The stable column", its measured
   paragraph: the equatorial band out of the exchange where `T_th` lies
   above the coupled equator, the deep ocean's heat returned by area, the
   several periodic states, the class with and without the law at seeds 1
   to 12, the years when run on, not the kink; "Limitations", the sentence
   of M4-58's four loops: the mechanism, the 100th year up to 1.6 K RMS
   from a periodic state, accepted), `coupling` ("Convergence", the
   paragraph of the stable column: the class at seeds 7 to 12 and the years
   when run on), the measured comment of
   `the_hot_water_worlds_settle_on_finer_grids`, the design document's
   計算の流れ (the sentence of M4-58's four loops: 赤道の帯の湧昇が交換から外れ、
   赤道と中高緯度の遅いモードと複数の周期解; オーナーが受け入れた), and
   `CHANGELOG.md` (Changed: the measured remainder documented, M4-59).
2. **Checks**: the documents' numbers are the probe's (`out/M4-59/probe/`,
   reproduced by its scripts); every test passes unchanged; `mise run ci`.

Size: about 150 changed lines (documents 90, this ticket's Result 60).

### The other options

- **Option 2: 300 years for the coupled loop.** A constant
  `COUPLED_MAX_YEARS` = 300 for the stage's coupled loop
  (`coupled_sea_surface`; the energy balance's and the sea surface's own
  `MAX_YEARS` stay 100). Every loop that settles within 100 years is the
  same bit for bit (Earth, every golden value, the bounds tests at seed 3);
  most slow loops of the class settle (10,000 cells: 7 of the 9 at seeds 1
  to 12, in 118–259 years, corner 114 at seeds 10 and 11 not in 300; 1,000
  cells: the three, in 115–164), while a loop that never settles, as the 11
  of corner 48 at obliquity 0° off the box, runs three times as long (on the
  default 650,000 cells about 6 hours instead of 2; the design's 計算コストの目安:
  数十分 a planet). World-breaking only for the planets whose loop was not periodic
  after 100 years. Tests: corner 112 at seed 1 on 1,000 cells settles
  through `coupled_sea_surface` in 115 years (failing on `main`); the CLI's
  warnings test takes corner 48 at obliquity 0°, e = 0.0167, seed 1 (not
  periodic after 300 years, 0.099 K), since corner 112 at seed 8 settles in
  164. Documents: `coupling` ("The loop", "Convergence", "Cost"),
  `climate.rs` ("Cost"), `sea_surface` ("Limitations"), the design
  document's 計算の流れ, `CHANGELOG.md` (Changed, World-breaking). About 300
  changed lines.
- **Option 3: the coupled `T_w`, with `λ` fitted again** so that Earth's
  `T_th` stays 20 °C: corner 114's loops settle in 21–32 years, corner
  113's at seeds 5 and 6 do not; a new feedback in the loop (M4-41 kept it
  out), a fit and the broad scans again; world-breaking for every planet
  with an equatorial ocean. About 500 changed lines and a fit.
- **Option 4: hold the ticket** for another remedy prototyped first, for
  example the thermocline's water made of the coupled equatorial band's
  warmest water (which would reach corner 113, whose subtropics are its
  warmest water; Earth's `T_th` would move as with option 3) or M4-54's
  scale-selective mixing of the fronts.

### The question to the owner (2026-12-06)

Which of the four. The recommendation is option 1: no remedy within the
design settles the class without a cost elsewhere (option 2: three times
the years of every loop that never settles, against the design's 数十分 a
planet, and 2 of the 9 still not settled; option 3: Earth's calibration
and a new feedback, and corner 113 left), most of the loops settle when run
on, and the remainder is one class at the corners of the v1 range (10 bar,
8-hour days, a 90-day orbit, all ocean), the four loops' 100th years within
1.6 K RMS of a periodic state.

### The owner's decision (2026-12-06)

**Option 1** ("残りを受け入れて記録 (Recommended)"): the remainder accepted
as measured, the mechanism and the measurements recorded; no change to the
model. The plan of option 1 approved as written.

## Acceptance criteria

(For option 1; the owner's choice may change them, as "The other options"
says.)

- [ ] The mechanism and the measured remainder recorded in `sea_surface`
      ("The stable column", "Limitations"), `coupling` ("Convergence"),
      the measured comment of `the_hot_water_worlds_settle_on_finer_grids`
      and the design document's 計算の流れ, each number the probe's
      (`out/M4-59/probe/`): the class with and without the law at seeds 1
      to 12 on 10,000 cells (9 and 1 of 36 not periodic after 100 years),
      the years when run on, the 100th year's distance from the periodic
      state, the masks held (not the kink); the owner's acceptance stated.
- [ ] The bounds planets' loops at seeds 1 to 3 and Earth's calibration
      kept: no code changes, every golden value the same; `CHANGELOG.md`
      (Changed).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim bounds
```

The probe, scans, logs and maps in `out/M4-59/`.

## Result

What was done (option 1, the owner's choice): no change to the model; the
mechanism and the measurements of "The refinement" recorded in
- `sea_surface` ("The stable column": a new paragraph "The hot water
  worlds of 10 bar"; "Limitations": the sentence of M4-58's four loops,
  now with seeds 7 to 12, the mechanism and the last year's distance from a
  periodic state, accepted),
- `coupling` ("Convergence": the paragraph of the stable column, with
  seeds 7 to 12, the masks held, the acceleration's variants, the years run
  on and the bounds planets on 10,000 cells),
- the measured comment of `the_hot_water_worlds_settle_on_finer_grids`
  (`coupling/tests.rs`),
- the design document's 計算の流れ (the sentence of the four loops: the
  mechanism and the owner's acceptance),
- `CHANGELOG.md` (Changed, M4-59).

Deviations from the plan: none.

Evidence (release, this machine; the probe `out/M4-59/probe/`, its scans in
`scan/`, logs in `logs/`, maps in `out/M4-59/maps/`):

1. **Criterion 1** (the mechanism and the remainder recorded, each number
   the probe's): the class with and without the law (`scan/h18_base`,
   `h18_nolaw`, `h18b_base`, `h18b_nolaw`; `./summ.sh`): 4 and 0 of the 18
   at seeds 1 to 6, 5 and 1 of the 18 at seeds 7 to 12 not periodic after
   100 years, so 9 and 1 of 36; `h18_base` is M4-58's branch scans line for
   line and `h18_nolaw` M4-58's `t_base`/`s_base`. Where the law acts and
   where the loops wander (`logs/tr300_*`, `scan/h18b_base/*.trace`,
   `tstats.py`, `logs/hist_corner114_s4.log`, `zonal.py`): `T_th`
   408.4–409.8 K on corner 114 against its equator's 399.4–403.1 K, 273–312
   equatorial cells capped all year; the largest change at `|φ|` 30–40° in
   59–68 of the years 30–100, never in a capped cell. The masks held
   (`logs/fix30_*`): corner 114 at seeds 1, 4 and 6 still change by up to
   1.5 K a year after 117–132 years; corner 113 at seed 5 settles in 82.
   Run on (`logs/tr300_*`, `scan/h18b_un300`): 118, 145, 204 and 219 years
   at seeds 1 to 6, 129, 131 and 259 at seeds 7 to 12, corner 114 at seeds
   10 and 11 not in 300 (0.44 and 0.36 K). The 100th year against the
   periodic state (`dump/y100`, `dump/y300`, `climate_change.py`): 0.001,
   1.01, 0.62 and 1.62 K RMS (corner 113 at seed 5, corner 114 at seeds 1,
   6 and 4). Maps viewed: `c114s1_y100_vs_settled_sst_{a,b,b_less_a}.png`
   (zonal bands; in the 100th year the warm band ends at about 39° N, in
   the periodic state at about 45° N: a red line of up to +2.9 K at about
   44° N in the difference, blue bands of −1 to −2 K at about 13° N, 25° S
   and 55° S, the rest 0.3–0.7 K cooler) and
   `c114s1_lawoff_vs_settled_sst_{a,b,b_less_a}.png` (the law's periodic
   state against the state without it: the band from about 35° N to 30° S
   up to 3.9 K colder, the extratropics up to 5.8 K warmer, 388.2–403.8 K
   against 391.8–402.0 K, 2.99 K RMS). The acceleration's variants
   (`scan/h18_rho10`, `h18_m10`, `b_m10`, `h_m10`, `w_m10`) and the coupled
   `T_w` (`scan/h18_tw`, `logs/earth_tw.log`) as "The remedies measured".
   The bounds planets on 10,000 cells (`scan/k3_300`, `k12_300`): every
   loop settles within 100 years but corner 114 at seed 1.
2. **Criterion 2** (the bounds planets and Earth kept): no code changed,
   only documentation and one test comment; `mise run ci` runs every test
   with its golden values unchanged (below). Earth's calibration world
   (`logs/earth_base.log`): 288.136 K, `P₂` −27.531 K, the worst band
   4.70 K, the warm pool 29.72 and 24.00 °C, 26 years from year 22, as
   M4-58's.
3. **Criterion 3**: `mise run ci` passes at ad1ca03 (`out/M4-59/ci1.log`):
   fmt, clippy `-D warnings`, rustdoc, 2,541 tests summed over debug and
   release (kuniumi-sim 774 in debug, 818 s, and 768 in release, 488 s;
   `the_hot_water_worlds_settle_on_finer_grids` among them), 0 failed, MSRV
   1.85.0, cargo-deny (advisories, bans, licences and sources ok); again
   after review round 1 at 36437d5 (`out/M4-59/ci2.log`): 2,541 tests
   (kuniumi-sim 774 in debug, 812 s, and 768 in release, 489 s), 0 failed,
   every check ok; and after review round 2 at 2ff2a59
   (`out/M4-59/ci3.log`): 2,541 tests (kuniumi-sim 774 in debug, 840 s,
   and 768 in release, 492 s), 0 failed, MSRV 1.85.0 and cargo-deny ok.

Review: 2 rounds. Round 1 (CHANGES_REQUESTED; the reviewer re-ran
`mise run ci`, the probe's summaries and two loops, `out/review/M4-59/`):
R1-1 (major; a depth of 10 left three of the 18, not two, corner 114 at
seed 6 among them, `./summ.sh h18_m10`): fixed in `coupling` and the
ticket; R1-2 (minor; corner 114's measurements written for the whole
class: corner 113's loops wander near the equator, corner 113 at seed 5
settles in 82 years with its masks held, the 1.6 K RMS rests on the four
at seeds 1 to 6): the sentences in `sea_surface`, `coupling` and the
design document limited to the loops measured; R1-3 (nit; the masks-held
medians 0.15–0.23 K): fixed; R1-4 (nit; the `Crates:` line still had
option 2's scope): fixed. Round 2: APPROVE (the reviewer's own `mise run
ci` at 3682df3, exit 0, 2,541 tests; corner 114 at seed 8 and corner 113 at
seed 5 with the masks held re-run, the same), with R2-1 (minor; "100–200
years" of wandering written for the 9 loops, while corner 114 at seed 8
takes 259 and seeds 10 and 11 more than 300): "100 years or more" in
`sea_surface`, `coupling`, the design document and the ticket; R2-2 (nit;
the changelog's "not the law's kink" unqualified): "on corner 114"; R2-3
(nit; corner 112 at seed 10 left out of where the loops wander): added
(its fronts, 1.1 and 3.4 K); R2-4 (nit; an early line break): rewrapped.

Follow-ups: none.
