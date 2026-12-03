# M4-56 The accelerated coupled loops off the box that the plain loop settles

- Status: done
- Milestone: M4
- Depends on: M4-51
- Crates: kuniumi-sim (stages/climate: coupling (the acceleration's values and the step's damping once accelerated) and its tests, energy_balance (`StepDamping`) and its tests; the documentation of coupling, energy_balance and sea_surface, the bounds tests' documentation in lib.rs; the stage's golden values and the golden and recorded values of the accelerated loops), kuniumi-cli (tests: the warnings test's planet, golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The coupled loops off the bounds tests' box that the relaxation and
Anderson's acceleration leave unsettled, though the loop without them, or
relaxed by `β` alone, settles them, settle.

## Scope

Found in M4-51's refinement (its "The refinement"; the probe
`out/M4-51/probe/`, M4-38's 864 planets, 1,000 cells): with M4-51's step
(no land snow feedback) 10 coupled loops of the 864 are not periodic after
100 years:
- corner 48 (1,500 km, 8-hour days, a 90-day year, 2,500 W/m², the most
  water, 0.1 bar) at obliquity 45°, e = 0.3, seeds 4 and 7 (0.337 and
  0.300 K in their last year), newly unsettled by M4-52: at seed 4 the
  loop is relaxed in year 4 after an early growth of its residual (3.08 →
  7.67 K) that the loop without relaxation outgrows (it settles in 22
  years), and accelerated its residual stays at 0.3 to 11 K for 100 years;
  by `β` alone 36 and 38 years, without the equatorial easterly 52 and 58;
- 8 of corner 16's (the dry planet), 7 of which settle by `β` alone (40 to
  63 years) or without relaxation (24 to 68), the eighth (seed 2, 90°,
  e = 0.3) at 9.6 × 10⁻³ and 3.0 × 10⁻³ K in neither.

Measured in M4-51's prototype and rejected (each changes which loops
settle without settling all): giving up the acceleration once the
accelerated loop stalls (`R_y > ½ R_{y−3}`) and relaxing by `β` after it
(35 of the 864 unsettled, among them 16 of corner 48's at 90°, which need
the acceleration since M4-49) or running the plain loop after it (78);
no Ekman overturning on a planet without water (the bounds tests' corners
80 and 82 at seed 1 not periodic). The hot water worlds of the bounds tests
under the easterly (M4-53, M4-54) show the same sensitivity.

In (refined, below; approved by the owner on 2026-12-03, the second
decision, "The owner's second decision"):
- Why the accelerated loop wanders on these planets (below, "The
  refinement"): on the dry planet the land's start in the accelerated
  values, on the hot water world the step's damping changing under the
  acceleration.
- The remedy found: once the loop is accelerated, the land's cells of the
  state left out of the acceleration (their start the year's own, after
  the balance step) and the step's damping released (each factor doubled
  back towards 1 every year); measured on the 864 planets, the bounds
  planets at seeds 1 to 3, the hot water worlds on 10,000 cells and Earth
  (the held damping of the first decision, measured too, below).
- The tests, the golden values (world-breaking), the documents; the CLI's
  warnings test on a planet that still warns.

Out:
- Corner 16 at seed 2, 90°, e = 0.3: its energy balance's own slow mode
  (below), not the loop's: follow-up M4-57.
- The bounds tests' hot water worlds (M4-53, M4-54), Earth's loop (M4-47).

## Implementation notes

### The refinement (2026-12-03): a prototype

A scratch probe outside the repository (`out/M4-56/probe/`, M4-51's with
more hooks): `sync.sh` builds `main` with the stage's probe and the
env-controlled hooks and mutants of `hooks.py` (M4-51's, and for this
ticket: `PROTO_TRACE` with the acceleration's step and its residual's
norms, `PROTO_WHERE` with the cell's height and surface temperature,
`PROTO_DAMPTRACE`; the mutants `MUT_ACC_NO_EXTRAP`, `MUT_ACC_NO_DAMP`,
`MUT_ACC_NO_PARTIAL`, `MUT_ACC_NO_STATE`, `MUT_ACC_LAND`,
`MUT_ACC_HOLD_DAMP`, `MUT_ACC_RELEASE_DAMP`, each acting once the loop is
accelerated); `proposal.py` the change below, unconditionally, built by
`sync_prop.sh` (`bin/prop`) and run by `suite.sh`; `scan_stage.sh` /
`mscan.sh` run the stage's `climate` of each planet of a list
(`lists_warn.txt` M4-38's 864, `lists_bounds.txt` the 135 bounds planets
at seeds 1 to 3, `lists_hot10k.txt` the 11 hot water worlds at seeds 1 to
3 on 10,000 cells), scans in `scan/`, `summ.sh`, `cmp.sh` and `ydiff.sh`
compare them; release, this machine. `main`'s scans reproduce M4-51's
line for line (`scan/w_main` against M4-51's `scan/br_warn`: 864 of 864;
`scan/b_main` against `scan/br_bounds`: 405 of 405).

**The 10 loops on `main`** (`logs/trace_*`): all accelerated, relaxed from
year 4 to 10, every Anderson step accepted (no step refused); corner 16's
restart 10 to 19 times in their 100 years (the weighted residual more than
doubling from one year to the next), corner 48's 3 and 4 times. Without the
relaxation (`β` = 1) 9 settle in 22 to 68 years, relaxed by `β` alone
(no acceleration) 9 in 36 to 63; the tenth, corner 16 at seed 2, 90°,
e = 0.3, in neither (3.0 × 10⁻³ and 9.6 × 10⁻³ K).

**The dry planet: the land's start.** In every year from the 20th to the
100th of corner 16's 8 accelerated loops the largest change lies on land
(81 of 81 years in each run), on its highlands (5.2 to 10.5 km above the
sea level on average), in 7 of the 8 runs in 39 to 81 of the 81 years
within 5 K of the snow's ramp (263–273 K) at the surface (the eighth, seed
4 at 0°, e = 0.3, never): at seed 7, 90°, e = 0.0167, on 8 cells within 8°
of the equator, most of them 5.5–5.8 km high, whose surface crosses the
ramp in the months about the equinoxes, their monthly means changing by
14 K on average from one year to the next (up to 57 K). The acceleration
takes the land's start with the drive, the ocean's state and the deep
water, so the start of a land cell is a combination of its earlier starts
(with the mixing 0.5 half of the iterate, with a restart 0.8 of it). But a land cell holds only its air column: it keeps
`e^{−z}` of its start through its year (corner 16: 13 %, `z` = 2.04; Earth
`z` = 6.4), so its year is almost the same from any start and its own year
and the balance step (whose land snow is held since M4-51, linear in the
shift) settle it, as in the energy balance alone; mixed with earlier
starts it is thrown back through the ramp, a non-smooth map (the snow's
feedback about 20 W m⁻² K⁻¹ inside the ramp against `B` ≈ 2 W m⁻² K⁻¹,
none outside; M4-51), across whose ends the acceleration's secant model
does not hold. On a dry planet the
coupling hardly reaches the land: the circulation acts through the ocean
(the currents, the upwelling, the Ekman fluxes), and the land answers the
few seas at its sea level through the diffusion. Left out of the
acceleration (its start the year's own, after the step, its damping, the
partial years and the extrapolation), all 7 loops that settle without the
relaxation or by `β` alone settle (29 to 76 years; `scan/w_ls`).

**The hot water world: the step's damping.** Corner 48 is all ocean (no
land). At seed 4 its accelerated loop's residual stays at 0.34–11 K and
its deep water at 377–383 K for 96 years, against the fixed point's 385.6 K
that the loop without relaxation reaches in 22 years. The step's damping
(M4-15: a node's factor halved where its drift turns and grows, doubled
back where it keeps its sign, as RPROP) changes under the acceleration: the
drift of an accelerated year runs from the acceleration's start, not from
the end of the year before, so its reversals are the acceleration's own;
37 to 359 of the 2,000 nodes (the cells and their air nodes) are damped in
the accelerated years 5 to 100 (median 142; seed 7: 21 to 396, 157), a
count that changes every year. Anderson's acceleration is a method for a
fixed map `G` (Anderson 1965; Walker & Ni 2011), and the differences of
its history then come from maps with other factors. With the factors held from the first
accelerated year (applied, never updated) the map is fixed again and both
loops settle (47 and 38 years); with the damping off once accelerated, too
(19 years at seed 4), but corner 114 at seed 1 of the bounds tests does
not settle (below).

**Not the cause** (the 10 loops; mutants from the first accelerated year):
without the extrapolation of the year's change 7 still do not settle
(its extrapolations are rare: 2 in corner 16 at seed 7, 45°, e = 0.3,
none in corner 48 at seed 4), without the partial years 9; with the state not
accelerated at all (the drive and the deep water only) 9 settle but
corner 48 at 3 other seeds and obliquities, and corner 112 at seed 3 of the
bounds planets, do not (the hot water worlds need their ocean's state
accelerated, as M4-44 found).

**The eighth corner 16 loop is its energy balance's.** Corner 16 at seed
2, 90°, e = 0.3: the energy balance with the sea surface's `A` and `D`
(the coupled loop's) alone is not periodic after 100 years (3.98 ×
10⁻³ K; one of M4-51's two), changing by a factor of 0.97 a year at cell
458, a highland of 5,652 m at 6.7° N (its surface about 281 K in the month
of the largest change), the same cell as the loop without relaxation
(3.0 × 10⁻³ K after 100 years). Its ratio lies above the extrapolation's
`EXTRAPOLATION_RATIO` (0.9), so the energy balance's extrapolation never
takes it: a slow mode of the energy balance on this planet, out of this
ticket (follow-up M4-57). Accelerated with the land and without the
damping (the table below, "damping off") it settles in 67 years, but 3
other corner 16 loops then do not.

**Remedies measured** (M4-38's 864 planets; the bounds planets at seeds 1
to 3; coupled years summed; `scan/w_*`, `scan/b_*`):

| Once accelerated | 864: not periodic | 864: years | Bounds: not periodic | Bounds: years at seeds 1 / 2 / 3 |
| --- | --- | --- | --- | --- |
| `main` | 10 | 16,745 | 2 (corner 112 s1, 123 s2) | 1,460 / 1,505 / 1,408 |
| damping off | 4 (corner 16: 3, and 1 newly) | 15,590 | 3 (+ corner 114 s1) | 1,491 / 1,471 / 1,374 |
| the state not accelerated | 4 (corner 48: 3 newly) | 17,075 | 2 (corner 112 s3, 123 s2) | 1,510 / 1,548 / 1,537 |
| L: the land's state not accelerated | 3 (corner 48's two, the energy balance's) | 16,012 | 2 (as `main`) | 1,468 / 1,495 / 1,411 |
| L, damping off | 1 | 15,141 | 3 (+ corner 114 s1) | 1,498 / 1,409 / 1,385 |
| L (state and drive), damping off | 1 | 15,009 | 3 (+ corner 114 s1) | 1,491 / 1,402 / 1,379 |
| L, damping released (doubling back, never halved) | 1 | 15,176 | 2 (as `main`; corner 114 s1 in 92 years) | 1,480 / 1,416 / 1,383 |
| **L, damping held** | **1** | **15,626** | **1 (corner 123 s2)** | **1,425 / 1,418 / 1,393** |

The three that settle 9 of the 10 or keep every bounds planet, also on the
11 hot water worlds of the bounds tests on 10,000 cells at seeds 1 to 3
(M4-46's 33 loops; `scan/h_*`, `scan/h7_*`, `scan/h26_*`) and on Earth's
world of seed 1 (`proto_fixed`: the loop to 10⁻³ K, its years, and its
distance from the loop run on to 10⁻⁵ K; `logs/earth*`):

| Once accelerated | 10,000 cells: loops settled (of 33) | Earth, 10,000 cells | Earth, 40,000 cells |
| --- | --- | --- | --- |
| `main` | 27 (not: corners 112 s1, s2, 113 s2, 114 s1–s3) | 20 years, 9.92 × 10⁻⁴ K | 25 years, 3.90 × 10⁻⁴ K |
| L only | 27: the water worlds as `main`'s (all ocean: L leaves their values as they are; at 1,000 cells every water world of the bounds planets the same line as `main`'s), orbit 0 in 25, 42, 26 years (25, 41, 26) | 20 years, 9.75 × 10⁻⁴ K | 25 years, 4.18 × 10⁻⁴ K |
| L, damping released | 27: + corner 113 s2 (86 years), − corner 113 s1 (`main` settles it in its 100th year) | 20 years, 1.009 × 10⁻³ K | 25 years, 4.45 × 10⁻⁴ K |
| **L, damping held** | **28: + corners 112 s2 (64), 114 s3 (47), − corner 112 s3 (`main` 92 years; 3.69 K after 100)** | **20 years, 9.75 × 10⁻⁴ K** | **24 years, 8.03 × 10⁻⁴ K** |

The loops lost and gained on 10,000 cells are those of the 10-bar water
worlds of 8-hour days and a 90-day orbit (corners 112–114), chaotic under
the easterly, with several periodic states (M4-53, M4-54): every change of
the acceleration's path changes which of them settle; the other 26 loops
settle with each variant, within a few years of `main`'s (held: corner 50
at seeds 2 and 3 in 33 and 32 years instead of 28; corners 113 s1, 115 s1
and s2 sooner). No variant measured both settles corner 48's two and keeps
every loop that `main` settles on 10,000 cells. Each variant's release
suite (`logs/suite_prop.log`, `logs/suite_prop_rd.log`) fails only on
recorded values (below).

L with the damping held (the recommendation; `scan/w_lx_hd`, `scan/b_lx_hd`,
the land left out of the acceleration's vector; the same lines as with
the land weighted 0, `scan/w_ls_hd`, `scan/b_ls_hd`):
- the 864: 1 coupled loop not periodic after 100 years (`main` 10): corner
  16 at seed 2, 90°, e = 0.3 (6.7 × 10⁻³ K; its energy balance's mode,
  above); every loop that `main` settles settles; the 9 others in 30 to
  67 years (corner 16) and 47 and 38 (corner 48); 542 of the 864 runs end
  as `main`'s; the slowest newly: corner 48 at seed 8, 90°, e = 0.3 in 92
  years (`main` 43), at
  seed 7, 45°, e = 0.6 in 64 (25), at seed 2, 45°, e = 0.6 in 55 (25);
  every value finite, every energy balance and moisture settled;
- the bounds planets: every planet settles at seeds 1 to 3 but corner 123
  at seed 2 (`main`: and corner 112 at seed 1, which settles in 89
  years), every value finite; 328 of the 405 runs as `main`'s; the loops
  in 1,425, 1,418 and 1,393 years summed (1,460, 1,505 and 1,408), the
  slowest increase corner 80 at seed 1 (24 → 33 years); the 10-bar hot
  water worlds (corners 112–115) at seeds 1 to 3 in 20 to 89 years
  (`main` 21 to 83 and corner 112 at seed 1 not periodic);
- the 11 hot water worlds on 10,000 cells at seeds 1 to 3: 28 of the 33
  loops settle (`main` 27; above), every value finite;
- Earth (the Earth-parameter world of seed 1; `proto_fixed`,
  `logs/earth*`): on 10,000 cells 20 years, accelerated from year 14, 9.75 ×
  10⁻⁴ K from the loop run on to 10⁻⁵ K (28 years) (`main` 20 years from
  year 14, 9.92 × 10⁻⁴ K, 28); on 40,000 cells 24 years from year 20,
  8.03 × 10⁻⁴ K from the loop run on to 10⁻⁵ K (34 years) (`main` 25 from
  year 20, 3.90 × 10⁻⁴ K, 37); the tests' bounds are 30 years and 10⁻³ K;
- the release suite of kuniumi-sim with it (`suite.sh`,
  `logs/suite_prop.log`; with the damping released the same six tests,
  `logs/suite_prop_rd.log`): 734 passed, 6 failed, every failure a recorded
  value: the golden fingerprints of the relaxed loop (corner 121, 22
  years as before), the hottest orbit (25 years, 24 before), the coupled
  mixed layer (20 years as before) and the stage's 30 fields; the recorded
  last change of `an_oscillating_loop_settles_relaxed` (9.78 × 10⁻⁵ K,
  9.89 × 10⁻⁵ before; 22 years and relaxed from year 8 as before) and the
  exact years of `the_hottest_orbit_settles_with_the_bounded_circulation`
  (25, 24 before; relaxed from year 12 as before); every bound passes
  (Earth's calibration and coupled loops, the bounds tests with their
  lists, the hot water worlds on 10,000 cells, the dry planet's loop). The
  CLI's warnings test's planet (corner 48 at 45°, e = 0.3, seed 4) settles
  (47 years), so that test needs another planet (below), and the CLI's
  golden climate fields change.

### The question to the owner

The ticket asks for a remedy "without losing a loop that settles"; on the
10,000-cell hot water worlds, whose 10-bar loops are chaotic, no variant
that settles corner 48's two keeps every loop. Options (the recommended
first):

1. **L with the damping held** (the plan below): of the 864, 1 left (`main`
   10; the energy balance's own, M4-57); the bounds planets 404 of 405
   (403; corner 112 at seed 1 settles); on 10,000 cells 28 of 33 (27),
   losing corner 112 at seed 3 (`main` 92 years), a loop of M4-54's
   chaotic worlds; Earth 20 and 24 years.
2. **L only**: no loop lost anywhere measured; corner 16's 7 settle, corner
   48's two stay (3 of the 864 left; a follow-up for them); the water
   worlds unchanged.
3. **L with the damping released**: of the 864, 1 left; the bounds planets
   as `main` (corner 114 at seed 1 in 92 years instead of 48); on 10,000
   cells 27 of 33, losing corner 113 at seed 1 (`main` settles it in its
   100th year) and settling corner 113 at seed 2.
4. No change: the 10 loops accepted as they are (documented, M4-57 still
   for the energy balance's mode).

### The owner's decision (2026-12-03)

Option 1 ("陸を外し減衰固定 (Recommended)"): L with the damping held, the
loss of corner 112 at seed 3 on 10,000 cells accepted; the plan below
approved as written.

### Found after the owner's decision: corner 48's periodic states

Implemented as decided (the branch's code reproduces the prototype's 864
and 405 lines, line for line), the new test of corner 48 at seed 4 found
that its loop settles at a deep water of 382.665 K, not the 385.615 K of
the loop without relaxation. Corner 48 at these obliquities has (at
least) two periodic states (the probe's state dumps, `dump/`,
`compare_dump.py`, `extra/proto_compare.rs`; maps in `out/M4-56/maps/`):
- at seed 4, 45°, e = 0.3 the loop without relaxation (22 years) settles
  with a cold equatorial band (its deep water 385.6 K) between warm bands
  at about 15–25° N and S
  (`corner48_s4_o45_e0.3_plain_annual_sea_level.png`, 386–428 K); the
  branch's accelerated loop (47 years) with a warm equatorial plateau and
  cooler middle and high latitudes (`…_branch_annual_sea_level.png`,
  383–424 K): the branch less the plain loop more than +5 K between about
  15° N and 5° S and below −5 K in bands at about 30–55° of latitude and
  towards the poles (`…_branch_less_plain.png`), up to 12.3 K, 5.7 K RMS,
  the global mean the same (409.364 K);
- on `main`, 13 of the 36 corner 48 loops that both `main` and the loop
  without relaxation settle already reach the other state (5.4 to 5.8 K
  RMS from it; at 45°, e = 0.3, seeds 1, 3, 5, 6 and 8 among them), and
  `main`'s unsettled last years at seeds 4 and 7 lie 5.7 and 5.8 K RMS
  from the plain loop's state, near the other.

Against `main`'s settled states (the runs both settle; the largest
difference of the annual mean sea-level temperature):

| Once accelerated (with L) | 864: runs moved to another state (> 0.01 K) | bounds planets | corner 48: of the loops the plain loop settles, at another state than its | corner 48 at 45°, e = 0.3, seeds 4 / 7 |
| --- | --- | --- | --- | --- |
| `main` | | | 13 of 36 | not periodic |
| damping held (decided) | 9: corner 48's 8 (at 45°, e = 0.6, seeds 1, 2, 3, 5, 6, 7; 45°, e = 0.0167, seed 4; 0°, e = 0.0167, seed 2: 5.4–18.4 K RMS, up to 52 K) and orbit 0 at seed 5, 0°, e = 0.6 (1.05 K, 0.05 K RMS) | 1: corner 113 s1 (3.4 K RMS) | 23 of 38 | the other state / the other state |
| damping released | 3: corner 48 at 45°, e = 0.3, seed 8 (5.8 K RMS), at 0°, e = 0.0167, seed 2 (18.4 K RMS), orbit 0 as above | 2: corners 113 s1, 114 s1 (3.4, 3.0 K RMS) | 14 of 38 | the plain loop's / the other state |
| damping off | 6 (corner 48: 5) | 1 (and corner 114 s1 lost) | 13 of 38 | the plain loop's / the other state |

Every other run that both settle is within 0.01 K of `main`'s (542 of
the 864 and 328 of the 405 bit for bit). So the held damping, beyond the
loss on 10,000 cells, moves 8 corner 48 loops that `main` settles at the
plain loop's state to the other one; the released damping moves 2 and
settles seed 4 at the plain loop's state. Asked again (the question of the
second report).

### The owner's second decision (2026-12-03)

"陸を外し減衰を解放 (Recommended)": L with the damping released (each
factor doubled back towards 1 every year, never halved, once the loop is
accelerated), replacing the first decision; the loss of corner 113 at seed
1 on 10,000 cells (which `main` settles in its 100th year) accepted. The
plan below is the released damping's.

### The plan

1. **The acceleration's values** (`coupling.rs`): once the loop is
   accelerated, the iterate is the drive (`12n` values), the state's
   nodes of the ocean (each ocean cell and each air node, in index order)
   and the deep water; the land's cells of the state take the year's own
   start (after the step, its damping, the partial years and the
   extrapolation). A function
   `accelerated_nodes(ocean: &[bool], state_len: usize) -> Vec<usize>`
   (the state's indices `j` with `j ≥ n` or `ocean[j]`) and
   `acceleration_weights(areas_sr, nodes)` (the drive's weights,
   each kept node's as now: twelve times its cell's area, twelve times the
   mean area of a cell for an air node, the deep water's twelve times the
   sphere's). On a planet without land the vector is today's, bit for bit
   (corner 48, every water world). The fixed points are the loop's: the
   land's start is the year's own, which a periodic state repeats.
2. **The damping released** (`energy_balance.rs`, `coupling.rs`):
   `StepDamping::apply_released(&mut self, end, stepped)` doubles each
   node's factor back towards 1 (as for a drift that keeps its sign,
   whatever the drift), forgets the drift, and scales each shift by the new
   factors (the scaling `apply` uses after its update, bit for bit); in the
   coupled loop, once accelerated (`overturning` and `relaxed_from_year`
   set), the step's damping is applied released, so that within
   `STEP_DAMPING_HALVINGS` (6) years every shift is whole. A periodic state
   (shift 0) is still left alone.
3. **Documentation**: `coupling` ("Relaxation", Anderson's acceleration:
   the values and the released damping, with this diagnosis and corner 48's
   periodic states; "Convergence": the off-box loops; "Cost": the history's
   size without the land's cells), `energy_balance` ("Damping": released in
   the accelerated coupled loop),
   `sea_surface` ("Limitations") and `lib.rs` (the bounds' lists) where they
   cite numbers that change; `docs/design-ja.md` (計算の流れ: the
   acceleration's values, "風を作る気温、海の翌年の初めの状態、深層水", the
   land left to its own year and step and the damping released, with the
   reasons); `CHANGELOG.md` (Changed, World-breaking).
4. **Tests** (written first; reference values from the probe's scans of
   `main` and by hand):
   - `a_dry_planet_s_accelerated_loop_settles` (`coupling/tests.rs`): the
     stage's loop of corner 16 at 90°, e = 0.0167, seed 7 (1,000 cells; on
     `main` not periodic after 100 years, 1.42 K, accelerated from year 6;
     the prototype 45 years), settled within a bound set from the measured
     years, its values finite; release builds only (a few seconds), as
     `a_dry_planet_s_coupled_loop_settles`.
   - `a_hot_water_world_s_accelerated_loop_settles`: corner 48 at 45°,
     e = 0.3, seed 4 (`main` 0.337 K after 100 years; the prototype 23
     years), the same way, at the periodic state the loop without
     relaxation reaches (its deep water 385.615 K).
   - `the_acceleration_leaves_out_the_land`: `accelerated_nodes` and
     `acceleration_weights` on a hand-made mask (land cells left out, every
     air node kept, the weights by hand).
   - `a_released_damping_doubles_back` (`energy_balance/tests.rs`): after
     two swings halve a cell's factor to 1/4, `apply_released` doubles it
     back to 1/2 and 1 through further swings and scales the shifts by it, a
     cell at 1 bit for bit (by hand, as
     `the_damping_halves_a_swinging_step`).
   - The CLI's `generate_prints_the_warnings_of_the_stages`: its planet,
     corner 48 at 45°, e = 0.3, seed 4, settles; the test takes the one
     planet of the 864 left, corner 16 at 90°, e = 0.3, seed 2 (one
     warning, its coupled loop's; its energy balance with the stage's `A`
     and `D` settles in 25 years), its comment updated.
   - The comments and bounds of the tests that quote numbers this changes
     (the dry planet's 24 years, the hottest orbit's 24, the oscillating
     loop's last change) checked against the branch; the recorded hashes and
     golden values recorded again after the invariant tests and the images
     pass (world-breaking).
5. **Evidence**: the probe's scans with the branch (the 864, the bounds
   planets at seeds 1 to 3, the hot water worlds on 10,000 cells), Earth's
   loop on 10,000 and 40,000 cells and the calibration tests; images in
   `out/M4-56/`: corner 16 at seed 7, 90°, e = 0.0167 and corner 48 at
   seed 4, 45°, e = 0.3, the largest monthly change of `main`'s last year
   and the branch's settled annual sea-level temperature, viewed.
6. **Follow-up M4-57** (draft, listed after this ticket): the energy
   balance's slow mode of corner 16 at seed 2, 90°, e = 0.3 (a factor of
   0.97 a year on a highland, above the extrapolation's ratio of 0.9).

## Acceptance criteria

- [x] Of M4-38's 864 planets at most 1 coupled loop not periodic after
      100 years (`main` 10): corner 16 at seed 2, 90°, e = 0.3, its energy
      balance's own slow mode (M4-57); every loop that `main` settles
      settles; measured with the probe on the branch.
- [x] Every planet of the bounds tests that settles at seeds 1 to 3 on
      `main` settles (all but corner 112 at seed 1 and corner 123 at seed
      2), every value finite; the bounds tests pass with their lists
      unchanged.
- [x] The 11 hot water worlds on 10,000 cells at seeds 1 to 3: at least 27
      of the 33 loops settle (`main` 27), every value finite; of the loops
      that `main` settles only corner 113 at seed 1 does not (the owner's
      second decision above).
- [x] Of the loops that both `main` and the branch settle, the states of at
      most 3 of the 864 and 2 of the bounds planets move by more than
      0.01 K (annual mean sea-level temperature; the prototype's measurement
      above), and corner 48 at 45°, e = 0.3, seed 4 settles at the periodic
      state of its loop without relaxation.
- [x] Earth's coupled loop (the Earth-parameter world of seed 1) on 10,000
      and 40,000 cells settles within its tests' bounds; Earth's
      calibration tests (`earth_is_calibrated_with_its_coupled_climate` and
      the others) pass with their bounds.
- [x] The new tests fail on `main` and pass on the branch; the golden
      values recorded again, stated as world-breaking in `CHANGELOG.md`.
- [x] Images of corner 16 and corner 48 (`out/M4-56/`) viewed and
      described.
- [x] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
cargo test --release -p kuniumi-sim bounds
cargo test --release -p kuniumi-cli warnings
```

The probe's scans (`out/M4-56/probe/mscan.sh` with `lists_warn.txt`,
`lists_bounds.txt` and `lists_hot10k.txt`) on the branch.

## Result

What was done:
- `coupling.rs`: once the loop is accelerated, Anderson's acceleration
  takes the drive, the ocean's nodes of the state (`accelerated_nodes`:
  the ocean cells and every air node, in index order) and the deep water,
  with `acceleration_weights(areas_sr, nodes)`; a land cell's start is the
  year's own. The step's damping is applied released
  (`StepDamping::apply_released`).
- `energy_balance.rs`: `StepDamping::apply_released` (each factor doubled
  back towards 1, the drift forgotten, the shifts scaled; the scaling
  shared with `apply`, bit for bit).
- Tests: `a_dry_planet_s_accelerated_loop_settles`,
  `a_hot_water_world_s_accelerated_loop_settles` (release builds),
  `the_acceleration_leaves_out_the_land`, `a_released_damping_doubles_back`;
  the CLI's `generate_prints_the_warnings_of_the_stages` on corner 16 at
  90°, e = 0.3, seed 2; `an_oscillating_loop_settles_relaxed`'s recorded
  last change, `the_hottest_orbit_settles_with_the_bounded_circulation`'s
  years (26), `a_dry_planet_s_coupled_loop_settles`'s comment (28 years);
  the golden values.
- Documents: `coupling` ("Relaxation": "The land and the damping", with the
  diagnosis and corner 48's periodic states; "Convergence"; "Cost"),
  `energy_balance` ("Damping"), `sea_surface` ("Limitations"), `lib.rs`
  (the bounds' lists), `docs/design-ja.md` (計算の流れ), `CHANGELOG.md`
  (Changed, World-breaking).
- Follow-up M4-57 (draft, in the refine commit).

Deviations from the plan:
- The owner's first decision (the damping held) was implemented, then
  replaced by the second (the damping released) after the new test of
  corner 48 found the held damping's other periodic state (above, "Found
  after the owner's decision").
- `acceleration_weights` takes the nodes only (the state's length is not
  needed: a node at or above `n` is an air node).

Evidence (release, this machine; the probe `out/M4-56/probe/` built from
the branch, `bin/branch`, by `sync_prop.sh` without the proposal; scans in
`scan/w_br`, `scan/b_br`, `scan/h_br`, state dumps in `dump/w_br`,
`dump/b_br`, `dump/c48_br`; every STAGE line the same as the prototype's
released damping, `scan/w_lx_rd`, `scan/b_lx_rd`, `scan/h7_lx_rd` and
`scan/h26_lx_rd`: 864 of 864, 405 of 405, 33 of 33):

1. Criterion 1 (the 864): 1 coupled loop not periodic after 100 years
   (`main` 10), corner 16 at seed 2, 90°, e = 0.3 (5.5 × 10⁻² K); every
   loop that `main` settles settles; the 9 others in 30 to 67 years
   (corner 16) and 23 and 41 (corner 48); 15,176 years summed (16,745);
   542 runs the same lines as `main`'s; the slowest increase corner 16 at
   seed 1, 0°, e = 0.3 (28 → 69 years); every value finite, every energy
   balance and moisture settled (863 runs without warnings).
2. Criterion 2 (the bounds planets): every planet settles at seeds 1 to 3
   but corner 112 at seed 1 and corner 123 at seed 2, as `main`; every
   value finite; 1,480, 1,416 and 1,383 years summed (1,460, 1,505,
   1,408); corner 114 at seed 1 in 92 years (48); Earth 16, 15 and 17
   (the same); the bounds tests pass with their lists unchanged (`mise run
   ci`, below).
3. Criterion 3 (10,000 cells): 27 of the 33 loops settle (`main` 27):
   corner 113 at seed 2 newly (86 years), corner 113 at seed 1 no longer
   (2.4 × 10⁻³ K after 100 years; `main` 100 years, settled); the others
   as `main` (corners 112 s1, s2, 114 s1–s3 not); every value finite.
4. Criterion 4 (Earth, the world of seed 1, `proto_fixed`): on 10,000
   cells 20 years, accelerated from year 14, 1.009 × 10⁻³ K from the loop
   run on to 10⁻⁵ K (30 years) (`main` 20, 9.92 × 10⁻⁴ K); on 40,000 cells
   25 years, accelerated from year 20, 4.45 × 10⁻⁴ K from the loop run on
   to 10⁻⁵ K (34 years) (`main` 25, 3.90 × 10⁻⁴ K, 37; `logs/earth*_branch.log`
   and `logs/earth10k_rd.log`); Earth's calibration and loop tests pass with their bounds
   (`out/M4-56/cal.log`, release): `earth_is_calibrated_with_its_coupled_climate`
   288.023 K, `P₂` −27.984 K, the worst band 4.45 K, 1.0966 m/yr, 23.75
   kg/m², the energy balance alone 288.014 K, −28.003 K, 3.66 K (M4-51's
   values to every digit printed); `earth_hydrological_cycle_is_calibrated`
   1.114 m/yr, 23.75 kg/m² (the same); `earth_reaches_its_coupled_periodic_state`
   25 and 20 years on 40,000 and 10,000 cells (bound 30);
   `the_coupled_state_is_within_the_tolerance_of_its_fixed_point` 4.45 ×
   10⁻⁴ K and the air 7.8 × 10⁻⁵ K from the loop run on to 10⁻⁵ K (bound
   10⁻³ K).
5. Criterion 5 (the states; `compare_dump.py`): of the loops both settle,
   the 864 within 0.01 K of `main`'s but 3 (corner 48 at 45°, e = 0.3, seed
   8, 5.8 K RMS, and at 0°, e = 0.0167, seed 2, 18.4 K RMS, at another
   periodic state; orbit 0 at seed 5, 0°, e = 0.6, 1.05 K, 0.05 K RMS), the
   bounds planets but 2 (corners 113 and 114 at seed 1, 3.4 and 3.0 K
   RMS); of the 38 corner 48 loops that also settle without relaxation 14
   at another state than that loop's (13 of 36 on `main`); corner 48 at
   seed 4 at the plain loop's state (0.000 K; deep water 385.615 K), at
   seed 7 at the other.
6. Criterion 6 (tests): `a_dry_planet_s_accelerated_loop_settles` and
   `a_hot_water_world_s_accelerated_loop_settles` fail on `main`'s code
   (the branch at 6e063e1, the tests alone: not periodic after 100 years,
   1.42 K and 0.337 K) and pass (45 years, relaxed from year 6, 4.9 ×
   10⁻⁴ K from the state of the loop without relaxation, which settles in
   38 years; 23 years, relaxed from year 4, deep water 385.615 K); the
   review's mutants of the branch (`target/review-m456/`): with the damping
   applied as before only the hot water world's test fails, with the land
   put back only the dry planet's (0.485 K); the two unit tests need the
   new functions. The golden values recorded again after the other tests
   passed and the maps were viewed: the relaxed loop 0xFC83_5FAD_E349_16CC
   (22 years), the hottest orbit 0xE74E_6DA1_40EB_CF71 (26 years), the
   coupled mixed layer 0xC7D3_7DE8_09FF_7515 (20 years), the stage's 30
   fields (`temperature_annual` 0x37B0_A464_A7B0_CB83), the CLI's 30
   climate fields; the CLI's 16 others unchanged.
7. Criterion 7 (images, `out/M4-56/maps/`, viewed):
   `corner16_s7_o90_e0.0167_height_km.png` (0–14 km): highlands up to
   12.6 km in scattered massifs, the seas at −8,000 m small basins;
   `…_main_last_change.png` (0–1.5 K): `main`'s last year changes only at
   two places on the equatorial highlands, about 120° W, 9° N (1.42 K) and
   weaker about 15° W, 2° N, nothing elsewhere;
   `…_released_annual_sea_level.png` (250–600 K, 274–451 K): warm poles
   (obliquity 90°), a cooler tropical belt with its coldest patches on the
   highlands; `…_released_less_main.png` (±5 K): zero but about the cell of
   120° W, 9° N, where the settled state lies up to 17.7 K below `main`'s
   last year. `corner48_s4_o45_e0.3_released_annual_sea_level.png`
   (370–440 K, 385.6–427.5 K): the cold equatorial band between warm bands
   at about 15–25° N and S, the same as the loop without relaxation's
   (`…_plain_annual_sea_level.png`; `…_released_less_plain.png` 0.000 K);
   `…_main_annual_sea_level.png`: `main`'s unsettled last year at the warm
   equator's state (382.7–424.2 K); the held damping's maps
   (`…_branch_*`, above) at the warm equator's. As expected: corner 16's
   change confined to the highlands the acceleration threw through the
   ramp, corner 48 at the plain loop's state.
8. Criterion 8: `mise run ci` passes on the branch at 60ca5fa (the code,
   tests and documents; `out/M4-56/ci1.log`, 31 min 57 s): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, the tests in debug
   (kuniumi-sim 750 passed) and release (744), 2,493 passed in all, 0
   failed, MSRV 1.85.0, cargo-deny (advisories, bans, licences and sources
   ok); again after the review's round 1 at 1b4f716 (`out/M4-56/ci2.log`,
   30 min 53 s): the same, debug 750 and release 744 passed, 0 failed.

Review: round 1 (APPROVE; the reviewer re-ran `mise run ci` at 182f429,
30 min 14 s, `out/review/M4-56/ci.log`, rebuilt 6e063e1 and two mutants,
compared the scans and the state dumps and regenerated the maps,
`out/review/M4-56/`): R1-1 (minor) M4-57 quoted the held damping's 6.7 ×
10⁻³ K for the loop left: 5.5 × 10⁻² K, the released damping's; R1-2
(minor) the Scope's "In" still described the held damping: the released
damping and the second decision; R1-3 (minor)
`the_coupled_state_is_within_the_tolerance_of_its_fixed_point`'s comment
without this ticket's figures: added, with the 10,000-cell state 1.009 ×
10⁻³ K from the loop run on to 10⁻⁵ K, just beyond the 10⁻³ K the comment
states (not asserted; 9.92 × 10⁻⁴ K on `main`); R1-4 (nit) the design's
"corner 16"/"corner 48": コーナー16, コーナー48; R1-5 (nit) the Crates line
named the stage's documentation, unchanged: the stage's golden values;
R1-6 (nit) the dry planet's test did not check which state it reaches: it
now runs the loop without relaxation too and asserts the two within
10⁻² K (4.9 × 10⁻⁴ K). `mise run ci` again after the fixes (criterion 8).

Follow-ups: M4-57 (draft; the energy balance's slow land mode of corner
16 at seed 2, 90°, e = 0.3).
