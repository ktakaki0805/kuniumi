# M4-51 The coupled loops newly unsettled off the bounds tests' box

- Status: done
- Milestone: M4
- Depends on: M4-49, M4-52
- Crates: kuniumi-sim (stages/climate: energy_balance (the balance step's sunlight) and its tests, the coupled loop's test of the dry planet in coupling/tests; the documentation of energy_balance, coupling, sea_surface and the stage, the bounds tests' documentation in lib.rs; the golden values and recorded hashes of the energy balance, circulation, ocean, sea surface, moisture, coupled loop and stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08, D-22

## Goal

The coupled loops of corner 16 that the refits of `A` and `D` unsettled
off the bounds tests' box settle again: the balance step no longer cycles
on the dry planet's mountains in the ramp of the snow's albedo.

## Scope

Found in M4-49's review (finding R1-1; M4-49's Result gives the numbers):
in the scan of ticket M4-38 (corners 16, 17, 19, 48, 49, 51, 64 and 96 of
the bounds tests and orbit 0 at obliquities 0, 45, 60 and 90° and
eccentricities 0.0167, 0.3 and 0.6, seeds 1 to 8, 1,000 cells, the
Climate stage's models) the coupled loops of corner 16 (1,500 km, the
gravity of the smallest bulk density, 8-hour days, a 90-day year,
2,500 W/m², no water, 0.1 bar; its only seas the cells at the sea level)
that are not periodic after 100 years rose from 24 (ticket M4-39's scan,
`out/M4-39/probe/scan_864/impl/all.txt`) to 30 with M4-49
(`out/M4-49/branch/scan/warn.all`): 8 newly unsettled (obliquity 45° at
e = 0.3 seed 1 and e = 0.6 seeds 5 and 8; 60° at e = 0.6 seed 2, e = 0.3
seed 5 and e = 0.0167 seed 8; 90° at e = 0.0167 seed 2 and e = 0.3 seed
3) and 2 newly settled (60° at e = 0.0167 seed 1, 90° at e = 0.3 seed 5).
With `main`'s code at c6ce2c1 (the sea surface without the overturning)
and M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400 W m⁻² K⁻¹ alone, 7 of the
8 do not settle either, nor do the 2 that M4-49 settles
(`out/M4-49/main/logs/corner16_new_ad.log`): the refit of `A` and `D`,
not the overturning, unsettles them. Corner 16's energy balance does not
settle in 25 of its runs, as before.

Found in M4-49's second review (finding R2-1): three hot water worlds of
the same scan that settled before M4-49 are not periodic after 100 years
with the overturning in the stage: corner 48 (1,500 km, 8-hour days, a
90-day year, 2,500 W/m², the most water, 0.1 bar) at obliquity 45° at
seeds 4 (e = 0.0167; 0.029 K in its last year) and 6 (e = 0.3;
1.8 × 10⁻³ K), and orbit 0 (Earth under 2,500 W/m² with 8-hour days and
0.1 bar) at obliquity 0° at seed 4 (e = 0.0167; 4.41 K; the CLI's
warnings test's planet since M4-49). `main`'s code with M4-40's `A` and
`D` alone settles them in 20, 23 and 67 years
(`out/M4-49/main/logs/noncorner16_new_ad.log`): the overturning, not the
refit. Since M4-52 (the equatorial easterly, the thermocline and `A` =
203.2 W/m², `D⊕` = 0.455 W m⁻² K⁻¹) all three settle, in 90, 81 and 42
years (M4-52's `out/M4-52/branch/scan/warn.all`).

In (refined, below; approved by the owner on 2026-12-03, "計画どおり承認"):
- Why corner 16's loops are sensitive to `A` and `D`, and why the hot water
  worlds do not settle (below, "The refinement").
- The remedy found: the balance step's sunlight without the land's snow
  feedback, in the energy balance's step that the energy balance alone, the
  sea surface alone and the coupled loop share (`EnergyBalance::annual_absorbed_w_m2`);
  so corner 16's energy balance, out of the draft's scope, settles too.
- The tests, the golden values (world-breaking), the documents.

Out:
- The coupled loops off the box that the coupled loop's relaxation and
  acceleration leave unsettled (below: corner 48 at 45°, e = 0.3, seeds 4
  and 7, newly unsettled by M4-52, and 8 of corner 16's): follow-up M4-56.
- The hot water worlds on finer grids (M4-46), Earth's loop (M4-47), the
  hot water worlds of the bounds tests under the easterly (M4-53, M4-54).

## Implementation notes

### The refinement (2026-12-03): a prototype

A scratch probe outside the repository (`out/M4-51/probe/`: `sync.sh`,
`git archive` of the branch with the stage's probe of M4-52, a probe of the
models one by one (`extra/proto_models.rs`: the energy balance with its own
and with the sea surface's `A` and `D`, the sea surface alone) and
env-controlled hooks and mutants (`hooks.py`); `scan_stage.sh` runs the
stage's `climate` of each planet of a list, `lists_warn.txt` M4-38's 864
planets, `lists_bounds.txt` the 135 bounds planets at seeds 1 to 3; scans
in `scan/`; `proposal.py` and `suite.sh` the suites with the change; release,
this machine). `main`'s scans reproduce M4-52's (`scan/c16_base`,
`scan/b_base`).

**`main`** (M4-52's scan, `out/M4-52/branch/scan/warn.all`): 35 coupled
loops of the 864 are not periodic after 100 years: corner 16's 32 (24 in
M4-39's scan, 30 in M4-49's), corner 48 at 45° and e = 0.3 at seeds 4 and
7 (0.337 and 0.300 K) and orbit 0 at 0° and e = 0.0167 at seed 5
(1.05 × 10⁻³ K), the last three newly unsettled by M4-52; corner 16's
energy balance does not settle in 25 runs. Of the bounds planets at seeds
1 to 3 corner 112 at seed 1 and corner 123 at seed 2 do not settle
(M4-53's).

**The dry planet.** With no water the sea level lies at the lowest surface,
−8,000 m: 38 to 56 cells of 1,000 (3.9–5.7 % of the area; seeds 1, 2, 3,
7 at 90°) are its seas, and its land stands up to 12.6–13.6 km above
them, where the lapse rate takes the surface into the snow's ramp
(263.15–273.15 K) though the sea-level temperatures are 290–400 K. Its air
column under 0.1 bar at 1.26 m/s² holds `C` = 7.98 × 10⁶ J m⁻² K⁻¹:
`C/B` = 44 days against the 90-day year (`z` = 2.04), so a land cell keeps
`e^{−z}` = 13 % of a shift of its start over the year.

**Corner 16's coupled loops are its energy balance's.** The coupled loop
runs the energy balance of the sea surface's `A` and `D`
(`SeaSurfaceParams::energy_balance`), not the stage's energy balance's
(202.8 W/m², 0.612). That energy balance alone (`proto_models`, the 96
runs of corner 16; `scan/ebad/`) does not settle in 31 runs at
(203.2, 0.455), 32 at M4-49's (203.0, 0.400), 24 at M4-39's (203.4,
0.561) and 25 at the energy balance's own: the coupled loops left
unsettled are the same runs, 29 of 32 on `main`, 29 of M4-49's 30 and 23
of M4-39's 24. The circulation, the sea surface's mixed layer and its
overturning on the few sea-level cells do not decide it (on the 9 runs
where the coupled loop fails and the energy balance settles, without the
relaxation 4 settle, by `β` alone 4, without the overturning 4, with one
layer 4; the other 5 fail in each).

**The balance step cycles on the mountains.** Without the step the
energy balance's own years settle in 87 to 145 years (6 runs, at the sea
surface's `A` and `D`); with it 5 of them do not settle within 1,000 years
(the sixth in 50). The partial years and the extrapolation play no part
(without the partial years every run the same, without the extrapolation
the same runs unsettled), and without the damping more runs cycle. Traced (seed 2, 45°,
e = 0.0167; `PROTO_STEPTRACE`): cells 663, 697 and 752, mountains in the
ramp, take shifts of +10.8 to +38.1 K on drifts of +0.05 to +0.31 K, the
next year undoes most of them (drifts of −7.8 to −31.8 K, the monthly means
changing by 20 to 47 K), and the cycle repeats every 4 to 5 years, the
damping halving once and doubling back once a cycle (M4-24's pattern).
With the land's snow one-way (T, below) the runs at e = 0.6 still cycle
upwards (seed 5, 90°: shifts of +20 to +22 K on drifts of +0.014 K at
cells 977, 969 and 964). The step's
sunlight `S(T + δ)` shifts the cell's whole seasonal cycle through the
ramp, as if the shifted cycle were the cell's next year: the snow's
feedback over the ramp's 10 K (`Q (α_ice − α_free) / 10 K`, about
20 W m⁻² K⁻¹ in a sub-step under 850 W/m²) exceeds `B` = 2.09 W m⁻² K⁻¹
over tens of kelvins, so that the monotone iteration crosses to the next balance far
away, while the cell keeps only 13 % of a shift of its start through its
year and returns to its own cycle. The design's rationale for the land
("陸の雪は両方向のままにします": its heat capacity is the same at every
temperature, so its shifted cycle is its next year; M4-31) holds only for
a cell that remembers its start; Earth's land forgets it within weeks
(`z` = 6.4).

**Remedies measured** (corner 16's 96 runs; M4-38's 864 planets; the
bounds planets at seeds 1 to 3):

| Remedy | Corner 16: energy balance unsettled (own / sea's `A`, `D`) | Corner 16: coupled loops unsettled | 864: coupled loops unsettled | Bounds planets |
| --- | --- | --- | --- | --- |
| `main` | 25 / 31 | 32 | 35 | 2 unsettled (M4-53's) |
| **N: no land snow feedback in the step** | **0 / 2** | **8** | **10** | **the same 2**; coupled years 1,460, 1,505, 1,408 (`main` 1,455, 1,484, 1,412) |
| T: the land's snow one-way, as the sea's ice (taken, never added) | 8 / 9 | 12 | 15 | corner 16 at seed 2 not periodic (11.4 K) |
| U: the damping's factor capped where the next drift undoes half the shift | (4 of 9 runs measured still cycle) | | | the test fires thousands of times a run |
| T, and the acceleration given up once it stalls, then `β` | 8 / 9 | 10 | 35 (corner 48 at 90°: 16, orbit 0: 7) | |
| T, and the same, then the plain loop | 8 / 9 | 10 | 78 | |
| No overturning on a planet without water | | 30 | | corners 80 and 82 at seed 1 not periodic |
| T with no overturning without water | | 16 | | corners 80 and 82 at seed 1 not periodic |

N, the step's sunlight `S_i(T + δ)` of a land cell taken at the snow of its
own sub-steps (`f(T̄_iks)`, not `f(T̄_iks + δ_i)`), its seas as now (ticket
M4-31: a shift takes ice from a sea but adds none):
- corner 16's energy balance settles in all 96 runs with its own `A` and
  `D` (25 unsettled on `main`) and in 94 with the sea surface's (31; the
  2 left at 2.96 × 10⁻³ and 3.98 × 10⁻³ K after 100 years);
- the 864: 10 coupled loops not periodic after 100 years (35): corner 16's
  8 (32; 6 newly unsettled, 30 newly settled; 7 of the 8 settle with the
  relaxation by `β` alone, in 40 to 63 years, or without relaxation, in
  24 to 68; the eighth, seed 2 at 90° and e = 0.3, in neither, at 9.6 ×
  10⁻³ and 3.0 × 10⁻³ K), corner 48
  at 45° and e = 0.3 at seeds 4 and 7 (as `main`: at seed 4 relaxed in
  year 4 after an early growth of the residual, then accelerated, its
  residual 0.3 to 11 K for 100 years; 22 years without the relaxation, 36 and 38 by `β`
  alone, 52 and 58 without the easterly); orbit 0 at seed 5 settles (98
  years); the three hot water worlds of the draft settle (90, 81 and 41
  years); every energy balance of the 864 settles (25 unsettled on
  `main`); 504 of the 864 runs end with the same years and last change as
  `main`'s (every run of corners 48, 49, 51, 64 and 96; 0, 9, 7 and 8 of
  the 96 of corners 16, 17, 19 and orbit 0);
- the bounds planets: every planet settles at seeds 1 to 3 but the same
  two as `main`'s, every value finite; 110 to 114 a seed the same as
  `main`'s; the energy balances in 778, 794 and 783 years summed (772,
  785, 775); corner 16's energy balance in 19, 25 and 19 years (14, 17,
  12), its coupled loop in 27, 38 and 24 (21, 17, 29); Earth's coupled loop
  16, 15 and 17 years (the same);
- Earth's energy balance (the Earth-parameter world of seed 1): 13 years on
  10,000 and on 40,000 cells as `main`, the mean of the monthly means
  290.290496 K and 290.049854 K (`main` 290.290496 K and 290.049855 K),
  with the sea surface's `A` and `D` 14 and 12 years (14 and 11); the bits
  change (world-breaking).
- The release suite of kuniumi-sim with N (`suite.sh`,
  `logs/suite_prop.log`): 725 passed, 13 failed, every failure a recorded
  value: the 8 golden fingerprints downstream of the energy balance (the
  energy balance's, the circulation's, the currents', the sea surface's,
  the moisture's, the coupled mixed layer's, the hottest orbit's, the
  stage's), the recorded hashes of `a_zero_length_skips_the_smoothing`,
  `the_stall_needs_the_overturning` and
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point`, and the
  step's sunlight by hand (`the_step_adds_no_sea_ice`,
  `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`, whose
  land cells now keep their snow); every bound passes (Earth's calibration,
  the slow planets, the bounds tests with their lists, corner 16 at seed 3
  in 19 years within its 20). The CLI's golden fields change too
  (`generate_golden_fingerprints`,
  `generate_without_erosion_steps_keeps_the_relief_of_the_crust_stage`).

### The owner's decision (2026-12-03)

The plan below approved as it stands ("計画どおり承認"): N in the step that
the three models share (the sea's rule of M4-31 unchanged), the design's
計算の流れ rewritten on the land's snow, the golden values recorded again
(world-breaking, with its `World-breaking:` line and the changelog's
entry), the 10 loops left to M4-56.

### The plan

1. **The step's sunlight** (`EnergyBalance::annual_absorbed_w_m2`,
   `energy_balance.rs`): for a land cell the ice fraction of each sub-step
   at its own mean temperature, `f_ik(T̄_iks − Γ z_i)` without `δ_i`; the
   sea's rule unchanged. `S(T + δ) − S(T)` is then 0 on land and the step
   on land is linear in `δ`; the iteration stays monotone (`S` does not fall
   as `δ` rises) and a periodic state still gives `δ = 0`, so the fixed
   points are the model's own years', as before. The sea surface's and the
   coupled loop's steps go through the same function.
2. **Documentation**: `energy_balance` ("The step's sea ice" becomes "The
   step's snow and sea ice", with this diagnosis; "The sub-steps'
   temperatures" and the limits where their numbers change;
   `annual_absorbed_w_m2`), `coupling` (corner 16's loops), `climate.rs`
   and `lib.rs` where they cite numbers that change; `docs/design-ja.md`
   (計算の流れ: "陸の雪は両方向のままにします" replaced by the land's snow
   held in the step, with the reason); `CHANGELOG.md` (Changed,
   World-breaking).
3. **Tests** (written first; reference values by hand or from the probe's
   scans of `main`):
   - `the_step_adds_no_sea_ice` becomes `the_step_moves_no_snow_and_adds_no_sea_ice`:
     the land cell keeps `f` = 0.5 at both shifts (by hand; `main`: 0.6 and
     0.4), the seas as before, `S` still non-decreasing in the shift.
   - `a_dry_planet_s_mountains_settle`: corner 16 at obliquity 45°,
     e = 0.6, seed 1 (1,000 cells; the energy balance with its own `A` and
     `D` not periodic after 100 years on `main`, the step cycling):
     `assert_stable_periodic_state`, within a bound set from the measured
     years; and the same planet's energy balance with the sea surface's `A`
     and `D` at seed 2, 45°, e = 0.0167 (cells 663, 697, 752 above; not
     periodic within 1,000 years on `main`).
   - A coupled loop of corner 16 that `main` leaves unsettled and N settles
     (the stage's `climate`, 1,000 cells; one of the 30 newly settled, in
     release if debug is too slow), its years bounded.
   - `a_mountain_in_the_snow_ramp_settles` (corner 16 at seed 3): its bound
     of 20 years checked against N's 19 (comment updated).
   - `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`:
     its hand computation with the land's snow unshifted.
   - The recorded hashes (`a_zero_length_skips_the_smoothing`,
     `the_stall_needs_the_overturning`,
     `earth_s_loop_with_the_overturning_keeps_the_freezing_point`) recorded
     again after checking that each test's own claims (years, relaxation)
     still hold, with their measured values in the comments; every comment
     that quotes a number this changes, updated.
   - The golden values recorded again after the invariant tests and the
     images pass (world-breaking).
4. **Evidence**: the probe's scans with the branch (`sync.sh` on the
   branch): the 864 and the bounds planets at seeds 1 to 3, the corner 16
   energy balances; images in `out/M4-51/`: corner 16's annual surface
   temperature and snow cover on `main` and the branch (seed 2, 45°,
   e = 0.0167, the cycling mountains), viewed.
5. **Follow-up M4-56** (draft, listed after this ticket): the coupled loops
   off the box that the relaxation and Anderson's acceleration leave
   unsettled where the plain loop or `β` alone settles them (corner 48 at
   45°, e = 0.3, seeds 4 and 7; 7 of corner 16's 8 under N).

## Acceptance criteria

- [ ] Corner 16's coupled loops in M4-38's 864-planet scan: at most 24 not
      periodic after 100 years (M4-39's scan; `main` 32), measured with the
      probe on the branch.
- [ ] Corner 16's energy balance in the same scan settles in every run with
      its own `A` and `D` (`main`: 25 unsettled), and with the sea
      surface's in at least 94 of 96 (31).
- [ ] The three hot water worlds of the draft (corner 48 at 45°, seeds 4 at
      e = 0.0167 and 6 at e = 0.3; orbit 0 at 0°, seed 4) settle.
- [ ] Every planet of the bounds tests settles at seeds 1 to 3 as on
      `main` (all but corner 112 at seed 1 and corner 123 at seed 2,
      M4-53's), every value finite; the bounds tests pass with their lists
      unchanged.
- [ ] Earth's energy balance on 10,000 and 40,000 cells (seed 1) within
      its tests' bounds, its global mean within 10⁻³ K of `main`'s; Earth's
      calibration tests (`earth_is_calibrated_with_its_coupled_climate` and
      the others) pass with their bounds.
- [ ] The new tests above fail on `main` and pass on the branch; the golden
      values recorded again, stated as world-breaking in `CHANGELOG.md`.
- [ ] Images of corner 16 (`out/M4-51/`) viewed and described.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim energy_balance
cargo test --release -p kuniumi-sim bounds
```

The probe's scans (`out/M4-51/probe/scan_stage.sh` with `lists_warn.txt`
and `lists_bounds.txt`) on the branch.

## Result

What was done:
- `EnergyBalance::annual_absorbed_w_m2` (`energy_balance.rs`): a land
  cell's ice fraction at each sub-step's own mean temperature, so that the
  balance step's sunlight `S(T + δ)` takes no snow feedback on land; a
  sea's rule of M4-31 unchanged. The energy balance alone, the sea surface
  alone and the coupled loop share it.
- Tests: `the_step_adds_no_sea_ice` → `the_step_moves_no_snow_and_adds_no_sea_ice`
  (the land keeps `f` = 0.5 at both shifts, by hand; its `S` the same at
  every shift, bit for bit); `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures`
  (the land's albedo unshifted in the hand computation);
  `a_dry_planet_s_mountains_settle` (new; corner 16 at 45°, e = 0.6, seed
  1, its own `A` and `D`, and at 45°, e = 0.0167, seed 2, the sea
  surface's; `assert_stable_periodic_state_with`, the helper generalised
  to the energy balance's parameters); `a_dry_planet_s_coupled_loop_settles`
  (new; the stage's loop of corner 16 at 45°, seed 2; release builds);
  `a_mountain_in_the_snow_ramp_settles`'s comment (19 years);
  `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (below,
  deviations); the golden values and recorded hashes.
- Documents: `energy_balance` ("The step's snow and sea ice", with the
  diagnosis; `annual_absorbed_w_m2`; the monotone iteration's paragraph),
  `coupling` ("Convergence": corner 16's loops), `sea_surface`
  ("Limitations": the off-box scan), `climate.rs` (corner 16's energy
  balance), `lib.rs` (the bounds' lists: the scan with the change),
  `docs/design-ja.md` (計算の流れ: the land's snow held in the step, with
  the reason and the numbers), `CHANGELOG.md` (Changed, World-breaking).
- Follow-up M4-56 (draft, in the refine commit): the 10 loops off the box
  that the relaxation and the acceleration leave unsettled.

Deviations from the plan:
- `earth_s_loop_with_the_overturning_keeps_the_freezing_point`: on Earth's
  1,000 cells at seed 3 without the friction of the grid the loop now
  stalls in year 12 (it did not since M4-49) and, accelerated, settles in
  23 years, 7.7 × 10⁻⁴ K from the loop with `β` = 1 (27 years, never
  relaxed, as before); the test's bit-for-bit equality of the two (true
  only where the loop does not stall, as its comment said since M4-48)
  becomes the stall's first relaxed year (13) and a bound of 2 × 10⁻³ K
  between them, the `β` = 1 loop's hash recorded again. With the friction
  (the test's main case) 18 years, never relaxed, as before.

Evidence (release, this machine; the probe `out/M4-51/probe/` built from
the branch (`bin/branch`), its scans in `scan/br_warn`, `scan/br_bounds`
and `scan/ebad/branch.txt`, every line the same as the prototype N's
(`scan/w_N`, `scan/b_N`: 864 of 864, 405 of 405); maps in
`out/M4-51/maps/`; suites in `out/M4-51/`):

1. Criterion 1 (corner 16's coupled loops, at most 24): 8 of the 96 not
   periodic after 100 years (`main` 32): 2 left from `main` (seed 4 at
   0°, e = 0.3; seed 7 at 90°, e = 0.0167) and 6 newly unsettled (seed 2
   at 90°, e = 0.0167 and 0.3; seed 3 at 0°, e = 0.0167; seed 4 at 90°,
   e = 0.0167; seed 6 at 0°, e = 0.0167; seed 7 at 45°, e = 0.3), 30
   newly settled; 7 of the 8 settle by `β` alone or without relaxation
   (M4-56). Of the 864: 10 not periodic (35), the other 2 corner 48 at
   45°, e = 0.3, seeds 4 and 7 (as `main`); 854 without warnings.
2. Criterion 2 (corner 16's energy balance): every run of the 96 settles
   with its own `A` and `D` (`main` 25 not periodic), 94 with the sea
   surface's (31; the 2 left at 2.96 × 10⁻³ and 3.98 × 10⁻³ K after 100
   years) (`scan/ebad/branch.txt`); every energy balance of the 864
   settles.
3. Criterion 3 (the draft's three hot water worlds): corner 48 at 45° at
   seed 4 (e = 0.0167) in 90 years and seed 6 (e = 0.3) in 81, orbit 0 at
   0° at seed 4 in 41 (`main` 90, 81, 42); orbit 0 at seed 5 settles too
   (98 years; `main` not periodic, 1.05 × 10⁻³ K).
4. Criterion 4 (the bounds planets): the 405 runs at seeds 1 to 3
   (`scan/br_bounds`): every planet settles but corner 112 at seed 1 and
   corner 123 at seed 2, as `main` (M4-53's), every value finite, 403
   without warnings; the coupled loops in 1,460, 1,505 and 1,408 years
   summed (`main` 1,455, 1,484, 1,412), the energy balances in 778, 794
   and 783 (772, 785, 775), corner 16's energy balance in 19, 25 and 19
   (14, 17, 12) and its loop in 27, 38 and 24 (21, 17, 29), Earth's loop
   16, 15 and 17 (the same); 110 to 114 runs a seed the same as `main`'s.
   The bounds tests pass with their lists unchanged (empty), release and
   debug (`rel1.log`, `ci1.log`).
5. Criterion 5 (Earth): the energy balance of the Earth-parameter world of
   seed 1 in 13 years on 10,000 and on 40,000 cells as `main`, its mean of
   the monthly means 290.290496 and 290.049854 K (`main` 290.290496 and
   290.049855 K); with the sea surface's `A` and `D` 14 and 12 years (14
   and 11). `earth_is_calibrated_with_its_coupled_climate` (40,000 cells,
   `out/M4-51/cal.log`): 288.023 K, `P₂` −27.984 K, the worst band 4.45 K,
   1.0966 m/yr, 23.75 kg/m², the energy balance alone 288.014 K, −28.003 K,
   3.66 K: M4-52's values to every digit printed;
   `earth_hydrological_cycle_is_calibrated` 1.114 m/yr and 23.75 kg/m²
   (as M4-52's).
6. Criterion 6 (tests): the four tests above fail on `main` (06ebd78:
   `the_step_moves_no_snow_and_adds_no_sea_ice` and
   `the_step_takes_its_sunlight_at_the_sub_steps_mean_temperatures` on the
   land's shifted snow; `a_dry_planet_s_mountains_settle` not periodic
   after 100 years, 0.969 K; `a_dry_planet_s_coupled_loop_settles` not
   periodic after 100 years, 0.598 K, relaxed from year 8) and pass on the
   branch (16 and 19 years, 30 more years without the step moving the
   states by 3.06 × 10⁻⁴ and 1.01 × 10⁻⁵ K; the loop in 24 years, relaxed
   from year 9, its sea-level temperatures within 252.5–424.7 K). The
   golden values recorded again after the release suite passed but for
   them and the maps were viewed: the energy balance 0xA6A7_9FBB_ABD2_83C7
   (13 years), the circulation 0x03A3_84A5_51C4_0B11 and unsmoothed
   0xE0E2_1E03_C58D_9DE4, the currents 0x3CDB_BD39_0191_2B73, the sea
   surface 0xC3EC_EC15_407F_AE4F (17 years; 16 before), the moisture
   0xC2CE_ACEB_586C_2052, the coupled mixed layer 0x207D_E07C_18E9_B938
   (20 years), the hottest orbit 0x3FB8_68E2_A568_A35D (24 years), the
   stall's guard 0x15BE_801C_1306_1490 (28 years, never relaxed, as
   before), Earth's 1,000-cell loops 0xF952_63E1_D935_1E44 (18 years) and
   0x6393_6579_D890_7724 (27), the stage's 30 fields (`temperature_annual`
   0x3F7A_A1A4_EA8E_10DD) and the CLI's 30 climate fields
   (`temperature_annual` 0x45A0_FE3C_1530_C7F0); the relaxed loop's, the
   CLI's 16 other fields and its sea level unchanged.
7. Criterion 7 (images, `out/M4-51/maps/`, corner 16 at 45°, e = 0.0167,
   seed 2, 1,000 cells, viewed): `height_km.png` (0–14 km above the sea
   level): the seas at −8,000 m scattered basins and the polar caps, the
   land 1.8 to 13.6 km above them, the highest massif at about 60–90° E,
   0–25° S; `eb_change_main.png` (0–5 K, the largest monthly change of the
   last of 100 years of the energy balance with the sea surface's `A` and
   `D` on `main`): about six cells on the southern flank of that massif,
   near 85° E, 20° S, up to 4.8 K, nothing elsewhere; `eb_snow_main.png`
   and `eb_snow_branch.png` (the annual mean of the snow's fraction, 0–1):
   a snow-free equatorial belt, winter snow poleward of 30–40° (0.2–0.6),
   snow the year round on the massif, the two nearly alike;
   `eb_surface_annual_branch.png` (220–420 K): warm lowlands near the
   equator up to 378 K, the cold massif at 216 K and its ridge to the
   south-east, cooler poles; `eb_surface_annual_branch_less_main.png`
   (±5 K): zero everywhere but the cycling cells, where the branch's
   periodic state lies up to 1.64 K below `main`'s last year (one cell over
   1 K); `coupled_surface_annual_branch.png`: the coupled loop's the same
   pattern. As expected: the change is confined to the mountains the step
   cycled on.
8. Criterion 8: `mise run ci` passes on the branch at cda8f4f (the code,
   tests and documents; `out/M4-51/ci1.log`, 30 min 51 s): fmt, clippy
   `-D warnings`, rustdoc, the browser build's lints, the tests in debug
   (kuniumi-sim 746 passed) and release (740), 0 failed, MSRV 1.85.0,
   cargo-deny (advisories, bans, licences and sources ok); again after
   the review's round 1 at 16f2a9c (`out/M4-51/ci2.log`, 31 min 20 s):
   the same, debug 746 and release 740 passed, 0 failed.

Review: round 1 (APPROVE; the reviewer re-ran `mise run ci` at 89d1905,
built its own probes of the branch and of `main` and reproduced the 864
and the 405 runs line for line, the corner 16 energy balances, Earth's
energy balance and calibration, the four tests on 06ebd78 and HEAD, three
mutants of the land rule (caught by the octahedron's hand test) and the
maps, `out/review/M4-51/`): R1-1 (minor) the design's new passage placed
between M4-31's rule and M4-31's own results, which then read as M4-51's:
moved after them, before the frozen seas' partial years; R1-2 (minor)
`lib.rs` and `sea_surface` said the plain loop would settle all 10 loops
left, true of 9 (corner 16 at seed 2, 90°, e = 0.3 settles in neither):
reworded as `coupling` has it; R1-3 (minor) the stated reason (land
forgets its start) fails under a thick atmosphere, to which the rule
applies too (10 bar at 1.26 m/s²: `C/B` about 12 years): stated in
`energy_balance` and the design, with the measurement that makes it
acceptable (the 10-bar dry corners 80–83 and 88–91, land in the ramp, the
same energy-balance years at seeds 1 to 3 and the same coupled years but
corner 82's at seed 2, one fewer; `scan/b_base` against `scan/br_bounds`);
R1-4 (nit) the Crates line completed; R1-5 (nit)
`a_mountain_in_the_snow_ramp_settles` now at 19 years against its bound
of 20: reported to the owner, no change.

Follow-ups: M4-56 (draft; the coupled loops off the box that the
relaxation and the acceleration leave unsettled: corner 48 at 45°,
e = 0.3, seeds 4 and 7, and corner 16's 8, 7 of which settle by `β` alone
or without relaxation; listed after this ticket).
