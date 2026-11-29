# M4-44 The Ekman overturning on the hot, fast water worlds: the upwelled water and the coupling

- Status: done
- Milestone: M4
- Depends on: M4-42
- Crates: kuniumi-sim (stages/climate: sea_surface, sea_surface/overturning, sea_surface/two_layer, coupling)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

With the Ekman overturning of M4-36 (and the solver fallbacks of M4-42)
the upwelled water rises from a deep water no colder than the planet's
coldest annual-mean water, and the coupled loop with the overturning is
accelerated once relaxed, so that more of the planets of the bounds tests
settle (M4-45 the rest, then M4-43 the Climate stage with the overturning).

## Scope

Split from M4-42 by the owner (2026-11-29; M4-42's "The refinement" gives
the prototype's numbers, its "The owner's decision" the split): M4-42 the
solver fallbacks, this ticket the rest of M4-42's scope before the split.

In:
- **The upwelled water's temperature on planets without frozen seas.** The
  water rises at `θ − κ (θ − T_fz)` (M4-05's law), so strong upwelling
  relaxes a 400 K ocean towards 271 K: M4-40's coldest-water variant
  (`T_fz` where the sea freezes, as on Earth, bit for bit), Zebiak &
  Cane's thermocline (M4-41's `T_sub(h)`) or another law, chosen with the
  owner in the refinement. M4-42 measured the variant with the fallbacks:
  126, 126 and 128 of the 135 planets settle (124, 124, 127 without it),
  corners 120–122 settle, but orbit 0 (an ocean never colder than 750 K)
  then drifts with the variant's reference a year late (2.5 to 85 K).
- **The coupling of strong upwelling.** Whatever the loop needs to settle
  where the overturning upwells hundreds to thousands of sverdrups. M4-42
  found the cause: with the circulation held the sea surface is periodic,
  and without the balance step most hot water worlds settle, but with it
  each year's sea surface reaches the periodic state of that year's
  circulation, which is too sensitive to it for the drive's relaxation
  (`β` down to 0.03, Aitken's dynamic relaxation); turning the step off
  once relaxed slows the planets that need it (corners 17, 19, 49, 51, 80;
  57 and 59 with their frozen seas). Corners 57 and 59 at seed 1 also
  change slowly and monotonically, never relaxed.
- The coupled loops of the bounds planets measured with the stage's `A`
  and `D` and with those of M4-40's fit (203.0 W/m², 0.400 W m⁻² K⁻¹).

Out:
- The planets the deep water and the acceleration leave unsettled
  (corners 112–115 and 122 at seeds 1 and 2, the slow mode of corners 57
  and 59 at seed 1): M4-45 (the owner's decision, below).
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.

## Implementation notes

Refined from M4-42's findings and a prototype of this ticket (below). The
stage keeps the overturning off until M4-43, so its worlds are unchanged
unless a fix also touches the path without the option (to be stated, with
its golden values, if so). The owner chose option 1 of "The question to
the owner" (below, "The owner's decision"); the plan is its.

### The refinement (2026-11-30): a prototype

A patched copy of `main` at fb1a048 under the git-ignored
`out/M4-44/proto/` (`prototype.patch`, `README.txt`, the binaries in
`bin/`, the scans in `scan_bounds/<tag>/s<seed>/all.txt`, the probes in
`matrix/`, the traces in `traces/`, Earth's runs in `logs/`; release, this
machine, 12 to 16 runs at a time). It keeps the hooks of M4-42's prototype
(but `PROTO_FALLBACK`, landed in M4-42) and adds the reference's variants
(`PROTO_DEEP_ANNUAL`, `PROTO_DEEP_FIXED`, `PROTO_DEEP_SINK`,
`PROTO_DEEP_VALUE`), Anderson's acceleration of the coupled loop
(`PROTO_AA`, `PROTO_AAJ`, `PROTO_DEEP_AA`, `PROTO_AAJ_GUARD`,
`PROTO_AAJ_PLAIN`, `PROTO_AAJ_AFTER`) and `PROTO_NODAMP` (its
`README.txt`). Its probe `proto_loop` on main's code reproduces M4-42's
scan of the fit at seed 3 bit for bit (the state hashes of all 135
planets). "The fit" is M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400
W m⁻² K⁻¹, "the stage" the stage's 203.4 and 0.561; "settled" counts the
loops periodic within `MAX_YEARS` of the 135 planets of the bounds tests
(Earth, the 128 corners, the 6 orbit planets; 1,000 cells), the years are
summed over them, and a planet's number in brackets is its last change.

#### A. The upwelled water's reference

The upwelled water rises at `T_sub = θ − κ (θ − T_d)`, with the deep
water's temperature `T_d` in place of `T_fz` in every term of the
overturning (the prototype: `T_d` for the year from the monthly means of
the year before, of the energy balance's state in year 1; at least
`T_fz`).

| `T_d` | the fit, seeds 1 / 2 / 3 | years |
| --- | --- | --- |
| `T_fz` (main) | 124 / 124 / 127 | 2,695 / 2,511 / 2,680 |
| M: the coldest monthly mean of an ocean cell (M4-40's variant) | 126 / 126 / 128 | 2,537 / 2,282 / 2,669 |
| M, at most `T_c` = 647.096 K | 127 / 126 / 128 | 2,519 / 2,282 / 2,668 |
| Y: the coldest annual mean of an ocean cell, at most `T_c` | 127 / 129 / 129 | 2,301 / 2,143 / 2,311 |

At the stage Y settles 126, 129 and 129 (main 125, 125, 127; M 126, 126,
128). Y loses no planet that settles with `T_fz`; M loses orbit 0 (at
seeds 1 and 3 at the fit, at every seed at the stage). Earth's coldest
water lies under ice, so its `T_d` is `T_fz` with either law and its loop
is bit for bit (1,000 cells, seeds 1 to 3: the state hashes; 40,000 cells,
seed 1, the fit, without the moisture: the coldest annual mean 244.4–256.9
K and the coldest monthly mean 223.5–235.8 K over its 56 years, every
year's trace and the state's numbers, 288.030 K, `P₂` −27.984 K, 1.90 PW
at 10° N, the equator of the large ocean at 24.29 °C, identical to main's,
with Y and the acceleration below too, `logs/fit40k_*.log`). M leaves every
planet with a frozen month bit for bit; Y moves those whose coldest
annual mean is above `T_fz` though some month freezes (corners 57 and 59).

- **The reference's slow mode.** A year late, `T_d` follows the coldest
  water, which on a strongly upwelling ocean follows `T_d`: corner 112
  (1,500 km, 10 bar, 8-hour days, a 90-day year, all ocean, 2,500 W/m²)
  at seed 3 under M from 355.1 K in year 1 to 374.1, 382.0, 386.6, 389.0,
  390.8 and 393.5 K in years 2, 5, 10, 20, 30 and 50 (`traces/
  c112_s3_deep.txt`), and after 300 years it wanders between 394.5 and
  395.0 K, its loop still changing by 0.50 K. Held at 394.4 K (`PROTO_
  DEEP_VALUE`) the loop settles in 99 years, at 390 K in 100, at 380 K
  not (18 K after 100 years): the contrast `θ − T_d` sets the gain of the
  upwelling's feedback on the circulation, and the slow approach keeps it
  large. Orbit 0 (obliquity 90°, e = 0.99, 2,500 W/m², 8-hour days,
  0.1 bar) at seed 3 under M at most `T_c`: from 647.10 K (years 1 to 3)
  its `T_d` falls to 640.3, 634.1, 601.3 and 572.2 K in years 10, 20, 100
  and 300, its loop still changing by 0.26 K after 300 years. Under
  Y its coldest annual mean lies above `T_c` and `T_d` stays at `T_c`:
  it settles at every seed.
- **Other laws measured** (the problem planets: corners 48, 50, 57, 59,
  112–115, 120–122, orbit 0): `T_d` from the energy balance's state,
  held (the coldest water of a climate without the ocean's heat
  transport; corner 112 355.1 K against the 394 K above), settles no more
  (3, 2 and 4 of the 12 at seeds 1 to 3, M 3, 3 and 5) and leaves the hot
  water worlds further from it (corner 112 at seed 1 36 K against M's
  0.21 K); the coldest water where it sinks (`δ < 0`) is
  the coldest water on these all-ocean planets (corner 112 389.2 K against
  389.4 K in year 20) and settles no more. Zebiak & Cane's `T_sub(h)`
  needs M4-41's thermocline and cannot be measured before it.

#### B. The coupling of strong upwelling

At the fit, seed 3 unless said:

- **Anderson's acceleration** of the relaxed loop (D. G. Anderson 1965,
  "Iterative procedures for nonlinear integral equations", J. ACM 12,
  547–560; H. F. Walker & P. Ni 2011, "Anderson acceleration for
  fixed-point iterations", SIAM J. Numer. Anal. 49, 1715–1735), with M:
  of the drive alone it helps no planet (the sea surface's state carries the
  year's memory); of the joint vector (the drive, the state at the start
  of the year and `T_d`, each year's map from the drive and the state to
  the year's air temperatures and the next start after the step, its
  damping, the partial years and the extrapolation) it settles corners
  48, 50, 113, 115 and 120–122 at some settings, but unguarded it is
  erratic: with mixing 1 it loses corners 82 and 88 at seed 1 with M and
  corner 51 at seed 1 with Y, which settle without it, and its outcome on
  corners 112–115 changes with the depth and the mixing (`matrix/`).
- **Guarded, with Y** (A2: depth 5, mixing 0.5, the history cleared and the plain
  relaxation 0.2 taken when the weighted residual exceeds twice the year
  before's; a proposal not finite or below half the smallest temperature
  refused):

  | Y and A2 | seeds 1 / 2 / 3 | years | not settled |
  | --- | --- | --- | --- |
  | the fit | 130 / 134 / 135 | 2,027 / 1,890 / 1,843 | s1: corners 112 (0.61 K), 113 (4.9 × 10⁻³ K), 114 (1.2 K), 57 (0.46 K), 59 (0.45 K); s2: corner 112 (1.9 × 10⁻² K) |
  | the stage | 129 / 134 / 135 | 2,073 / 1,756 / 1,732 | s1: corners 112 (0.28 K), 113 (4.6 K), 115 (4.6 K), 122 (1.9 × 10⁻² K), 57 (7.8 × 10⁻³ K), 59 (5.6 × 10⁻³ K); s2: corner 112 (1.1 × 10⁻² K) |

  No planet that settles with main's code (M4-42's scans) fails with it.
  Started also after 20 unsettled years in loops never relaxed (A3) it
  settles corners 57 and 59 at seed 1 (in 51 years), but loses them at
  seed 3 (3.1 and 0.46 K), which settle without it; with M instead of Y
  (A4) it loses corner 82 at seed 1 and corners 57, 59 and orbit 0 at seed
  3. Without the overturning (the stage's sea surface, A2's acceleration)
  it shortens the loops (1,262, 1,190 and 1,229 years summed against
  1,479, 1,239 and 1,492) but loses corner 51 at seed 2 (4.5 × 10⁻² K), so
  it would act with the overturning only.
- **Not the cause** (with M): neither the step's damping nor the
  extrapolation (without them corners 48, 50, 112–115 still change by
  0.35 to 23 K); relaxing the drive and the state together by 0.2 leaves
  them at 5.8 × 10⁻³ to 0.17 K after 100 years.

#### C. What is left

The hot water worlds of 10 bar and 8-hour days, corners 112–115, settle
at seed 3 but not at every seed, and the slow monotone mode of corners 57
and 59 at seed 1 (never relaxed, its change falling by about 4 % a year:
0.46 K after 100 years) settles only with the acceleration started late,
which costs them seed 3. No combination measured settles every planet at
every seed; held at its own fixed point the reference settles corner 112
(above), so solving `T_d` with the year (for example in the balance step,
whose annual operator would take the coldest cell's shift as a rank-one
column) and a more robust accelerator are the open directions.

### The question to the owner

The ticket's first criterion (every planet settles) is not met by any
combination measured. Options (the recommended first):

1. **Land Y and the guarded acceleration (A2) with the overturning only,
   and split the rest:** this ticket's first criterion narrowed to the
   measured counts (at least 130, 134, 135 at the fit and 129, 134, 135 at
   the stage, no planet lost, every value finite), the planets left
   (corners 112–115, 122, 57 and 59 at seeds 1 and 2) to a new draft
   M4-45 (depends on M4-44), on which M4-43 then depends.
2. **Land Y alone** (127, 129, 129 at the fit; 126, 129, 129 at the
   stage), the coupling (the acceleration included) to M4-45.
3. **M instead of Y** (M4-40's variant: physically the winter's water from
   which deep water forms, but orbit 0 never settles without an
   acceleration started late, which loses other planets), otherwise as 1.
4. **Keep researching in this ticket** until every planet settles (`T_d`
   in the balance step, other accelerators); no estimate of the effort.

### The owner's decision (2026-11-30)

**Option 1**: this ticket implements and lands Y (the coldest annual-mean
water, at least `T_fz` and at most 647.096 K) and the guarded Anderson
acceleration, the latter only in the relaxed loop with the overturning on;
its first criterion is narrowed to the measured counts (the fit 130, 134,
135; the stage 129, 134, 135; no planet lost that settles on `main`; every
value finite); the planets left go to a new draft M4-45 (depends on
M4-44), on which M4-43 now depends (the refine commit).

### The plan (option 1)

**The deep water** (`sea_surface.rs`, `sea_surface/overturning.rs`,
`sea_surface/two_layer.rs`):

```rust
impl SeaSurfaceModel {
    /// As `from_stress`, with the deep water's temperature `deep_water_k`
    /// (K, at least `T_fz`) in place of `T_fz` in the Ekman overturning's
    /// upwelled water; `from_stress` takes `T_fz`, bit for bit.
    pub fn from_stress_with_deep_water(balance, params, ocean_params, grid,
        transport_m3_s, stress, deep_water_k: f64) -> Self;
    /// `T_d` of the model (`T_fz` without the overturning).
    pub fn deep_water_k(&self) -> f64;
}
/// `T_d = min(max(T_fz, min over the ocean cells of the annual mean of
/// `sea_level_k`), T_c)`, `T_c` the circulation's bound 647.096 K.
pub fn deep_water_k(ocean: &[bool], sea_level_k: &[Vec<f64>; MONTHS],
    params: &SeaSurfaceParams) -> f64;
```

- Every term of the overturning takes `T_d`: the right-hand side
  `(c_i + δ_i) T_d`, the rank-one return's constant, `Overturning::deep`
  and `mean_deep`, the budgets, the heat convergence, the warm start and
  the balance step's annual operator, both layers, the partial years.
  Under ice the frozen water stays at `T_fz` and takes `c_i (T_d − T_fz)`
  on its right-hand side (0 where `T_d = T_fz`; the prototype dropped it,
  so corners 57 and 59 may move). The coastal upwelling without the
  overturning keeps `T_fz`.
- The model's documentation: "The Ekman overturning" (the deep water: the
  premise of M4-05, deep water forming from the coldest surface water,
  generalised: the coldest annual-mean water of the planet, the freezing
  point where it freezes, bounded by the critical temperature as the
  circulation's temperatures), "Limitations".

**The coupled loop** (`coupling.rs`):

- With the overturning, each year's model takes `T_d` of the year
  before's monthly means (of `start` in year 1).
- Once relaxed and with the overturning, the drive, the state at the
  start of the next year and the next `T_d` are Anderson's type-II update
  of the joint vector `x = (D, S, T_d)` with `g = (T, S', T_d')`, `f = g −
  x`: `x' = x + β f − Σ_j γ_j (Δx_j + β Δf_j)`, `γ` the weighted least
  squares of `f` on the last `m` differences `Δf_j`, by its normal
  equations and Gaussian elimination with partial pivoting (in order,
  deterministic); `m` = 5 (`ANDERSON_DEPTH`), `β` = 0.5
  (`ANDERSON_MIXING`); the weights: a month's cell its area, a state's
  node twelve times its cell's area, `T_d` twelve times 4π; the history
  cleared and `x + 0.2 f` taken (`ANDERSON_RESTART_MIXING`) where the
  weighted norm of `f` exceeds twice the year before's
  (`ANDERSON_RESTART_GROWTH`), or a proposal holds a value not finite or
  below half the smallest of `x` and `g`, or a pivot vanishes. Without the
  overturning, the relaxation of M4-20, bit for bit.
- Documentation: "Relaxation" (the acceleration and why only with the
  overturning), "Convergence" (the scans).

**Tests** (reference values: hand calculations and closed forms; the scans'
counts from the prototype, then the branch's):

- `sea_surface/tests.rs`: `the_deep_water_is_the_coldest_annual_mean_
  bounded` (hand values: land ignored, at least `T_fz`, at most `T_c`);
  `with_the_freezing_point_as_deep_water_the_model_is_bit_for_bit`
  (`from_stress` against `T_d = T_fz`, every month); `a_warm_deep_water_
  closes_every_budget` (`T_d` above `T_fz` on a planet with frozen months:
  every sub-step's budget within 10⁻⁶ W/m², the frozen cells' term
  included); `the_upwelled_water_is_warmer_with_a_warmer_deep_water` (one
  upwelling cell's cooling `u (θ − T_d)` by hand).
- `coupling/tests.rs`: Anderson on linear maps by hand (`x = A x + b`
  with eigenvalues −5 and 0.97, where the relaxation 1/3 diverges or
  crawls: the fixed point within 10⁻¹⁰ in a few iterations); the restart
  and the refusal; release: the hot water worlds that settle since this
  ticket (corners 48, 50, 120 and 122 at seed 3, orbit 0 at seed 2), every
  value finite; Earth's loop with the overturning bit for bit with `T_fz`
  (1,000 cells).

**Documents**: `CHANGELOG.md` (Changed: the overturning option's deep
water and the coupled loop's acceleration with it; not world-breaking);
M4-45 (draft: the planets left; depends on M4-44) in
`docs/tickets/README.md` and M4-43's `Depends on:`; the design document
when the stage takes the overturning (M4-43), as the option is not the
stage's.

## Acceptance criteria

- [ ] With the overturning, at least 130, 134 and 135 of the bounds
      planets settle at seeds 1 to 3 with the fit's `A` and `D`, and 129,
      134 and 135 with the stage's; no planet that settles on `main` with
      the overturning fails; every value finite (scans recorded in the
      Result; a committed release test on corners 48, 50, 120, 122 at seed
      3 and orbit 0 at seed 2).
- [ ] Earth's coupled loop with the overturning bit for bit (`T_d = T_fz`,
      never relaxed) on 1,000 cells at seeds 1 to 3 and 40,000 cells at
      seed 1, so M4-36's criteria hold as measured there.
- [ ] Without the overturning nothing changes: every golden value, and the
      bounds planets' loops bit for bit (a scan).
- [ ] The deep water's and the acceleration's tests of the plan pass.
- [ ] M4-45 exists as a draft depending on M4-44, listed in
      `docs/tickets/README.md` after M4-44, and M4-43 depends on it.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
```

## Result

What was done:
- The deep water (`sea_surface.rs`, `sea_surface/overturning.rs`,
  `sea_surface/two_layer.rs`; module documentation "The deep water"):
  `deep_water_temperature_k` (the coldest annual-mean sea-level temperature
  of an ocean cell, at least `T_fz`, at most `T_c` = 647.096 K, `T_fz`
  without an ocean cell); `SeaSurfaceModel::with_overturning_and_deep_water`,
  `from_stress_with_deep_water` (the coastal upwelling without the
  overturning ignores it) and `deep_water_k`; `T_d` in place of `T_fz` in
  every term of the overturning (the rows, the return's constant,
  `Overturning::deep` and `mean_deep`, the warm start, the budgets, the heat
  convergence, the frozen sub-steps of both layers); a frozen cell takes
  `c_i (T_d − T_fz)` in its row and the return, only where `T_d > T_fz`
  (`warm_deep_water_k`), so that with `T_fz` every value is the one before,
  bit for bit.
- The coupled loop (`coupling.rs`, `coupling/anderson.rs`): with the
  overturning, each year's model takes the `T_d` of the year before's
  monthly means (of `start` in year 1), and once relaxed the drive, the
  next start and the next `T_d` are Anderson's acceleration (`Anderson`,
  `AndersonStep`, `ANDERSON_DEPTH` 5, `ANDERSON_MIXING` 0.5,
  `ANDERSON_RESTART_GROWTH` 2, `ANDERSON_RESTART_MIXING` 0.2), `T_d`
  bounded to `[T_fz, T_c]`; `Coupled::deep_water_k`; the crate-private
  `Control::stabilised` (true in `coupled_sea_surface`; false: the loop of
  M4-42 bit for bit). Documentation: `coupling` "The loop", "Relaxation"
  ("Anderson's acceleration"), "Convergence"; `sea_surface` "The Ekman
  overturning", "The deep water", "Limitations", the field's
  documentation; `CHANGELOG.md` (Changed; not world-breaking); M4-45
  (draft) and M4-43's dependency in the refine commit.
- Tests: `coupling/anderson/tests.rs` (`the_acceleration_finds_the_fixed_
  point_of_a_linear_map`, `the_acceleration_of_a_line_is_its_secant`,
  `a_step_out_of_range_is_refused`, `a_vanishing_pivot_is_refused`,
  `the_weights_choose_the_least_squares`); `sea_surface/overturning/
  tests.rs` (`the_deep_water_is_the_coldest_annual_mean_bounded`,
  `upwelling_and_subduction_by_hand_with_a_deep_water`, `a_frozen_cell_
  takes_the_heat_of_a_warm_deep_water`, `the_mixed_layer_conserves_a_warm_
  deep_water_s_heat`, `a_warm_deep_water_closes_every_budget`,
  `with_the_freezing_point_as_its_deep_water_the_model_is_bit_for_bit`,
  `the_heat_convergence_follows_the_deep_water`);
  `sea_surface/tests.rs` and `two_layer/tests.rs` (`a_frozen_sub_step_
  with_a_warm_deep_water_is_its_whole_sub_step`, `a_frozen_sub_step_of_
  two_layers_with_a_warm_deep_water_is_its_whole_sub_step`);
  `coupling/tests.rs` (`earth_s_loop_with_the_overturning_keeps_the_
  freezing_point`, `the_hot_water_worlds_settle_with_their_deep_water`; the
  two tests of M4-42 run the loop as before, `stabilised` off).
- The design document is unchanged: the overturning is an option the
  Climate stage does not take yet; M4-43 writes it into the design with
  the stage.

Deviations from the plan:
- The acceleration weighs each air node by the mean area of a cell, as the
  prototype's A2, not by its own cell's area: with the cells' areas (a
  scratch build of the branch, `out/M4-44/branch-probe/`, scan `br1_fit`)
  131, 132 and 133 planets settled at the fit (corners 113 and 115 at seed
  2 and 112 and 113 at seed 3 lost, 113 at seed 1 gained), below the
  owner's counts: the acceleration's outcome on the hot water worlds is
  sensitive to its weights (stated in `coupling`, "Relaxation").
- The acceleration's deep water is the `T_d` used and the `T_d` of the
  year's means (each bounded), where the prototype took the raw coldest
  annual mean (below `T_fz` on the cold planets), and frozen cells take the
  heat of a warm deep water (the prototype dropped it, as if `κ` were 1
  for them, `a_frozen_cell_takes_the_heat_of_a_warm_deep_water`); the
  branch's counts are the prototype's but at the stage at seed 1, where
  corner 59 now settles too (130 against 129).
- `Control::stabilised` (not in the plan): with the deep water corners 120
  and 122 no longer take a fallback of M4-42 (a scratch build counting
  them: 0 retries and 0 coarse levels at seeds 1 to 3), so M4-42's two
  coupling tests run the loop as before to keep exercising the fallbacks
  (their numbers unchanged), and Earth's test compares the two loops.
- A refused step or a vanishing pivot takes the mixing 0.5 (the
  prototype's), a restart 0.2; the restart compares the weighted sums of
  squares of the residuals (the prototype's), so "twice the norm" of the
  plan is twice its square. The tests' names differ from the plan's; the
  release test on the worst planets takes corners 112–115 besides 48, 50,
  120 and 122 at seed 3, and orbit 0 at seed 2.

Evidence (release, this machine; scans by the branch with the prototype's
probe `proto_loop`, `out/M4-44/branch-probe/` (`sync.sh`, `bin/b3`, `b6`),
in `out/M4-44/proto/scan_bounds/`; `main`'s by the prototype's binary
`bin/p1` with its hooks off, whose scans are M4-42's bit for bit):

1. Criterion 1. `br3_fit` (`A` 203.0, `D⊕` 0.400): 130, 134 and 135 settle
   at seeds 1 to 3 in 2,034, 1,871 and 1,836 years summed (`main` 124, 124
   and 127 in 2,695, 2,511 and 2,680); left: corners 112 (0.61 K), 113
   (4.9 × 10⁻³ K), 114 (1.2 K), 57 (0.46 K) and 59 (0.45 K) at seed 1, 112
   (1.9 × 10⁻² K) at seed 2. `br3_stage` (the stage's): 130, 134 and 135
   in 2,038, 1,760 and 1,731 years (`main` 125, 125 and 127 in 2,586, 2,390
   and 2,537); left: corners 112 (0.28 K), 113 (4.6 K), 115 (4.6 K), 122
   (1.9 × 10⁻² K) and 57 (0.10 K) at seed 1, 112 (1.1 × 10⁻² K) at seed 2
   (M4-45). No planet that settles on `main` fails (the settled sets
   compared at each seed and setting), no panic, every value finite.
   `the_hot_water_worlds_settle_with_their_deep_water`: corners 48, 50,
   112, 113, 114, 115, 120 and 122 at seed 3 settle in 50, 50, 54, 33, 58,
   66, 41 and 16 years, their `T_d` 322.04, 322.06, 395.46, 361.05,
   395.34, 370.64, 394.51 and 393.58 K, corner 120 never relaxed (on `main`
   all 100 years, 21 to 165 K); and orbit 0 at seed 2 in 39 years, never
   relaxed, its `T_d` 647.096 K (`MAX_SEA_LEVEL_TEMPERATURE_K` bit for
   bit; on `main` 59 years, relaxed; review R1-1).
2. Criterion 2. Earth's state hash at seeds 1 to 3 with both settings the
   same as `main`'s (at the stage 17, 17 and 20 years, never relaxed);
   `earth_s_loop_with_the_overturning_keeps_the_freezing_point` (seed 3:
   `T_d` = `T_fz`, the loop equal to the loop with `stabilised` off, every
   field, and its hash 0xEB12_E423_6CE8_DC2B that of `main`); 40,000 cells
   (seed 1, the fit, without the moisture, the branch probe,
   `out/M4-44/proto/logs/fit40k_branch.log`): `T_d` = 271.350 K in each of
   its 56 years, never relaxed, every year's change, residual and upwelling
   and the state's numbers (288.030 K, `P₂` −27.984 K, the worst band
   4.70 K, the frozen ocean 35.47 K, the large ocean's equator 24.29 °C and
   +5.44 and +6.33 K at 5–10° N and S, 1.90, 1.86 and 1.73 PW at 10–20° N,
   109.2 Sv within 5°) identical to `main`'s (`fit40k_base.log`), M4-36's
   criteria as measured there.
3. Criterion 3. `br3_noekman` against `base_noekman` (without the
   overturning, the stage's sea surface): 135 of 135 at each seed in 1,479,
   1,239 and 1,492 years, every final state bit for bit `main`'s; every
   golden value unchanged (`mise run ci`).
4. Criterion 4. The tests above pass (`a_warm_deep_water_closes_every_
   budget`: Earth on 2,000 cells, `T_d` 285 K, a year from the warm start,
   the largest imbalance 8.6 × 10⁻⁷ and 1.07 × 10⁻⁶ W/m² with one and two
   layers over 7,551 and 6,710 frozen cell sub-steps); the frozen cells' heat removed
   (single and two layers, the sub-steps and the frozen sub-steps) fails
   `a_frozen_cell_takes_the_heat_of_a_warm_deep_water`, `the_mixed_layer_
   conserves_a_warm_deep_water_s_heat` and the two frozen sub-step tests
   (scratch mutations).
5. Criterion 5. `docs/tickets/M4-45-overturning-planets-left.md` (draft,
   depends on M4-44), its row after M4-44 in `docs/tickets/README.md`,
   M4-43's `Depends on: M4-45` (the refine commit).
6. Criterion 6. `mise run ci` passes (24 min 48 s, `out/M4-44/ci2.log`):
   fmt, clippy `-D warnings`, rustdoc, the browser build's lints, 2,427
   tests summed over debug and release (kuniumi-sim 717 in debug, 635 s,
   and 711 in release, 342 s), MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok). The first run (`ci1.log`) stopped on clippy
   (the acceleration's index loops, exact float comparisons in the tests;
   fixed, the branch's scan at the stage at seed 1 bit for bit the same).
   After the first review's fixes again (24 min 35 s, `ci3.log`, 2,427
   tests, kuniumi-sim 717 and 711, MSRV and cargo-deny ok).
7. Maps (`out/M4-44/maps/`, a scratch renderer in the branch probe,
   `render_m4_44.rs`; corners 112 and 48 at seed 3 on 1,000 cells, the
   stage's `A` and `D`, the last year with `stabilised` off against the
   settled state with it; viewed): corner 112 before swings 337–525 K with
   a cold equatorial band, after 395.5–402.0 K in zonal bands (the equator
   about 396 K, the warmest band at 15–25° S), its upwelling strongest just
   south of the equator in single cells (the grid-scale speckle of M4-36's
   limitations), rising bands at 30–45° and sinking at about 20° and the
   poles; corner 48 after 322–453 K, a cold equatorial band between warm
   bands at 10–20° and cold poles, the equator up to 58 K warmer than the
   unsettled year before (the warmer deep water).

Review: 2 rounds. Round 1 (changes requested): R1-1 blocker, the
committed release test lacked orbit 0 at seed 2 of the criterion (added:
39 years, `T_d` = `T_c` bit for bit; the reviewer checked that the
coldest-month law fails it); R1-2 minor, the approved plan's wording had
been rewritten to the code (restored, the changes kept under the
deviations); R1-3 minor, the acceleration's memory and time undocumented
(`coupling` "Cost": about 0.9 GB of history and 0.44 s a year at 650,000
cells, measured; M4-43 measures the memory); R1-4 nit, a `debug_assert!`
on the annual means; R1-5 nit, the changelog's wording of the law. The
reviewer rebuilt the probe from `git archive` of the branch and of `main`,
re-ran every scan (the same counts and hashes), Earth on 40,000 cells, the
scans without the overturning, `mise run ci`, and mutations of the frozen
heat, the warm start and the first year's deep water (each caught). Round
2 approved, with R2-1 minor (a step bounded from below only; in its
instrumented scans 3,482 steps, every accepted one within 2.9 % above
the year's range, so recorded in `coupling` "Relaxation" and handed to
M4-45), R2-2 minor (the plan's year budget with a warm deep water not
committed: added, `a_warm_deep_water_closes_every_budget`) and R2-3 nit
(the deep water's residual not in the stopping test, at most 1.0 × 10⁻⁴ K
in the settled loops: documented, M4-45). `mise run ci` again after them:
passes (24 min 51 s, `out/M4-44/ci4.log`, 2,429 tests summed over debug
and release, kuniumi-sim 718 and 712, 0 failed; MSRV 1.85.0; cargo-deny
ok).

Follow-ups: M4-45 (draft; the owner's split, in the refine commit).
