# M4-42 The sea surface's solver fallbacks on the hot, fast water worlds

- Status: done
- Milestone: M4
- Depends on: M4-36
- Crates: kuniumi-sim (multigrid; stages/climate: sea_surface, sea_surface/two_layer, energy_balance (the balance step's non-symmetric solve), coupling, and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

No solve of the sea surface that has not converged is used, and no coarse
level of a sub-step's multigrid without a positive diagonal panics, so
that the coupled loop of every planet of the bounds tests stays finite
with the Ekman overturning of M4-36; the refinement's measurements of the
upwelled water's temperature and of the coupling of strong upwelling are
recorded for M4-44.

## Scope

Split from M4-40 by the owner (2026-11-29; M4-40's "The finding" gives the
prototype's numbers): the overturning is stabilised before the stage takes
it. Narrowed by the owner after the refinement (2026-11-29, below, "The
owner's decision"): this ticket the solver fallbacks, M4-44 the rest.

In:
- **Unconverged and ill-posed solves.** A sea-surface solve that does not
  reach its tolerance is solved again by fallback preconditioners, and
  where none converges its result is not used, so that no unconverged
  result reaches the months; a coarse level of the multigrid of a
  sea-surface matrix that loses its positive diagonal does not panic but
  falls back. M4-40: corner 120 (1,500 km, 8-hour days, a 10-year orbit,
  2,500 W/m², the most water, 10 bar) panics at seeds 1 to 3, after 25
  BiCGSTAB solves that stopped at 20,000 iterations (seed 3) or on a coarse
  level with a negative diagonal (seeds 1 and 2).
- The coupled loops of the bounds planets with the overturning and the
  fallbacks measured with the stage's `A` and `D` and with those of
  M4-40's fit (203.0 W/m², 0.400 W m⁻² K⁻¹; a scratch hook), and the
  refinement's measurements of the upwelled water's temperature and of the
  coupling of strong upwelling (below) recorded.
- New draft M4-44 (depends on M4-42) in `docs/tickets/README.md`, M4-43
  depending on it.

Out:
- **The upwelled water's temperature on planets without frozen seas**
  (M4-40's coldest-water variant or Zebiak & Cane's thermocline) and **the
  coupling of strong upwelling** (the hot water worlds' swings): M4-44.
- The Climate stage with the overturning, `A` and `D` fitted again: M4-43.
- The warm pool and the east–west structure of the cold tongue: M4-41.

## Implementation notes

Refined from M4-40's findings and its prototype (`out/M4-40/proto/`: the
hooks `PROTO_TRACE`, `PROTO_SOLVES` and `PROTO_DEEP`, the probe test
`proto_loop`, `scan_bounds.sh`) and a prototype of this ticket (below).
The stage keeps the overturning off until M4-43, and the fallbacks act
only where a solve fails or a coarse diagonal is not positive, which the
stage's worlds never meet (below, A), so its worlds are unchanged.

### The refinement (2026-11-29): a prototype

A patched copy of `main` at b77b964 under the git-ignored
`out/M4-42/proto/` (`prototype.patch`, `README.txt`, the binaries in
`bin/`, the scans in `scan_bounds/<tag>/s<seed>/all.txt`, the traces in
`traces/`; release, this machine, up to 20 runs at a time). It keeps the
hooks of M4-40's prototype (its `earth()` has the overturning on) and adds
`PROTO_FALLBACK` (the solver fallbacks below), `PROTO_DEEP_CAP`,
`PROTO_BETA`, `PROTO_AITKEN`, `PROTO_NOSTEP` (and `PROTO_NOBALANCE`,
`PROTO_NOPARTIAL`, `PROTO_NOEXTRAP`), `PROTO_STEPBETA`, `PROTO_FREEZE` and
`PROTO_MEANOP` (its `README.txt`). The scans of tables A and B and scan
`e1_fit` are of the 135 planets of the bounds tests (Earth, the 128
corners, the 6 orbit planets of `lib.rs`; 1,000 cells); the probes of C
of the 12 planets unsettled at the fit (corners 48, 50, 57, 59, 112–115,
120–122 and orbit 0; seed 3 unless said, the fit's `A` and `D`), "the fit" being M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400
W m⁻² K⁻¹ and "the stage" the stage's 203.4 and 0.561; "settled" counts
the loops periodic within `MAX_YEARS`, and a planet's number in brackets is
its last change.

#### A. The solves (settled by the fallbacks)

The prototype's fallbacks, in `multigrid.rs`:

1. **A coarse level without a positive diagonal.** Where
   `with_prolongators_of` makes a coarse level of a sub-step's matrix whose
   diagonal is not finite and positive, it takes the prolongators of the
   *unsmoothed* aggregation (`Multigrid::unsmoothed`, W-cycle) of the same
   symmetric matrix instead: each coarse entry is then a sum of fine ones,
   so the coarse levels of an M-matrix whose rows sum to at least zero
   keep a positive diagonal (the module documentation's "Unsmoothed
   aggregation and the W-cycle", Y. Notay 2012); where even that fails, a
   hierarchy of the matrix's single level (symmetric Gauss–Seidel sweeps).
2. **An unconverged solve.** A BiCGSTAB solve that stops on its 20,000
   iterations is solved again from its own start (not from the diverged
   iterate) with the unsmoothed W-cycle of the matrix's coarse operators,
   then with the single level.

| | the fit, seeds 1 / 2 / 3 | the stage, seeds 1 / 2 / 3 |
| --- | --- | --- |
| panics | 0 / 0 / 0 (before: corner 120 at each seed) | 0 / 0 / 0 (before: corner 122 at seed 1, a coarse diagonal; corner 120 at seeds 2 and 3, the circulation after unconverged solves; `scan_bounds/nofb_stage/`) |
| coarse levels caught | 1 (corner 120) / 0 / 0 | 1 (corner 122) / 0 / 0 |
| unconverged solves solved again | 1 / 6 / 1 (corners 120, 122) | 2 / 5 / 2 (corners 120, 122) |
| of them by the W-cycle | every one (5 to 14 iterations in corner 120's traces) | every one |
| left unconverged | 0 | 0 |
| settled | 124 / 124 / 127 | 125 / 125 / 127 |
| years summed | 2,695 / 2,511 / 2,680 | 2,586 / 2,390 / 2,537 |

At the fit the unsettled planets are M4-40's, bit for bit where no
fallback is taken, corner 120 now running its 100 years (109–128 K)
instead of panicking; at the stage corners 48, 50, 112–115, 120 and 122
at every seed (5.0 to 165 K) and 57 and 59 at seeds 1 and 2 (1.3–1.4 ×
10⁻² and 1.5 × 10⁻³ K). Without the overturning
(`PROTO_EKMAN=0`, the stage) every planet settles in 1,479, 1,239 and
1,492 years summed, as on `main` (M4-38, M4-39), and no fallback is taken:
the fallbacks change nothing where every solve converges and every coarse
diagonal is positive, so the stage's worlds stay bit for bit.

#### B. The upwelled water's temperature (the variant measured)

M4-40's variant (`PROTO_DEEP`: `T_ref = max(T_fz, coldest monthly mean of
an ocean cell of the year before)` in place of `T_fz` in the upwelling's
terms) with the fallbacks:

| | the fit, seeds 1 / 2 / 3 | the stage, seeds 1 / 2 / 3 |
| --- | --- | --- |
| settled | 126 / 126 / 128 | 126 / 126 / 128 |
| corners 120–122 | settle | settle |
| corners 112, 114 | 0.21–4.1 K | 0.45–2.2 K |
| corners 48, 50, 113, 115 | 5.5–34 K | 2.4–46 K |
| corners 57, 59 | as without the variant | as without it (seeds 1, 2) |
| orbit 0 | 2.5 / 18 / 33 K (settled without the variant) | 28 / 17 / 85 K |

Orbit 0 (obliquity 90°, e = 0.99, 2,500 W/m², 8-hour days, 0.1 bar, Earth
otherwise) has no frozen sea: its ocean is never colder than 750 K, and
its coldest monthly mean, the variant's reference, falls from 1,247 K in
year 1 to 759 K in year 70 at seed 3, by 27 K a year at first and 3 K a
year by then (`traces/orbit0_s3_fbdeep.txt`): the reference a year late
makes a slow mode of the loop (the upwelled water cools the ocean, whose
coldest month then cools the next year's reference). Capped at water's critical
temperature (647.096 K, the circulation's bound of M4-26; `PROTO_DEEP_CAP`)
orbit 0 still ends at 0.30 and 2.3 K at seeds 2 and 3 (scan `e1_fit`,
below). Zebiak & Cane's `T_sub(h)` needs the depth of a thermocline that
follows the zonal stress (M4-41's design): it cannot be measured before
that model exists.

#### C. The coupling of strong upwelling (the cause found, no remedy yet)

On the hot water worlds the coupled loop does not settle although the sea
surface itself does:

- **With the circulation held** at the first year's (`PROTO_FREEZE`), the
  sea surface with the overturning, the variant and the balance step is
  periodic: corner 113 (13,000 km, 10 bar) to 10⁻¹² K by year 45, corner
  48 by year 30, corner 112 2 × 10⁻⁴ K in year 90.
- **Without the balance step** (`PROTO_NOSTEP`: no step, damping, partial
  years or extrapolation; the variant on) the coupled loop settles corners
  50, 112, 113, 115 and 120–122 at seed 3 (48 at 1.1 × 10⁻³ K, 114 at
  0.37 K); but corners 57 and 59 (13,000 km, 0.1 bar, frozen seas) then
  end at 20 and 15 K, and orbit 0 at 16 K. Without the variant the step's
  absence does not help (corners 112–115, 120, 122 at 0.19–123 K).
- **With the step,** each year's sea surface reaches the periodic state of
  that year's circulation, and that state is too sensitive to the
  circulation for the relaxation of the drive: the loop's relaxation at
  `β` = 0.1 or 0.03 (`PROTO_BETA`) or Aitken's dynamic relaxation (U. Küttler
  & W. A. Wall 2008, the coupling's own source, `PROTO_AITKEN`, `β` down to
  0.05) leaves corner 113 at 7.6, 14.7 and 11 K, the year's change of the
  sea surface 4–40 K while the drive moves by a few per cent of it
  (`traces/corner113_s3_aitken.txt`); its balance step is as large as the
  year's change, up to twice it (`traces/corner113_s3_step.txt`, the
  `STEP` lines). Aitken brings corners 48 and 50 to 1.4–5.1 × 10⁻³ K (48
  settles at seed 1), not 112–115.
- **The step off once the loop is relaxed** (`PROTO_STEPBETA=0`, with the
  variant capped at 647.096 K; scan `e1_fit`): 125, 125 and 125 settle;
  corners 112–115, 48 and 50 converge slowly (10⁻³ to 0.17 K after 100
  years), relaxed planets that need the step (corners 17, 19, 49, 51
  and 80 at some seed) no longer settle within the 100 years (1.4 × 10⁻³
  to 1.9 × 10⁻² K), and corners 57 and 59 at seed 1 and orbit 0 at seeds
  2 and 3 do not either (3.0, 3.0, 0.30 and 2.3 K).
- The annual operator as the mean of the months' upwind operators instead
  of the upwind operator of the mean transport (`PROTO_MEANOP`) does not
  help (corner 113 at 50 and 24 K without and with the variant).
- Corners 57 and 59 at seed 1 (at the fit) change slowly and monotonically
  (from 50 K a year to 3 K by year 90, never oscillating, so never
  relaxed): a slow mode of the coupled loop, which settles in 8 years
  without the overturning.

So no combination measured settles every planet of the bounds tests: the
fallbacks are a remedy for the solves, while the temperature of the
upwelled water and the coupling of strong upwelling still need a model
choice and more research: M4-44 (below, "The owner's decision").

### The owner's decision (2026-11-29)

The refinement put four options (the recommended first): (1) split, this
ticket the solver fallbacks (A) with these measurements, the upwelled
water's temperature (B) and the coupling of strong upwelling (C) a new
ticket M4-44; (2) split after B, this ticket A and the coldest-water
variant, C in M4-44; (3) the whole ticket with the variant, C researched
in the implementation; (4) the thermocline first, Zebiak & Cane's
`T_sub(h)` for B after M4-41's thermocline. The owner chose **option 1**:
this ticket lands only the fallbacks and the record of the measurements
(worlds unchanged); B and C move to M4-44 (draft, depends on M4-42), and
M4-43 depends on M4-44.

### The plan

**`multigrid.rs`.**

```rust
/// The first diagonal entry of a coarse level that is not finite and
/// positive ([`Multigrid::try_with_prolongators_of`]).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CoarseDiagonal { pub level: usize, pub row: usize, pub value: f64 }

impl Multigrid {
    /// As `with_prolongators_of`, but returns the coarse level whose
    /// diagonal is not finite and positive instead of panicking.
    pub fn try_with_prolongators_of(matrix: SparseMatrix, symmetric: &Multigrid)
        -> Result<Self, CoarseDiagonal>;
    /// The hierarchy of `matrix` alone: one level, cycled by
    /// `COARSEST_SWEEPS` pairs of forward and backward Gauss–Seidel sweeps
    /// (exactly where it has at most `COARSEST_CELLS` rows).
    pub fn single_level(matrix: SparseMatrix) -> Self;
}
```

`with_prolongators_of` stays as it is for the energy balance and the ocean
(its panic now through `try_with_prolongators_of`, the same message).

**The sea surface** (`sea_surface.rs`, `sea_surface/two_layer.rs`; module
documentation "Solver fallbacks"):

- `fn sea_hierarchy(matrix, symmetric, unsmoothed) -> Multigrid`: the
  hierarchy with the prolongators of `symmetric` (smoothed aggregation),
  else with those of `unsmoothed`, the unsmoothed aggregation of
  `symmetric`'s finest matrix (W-cycle, built the first time a model needs
  it and kept: a `OnceLock` per model for the energy balance's sub-step
  matrix and for the two layers' symmetric matrix, and per frozen set for
  the partial years' hierarchies), else `single_level`. It replaces every
  `with_prolongators_of` of the sea surface: the model's `step_multigrid`
  (both layers), the warm start's and the balance step's
  (`SeaSurfaceModel::multigrid`), the iterations under ice or the winter
  inversion (`IcedSystem`, both layers) and the frozen sub-steps (both
  layers).
- `fn solve_with_fallbacks(matrix, (hierarchy, fallback), rank_one, rhs,
  tolerance, caps: [u32; 3], values) -> Solve`: BiCGSTAB (with the rank-one
  term where there is one) with `hierarchy`, at most `caps[0]` iterations;
  where it does not converge, from the same start with the unsmoothed
  W-cycle of the matrix's coarse operators (`fallback`), at most
  `caps[1]`; then with its single level, at most `caps[2]`; where none
  converges, `values` keeps its start (the sub-step does not advance) and
  the returned `Solve` is unconverged, so that no unconverged result is
  used (the budget's `solve` reports it). The production caps are
  `SOLVER_MAX_ITERATIONS` each. It replaces every BiCGSTAB solve of the sea
  surface: `solve_with_return`, `solve_iced`, `return_vector`,
  `two_layer_solve`, the frozen sub-steps and `solve_annual`.
- Without a failure every solve and hierarchy is the one before, bit for
  bit (the scan above), so no golden value changes; the copy of each
  solve's start costs one vector per solve.

**Tests** (reference values: closed forms, exact identities and the
prototype's planets):

- `multigrid/tests.rs`: `try_with_prolongators_of_returns_the_coarse_
  diagonal` (an advection-dominated upwind matrix with the prolongators of
  its diffusion, found by search, whose smoothed coarse level has a
  negative entry; `with_prolongators_of` of it panics with the old
  message); `unsmoothed_coarse_levels_of_an_m_matrix_keep_a_positive_
  diagonal` (the same matrix and a family of upwind M-matrices with rows
  summing to the mass); `a_single_level_hierarchy_solves` (BiCGSTAB with
  it against the exact solution of a small system; exact at most
  `COARSEST_CELLS` rows).
- `sea_surface/tests.rs`: `an_unconverged_solve_is_solved_again_from_its_
  start` (caps `[1, 20_000, 20_000]`: the result within the tolerance of
  the plain solve and independent of the first attempt's iterate);
  `a_solve_that_never_converges_keeps_its_start` (caps `[1, 1, 1]`: the
  values bit for bit the start, the solve unconverged); `a_coarse_diagonal_
  falls_back_to_the_unsmoothed_hierarchy` (`sea_hierarchy` of the matrix
  above: the W-cycle, and the single level where the unsmoothed one fails
  too, as for a frozen row with more inflow than mass).
- `coupling/tests.rs`: `the_hot_water_worlds_stay_finite_with_the_
  overturning`: corners 120 and 122 with the overturning on 1,000 cells,
  the stage's `A` and `D`, every monthly value finite, no panic (before:
  corner 122 panicked at seed 1, corner 120 at seeds 2 and 3, and at seed
  1 ran its 100 years with unconverged solves used as they were); release
  at seeds 1 to 3 (about 30 s each), debug at seed 1 for the years up to
  the first fallback.
- Every existing test and golden value unchanged (`mise run ci`).

**Documents**: `multigrid.rs` (the new items in "Non-symmetric systems"),
`sea_surface.rs` ("Solver fallbacks", "Limitations": the panic item
replaced by the swings, M4-44), `coupling.rs` ("Convergence": the scan),
`CHANGELOG.md` (Fixed; not world-breaking); M4-44 (draft) in
`docs/tickets/README.md` after M4-42 with M4-43 depending on it (the
refine commit).

## Acceptance criteria

- [ ] No planet of the bounds tests (Earth, the 128 corners and the 6
      orbit planets; 1,000 cells, seeds 1 to 3) panics with the
      overturning, every value finite: scans with the stage's `A` and `D`
      and with the fit's, their settled counts, the fallbacks taken and the
      unsettled planets recorded in the Result; the committed test on
      corners 120 and 122.
- [ ] A sea-surface solve that does not converge is never used as it is,
      and a coarse level without a positive diagonal does not panic (the
      tests of the plan force each).
- [ ] Without the overturning nothing changes: every golden value
      unchanged and the bounds planets' loops the same (a scan).
- [ ] M4-44 exists as a draft depending on M4-42, listed in
      `docs/tickets/README.md` after M4-42, and M4-43 depends on it.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim multigrid
cargo test --release -p kuniumi-sim sea_surface
cargo test --release -p kuniumi-sim coupling
cd out/M4-42/proto && JOBS=16 ./scan_bounds.sh "$PWD/bin/<the branch's probe>" <tag> <seed> PROTO_A=203.0 PROTO_D=0.40
```

## Result

What was done:
- `kuniumi-sim::multigrid`: `Multigrid::try_with_prolongators_of` (the
  level that cannot be cycled, `CoarseFailure::Diagonal` or `::Singular`,
  instead of a panic), `Multigrid::with_fallbacks` (the smoothed
  hierarchy where it can be cycled, bit for bit; else the prolongators of
  the unsmoothed aggregation of the symmetric matrix, a W-cycle; else the
  single level), `Multigrid::single_level` (exact on at most 400 rows
  whose elimination meets no zero pivot, else symmetric Gauss–Seidel
  sweeps) and `bicgstab_with_fallbacks` (BiCGSTAB, with the rank-one term
  where there is one; an unconverged solve again from its start with the
  W-cycle of the unsmoothed aggregation of `(A + Aᵀ)/2`, then with the
  single level; the start kept where none converges; `bicgstab` or
  `bicgstab_rank_one` bit for bit where the first converges). The
  construction behind them returns its failures (`coarsen`, `galerkin_of`,
  `finish`, `Dense::try_new`); `new`, `unsmoothed` and
  `with_prolongators_of` still panic, with the same messages. The module
  documentation gains "Fallbacks".
- The sea surface (`sea_surface.rs`, `sea_surface/two_layer.rs`) makes
  every hierarchy by `with_fallbacks` (the months' of open water, the
  iterations' under ice or the winter inversion, the frozen sub-steps',
  the warm start's and the balance step's, both layers) and every solve by
  `bicgstab_with_fallbacks` (`solve_with_return`, whose return is not
  added to a start kept and which solves its return inside BiCGSTAB where
  `return_vector` gives no `z` because its solve did not converge,
  `solve_iced`, `return_vector`, `two_layer_solve`,
  the frozen sub-steps, `solve_annual`; a sub-step or frozen sub-step
  whose solve no fallback converged stops at that solve's start,
  unsettled), and so does the non-symmetric
  branch of the energy balance's `balance_step`, the sea surface's. Its
  documentation: "Time stepping" ("The solver fallbacks"), the constant
  `SOLVER_MAX_ITERATIONS`, "Limitations" (the hot water worlds: the
  fallbacks, the swings left to M4-44), the pointers to M4-44;
  `coupling.rs` "Convergence" (the scan).
- Tests: in `multigrid/tests.rs` `try_with_prolongators_of_returns_the_
  level_that_cannot_be_cycled`, `with_prolongators_of_still_panics_on_
  such_a_level`, `with_fallbacks_keeps_a_hierarchy_that_can_be_cycled`,
  `with_fallbacks_takes_the_unsmoothed_aggregation`, `the_unsmoothed_
  coarse_levels_of_such_matrices_keep_a_positive_diagonal`, `a_singular_
  coarsest_level_is_returned_and_swept`, `with_prolongators_of_still_
  panics_on_a_singular_coarsest_level`, `with_fallbacks_
  takes_the_single_level_where_the_unsmoothed_fails_too`, `a_single_level_
  is_solved_exactly_or_swept`, `a_single_level_needs_a_positive_diagonal`,
  `the_symmetrised_matrix_is_the_symmetric_part_on_both_patterns`, `a_
  solve_that_converges_is_bicgstab_s_bit_for_bit`, `an_unconverged_solve_
  is_solved_again_from_its_start`, `then_by_the_single_level`, `a_solve_
  that_never_converges_keeps_its_start`; in `sea_surface/tests.rs`
  `without_its_return_vector_the_return_is_solved_inside_bicgstab`; in
  `coupling/tests.rs`
  `a_hot_water_world_s_unconverged_solves_are_solved_again` and `a_hot_
  water_world_s_coarse_levels_fall_back`. `CHANGELOG.md` (Fixed; the M4-36
  entry's pointer); M4-44 (draft) and M4-43's dependency in the refine
  commit.

Deviations from the plan:
- The fallbacks live in `multigrid.rs` (`with_fallbacks`,
  `bicgstab_with_fallbacks`) instead of the sea surface's private
  `sea_hierarchy` and `solve_with_fallbacks`, so that the energy
  balance's balance step, which solves the sea surface's annual operator,
  takes them too and the tests force them on matrices built in the test.
  The unsmoothed hierarchy of a fallback is built when it is needed, not
  kept in a `OnceLock` (it is needed a few times a run at most). The
  retries aggregate the symmetrised matrix `(A + Aᵀ)/2` (the prototype's,
  which needs no symmetric hierarchy), the hierarchies' fallback the
  symmetric hierarchy's own matrix.
- `CoarseFailure` (an enum) instead of `CoarseDiagonal`: a coarsest level
  of at most 400 rows whose elimination meets a zero pivot is caught as
  well (the dense factorisation panicked on it).
- The coupling test is two: corner 120 at seed 2 for 4 years in both
  builds (its first unconverged solve is in year 3, and on `main` the
  circulation of year 4 panics on it) and at seeds 1 to 3 for 100 years
  in release; corner 122 at seed 1 for 100 years in release only (its
  coarse level fails in year 48). The test names differ from the plan's.

Evidence (release, this machine; the scans with a scratch probe of the
branch, `out/M4-42/branch-probe/`: the branch at df8a0dd with the
prototype's `proto_loop`, the hooks `PROTO_A`, `PROTO_D`, `PROTO_EKMAN`
and counters of the fallbacks; the 135 planets of the bounds tests, 1,000
cells, the overturning on unless said):

1. Criterion 1. `scan_bounds/branch_stage/` (the stage's `A` and `D`):
   no panic, every value finite, 125, 125 and 127 settled in 2,586,
   2,390 and 2,537 years summed at seeds 1 to 3; unconverged solves
   solved again 2, 5 and 2 (corner 120: 1, 2, 2; corner 122: 1, 3, 0),
   every one by the W-cycle (10 to 16 iterations in the traces), none
   left unconverged; one coarse level caught (corner 122 at seed 1, year
   48), the unsmoothed one failing too, so that sub-step's month took the
   single level. The unsettled planets: corners 48, 50, 112–115, 120 and
   122 at every seed (last changes 4.96 to 165 K) and 57 and 59 at seeds
   1 and 2 (1.34, 1.38 × 10⁻² and 1.50, 1.52 × 10⁻³ K), M4-44's.
   `scan_bounds/branch_fit/` (`A` 203.0, `D⊕` 0.400): 124, 124 and 127 in
   2,695, 2,511 and 2,680 years, retries 1, 6 and 1, one coarse level
   (corner 120 at seed 1), none unconverged; the unsettled planets those
   of M4-40, corner 120 running its 100 years instead of panicking. Every
   planet's final state at both `A` and `D` and every seed bit for bit the
   prototype's (`fb_stage`, `fb_fit`: the state hashes of the `RESULT`
   lines). Before (the prototype without `PROTO_FALLBACK`,
   `scan_bounds/nofb_stage/`): corner 122 panicked at seed 1 on the coarse
   diagonal, corner 120 at seeds 2 and 3 in the circulation after its
   unconverged solves, and ran its 100 years at seed 1 on them.
   The committed tests: `a_hot_water_world_s_unconverged_solves_are_
   solved_again` (corner 120, seed 2, 4 years: 286.01–579.07 K in debug
   and release alike; release, 100 years at seeds 1 to 3: 286.26–514.14,
   324.23–494.43 and 284.07–490.41 K, last changes 123.7, 122.8 and
   118.3 K) and `a_hot_water_world_s_coarse_levels_fall_back` (corner 122,
   seed 1, 100 years: 334.57–485.82 K, 75.05 K), bounds 250–650 K; on
   `main` (a copy with the two tests added, `out/M4-42/main-src/`) both
   fail, "a coarse level of the multigrid needs a finite positive
   diagonal: row 23 has −0.949" and "the circulation needs finite
   positive temperatures".
2. Criterion 2. `try_with_prolongators_of_returns_the_level_that_cannot_
   be_cycled`: an M-matrix whose rows sum to its masses with strongly
   asymmetric entries (seed 4 of `dominated_system`, 1,000 cells) gives
   `Diagonal { level: 1, row: 123, value: −24.818 }`, the entry
   `p_rᵀ A p_r` computed with dense matrices within 10⁻⁹;
   `with_prolongators_of_still_panics_on_such_a_level`;
   `with_fallbacks_takes_the_unsmoothed_aggregation` (bit for bit the
   unsmoothed hierarchy, a W-cycle, every coarse diagonal positive and row
   sum at least 0, BiCGSTAB to the dense solution within 10⁻⁹);
   `with_fallbacks_takes_the_single_level_where_the_unsmoothed_fails_too`
   (rows summing below zero); `the_unsmoothed_coarse_levels_of_such_
   matrices_keep_a_positive_diagonal` (seeds 0 to 9); `a_singular_
   coarsest_level_is_returned_and_swept` (`Singular { level: 0, column:
   2 }`, the single level swept) and `with_prolongators_of_still_panics_
   on_a_singular_coarsest_level`; `with_fallbacks_keeps_a_hierarchy_that_
   can_be_cycled` (bit for bit `with_prolongators_of`). The solves:
   `an_unconverged_solve_is_solved_again_from_its_start` (caps 1, 20,000,
   20,000: converged in 1 + 37 iterations without the rank-one term and
   with it, bit for bit the W-cycle's solve from the start, the dense
   solution within 10⁻⁹), `then_by_the_single_level` (caps 1, 1, 20,000:
   2 + 30 iterations, bit for bit the single level's solve),
   `a_solve_that_never_converges_keeps_its_start` (caps 1, 1, 1: the start
   bit for bit, 3 iterations, unconverged), `a_solve_that_converges_is_
   bicgstab_s_bit_for_bit`; `without_its_return_vector_the_return_is_
   solved_inside_bicgstab` (Earth, 10,000 cells, January's open water:
   `solve_iced`'s solution bit for bit, within 8.8 × 10⁻⁷ K of the
   Sherman–Morrison solve with `z`); and the coupling tests above.
3. Criterion 3. `scan_bounds/branch_noekman/` (without the overturning,
   the stage's sea surface): 135 of 135 settled in 1,479, 1,239 and 1,492
   years at seeds 1 to 3, no fallback taken, every final state bit for bit
   that of `main`'s code (`main_noekman`, the prototype's binary without
   `PROTO_FALLBACK`: the state hashes); every golden value unchanged
   (`mise run ci`).
4. Criterion 4. `docs/tickets/M4-44-overturning-upwelled-water.md`
   (draft, depends on M4-42), its row after M4-42 in
   `docs/tickets/README.md`, M4-43's `Depends on: M4-44` (commit 36151ee).
5. Criterion 5. `mise run ci` passes (24 min 45 s, `out/M4-42/ci2.log`):
   fmt, clippy `-D warnings`, rustdoc, the browser build's lints, 2,391
   tests summed over debug and release (kuniumi-sim 699 in debug, 646 s,
   and 693 in release, 337 s), MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok). The scans ran on df8a0dd; the last code
   commit (25a3dc0, a return vector `z` that does not converge) changes
   only a path that no scan took (no solve left unconverged).

Review: 1 round, approved. The reviewer re-ran `mise run ci` (24 min
34 s, 2,391 tests), both coupling tests in release (every number above
reproduced), the tests on its own copy of `main` (both fail as above),
recounted the scans and compared their state hashes, read every call site
and checked that the tests catch mutations of the fallbacks (no restore
of the start, the fallbacks' order, the unsmoothed step skipped, a wrong
symmetrisation). Findings, addressed before landing: R1-1 minor, the
changelog claimed that nothing changes without the overturning beyond
what was measured (now: no planet of the bounds tests and no golden world
takes a fallback, so only a world that used an unconverged solve could
change); R1-2 minor, a sub-step whose solve no fallback converged broke
its Newton loop as settled and the documentation said it kept its start
(now it stops unsettled, and the documentation says it keeps that solve's
start: the sub-step's start, the prediction it took or an earlier
iteration's solution); R1-3 minor, no test of a singular coarsest level
through `try_with_prolongators_of` and `with_fallbacks` or of the old
panic, and the unsmoothed levels' positive diagonal checked on one seed
(the three tests above added, seeds 0 to 9); its note that the sea
surface's call sites are tested only together through corners 120 and
122 is left as it is (each site read by the reviewer; forcing a failure at
each inside a model would need hooks the code does not have); R1-4 nit,
two documentation references to `with_prolongators_of` and `bicgstab`
pointed at the fallbacks. `mise run ci` again after the fixes: passes (24 min
40 s, `out/M4-42/ci3.log`, 2,397 tests summed over debug and release,
kuniumi-sim 702 and 696, 0 failed; MSRV 1.85.0; cargo-deny ok).

Follow-ups: M4-44 (draft; the owner's split).
