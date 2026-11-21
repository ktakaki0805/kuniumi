# M4-27 A preconditioner for the currents of fast-rotating water worlds on fine grids

- Status: done
- Milestone: M4
- Depends on: M4-25
- Crates: kuniumi-sim (multigrid; stages/climate: ocean, coupling docs; the bounds tests' comments in lib.rs)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-12, D-22

## Goal

The basins of fast-rotating water worlds (8-hour days; 12- and 16-hour
days at 13,000 km) converge with a preconditioned solver on grids of
10,000 to 650,000 cells, as Earth's do,
instead of falling back to the Jacobi preconditioner; corner 105 on
650,000 cells reaches the solver's tolerance.

## Scope

In:
- Found in M4-25 (review round 1; release, the winds of the energy
  balance, seed 3). The basins are solved by BiCGSTAB preconditioned by
  the smoothed-aggregation multigrid of M4-09 (aggregates from the
  symmetric part of each basin's matrix, Galerkin coarse operators of the
  matrix itself), and fall back to the Jacobi preconditioner of M4-04
  after 300 iterations. On the water worlds of 8-hour days the Galerkin
  operators of the levels between the finest and the coarsest are
  dominated by the β term (corner 105 on 10,000 cells: rows whose entries
  off the diagonal sum to up to 2.8 times the diagonal), their
  Gauss–Seidel sweeps need not converge, and the multigrid's BiCGSTAB
  fails from 10,000 cells: corner 105 took 11 iterations on 1,000 and
  2,000 cells and 123 on 4,000, failed on 10,000 to 650,000; corners 41
  and 121 failed on 10,000. The Jacobi fallback converges there (corner
  105: 1,539 iterations on 10,000 cells, 4,170 on 40,000, 10,640, 37.9 s,
  on 160,000) but not on 650,000 cells (4.8 × 10⁻⁶ after 20,000, 296 s).
  Slower water worlds fall back too (M4-25, review round 2): 13,000 km
  with 12-hour days on 40,000 and 160,000 cells (the Jacobi solve 4,045
  and 8,881 iterations), with 16-hour days on 40,000 (3,598); their
  climates on 40,000 cells take about 18 % longer than before M4-25.
  An Earth-sized water world of 24-hour days and Earth with 8-hour days
  converge with the multigrid.
- Measured in M4-25: plain (unsmoothed) aggregation, whose coarse levels
  stay M-matrices with non-negative row sums (Y. Notay 2012, SIAM J. Sci.
  Comput. 34, A2288–A2316), solves corner 105 in 49, 113, 191 and 491
  iterations on 10,000 to 650,000 cells, but not Earth's 650,000 cells
  within 1,000 (7.5 × 10⁻⁴), where the smoothed aggregation takes 37; the
  symmetric part's own hierarchy solves corner 105 in 162 and 463 on
  10,000 and 40,000 cells and Earth's 40,000 in 177. Candidates: plain
  aggregation with a K-cycle (Notay & Vassilevski 2008), as a second
  multigrid tried before the Jacobi fallback, or a smoother suited to
  skew-dominated levels.
- The method chosen below ("Change"): a second hierarchy, of unsmoothed
  aggregation cycled as a W-cycle, tried where the smoothed aggregation
  does not converge, before the Jacobi fallback; the cap of the smoothed
  aggregation's solve lowered from 300 to 100.

Out:
- The ocean model (M4-04) and the tolerance: the matrix, the right-hand
  side, `SOLVER_TOLERANCE` and the transports and currents made from `ψ`.
- The smoothed aggregation itself (M4-09): its aggregation, prolongators,
  smoothers and V-cycle stay bit for bit, so that the energy balance, the
  sea surface and every basin it solves keep their bits.
- A K-cycle (Notay & Vassilevski 2008) or smaller (pairwise) aggregates
  for the second hierarchy: measured below, not needed for the criteria.

## Implementation notes

The ticket was `draft`. A scratch test module inside `ocean` (not
committed; release, this machine) dumped the system (matrix and
right-hand side) of every basin of the first solve of the coupled loop
(the winds of the energy balance without currents, as M4-25 measured) of
the twelve water worlds of the criteria (seed 3; the grid
`SphereGrid::fibonacci(cells, 3)` of the Grid stage, every cell ocean,
which they are: their energy balance does not depend on the heights of
ocean cells) and of the Earth-parameter world of seed 1 (the Crust
stage), on 10,000, 40,000 and 160,000 cells (corner 105 and Earth also on
650,000), and solved each again with candidate solvers. The twelve water
worlds are corners 32, 33, 40, 41, 56, 57, 104, 105, 120 and 121 of the
bounds tests (`bound_planets` in `lib.rs`: 8-hour days, the largest ocean
volume, the lowest gravity) and corner 105 with its rotation period set to
12 and to 16 hours: 13,000 km water worlds of those days, as in M4-25's
review round 2, which did not record its planets (on 40,000 cells their
Jacobi solves take 3,631 and 3,323 iterations here, 4,045 and 3,598
there).

### Diagnosis

A basin's matrix depends only on the friction rate `r`, the rotation
rate `Ω`, the grid and the ocean mask: `c_ij = D_ij B(−G_ij / D_ij)` with
`D_ij = r ℓ_ij / d_ij` and `G_ij = 2Ω Δz` on the unit sphere (M4-04); the
radius scales only the right-hand side. The ten water worlds of 8-hour
days therefore share one matrix on each grid, and differ only in their
winds. The largest `Σ_j |a_ij| / a_ii` of a row on the levels of the
smoothed aggregation (finest to coarsest):

| Matrix | 10,000 cells | 40,000 cells |
| --- | --- | --- |
| 8-hour water worlds | 1.0, 2.82, 6.12 | 1.0, 2.57, 5.92, 12.7 |
| Corner 105, 12-hour days | 1.0, 2.87, 5.75 | 1.0, 2.33, 4.52, 10.1 |
| Corner 105, 16-hour days | 1.0, 2.54, 5.66 | 1.0, 1.87, 4.21, 8.82 |
| Earth | 1.0, 2.07, 4.24 | 1.0, 7.78, 1.21, 2.42 |

Earth's middle levels are no more diagonally dominant than the water
worlds' (a few coastal rows), so dominance alone does not tell which
hierarchy fails: the failure is that of the sweeps on the water worlds'
levels where the β term dominates throughout, and the choice is made by
trying (below).

### Options measured

Iterations of BiCGSTAB (each two preconditioner applications) or of GCR
(one), and release times of the solve (setup apart); "fails" with the
true relative residual after the cap:

| Basin (rows) | Smoothed aggregation, V (`main`) | Unsmoothed, V | Unsmoothed, W (chosen) | Unsmoothed, K-cycle, GCR(10) |
| --- | --- | --- | --- | --- |
| 8-hour water worlds, 10,000 | 220–758 (40, 56, 104, 120: 220–299; 32, 33, 57: 628, 758, 329), 41, 105 and 121 fail (2.72, 1.10, 1.26) | 49 | 30–32, 0.023–0.024 s | 47–51 |
| Corner 105, 12 h / 16 h, 10,000 | 150 / 48 | | 33 / 34, 0.025–0.026 s | 50 / 49 |
| 8-hour water worlds, 40,000 | all fail (cap 1,000; 45–7,920) | 113 | 44–53, 0.14–0.17 s | 62–70 |
| Corner 105, 12 h / 16 h, 40,000 | fail (128, 77.3) | 122 / – | 49 / 56, 0.16 / 0.18 s | 69 / 103 |
| 8-hour water worlds, 160,000 | all fail (cap 100; 57–2,440) | 180–184 (two) | 59–67, 0.90–1.06 s | 217–236 (two; corner 105 with GCR(20): 91) |
| Corner 105, 12 h / 16 h, 160,000 | 584, 8.9 s / 24, 0.39 s | | 64 / 66, 0.96 / 1.00 s | |
| Corner 105, 650,000 | fails (251 after 300, 18.6 s) | 491 (M4-25) | 106, 6.3 s + 0.20 s | GCR(20): 243, 10.9 s |
| Earth, 10,000 (7,058) | 13, 0.007 s | 33 | 22, 0.011 s | 36 |
| Earth, 40,000 (28,718) | 24, 0.060 s | 67 | 32, 0.074 s | 51 |
| Earth, 160,000 (113,995) | 38, 0.46 s | | 54, 0.63 s | |
| Earth, 650,000 (454,088) | 37, 1.56 s + 0.33 s | fails (M4-25) | 106, 4.3 s + 0.14 s | |

With random right-hand sides (uniform in [−1, 1], two seeds) the
unsmoothed W-cycle takes 29–34 iterations on corner 105's matrices of
8 and 16 hours on 10,000 cells and 43–48 on 40,000, where the smoothed
aggregation fails on corner 105's at 10,000 cells for one seed and on
both at 40,000. Every converged solve's true relative residual is below
10⁻¹⁰. The K-cycle with GCR (the outer method must be flexible: with
BiCGSTAB it failed on corner 105's 40,000 cells, 1.6 × 10⁻³ after 1,000)
is no faster than the W-cycle at 160,000 cells and slower at 650,000;
two sweeps instead of one (84 iterations, 7.1 s on 650,000 cells) and
other strength thresholds (0.16 on the finest level: 100 iterations,
7.2 s; 0.25: 919 on 160,000 cells) do not help either.

Neither hierarchy suits every basin: the unsmoothed W-cycle solves every
basin measured, but Earth's three times slower than the smoothed
aggregation on 650,000 cells (4.3 s against 1.56 s).

### Change (design: 海流)

Each basin's system `A ψ = b` is solved by at most three solves, each
from zero, to the relative residual `SOLVER_TOLERANCE` (10⁻¹⁰):

1. BiCGSTAB preconditioned by one V-cycle of the smoothed aggregation, as
   now (`multigrid::bicgstab` with the basin's hierarchy built in
   `OceanModel::new`), at most `MULTIGRID_MAX_ITERATIONS`, **lowered from
   300 to 100**.
2. Where that does not converge: BiCGSTAB preconditioned by one W-cycle of
   the unsmoothed aggregation of the basin's matrix
   (`Multigrid::with_prolongators_of(A, &Multigrid::unsmoothed(S))`, built
   at that moment, about 0.2 s on 650,000 cells, so that the basins the
   first solve solves pay nothing), at most `UNSMOOTHED_MAX_ITERATIONS`
   = 500 (about five times the most measured, 106 on 650,000 cells).
3. Where that does not converge either: BiCGSTAB with the Jacobi
   preconditioner, at most `SOLVER_MAX_ITERATIONS` = 20,000, as now:
   no basin ends worse than before.

The basin's `Solve` reports the iterations of every solve summed and the
relative residual and convergence of the last.

Why unsmoothed aggregation: with the tentative prolongator `P₀` (1 where a
cell belongs to an aggregate) each coarse entry is a sum of fine entries,
`(P₀ᵀ A P₀)_IJ = Σ_{i∈I} Σ_{j∈J} a_ij`, so the coarse levels keep the
signs of `A`: non-positive entries off the diagonal and non-negative row
sums (the row sums of `A` are zero inside a basin and positive next to the
reference; leaving out the cells without an aggregate drops non-positive
entries only). Each level is a weakly diagonally dominant M-matrix,
whatever the β term (Notay 2012, §2), and its Gauss–Seidel splitting is
regular, so the sweeps converge (R. S. Varga 2000, *Matrix Iterative
Analysis*, 2nd ed., Springer, §3.6). The smoothed prolongator of M4-09
mixes neighbouring aggregates and loses these signs on skew-dominated
levels (above).

Why a W-cycle: unsmoothed aggregation's coarse corrections are too weak
for a V-cycle to stay independent of the grid (its iterations above: 49,
113, about 182 and 491 on 10,000 to 650,000 cells); the W-cycle, two
coarse cycles for each visit of a level (the μ-cycle with μ = 2;
U. Trottenberg, C. W. Oosterlee & A. Schüller 2001, *Multigrid*, Academic
Press, §2.4), keeps them nearly so (31, 48, 64, 106) at a cost of about
`Σ_l (2/q)^l` ≈ 1.4 times the finest level's work for the measured
coarsening ratio `q` ≈ 6.5 (Notay & Vassilevski 2008, Numer. Linear
Algebra Appl. 15, 473–487, for the need of W- or K-cycles with plain
aggregation). An unsmoothed W-cycle iteration costs about a smoothed
V-cycle one (160,000 cells: 11.7 and 12.0 ms on Earth).

Why the smoothed aggregation first and its cap at 100: it is faster where
it converges (Earth above), so Earth and every world whose basins it
solves keep their bits; Earth's basins take at most 38 iterations on
10,000 to 650,000 cells and every basin of the bounds tests at most 13 on
1,000 cells (M4-25), so 100 leaves a margin of 2.6. A failing first solve
then costs about as much as the second solve itself (650,000 cells: about
6.2 s for 100 iterations, 6.3 s for the W-cycle's 106) instead of 18.6 s
for 300. With the cap at 300 the bits of basins that converge in 101 to
300 iterations would stay too, for up to 18.6 s more a year on 650,000
cells; this plan lowers it (approval asked).

API (`multigrid`):

```rust
impl Multigrid {
    /// The hierarchy of the symmetric M-matrix `matrix` by unsmoothed
    /// aggregation (the aggregates of `new`, the tentative prolongators,
    /// Galerkin coarse operators), cycled as a W-cycle.
    /// # Panics: as `new`.
    pub fn unsmoothed(matrix: SparseMatrix) -> Self;
}
```

`Multigrid` gains a private shape (`V` for `new`, `W` for `unsmoothed`;
`with_prolongators_of` takes the shape of the symmetric hierarchy). The
cycle (`apply`, `conjugate_gradient`, `bicgstab`) becomes recursive over
the levels: at a level, the forward sweep from zero, the residual
restricted, the next level's cycle (twice for a W-cycle, the second on
the coarse residual of the first, its correction added; once where the
next level is the coarsest, which is solved as now), the correction
prolonged and the backward sweep. The V-cycle performs the operations of
today's loop in the same order, bit for bit (the golden values of the
energy balance, the sea surface and the currents check it). The W-cycle
needs one more vector per level. Everything stays sequential in index
order (D-08).

`ocean`: `OceanModel::currents` calls a private
`OceanModel::solve(system, rhs, caps: [u32; 3]) -> (Vec<f64>, Solve)`
with `[MULTIGRID_MAX_ITERATIONS, UNSMOOTHED_MAX_ITERATIONS,
SOLVER_MAX_ITERATIONS]`, so that the tests can force each fallback; new
`pub const UNSMOOTHED_MAX_ITERATIONS: u32 = 500`.

World-breaking: the currents of every basin whose first solve does not
converge within 100 iterations change within the solver's tolerance, and
with them the sea surface, the moisture and the climate of those worlds:
fast-rotating water worlds on grids of about 4,000 cells and more
(corner 105: 11 iterations on 2,000 cells, 123 on 4,000; M4-25), as on
10,000 cells corners 40, 56, 104 and 120, whose first solve converged in
220–299 iterations on `main`, and 32, 33, 41, 57, 105 and 121, which fell
back to the Jacobi preconditioner there (with a cap of 1,000 the first
solve of 32, 33 and 57 converges in 628, 758 and 329; corrected in review
round 1), and corner 105 with 12-hour days (150). Earth (at most 38 iterations), every planet of
the bounds tests (at most 13) and every golden value keep their bits.

Documents: `multigrid` (module documentation: "Unsmoothed aggregation and
the W-cycle", the ocean's use in "Non-symmetric systems"); `ocean`
("Solver": the three solves, why, the measurements above; the constants);
`coupling` ("Cost": the fast water worlds); `lib.rs` (the comment of
`UNCONVERGED_CURRENTS`); `docs/design-ja.md` (計算の流れ: the sentence on
the fallback of M4-25; 構成要素 unchanged, the solver is not part of the
table); `CHANGELOG.md` (Added, Changed, Fixed, World-breaking).

### Tests (written first)

- `multigrid`:
  - `the_unsmoothed_prolongator_is_the_aggregates`: on a random symmetric
    M-matrix of 2,000 rows, the first prolongator of `unsmoothed` is 1 in
    the column of each cell's aggregate (`aggregate` with
    `STRENGTH_THRESHOLD`) and empty for a cell without one, and the coarse
    operator is `P₀ᵀ A P₀` (dense, by hand).
  - `unsmoothed_coarse_levels_are_m_matrices`: a non-symmetric M-matrix
    with zero row sums inside and an advection that dominates its
    diffusion (the `with_advection` helper's kind, stronger), on every
    level of `with_prolongators_of(A, &unsmoothed(S))`: entries off the
    diagonal ≤ 0 and row sums ≥ −10⁻¹² of the diagonal; on the smoothed
    hierarchy of the same matrix some are positive (the reason).
  - `the_w_cycle_visits_each_coarse_level_twice`: on a hierarchy of three
    levels, `apply` against the cycle composed by hand with dense matrices
    (sweeps, `P₀ᵀ`, the middle level's two cycles, the exact coarsest
    solve), within 10⁻¹² relative; on two levels the W-cycle is the V-cycle
    bit for bit.
  - `unsmoothed_solves_match_a_dense_solution` (`bicgstab` and
    `conjugate_gradient` with the unsmoothed hierarchy), the hierarchy
    reported (`levels`, `level_sizes`, `operator_complexity` of about 1.2),
    `unsmoothed_needs_a_symmetric_matrix` (the panic).
- `ocean`:
  - `a_fast_water_world_is_solved_by_the_unsmoothed_hierarchy` (replaces
    `a_fast_water_world_falls_back_to_the_jacobi_preconditioner`): the
    water world of 13,000 km and 8-hour days with the zonal winds
    `−0.1 cos 3φ` Pa, on 40,000 cells in release builds and the 10,000 of
    seed 1 in debug builds: the first solve does not converge within 100
    iterations, the second does (prototype about 31 on 10,000 cells;
    bound 100), the reported `Solve` is `(100 + its iterations, its
    residual, converged)`, the streamfunction bit for bit
    `multigrid::bicgstab` with the unsmoothed hierarchy from zero, and
    within 10⁻⁶ of the largest `|ψ|` of the Jacobi solve. Fails on `main`
    (the Jacobi fallback after 300).
  - `the_last_solve_is_the_jacobi_preconditioner`: the same basin with the
    caps `[100, 1, 20,000]`: the reported `Solve` adds the three solves'
    iterations and the streamfunction is bit for bit `sparse::bicgstab`'s
    from zero (the guarantee of M4-25 that no basin ends worse).
  - Unchanged and passing: `an_ocean_over_the_whole_sphere_converges`,
    `every_basin_converges_in_few_iterations`,
    `earth_s_currents_are_those_of_the_jacobi_solve`,
    `the_row_held_at_zero_is_satisfied`, `extreme_planets_stay_finite`,
    `golden_fingerprint_of_earth_currents`.
- Every golden value unchanged (the crate's and the CLI's).

## Acceptance criteria

- [x] The twelve water worlds (corners 32, 33, 40, 41, 56, 57, 104, 105,
      120 and 121 of the bounds tests, and corner 105 with 12- and 16-hour
      days) converge on 10,000, 40,000 and 160,000 cells (seed 3, the
      winds of the energy balance) without the Jacobi fallback, and corner
      105 on 650,000 cells reaches the tolerance: a scratch tool reads the
      `Solve` of every basin (iterations at most 100 + 500), and states the
      iterations and times; on 10,000 cells every solve of every year of
      the coupled loops of the twelve (the Climate stage's climate on their
      grid, every cell ocean) likewise, their climates without warnings,
      their years and run times stated against `main`'s;
      `a_fast_water_world_is_solved_by_the_unsmoothed_hierarchy`.
- [x] No basin worse than before: `the_last_solve_is_the_jacobi_preconditioner`;
      where the Jacobi solve converges (the twelve on 10,000 and 40,000
      cells), the streamfunction within 10⁻⁶ of its largest `|ψ|` (the
      scratch tool).
- [x] Earth's currents within the solver's tolerance of today's (bit for
      bit: every golden value of the crate and the CLI unchanged;
      `every_basin_converges_in_few_iterations` and
      `earth_s_currents_are_those_of_the_jacobi_solve` passing), and no
      slower on 40,000 and 650,000 cells: Earth's climate on 40,000 cells
      and the solve of the world ocean of 650,000 cells (the winds of the
      energy balance) timed against `main` (release, this machine; the same
      solves, expected within the noise).
- [x] `Multigrid::unsmoothed`: `the_unsmoothed_prolongator_is_the_aggregates`,
      `unsmoothed_coarse_levels_are_m_matrices`,
      `the_w_cycle_visits_each_coarse_level_twice`,
      `unsmoothed_solves_match_a_dense_solution`, the report and the panic.
- [x] Images in `out/M4-27/`, viewed: corner 105's current speed on 40,000
      cells from the branch's solve and from `main`'s (the Jacobi solve),
      and the log10 of their difference over the largest speed (expected
      below 10⁻⁶, smooth, without structure at the cells).
- [x] The documents above and `CHANGELOG.md` (Added, Changed, Fixed,
      World-breaking).
- [x] `mise run ci` passes.

## Verification

```sh
mise exec -- cargo test -p kuniumi-sim --release --lib multigrid
mise exec -- cargo test -p kuniumi-sim --release --lib ocean
mise run ci
```

A scratch test module inside `ocean` (not committed) dumps the systems of
the twelve water worlds and of Earth on each grid, solves them through
`OceanModel::solve`, records every `Solve` of the coupled loops on 10,000
cells, and writes the speeds for the images; a scratch Cargo package with
path dependencies on `kuniumi-io` renders them; `main`'s climates and
times from an export of `main`.

## Result

The plan was approved by the owner as written ("計画どおり承認"), with the
first solve's cap lowered from 300 to 100.

What was done:
- `multigrid`: `Multigrid::unsmoothed` (the aggregates of `new`, the
  tentative prolongators of the new `tentative`, Galerkin coarse
  operators; `new` and it share the private `build`), a private `Shape`
  (`V` for `new`, `W` for `unsmoothed`, taken over by
  `with_prolongators_of`), and the cycle made recursive over the levels
  (`cycle_level`: the W-cycle's second visit of a level below the finest
  for the residual of the first, its correction added; one more vector per
  such level); the module documentation ("Unsmoothed aggregation and the
  W-cycle", the ocean's use in "Non-symmetric systems") and the doc
  comments of `apply`, `conjugate_gradient`, `bicgstab` and
  `with_prolongators_of`; six tests.
- `ocean`: the private `BasinSystem::solve(rhs, caps)`, the three solves
  from zero, called by `OceanModel::currents` with
  `[MULTIGRID_MAX_ITERATIONS, UNSMOOTHED_MAX_ITERATIONS,
  SOLVER_MAX_ITERATIONS]`; `MULTIGRID_MAX_ITERATIONS` 300 → 100, the new
  `UNSMOOTHED_MAX_ITERATIONS` = 500; the module documentation ("Solver")
  and the doc comments of the constants and of `OceanCurrents::solves`;
  `a_fast_water_world_falls_back_to_the_jacobi_preconditioner` replaced by
  `a_fast_water_world_is_solved_by_the_unsmoothed_hierarchy` and
  `the_last_solve_is_the_jacobi_preconditioner`.
- `coupling` ("Cost"), `lib.rs` (the comment of `UNCONVERGED_CURRENTS`),
  `docs/design-ja.md` (計算の流れ: the sentence on the fallback of M4-25),
  `CHANGELOG.md` (Added, Changed, Fixed, World-breaking).

Deviations from the plan: the chain of solves is the private method
`BasinSystem::solve(rhs, caps)` rather than `OceanModel::solve(system,
rhs, caps)` (it needs nothing of the model).
`the_w_cycle_visits_each_coarse_level_twice` composes the cycle with the
module's own sweeps, residual and restriction and solves the coarsest
level by the test's dense elimination, rather than with dense matrices
throughout (as `the_cycle_smooths_the_finest_level_with_the_matrix_being_solved`
of M4-09 does; dense matrices of 40,000 rows would not fit a test); after
review round 1 it also runs on four levels and checks solves by their true
residual. Otherwise none.

Evidence (release, this machine; the scratch test module inside `ocean`
and the scratch Cargo package of "Verification", not committed; the
package was built once against this branch and once against an export of
`main`, and generates the same planets with the public API: the grid
`SphereGrid::fibonacci(cells, 3)`, every cell ocean, the energy balance's
periodic state, its circulation and annual wind stress, `OceanModel::new`
and `currents`, or `stages::climate::climate`):

1. Criterion 1. The first solve of the coupled loop (the winds of the
   energy balance), the iterations reported by `OceanModel::currents` (the
   first solve's 100 included where it failed) and the time of `currents`:

   | Planets | 10,000 cells | 40,000 cells | 160,000 cells |
   | --- | --- | --- | --- |
   | Ten 8-hour corners, branch | 130–132, 0.11 s | 144–153, 0.50–0.57 s | 159–167, 2.6–2.8 s |
   | Corner 105, 12 h, branch | 133, 0.11 s | 149, 0.57 s | 164, 2.7 s |
   | Corner 105, 16 h, branch | 48 (first solve), 0.04 s | 156, 0.60 s | 24 (first solve), 0.40 s |
   | Ten 8-hour corners, `main` | 220–299 by the multigrid (40, 56, 104, 120), 1,711–1,851 with the Jacobi fallback (the others); 0.18–0.51 s | 4,118–4,551 (fallback), 4.2–4.7 s | 10,399–11,726 (fallback), 42–47 s |
   | Corner 105, 12 h / 16 h, `main` | 150 / 48 | 3,931 / 3,623 (fallback) | 9,163 (fallback), 36 s / 24 |

   Every basin converged (relative residual below 10⁻¹⁰), none by the
   Jacobi solve: at most 100 + 67 iterations. Corner 105 on 650,000 cells:
   206 iterations (100 of the first solve, 106 of the second), 13.3 s for
   `currents` and 0.63 s for `OceanModel::new`; on `main` the Jacobi
   fallback stopped unconverged, at 4.8 × 10⁻⁶ after 300 + 20,000
   iterations, 310 s.
   Every solve of every year of the coupled loops on 10,000 cells (the
   in-crate scratch tool recording each `Solve` of `BasinSystem::solve`):
   the ten 8-hour corners and corner 105 with 12-hour days solve every
   year's basin by the second solve in 29–34 iterations (80 solves),
   corner 105 with 16-hour days by the first in 44–48 (5 solves); none by
   the third; the largest relative residual 9.8 × 10⁻¹¹. Their climates
   (`climate`, both builds) settle in the same years as on `main`
   (energy balance 3–8, sea surface 3–14, moisture 3), without warnings,
   in 3.0 / 1.7 / 5.0 / 2.8 / 11.2 / 5.4 / 8.2 / 4.4 / 23.9 / 5.6 / 4.1 /
   3.9 s against `main`'s 5.5 / 2.9 / 6.9 / 4.4 / 15.2 / 7.9 / 10.1 / 6.8 /
   27.8 / 8.2 / 4.3 / 3.8 s (corners 32, 33, 40, 41, 56, 57, 104, 105,
   120, 121, corner 105 with 12 and 16 hours: up to 45 % faster; the last
   solved by the first solve in both).
   `a_fast_water_world_is_solved_by_the_unsmoothed_hierarchy` (both builds;
   fails on `main`, where the reported solve is 300 + 1,543 Jacobi
   iterations): on 40,000 cells (release) the first solve stops at a
   relative residual of 2.3 × 10³ after 100, the second converges in 49
   (7.2 × 10⁻¹¹), the reported solve is 149, the streamfunction bit for
   bit the second's and within 1.2 × 10⁻⁹ of the largest `|ψ|` of the
   Jacobi solve (3,880 iterations).
2. Criterion 2. `the_last_solve_is_the_jacobi_preconditioner` (both
   builds): with the second cap at 1 the reported solve is 100 + 1 + 1,543
   and the streamfunction bit for bit `sparse::bicgstab`'s from zero; with
   the caps of `currents` the solve is that of `currents`. The scratch
   tool solved the dumped systems of the twelve (10,000 and 40,000 cells)
   through `BasinSystem::solve` and again with `sparse::bicgstab` from
   zero (converged in 1,345–1,560 and 3,323–4,251 iterations): the
   streamfunctions lie within 2.2 × 10⁻¹⁰ to 2.1 × 10⁻⁸ (10,000 cells) and
   2.0 × 10⁻⁹ to 1.4 × 10⁻⁸ (40,000 cells) of the largest `|ψ|` (bound
   10⁻⁶).
3. Criterion 3. Every golden value of the crate and of the CLI unchanged
   (`mise run ci`), as `every_basin_converges_in_few_iterations` (24
   iterations on 40,000 cells) and
   `earth_s_currents_are_those_of_the_jacobi_solve` (3.4 × 10⁻¹⁰, as in
   M4-25). Earth's basins take 13, 24, 38 and 37 iterations on 10,000 to
   650,000 cells on both builds. Times (the scratch package, sequential
   runs, nothing else running): Earth's climate on 40,000 cells 38.1 and
   38.3 s on `main`, 38.3 and 38.2 s on the branch (two runs each; 12
   years of the coupled loop on both, the coupled monthly sea-level
   temperatures identical bit for bit, 480,000 values); the world ocean of
   650,000 cells with the winds of the energy balance `OceanModel::new`
   0.445 / 0.446 s and `currents` 1.652 / 1.658 s (`main` / branch, the
   same 37 iterations).
4. Criterion 4. `the_unsmoothed_prolongator_is_the_aggregates` (a random
   symmetric M-matrix of 2,000 rows: 395 aggregates, every cell in one,
   the coarse operator summed here within 10⁻¹⁴),
   `unsmoothed_coarse_levels_are_m_matrices` (the skewed matrix of 10,000
   cells: every entry off the diagonal ≤ 0 and every row sum ≥ −10⁻¹² of
   the diagonal on every level; 1,847 coarse rows of the smoothed
   hierarchy have positive entries), `the_w_cycle_visits_each_coarse_level_twice`
   (the sub-step and the skewed matrix on 10,000 cells, three levels, and
   on 40,000 cells, four levels, 40,000, 6,163, 786 and 97 rows: the cycle
   equals the composition by hand, 0 difference, and lies 0.18 to 0.46 of
   the largest value from the V-cycle; the sub-step's W-cycle symmetric to
   10⁻¹²; the conjugate gradient method and BiCGSTAB with it converge in
   21, 41, 26 and 64 iterations to true residuals of 4.4 × 10⁻¹³ to
   1.0 × 10⁻¹¹; on two levels, 1,000 cells, the W-cycle is the V-cycle bit
   for bit; the reviewer's mutation of round 1, the second visit made on
   the finest level's next level only, fails it),
   `unsmoothed_solves_match_a_dense_solution`,
   `the_unsmoothed_hierarchy_is_reported` (10,000 cells: levels 10,000,
   1,651, 222, operator complexity 1.19 against the smoothed 1.41),
   `unsmoothed_needs_a_symmetric_matrix`. All six failed against a stub
   returning `Multigrid::new` before the implementation.
5. Criterion 5. Images in `out/M4-27/` (the scratch package; corner 105
   on 40,000 cells, the winds of the energy balance; equirectangular,
   1,024 × 512, viridis):
   - `corner105_40k_speed_branch.png`, `corner105_40k_speed_main.png`
     (0 to the largest speed, 0.076 m/s): the same picture, a double
     equatorial jet (two bright bands a few degrees either side of the
     equator) and weak zonal bands alternating with latitude elsewhere, no
     structure along longitude beyond the grid's jitter.
   - `corner105_40k_difference_log10.png` (log10 of `|Δu|` over the
     largest speed, −12 to 0): smooth, from about −10.5 in the south to
     about −7.5 at the north pole, with a darker band (the smallest
     differences) near 55° S (corrected in review round 1: the rows of
     54–57° S); no structure at the scale of the cells.
     The largest 3.0 × 10⁻⁸ (median 10⁻⁹·⁷); the streamfunctions differ by
     1.4 × 10⁻⁸ of the largest `|ψ|`.
6. Criterion 6. The documents above; `CHANGELOG.md`: Added
   (`Multigrid::unsmoothed`, `UNSMOOTHED_MAX_ITERATIONS`), Changed (the
   three solves, the cap), Fixed (corner 105 on 650,000 cells),
   World-breaking.
7. Criterion 7. `mise run ci` passes: fmt, clippy `-D warnings`, rustdoc,
   the browser build's lints, 2,153 tests summed over debug and release
   (10 ignored, as before), MSRV 1.85.0, cargo-deny (advisories, bans,
   licences and sources ok); 7.9 minutes, and again after the fixes of
   review round 1 (the same counts, 7.8 minutes).

Review:
- Round 1 (APPROVE; the reviewer re-ran `mise run ci`, the criteria's
  tests, the scratch tool against `main` and the branch, the recorder of
  every solve, Earth's timings and the images, and tried mutations).
  R1-1 minor: no test cycled a level below the first coarse one twice
  (every W-cycle test hierarchy had three levels or fewer; a mutation
  making only the top level's second visit passed every test), and none
  checked a solve with a real W-cycle against a solution; fixed: the
  W-cycle test also runs on 40,000 cells (four levels) and checks the
  conjugate gradient method's and BiCGSTAB's true residuals; the mutation
  now fails it. R1-2 minor: the darker band of the difference image is at
  about 55° S, not 20–25° S (fixed in criterion 5). R1-3 nit: only the
  finest level's aggregates are those of the smoothed hierarchy (fixed:
  `ocean` "Solver", `multigrid` module documentation and
  `Multigrid::unsmoothed`). R1-4 nit: the smoothed hierarchy is not faster
  on every basin it solves (corner 105 with 16-hour days on 10,000 cells;
  fixed in the same documents). R1-5 nit: the design document's sentence
  on which worlds the smoothed aggregation fails on, and the
  World-breaking paragraph of the plan and `CHANGELOG.md` (corners 32, 33
  and 57 fell back on `main`; 628–758 were measured with a cap of 1,000)
  (fixed). R1-6 nit: nothing bounds the W-cycle's work if a level coarsens
  slowly (documented in the module documentation: 0.11–0.16 measured).

Follow-ups: none.
