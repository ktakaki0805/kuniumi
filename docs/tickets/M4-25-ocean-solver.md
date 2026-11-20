# M4-25 A robust solve of the currents of an ocean over the whole sphere

- Status: done
- Milestone: M4
- Depends on: M4-10
- Crates: kuniumi-sim (sparse; multigrid docs; stages/climate: ocean, coupling docs, the golden values of the tests of coupling, moisture, sea_surface and the stage; the bounds tests of lib.rs), kuniumi-cli (tests: goldens, a comment)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-12, D-22

## Goal

The currents of every basin of the planets of the bounds tests reach the
solver's tolerance, so that corner 105 no longer warns of its currents.

## Scope

In:
- Found in M4-10 (1,000 cells, seed 3). Corner 105 (13,000 km, 8-hour
  days, a 3,650-day year, 400 W/m², all ocean, 10 bar) is one basin over
  the whole sphere. Its system is solved by BiCGSTAB with the Jacobi
  preconditioner from zero (M4-04), which needed 2,872 iterations with the
  climate of the `P₂` form of the albedo; with the winds of the zenith
  angle law it stagnates at a relative residual of 2.1 × 10⁻³ after its
  20,000 iterations, while with 400,000 iterations every solve of the
  coupled loop converges (the last in 2,784): BiCGSTAB's erratic
  convergence, not an ill-posed system.
- A preconditioner for the basins' systems: the multigrid of M4-09
  (below, "Change"), so that every basin of the bounds tests converges
  well within the cap; Earth's currents unchanged within the solver's
  tolerance.
- The cap of the iterations lowered to what the preconditioned solver
  needs with a wide margin. Changed after review round 1 with the owner
  (below, "Change after review round 1"): the multigrid's solve is tried
  for at most 300 iterations, and a basin it does not solve is solved
  again from zero with the Jacobi preconditioner and its cap of 20,000,
  as before.

Out:
- The ocean model itself (M4-04): the matrix, the right-hand side, the
  tolerance and the transports and currents made from `ψ` stay as they
  are.
- A preconditioner that also suits the water worlds of 8-hour days on
  grids of 10,000 cells and more (follow-up M4-27).
- The multigrid's own method (M4-09): its aggregation, smoothers and
  V-cycle are used as they are, so that the energy balance and the sea
  surface keep their bits.

## Implementation notes

The ticket was `draft`. A scratch test module inside `ocean` (not
committed; release, this machine) captured the system (matrix and
right-hand side) of every basin of every solve of the climate of each
planet of the bounds tests (1,000 cells, seed 3: Earth, the 128 corners
and the 6 orbit planets, every year of their coupled loops) and of the
Earth-parameter world of seed 1 (every year of the coupled loop on 10,000
and 40,000 cells; the winds of the energy balance on 160,000 and 650,000
cells), and solved each again with candidate solvers.

### Diagnosis

Corner 105's coupled loop on `main` solves six systems of its one basin
(1,000 rows): 2,159, 284 and 293 iterations, then three that stagnate at
a relative residual of 2.08 × 10⁻³ after 20,000 (with 400,000 allowed
they converge after 31,181, 20,842 and 24,579). The same matrix with
synthetic stresses (zonal `sin 2φ` and `cos 3φ`, waves of `m` = 1 and 2,
random) converges in 253 to 296 iterations, on two grids: the stagnation
depends on the right-hand side. BiCGSTAB restarted from its iterate with
its residual as the new shadow residual converges in about 210
iterations more (restarted every 1,000 iterations: 1,208 to 1,215 in
all; every 200: 386 to 500).

The underlying difficulty is the β term. On a water world the
operator `r ∇²ψ + (2Ω/a²) ∂ψ/∂λ` (the β term on the sphere,
`β ∂/∂x = (2Ω/a²) ∂/∂λ`) has the spherical harmonics as eigenfunctions,
with eigenvalues `(−r l(l+1) + 2iΩm)/a²`: their imaginary part is up to
`2Ω/(r(l+1))` times their real part, 109 for `l` = 1 on corner 105
(`2Ω/r` = 218) and 36 on Earth. BiCGSTAB's stabilising steps are real
(`ω`) and do little on such a spectrum, and the Jacobi preconditioner
does not change it; the iterations grow with the grid (Earth: 425 on
10,000 cells, 951 to 1,034 on 40,000, 2,094 on 160,000, 3,511 on
650,000) and several planets of the bounds tests come close to the cap
(corner 104: 17,434; 121: 12,180; 40: 4,525; 120: 2,993).

### Options measured

Iterations (and release times of the solve on this machine, with the
setup of the preconditioner apart):

| Systems | Jacobi (`main`) | ILU(0) | Multigrid (chosen) |
| --- | --- | --- | --- |
| Corner 105, six solves | 284–20,000, three unconverged | 60–65 | 11 |
| The 129 planets of the bounds tests, every solve | up to 20,000 (105), 17,434 (104) | | at most 13 (3 planets) |
| The 6 orbit planets, every solve | up to 297 | | at most 13 |
| Earth, 10,000 cells, the world ocean (7,058 rows), every year | 423–425, 0.05 s | 81, 0.026 s | 12, 0.007 s + 0.005 s |
| Earth, 40,000 cells, the world ocean (28,718 rows), every year | 951–1,034, 0.55–0.63 s | 207, 0.27 s | 22–24, 0.06 s + 0.02 s |
| Earth, 160,000 cells, the world ocean (113,995 rows) | 2,094, 5.3 s | 478, 2.8 s | 38, 0.42 s + 0.08 s |
| Earth, 650,000 cells, the world ocean (454,088 rows) | 3,511, 39.0 s | 1,175, 27.9 s | 37, 1.76 s + 0.32 s |

Every multigrid solve converged, and its streamfunction lies within
2.1 × 10⁻⁸ of the largest `|ψ|` of the Jacobi solution wherever that
converged (Earth: 3.4 × 10⁻¹⁰ to 2.1 × 10⁻⁸; corner 105: within 5 × 10⁻¹¹
to 1.8 × 10⁻⁸ of the solution converged with 400,000 iterations).

Not chosen:
- ILU(0) (J. A. Meijerink & H. A. van der Vorst 1977, Math. Comp. 31,
  148–162): it fixes corner 105, but its iterations grow nearly as fast as
  Jacobi's with the grid (81, 207, 478, 1,175).
- Restarting BiCGSTAB (every 2,000 iterations without convergence, say):
  corner 105 in about 2,210 iterations, and the bits of every basin that
  converges within 2,000 unchanged (not world-breaking for most planets),
  but nothing gained elsewhere: Earth's 650,000 cells still take
  3,511 iterations (39 s; the currents are 36 s of the 80 s of a year
  of the coupled loop there, `coupling`, "Cost"), and BiCGSTAB's erratic
  convergence on this spectrum stays, only caught later.

### Change (design: 海流)

Each basin's system `A ψ = b` (M4-04, "Solver") is solved by BiCGSTAB
right-preconditioned by one V-cycle of the smoothed-aggregation multigrid
of M4-09 (`multigrid::bicgstab`), from zero, to the same relative
residual of 10⁻¹⁰. The hierarchy is built once per basin in
`OceanModel::new`, as the sea surface builds its own (M4-09,
"Non-symmetric systems"):

- the aggregates and smoothed prolongators of the symmetric part
  `S = (A + Aᵀ)/2` of the basin's matrix (`Multigrid::new(S)`);
- the coarse operators `Pᵀ A P` of `A` itself
  (`Multigrid::with_prolongators_of(A, &hierarchy_of_S)`).

`S` is what `Multigrid::new` needs: off its diagonal
`−(c_ij + c_ji)/2 ≤ 0` (the friction with the exponential fitting's
numerical diffusion, `r w_ij (P/2) coth(P/2)`), on it `A`'s `Σ_j c_ij`,
so its row sums are `Σ_j (c_ij − c_ji)/2 = Σ_j G_ij / 2`, zero inside a
basin up to rounding (the β fluxes of a cell, or around a coast, sum to
zero; M4-04) and positive in the rows next to the reference coast or to
the cell held at zero: a symmetric, weakly diagonally dominant M-matrix,
irreducible within its basin with a dominant row, hence positive
definite. The coarse diagonals `pᵀ A p = pᵀ S p` are positive. The
coarsest level (at most 400 rows) is solved exactly by Gaussian
elimination: it takes the basin-scale modes, where the β term dominates
and BiCGSTAB struggles; the Gauss–Seidel sweeps take the rest. A basin of
at most 400 rows is solved exactly, in one iteration.

(Superseded after review round 1: below, "Change after review round 1".)
`SOLVER_MAX_ITERATIONS` falls from 20,000 to 1,000: more than 25 times
the most measured (38, Earth on 160,000 cells; 37 on 650,000). A
multigrid iteration costs about 4.3 times a Jacobi one (650,000 cells:
47 against 11 ms), so a solve that fails on 650,000 cells stops after
about 48 s, about the time of `main`'s converging solve (39 s), instead of
16 minutes for 20,000 multigrid iterations.

API:

```rust
impl SparseMatrix {
    /// (A + Aᵀ)/2: each entry 0.5 (a_ij + a_ji), the diagonal kept;
    /// bit for bit symmetric. Panics if an entry has no mirror.
    pub fn symmetric_part(&self) -> SparseMatrix;
}
```

`BasinSystem` (private) gains its `multigrid: Multigrid`;
`OceanModel::currents` calls `multigrid::bicgstab` with it instead of
`sparse::bicgstab`. Memory: the hierarchy holds about 1.4 times the
basin's matrix (operator complexity 1.36 to 1.38 measured) plus the
prolongators. Everything stays sequential in index order.

World-breaking: every basin's `ψ` changes within the solver's tolerance
(above: about 10⁻⁹ of its largest value on Earth), and with it the
transports, the sea surface, the moisture and every climate field of
every world with an ocean; the golden values downstream of the currents
are recorded again after the invariant tests and the images.

Documents: the module documentation of `ocean` ("Solver": the method,
the diagnosis of corner 105, the measured iterations and times),
`sparse` (the ocean no longer uses its Jacobi BiCGSTAB), `multigrid`
("Non-symmetric systems": the ocean's hierarchy of the symmetric part),
`coupling` ("Cost": the currents' share of a year on 650,000 cells
measured again); `lib.rs` (`UNCONVERGED_CURRENTS` empty, with its
history); the CLI test's comment on the planets that warn;
`docs/design-ja.md` (計算の流れ: the sentence on the planets that warn
since M4-10; 構成要素 unchanged, the solver is not part of the table);
`CHANGELOG.md` (Fixed, Changed, World-breaking).

### Tests (written first)

- `sparse`: `the_symmetric_part_is_the_mean_with_the_transpose` (a 4 × 4
  matrix with a symmetric pattern by hand: the entries, the diagonal kept,
  `multigrid::is_symmetric`), `the_symmetric_part_needs_a_symmetric_pattern`
  (the panic).
- `ocean`:
  - `an_ocean_over_the_whole_sphere_converges`: corner 105's planet
    through the Crust stage (1,000 cells, seed 3) and its climate; the
    currents' solve converged within 30 iterations (prototype 11). Fails
    on `main` (stagnated at 20,000). Debug and release builds (the climate
    of the corner takes 16 s in a debug build on `main`, with its three
    stagnated solves).
  - `every_basin_converges_in_few_iterations`: every basin of Earth's
    reference ocean (40,000 cells in release builds, 10,000 in debug
    builds) within 40 iterations (prototype 24 and 12). Fails on `main`
    (about 1,000 and 425).
  - `earth_s_currents_are_those_of_the_jacobi_solve`: each basin of
    Earth's reference ocean solved again with `sparse::bicgstab` (the
    solver of `main`, its cap raised to 20,000): the streamfunction within
    10⁻⁶ of the largest `|ψ|` of the basin (prototype at most
    6.5 × 10⁻⁹). Passes on `main`; it is the criterion "Earth's currents
    within the solver's tolerance of today's".
  - `the_row_held_at_zero_is_satisfied` and `extreme_planets_stay_finite`
    (random coasts, a water world, a single cell, 1,500 to 13,000 km, 8
    and 240 hours) unchanged.
- `lib.rs`: the bounds tests with `UNCONVERGED_CURRENTS` = [] (the upper
  radius fails on `main` in release builds).
- Golden values recorded again, each named in the Result with its old
  value: the currents, the sea surface, the moisture, the coupled and
  relaxed loops, the Climate stage's fields, the CLI's climate fields.

### Change after review round 1 (decided with the owner)

Review round 1 found (R1-1) that the plan's hierarchy fails on the water
worlds of 8-hour days on grids of 10,000 cells and more, where `main`'s
Jacobi preconditioner converges ("Result", "Review", for the measurements
of three hierarchies). Put to the owner, who chose the fallback
("Jacobi への切替を追加"):

- Each basin is solved first by the multigrid's BiCGSTAB, at most
  `MULTIGRID_MAX_ITERATIONS` = 300 iterations (every basin of the bounds
  tests at most 13 on 1,000 cells, Earth's world ocean at most 38 on
  10,000 to 650,000 cells, corner 105 123 on 4,000 cells; 300 iterations
  take about 19 s on corner 105's 650,000 cells).
- If it does not converge, the basin is solved again from zero by
  `sparse::bicgstab` with the Jacobi preconditioner and
  `SOLVER_MAX_ITERATIONS` = 20,000, as on `main`, so that its solution is
  bit for bit `main`'s: no basin ends worse than before.
- Its `Solve` reports the iterations of both solves summed and the
  residual and convergence of the second.
- A preconditioner that also suits those planets is follow-up M4-27; the
  tests and documents state the multigrid's results only for the grids
  measured.
- New test `a_fast_water_world_falls_back_to_the_jacobi_preconditioner`
  (both builds): a water world of 13,000 km and 8-hour days on the
  10,000-cell grid with zonal winds, whose multigrid solve fails within
  300 iterations; the reported solve is the Jacobi one, its iterations
  added, and the streamfunction bit for bit that of `sparse::bicgstab`
  from zero. It fails without the fallback.

## Acceptance criteria

- [ ] Corner 105 of the bounds tests no longer warns of its currents and
      leaves `UNCONVERGED_CURRENTS` (empty), the bounds tests passing in
      release builds; `an_ocean_over_the_whole_sphere_converges`; a scratch
      tool reading every solve of every year of the coupled loop of the 135
      planets of the bounds tests (1,000 cells, seed 3) finds every one
      converged with the multigrid and states the most iterations
      (expected at most 20, against the 300 of the multigrid); the other
      lists of the bounds tests unchanged, measured again from the models'
      own flags.
- [ ] No basin worse than on `main` (added after review round 1):
      `a_fast_water_world_falls_back_to_the_jacobi_preconditioner`; the
      ten water worlds of 8-hour days among the corners (32, 33, 40, 41,
      56, 57, 104, 105, 120, 121) on 10,000 cells (seed 3) settle in the
      same years as on `main` without warnings, their run times stated.
- [ ] Earth's currents within the solver's tolerance of today's:
      `earth_s_currents_are_those_of_the_jacobi_solve` (10⁻⁶ of the
      largest `|ψ|`), `every_basin_converges_in_few_iterations` (at most
      40), the calibration tests of the coupled climate
      (`earth_is_calibrated_with_its_coupled_climate` and the others of
      M4-10) passing unchanged, and the largest monthly difference of
      Earth's coupled sea-level temperature from `main`'s stated (40,000
      cells; expected below 10⁻³ K, the loop's tolerance).
- [ ] `SparseMatrix::symmetric_part`:
      `the_symmetric_part_is_the_mean_with_the_transpose`,
      `the_symmetric_part_needs_a_symmetric_pattern`.
- [ ] Cost (release, this machine): the world ocean of Earth's 650,000
      cells (the winds of the energy balance) solved against `main`
      (at least 10 times faster; prototype 2.1 s with the setup against
      39 s), the hierarchies' setup of
      `OceanModel::new` stated, and Earth's coupled climate on 40,000 cells
      timed against `main` (expected no slower).
- [ ] Images in `out/M4-25/`, viewed: corner 105's current speed of
      `main` and of the branch (expected: smooth zonal jets on the branch;
      the stagnated solve's on `main` stated as seen), and the difference
      of Earth's currents (10,000 cells) from `main`'s over their largest
      value (expected below 10⁻⁶, without structure at cells).
- [ ] The golden values recorded again after the tests above and the
      images, each named with its old value; `CHANGELOG.md` (Fixed,
      Changed, World-breaking).
- [ ] `mise run ci` passes.

## Verification

```sh
mise exec -- cargo test -p kuniumi-sim --release --lib ocean
mise exec -- cargo test -p kuniumi-sim --release --lib bounds_of_the_planet_parameters
mise run ci
```

A scratch test module inside `ocean` (not committed) prints the
iterations of every solve of every planet of the bounds tests and times
Earth's 650,000 cells; a scratch Cargo package with path dependencies on
this branch and on an export of `main` writes the images.

## Result

The plan was approved by the owner as written ("計画どおり承認"): the
basins solved by BiCGSTAB preconditioned by the multigrid of M4-09, the
cap lowered from 20,000 to 1,000, and the change world-breaking. After
review round 1 found the multigrid failing on the water worlds of 8-hour
days on fine grids, the owner chose to fall back to the Jacobi
preconditioner ("Jacobi への切替を追加"; "Change after review round 1").

What was done:
- `sparse`: `SparseMatrix::symmetric_part` (`0.5 (a_ij + a_ji)` off the
  diagonal, the diagonal kept, bit for bit symmetric; panics on an entry
  without a mirror), the module documentation (the ocean no longer uses
  the Jacobi BiCGSTAB); two tests.
- `ocean`: each `BasinSystem` holds its `Multigrid`
  (`Multigrid::with_prolongators_of(A, &Multigrid::new(A.symmetric_part()))`,
  built in `OceanModel::new`); `OceanModel::currents` solves with
  `multigrid::bicgstab` at most `MULTIGRID_MAX_ITERATIONS` = 300
  iterations and, where that does not converge, again from zero with
  `sparse::bicgstab` at most `SOLVER_MAX_ITERATIONS` = 20,000 (as on
  `main`), the basin's `Solve` then the second's with the iterations of
  both; the right-hand side moved into the private `OceanModel::rhs`
  (unchanged operations, for the tests against the Jacobi solve); the
  module documentation ("Solver": the method, why `S` suits
  `Multigrid::new`, the spectrum of the β term, the diagnosis of corner
  105, the measured iterations and times, and why the second solve);
  four tests.
- `multigrid` (documentation: the ocean's hierarchy in "Non-symmetric
  systems" and the first sentence), `coupling` ("Cost": the currents'
  share of a year on 650,000 cells), `lib.rs` (`UNCONVERGED_CURRENTS`
  empty, with its history; the scratch tools of the lists), the CLI test's
  comment on the planets that warn, `docs/design-ja.md` (計算の流れ: the
  sentence on the planets that warn since M4-10, and the fallback),
  `CHANGELOG.md` (Added, Changed, Fixed, World-breaking), each limited to
  the grids measured.
- Golden values recorded again (below).
- Follow-up ticket M4-27 in `docs/tickets/README.md`.

Deviations from the plan: the fallback to the Jacobi preconditioner and
the two caps (300 for the multigrid, 20,000 for the Jacobi solve kept)
instead of one cap of 1,000, decided with the owner after review round 1;
otherwise none in the method, the API or the tests. The plan's numbers
were measured again on the branch (below); the iterations of every solve
of the bounds tests (at most 13) are those of the prototype.

Evidence:

1. Criterion 1: `UNCONVERGED_CURRENTS` is empty and both bounds tests
   (`the_bounds_of_the_planet_parameters_generate_finite_worlds_at_the_lower_radius`,
   `..._at_the_upper_radius`) and the orbits' test pass in release builds
   (`mise run ci`); on `main` the upper radius fails with the list
   emptied. `an_ocean_over_the_whole_sphere_converges` (corner 105,
   1,000 cells, seed 3, debug and release; about 15 s in a debug build):
   the currents' solve converged in 11 iterations (relative residual
   6.7 × 10⁻¹¹, the same in both builds), the coupled loop in 6 years, no
   warning; on `main` it failed (20,000 iterations, 2.08 ×
   10⁻³). The scratch tool (a test module inside `ocean`, not committed,
   recording every `Solve` of `OceanModel::currents`, release) ran
   `stages::climate::climate` on the Crust-stage worlds of the 135 planets
   of the bounds tests (1,000 cells, seed 3) and read each model's own
   flags: 20,627 solves of every year, none unconverged, at most 13
   iterations (corner 56; 19,932 solves in at most one iteration, the
   basins of at most 400 rows; 267 in 6–10; 428 in 11–13); every energy
   balance and moisture settled, every coupled sea surface but orbits 0
   and 3 (`UNSETTLED_ORBITS`), 1,993 years summed over the loops: the
   other lists unchanged. Corner 105 settles in 6 years, Earth in 12.
   Run again with the fallback: the same numbers, no basin falling back.
2. Criterion 2 (no basin worse than on `main`):
   `a_fast_water_world_falls_back_to_the_jacobi_preconditioner` (13,000
   km, 8-hour days, the 10,000-cell grid, zonal winds `−0.1 cos 3φ` Pa,
   debug and release): the multigrid's solve stops at a relative residual
   of 9.25 after its 300 iterations, the reported solve is the Jacobi one
   (1,543 iterations, 4.9 × 10⁻¹¹) with 1,843 iterations, and the
   streamfunction is bit for bit `sparse::bicgstab`'s from zero; with the
   fallback disabled the test fails. The ten water worlds of 8-hour days
   on 10,000 cells (seed 3; the in-crate scratch tool on the branch, the
   scratch package on `main`; release): every one settles in the same
   years as on `main` (3 to 14), without warnings, every final solve
   converged; 3 to 10 of their large solves (one a year) fell back
   (corners 33, 105 and 121 every year, whose streamfunctions of 105 and
   121 are bit for bit `main`'s; 120's within 1.6 × 10⁻⁸ of the largest),
   the others
   converged with the multigrid in up to 299 iterations; run times 5.5 /
   3.0 / 6.9 / 4.4 / 15.1 / 7.9 / 10.0 / 6.7 / 27.4 / 8.3 s against
   `main`'s 4.1 / 2.2 / 6.1 / 3.5 / 12.8 / 6.6 / 9.4 / 5.4 / 26.2 / 6.7 s
   (corners 32, 33, 40, 41, 56, 57, 104, 105, 120, 121; 5 to 36 % longer).
   Review round 2 found slower water worlds falling back too (13,000 km,
   12-hour days on 40,000 and 160,000 cells, 16-hour days on 40,000;
   streamfunction bit for bit `main`'s, the climate about 18 % longer),
   none worse than on `main`.
3. Criterion 3: `earth_s_currents_are_those_of_the_jacobi_solve`: every
   basin of Earth's reference ocean within 3.4 × 10⁻¹⁰ (40,000 cells, 3
   basins) and 1.7 × 10⁻⁹ (10,000 cells, 4 basins) of the Jacobi
   solution's largest `|ψ|` (bound 10⁻⁶; on `main` 0, the same solver);
   `every_basin_converges_in_few_iterations`: at most 24 (40,000 cells)
   and 13 (10,000 cells) iterations, bound 40 (on `main` 956). The
   calibration tests of M4-10 pass with the same printed values
   (`earth_is_calibrated_with_its_coupled_climate`: 287.991 K, `P₂`
   −27.973 K, worst band 4.44 K, 1.0957 m/yr, 24.93 kg/m²;
   `earth_stays_calibrated`: 287.718 K, −28.751 K, 3.45 K;
   `earth_keeps_its_planetary_albedo`: 0.2998). Scratch Cargo package
   (path dependencies on this branch and on an export of `main`,
   release): Earth's climate on 40,000 cells
   (seed 1) settles in 12 years on both, its coupled monthly sea-level
   temperatures within 9.0 × 10⁻⁹ K of `main`'s (480,000 values, of up
   to 307.5 K) and its streamfunction within 2.8 × 10⁻⁹ of the largest
   `|ψ|`; the world ocean of 650,000 cells (the winds of the energy
   balance) within 2.1 × 10⁻⁸.
4. Criterion 4: `the_symmetric_part_is_the_mean_with_the_transpose` (a
   4 × 4 matrix by hand, the rounded `0.5 (−0.1 − 0.2)` on both sides,
   `is_symmetric`, a symmetric matrix its own part bit for bit, the empty
   matrix), `the_symmetric_part_needs_a_symmetric_pattern`.
5. Criterion 5 (release, this machine, the scratch package): the world
   ocean of Earth's 650,000 cells (454,088 rows; 5 basins) with the winds
   of the energy balance: `OceanModel::new` 0.16 s on `main` and 0.46 s
   on the branch (the hierarchies 0.30 s), the solve 36.86 s (3,511
   iterations) against 1.68 s (37): 22 times faster, 17 times with the
   hierarchies. Earth's climate on 40,000 cells 44.4 s on `main`, 38.2 s on
   the branch (12 years each).
6. Criterion 6: images in `out/M4-25/` (scratch package: the worlds of
   `kuniumi_sim::generate` with one erosion step, written by
   `world_dir::write` on `main` and on the branch, equirectangular,
   1,024 × 512):
   - `corner105_speed_main.png`, `corner105_speed_branch.png` (viridis,
     0 to 0.012 m/s, the largest speed of both): on both an equatorial jet
     band about 20° wide, the fastest cells near 0.012 m/s, weak flow
     elsewhere; `main` has besides a band of fast flow (about half the
     equatorial jet's) along 80–85° N that the branch does not have, where
     the branch's two polar caps look alike (a weak band near 75° in each).
     `main`'s world warns of its currents (relative residual 2.077 ×
     10⁻³), the branch's has no warning.
   - `corner105_difference_log10.png` (log10 of `|Δu| / max speed`, −12
     to 0): smooth, from about −2.5 at the south pole to about −0.3 at the
     north pole (largest 0.48): `main`'s stagnated solve is wrong
     everywhere, most in the north.
   - `earth10k_speed_main.png`, `earth10k_speed_branch.png`: the same
     picture (western boundary currents along the continents' eastern
     coasts, zonal bands in the open ocean); largest speed 0.0971 m/s on
     both.
   - `earth10k_difference_log10.png`: land at −12 (no difference), the
     ocean at about −10 to −9, smooth over the basins, slightly larger
     along coasts and in the southern ocean, no structure at the scale of
     the cells; the largest `|Δu|` 1.5 × 10⁻⁹ of the largest speed.
7. Criterion 7: the golden values recorded again after the tests above
   passed and the images were viewed: the currents
   `0x6354_B0B4_4920_2B75` → `0xF1E6_5EA6_B904_400D`, the sea surface
   `0xEEC2_7DC7_6648_0527` → `0xB3D1_2ECC_E863_CA4C`, the moisture
   `0x57A4_1BC7_5EBF_5C8A` → `0xE689_A8F4_B4D6_4E8A`, the relaxed loop
   `0x262C_EAC2_9E36_16D2` → `0x3936_5387_E62D_E8FC` (its last change
   8.14488922316059e-4 → 8.14488922799228e-4 K, still 35 years, relaxed
   from year 5), the Climate stage's 30 fields (every one changed;
   `temperature_annual` `0xBDF5_F6C7_C7AE_E0D9` → `0xE118_ADB5_E7E7_8BE5`)
   and the CLI's 30 climate fields (`temperature_annual`
   `0xFD1E_72AF_2F68_1F30` → `0x651D_8A5E_8E32_63E0`, `current_east`
   `0xE321_AB78_E59E_0C36` → `0x894E_1BA9_73C0_1150`); its 16 other fields
   and the sea level unchanged. The fallback changes none of them (Earth's
   basins and the relaxed loop's corner 72 never fall back): the golden
   tests pass unchanged after it. `CHANGELOG.md`: Added, Changed, Fixed,
   World-breaking.
8. `mise run ci` passes: fmt, clippy `-D warnings`, rustdoc, the browser
   build's lints, 2,129 tests summed over debug and release (10 ignored,
   as before), MSRV 1.85.0, cargo-deny (advisories, bans, licences and
   sources ok); 9.5 minutes (after the fallback; 2,127 before it).

Review:
- Round 1 (CHANGES_REQUESTED; the reviewer re-ran `mise run ci`, the
  criteria's tests, the every-solve tool with true residuals, the
  comparison with `main` and the images). R1-1 blocker: on 8-hour water
  worlds the hierarchy of the plan fails on grids finer than about 2,000
  cells, where it has levels above the coarsest whose Galerkin operators
  `Pᵀ A P` are skew-dominated and not diagonally dominant, so that their
  Gauss–Seidel sweeps need not converge; its BiCGSTAB then stagnates or
  diverges, where `main` converges (the default grid is 650,000 cells).
  R1-2 major: the tests and documents generalise from 1,000 cells. R1-3
  nit: the `Crates:` line omits the golden values re-recorded in the
  climate's tests.
- Measured after round 1 (scratch test module inside `ocean`, not
  committed; release; the winds of the energy balance; iterations, cap
  1,000 for the multigrids and 20,000 for Jacobi):

  | Planet, cells | Plan (smoothed aggregation) | Plain aggregation | Jacobi (`main`) |
  | --- | --- | --- | --- |
  | Corner 105, 1,000 | 11 | 18 | 2,159 |
  | Corner 105, 4,000 | 123 | 38 | 754 |
  | Corner 105, 10,000 | fails (1.10) | 49 | 1,539 |
  | Corner 105, 40,000 | fails (79.7) | 113 | 4,170 |
  | Corner 105, 160,000 | fails (75.5) | 191, 2.3 s | 10,640, 37.9 s |
  | Corner 105, 650,000 | fails (1.85 × 10⁵), 62 s | 491, 23.9 s | fails (4.8 × 10⁻⁶), 296 s |
  | Corners 41 and 121, 10,000 | fail (2.72, 1.26) | 49 | 1,411, 1,516 |
  | Earth, 10,000 / 40,000 | 13 / 24 | 33 / 69 | 416 / 956 |
  | Earth, 160,000 | 38, 0.41 s | 132, 1.16 s | 2,094, 5.3 s |
  | Earth, 650,000 | 37, 1.6 s | fails (7.5 × 10⁻⁴), 34 s | 3,511, 36 s |

  Plain aggregation (the unsmoothed tentative prolongator, so that each
  coarse level `Pᵀ A P` is again an M-matrix with non-negative row sums,
  whose Gauss–Seidel sweeps converge; Y. Notay 2012, "Aggregation-based
  algebraic multigrid for convection-diffusion equations", SIAM J. Sci.
  Comput. 34, A2288–A2316) solves the fast water worlds but not Earth's
  650,000 cells within 1,000 iterations; the hierarchy of the plan solves
  Earth but not the fast water worlds; the symmetric part's own hierarchy
  (`Pᵀ S P` coarse operators, the reviewer's measurement) solves corner
  105 in 162 and 463 iterations on 10,000 and 40,000 cells but Earth's
  40,000 in 177. No single preconditioner measured is robust on every
  planet; put to the owner (the plan's premise does not hold), who chose
  the fallback to the Jacobi preconditioner and a follow-up ticket for a
  preconditioner that suits those planets. Resolved: R1-1 by the fallback
  (no basin worse than on `main`, criterion 2); R1-2 by the test of the
  fallback on a 10,000-cell water world of 8-hour days and the documents
  limited to the grids measured (`ocean` "Solver", the constants,
  `multigrid`, `coupling` "Cost", `lib.rs`, `docs/design-ja.md`,
  `CHANGELOG.md`); R1-3 by the `Crates:` line.
- Round 2 (APPROVE; the reviewer re-ran `mise run ci`, the criteria's
  tests, the every-solve hook with true residuals, the ten 8-hour corners
  on 10,000 cells against `main`, further water worlds, Earth's 40,000
  and 160,000 cells, and regenerated the images; R1-1 to R1-3 resolved).
  R2-1 minor: the documents and M4-27 named only the water worlds of
  8-hour days, while 13,000 km water worlds with 12- and 16-hour days
  fall back too on 40,000 cells and more (fixed: `ocean` "Solver",
  `lib.rs`, `multigrid`, `coupling` "Cost", `CHANGELOG.md`,
  `docs/design-ja.md`, and M4-27's scope and criteria). R2-2 nit: "the
  multigrid fails" where it often fails, "large solves a year" where one
  a year, a long documentation line (fixed).

Follow-ups: M4-27 (a preconditioner for the currents of fast-rotating
water worlds on fine grids).
