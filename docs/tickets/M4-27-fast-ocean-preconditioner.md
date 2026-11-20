# M4-27 A preconditioner for the currents of fast-rotating water worlds on fine grids

- Status: draft
- Milestone: M4
- Depends on: M4-25
- Crates: kuniumi-sim (multigrid; stages/climate: ocean)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08, D-12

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

Out:
- The ocean model (M4-04) and the tolerance.

## Implementation notes

To be refined: the method, its cost on Earth's 650,000 cells (now 1.7 s
with the smoothed aggregation) and on the water worlds of 8-hour days, and
whether Earth's currents keep their bits (a method tried only where the
smoothed aggregation fails keeps them).

## Acceptance criteria

- [ ] The ten water worlds of 8-hour days among the corners of the v1
      range (32, 33, 40, 41, 56, 57, 104, 105, 120, 121) and the water
      worlds of 13,000 km with 12- and 16-hour days converge on 10,000,
      40,000 and 160,000 cells without the Jacobi fallback, and corner 105
      on 650,000 cells reaches the tolerance.
- [ ] Earth's currents within the solver's tolerance of today's, and no
      slower on 40,000 and 650,000 cells.
- [ ] `mise run ci` passes.

## Verification

A scratch tool printing the iterations of every basin's solve of those
planets on each grid, in release.

## Result

_(filled in when the ticket is implemented)_
