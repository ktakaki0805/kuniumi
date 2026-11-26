# M4-33 Partial years of the sea surface's frozen seas

- Status: draft
- Milestone: M4
- Depends on: M4-32
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling; the tests of sea_surface and coupling; golden values in the tests of circulation, moisture, ocean, sea_surface and the Climate stage), kuniumi-cli (tests: golden values)
- Design: 気候モデル / 計算の流れ
- Decisions: D-22

## Goal

The sea surface runs the partial years of M4-32 too: its periodic state
and the coupled loop of the Climate stage solve the frozen seas' own years
(the seas under full ice at some point of the year, below `T_fz`, from
their stepped start) between the counted years, and the sea surface of 8
hours and 0.1 bar at 60° on 10,000 cells (seed 1) reaches its periodic
state from its own warm start within 40 years.

## Scope

In (split from M4-32 with the owner, 2026-11-26; the plan, the prototype
and its measurements in M4-32, "Implementation notes"; the prototype's
sea-surface probe in the git-ignored `out/M4-32/probe/sea_probe.rs`, which
ran the held seas only; M4-32 runs the frozen seas, its Result,
"Deviation"):
- `SeaSurfaceModel`'s frozen sub-step (`FrozenSeasons::frozen_substep`,
  with `frozen_hierarchy` and `solve_annual`): its sub-step restricted to
  the frozen seas' rows, the other cells as Dirichlet values: the
  diffusion with the winter inversion's shares, the advection (the inflow
  from a non-frozen neighbour at its water temperature `θ(c_j(s+1))` on
  the right-hand side,
  the frozen seas' own inflow and outflow in the matrix, the water of
  those under full ice at `T_fz`), the upwelling and its return (the other
  cells' part known, the frozen seas' part the rank-one term of
  `multigrid::bicgstab_rank_one`); the other cells' answer through the sea
  surface's annual operator `B a + D L + q + ū` (BiCGSTAB).
- The sea surface's `Seasons::partial_years` (`run_partial_years` of
  M4-32), so that `periodic_run` and `coupled_run` run them for the sea
  surface; `sea_surface`'s `without_currents_it_is_the_energy_balance`
  back against the energy balance with its partial years.
- `slow_sea_surfaces_reach_a_stable_periodic_state`: 60° on 10,000 cells
  back in the test.

Out:
- Faster partial years where the frozen seas are strongly coupled to the
  open sea (Earth's polar seas, a snowball; M4-34).
- The coupled loop's own slowness on the thin, fast planets (the winds of
  each year's temperatures moving the edge; M4-32, "The coupled loop").

## Implementation notes

To be refined. Measured in the prototype of M4-32 (release, 10,000 cells,
seed 1; the winds and currents of the energy balance with partial years):
60° 93 → 35 years (seeds 2 and 3 24 and 30), 45° 47, 90° 19; 60° on 2,000
cells 15 → 10; Earth at 1,282 W/m² 5 → 7; Earth's sea surface 15 years and
2.8 × 10⁻⁴ K from its state → 14 and 1.7 × 10⁻⁵ K; Earth's coupled loop on
40,000 cells 18 years and 9.3 × 10⁻⁵ K → 15 and 4.2 × 10⁻⁴ K (bound
10⁻³ K); the bounds tests pass; the Climate stage (with M4-32) on Earth's
40,000 cells 94.2 → 114.8 s and on the 60° planet 64.6 → 71.8 s, the
coupled loop of the 60° planet 61 → 54 years and relaxed from year 15.
`sea_surface`'s `the_months_record_the_starts_of_their_sub_steps`, which
repeats a run's years by hand, is to follow the partial years.

## Acceptance criteria

- [ ] 8 h at 0.1 bar, 60°, on 10,000 cells, seed 1: the sea surface from
      its own warm start within 40 years, stable under 30 years without the
      step.
- [ ] The sea surface's frozen sub-step is its whole sub-step on the
      frozen seas (within 10⁻⁶ K), with currents, upwelling and the return.
- [ ] Earth's sea surface within 3 × 10⁻⁴ K and its coupled loop within
      10⁻³ K of their states, the other slow planets and the bounds tests
      within their bounds; the Climate stage's cost measured.
- [ ] `mise run ci` passes.

## Verification

The slow-planet tests of `sea_surface`, the Earth tests of `sea_surface`
and `coupling`, the bounds tests; timing of the Climate stage.

## Result

_(filled in when the ticket is implemented)_
