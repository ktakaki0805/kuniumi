# M4-29 The balance step on sea-ice cells and the cost of the sea ice

- Status: draft
- Milestone: M4
- Depends on: M4-11, M4-28
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling)
- Design: 気候モデル / 計算の流れ
- Decisions: none

## Goal

The periodic state of a planet with sea ice is reached as quickly and as
closely as before the sea ice, and the climate's cost comes back towards
that of M4-10.

## Scope

In:
- Found in M4-11 (accepted by the owner as limits there). The balance step
  of M4-15 shifts each cell's seasonal cycle; under sea ice the cycle
  depends on the temperature (the heat capacity of each piece of the
  enthalpy), and stepping freezing cells made thin, fast planets of short
  years swing by 5–99 K a year. M4-11 holds the ocean cells whose sea
  freezes over in the year (below `T_f`) out of the step. Measured there:
  - Earth's periodic state lies 6.2 × 10⁻⁴ K (energy balance) and
    6.8 × 10⁻⁴ K (sea surface) from its state converged to 10⁻⁷ K
    (3 × 10⁻⁴ K before, the bound of M4-15), the coupled loop 1.18 ×
    10⁻³ K (1 × 10⁻³ K, M4-17); the tests' bounds were raised to 10⁻³ and
    1.5 × 10⁻³ K.
  - The slow planets of M4-15 (10,000 cells) take longer: 8 h, 0.1 bar,
    45°: 80 years (40 before); 24 h, 0.5 atm, 90°, 1,370 W/m²: 48 (30);
    corner 16: 44 (20); and 8 h, 0.1 bar, 60° does not settle within 100
    years (its own years take 309; about 18 before the sea ice): its
    equatorial sea dips into the ramp of the ice in some years and not in
    others, and the step swings it by up to 9 K.
  - Tried in M4-11 without success: the drift weighed by the year's
    energy, a hold from `T_m` or from 3 or 6 K below it, the held cells'
    own clamped or energy-extrapolated steps, Aitken's extrapolation of the
    held cells, a hold that stays once set.
- The cost: the Climate stage takes about 6 times as long as before the
  sea ice (10,000 cells 8.6 → 54 s, 40,000 cells 40 → 237 s): more years,
  2.65 Newton iterations a sub-step, and under ice a new matrix, its coarse
  levels and the return's `z` (another solve) in each.
- Found in M4-28 (accepted by the owner as limits there): with the sea's
  ice ramp from its freezing point (1.8 K instead of 10 K) and the winter
  inversion's decoupled diffusion, Earth's periodic states lie up to
  9.1 × 10⁻⁴ K (energy balance) and 1.09 × 10⁻³ K (sea surface) from their
  states run to 10⁻⁷ K on 40,000 cells, 1.19 × 10⁻³ and 1.50 × 10⁻³ K on
  10,000 (the tests' bound raised from 10⁻³ to 2 × 10⁻³ K); 12 h at 0.3 bar
  and 60° takes 57 years on 10,000 cells (its bound raised from 40 to 60;
  its own years without the step 91 instead of 62); Earth's energy balance
  takes 20 years and the coupled loop 22 (40,000 cells), and the Climate
  stage 1.35 to 1.59 times as long again (40,000 cells 242 → 326 s). The
  balance step still holds the cells below `T_f` (263.15 K): holding those
  below the sea's new full-ice point made the thin, fast planets slower
  (M4-28, Result). Rebuilding each sub-step's decoupled matrix and its
  coarse levels is part of the cost.

Out:
- The physics of the sea ice (M4-11, M4-28).

## Implementation notes

To be refined, and decided with the owner (it changes the periodic-state
solver of M4-15): candidates are a step in the enthalpy rather than the
temperature, a root-finder of the year map restricted to the held cells, or
a damping that catches cells that change regime from year to year; for the
cost, fewer Newton iterations (a better predictor) and a return solved
without `z` where the matrix changes little.

## Acceptance criteria

- [ ] Earth's periodic state within 3 × 10⁻⁴ K of its converged state
      again (both models), the coupled loop within 10⁻³ K (2 × 10⁻³ K
      since M4-28).
- [ ] The slow planets of M4-15 within their bounds before M4-11, the
      planet of 8 h, 0.1 bar and 60° settled.
- [ ] The Climate stage's cost at most about twice that of M4-10.
- [ ] `mise run ci` passes.

## Verification

The tests of `energy_balance`, `sea_surface` and `coupling`; timing at
10,000, 40,000 and 160,000 cells.

## Result

_(filled in when the ticket is implemented)_
