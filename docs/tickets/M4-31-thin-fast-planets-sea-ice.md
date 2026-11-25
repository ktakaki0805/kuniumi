# M4-31 The thin, fast planets under sea ice

- Status: draft
- Milestone: M4
- Depends on: M4-29
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling)
- Design: 気候モデル / 計算の流れ
- Decisions: none

## Goal

The planets of 8-hour days and 0.1 bar among the slow planets of M4-15
reach their periodic state within 40 years again, the one at obliquity 60°
included.

## Scope

In (split from M4-29 with the owner, 2026-11-25; the prototype of M4-29,
patch and logs in the git-ignored `out/M4-29/prototype/`):
- On 10,000 cells (seed 1) with the extrapolation of M4-29: 45° 71 years
  (bound 80), 90° 45 (bound 50), 60° not settling within 100 years (its
  last change 0.14 K); before the sea ice of M4-11 11, 18 and 15 years
  in the prototype of M4-15, the bound 40.
- Diagnosis (M4-29): at 60° a sea frozen for 5 weeks a year above `T_f`,
  and so not held by the balance step, cycles with a period of 3 to 4
  years (its September mean by 0.12–0.21 K): its freeze-up week moves,
  and the step, weighing its drift by the memory of open water
  (`φ` = 0.90), overshoots, in a cycle the damping does not catch. Under
  0.1 bar the air over the ice (`C_air` = 1.02 × 10⁶ J m⁻² K⁻¹) forgets
  57 % of a perturbation in each sub-step. At 45° and 90° the ice retreats
  over decades from the warm start (at 45° the held cells fall from 3,330
  in year 4 to 1,134 in year 59), and a cell frozen on 1 January carries
  almost no heat in its start, so no shift of it speeds up the retreat.
- Measured in M4-29 without success: freeing the held cells or stepping
  them by their own memory (the short-year corners swing), dampings
  (halving on any reversal, doubling back after two years, halving where
  the pieces change), a per-cell Aitken extrapolation, a two-term vector
  extrapolation; holds by memory relative to open water (60° in 53 years,
  45° 81), where the air forgets 90 % (60° 53, 45° 97, Earth's sea
  surface 1.41 × 10⁻³ K from its state) or 75 % (60° 54, 45° 84), and
  those only for cells whose drift reversed (60° unsettled).

Out:
- The cost (M4-30).

## Implementation notes

To be refined. Candidates: a start of the year that is not the same for
every cell (a step at the phase where each cell holds its heat, its
summer); a warm start closer to the seasonal state's ice (the annual-mean
balance overstates the ice of these planets); a hold for the cycling cells
that leaves the retreating ones stepped.

## Acceptance criteria

- [ ] 8 h at 0.1 bar and 45°, 60° and 90° (10,000 cells, seed 1) each
      reach a stable periodic state within 40 years.
- [ ] Earth's periodic states and the other slow planets within the
      bounds of M4-29.
- [ ] `mise run ci` passes.

## Verification

The slow-planet tests of `energy_balance` and `sea_surface`.

## Result

_(filled in when the ticket is implemented)_
