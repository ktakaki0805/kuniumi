# M4-34 The cost of the partial years where the frozen seas are strongly coupled

- Status: draft
- Milestone: M4
- Depends on: M4-32
- Crates: kuniumi-sim (stages/climate: energy_balance)
- Design: 気候モデル / 計算の流れ
- Decisions: none

## Goal

The partial years of M4-32 cost Earth's energy balance and snowball
planets no more than they gain: their rounds converge, or stop early,
where the frozen seas are strongly coupled to the open sea around them.

## Scope

In (found in M4-32, review round 1):
- Where the frozen seas are strongly coupled to the cells around them
  (Earth's polar seas, a snowball), a partial year's change falls by only
  0.93 to 0.99 from the one before: the frozen seas follow their boundary
  and the boundary answers them through the annual operator, across a
  diffusion much stronger than the emission, so most counted years run all
  `PARTIAL_YEARS` (M4-32, "Measured"). Measured in M4-32 (release, this
  machine): Earth's energy balance on 40,000 cells 32.1 → 46.0 s in the
  same 13 years, on 10,000 7.7 → 8.9 s in 13 instead of 15; Earth at
  1,282 W/m² (a snowball, 7,089 frozen seas of 10,000) 2.2 → 12.4 s, 7 years
  instead of 5.

Out:
- The sea surface's partial years (M4-33).

## Implementation notes

To be refined. Measured in the prototype of M4-32 and not enough there:
stopping the partial years where their change falls by less than a factor
(0.5 to 0.99) left the thin planets of 45° above 40 years (and at 0.99 the
60° planet unsettled); always running the cap left the 60° planet
unsettled; the answer with the frozen seas following in its operator (the
Schur complement) diverged. Candidates: an answer that accounts for the
frozen seas' response to their boundary without diverging (an overlap of
the open cells next to them, as in overlapping Schwarz methods), or a stop
by the rounds' own convergence that keeps the thin planets' years.

## Acceptance criteria

- [ ] Earth's energy balance on 40,000 cells and Earth at 1,282 W/m² on
      10,000 cells within the time of `main` before M4-32, in no more years
      than with M4-32.
- [ ] The 8-hour planets at 0.1 bar (45°, 60°, 90°, 10,000 cells, seed 1)
      within 40 years; Earth's periodic states and the bounds tests within
      their bounds.
- [ ] `mise run ci` passes.

## Verification

Timing of the energy balance and the Climate stage; the slow-planet and
Earth tests of `energy_balance`.

## Result

_(filled in when the ticket is implemented)_
