# M4-32 The retreat of the ice edge: partial years of the frozen seas

- Status: draft
- Milestone: M4
- Depends on: M4-31
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface, coupling)
- Design: 気候モデル / 計算の流れ
- Decisions: none

## Goal

The planets of 8-hour days and 0.1 bar of M4-15 (45°, 60° and 90°, 10,000
cells, seed 1) reach their periodic state within 40 years, in both the
energy balance and the sea surface, by running the frozen seas' own years
between the counted years at a fraction of a year's cost.

## Scope

In (split from M4-31 with the owner, 2026-11-26; the prototype of M4-31,
patch, probe and logs in the git-ignored `out/M4-31/probe/`):
- Diagnosis (M4-31): from the warm start the ice edge of these planets
  retreats a cell every two to three years, in the model's own years too
  (163, 107 and 73 years without the step). A sea frozen over in winter
  forgets its start and opens only when its open neighbours have warmed;
  the balance step cannot move it (its shift of a whole cycle does not
  describe a sea that freezes over), and near the final edge the opening
  slows down. With M4-31 (the step adds no sea ice) 65, 51 and 33 years;
  the sea surface's own run of 60° on 10,000 cells 93 years from its own
  warm start (left out of its test).
- The prototype's "partial years": after each year's step, up to three
  years in which only the seas held in the year are solved, the other
  cells reset after each sub-step to their stepped cycles (the year's
  record plus the step's shift), each followed by the open cells' answer
  to the held seas' new annual means through the step's operator: 40, 26
  and 20 counted years (107, 71 and 47 partial years; with variants 36–46,
  26 to unsettled, 17–54). In the prototype each partial year was a whole
  year; the model still runs about as many years of the held seas as its
  own years.

Out:
- A warm start closer to the seasonal state's ice: it changes which
  periodic state the planets reach (M4-31, "Variants measured").

## Implementation notes

To be refined. A partial year that solves only the held seas needs a
masked sub-step in both models (the energy balance's Newton iteration on
the pieces with the other cells as Dirichlet values; the sea surface's
with its advection and the return of its upwelling), its cost measured
against a whole year; the rounds may need to reclassify the seas that open
within them (the prototype's last cells of the edge still took a year or
two each); Earth and the bounds tests must keep their bounds.

## Acceptance criteria

- [ ] 8 h at 0.1 bar on 10,000 cells, seed 1: 45°, 60° and 90° within 40
      years in the energy balance, and 60° in the sea surface from its own
      warm start.
- [ ] Earth's periodic states, the other slow planets and the bounds tests
      within their bounds; the Climate stage's cost measured.
- [ ] `mise run ci` passes.

## Verification

The slow-planet tests of `energy_balance` and `sea_surface`; timing of the
Climate stage.

## Result

_(filled in when the ticket is implemented)_
