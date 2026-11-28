# M4-36 The cold tongue: Ekman overturning and equatorial upwelling

- Status: draft
- Milestone: M4
- Depends on: M4-37
- Crates: kuniumi-sim (stages/climate)
- Design: 気候モデル / 構成要素
- Decisions: none

## Goal

The equatorial oceans have a cold tongue where the trade winds diverge the
surface water, and the Ekman transport carries heat polewards in the tropics,
which the barotropic gyres of M4-04 lack.

## Scope

In:
- Open-ocean upwelling where the Ekman transport of M4-05 diverges (the
  equator under easterlies, the subpolar gyres), with its return.
- The heat carried by the Ekman layer and returned at depth (the shallow
  overturning cells), so that the tropical ocean heat transport approaches
  the observed 1.5–2 PW.

Out:
- A dynamical ocean.

## Implementation notes

To be refined, and decided with the owner (found in M4-05's limitations and
M4-12's scope; the stage takes the mixed layer in M4-37): the depth of the
return flow and its temperature, the coupling with the mixed layer of
M4-12, the recalibration.

## Acceptance criteria

- [ ] Earth: an equatorial cold tongue in the eastern part of the large
      ocean; the ocean's northward heat transport at 10–25° N closer to
      the observed.
- [ ] Energy conserved per sub-step.
- [ ] `mise run ci` passes.

## Verification

Sea-surface temperature maps in `out/M4-36/`.

## Result

_(filled in when the ticket is implemented)_
