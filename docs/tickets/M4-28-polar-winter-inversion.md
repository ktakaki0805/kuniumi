# M4-28 The polar winter: a seasonal range closer to the observed

- Status: draft
- Milestone: M4
- Depends on: M4-11
- Crates: kuniumi-sim (stages/climate)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The frozen polar ocean and the polar land swing through the seasons by about
as much as observed (about 30–35 K over the central Arctic Ocean), not only
by the 20–25 K of a single diffusive layer.

## Scope

In:
- Found in M4-11. With sea ice in the energy balance, the ocean cells under
  ice poleward of 70° N swing by about 22–26 K a year on the Earth-parameter
  world of seed 1 (40,000 cells, energy balance alone before the refit of
  `A` and `D`), as the land at the same latitudes does: the diffusion of
  the single layer (a diffusion length `√(D/B)` of about 3,000 km on Earth,
  larger than the polar cap) brings the winter cap heat from lower
  latitudes and keeps its coldest months about 10–15 K warmer than
  observed, and nothing holds the summer at the melting point of the ice
  (the warmest months a degree or two above it). The thermodynamic sea ice
  of Wagner & Eisenman (2015), with the same diffusion, gives the pole
  about 20 K (their Fig. 2).
- As landed in M4-11 (the coupled state of the Climate stage, `A` and `D`
  fitted again, 40,000 cells): the frozen ocean poleward of 70° N swings by
  28.4 K, the land there by 29.6 K, the frozen ocean poleward of 70° S by
  22.3 K. The northern polar sea is free of ice in September and the
  southern in March, where the real Arctic and parts of the Antarctic seas
  keep perennial ice: each summer melts the whole latent heat of the ramp
  (seen in the maps of `out/M4-11`; the owner left it to this ticket).
- Candidates to measure: a diffusion that weakens where the surface is
  colder than the air above it (the winter inversion decouples the surface
  from the atmosphere's heat transport), a surface temperature apart from
  the atmosphere's over snow and ice, a summer held at the melting point
  while ice melts.
- The effect on Earth's calibration (M4-02, M4-05, M4-10, M4-11) and on
  the convergence of the planets of the bounds tests.

Out:
- An ice thickness (M4-11, "Options measured").

## Implementation notes

To be refined, and decided with the owner (it changes the structure of the
energy balance and its calibration): which mechanism, its source and
parameters, the observed seasonal ranges the criterion uses (confirmed in
their sources), the cost.

## Acceptance criteria

- [ ] Earth: the seasonal range of the ocean under ice poleward of 70° N
      within a documented range of observations, with the calibration
      targets of M4-02 and M4-05 still met.
- [ ] Energy conserved per sub-step.
- [ ] `mise run ci` passes.

## Verification

Seasonal-range maps rendered to `out/M4-28/` and compared with those of
`out/M4-11/`.

## Result

_(filled in when the ticket is implemented)_
