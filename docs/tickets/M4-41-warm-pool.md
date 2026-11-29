# M4-41 The warm pool: equatorial easterlies and a tilted thermocline

- Status: draft
- Milestone: M4
- Depends on: M4-40
- Crates: kuniumi-sim (stages/climate: circulation, sea_surface)
- Design: 気候モデル / 構成要素
- Decisions: none

## Goal

The cold tongue of the large ocean lies in its east, with a warm pool in its
west, as on Earth (the Pacific's warm pool about 29–30 °C, its cold tongue
about 24–25 °C in the annual mean).

## Scope

Split from M4-36 by the owner (2026-11-29). M4-36 found that the circulation
of M4-03 has no equatorial easterlies: at `f = 0` its wind is the pressure
gradient over the friction, straight down the gradient, so over the large
ocean the winds converge meridionally into the thermal equator and the
zonal wind within 3° of the equator is about 0 (−0.19 to +0.09 m/s on the
Earth-parameter world). With the Ekman overturning the coupled loop then
cools the whole equator of the large ocean (about 25 °C from west to east),
with no warm pool, and the narrow ocean between the continents cools to
15–19 °C because the upwelled water's temperature follows the local water
down.

In:
- Equatorial easterlies in the circulation, for example from the zonal
  pressure gradient of the sea-surface temperature (R. S. Lindzen &
  S. Nigam 1987, J. Atmos. Sci. 44, 2418–2436) or from the momentum of the
  trades.
- The temperature of the upwelled water from a thermocline whose depth
  follows the zonal stress along the equator (S. E. Zebiak & M. A. Cane
  1987, Mon. Wea. Rev. 115, 2262–2278, `T_sub(h)`), which also bounds the
  cooling of strong upwelling.

Out:
- Interannual variability (ENSO): the model is periodic.

## Implementation notes

To be designed and decided with the owner.

## Acceptance criteria

- [ ] Earth: the equator of the large ocean warmer in its west than in its
      east (bound to be set from the design; about 5 K across the Pacific).
- [ ] `mise run ci` passes.

## Verification

Sea-surface temperature maps in `out/M4-41/`.

## Result

_(filled in when the ticket is implemented)_
