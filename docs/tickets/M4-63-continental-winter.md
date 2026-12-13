# M4-63 The winter of the northern continents

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The interiors of the northern continents are no colder than observed: the
annual and winter means of Siberia and northern China within a few kelvin
of the reanalysis on Earth's relief.

## Scope

Found by M4-60 (its Result gives the numbers and the maps): after the
tuning within published ranges, the northern land is 2 to 3 K too cold in
the zonal means from 22.5° N to 72.5° N, and the annual-mean difference
map shows Siberia and northern China more than 10 K too cold, while the
oceans at the same latitudes are within a few kelvin. The land's heat
capacity is the column of air alone, and the model's heat reaches the
interiors by diffusion only, without the westerlies' advection of the
oceans' air; the winter inversion cuts the transport further under snow
in the dark.

Since M4-62 the ice sheets (land under snow the whole year) take their own
albedo and surface inversion, which brought the Antarctic plateau within a
few kelvin and cooled Greenland's ice sheet further: 7–14 K too cold above
1.5 km in the annual mean, 13–19 K in January (3–4 and 6–8 K before;
M4-62's Result), a part of the northern cold this ticket takes.

Since M4-68 `kuniumi calibrate` reports the zonal top-of-atmosphere budget
beside the reanalysis's: poleward of 72.5° N the model emits 25–30 W/m²
less than the reanalysis in January and absorbs 29–83 W/m² more in July
(M4-68's Result; the polar caps' budget is M4-69).

Since M4-69 the ice sheets emit Budyko's law at the surface they report
(below their inversion), and M4-69 found the Arctic's causes (its
refinement, "The Arctic"): in January poleward of 72.5° N the model's
surface is 5–9 K too cold, 10–20 W/m² of its 25–30 W/m² of missing
emission (the law at the model's against the reanalysis's 2 m
temperature), and the reanalysis's Arctic emits 9–20 W/m² more than the
law at its own surface (the moist polar night's air above the
inversion); July's absorption is the summer sea ice (M4-70, M4-72). Greenland's
ice sheet, emitting as its cold surface with the larger `k`, is −13.5 K
against the reanalysis above 1.5 km in the annual mean (−10.3 before) and
emits −18.8 W/m² against it (+1.9 before; M4-69's Result).

In:
- The cause on Earth's relief (the interiors' winter energy budget in the
  model against the observed) and a documented change (for example the
  advection of heat by the westerlies over land, or the heat capacity of
  the soil), with its source.
- The scores of `kuniumi calibrate` before and after, every threshold of
  M4-60 still met.

Out:
- The monsoons (M4-65).

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The annual and January errors of the northern continents' interiors
      reduced, by an amount agreed with the owner, on 40,000 cells; every
      threshold of M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-63/40k
```

## Result

_(filled in when the ticket is implemented)_
