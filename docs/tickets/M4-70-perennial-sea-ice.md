# M4-70 The perennial sea ice of the Arctic

- Status: draft
- Milestone: M4
- Depends on: M4-69
- Crates: kuniumi-sim (stages/climate: energy_balance, sea_surface)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The central Arctic Ocean keeps ice through the summer on Earth's relief,
as observed, so that its summer absorbs the sunlight of ice, not of open
water.

## Scope

Found by M4-69 (its refinement's "The Arctic" gives the numbers), on
40,000 cells against the NCEP/NCAR Reanalysis 1: in July poleward of
72.5° N the model absorbs 29–83 W/m² more than the reanalysis (the
global offset of the reanalysis's bright planet is about 17 W/m²),
because its frozen ocean melts out every summer: July to September
ice-free everywhere poleward of 70° N, its July albedo 0.35–0.38, its
September +1.4 to +3.3 °C where the reanalysis has −9.2 to +1.5 °C. The
sea ice has a fixed latent heat `L_ice` (1.24 m of ice) and no thickness,
so there is no perennial ice (the energy balance's documented limitation,
"Sea ice").

In:
- The cause on Earth's relief (the Arctic Ocean's summer budget and ice)
  and a documented change (for example a sea ice whose thickness the
  winters build and the summers melt, after Wagner & Eisenman 2015 or
  Thorndike 1992), with its source.
- The budget and the temperature scores of `kuniumi calibrate` before and
  after, every threshold of M4-60 met.

Out:
- The northern winter (M4-63).

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The Arctic's July absorbed sunlight and its September temperature
      closer to the reanalysis by an amount agreed with the owner, on
      40,000 cells; every threshold of M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-70/40k
```

## Result

_(filled in when the ticket is implemented)_
