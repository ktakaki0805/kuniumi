# M4-51 The coupled loops newly unsettled off the bounds tests' box

- Status: draft
- Milestone: M4
- Depends on: M4-49
- Crates: kuniumi-sim (stages/climate: coupling, energy_balance)
- Design: 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loops that M4-49 left unsettled off the bounds tests' box
settle again: those of corner 16 that the refit of `A` and `D` unsettled
and those of the hot water worlds that the Ekman overturning unsettled.

## Scope

Found in M4-49's review (finding R1-1; M4-49's Result gives the numbers):
in the scan of ticket M4-38 (corners 16, 17, 19, 48, 49, 51, 64 and 96 of
the bounds tests and orbit 0 at obliquities 0, 45, 60 and 90° and
eccentricities 0.0167, 0.3 and 0.6, seeds 1 to 8, 1,000 cells, the
Climate stage's models) the coupled loops of corner 16 (1,500 km, the
gravity of the smallest bulk density, 8-hour days, a 90-day year,
2,500 W/m², no water, 0.1 bar; its only seas the cells at the sea level)
that are not periodic after 100 years rose from 24 (ticket M4-39's scan,
`out/M4-39/probe/scan_864/impl/all.txt`) to 30 with M4-49
(`out/M4-49/branch/scan/warn.all`): 8 newly unsettled (obliquity 45° at
e = 0.3 seed 1 and e = 0.6 seeds 5 and 8; 60° at e = 0.6 seed 2, e = 0.3
seed 5 and e = 0.0167 seed 8; 90° at e = 0.0167 seed 2 and e = 0.3 seed
3) and 2 newly settled (60° at e = 0.0167 seed 1, 90° at e = 0.3 seed 5).
With `main`'s code at c6ce2c1 (the sea surface without the overturning)
and M4-40's `A` = 203.0 W/m² and `D⊕` = 0.400 W m⁻² K⁻¹ alone, 7 of the
8 do not settle either, nor do the 2 that M4-49 settles
(`out/M4-49/main/logs/corner16_new_ad.log`): the refit of `A` and `D`,
not the overturning, unsettles them. Corner 16's energy balance does not
settle in 25 of its runs, as before.

Found in M4-49's second review (finding R2-1): three hot water worlds of
the same scan that settled before M4-49 are not periodic after 100 years
with the overturning in the stage: corner 48 (1,500 km, 8-hour days, a
90-day year, 2,500 W/m², the most water, 0.1 bar) at obliquity 45° at
seeds 4 (e = 0.0167; 0.029 K in its last year) and 6 (e = 0.3;
1.8 × 10⁻³ K), and orbit 0 (Earth under 2,500 W/m² with 8-hour days and
0.1 bar) at obliquity 0° at seed 4 (e = 0.0167; 4.41 K; the CLI's
warnings test's planet since M4-49). `main`'s code with M4-40's `A` and
`D` alone settles them in 20, 23 and 67 years
(`out/M4-49/main/logs/noncorner16_new_ad.log`): the overturning, not the
refit. Against M4-39's scan 28 loops newly settle (all 18 of corner 48's
among them). The stage warns of each
(`Climate::warnings`); every value stays finite. Every planet of the
bounds tests (seeds 1 to 3) still settles.

In:
- Why the dry planet's loop is sensitive to `A` and `D` (its circulation
  of a world without water, the diffusion `D` scaled by the rotation, the
  relaxation and the partial years of its frozen sea-level cells), and
  why the three hot water worlds do not settle with the overturning (with
  the hot water worlds of M4-46 in mind).
- A remedy within the design, measured on the scan of the 864 planets and
  on the bounds planets at seeds 1 to 3.

Out:
- The hot water worlds on finer grids (M4-46), Earth's loop (M4-47),
  corner 16's energy balance.

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] Corner 16's coupled loops in M4-38's 864-planet scan settle at least
      as often as in M4-39's scan (24 not periodic after 100 years), and
      the three hot water worlds above settle.
- [ ] Every planet of the bounds tests still settles at seeds 1 to 3.
- [ ] `mise run ci` passes.

## Verification

The scan of M4-38's 864 planets through the stage (M4-49's
`out/M4-49/branch/scan_stage.sh` and `lists_warn.txt`).

## Result

_(filled in when the ticket is implemented)_
