# M4-67 The coupled loops newly unsettled under the Earth-tuned climate

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loops of the hot water worlds of 10 bar, 8-hour days and a
90-day orbit (corners 112–114 of the bounds tests) on 10,000 cells, and
the 1,000-cell loops off the bounds tests' box that M4-61 left unsettled,
settle under the Earth-tuned climate at least as often as before it.

## Scope

Found by M4-61 (its Result gives the numbers; the owner's decision of
2026-12-10 records the loops that do not settle): with the values tuned
on Earth's relief by M4-60 as the defaults (the coupled state's energy
balance, the sea surface's `γ` and the moisture), 23 of the 36 loops of
corners 112–114 at seeds 1 to 12 on 10,000 cells are not periodic after
100 years (9 with the stable column of M4-58, M4-59's scan; corner 114 at
every seed but 3, corner 112 at 8 seeds and corner 113 at 4), their last
changes 0.015 to 7.0 K, every value finite
(`out/M4-61/scan-hot10k.tsv`). M4-61's test of the finer grids takes two
loops that settle (corner 112 at seed 4, corner 113 at seed 7) in place
of corner 114 at seed 2.

Widened with the owner's acceptance of M4-61's newly unsettled loops off
the bounds tests' box (2026-12-10): on 1,000 cells, of M4-38's 864
planets 18 coupled loops are not periodic after 100 years (11 before, all
still): newly corner 48 (1,500 km, 8-hour days, a 90-day orbit,
2,500 W/m², the most water, 0.1 bar) at obliquity 0° at seeds 2 and 6
(e = 0.0167) and 2, 5 and 6 (e = 0.3), and corner 16 (the same without
water) at obliquity 0° at seed 8 with e = 0.3 (58 K in its last year) and
at seed 3 with e = 0.6 (1.07 K); and of corners 112–127 at seeds 4 to 10
four (two before): newly corner 112 at seed 6 and corner 114 at seeds 6
and 9 (`out/M4-61/scan-offbox.tsv`, `scan-cli.tsv`, with the models of
before in `scan-*-m4_60.tsv`).

Since M4-62 (the coupled state's ice sheets and its `A` of 208.25 W/m²;
its Result and `out/M4-62/scan-*.tsv`): on 10,000 cells 23 of the 36
loops are not periodic after 100 years, as before (corner 112 at seeds 2,
3, 5, 6 and 8–11, corner 113 at seeds 2, 6 and 12, corner 114 at every
seed), and the finer-grid test takes corner 113 at seed 4 in place of
seed 7; of corners 112–127 at seeds 1 to 10 on 1,000 cells two (corner
112 at seeds 1 and 8); of M4-38's 864 planets 18, as before, corner 16 at
obliquity 0° and e = 0.0167 at seeds 5 and 8 newly (7.6 and 13.2 K in
their last year; the ice sheets of its poles at seed 5, `A` too at seed
8) and corner 16 at 0° at seed 3 with e = 0.6 and corner 48 at 0° at seed
1 with e = 0.0167 newly settled.

Since M4-69 (the ice sheets' emission at their reported surface within
the linear law's range, `k` 6.5 K/km and `A` 209.0 W/m², which moves the
hot water worlds through `A`; its Result and `out/M4-69/scan/*.tsv`): on
10,000 cells 19 (23 before) of the 36 loops are not periodic after 100
years (corner 112 at seeds 2, 3, 5, 6 and 8–11, corner 113 at seeds 10
and 12, corner 114 at every seed but 4, 6 and 9; their last changes
0.0043 to 2.16 K, every value finite), and the finer-grid test takes
corner 112 at seed 12 in place of corner 113 at seed 4; of corners
112–127 at seeds 1 to 10 on 1,000 cells two (corner 112 at seed 8 and
corner 114 at seed 5; corner 112 at seed 1 settles); of M4-38's 864
planets 19 (18 before; the owner accepted them), corner 16 at 0° with
e = 0.6 at seed 3 and corner 48 at 0° with e = 0.0167 at seed 1 newly,
corner 16 at 0° with e = 0.3 at seed 8 newly settled; every planet of
the bounds tests at seeds 1 to 3 settles.

In:
- The mechanism (as M4-59 measured it before: the equatorial band against
  the extratropics, several periodic states) under the tuned parameters,
  and which of them (`A`, `D`, the albedos, `g`, `γ`) moves these planets.
- The same for the 1,000-cell loops newly unsettled off the box: corner
  48 and the dry corner 16 at obliquity 0°, and corners 112 and 114 at
  seeds 4 to 10.
- A remedy within the design that keeps every threshold of M4-60 on
  Earth's relief and Earth's own loop, or the owner's acceptance of the
  remainder.

Out:
- The 1,000-cell loops of corners 112–114 that were already unsettled
  before M4-61 and stay chaotic (M4-54).

## Implementation notes

To be refined after M4-61, from its scan.

## Acceptance criteria

- [ ] To be set in the refinement (for example: at most 9 of the 36 loops
      of corners 112–114 at seeds 1 to 12 on 10,000 cells and at most 11
      of M4-38's 864 planets not periodic after 100 years).
- [ ] `mise run ci` passes.

## Verification

The scans of M4-61 run again (corners 112–114 at seeds 1 to 12 on 10,000
cells; M4-38's 864 planets and corners 112–127 at seeds 1 to 10 on 1,000
cells).

## Result

_(filled in when the ticket is implemented)_
