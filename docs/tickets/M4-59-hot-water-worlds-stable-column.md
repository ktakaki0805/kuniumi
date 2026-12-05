# M4-59 The hot 10-bar water worlds on 10,000 cells under the stable column

- Status: draft
- Milestone: M4
- Depends on: M4-58
- Crates: kuniumi-sim (stages/climate: sea_surface, coupling, and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ
- Decisions: D-08

## Goal

The coupled loops of the hot water worlds of 10 bar and 8-hour days
(corners 112–114 of the bounds tests) settle on 10,000 cells with the
stable column of M4-58, as they did with M4-54's lateral mixing before it.

## Scope

Found by M4-58 (its "The refinement"; the owner's decision of 2026-12-05
accepts them and sends them here): with the stable column, of the 18 loops
of corners 112–114 at seeds 1 to 6 on 10,000 cells, which M4-54 settled,
4 are not periodic after 100 years: corner 114 at seed 1 (2.5 K in its last
year; it settles in 204 years when run on to 300), corner 113 at seed 5
(0.020 K), corner 114 at seeds 4 and 6 (0.13 and 0.096 K)
(`out/M4-58/probe/scan/t_f_nw`, `s_f_nw` and the branch's `br_hot10k`,
`br_s456`). Their thermocline's water had warmed their equator more than
their whole upwelling cooled it (corner 112 at seeds 1 to 3: 1.26 × 10¹⁶
against 9.95 × 10¹⁵ W), so the law takes a large term out of their
balance; corner 112's loops settle in about half the years they took.

In: these loops (and the 1,000-cell loops of the same class, which stay
chaotic), the mechanism of their slow or wandering modes under the stable
column, a remedy within the design, measured on the bounds planets at
seeds 1 to 3 on 1,000 and 10,000 cells and on Earth, and the owner's
choice.

Out:
- The stable column itself (M4-58).

## Implementation notes

To be refined: start from M4-58's probe (`out/M4-58/probe/`) and M4-54's
(`out/M4-54/probe/`), whose traces and long runs show these loops' modes.

## Acceptance criteria

- [ ] The 4 loops above settle within 100 years, or the owner accepts a
      measured remainder; the bounds planets' loops at seeds 1 to 3 and
      Earth's calibration kept.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim coupling
```

## Result

_(filled in when the ticket is implemented)_
