# M4-55 The tropical ocean heat transport by the Ekman transport

- Status: draft
- Milestone: M4
- Depends on: M4-08, M4-50, M4-61
- Crates: kuniumi-sim (stages/climate: circulation, sea_surface, sea_surface/overturning, and their tests)
- Design: 気候モデル / 構成要素; 気候モデル / 計算の流れ; 気候モデル / 較正：地球を正解として使う
- Decisions: D-08

## Goal

The Ekman overturning carries the tropical ocean's heat polewards by the
Ekman transport across the tropics, under trades as strong as observed,
with the deep ocean's heat returned where it physically goes, rather than
by the deep ocean's heat returned in proportion to the ocean's area.

## Scope

Found by M4-50 (its "The refinement" gives the numbers; the owner's
decision of 2026-12-02 sends it here, after the calibration on Earth's
topography): on the Earth-parameter worlds of seeds 1 to 32 on 10,000
cells and 1 to 9 on 40,000 the deep ocean gains 4.9 to 9.0 PW, its water
rising at 16–20 °C and sinking at 21–27 °C mostly within 5° of the
equator, and returned by area (M4-36's choice) that heat carries 1.8 to
3.9 PW across 10° N and S, 1.3 to 1.9 times the whole transport, while the
Ekman volume across 10–20° is 2 to 15 Sv under the circulation's trades of
−1.3 to −3.0 m/s (observed 5–7 m/s; `circulation`'s "Limitations"). With
the deep ocean's heat returned where the water rises the world of seed 1
on 10,000 cells carries 0.02–0.06 PW and has no cold tongue; where
it sinks, 0.31–0.53 PW. The transport on generated worlds follows the
volume upwelled near the equator, and with it the extent of the equatorial
ocean (0.91 to 2.86 PW at 10–20°, about 0.18 + 2.22 `f_eq` PW).

Widened by M4-61 (the owner's decision of 2026-12-10, its option 1): with
the values tuned on Earth's relief by M4-60 as the defaults the
calibration world (seed 1, 40,000 cells) carries 0.89, 0.97 and 0.97 PW
at 10, 15 and 20° N in the coupled state (1.29, 1.33 and 1.29 before) and
0.91–1.04 PW southwards, the world of seed 7 (10,000 cells) 0.77 PW at
10° S, and the calibration world's equator is 1.58 and 1.29 K colder than
its 5–10° N and S (3.12 and 3.38 K before; at least 2 K as observed in the
eastern Pacific until then). M4-61 lowered the tests' bounds to what the
worlds measure with a margin (0.8 PW, 0.7 on 10,000 cells, 0.6 on the
other worlds; 1 K): this ticket raises them back towards the observations.

In:
- The trades' strength over the tropical oceans against observations on
  Earth's topography (M4-08's harness), and the circulation's change that
  makes them so, with its effect on the Ekman transport across 10–20°.
- Where the deep ocean's heat returns (where the water rises, sinks, or
  where deep water forms; the volume of the equatorial upwelling against
  the observed, about 50 Sv in the central and eastern Pacific, Wyrtki
  1981), measured against the observed tropical transport and cold tongue
  on Earth and on M4-50's scans.
- The tests' bounds of M4-61 (the transport at 10–20° N and S, the cold
  equator) raised towards the observations again.
- The parameters of the coupled state tuned again if the change moves the
  Earth calibration's scores (M4-60's search; world-breaking), every
  threshold of M4-60 still met.

Out:
- The thermocline's bounds (M4-53).

## Implementation notes

To be refined after M4-08, from M4-50's probe (`out/M4-50/proto/`: the
split of the implied transport, the hook `PROTO_RETURN`, the scans).

## Acceptance criteria

- [ ] To be set in the refinement (for example: on Earth's topography the
      transport at 10–20° N within the observed 1.5–2 PW with the Ekman
      transport carrying most of it).
- [ ] `mise run ci` passes.

## Verification

```sh
cargo test --release -p kuniumi-sim overturning
```

## Result

_(filled in when the ticket is implemented)_
