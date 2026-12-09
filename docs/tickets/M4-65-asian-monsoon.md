# M4-65 The Asian monsoon

- Status: draft
- Milestone: M4
- Depends on: M4-61
- Crates: kuniumi-sim (stages/climate: circulation, moisture)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The summer rains of South and East Asia appear on Earth's relief: India,
Indochina and southern China wet in July and dry in January, as observed.

## Scope

Found by M4-08 and again by M4-60 (their Results give the maps): before
and after the tuning within published ranges, the annual and July
precipitation maps have no Asian monsoon (India and Southeast Asia dry
where GPCP has 5–15 mm/day in July). The design's components list the
monsoon among the phenomena of the pressure belts and the thermal lows of
the land–sea contrast (気候モデル / 構成要素).

In:
- The cause on Earth's relief (the July thermal low over Asia, the
  thermal equator over land, the cross-equatorial flow and the moisture
  it brings, the Tibetan plateau) and a documented change, with its
  source.
- The scores of `kuniumi calibrate` before and after (the July
  precipitation over land at 10–30° N), every threshold of M4-60 still met;
  the July maps viewed.

Out:
- The other monsoons, unless the same change makes them.

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] July precipitation over South and East Asia against GPCP, by a
      measure agreed with the owner, on 40,000 cells; every threshold of
      M4-60 met.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-65/40k
```

## Result

_(filled in when the ticket is implemented)_
