# M4-68 The observed top-of-atmosphere budget in the Earth calibration

- Status: draft
- Milestone: M4
- Depends on: M4-62
- Crates: kuniumi-cli (calibrate), `tools/` (earth_data.py)
- Design: 気候モデル / 較正：地球を正解として使う; 検証方法 / 実施方法
- Decisions: D-16

## Goal

`kuniumi calibrate` reports the zonal top-of-atmosphere energy budget of
the model (absorbed sunlight, outgoing longwave radiation, and the
transport as their difference) beside an observed one, so that a
structural error of the temperature can be traced to its budget on
Earth's relief.

## Scope

Split from M4-62 with the owner's choice (M4-62, "Chosen with the owner",
option 1): M4-62 measured the model's budget of the Antarctic plateau with
a scratch dump (its Exploration) and changed the model; this ticket makes
the comparison reproducible.

In:
- An observed top-of-atmosphere budget: the NCEP/NCAR Reanalysis 1 monthly
  long-term means 1991–2020 of the downward and upward shortwave and the
  upward longwave fluxes at the nominal top of the atmosphere (PSL,
  `ncep.reanalysis.derived/other_gauss`), the provider and licence of the
  2 m temperature already in D-16, or another dataset the owner prefers
  (CERES EBAF), recorded in D-16 before use; downloaded and converted by
  `tools/earth_data.py`.
- The model's budget of the coupled state at every cell and month, and a
  report section with the zonal means of both (annual, January, July) in
  the 5° bands of the scores.
- The Antarctic plateau's budget before and after M4-62, as the first use.

Out:
- Changes to the model.

## Implementation notes

To be refined.

## Acceptance criteria

- [ ] The report's budget section for the model and the observation, its
      tests, and the dataset in D-16.
- [ ] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-68/40k
```

## Result

_(filled in when the ticket is implemented)_
