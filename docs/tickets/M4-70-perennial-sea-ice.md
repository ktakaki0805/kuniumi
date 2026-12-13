# M4-70 Sea ice with a thickness

- Status: done
- Milestone: M4
- Depends on: M4-69
- Crates: kuniumi-sim (stages/climate: sea_surface and its two layers, energy_balance's periodic run and docs, coupling), kuniumi-cli (calibrate's overrides)
- Design: 気候モデル / 構成要素; 気候モデル / 較正：地球を正解として使う
- Decisions: none

## Goal

The sea surface's two layers can carry a sea ice whose thickness the
winters build by conduction and the summers melt (Wagner & Eisenman
2015), off in the Climate stage until M4-71 turns it on, with its effect
on Earth's relief measured, so that the Arctic can keep its ice through
the summer (M4-71).

## Chosen with the owner (refinement)

The draft left to the owner the change and the amount by which the
Arctic must improve, and the change it needs is not in the design: the
design's 気温 row gives the sea ice a fixed latent heat over the sea's
ramp (`L_ice`, 1.24 m of ice) and no thickness. Before asking, an
exploration on this branch measured the cause and what the candidates
can reach (below, "Exploration"; it changes no world). The owner chose
option 1 with its split and its target (2026-12-13): this ticket is the
mechanism, off in the Climate stage; M4-71 (draft) turns it on with the
target. The other options are kept for the record.

1. **Recommended.** The thermodynamic sea ice of T. J. W. Wagner &
   I. Eisenman (2015, "How climate model complexity influences sea ice
   stability", J. Climate 28, 3998–4014; WE15), whose thickness the
   winters build by conduction and the summers melt, in the sea surface's
   two layers (the Climate stage's coupled state), in two tickets
   because it is larger than one commit (below, "The split").
   - Each ocean cell carries `E_x ≥ 0` (J/m²), the latent heat of its ice
     beyond the ramp's `L_ice`; under full cover its ice is
     `h = (L_ice + E_x) / (ρ_i L_f)` thick (1.24 m at `E_x` = 0).
   - Under full ice the surface node is joined to the water at its
     freezing point below the ice by the conduction `κ = k_i / h` (WE15
     eq. 8: a linear profile in the ice, its heat capacity neglected): its
     row adds `a κ` to the diagonal and `a κ T_fz` to the right-hand side,
     `h` taken at the sub-step's start, and the heat conducted,
     `κ (T_fz − T'_o)`, freezes ice at the base, adding to `E_x` (WE15
     eqs. 1–2, `E = −L_f h` under ice). The two layers already make the ice's
     surface hold no heat and join it to its air by `γ`, as WE15's ghost
     layer joins its surface to the diffusion.
   - While `E_x > 0` the surface does not rise above `T_fz`: it is held
     there and its net flux melts `E_x` (WE15 eq. 9, the Stefan condition
     of the surface melt); the ocean heat that the currents and a warm
     deep water bring to a frozen cell (as now) melts `E_x` first. The
     cover stays full while `E_x > 0` (WE15 eq. 4, the ice's albedo as
     long as there is ice); with `E_x` gone the cell enters the ramp as
     now, its cover falling with the ramp's latent heat.
   - The state of the two layers carries `E_x`: the months, the balance
     step, the partial years, the extrapolation and the coupled loop's
     acceleration carry it, and the loop settles only when the ice does.
     Each sub-step's budget stores the change of `E_x` and still closes.
   - Parameters: `k_i` = 2 W m⁻¹ K⁻¹ and `ρ_i L_f` = 3.06 × 10⁸ J/m³
     (917 kg/m³ × 3.34 × 10⁵ J/kg, the latent heat behind `L_ice`), the
     values for pure ice of WE15's Table 1 (`k` = 2 W m⁻¹ K⁻¹, `L_f` =
     9.5 W yr m⁻³ = 3.0 × 10⁸ J/m³), not tuned. No constant ocean heat
     flux under the ice: WE15's `F_b` = 4 W/m² (0–10 W/m² in Thorndike
     1992, 2 W/m² in Maykut & Untersteiner 1971, as WE15 cite them) stands
     for the ocean's heat convergence, which the model's currents and deep
     water carry. `A`, `D⊕`, `γ` and `g` tuned again within their approved
     ranges where the target needs it.
   - The energy balance alone and the single layer keep the fixed latent
     heat (`k_i` = 0 there, bit for bit as now).
   - What it should do (Exploration): keep the albedo of ice over the
     central Arctic through July (the full-ice bound below), move heat
     from the summer to the winter through the ice (about 20 W/m² through
     3 m of ice under a surface 30 K below freezing), and leave the
     autumn colder where the ice survives (no ramp to refreeze). The
     summer's heat that must melt it (about 2.8–3.2 m of ice now at
     82.5–87.5° N, 1.4–1.6 m with the ice's albedo) against a winter's
     growth by Stefan's law, `Δ(h²) = 2 k_i ΔT t / (ρ_i L_f)` (7.7 m² for
     a surface 28 K below `T_fz` through eight months), suggests a
     perennial ice of about 2–3 m (1.5 m of melt balanced between 1.8 and
     3.3 m); WE15's model of the same family keeps 3.1–3.4 m at the pole. Measured only once
     implemented; it moves the northern winter too (M4-63, recorded).
   - World-breaking (the coupled state wherever the sea freezes over).
2. The same in one ticket (about 1,000–1,200 changed lines by estimate:
   the state through the periodic machinery, the held surface as a new
   piece of the Newton iteration, the frozen seas' sub-step, tests,
   documents).
3. A thicker fixed ice only: `L_ice` raised to 1.8 m, the most that the
   sea's ramp of 1.8 K allows (its heat capacity `C_air + L_ice / 1.8 K`
   must stay at most the open ocean's, or the enthalpy is not convex and
   the Newton iteration of the sub-steps loses its guarantee; `is_valid`).
   Measured (Exploration, `l145`): the July error at 77.5–87.5° N
   +51.5 to +79.2 W/m² (+52.4 to +83.2 now), September +3.7 to +9.9 K
   (+4.3 to +10.6), the ice gone in July everywhere but 3–7 % at
   82.5–87.5° N; M4-60's objective 4.64 against 4.53. Not recommended:
   no thickness the winters build, and too little.
4. Record the cause only and change nothing: the Arctic's summer stays
   the energy balance's documented limitation ("Sea ice").

**The target (options 1 and 2; proposed).** On 40,000 cells (seed 1,
`kuniumi calibrate` without overrides), model − reanalysis:

- July's absorbed sunlight of each 5° band from 72.5° N to 87.5° N within
  ±30 W/m² (now +29.0, +52.4, +81.9, +83.2; if every Arctic ocean cell
  kept full ice, −29.0, −14.9, +10.0, +1.9);
- September's temperature of the same bands within ±5 K (now +2.0, +4.3,
  +8.9, +10.6);
- M4-69's Antarctic target kept (the four bands poleward of 70° S within
  ±8 W/m² of the reanalysis's emission in the annual mean and ±10 in
  July, within ±10 W/m² of its transport; the five bands from 67.5° S
  within ±6 K in the annual mean and in July), and every threshold of
  M4-60;
- recorded, not targets: the ice's thickness at the pole in March and
  September (WE15's model 3.1–3.4 m), October to March by band (the
  autumn 7–19 K too warm and the winter 5–14 K too cold now, M4-28 and
  M4-63), and the Southern Ocean's sea ice zone.

**The split (option 1).** M4-70 narrowed to the mechanism: the ice's
thickness in the two layers with its parameters, off in the Climate
stage's coupled state (`k_i` = 0 there for now, bit for bit, not
world-breaking), its tests (WE15's column by hand, the budget closing
with `E_x`, the periodic state of a frozen planet settling with its ice,
a model without it as before), and its effect on Earth's relief measured
with it switched on (recorded, as this exploration). A new draft M4-71,
"The perennial sea ice on Earth's relief" (depends on M4-70): on in the
coupled state, `A`, `D⊕`, `γ`, `g` tuned again within their ranges, the
target above, world-breaking (golden values, `CHANGELOG.md`, the
design's 気温 row and 較正 section).

## Exploration (before the owner's answer)

`kuniumi calibrate --data data/earth` (40,000 cells, seed 1) with a
scratch patch (`out/M4-70/explore1.patch`, reverted): a dump of every
cell's monthly sea-level, reported and observed temperature, both
budgets and the insolation (`KUNIUMI_DUMP`), and a factor on `L_ice`
(`KUNIUMI_X_LICE`). The run without the factor (`out/M4-70/x/base`) has
the report of `main` (M4-69's `out/M4-69/40k`) line for line. Scripts:
`out/M4-70/arctic.py` (the bands' months: errors, albedo, ice cover, the
full-ice bound), `bound.py`, `absolute.py`, `summer.py`.

- **The ice melts out in June.** The ocean cells' cover (the sea's ramp
  of their monthly-mean surface temperature) is full from December to
  May, 0.30–0.64 in June (72.5–87.5° N, rising poleward) and 0 from July
  to September in every band poleward of 67.5° N; it is nearly full again
  in November poleward of 77.5° N (0.62 at 72.5° N). The albedo of the ocean cells falls from
  0.55 (the coupled state's `α_ice`) in May to 0.35–0.38 in July.
- **July's absorption** (all cells, model − reanalysis): +29.0, +52.4,
  +81.9 and +83.2 W/m² at 72.5, 77.5, 82.5 and 87.5° N (June +31 to +44,
  August +7 to +40). The reanalysis's own planet absorbs about 17 W/m²
  less than the model's globally (M4-68). If every ocean cell poleward of
  65° N kept full ice (albedo 0.55, the model's absorption elsewhere):
  −29.0, −14.9, +10.0 and +1.9 W/m² in July (`bound.py`; the ocean
  0.63, 0.78, 0.87 and 1.00 of the bands).
- **The temperatures** (all cells, model / reanalysis, °C): September
  +1.2 / −0.8, −0.3 / −4.7, +0.9 / −8.0, +1.3 / −9.2 at 72.5–87.5° N;
  October −1.7 / −8.3 to −0.0 / −19.4 (errors +6.7 to +19.3 K), November
  −6.5 / −17.1 to −10.0 / −25.9 (+10.6 to +15.9 K); January −32.9 /
  −23.5 to −36.3 / −30.9 (−5.4 to −10.2 K), February −8.9 to −13.6 K.
  The drifting stations NP-7/8 of the 1950s (M4-28): about 0 °C in July,
  −8.5 in September, −17 in October, −27 in November, −33 in January.
- **The summer's heat** (`summer.py`, ocean cells): from full ice to the
  warmest month the cells gain the latent heat of 2.84 (87.5° N) to
  4.48 m (72.5° N) of ice (the ramp's 1.24 m and the mixed layer warmed
  above freezing); full ice from May to September would have absorbed
  1.42 to 2.12 m of it less.
- **A thicker fixed ice** (`l145`, `L_ice` × 1.45 = 1.80 m, the most the
  convex enthalpy allows): the June cover 0.46–0.77, July 0–0.07; July's
  absorption +28.5, +51.5, +79.2, +77.4 W/m²; September +1.4, +3.7,
  +8.2, +9.9 K; the scores 1.655 / 2.011 / 2.267 / 3.033 K and −0.162 K
  (1.685 / 2.011 / 2.265 / 2.998 and −0.037 now), M4-60's objective 4.64
  (4.53); 14 and 22 years (13 and 20).
- The July zonal budget (`out/M4-70/x/base/zonal_budget_july.png`,
  viewed): the model's absorption (red) lies on the reanalysis's (black)
  to about 70° N and stays high to the pole, where the reanalysis's falls
  steeply.

## Scope

Found by M4-69 (its refinement's "The Arctic" gives the numbers), on
40,000 cells against the NCEP/NCAR Reanalysis 1: in July poleward of
72.5° N the model absorbs 29–83 W/m² more than the reanalysis, because
its frozen ocean melts out every summer (Exploration). The sea ice has a
fixed latent heat `L_ice` (1.24 m of ice) and no thickness, so there is
no perennial ice (the energy balance's documented limitation, "Sea
ice").

In (option 1, the mechanism):
- The ice's thickness in the sea surface's two layers (Implementation
  notes) with its parameters, `k_i` 0 in the Climate stage (bit for bit,
  not world-breaking), and a `kuniumi calibrate` override to switch it
  on.
- Its tests, written first (below).
- Its effect on Earth's relief measured with `k_i` = 2 W m⁻¹ K⁻¹ and
  nothing tuned: the Arctic's months by band, the scores, the ice's
  thickness, the years, recorded in the Result.
- The design's 気温 row, the sea surface's and the energy balance's
  documentation, `CHANGELOG.md` (Added); M4-71 (draft) in
  `docs/tickets/README.md`.

Out:
- Turning it on in the Climate stage, tuning, the target, golden values
  (M4-71).
- The single layer and the energy balance alone, which keep the fixed
  latent heat.
- The northern winter (M4-63).

## Implementation notes

### The ice's thickness (kuniumi-sim, sea_surface and its two layers)

Wagner & Eisenman (2015, J. Climate 28, 3998–4014; WE15) evolve the
surface enthalpy `E` of each latitude, `−L_f h` under ice of thickness
`h` (eq. 1), by the net flux into the column (eq. 2); under ice the
surface temperature `T₀` balances the surface's fluxes with the
conduction through the ice, `k (T_m − T₀)/h` (eq. 8: a linear profile,
the ice's heat capacity neglected), and a surface that the fluxes would
warm above the melting point stays there and melts the ice (eq. 9); the
ocean's heat goes into the ice's base; the albedo is the ice's while
there is ice (eq. 4).

Here, with two layers and `k_i > 0`:

- **The state** gains an ice node per ocean cell after the air nodes
  (`n + 2m` values): `x ≥ 0` (K), the latent heat of the ice beyond the
  ramp's `L_ice` as the mixed layer's temperature, `E_x = C_ml x` with
  `C_ml = C_ocean − C_air = ρ_w c_w h_ml` (Earth 3.07 × 10⁸ J m⁻² K⁻¹,
  so that 1 K is about 1 m of ice). The ice under full cover is
  `h = (L_ice + C_ml x) / (ρ_i L_f)` thick, 1.24 m at `x` = 0, and
  conducts `κ = k_i / h` (W m⁻² K⁻¹). The surface node's enthalpy is
  `H_o(T_o) − C_ml x`, `H_o` that of the two layers (`C_ml (T − T_m)` in
  open water, `−L_ice (T_m − T)/(T_m − T_fz)` on the ramp, `−L_ice` under
  full ice). Without the thickness the state is `n + m` values as now.
- **A consistent state**: `x = 0`, or `x > 0` with `T_o ≤ T_fz`. Every
  sub-step first makes its state consistent, and the ice update below
  ends consistent, keeping each cell's enthalpy: where `x < 0`, or `x > 0`
  with `T_o > T_fz`, the enthalpy `E = H_o(T_o) − C_ml x` gives `x = (−L_ice
  − E)/C_ml` and `T_o = min(T_o, T_fz)` where `E ≤ −L_ice`, otherwise
  `x = 0` and `T_o = H_o⁻¹(E)` (the ramp or open water); a consistent
  state is left bit for bit (`normalized_ice`). The balance step, the
  damping, the partial years, the extrapolation and the coupled loop's
  acceleration move the state as now; the next sub-step makes it
  consistent.
- **The pieces** of an ocean cell's surface: with `x = 0` at the
  sub-step's start Open, Ramp or Frozen as now; with `x > 0` Frozen
  (`T'_o < T_fz`) or **Held** (`T'_o = T_fz`, WE15's melting surface).
  Newton's method switches a Frozen cell to Held where its solution
  reaches `T_fz`, and a Held cell to Frozen where its net surface flux at
  `T_fz`, `N = a [S − A − B (T_fz − T₀) − γ (T_fz − T'_a)]`, is negative
  (the same condition: under full ice `a (B + γ + κ)(T'_o − T_fz) = N`).
  A Held cell's water is at `T_fz`, as a frozen one's.
- **The rows.** A Frozen row adds the conduction: `a κ` on the diagonal,
  `a κ T_fz` on the right-hand side (WE15 eq. 8 with the two layers' `γ`
  to the air node, as WE15's ghost layer carries the diffusion), `κ` of
  the sub-step's start. A Held row is `T'_o = T_fz` (Dirichlet: the row's
  off-diagonal entries dropped; its air node keeps `−a γ T'_o`). In both,
  the ocean's heat that a frozen cell's row takes now (the advection's and
  the mixing's inflow from open cells, `frozen_inflow`, the warm deep
  water's, the Ekman divergence's and the return's share) is left out of
  the row: it goes to the ice's base.
- **The ice update** after the sub-step settles, per frozen or Held cell:
  `x' = x + Δt [κ (T_fz − T'_o) − N/a − O/a] / C_ml`, the conduction in a
  Frozen row, the surface melt `N` of a Held one, and the ocean's heat
  `O` (W per unit-sphere area) the row left out, evaluated at the
  sub-step's solution (the advection at its upwind cells' ends, the
  return at the ends), so that it is the heat the other rows lost; then
  the state is made consistent (a base melted through, `x' < 0`, melts
  the ramp's ice). Other cells keep `x = 0`.
- **The budget** (`SeaSurfaceBudget::storage_w_m2`) adds `−C_ml (x' −
  x)/Δt`; it still closes within 10⁻⁵ W/m².
- **The matrix**: a sub-step with frozen or Held cells under the
  thickness builds its own matrix in every iteration (`κ` changes with
  `x`), on the month's hierarchy as now.
- **The partial years** (`frozen_nodes_two_layer`,
  `frozen_substep_two_layer`): a frozen sea's ice node is a frozen node
  (after the air nodes), and its frozen sub-step has the same rows and
  update, the other cells at their ends as now; `answer_two_layer` gives
  0 at the ice nodes. The balance step leaves the ice nodes.
- **Convergence**: a run (the energy balance's `periodic_run`, generic
  over its model, and the coupled loop) also requires the ice nodes'
  largest change of the year's end from the year before's within the
  tolerance (`Seasons::ice_change_k`, 0 by default and without the
  thickness, so that every model without it is as before bit for bit);
  the reported change is the larger of the two.
- **Parameters** (`SeaSurfaceParams`): `sea_ice_conductivity_w_m_k`
  (`k_i`, W m⁻¹ K⁻¹, finite and at least 0; 0 turns the thickness off,
  and needs the mixed layer otherwise); 0 in `earth()` and
  `single_layer()` until M4-71;
  `SeaSurfaceParams::SEA_ICE_CONDUCTIVITY_W_M_K` = 2.0 and
  `SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3` = 917 × 3.34 × 10⁵ =
  3.063 × 10⁸ J/m³ (WE15 Table 1, `k` = 2 W m⁻¹ K⁻¹ and `L_f` =
  9.5 W yr m⁻³ = 3.0 × 10⁸ J/m³ for pure ice; the density and the
  latent heat behind `L_ice`). No constant ocean heat flux under the
  ice: the model's currents, mixing and deep water bring the ocean's heat
  (WE15's `F_b` = 4 W/m² stands for it).
- `kuniumi calibrate --set sea_surface.sea_ice_conductivity_w_m_k=…`
  (one more override key of the sea surface), so that M4-71 and this
  ticket's measurement run it on Earth's relief.

### Tests (written first)

- `the_ice_s_thickness_is_an_option_of_the_two_layers`: off in
  `earth()` and `single_layer()`, the constants (WE15's values by
  hand), `state_len` `n + m` off and `n + 2m` on, and `is_valid`
  refusing a negative, infinite or NaN `k_i` and `k_i > 0` on the single
  layer.
- `the_ice_s_state_is_made_consistent_by_its_enthalpy`: the cases above
  by hand (`x < 0` under full ice into the ramp and into open water,
  `x > 0` above `T_fz` back to `T_fz` with less ice and into the ramp, a
  consistent state bit for bit).
- `a_frozen_cell_conducts_through_its_ice_by_hand` (the 2 × 2 system of
  `a_cell_and_its_air_exchange_heat_by_hand`, `D` = 0, no currents):
  under full ice at `x` = 0 and at `x` = 1 K, `(B + γ + κ) T'_o − γ T'_a
  = S − A + B T₀ + κ T_fz`, the ice's growth `Δt κ (T_fz − T'_o) / C_ml`;
  a thick cell at `T_fz` under 600 W/m² Held at `T_fz`, its melt
  `Δt N / (a C_ml)` with `T'_a` from its air row by hand; a thick cell
  melted through into the ramp; within 10⁻⁵ K, the budget closed.
- `the_ocean_s_heat_melts_the_ice_from_below`: a frozen cell fed by an
  open neighbour's current loses ice by the advected heat, the budget
  closed.
- `the_two_layers_close_their_budget_with_thick_ice`: Earth's 2,000-cell
  world with currents, the overturning and the mixing, a year of
  sub-steps from a state with thick ice: every sub-step settled, its
  budget within 10⁻⁵ W/m².
- `a_frozen_sub_step_of_two_layers_with_thick_ice_is_its_whole_sub_step`
  (as the existing ones, the ice nodes among the frozen nodes).
- `thick_ice_reaches_a_periodic_state`: the 2,000-cell Earth sea
  surface's `periodic_state` with the thickness settles, keeps ice
  thicker than the ramp's through the polar summer and its ice periodic;
  the coupled loop of a small world with it settles.
- CLI: the override key; the existing golden values unchanged (off).

### Earth with the thickness (measured, nothing tuned)

`kuniumi calibrate --data data/earth --set
sea_surface.sea_ice_conductivity_w_m_k=2` on 40,000 cells against the run
without it: the Arctic bands' months
(July's absorbed sunlight, September's temperature, October to March),
the Southern Ocean's sea ice zone, M4-69's Antarctic bands, M4-60's
scores, the years and the time, and the ice's thickness at the pole in
March and September (a scratch dump); the July budget and the annual
temperature difference viewed.

## Acceptance criteria

- [x] The ice's thickness in the two layers as above, cited (WE15), off
      in the Climate stage (`k_i` = 0): every golden value unchanged.
- [x] The tests above pass.
- [x] Earth's relief with `k_i` = 2 W m⁻¹ K⁻¹ measured and recorded
      (above); its maps viewed and described.
- [x] The design's 気温 row, the documentation, `CHANGELOG.md` (Added),
      M4-71 (draft) in `docs/tickets/README.md`.
- [x] `mise run ci` passes.

## Verification

```sh
cargo run --release -p kuniumi-cli -- calibrate --data data/earth --out out/M4-70/40k
cargo run --release -p kuniumi-cli -- calibrate --data data/earth \
    --set sea_surface.sea_ice_conductivity_w_m_k=2 --out out/M4-70/40k-ice
```

## Result

### What was done

- `sea_surface/ice.rs` (new): `Ice`, the constants of an ocean cell's
  surface and ice nodes: `thickness_m` (`h = (L_ice + C_ml x)/(ρ_i L_f)`),
  `conductance_w_m2_k` (`κ = k_i / h`), `surface_enthalpy_j_m2` (`H_o`)
  and `consistent` (the consistent state of the same enthalpy).
- `sea_surface/two_layer.rs`: `TwoLayer::ice`, `len` (`n + 2m` with the
  ice), `nodes` (the matrices' `n + m`), `ice_of`, `solved` and
  `make_consistent`; `Layout::operator_with` drops a held surface's
  off-diagonal entries; `step_two_layer` with the conduction of the rows
  under full ice, the held surfaces and their residual, the ocean's heat
  of the base (`base_heat`, `base_heats`), the ice update and the budget's
  ice term; `month_two_layer` makes the state consistent before its
  mean starts and its sub-steps are recorded; `two_layer_state`, `frozen_nodes_two_layer`,
  `frozen_hierarchy_two_layer`, `answer_two_layer` with the ice nodes;
  `frozen_substep_two_layer` with the same rows and update.
- `SeaSurfaceParams::sea_ice_conductivity_w_m_k` (0 in `earth()` and
  `single_layer()`, checked by `is_valid`), `SEA_ICE_CONDUCTIVITY_W_M_K`
  = 2, `SEA_ICE_DENSITY_KG_M3`, `ICE_LATENT_HEAT_J_KG` and
  `SEA_ICE_VOLUMETRIC_LATENT_HEAT_J_M3` (WE15 Table 1, cited).
- Convergence: `Seasons::ice_nodes` (none by default; the sea surface's
  ice nodes) and `energy_balance::ice_change_k`, in `periodic_run` and the
  coupled loop: the year's change is the larger of the monthly means' and
  the ice nodes' at the year's end.
- `kuniumi calibrate`: the override key
  `sea_surface.sea_ice_conductivity_w_m_k` (42 keys).
- Documents: the sea surface's "The ice's thickness" (new section) and
  "Sea ice", the two layers' state, the energy balance's "The periodic
  state" and "Limitations" ("Sea ice"), the coupled loop's criterion, the
  design's 気温 row, `CHANGELOG.md` (Added), M4-71 (draft) in
  `docs/tickets/README.md` and a note in M4-63.

### Deviations from the plan

- **The ocean's heat of the base.** The plan sent all of a frozen row's
  ocean heat to its ice's base. Measured with the tests: with all of it
  at the base for every row under full ice, a row under the ramp's ice
  lost that heat where the ramp's row kept it, and a sub-step's Newton
  iteration settled on two solutions (the frozen sub-step from a guess
  3 K low ended 0.28 K from the whole sub-step); with all of it at the
  base under ice beyond the ramp's only, a cell whose ocean heat exceeds
  the conduction melted through in one sub-step, went back to the ramp's
  bottom and froze in the next, and Earth's world of 2,000 cells
  alternated between two years by 2.4 K for 100 years. So the base takes
  `B = clamp(O, 0, a C_ml x / Δt)`, `O` the row's ocean heat at the
  sub-step's start (`base_heats`), the rest staying in the row (as under
  the ramp's ice, whose surface takes it as before): the ocean's heat
  alone never melts the ice through within a sub-step, the split is
  continuous in `x`, and each row still rises with its own temperature.
  The held surface's residual (and the switch back to frozen) is its net
  flux and the ocean's heat less `B`; its ice loses `Δt (residual + B) /
  (a C_ml)`, a frozen surface's gains `Δt [κ (T_fz − T'_o) − B / a] /
  C_ml`. The documentation records both failed splits.
- `normalized_ice` and `Seasons::ice_change_k` became `Ice::consistent`
  with `TwoLayer::make_consistent`, and `Seasons::ice_nodes` with
  `energy_balance::ice_change_k`.
- The tests were written with the implementation rather than before it.
  Checked by a mutation: with the base's heat left in the row, four of the
  seven ice tests fail (the budget, the ocean's heat, the frozen sub-step,
  the periodic state). "The coupled loop of a small world" is
  `coupling::tests::the_coupled_loop_settles_with_thick_ice` on the
  Earth-parameter world of the bounds tests (1,000 cells, seed 3).

### Evidence

1. **Off, bit for bit.** `cargo test --release -p kuniumi-sim` on
   `9681413`, the implementation (`out/M4-70/tests-sim-release-1.log`;
   later commits add documentation and tests): 801 passed,
   0 failed, every golden value unchanged (the sea surface's, the coupled
   loop's, the stage's); with `k_i` = 0 the state, the rows, the sums'
   order and the frozen sub-step are those of before (the ordering of the
   frozen sub-step's right-hand side kept for that).
2. **The tests** (`sea_surface::two_layer::ice_tests`, release 4.2 s,
   debug 48 s):
   `the_ice_s_thickness_is_an_option_of_the_two_layers` (off in `earth()`
   and `single_layer()`; `ρ_i L_f` 3.063 × 10⁸ J/m³, 2.2 % above WE15's
   9.5 W yr m⁻³; `L_ice` is 1.237 m; `n + m` and `n + 2m`; `is_valid`
   refuses −1, ∞, NaN and the single layer);
   `the_ice_s_state_is_made_consistent_by_its_enthalpy` (five cases by
   hand within 10⁻⁹ K, the enthalpy kept, five consistent states bit for
   bit); `a_frozen_cell_conducts_through_its_ice_by_hand` (four kinds of
   cell of a water world without diffusion: growth under 1.24 and 2.24 m,
   a held surface melting 0.081 K of ice, one melted through to 271.453 K
   on the ramp; within 2 × 10⁻¹³ K, the ice within 6 × 10⁻¹⁵ K, the budget
   within 10⁻¹³ W/m²); `the_ocean_s_heat_melts_the_ice_from_below` (a
   current of 1 Sv brings 263 W/m² to the base of 2.24 m of ice, which
   loses 0.49 K; by hand within 10⁻⁹ K); `the_two_layers_close_their_budget_with_thick_ice`
   (Earth's 2,000-cell world, the Climate stage's sea surface, a year:
   every sub-step settled, budget within 1.6 × 10⁻⁶ W/m²; 2,137 held, 229
   melted through, 9,723 growing cell sub-steps);
   `a_frozen_sub_step_of_two_layers_with_thick_ice_is_its_whole_sub_step`
   (January and June, within 5.1 × 10⁻⁷ K from the start's pieces, the
   exact end and a guess 3 K low); `thick_ice_reaches_a_periodic_state`
   (13 years, 163 seas with ice beyond the ramp's at the end of August,
   the year from the state's start moves the ice by 4.4 × 10⁻⁵ K).
   `coupling::tests::the_coupled_loop_settles_with_thick_ice` (14 years,
   as without; monthly means up to 15.9 K apart; release 6 s).
   `calibrate::tests::the_ice_s_thickness_is_switched_on_by_an_override`
   and `bad_overrides_are_rejected` (a negative conductivity). Added in
   review round 1: `a_year_settles_only_when_its_ice_does`, the ice nodes
   of `the_ice_s_thickness_is_an_option_of_the_two_layers` and
   `the_ice_s_thickness_needs_the_latent_heat_of_the_sea_s_ice` ("Review").
   After round 1's fixes (`19e2823`) the ice tests and the coupled loop's
   print the same numbers (`out/M4-70/r2-ice-tests.log`, release 5.8 s).
3. **Earth with the thickness** (`kuniumi calibrate --data data/earth
   --set sea_surface.sea_ice_conductivity_w_m_k=2`, 40,000 cells, seed 1,
   nothing tuned, `out/M4-70/40k-ice`, 224 s; against `out/M4-70/x/base`,
   the report of `main`; the scratch dumps of `out/M4-70/explore2.patch`,
   reverted, and `out/M4-70/arctic.py`, `ice.py`, `absolute.py`):

   | Band (all cells) | July ASR (W/m²) | Sep T (K) | Oct T | Nov T | Jan T | Feb T |
   | --- | --- | --- | --- | --- | --- | --- |
   | 72.5° N | +29.0 → +17.5 | +2.0 → +0.6 | +6.7 → +5.0 | +10.6 → +2.7 | −9.4 → −8.7 | −12.7 → −10.9 |
   | 77.5° N | +52.4 → +19.7 | +4.3 → +2.6 | +10.5 → +7.1 | +11.8 → +1.4 | −10.2 → −9.0 | −13.6 → −11.2 |
   | 82.5° N | +81.9 → +22.3 | +8.9 → +6.7 | +17.1 → +10.7 | +15.4 → +4.9 | −6.2 → −4.6 | −9.6 → −6.9 |
   | 87.5° N | +83.2 → +6.3 | +10.6 → +8.1 | +19.3 → +10.2 | +15.9 → +6.1 | −5.4 → −3.5 | −8.9 → −5.8 |

   Model − reanalysis. The ocean cells' cover in June, July, August and
   September: 0.92, 0.18, 0, 0 at 72.5° N; 0.99, 0.46, 0.03, 0.05 at
   77.5° N; 1.00, 0.79, 0.26, 0.34 at 82.5° N; 1.00, 0.95, 0.49, 0.62 at
   87.5° N (without: 0.30–0.64 in June, none from July to September). The
   ice at the end of March: 2.40–2.65 m at 72.5–87.5° N, all of it beyond
   the ramp's; at the North Pole 2.8 m at the end of May, 0.3–0.6 m of
   partial cover at the end of August, 1.1–1.25 m at the end of
   September (the band poleward of 85° N: cover 0.87, 32 % with ice beyond
   the ramp's). The Southern Ocean: at the end of September 1.94, 2.20
   and 2.50 m at 67.5, 72.5 and 77.5° S (all beyond the ramp's), at the
   end of March 0.27 m at 67.5° S (cover 0.22); January's absorption
   +49.7 → +0.7, +26.3 → −12.7 and +19.3 → +0.8 W/m² at 67.5, 72.5 and
   77.5° S. M4-69's Antarctic target still met: annual emission −1.8 to
   +2.9 W/m², July −1.6 to +6.3, transport +2.3 to +7.4, temperature
   −3.5 to +1.8 K annual and −5.9 to +2.5 K in July. M4-60's scores
   (before → with): temperature RMS 1.685 → 1.697, 2.011 → 2.024,
   2.265 → 2.284, land 2.998 → 3.155 K, global mean −0.037 → −0.390 K;
   precipitation 1.115 → 1.120, 0.993 → 1.003, 1.183 → 1.193, land
   1.119 → 1.120 mm/day, global −0.9 → −2.1 %; every threshold met;
   M4-60's objective 4.53 → 5.25. The planet absorbs 0.73 W/m² less and is
   0.35 K cooler. Energy balance 13 years, coupled loop 28 (20), moisture
   4, no warning. M4-71's target untuned: July within ±30 W/m² in all four
   bands, September within ±5 K at 72.5 and 77.5° N but not at 82.5 and
   87.5° N (+6.7 and +8.1 K), where the ice thins to partial cover in
   August.
   Viewed: `out/M4-70/40k-ice/zonal_budget_july.png`, the model's
   absorption (red) now falling with the reanalysis's (black) poleward of
   70° N and ending a little above it at the pole, where it stayed high
   before (`out/M4-70/x/base/zonal_budget_july.png`);
   `temperature_annual_difference.png` against the base's: the same
   pattern, the oceans a little bluer (the cooler planet), the Arctic
   Ocean whiter, the ring of the Southern Ocean's sea ice zone a little
   less red, Greenland and Siberia as deep blue as before (M4-63).
   Rerun after review round 1's fixes (`19e2823`; R1-1 touches the run
   with the thickness): `out/M4-70/r2-40k-ice`, 222 s, 0.39 GB at most;
   `report.txt` the same line for line but `run_time_s`, all 16 PNGs
   byte-identical; `zonal_budget_july.png` and
   `temperature_annual_difference.png` viewed again, as described.
4. **Documents**: the design's 気温 row, the module documentation (above),
   `CHANGELOG.md` (Added; not world-breaking), M4-71 (draft) with the
   owner's target.
5. **`mise run ci`** on `d0e6e85` (`out/M4-70/ci2.log`): exit 0, 37 min
   14 s with `RUST_TEST_THREADS=12`: fmt, clippy, rustdoc, the browser
   build's lints, 2,703 tests in debug and release (0 failed), MSRV
   1.85.0, cargo-deny (advisories, bans, licences, sources ok). The first
   run (`ci1.log`) stopped at clippy (a lazy `then`, a range loop, float
   comparisons and a constant assertion in the tests), fixed in
   `d0e6e85`. After review round 1's fixes, on `05ab838`
   (`out/M4-70/ci4.log`): exit 0, 37 min 07 s, 2,707 tests (the two new
   ones in both builds), 0 failed, every stage as above. The run before
   it (`ci3.log`, on `c206209`) stopped at rustdoc: the parameter's
   documentation linked to the private `is_valid`, fixed in `05ab838`.

### Review

- **Round 1** (on `0027933`; APPROVE, its own `mise run ci` passed,
  2,703 tests): five findings, all fixed in `19e2823`.
  - R1-1 (minor): `month_two_layer` began the month's trapezoidal mean
    from the state before making it consistent. It now makes the state
    consistent first. Nothing changes with `k_i` = 0; with the thickness
    the ice tests print the same numbers (`out/M4-70/r2-ice-tests.log`)
    and Earth's run is checked below (Evidence 3).
  - R1-2 (minor): no test failed with the ice left out of convergence.
    Added `a_year_settles_only_when_its_ice_does` (`ice_change_k` by
    hand: the larger change, the means' own bit for bit without ice
    nodes or before the second year) and `ice_nodes()` (`n + m..n + 2m`,
    none without) in `the_ice_s_thickness_is_an_option_of_the_two_layers`.
  - R1-3 (minor): with the energy balance's `L_ice` = 0 (valid) the
    ramp's ice is 0 m thick and `κ` infinite. `SeaSurfaceModel` now
    panics where the thickness is asked for without a positive `L_ice`
    and an ocean heat capacity above the land's (documented on the field
    and in `new`'s panics);
    `the_ice_s_thickness_needs_the_latent_heat_of_the_sea_s_ice`.
  - The three new tests fail with the fixes mutated away (the larger
    change dropped, no ice nodes, the check removed).
  - R1-4 (minor): the review's probe of the bounds tests' frozen corner
    96 with the thickness (71 years against 16) recorded in M4-71's
    Implementation notes.
  - R1-5 (nit): the docs of the accelerated nodes, their weights, the
    coupled loop's "Relaxation" and memory, and `substep` mention the ice
    nodes.
- **Round 2** (on `1394a6f`; APPROVE, its own `mise run ci` passed,
  2,707 tests; its Earth run with the thickness the same as
  `out/M4-70/r2-40k-ice`, all 16 PNGs byte-identical; R1-1 to R1-5
  resolved). Two findings, neither changing the code:
  - R2-1 (minor): no test fails if `periodic_run` or the coupled loop
    stops calling `ice_change_k` (the review's mutants: the periodic test
    reports 3.43 × 10⁻⁵ K instead of 9.50 × 10⁻⁵ and still passes; in
    `the_coupled_loop_settles_with_thick_ice` the ice criterion never
    binds). Recorded as a follow-up in M4-71, where the thickness is on
    in the coupled loop and the criterion can bind on a world: a test
    there that a run does not settle while its ice still moves.
  - R2-2 (nit): the should-panic test covers `L_ice` = 0 only, not an
    ocean heat capacity at the land's. Not fixed: with valid energy
    balance parameters that half cannot fail alone, since `is_valid`
    requires `C_land + L_ice / (T_m − T_fz) ≤ C_ocean`, so `C_ocean >
    C_land` whenever `L_ice > 0`; it stays as a guard.

### Follow-ups

- M4-71 (draft): the perennial sea ice on Earth's relief (on, tuned, the
  owner's target); its starting point is Evidence 3. It also carries
  round 2's R2-1 (a test that the runs settle only when their ice does)
  and round 1's probe of the bounds tests (R1-4).
