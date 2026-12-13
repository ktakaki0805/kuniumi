//! The mixed layer under the air (ticket M4-12): the sub-step, the month,
//! the start, the balance step and the partial years of the sea surface with
//! two nodes per ocean cell (the parent module's documentation, "The mixed
//! layer").
//!
//! The state of a sea surface with a mixed layer holds `n + m` values: the
//! `n` cells in index order (the surface node of an ocean cell, its mixed
//! layer or, under full ice, its ice surface; the one node of a land cell),
//! then the air nodes of the `m` ocean cells in the cells' order; with the
//! ice's thickness `n + 2m`, the ice nodes of the ocean cells last, in the
//! same order (the parent module's "The ice's thickness"; ticket M4-70),
//! which no matrix holds: each sub-step updates them after its solve. Its
//! matrices are those of the single layer's sub-step with the air nodes
//! added: the diffusion between the nodes that diffuse (the air nodes and
//! land), with the winter inversion's shares of the land only
//! (`land_shares`; ticket M4-37), the air–sea coupling `a γ` between each
//! surface node and its air node, and the upwind advection between the
//! surface nodes. Its balance
//! step takes the drift of each ocean cell's column (`column_drift`), and
//! its months the sea-level air temperature too (ticket M4-35). Its frozen
//! seas run their partial years with their air nodes, the other cells
//! answering the change of that air (`frozen_nodes_two_layer`,
//! `frozen_substep_two_layer`, `answer_two_layer`; the parent module's "The
//! mixed layer"; ticket M4-38).

use std::borrow::Cow;

use kuniumi_math::units::ZERO_CELSIUS_K;

use super::ice::Ice;
use super::{
    IcedSystem, SOLVER_MAX_ITERATIONS, SOLVER_TOLERANCE, SeaSurfaceBudget, SeaSurfaceModel,
    Upwelled,
};
use crate::multigrid::{self, Multigrid};
use crate::operators::Solve;
use crate::sparse::SparseMatrix;
use crate::stages::climate::energy_balance::{
    self, ENTHALPY_ITERATIONS, FrozenSeas, FrozenStep, Piece, SUBSTEPS_PER_MONTH,
};
use crate::stages::climate::insolation::MONTHS;

/// The air node of a land cell: none.
const NO_AIR: u32 = u32::MAX;

/// The nodes of the two layers and their coupling.
#[derive(Clone, Debug)]
struct Layout {
    /// `γ` (W m⁻² K⁻¹).
    coupling_w_m2_k: f64,
    /// The air node of each cell, [`NO_AIR`] on land.
    air: Vec<u32>,
    /// The cell of each air node, in order: node `n + k` is the air above
    /// cell `cells_of_air[k]`.
    cells_of_air: Vec<u32>,
}

impl Layout {
    /// The nodes of the cells `ocean` (one per cell, one more per ocean
    /// cell) with the coupling `γ`.
    fn new(ocean: &[bool], coupling_w_m2_k: f64) -> Self {
        let n = ocean.len();
        let mut air = vec![NO_AIR; n];
        let mut cells_of_air = Vec::new();
        for (i, &sea) in ocean.iter().enumerate() {
            if sea {
                // At most `MAX_CELLS` cells: n + m fits a u32.
                air[i] = (n + cells_of_air.len()) as u32;
                cells_of_air.push(i as u32);
            }
        }
        Self {
            coupling_w_m2_k,
            air,
            cells_of_air,
        }
    }

    /// The number of nodes, `n + m`.
    fn len(&self) -> usize {
        self.air.len() + self.cells_of_air.len()
    }

    /// The air node of cell `i`, none on land.
    fn air_of(&self, i: usize) -> Option<usize> {
        let k = self.air[i];
        (k != NO_AIR).then_some(k as usize)
    }

    /// The node through which cell `j` diffuses: its air node over the
    /// ocean, itself on land.
    fn diffusing(&self, j: usize) -> usize {
        self.air_of(j).unwrap_or(j)
    }

    /// The operator of the two layers of `model` without the masses: at the
    /// air node of an ocean cell and at a land cell the diffusion `D w_ij`
    /// towards each neighbour's diffusing node ([`Self::diffusing`]), with
    /// `factors` multiplied by the harmonic mean of the two cells' shares of
    /// the transport under the winter inversion (as the single layer's
    /// `operator_with`; the sub-step passes those of `land_shares`, 1 at
    /// the ocean cells); between the surface and the air node of an ocean
    /// cell the coupling `a γ`; and, with `advect`, the upwind advection
    /// `advection` (per CSR entry, the month's: `SeaSurfaceModel::
    /// month_advection`) between the surface nodes, with that of the water
    /// of the cells `frozen` (at `T_fz` under their ice) taken out of the
    /// matrix as the single layer does. With the ice's thickness (`held`,
    /// one flag per cell, the surfaces held at `T_fz`; the parent module's
    /// "The ice's thickness", ticket M4-70) a held surface's row keeps only
    /// `a γ` on its diagonal, nothing off it.
    fn operator_with(
        &self,
        model: &SeaSurfaceModel,
        frozen: &[bool],
        factors: Option<&[f64]>,
        (advect, advection): (bool, &[f64]),
        held: Option<&[bool]>,
    ) -> SparseMatrix {
        let balance = &model.balance;
        let n = balance.len();
        let d = balance.params().diffusion_w_m2_k;
        let laplacian = balance.laplacian();
        let areas = balance.areas_sr();
        let ocean = balance.ocean();
        let mut diagonal = vec![0.0; self.len()];
        let mut rows: Vec<Vec<(u32, f64)>> = vec![Vec::new(); self.len()];
        for i in 0..n {
            let w = laplacian.weights(i as u32);
            // The diffusion of the cell's diffusing node.
            let mut sum = 0.0;
            let mut row = Vec::with_capacity(w.len() + 1);
            for (s, k) in (model.offsets[i] as usize..model.offsets[i + 1] as usize).enumerate() {
                let j = model.neighbors[k] as usize;
                let conductance = match factors {
                    None => d * w[s],
                    Some(g) => {
                        let (gi, gj) = (g[i], g[j]);
                        d * w[s] * (2.0 * gi * gj / (gi + gj))
                    }
                };
                sum += conductance;
                // At most `MAX_CELLS` cells: every node fits a u32.
                row.push((self.diffusing(j) as u32, -conductance));
            }
            if ocean[i] {
                let a = self.air[i] as usize;
                let exchange = areas[i] * self.coupling_w_m2_k;
                row.push((i as u32, -exchange));
                row.sort_by_key(|e| e.0);
                diagonal[a] = sum + exchange;
                rows[a] = row;
                // The surface node: the coupling and the advection.
                let held = held.is_some_and(|h| h[i]);
                let mut diag = exchange;
                let mut surface = Vec::with_capacity(w.len() + 1);
                if advect && !model.exchange.is_empty() {
                    // The advection and the lateral mixing's exchange
                    // (the parent module's "The lateral mixing"), with the
                    // same masks of the water under ice.
                    let entries = model.offsets[i] as usize..model.offsets[i + 1] as usize;
                    for ((&q, &j), &e) in advection[entries.clone()]
                        .iter()
                        .zip(&model.neighbors[entries.clone()])
                        .zip(&model.exchange[entries])
                    {
                        if !frozen[i] {
                            if q > 0.0 {
                                diag += q;
                            }
                            diag += e;
                        }
                        if !frozen[j as usize] && !held {
                            let off = if q < 0.0 { q - e } else { -e };
                            if off != 0.0 {
                                surface.push((j, off));
                            }
                        }
                    }
                } else if advect {
                    let entries = model.offsets[i] as usize..model.offsets[i + 1] as usize;
                    for (&q, &j) in advection[entries.clone()]
                        .iter()
                        .zip(&model.neighbors[entries])
                    {
                        if q > 0.0 {
                            if !frozen[i] {
                                diag += q;
                            }
                        } else if q < 0.0 && !frozen[j as usize] && !held {
                            surface.push((j, q));
                        }
                    }
                }
                if !held {
                    surface.push((a as u32, -exchange));
                }
                surface.sort_by_key(|e| e.0);
                diagonal[i] = diag;
                rows[i] = surface;
            } else {
                row.sort_by_key(|e| e.0);
                diagonal[i] = sum;
                rows[i] = row;
            }
        }
        SparseMatrix::from_rows(diagonal, &rows)
    }
}

/// What the mixed layer adds to the sea surface, computed once
/// ([`SeaSurfaceModel::new`]).
#[derive(Clone, Debug)]
pub(super) struct TwoLayer {
    /// The nodes and the coupling.
    layout: Layout,
    /// The operator of open water without the winter inversion: the
    /// diffusion, the air–sea coupling and the advection, without the
    /// masses (`Layout::operator_with`); with the Ekman overturning that of
    /// the annual-mean transports, the months' being `month_operator`'s.
    operator: SparseMatrix,
    /// The masses of open water and land per node: `a ((C_ocean −
    /// C_air)/Δt + B)` at a surface node, `a C_air/Δt` at an air node,
    /// `a (C/Δt + B)` on land.
    step_mass: Vec<f64>,
    /// The smoothed aggregation of the symmetric sub-step matrix of open
    /// water (the operator without the advection, with the masses): the
    /// prolongators of every hierarchy of the two layers.
    symmetric: Multigrid,
    /// The hierarchy of the sub-step matrix of open water with the
    /// advection and the annual-mean upwelling, with the prolongators of
    /// `symmetric`: the preconditioner of the months' sub-steps of open
    /// water.
    step_multigrid: Multigrid,
    /// The share of the returned heat of each node (`s_i` at the surface
    /// nodes of the ocean, 0 at the air nodes and on land).
    share: Vec<f64>,
    /// The sea ice's thickness (the parent module's "The ice's thickness";
    /// ticket M4-70), none where `k_i` is 0: then the state has no ice
    /// nodes.
    pub(super) ice: Option<Ice>,
}

impl TwoLayer {
    /// The two layers of the sea surface `model` (its single layer built)
    /// with the air–sea coupling `γ` (finite, positive).
    pub(super) fn new(model: &SeaSurfaceModel, coupling_w_m2_k: f64) -> Self {
        let balance = &model.balance;
        let n = balance.len();
        let ocean = balance.ocean();
        let layout = Layout::new(ocean, coupling_w_m2_k);
        let p = balance.params();
        let (b, dt) = (p.olr_slope_w_m2_k, balance.substep_s());
        let c_air = p.land_heat_capacity_j_m2_k;
        let areas = balance.areas_sr();
        let capacities = balance.heat_capacity_j_m2_k();
        let mut step_mass = Vec::with_capacity(layout.len());
        for i in 0..n {
            step_mass.push(if ocean[i] {
                areas[i] * ((capacities[i] - c_air) / dt + b)
            } else {
                areas[i] * (capacities[i] / dt + b)
            });
        }
        for &i in &layout.cells_of_air {
            step_mass.push(areas[i as usize] * (c_air / dt));
        }
        let mut share = model.share.clone();
        share.resize(layout.len(), 0.0);
        let no_cell = vec![false; n];
        let operator = layout.operator_with(model, &no_cell, None, (true, &model.advection), None);
        let symmetric = Multigrid::new(with_masses(
            &layout.operator_with(model, &no_cell, None, (false, &model.advection), None),
            &step_mass,
            None,
        ));
        let mut mean_u = model.mean_upwelling_coupling.clone();
        mean_u.resize(layout.len(), 0.0);
        let step_multigrid = Multigrid::with_fallbacks(
            with_masses(&operator, &step_mass, Some(&mean_u)),
            &symmetric,
        );
        Self {
            layout,
            operator,
            step_mass,
            symmetric,
            step_multigrid,
            share,
            ice: Ice::new(p, &model.params),
        }
    }

    /// The number of values of a state: the nodes, `n + m`, and with the
    /// ice's thickness an ice node per ocean cell, `n + 2m`.
    pub(super) fn len(&self) -> usize {
        match self.ice {
            Some(_) => self.layout.len() + self.layout.cells_of_air.len(),
            None => self.layout.len(),
        }
    }

    /// The number of nodes of the matrices, `n + m`: the surface (or land)
    /// nodes and the air nodes, without the ice nodes.
    pub(super) fn nodes(&self) -> usize {
        self.layout.len()
    }

    /// The air node of cell `i`, none on land.
    pub(super) fn air_of(&self, i: usize) -> Option<usize> {
        self.layout.air_of(i)
    }

    /// The ice node of cell `i` (the parent module's "The ice's thickness";
    /// ticket M4-70): `m` after its air node; none on land or without the
    /// ice's thickness.
    pub(super) fn ice_of(&self, i: usize) -> Option<usize> {
        self.ice?;
        self.layout
            .air_of(i)
            .map(|k| k + self.layout.cells_of_air.len())
    }

    /// The frozen nodes of `frozen` among the nodes of the matrices: without
    /// the ice nodes (ticket M4-70), which no matrix holds; `frozen` itself
    /// renumbered the same way, the seas and their air nodes coming first.
    pub(super) fn solved(&self, frozen: &FrozenSeas) -> FrozenSeas {
        let mut mask = vec![false; self.nodes()];
        for &k in frozen.cells() {
            if k < mask.len() {
                mask[k] = true;
            }
        }
        FrozenSeas::new(&mask)
    }

    /// The state `state` (K, [`len`](Self::len) values) made consistent, in
    /// place: each ocean cell's surface node and ice node as
    /// [`Ice::consistent`] makes them, a consistent cell bit for bit;
    /// nothing without the ice's thickness.
    pub(super) fn make_consistent(&self, state: &mut [f64]) {
        let Some(ice) = self.ice else {
            return;
        };
        let nodes = self.nodes();
        for (k, &i) in self.layout.cells_of_air.iter().enumerate() {
            let i = i as usize;
            let (surface, thick) = ice.consistent(state[i], state[nodes + k]);
            state[i] = surface;
            state[nodes + k] = thick;
        }
    }

    /// The operator of open water of month `month` of the two layers of
    /// `model`: [`Self::operator`], or with the Ekman overturning that of the
    /// month's transports of the surface layer, assembled here (the parent
    /// module's "The Ekman overturning"; ticket M4-36).
    pub(super) fn month_operator(
        &self,
        model: &SeaSurfaceModel,
        month: usize,
    ) -> Cow<'_, SparseMatrix> {
        if model.overturning.is_none() {
            return Cow::Borrowed(&self.operator);
        }
        let no_cell = vec![false; model.len()];
        Cow::Owned(self.layout.operator_with(
            model,
            &no_cell,
            None,
            (true, model.month_advection(month)),
            None,
        ))
    }
}

/// The matrix of `operator` with the masses `mass` and the couplings `u`
/// (per node, none for 0) added to its diagonal.
fn with_masses(operator: &SparseMatrix, mass: &[f64], u: Option<&[f64]>) -> SparseMatrix {
    let base = operator.diagonal();
    operator.with_diagonal(
        (0..base.len())
            .map(|k| match u {
                Some(u) => base[k] + mass[k] + u[k],
                None => base[k] + mass[k],
            })
            .collect(),
    )
}

impl SeaSurfaceModel {
    /// The two layers; panics on a single layer.
    fn two(&self) -> &TwoLayer {
        self.two_layer
            .as_ref()
            .expect("the sea surface has a mixed layer")
    }

    /// One sub-step of the two layers of month `month` from the state
    /// `state_k` (K, `two.len()` values: the nodes and, with the ice's
    /// thickness, the ice nodes), in place, under `insolation_w_m2` (W/m²,
    /// one per cell): the parent module's "The mixed layer", Newton's
    /// method on the surface nodes' pieces of the enthalpy and the state of
    /// their water as the single layer's, from the pieces of `guess` where
    /// they differ from the start's, the month's hierarchy under ice or the
    /// winter inversion in `system`; `operator` is the month's operator of
    /// open water (`TwoLayer::month_operator`). With the ice's thickness
    /// (the parent module's "The ice's thickness"; ticket M4-70) the state
    /// is made consistent first, the rows under full ice conduct through
    /// their ice, leave the ocean's heat to the ice's base as far as the ice
    /// beyond the ramp's takes it, or hold a melting surface at `T_fz`, and
    /// the ice nodes are updated after the solve, the state made consistent
    /// again.
    pub(super) fn step_two_layer(
        &self,
        month: usize,
        state_k: &mut [f64],
        insolation_w_m2: &[f64],
        operator: &SparseMatrix,
        (system, guess): (&mut Option<IcedSystem>, Option<&[f64]>),
    ) -> SeaSurfaceBudget {
        let two = self.two();
        let n = self.len();
        // The nodes of the matrices, the state less its ice nodes.
        let nodes = two.nodes();
        let total = two.len();
        assert_eq!(state_k.len(), total, "one temperature per node");
        assert_eq!(insolation_w_m2.len(), n, "one insolation per cell");
        let ice = two.ice;
        if ice.is_some() {
            two.make_consistent(state_k);
        }
        let balance = &self.balance;
        let p = balance.params();
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let c_air = p.land_heat_capacity_j_m2_k;
        let gamma = two.layout.coupling_w_m2_k;
        let dt = balance.substep_s();
        let areas = balance.areas_sr();
        let ocean = balance.ocean();
        let u = &self.upwelling_coupling[month];
        let t_fz = self.params.freezing_temperature_k;
        let t_d = self.deep_water_k;
        let warm = self.warm_deep_water_k();
        let albedos = balance.albedos(month, &state_k[..n]);
        let mut absorbed = Vec::with_capacity(n);
        for i in 0..n {
            absorbed.push(insolation_w_m2[i] * (1.0 - albedos[i]));
        }
        let before = state_k.to_vec();
        let factors = land_shares(balance.inversion_factors(&before[..n], &absorbed), ocean);
        // The ice sheets' surfaces emit as cold (ticket M4-69; land only).
        let inverted = balance.inversion_emission_w_m2(&before[..n], &absorbed);
        // With the ice's thickness (ticket M4-70): the cells with ice beyond
        // the ramp's at the start, under full ice whatever their surface, each
        // cell's conduction through its ice under full cover, and the ocean's
        // heat its ice's base takes (W per unit-sphere area).
        let thick: Vec<bool> = (0..n)
            .map(|i| two.ice_of(i).is_some_and(|k| before[k] > 0.0))
            .collect();
        let (conductance, based) = match ice {
            Some(ice) => (
                (0..n)
                    .map(|i| {
                        two.ice_of(i).map_or(0.0, |k| {
                            ice.substep_conductance_w_m2_k(before[k], before[i], dt)
                        })
                    })
                    .collect(),
                self.base_heats(month, &before, &(0..n).collect::<Vec<_>>()),
            ),
            None => (Vec::new(), Vec::new()),
        };
        let hold_k = ice.map_or(t_fz, |ice| ice.freezing_k());
        // The net flux into a held surface at `T_fz` with its air at `T_a`
        // (W/m², the parent module's "The ice's thickness").
        let held_flux = |i: usize, air_k: f64| {
            absorbed[i] - a - b * (hold_k - ZERO_CELSIUS_K) - gamma * (hold_k - air_k)
        };
        let frozen_into = |t: &[f64], out: &mut Vec<bool>| {
            out.clear();
            out.extend((0..n).map(|i| ocean[i] && (thick[i] || t[i] < t_fz)));
        };
        // The pieces, a thick cell's always under full ice.
        let pieces_of = |t: &[f64], out: &mut Vec<Piece>| {
            balance.pieces_into(t, out);
            for (q, &x) in out.iter_mut().zip(&thick) {
                if x {
                    *q = Piece::Frozen;
                }
            }
        };
        let mut start = Vec::with_capacity(n);
        pieces_of(&before[..n], &mut start);
        let mut pieces = start.clone();
        let mut frozen = Vec::with_capacity(n);
        frozen_into(&before[..n], &mut frozen);
        // Whether each thick cell's surface is held at `T_fz`.
        let held_at =
            |t: &[f64]| -> Vec<bool> { (0..n).map(|i| thick[i] && t[i] >= hold_k).collect() };
        let mut held = held_at(&before[..n]);
        // The water each cell's upwelling brings (the parent module's "The
        // stable column").
        let upwelled_into = |t: &[f64], out: &mut Vec<Upwelled>| {
            out.clear();
            out.extend((0..n).map(|i| self.upwelled(month, i, t[i])));
        };
        let mut upwelled = Vec::with_capacity(n);
        upwelled_into(&before[..n], &mut upwelled);
        let (mut next_pieces, mut next_frozen) = (Vec::with_capacity(n), Vec::with_capacity(n));
        let mut next_upwelled = Vec::with_capacity(n);
        if let Some(guess) = guess {
            assert_eq!(guess.len(), total, "one guess per node");
            pieces_of(&guess[..n], &mut next_pieces);
            frozen_into(&guess[..n], &mut next_frozen);
            upwelled_into(&guess[..n], &mut next_upwelled);
            let next_held = held_at(&guess[..n]);
            if next_pieces != pieces
                || next_frozen != frozen
                || next_upwelled != upwelled
                || next_held != held
            {
                core::mem::swap(&mut pieces, &mut next_pieces);
                core::mem::swap(&mut frozen, &mut next_frozen);
                core::mem::swap(&mut upwelled, &mut next_upwelled);
                held = next_held;
                state_k[..nodes].copy_from_slice(&guess[..nodes]);
            }
        }
        let returns = self.returns_heat(u);
        let mut rhs = vec![0.0; nodes];
        let mut couplings = vec![0.0; nodes];
        let mut masses = vec![0.0; nodes];
        let mut iterations = 0;
        // The heat a deep water warmer than `T_fz` brings to the frozen
        // cells (the parent module's "The deep water"), and the reference
        // heat that the water rising at its own temperature leaves out of the
        // deep ocean's constant ("The stable column").
        let mut brought;
        let mut dropped;
        // The heat the deep ocean returns, less the rank-one term's.
        let mut returned = 0.0;
        // The residual of each held surface's row at `T_fz`, the heat that
        // melts its ice from the top (W per unit-sphere area; ticket M4-70).
        let mut melting = vec![0.0; n];
        let (solve, settled) = loop {
            iterations += 1;
            let any_frozen = frozen.iter().any(|&f| f);
            let any_held = held.iter().any(|&h| h);
            let plain =
                factors.is_none() && !any_frozen && pieces.iter().all(|&q| q == Piece::Open);
            // With the ice's thickness the rows under full ice conduct
            // through their ice (ticket M4-70).
            let conducting = ice.is_some() && any_frozen;
            let mut coupled = 0.0;
            brought = 0.0;
            dropped = 0.0;
            for i in 0..n {
                let c_i = self.coupling_in(month, i, upwelled[i]);
                couplings[i] = if frozen[i] { 0.0 } else { c_i };
                coupled += couplings[i];
                let c = balance.capacity_in(i, pieces[i]);
                let stored =
                    balance.storage_term(i, (start[i], before[i]), (pieces[i], state_k[i]), c);
                if ocean[i] {
                    // The surface node holds the enthalpy less the column of
                    // air (the parent module's "The mixed layer").
                    let c_o = c - c_air;
                    masses[i] = areas[i] * (c_o / dt + b);
                    rhs[i] = areas[i]
                        * ((stored - c_air * before[i]) / dt + absorbed[i] - a
                            + b * ZERO_CELSIUS_K)
                        + couplings[i] * t_d;
                    if any_frozen {
                        rhs[i] += self.frozen_inflow(month, i, &frozen);
                    }
                    if let Some(heat) = self.divergence_heat(Some(month), i) {
                        let r = self.dropped_heat(month, i, upwelled[i]);
                        rhs[i] += heat - r;
                        dropped += r;
                    }
                    if let (Some(excess), true) = (warm, frozen[i]) {
                        rhs[i] += c_i * excess;
                        brought += c_i * excess;
                    }
                    if held[i] {
                        // Held at `T_fz`: the operator keeps `a γ` on the
                        // diagonal and nothing off it.
                        masses[i] = areas[i] * b;
                        rhs[i] = areas[i] * (b + gamma) * hold_k;
                    } else if conducting && frozen[i] {
                        // The conduction through the ice to the water at
                        // `T_fz` below it (WE15 eq. 8), and the ocean's heat
                        // that goes to the ice's base.
                        masses[i] += areas[i] * conductance[i];
                        rhs[i] += areas[i] * conductance[i] * t_fz - based[i];
                    }
                    let k = two.layout.air[i] as usize;
                    masses[k] = two.step_mass[k];
                    rhs[k] = areas[i] * (c_air * before[k] / dt);
                } else {
                    masses[i] = two.step_mass[i];
                    let mut source = stored / dt + absorbed[i] - a + b * ZERO_CELSIUS_K;
                    if let Some(cut) = &inverted {
                        source += cut[i];
                    }
                    rhs[i] = areas[i] * source;
                }
            }
            // Each node's share of the return, 0 at a held surface's row
            // (ticket M4-70).
            let share: Cow<'_, [f64]> = if any_held {
                Cow::Owned(
                    two.share
                        .iter()
                        .enumerate()
                        .map(|(k, &s)| if k < n && held[k] { 0.0 } else { s })
                        .collect(),
                )
            } else {
                Cow::Borrowed(&two.share)
            };
            if returns {
                returned = coupled * t_d;
                if let Some(deep) = self.deep_heat(Some(month)) {
                    returned += deep - dropped;
                }
                if warm.is_some() {
                    returned += brought;
                }
                for (r, s) in rhs.iter_mut().zip(share.iter()) {
                    *r -= s * returned;
                }
            }
            let solve = if plain {
                let matrix = with_masses(operator, &masses, Some(&couplings));
                two_layer_solve(
                    (&matrix, &two.step_multigrid),
                    (returns, &share, &couplings),
                    &rhs,
                    &mut state_k[..nodes],
                )
            } else {
                let decoupled = factors.is_some();
                // Under the ice's thickness each sub-step's conduction is its
                // own (ticket M4-70).
                let same = |s: &IcedSystem| {
                    !decoupled
                        && !conducting
                        && !s.decoupled
                        && s.pieces == pieces
                        && s.frozen == frozen
                        && s.upwelled == upwelled
                };
                let mut own = None;
                if !system.as_ref().is_some_and(same) {
                    let own_operator = two.layout.operator_with(
                        self,
                        &frozen,
                        factors.as_deref(),
                        (true, self.month_advection(month)),
                        any_held.then_some(held.as_slice()),
                    );
                    let matrix = with_masses(&own_operator, &masses, Some(&couplings));
                    if system.is_none() {
                        *system = Some(IcedSystem {
                            pieces: pieces.clone(),
                            frozen: frozen.clone(),
                            upwelled: upwelled.clone(),
                            decoupled,
                            multigrid: Multigrid::with_fallbacks(matrix, &two.symmetric),
                        });
                    } else {
                        own = Some(matrix);
                    }
                }
                let kept = &system.as_ref().expect("the system was just made").multigrid;
                let matrix = own.as_ref().unwrap_or(kept.matrix());
                two_layer_solve(
                    (matrix, kept),
                    (returns, &share, &couplings),
                    &rhs,
                    &mut state_k[..nodes],
                )
            };
            // A solve that none of its fallbacks converged has kept its
            // start (ticket M4-42): the sub-step stops there, unsettled.
            if !solve.converged() {
                break (solve, false);
            }
            // The residual of each held surface's row at `T_fz`: its net flux
            // and the ocean's heat that its base does not take.
            if any_held {
                let back = if returns {
                    let mut sum = 0.0;
                    for (c, t) in couplings.iter().zip(&state_k[..nodes]) {
                        sum += c * t;
                    }
                    sum - returned
                } else {
                    0.0
                };
                for i in (0..n).filter(|&i| held[i]) {
                    let air = state_k[two.layout.air[i] as usize];
                    melting[i] = areas[i] * held_flux(i, air)
                        + self.base_heat(month, i, (&frozen, upwelled[i]), &state_k[..nodes])
                        + two.share[i] * back
                        - based[i];
                }
            }
            pieces_of(&state_k[..n], &mut next_pieces);
            frozen_into(&state_k[..n], &mut next_frozen);
            upwelled_into(&state_k[..n], &mut next_upwelled);
            // A held surface lets go where its row's residual at `T_fz` turns
            // negative, a conducting one is held where it reaches `T_fz`.
            let next_held: Vec<bool> = (0..n)
                .map(|i| {
                    thick[i]
                        && if held[i] {
                            melting[i] >= 0.0
                        } else {
                            state_k[i] >= hold_k
                        }
                })
                .collect();
            if next_pieces == pieces
                && next_frozen == frozen
                && next_upwelled == upwelled
                && next_held == held
            {
                break (solve, true);
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break (solve, false);
            }
            core::mem::swap(&mut pieces, &mut next_pieces);
            core::mem::swap(&mut frozen, &mut next_frozen);
            core::mem::swap(&mut upwelled, &mut next_upwelled);
            held = next_held;
        };
        // The ice nodes (ticket M4-70): under full ice the ice grows by the
        // heat conducted up through it and melts by the ocean's heat its
        // base takes, or a held surface's ice melts by its row's residual.
        if let Some(ice) = ice {
            for i in 0..n {
                let Some(k) = two.ice_of(i) else {
                    continue;
                };
                if held[i] {
                    state_k[k] =
                        before[k] - dt * (melting[i] + based[i]) / areas[i] / ice.mixed_j_m2_k();
                    state_k[i] = hold_k;
                } else if frozen[i] {
                    let gained = conductance[i] * (t_fz - state_k[i]) - based[i] / areas[i];
                    state_k[k] = before[k] + dt * gained / ice.mixed_j_m2_k();
                }
            }
        }
        let (mut area, mut gained, mut emitted, mut stored) = (0.0, 0.0, 0.0, 0.0);
        let (mut upwelled_heat, mut exchanged) = (0.0, 0.0);
        for i in 0..n {
            let s = areas[i];
            area += s;
            gained += s * absorbed[i];
            emitted += s * (a + b * (state_k[i] - ZERO_CELSIUS_K));
            if let Some(cut) = &inverted {
                emitted -= s * cut[i];
            }
            stored += s * balance.stored_j_m2(i, before[i], state_k[i]) / dt;
            if let Some(k) = two.air_of(i) {
                // The enthalpy of the surface node is the cell's less the
                // column of air, which the air node holds.
                stored +=
                    s * (c_air * (state_k[k] - before[k]) - c_air * (state_k[i] - before[i])) / dt;
                exchanged += s * two.layout.coupling_w_m2_k * (state_k[i] - state_k[k]);
            }
            if let (Some(ice), Some(k)) = (ice, two.ice_of(i)) {
                // The latent heat of the ice beyond the ramp's.
                stored -= s * ice.mixed_j_m2_k() * (state_k[k] - before[k]) / dt;
            }
            upwelled_heat += couplings[i] * (state_k[i] - t_d);
        }
        if let Some(deep) = self.deep_heat(Some(month)) {
            upwelled_heat -= deep - dropped;
        }
        if warm.is_some() {
            upwelled_heat -= brought;
        }
        if ice.is_some() {
            two.make_consistent(state_k);
        }
        debug_assert!(
            state_k.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        SeaSurfaceBudget {
            absorbed_w_m2: gained / area,
            emitted_w_m2: emitted / area,
            storage_w_m2: stored / area,
            upwelling_w_m2: upwelled_heat / area,
            exchanged_w_m2: exchanged / area,
            solve,
            iterations,
            settled,
        }
    }

    /// The ocean's heat that the ice's base of each of the cells `cells`
    /// takes in a sub-step from the state `start` (K, every value of a
    /// state) with the ice's thickness (W per unit-sphere area; the parent
    /// module's "The ice's thickness"; ticket M4-70): for a cell with ice
    /// beyond the ramp's, the heat that its row takes from the ocean at the
    /// start ([`base_heat`](Self::base_heat), without the return), at least
    /// 0 and at most the latent heat of that ice over the sub-step,
    /// `a C_ml x / Δt`, so that the ocean's heat alone never melts it
    /// through; 0 elsewhere. The rest of the ocean's heat stays in the row,
    /// as under the ramp's ice.
    fn base_heats(&self, month: usize, start: &[f64], cells: &[usize]) -> Vec<f64> {
        let two = self.two();
        let Some(ice) = two.ice else {
            return Vec::new();
        };
        let n = self.len();
        let ocean = self.balance.ocean();
        let t_fz = self.params.freezing_temperature_k;
        let thick = |i: usize| two.ice_of(i).is_some_and(|k| start[k] > 0.0);
        let frozen: Vec<bool> = (0..n)
            .map(|i| ocean[i] && (thick(i) || start[i] < t_fz))
            .collect();
        let areas = self.balance.areas_sr();
        let dt = self.balance.substep_s();
        cells
            .iter()
            .map(|&i| {
                let Some(k) = two.ice_of(i).filter(|&k| start[k] > 0.0) else {
                    return 0.0;
                };
                let most = areas[i] * ice.mixed_j_m2_k() * start[k] / dt;
                let heat = self.base_heat(
                    month,
                    i,
                    (&frozen, self.upwelled(month, i, start[i])),
                    start,
                );
                if heat > most {
                    most
                } else if heat > 0.0 {
                    heat
                } else {
                    0.0
                }
            })
            .collect()
    }

    /// The ocean's heat that the surface row of the frozen cell `i` takes
    /// without the ice's thickness (the units of the rows; the parent
    /// module's "The ice's thickness"; ticket M4-70), at the sub-step's
    /// solution `solved` (K, the nodes), with the cells `frozen` and the
    /// water `upwelled` that rises into it: the inflow of the advection and
    /// the mixing from the cells that are not frozen at their ends, the water
    /// at `T_fz` of `frozen_inflow`, the Ekman divergence's heat less the
    /// reference heat its water leaves out, and a warm deep water's heat; the
    /// return's share is added by the caller. With the ice's thickness it
    /// goes to the ice's base, so that the heat the other rows lost is the
    /// heat the ice gains.
    fn base_heat(
        &self,
        month: usize,
        i: usize,
        (frozen, upwelled): (&[bool], Upwelled),
        solved: &[f64],
    ) -> f64 {
        let entries = self.offsets[i] as usize..self.offsets[i + 1] as usize;
        let advection = &self.month_advection(month)[entries.clone()];
        let exchange: &[f64] = if self.exchange.is_empty() {
            &[]
        } else {
            &self.exchange[entries.clone()]
        };
        let mut heat = 0.0;
        for (s, (&q, &j)) in advection.iter().zip(&self.neighbors[entries]).enumerate() {
            let j = j as usize;
            if frozen[j] {
                continue;
            }
            // The operator's entry towards `j` (`Layout::operator_with`).
            let e = exchange.get(s).copied().unwrap_or(0.0);
            let off = if q < 0.0 { q - e } else { -e };
            heat -= off * solved[j];
        }
        heat += self.frozen_inflow(month, i, frozen);
        if let Some(divergence) = self.divergence_heat(Some(month), i) {
            heat += divergence - self.dropped_heat(month, i, upwelled);
        }
        if let Some(excess) = self.warm_deep_water_k() {
            heat += self.coupling_in(month, i, upwelled) * excess;
        }
        heat
    }

    /// Month `month` of the two layers from the state `state_k` (K, in
    /// place), recording the starts of its sub-steps into `starts` and
    /// predicting each sub-step's pieces from the year before's record, or
    /// the month's sub-step before, as the single layer's
    /// `month_recording`. Returns the month's mean of each cell (the
    /// trapezoidal mean of the ends of its sub-steps; the surface node of an
    /// ocean cell) and the month's sea-level air temperature of each cell,
    /// the same mean of its diffusing node: the air node over the ocean, the
    /// cell itself on land (the parent module's "The mixed layer"; ticket
    /// M4-35).
    pub(super) fn month_two_layer(
        &self,
        month: usize,
        state_k: &mut [f64],
        insolation_w_m2: &[f64],
        starts: &mut [Vec<f64>],
    ) -> (Vec<f64>, Vec<f64>) {
        let n = self.len();
        let steps = SUBSTEPS_PER_MONTH;
        let layout = &self.two().layout;
        let nodes: Vec<usize> = (0..n).map(|i| layout.diffusing(i)).collect();
        // A state that the balance step, the partial years, the
        // extrapolation or the coupled loop moved is made consistent before
        // the month's mean starts from it and its sub-steps are recorded
        // (ticket M4-70); each sub-step ends consistent.
        self.two().make_consistent(state_k);
        let mut sum: Vec<f64> = state_k[..n].iter().map(|t| 0.5 * t).collect();
        let mut air: Vec<f64> = nodes.iter().map(|&k| 0.5 * state_k[k]).collect();
        let operator = self.two().month_operator(self, month);
        let mut system = None;
        let mut previous: Option<Vec<f64>> = None;
        for step in 0..steps {
            let guess = energy_balance::year_before(starts, step, state_k).or_else(|| {
                previous
                    .as_ref()
                    .map(|p| energy_balance::extrapolate(p, state_k))
            });
            if let Some(start) = starts.get_mut(step) {
                start.clear();
                start.extend_from_slice(state_k);
            }
            previous = Some(state_k.to_vec());
            self.step_two_layer(
                month,
                state_k,
                insolation_w_m2,
                &operator,
                (&mut system, guess.as_deref()),
            );
            let weight = if step + 1 == steps { 0.5 } else { 1.0 };
            for (s, &t) in sum.iter_mut().zip(state_k[..n].iter()) {
                *s += weight * t;
            }
            for (s, &k) in air.iter_mut().zip(&nodes) {
                *s += weight * state_k[k];
            }
        }
        (
            sum.iter().map(|s| s / steps as f64).collect(),
            air.iter().map(|s| s / steps as f64).collect(),
        )
    }

    /// The state of the two layers with each cell at `cells_k` (K, one per
    /// cell), each air node at its cell's temperature and, with the ice's
    /// thickness, no ice beyond the ramp's (each ice node 0; ticket M4-70).
    pub(super) fn two_layer_state(&self, cells_k: &[f64]) -> Vec<f64> {
        let two = self.two();
        let mut state = cells_k.to_vec();
        for &i in &two.layout.cells_of_air {
            state.push(cells_k[i as usize]);
        }
        state.resize(two.len(), 0.0);
        state
    }

    /// The balance step of the two layers (the parent module's "The
    /// mixed layer"): the single layer's on the cells, whose annual
    /// operator is the limit `γ → ∞` of the two layers', on the drift of
    /// each ocean cell's column (`column_drift`; ticket M4-35), and each air
    /// node shifted by its cell's shift.
    pub(super) fn balance_two_layer(
        &self,
        annual: &Multigrid,
        start: &[f64],
        state_k: &mut [f64],
        substeps: &[Vec<f64>],
        insolation_w_m2: &[Vec<f64>; MONTHS],
    ) {
        let two = self.two();
        let n = self.len();
        let cells: Vec<Vec<f64>> = substeps.iter().map(|s| s[..n].to_vec()).collect();
        let drift = self.column_drift(start, state_k);
        let mut end = state_k[..n].to_vec();
        energy_balance::balance_step_from_drift(
            &self.balance,
            (annual, false),
            drift,
            &mut end,
            &cells,
            insolation_w_m2,
        );
        for i in 0..n {
            if let Some(k) = two.air_of(i) {
                state_k[k] += end[i] - state_k[i];
            }
            state_k[i] = end[i];
        }
    }

    /// The weighted drift of the year from the state `start` to `end` (K,
    /// `n + m` values each) for the balance step (the parent module's "The
    /// mixed layer"; ticket M4-35): the drift of the energy of each ocean
    /// cell's column,
    /// `a φ(z) [(C − C_air)(y_o − x_o) + C_air (y_a − x_a)] / P`, its
    /// surface node `o` holding the cell's heat capacity `C` less the column
    /// of air `C_air` and its air node `a` the column, with the cell's
    /// weight `a φ(z) / P` of the single layer
    /// ([`EnergyBalance::drift`](super::EnergyBalance)); a land cell's the
    /// single layer's. Where the air drifts with its sea it is the single
    /// layer's drift of the cell; at a periodic state it is 0.
    pub(super) fn column_drift(&self, start: &[f64], end: &[f64]) -> Vec<f64> {
        let two = self.two();
        let n = self.len();
        let c_air = self.balance.params().land_heat_capacity_j_m2_k;
        let capacities = self.balance.heat_capacity_j_m2_k();
        let mut drift = self.balance.drift(&start[..n], &end[..n]);
        for (i, d) in drift.iter_mut().enumerate() {
            if let Some(k) = two.air_of(i) {
                let heat =
                    (capacities[i] - c_air) * (end[i] - start[i]) + c_air * (end[k] - start[k]);
                *d = self.balance.heat_drift_weight(i) * heat;
            }
        }
        drift
    }

    /// The nodes that run the partial years of the frozen seas `frozen`
    /// (one flag per cell) with the mixed layer, one flag per node of the
    /// state: each sea, the air node above it (the parent module's "The mixed
    /// layer"; ticket M4-38) and with the ice's thickness its ice node
    /// (ticket M4-70).
    pub(super) fn frozen_nodes_two_layer(&self, frozen: &[bool]) -> Vec<bool> {
        let two = self.two();
        assert_eq!(frozen.len(), self.len(), "one flag per cell");
        let mut nodes = frozen.to_vec();
        nodes.resize(two.len(), false);
        for (i, &f) in frozen.iter().enumerate() {
            if f {
                if let Some(k) = two.air_of(i) {
                    nodes[k] = true;
                }
                if let Some(k) = two.ice_of(i) {
                    nodes[k] = true;
                }
            }
        }
        nodes
    }

    /// The hierarchy of the frozen nodes' rows of the two layers' symmetric
    /// sub-step matrix of open water (`TwoLayer::symmetric`, the other
    /// nodes' columns taken out, [`FrozenSeas::rows_of`]): the
    /// preconditioner of the frozen sub-steps of a counted year's partial
    /// years, whose months make their own coarse levels on its aggregates,
    /// as the single layer's (ticket M4-38).
    pub(super) fn frozen_hierarchy_two_layer(&self, frozen: &FrozenSeas) -> Multigrid {
        let two = self.two();
        Multigrid::new(two.solved(frozen).rows_of(two.symmetric.matrix()))
    }

    /// The other nodes' answer to a change `change_k` (K, one per node, 0
    /// but at the frozen nodes) of the frozen nodes' annual means with the
    /// mixed layer (the parent module's "The mixed layer"; ticket M4-38):
    /// the single layer's answer of the cells
    /// ([`energy_balance::frozen_answer`], the annual operator `K` of the
    /// cells in `annual`, `others` with the frozen seas `frozen` held) to the
    /// change of each frozen sea's air node, the node through which the
    /// atmosphere's diffusion carries it to its neighbours, and each air node
    /// shifted with its cell, as the balance step shifts it; 0 at the frozen
    /// nodes. The change of the frozen seas' surfaces is left out: the
    /// neighbours feel a frozen sea through its air, and through its water
    /// only while it is open (under the ice it lies at `T_fz`); the cells'
    /// operator, the limit `γ → ∞`, would pass the surface's change on as
    /// the air's (ticket M4-12, which answered it and did not settle). That
    /// operator's advection carries the air's change too, to the cells
    /// downstream of a frozen sea, as if it were its water's even under full
    /// ice: an approximation of the answer, which only moves the iterates;
    /// at a periodic state the change is 0 and the fixed point is kept.
    pub(super) fn answer_two_layer(
        &self,
        (others, annual): (&SparseMatrix, &Multigrid),
        frozen: &[bool],
        change_k: &[f64],
    ) -> Vec<f64> {
        let two = self.two();
        let n = self.len();
        assert!(
            frozen.len() == n && change_k.len() == two.len(),
            "one flag per cell and one change per node"
        );
        let air: Vec<f64> = (0..n)
            .map(|i| match two.air_of(i) {
                Some(k) if frozen[i] => change_k[k],
                _ => 0.0,
            })
            .collect();
        let cells = energy_balance::frozen_answer(self, (others, annual), frozen, &air);
        let mut answer = cells.clone();
        answer.extend(two.layout.cells_of_air.iter().map(|&i| cells[i as usize]));
        // The ice nodes keep their ice (ticket M4-70).
        answer.resize(two.len(), 0.0);
        answer
    }

    /// One sub-step of the frozen nodes `frozen` alone with the mixed layer
    /// (the parent module's "The mixed layer"; ticket M4-38): the sub-step
    /// of the two layers ([`step_two_layer`](Self::step_two_layer))
    /// restricted to the rows of the frozen seas' surface and air nodes, from
    /// their values `values` (K, in their order: the seas, then their air
    /// nodes, with the ice's thickness then their ice nodes, which it updates
    /// as the sub-step does; ticket M4-70; in place), the other nodes at
    /// `step.around_k` (every node at the
    /// sub-step's start and at its end; the frozen nodes' entries are not
    /// read) as Dirichlet values, as the single layer's
    /// [`frozen_substep`](Self::frozen_substep):
    ///
    /// - a sea's surface row: `a (c_o/Δt + B + γ)`, its outflow and its
    ///   upwelling on the diagonal (none under full ice, whose water lies at
    ///   `T_fz`), `−a γ` towards its air, the inflow from frozen seas in the
    ///   matrix and the water that the other cells' currents bring in at
    ///   their ends' `θ(T_j)` on the right-hand side, the return of the other
    ///   cells' upwelled heat at their ends, `s_i Σ_j u_j (θ(T_j) − T_fz)`,
    ///   on the right-hand side and that of the frozen seas' own the rank-one
    ///   term of [`multigrid::bicgstab_rank_one`];
    /// - a sea's air row: `a (C_air/Δt + γ) + Σ_j D w_ij h_ij`, `−a γ`
    ///   towards its surface, `−D w_ij h_ij` towards the air of a frozen
    ///   neighbour, and each other neighbour's diffusing node (its air over
    ///   the ocean, the cell on land) at its end on the right-hand side,
    ///   with `h_ij` 1 towards the ocean and `2g/(1 + g)` towards land of
    ///   share `g` at its start (`land_shares`, ticket M4-37).
    ///
    /// Newton's method on the seas' pieces of the enthalpy and the states of
    /// their water as the sub-step's, from those of `step.guess` where they
    /// differ from the start's, each solve BiCGSTAB preconditioned by the
    /// month's hierarchy in `systems.1`, made by its first iteration on the
    /// aggregates of `systems.0`
    /// ([`frozen_hierarchy_two_layer`](Self::frozen_hierarchy_two_layer)) if
    /// it holds none. With the other nodes at the values of the whole
    /// sub-step, its solution is the whole sub-step's on the frozen nodes.
    /// Returns the Newton iterations and whether the pieces and the states
    /// of the water settled.
    ///
    /// # Panics
    ///
    /// If `month` is not below 12, if the frozen nodes are not seas, their
    /// air nodes and, with the ice's thickness, their ice nodes, if `values`
    /// or the guess does not hold one value per
    /// frozen node, or the insolation one per cell and the other nodes'
    /// values one per node.
    pub(super) fn frozen_substep_two_layer(
        &self,
        frozen: &FrozenSeas,
        (hierarchy, system): (&Multigrid, &mut Option<Multigrid>),
        step: FrozenStep<'_>,
        values: &mut [f64],
    ) -> (u32, bool) {
        let two = self.two();
        let n = self.len();
        let FrozenStep {
            month,
            insolation_w_m2,
            around_k: (around_start, around_end),
            guess,
        } = step;
        assert!(month < MONTHS, "a month is 0 to 11, got {month}");
        let nodes = frozen.cells();
        let total = nodes.len();
        assert_eq!(values.len(), total, "one temperature per frozen node");
        assert!(
            insolation_w_m2.len() == n
                && around_start.len() == two.len()
                && around_end.len() == two.len(),
            "one insolation per cell and one temperature at each end per node"
        );
        // The frozen seas come first in the numbering, their air nodes after
        // them in the same order, and with the ice's thickness their ice
        // nodes last (ticket M4-70).
        let ice = two.ice;
        let m = nodes.iter().take_while(|&&k| k < n).count();
        let parts = if ice.is_some() { 3 } else { 2 };
        assert_eq!(
            total,
            parts * m,
            "the frozen seas, their air nodes and their ice nodes"
        );
        let solved = 2 * m;
        let seas = &nodes[..m];
        let air_of: Vec<usize> = seas
            .iter()
            .map(|&i| {
                two.air_of(i)
                    .and_then(|k| frozen.local(k))
                    .expect("a frozen sea and its air node")
            })
            .collect();
        let ice_of: Vec<usize> = match ice {
            Some(_) => seas
                .iter()
                .map(|&i| {
                    two.ice_of(i)
                        .and_then(|k| frozen.local(k))
                        .expect("a frozen sea and its ice node")
                })
                .collect(),
            None => Vec::new(),
        };
        if let Some(ice) = ice {
            for l in 0..m {
                let (surface, thick) = ice.consistent(values[l], values[ice_of[l]]);
                values[l] = surface;
                values[ice_of[l]] = thick;
            }
        }
        let balance = &self.balance;
        let p = balance.params();
        let (a, b) = (p.olr_at_freezing_w_m2, p.olr_slope_w_m2_k);
        let c_air = p.land_heat_capacity_j_m2_k;
        let (d, dt) = (p.diffusion_w_m2_k, balance.substep_s());
        let gamma = two.layout.coupling_w_m2_k;
        let areas = balance.areas_sr();
        let ocean = balance.ocean();
        let laplacian = balance.laplacian();
        let advection = self.month_advection(month);
        let u = &self.upwelling_coupling[month];
        let t_fz = self.params.freezing_temperature_k;
        let t_d = self.deep_water_k;
        let warm = self.warm_deep_water_k();
        let absorbed: Vec<f64> = (0..m)
            .map(|l| {
                let i = seas[l];
                balance
                    .cell_sunlight(month, i, values[l], insolation_w_m2[i])
                    .1
            })
            .collect();
        // The air rows, which do not depend on the iteration, and of the
        // surface rows the edges (the neighbour's number among the frozen
        // nodes, none for another cell, and the advection `q_e` out of the
        // sea) and the water the other cells' currents bring in.
        let mut air_diagonal = Vec::with_capacity(m);
        let mut air_rows = Vec::with_capacity(m);
        let mut air_rhs = Vec::with_capacity(m);
        let mut edges: Vec<(Option<usize>, f64)> = Vec::new();
        // The lateral mixing's exchange `e_ij` of each edge, in the order of
        // `edges` (0 without the mixing).
        let mut exchanged: Vec<f64> = Vec::new();
        let mut first_edge = Vec::with_capacity(m + 1);
        let mut inflow = Vec::with_capacity(m);
        for (l, &i) in seas.iter().enumerate() {
            first_edge.push(edges.len());
            let weights = laplacian.weights(i as u32);
            let mut sum = 0.0;
            let mut row = Vec::with_capacity(weights.len() + 1);
            let mut rhs = areas[i] * (c_air * values[air_of[l]] / dt);
            let mut brought = 0.0;
            for (s, k) in (self.offsets[i] as usize..self.offsets[i + 1] as usize).enumerate() {
                let j = self.neighbors[k] as usize;
                // The harmonic mean of the shares, 1 at the ocean cells
                // (`land_shares`).
                let h = if ocean[j] {
                    1.0
                } else {
                    let g = balance.cell_share(month, j, around_start[j], insolation_w_m2[j]);
                    if g >= 1.0 { 1.0 } else { 2.0 * g / (1.0 + g) }
                };
                let conductance = d * weights[s] * h;
                sum += conductance;
                let diffusing = two.layout.diffusing(j);
                match frozen.local(diffusing) {
                    // At most `MAX_CELLS` cells and their air nodes, numbered
                    // from 0.
                    Some(lj) => row.push((lj as u32, -conductance)),
                    None => rhs += conductance * around_end[diffusing],
                }
                let local = frozen.local(j);
                let q = advection[k];
                if local.is_none() && q < 0.0 {
                    brought -= q * self.water_k(around_end[j]);
                }
                let e = if self.exchange.is_empty() {
                    0.0
                } else {
                    self.exchange[k]
                };
                if local.is_none() && e != 0.0 {
                    brought += e * self.water_k(around_end[j]);
                }
                exchanged.push(e);
                edges.push((local, q));
            }
            let exchange = areas[i] * gamma;
            row.push((l as u32, -exchange));
            row.sort_unstable_by_key(|e| e.0);
            air_diagonal.push(sum + exchange + areas[i] * (c_air / dt));
            air_rows.push(row);
            air_rhs.push(rhs);
            inflow.push(brought);
        }
        first_edge.push(edges.len());
        // The upwelled heat of the other cells at their ends, which the
        // return brings to the frozen seas, and the nodes' shares of it.
        let returns = self.returns_heat(u);
        // The water each cell's upwelling brings (the parent module's "The
        // stable column"): the other cells' at their ends, the frozen seas'
        // of each iteration below.
        let upwelled: Vec<Upwelled> = (0..n)
            .map(|k| self.upwelled(month, k, around_end[k]))
            .collect();
        let mut returned = 0.0;
        // The other cells' reference heat their water leaves out of the deep
        // ocean's constant.
        let mut others_dropped = 0.0;
        if returns {
            for k in 0..n {
                if frozen.local(k).is_none() {
                    returned += self.coupling_in(month, k, upwelled[k])
                        * (self.water_k(around_end[k]) - t_d);
                    others_dropped += self.dropped_heat(month, k, upwelled[k]);
                }
            }
        }
        let full_share: Vec<f64> = nodes[..solved]
            .iter()
            .map(|&k| if k < n { self.share[k] } else { 0.0 })
            .collect();
        // With the Ekman overturning, the deep ocean's constant `Σ δ T_d`.
        let deep = self.deep_heat(Some(month)).map(|d| d - others_dropped);
        let before = values.to_vec();
        // With the ice's thickness (ticket M4-70): the seas with ice beyond
        // the ramp's at the start, under full ice whatever their surface, and
        // each sea's conduction through its ice under full cover.
        let thick: Vec<bool> = (0..m)
            .map(|l| ice.is_some() && before[ice_of[l]] > 0.0)
            .collect();
        let conductance: Vec<f64> = match ice {
            Some(ice) => (0..m)
                .map(|l| ice.substep_conductance_w_m2_k(before[ice_of[l]], before[l], dt))
                .collect(),
            None => Vec::new(),
        };
        // The ocean's heat that each sea's ice's base takes, from the
        // sub-step's start of every node, as the whole sub-step's.
        let based = if ice.is_some() {
            let mut start_k = around_start.to_vec();
            for (l, &k) in nodes.iter().enumerate() {
                start_k[k] = before[l];
            }
            self.base_heats(month, &start_k, seas)
        } else {
            Vec::new()
        };
        let hold_k = ice.map_or(t_fz, |ice| ice.freezing_k());
        // The net flux into a held surface at `T_fz` with its air at `T_a`
        // (W/m²).
        let held_flux = |l: usize, air_k: f64| {
            absorbed[l] - a - b * (hold_k - ZERO_CELSIUS_K) - gamma * (hold_k - air_k)
        };
        let piece_of = |l: usize, t: f64| {
            if thick[l] {
                Piece::Frozen
            } else {
                p.ocean_piece(t)
            }
        };
        let iced_at = |l: usize, t: f64| thick[l] || t < t_fz;
        let held_at =
            |t: &[f64]| -> Vec<bool> { (0..m).map(|l| thick[l] && t[l] >= hold_k).collect() };
        let start: Vec<Piece> = (0..m).map(|l| piece_of(l, before[l])).collect();
        let mut pieces = start.clone();
        let mut iced: Vec<bool> = (0..m).map(|l| iced_at(l, before[l])).collect();
        let mut held = held_at(&before);
        let upwelled_of = |l: usize, t: f64| self.upwelled(month, seas[l], t);
        let mut own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, before[l])).collect();
        if let Some(guess) = guess {
            assert_eq!(guess.len(), total, "one guess per frozen node");
            let predicted: Vec<Piece> = (0..m).map(|l| piece_of(l, guess[l])).collect();
            let predicted_iced: Vec<bool> = (0..m).map(|l| iced_at(l, guess[l])).collect();
            let predicted_own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, guess[l])).collect();
            let predicted_held = held_at(guess);
            if predicted != pieces
                || predicted_iced != iced
                || predicted_own != own
                || predicted_held != held
            {
                pieces = predicted;
                iced = predicted_iced;
                own = predicted_own;
                held = predicted_held;
                values[..solved].copy_from_slice(&guess[..solved]);
            }
        }
        let mut rhs = vec![0.0; solved];
        let mut couplings = vec![0.0; solved];
        // Each sea's ocean heat with the ice's thickness: its constant part
        // and its entries towards the frozen seas (ticket M4-70), for a held
        // surface's residual.
        let mut base_constant = vec![0.0; m];
        let mut base_rows: Vec<Vec<(usize, f64)>> = vec![Vec::new(); m];
        // The residual of each held surface's row at `T_fz` (W per
        // unit-sphere area).
        let mut melting = vec![0.0; m];
        let mut back = 0.0;
        let mut share = full_share.clone();
        let mut iterations = 0;
        let settled = loop {
            iterations += 1;
            let mut coupled = 0.0;
            // The heat a warm deep water brings to the seas under ice.
            let mut brought = 0.0;
            // The frozen seas' reference heat their water leaves out.
            let mut dropped = 0.0;
            for l in 0..m {
                let c = self.coupling_in(month, seas[l], own[l]);
                couplings[l] = if iced[l] { 0.0 } else { c };
                coupled += couplings[l];
                if let (Some(excess), true) = (warm, iced[l]) {
                    brought += c * excess;
                }
                dropped += self.dropped_heat(month, seas[l], own[l]);
            }
            let deep = deep.map(|d| d - dropped);
            if returns {
                back = returned - coupled * t_d - deep.unwrap_or(0.0);
                if warm.is_some() {
                    back -= brought;
                }
            }
            let mut diagonal = Vec::with_capacity(solved);
            let mut rows = Vec::with_capacity(solved);
            for l in 0..m {
                share[l] = if held[l] { 0.0 } else { full_share[l] };
            }
            for (l, &i) in seas.iter().enumerate() {
                let c = balance.capacity_in(i, pieces[l]);
                let stored =
                    balance.storage_term(i, (start[l], before[l]), (pieces[l], values[l]), c);
                // The surface node holds the enthalpy less the column of air.
                let c_o = c - c_air;
                let exchange = areas[i] * gamma;
                let mut r = areas[i]
                    * ((stored - c_air * before[l]) / dt + absorbed[l] - a + b * ZERO_CELSIUS_K)
                    + couplings[l] * t_d;
                r += inflow[l];
                // The row's ocean heat, which goes to the ice's base with the
                // ice's thickness: a constant and entries.
                let mut ocean_r = inflow[l];
                let mut ocean_row: Vec<(usize, f64)> = Vec::new();
                if let Some(heat) = self.divergence_heat(Some(month), i) {
                    let h = heat - self.dropped_heat(month, i, own[l]);
                    r += h;
                    ocean_r += h;
                }
                if let (Some(excess), true) = (warm, iced[l]) {
                    let h = self.coupling_in(month, i, own[l]) * excess;
                    r += h;
                    ocean_r += h;
                }
                let mut diag = exchange;
                let mut row = Vec::with_capacity(first_edge[l + 1] - first_edge[l] + 1);
                for &(local, q) in &edges[first_edge[l]..first_edge[l + 1]] {
                    if q > 0.0 {
                        // The outflow at the sea's own water temperature.
                        if iced[l] {
                            r -= q * t_fz;
                            ocean_r -= q * t_fz;
                        } else {
                            diag += q;
                        }
                    } else if let Some(k) = local.filter(|_| q < 0.0) {
                        // The inflow from a frozen sea, at its water's.
                        if iced[k] {
                            r -= q * t_fz;
                            ocean_r -= q * t_fz;
                        } else {
                            row.push((k as u32, q));
                            ocean_row.push((k, q));
                        }
                    }
                }
                if returns {
                    r += share[l] * back;
                }
                // The lateral mixing's exchange, with the advection's masks.
                if !self.exchange.is_empty() {
                    for edge in first_edge[l]..first_edge[l + 1] {
                        let e = exchanged[edge];
                        if e == 0.0 {
                            continue;
                        }
                        if iced[l] {
                            r -= e * t_fz;
                            ocean_r -= e * t_fz;
                        } else {
                            diag += e;
                        }
                        if let Some(k) = edges[edge].0 {
                            if iced[k] {
                                r += e * t_fz;
                                ocean_r += e * t_fz;
                            } else {
                                // At most `MAX_CELLS` frozen nodes.
                                row.push((k as u32, -e));
                                ocean_row.push((k, -e));
                            }
                        }
                    }
                }
                // With the ice's thickness (ticket M4-70) a row under full ice
                // conducts through its ice and leaves the ocean's heat that
                // its base takes, and a held surface's row is `T_fz`.
                let conducting = ice.is_some() && iced[l] && !held[l];
                let mut mass = areas[i] * (c_o / dt + b) + couplings[l];
                if held[l] {
                    // Held at `T_fz`: nothing off the diagonal.
                    row.clear();
                    r = areas[i] * (b + gamma) * hold_k;
                } else {
                    if conducting {
                        // The conduction through the ice (WE15 eq. 8).
                        r += areas[i] * conductance[l] * t_fz - based[l];
                        mass += areas[i] * conductance[l];
                    }
                    row.push((air_of[l] as u32, -exchange));
                }
                base_constant[l] = ocean_r;
                base_rows[l] = ocean_row;
                row.sort_unstable_by_key(|e| e.0);
                if !self.exchange.is_empty() {
                    merge_columns(&mut row);
                }
                diagonal.push(if held[l] || conducting {
                    diag + mass
                } else {
                    diag + areas[i] * (c_o / dt + b) + couplings[l]
                });
                rows.push(row);
                rhs[l] = r;
            }
            diagonal.extend_from_slice(&air_diagonal);
            rows.extend(air_rows.iter().cloned());
            rhs[m..].copy_from_slice(&air_rhs);
            let matrix = SparseMatrix::from_rows(diagonal, &rows);
            let month_hierarchy =
                system.get_or_insert_with(|| Multigrid::with_fallbacks(matrix.clone(), hierarchy));
            let solve = two_layer_solve(
                (&matrix, month_hierarchy),
                (
                    returns && couplings.iter().any(|&x| x != 0.0),
                    &share,
                    &couplings,
                ),
                &rhs,
                &mut values[..solved],
            );
            // Kept at its start where no fallback converged (ticket M4-42).
            if !solve.converged() {
                break false;
            }
            // The residual of each held surface's row at `T_fz`, as the
            // whole sub-step's (ticket M4-70).
            if held.iter().any(|&h| h) {
                let mut own_return = 0.0;
                if returns {
                    for (c, t) in couplings.iter().zip(&values[..solved]) {
                        own_return += c * t;
                    }
                }
                for l in (0..m).filter(|&l| held[l]) {
                    let mut heat = base_constant[l];
                    for &(k, v) in &base_rows[l] {
                        heat -= v * values[k];
                    }
                    if returns {
                        heat += full_share[l] * (back + own_return);
                    }
                    melting[l] = areas[seas[l]] * held_flux(l, values[air_of[l]]) + heat - based[l];
                }
            }
            let next: Vec<Piece> = (0..m).map(|l| piece_of(l, values[l])).collect();
            let next_iced: Vec<bool> = (0..m).map(|l| iced_at(l, values[l])).collect();
            let next_own: Vec<Upwelled> = (0..m).map(|l| upwelled_of(l, values[l])).collect();
            let next_held: Vec<bool> = (0..m)
                .map(|l| {
                    thick[l]
                        && if held[l] {
                            melting[l] >= 0.0
                        } else {
                            values[l] >= hold_k
                        }
                })
                .collect();
            if next == pieces && next_iced == iced && next_own == own && next_held == held {
                break true;
            }
            if iterations >= ENTHALPY_ITERATIONS {
                break false;
            }
            pieces = next;
            iced = next_iced;
            own = next_own;
            held = next_held;
        };
        // The ice nodes (ticket M4-70), as the whole sub-step updates them.
        if let Some(ice) = ice {
            for l in 0..m {
                let x = ice_of[l];
                let area = areas[seas[l]];
                if held[l] {
                    values[x] =
                        before[x] - dt * (melting[l] + based[l]) / area / ice.mixed_j_m2_k();
                    values[l] = hold_k;
                } else if iced[l] {
                    let gained = conductance[l] * (t_fz - values[l]) - based[l] / area;
                    values[x] = before[x] + dt * gained / ice.mixed_j_m2_k();
                }
                let (surface, thick) = ice.consistent(values[l], values[x]);
                values[l] = surface;
                values[x] = thick;
            }
        }
        debug_assert!(
            values.iter().all(|t| t.is_finite()),
            "a temperature is not finite"
        );
        (iterations, settled)
    }
}

/// Sums the entries of the sorted row `row` that share a column, the
/// inflow of the advection and the mixing's exchange from the same frozen
/// sea, and drops those that sum to 0, as the prototype of ticket M4-54.
fn merge_columns(row: &mut Vec<(u32, f64)>) {
    let mut merged: Vec<(u32, f64)> = Vec::with_capacity(row.len());
    for &(column, value) in row.iter() {
        match merged.last_mut() {
            Some(last) if last.0 == column => last.1 += value,
            _ => merged.push((column, value)),
        }
    }
    merged.retain(|e| e.1 != 0.0);
    *row = merged;
}

/// The shares of the atmosphere's transport under the winter inversion that
/// the two layers' diffusion takes (the parent module's "The mixed layer";
/// ticket M4-37): the cells' shares `factors` of the single layer (none
/// where every share is 1) with those of the ocean cells `ocean` set to 1,
/// so that the harmonic mean of an edge is 1 between two ocean cells and
/// `2g/(1 + g)` between an ocean cell and land of share `g`; none where
/// every share is then 1. Over the sea the air–sea coupling `1/γ` already
/// separates the surface of the ice from the transport, over land the
/// share does, each counted once.
fn land_shares(factors: Option<Vec<f64>>, ocean: &[bool]) -> Option<Vec<f64>> {
    let mut shares = factors?;
    for (g, &sea) in shares.iter_mut().zip(ocean) {
        if sea {
            *g = 1.0;
        }
    }
    // Each share is at most 1 (`EnergyBalance::inversion_factors`).
    if shares.iter().all(|&g| g >= 1.0) {
        None
    } else {
        Some(shares)
    }
}

/// Solves `matrix` (preconditioned by `multigrid`) for `rhs` from and into
/// `values`, with the return of the upwelled heat inside BiCGSTAB as the
/// rank-one term `−s uᵀ` where `returns` ([`multigrid::bicgstab_rank_one`],
/// ticket M4-30), by BiCGSTAB alone otherwise.
fn two_layer_solve(
    (matrix, multigrid): (&SparseMatrix, &Multigrid),
    (returns, share, couplings): (bool, &[f64], &[f64]),
    rhs: &[f64],
    values: &mut [f64],
) -> Solve {
    multigrid::bicgstab_with_fallbacks(
        (matrix, multigrid),
        returns.then_some((share, couplings)),
        rhs,
        (SOLVER_TOLERANCE, [SOLVER_MAX_ITERATIONS; 3]),
        values,
    )
}

#[cfg(test)]
mod ice_tests;
#[cfg(test)]
mod tests;
