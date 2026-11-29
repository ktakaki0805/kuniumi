//! Tests of the multigrid (ticket M4-09): the aggregates, the prolongator
//! and the Galerkin products against their definitions computed here with
//! dense matrices; solutions of random M-matrices and of the grid's systems
//! against Gaussian elimination done here; the iterations against the size
//! of the grid and over the planet range of `D`; the symmetry of the
//! V-cycle; the exact and degenerate cases; and the panics. The unsmoothed
//! aggregation and its W-cycle (ticket M4-27): the prolongator and the
//! coarse operators against their definitions, the signs of the coarse
//! levels of a skew-dominated M-matrix, the W-cycle against its composition
//! done here, and solutions against Gaussian elimination. The rank-one
//! BiCGSTAB (ticket M4-30): solutions of random systems with a rank-one
//! term against Gaussian elimination and the Sherman–Morrison formula done
//! here, the plain BiCGSTAB without the term, and the panics.
#![allow(clippy::disallowed_methods)]

use std::sync::OnceLock;

use kuniumi_math::Rng;
use kuniumi_sphere::SphereGrid;

use super::*;
use crate::operators::Laplacian;
use kuniumi_sphere::coords;

/// The dense form of `m`.
fn dense_of(m: &SparseMatrix) -> Vec<Vec<f64>> {
    let n = m.len();
    let mut dense = vec![vec![0.0; n]; n];
    for (i, row) in dense.iter_mut().enumerate() {
        row[i] = m.diagonal()[i];
        let (columns, values) = m.row(i);
        for (&j, &v) in columns.iter().zip(values) {
            row[j as usize] = v;
        }
    }
    dense
}

/// The dense form of the rows `p` (`p.len()` rows of `p.width()` columns).
fn dense_rows(p: &Rows) -> Vec<Vec<f64>> {
    let mut dense = vec![vec![0.0; p.width()]; p.len()];
    for (i, row) in dense.iter_mut().enumerate() {
        let (columns, values) = p.row(i);
        for (&j, &v) in columns.iter().zip(values) {
            row[j as usize] = v;
        }
    }
    dense
}

/// Gaussian elimination with partial pivoting of the dense `a x = b`.
fn dense_solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Vec<f64> {
    let n = b.len();
    for col in 0..n {
        let pivot = (col..n)
            .max_by(|&p, &q| a[p][col].abs().total_cmp(&a[q][col].abs()))
            .expect("a row");
        a.swap(col, pivot);
        b.swap(col, pivot);
        for row in col + 1..n {
            let factor = a[row][col] / a[col][col];
            if factor == 0.0 {
                continue;
            }
            let (upper, lower) = a.split_at_mut(row);
            for (x, y) in lower[0][col..].iter_mut().zip(&upper[col][col..]) {
                *x -= factor * y;
            }
            b[row] -= factor * b[col];
        }
    }
    let mut x = vec![0.0; n];
    for row in (0..n).rev() {
        let mut s = b[row];
        for k in row + 1..n {
            s -= a[row][k] * x[k];
        }
        x[row] = s / a[row][row];
    }
    x
}

/// A random symmetric M-matrix of size `n`: a ring and about three random
/// neighbours per row with negative weights over two decades, and a
/// diagonal of the weights' sum plus a mass between `mass_lo` and
/// `mass_hi` times the row's typical weight.
fn random_spd(n: usize, mass_lo: f64, mass_hi: f64, rng: &mut Rng) -> SparseMatrix {
    let mut pairs: Vec<(usize, usize, f64)> = Vec::new();
    for i in 0..n {
        let mut columns = vec![(i + 1) % n];
        for _ in 0..2 {
            columns.push(rng.below(n as u64) as usize);
        }
        for j in columns {
            if j != i {
                pairs.push((
                    i.min(j),
                    i.max(j),
                    (10.0_f64).powf(rng.range_f64(-1.0, 1.0)),
                ));
            }
        }
    }
    let mut dense = vec![vec![0.0; n]; n];
    for &(i, j, w) in &pairs {
        dense[i][j] -= w;
        dense[j][i] -= w;
    }
    let mut diagonal = vec![0.0; n];
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        let mut sum = 0.0;
        for (j, &v) in dense[i].iter().enumerate() {
            if v != 0.0 {
                rows[i].push((j as u32, v));
                sum -= v;
            }
        }
        diagonal[i] = sum + rng.range_f64(mass_lo, mass_hi);
    }
    SparseMatrix::from_rows(diagonal, &rows)
}

/// `symmetric` plus a random upwind advection: on each edge one direction
/// carries a random flow `q ≥ 0` out of the cell, `+q` on its diagonal and
/// `−q` on the receiving row, so the result is a non-symmetric M-matrix
/// whose columns are dominant (as the sea surface's, ticket M4-05).
fn with_advection(symmetric: &SparseMatrix, strength: f64, rng: &mut Rng) -> SparseMatrix {
    let n = symmetric.len();
    let mut dense = dense_of(symmetric);
    for i in 0..n {
        let (columns, _) = symmetric.row(i);
        for &j in columns {
            let j = j as usize;
            if i < j {
                let q = strength * rng.next_f64();
                let (from, to) = if rng.below(2) == 0 { (i, j) } else { (j, i) };
                dense[from][from] += q;
                dense[to][from] -= q;
            }
        }
    }
    let mut diagonal = vec![0.0; n];
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        diagonal[i] = dense[i][i];
        let (columns, _) = symmetric.row(i);
        for &j in columns {
            rows[i].push((j, dense[i][j as usize]));
        }
    }
    SparseMatrix::from_rows(diagonal, &rows)
}

/// The year (s) of the Earth-like sub-step: a sidereal year.
const YEAR_S: f64 = 3.155_814_954e7;

/// The heat capacities of land and ocean (J m⁻² K⁻¹) and `B`
/// (W m⁻² K⁻¹), Earth's values of ticket M4-02.
const LAND_J_M2_K: f64 = 1.037e7;
const OCEAN_J_M2_K: f64 = 3.171e8;
const B_W_M2_K: f64 = 2.09;

/// Earth's `D` (W m⁻² K⁻¹) of ticket M4-02.
const D_EARTH: f64 = 0.583;

/// Whether the cell at `p` is land on the test planet: two continents.
fn land(p: kuniumi_math::Vec3) -> bool {
    p.x * p.y + 0.6 * p.z * p.x > 0.15
}

/// The masses `a_i (C_i/Δt + B)` of the energy balance's sub-step on
/// `grid`, with the land of [`land`].
fn substep_mass(grid: &SphereGrid) -> Vec<f64> {
    let dt = YEAR_S / 48.0;
    (0..grid.len() as u32)
        .map(|i| {
            let c = if land(grid.position(i)) {
                LAND_J_M2_K
            } else {
                OCEAN_J_M2_K
            };
            grid.area_sr(i) * (c / dt + B_W_M2_K)
        })
        .collect()
}

/// The energy balance's sub-step matrix on `grid` with the diffusion `d`.
fn substep_matrix(grid: &SphereGrid, d: f64) -> SparseMatrix {
    Laplacian::new(grid).matrix(&substep_mass(grid), d)
}

/// A right-hand side like the sub-step's: `a_i` times a smooth field of
/// a few thousand W/m² with a land–sea step.
fn substep_rhs(grid: &SphereGrid) -> Vec<f64> {
    (0..grid.len() as u32)
        .map(|i| {
            let p = grid.position(i);
            let t = 288.0 - 28.0 * (1.5 * p.z * p.z - 0.5) - if land(p) { 5.0 } else { 0.0 };
            grid.area_sr(i) * (500.0 * t + 100.0 * p.x)
        })
        .collect()
}

/// The grid of `cells` cells, built once per size.
fn grid(cells: u32) -> &'static SphereGrid {
    const SIZES: [u32; 5] = [1_000, 2_000, 2_500, 10_000, 40_000];
    static GRIDS: [OnceLock<SphereGrid>; 5] = [const { OnceLock::new() }; 5];
    let k = SIZES.iter().position(|&s| s == cells).expect("a test size");
    GRIDS[k].get_or_init(|| SphereGrid::fibonacci(cells, 1).expect("grid"))
}

/// The largest `|a_i − b_i|` and the largest `|b_i|`.
fn error(a: &[f64], b: &[f64]) -> (f64, f64) {
    let mut worst = 0.0_f64;
    let mut largest = 0.0_f64;
    for (x, y) in a.iter().zip(b) {
        worst = worst.max((x - y).abs());
        largest = largest.max(y.abs());
    }
    (worst, largest)
}

#[test]
fn laplacian_matrix_is_the_system_of_solve() {
    // `Laplacian::matrix(m, c)` is `M + c L`: its product with a random
    // vector equals `m_i u_i + c Σ_j w_ij (u_i − u_j)` computed here from
    // the weights, its diagonal is `m_i + c Σ_j w_ij` and it is symmetric
    // bit for bit.
    let g = grid(1_000);
    let lap = Laplacian::new(g);
    let mut rng = Rng::for_stream(1, "test/multigrid/matrix");
    let mass: Vec<f64> = (0..g.len()).map(|_| rng.range_f64(0.1, 1.0)).collect();
    let u: Vec<f64> = (0..g.len()).map(|_| rng.range_f64(-1.0, 1.0)).collect();
    let m = lap.matrix(&mass, 0.7);
    assert!(is_symmetric(&m));
    let mut y = vec![0.0; g.len()];
    m.apply(&u, &mut y);
    for i in 0..g.len() {
        let w = lap.weights(i as u32);
        let mut flux = 0.0;
        let mut sum = 0.0;
        for (k, &j) in g.neighbors(i as u32).iter().enumerate() {
            flux += w[k] * (u[i] - u[j as usize]);
            sum += w[k];
        }
        assert_eq!(m.diagonal()[i].to_bits(), (mass[i] + 0.7 * sum).to_bits());
        let expected = mass[i] * u[i] + 0.7 * flux;
        assert!((y[i] - expected).abs() <= 1e-14 * (1.0 + expected.abs()));
    }
}

/// Whether the entry of row `i` at column `j` of `m` is strong.
fn strong(m: &SparseMatrix, i: usize, j: usize) -> bool {
    let (columns, values) = m.row(i);
    let k = columns.binary_search(&(j as u32)).expect("a neighbour");
    let d = m.diagonal();
    values[k] * values[k] > STRENGTH_THRESHOLD * STRENGTH_THRESHOLD * d[i] * d[j]
}

#[test]
fn aggregates_cover_the_strongly_connected_cells() {
    // The Earth-like sub-step on 10,000 cells: diffusion dominates every
    // row, so every cell is in an aggregate, each aggregate is connected
    // by strong edges and has at least two cells, and there are between
    // n/15 and n/3 of them. With a coupling of 10⁻⁹ the masses dominate:
    // no cell has a strong neighbour and there is no aggregate.
    let g = grid(10_000);
    let m = substep_matrix(g, D_EARTH);
    let aggregates = aggregate(&m, STRENGTH_THRESHOLD);
    let n = m.len();
    assert!(
        aggregates.count > n / 15 && aggregates.count < n / 3,
        "{}",
        aggregates.count
    );
    let mut members = vec![Vec::new(); aggregates.count];
    for (i, &a) in aggregates.cell.iter().enumerate() {
        assert_ne!(a, NO_AGGREGATE, "cell {i} is in no aggregate");
        members[a as usize].push(i);
    }
    for (a, cells) in members.iter().enumerate() {
        assert!(cells.len() >= 2, "aggregate {a} has {} cells", cells.len());
        // Connected through strong edges inside the aggregate.
        let mut seen = vec![cells[0]];
        let mut k = 0;
        while k < seen.len() {
            let i = seen[k];
            for &j in m.row(i).0 {
                let j = j as usize;
                if aggregates.cell[j] == a as u32 && strong(&m, i, j) && !seen.contains(&j) {
                    seen.push(j);
                }
            }
            k += 1;
        }
        assert_eq!(seen.len(), cells.len(), "aggregate {a} is not connected");
    }
    let weak = substep_matrix(g, 1e-9);
    let none = aggregate(&weak, STRENGTH_THRESHOLD);
    assert_eq!(none.count, 0);
    assert!(none.cell.iter().all(|&a| a == NO_AGGREGATE));
}

#[test]
fn the_prolongator_is_the_smoothed_aggregation() {
    // For the graph Laplacian without mass (every entry strong, nothing
    // filtered) `L 1 = 0`, so the smoothed prolongator keeps the constant:
    // every row of P sums to 1 (to rounding). For the Earth-like sub-step
    // on 2,000 cells, where the ocean's mass makes some entries weak, P is
    // `(I − ω D_F⁻¹ A_F) P₀` computed here row by row: A_F keeps the strong
    // entries and adds the weak ones to the diagonal, D_F its diagonal,
    // `ω = 4/(3ρ)` with ρ the largest `Σ_j |a^F_ij| / a^F_ii`; its rows sum
    // to between 0 and 1.
    let g = grid(2_000);
    let lap = Laplacian::new(g);
    let zero = lap.matrix(&vec![0.0; g.len()], 1.0);
    let aggregates = aggregate(&zero, STRENGTH_THRESHOLD);
    let p = prolongator(&zero, STRENGTH_THRESHOLD, &aggregates);
    assert_eq!(p.len(), g.len());
    assert_eq!(p.width(), aggregates.count);
    for i in 0..p.len() {
        let sum: f64 = p.row(i).1.iter().sum();
        assert!((sum - 1.0).abs() <= 1e-14, "row {i} sums to {sum}");
    }
    let m = substep_matrix(g, D_EARTH);
    let n = m.len();
    let aggregates = aggregate(&m, STRENGTH_THRESHOLD);
    let p = prolongator(&m, STRENGTH_THRESHOLD, &aggregates);
    let d = m.diagonal();
    let mut weak_entries = 0;
    let mut filtered = vec![0.0; n];
    let mut rho = 0.0_f64;
    for i in 0..n {
        let (columns, values) = m.row(i);
        let (mut f, mut s) = (d[i], 0.0);
        for (&j, &v) in columns.iter().zip(values) {
            if strong(&m, i, j as usize) {
                s += v.abs();
            } else {
                f += v;
                weak_entries += 1;
            }
        }
        filtered[i] = f;
        rho = rho.max((f + s) / f);
    }
    assert!(weak_entries > 0, "the test needs weak entries");
    let omega = 4.0 / (3.0 * rho);
    for i in 0..n {
        let mut expected = vec![0.0; p.width()];
        if aggregates.cell[i] != NO_AGGREGATE {
            expected[aggregates.cell[i] as usize] += 1.0 - omega;
        }
        let (columns, values) = m.row(i);
        for (&j, &v) in columns.iter().zip(values) {
            let a = aggregates.cell[j as usize];
            if strong(&m, i, j as usize) && a != NO_AGGREGATE {
                expected[a as usize] -= omega * v / filtered[i];
            }
        }
        let mut got = vec![0.0; p.width()];
        let (columns, values) = p.row(i);
        for (&c, &v) in columns.iter().zip(values) {
            got[c as usize] = v;
        }
        for c in 0..p.width() {
            assert!(
                (got[c] - expected[c]).abs() <= 1e-14,
                "P[{i}][{c}] = {} against {}",
                got[c],
                expected[c]
            );
        }
        let sum: f64 = values.iter().sum();
        assert!((0.0..=1.0 + 1e-14).contains(&sum), "row {i} sums to {sum}");
    }
}

#[test]
fn coarse_operators_are_galerkin() {
    // Pᵀ A P against the dense product, for a random symmetric M-matrix
    // and for the same with advection (non-symmetric, the prolongator of
    // the symmetric one), within 10⁻¹⁴ of the largest entry; the
    // transpose of P is P's transpose exactly; the symmetric product is
    // symmetric to 10⁻¹⁴ of the largest entry (rounding).
    let mut rng = Rng::for_stream(2, "test/multigrid/galerkin");
    let s = random_spd(300, 0.01, 0.1, &mut rng);
    let a = with_advection(&s, 2.0, &mut rng);
    let aggregates = aggregate(&s, STRENGTH_THRESHOLD);
    let p = prolongator(&s, STRENGTH_THRESHOLD, &aggregates);
    let r = p.transpose();
    let dp = dense_rows(&p);
    let dr = dense_rows(&r);
    assert_eq!(r.len(), p.width());
    assert_eq!(r.width(), p.len());
    for (i, row) in dp.iter().enumerate() {
        for (c, &v) in row.iter().enumerate() {
            assert_eq!(v.to_bits(), dr[c][i].to_bits());
        }
    }
    for (matrix, symmetric) in [(&s, true), (&a, false)] {
        let coarse = galerkin(matrix, &p, &r);
        let da = dense_of(matrix);
        let nc = p.width();
        let n = matrix.len();
        let mut ap = vec![vec![0.0; nc]; n];
        for i in 0..n {
            for k in 0..n {
                if da[i][k] != 0.0 {
                    for c in 0..nc {
                        ap[i][c] += da[i][k] * dp[k][c];
                    }
                }
            }
        }
        let dc = dense_of(&coarse);
        let mut largest = 0.0_f64;
        let mut expected = vec![vec![0.0; nc]; nc];
        for c in 0..nc {
            for d in 0..nc {
                for i in 0..n {
                    expected[c][d] += dp[i][c] * ap[i][d];
                }
                largest = largest.max(expected[c][d].abs());
            }
        }
        for c in 0..nc {
            for d in 0..nc {
                assert!(
                    (dc[c][d] - expected[c][d]).abs() <= 1e-14 * largest,
                    "({c}, {d}): {} against {}",
                    dc[c][d],
                    expected[c][d]
                );
                if symmetric {
                    assert!((dc[c][d] - dc[d][c]).abs() <= 1e-14 * largest);
                }
            }
        }
    }
}

#[test]
fn solves_match_a_dense_solution() {
    // Random symmetric M-matrices of 5 to 900 rows (one level up to 400,
    // several above) and the Earth-like sub-step on 1,000 cells, by the
    // conjugate gradient method; the same with advection by BiCGSTAB, the
    // prolongators of the symmetric matrix. To a relative residual of
    // 10⁻¹³: within 10⁻⁹ of the largest value of the dense solution.
    let mut rng = Rng::for_stream(3, "test/multigrid/dense");
    let g = grid(1_000);
    let mut systems: Vec<SparseMatrix> = [5, 50, 400, 900]
        .iter()
        .map(|&n| random_spd(n, 0.001, 0.1, &mut rng))
        .collect();
    systems.push(substep_matrix(g, D_EARTH));
    for s in systems {
        let n = s.len();
        let b: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
        let mg = Multigrid::new(s.clone());
        let mut x = vec![0.0; n];
        let solve = conjugate_gradient(&s, &mg, &b, 1e-13, 1_000, &mut x);
        assert!(solve.converged(), "n = {n}: {solve:?}");
        let (worst, largest) = error(&x, &dense_solve(dense_of(&s), b.clone()));
        assert!(worst <= 1e-9 * largest, "n = {n}: {worst:e} of {largest:e}");

        let a = with_advection(&s, 1.0, &mut rng);
        let ma = Multigrid::with_prolongators_of(a.clone(), &mg);
        assert_eq!(ma.levels(), mg.levels());
        if let Some(level) = mg.levels.first() {
            // The coarse operator of the non-symmetric hierarchy is
            // `Pᵀ A P` of the non-symmetric matrix, not the symmetric one's.
            let coarse = ma.levels.get(1).map_or(&ma.coarsest, |l| &l.matrix);
            let expected = galerkin(&a, &level.prolongator, &level.restriction);
            assert_eq!(coarse, &expected, "n = {n}");
            assert!(!is_symmetric(coarse), "n = {n}");
        }
        let mut x = vec![0.0; n];
        let solve = bicgstab(&a, &ma, &b, 1e-13, 1_000, &mut x);
        assert!(solve.converged(), "n = {n}: {solve:?}");
        let (worst, largest) = error(&x, &dense_solve(dense_of(&a), b.clone()));
        assert!(
            worst <= 1e-9 * largest,
            "n = {n} with advection: {worst:e} of {largest:e}"
        );
    }
}

/// The iterations of the conjugate gradient method with the multigrid for
/// the matrix `m` and the right-hand side `b` to 10⁻¹⁰.
fn iterations(m: &SparseMatrix, b: &[f64]) -> u32 {
    let mg = Multigrid::new(m.clone());
    let mut x = vec![0.0; m.len()];
    let solve = conjugate_gradient(m, &mg, b, 1e-10, 1_000, &mut x);
    assert!(solve.converged(), "{solve:?}");
    solve.iterations
}

#[test]
fn iterations_do_not_grow_with_the_grid() {
    // The energy balance's sub-step with Earth's D on 2,500, 10,000 and
    // 40,000 cells: at most 20 iterations, within 3 of each other (the
    // Jacobi preconditioner needs about twice as many each time the cells
    // quadruple; ticket M4-02).
    let counts: Vec<u32> = [2_500, 10_000, 40_000]
        .iter()
        .map(|&cells| {
            let g = grid(cells);
            iterations(&substep_matrix(g, D_EARTH), &substep_rhs(g))
        })
        .collect();
    println!("iterations on 2,500, 10,000 and 40,000 cells: {counts:?}");
    assert!(counts.iter().all(|&c| c <= 20), "{counts:?}");
    let (lo, hi) = (counts.iter().min().unwrap(), counts.iter().max().unwrap());
    assert!(hi - lo <= 3, "{counts:?}");
}

#[test]
fn robust_over_the_planet_range() {
    // 10,000 cells: the sub-step with D from D⊕/91 (8 h, 0.1 bar) to
    // 990 D⊕ (240 h, 10 bar; ticket M4-02) and the warm start's
    // `B a + D L` within 30 iterations; the moisture's potential
    // `10⁻⁹ a + L` (ticket M4-06) within 40.
    let g = grid(10_000);
    let b = substep_rhs(g);
    let mut counts = Vec::new();
    for d in [D_EARTH / 91.0, D_EARTH, 990.0 * D_EARTH] {
        counts.push(iterations(&substep_matrix(g, d), &b));
    }
    let lap = Laplacian::new(g);
    let areas: Vec<f64> = (0..g.len() as u32).map(|i| g.area_sr(i)).collect();
    let warm: Vec<f64> = areas.iter().map(|a| a * B_W_M2_K).collect();
    counts.push(iterations(&lap.matrix(&warm, D_EARTH), &b));
    println!("iterations, D⊕/91, D⊕, 990 D⊕ and the warm start: {counts:?}");
    assert!(counts.iter().all(|&c| c <= 30), "{counts:?}");
    let potential: Vec<f64> = areas.iter().map(|a| 1e-9 * a).collect();
    // A divergence: zero mean up to rounding.
    let raw: Vec<f64> = (0..g.len() as u32)
        .map(|i| {
            let p = g.position(i);
            g.area_sr(i) * (1.5 * p.z * p.z - 0.5 + 0.3 * p.x * p.y)
        })
        .collect();
    let total: f64 = raw.iter().sum();
    let area: f64 = areas.iter().sum();
    let rhs: Vec<f64> = raw
        .iter()
        .zip(&areas)
        .map(|(r, a)| r - a * total / area)
        .collect();
    let count = iterations(&lap.matrix(&potential, 1.0), &rhs);
    println!("iterations of the potential: {count}");
    assert!(count <= 40, "{count}");
}

#[test]
fn a_hierarchy_serves_a_matrix_close_to_its_own() {
    // The sea surface solves twelve months with the hierarchy of the
    // annual-mean matrix (ticket M4-05): the Earth-like sub-step on 10,000
    // cells with its diagonal raised by up to 10 % at random, solved with
    // the hierarchy of the unchanged matrix, by the conjugate gradient
    // method and by BiCGSTAB, within 30 iterations to 10⁻¹⁰ (12 to 15 with
    // its own hierarchy, `iterations_do_not_grow_with_the_grid`) and within
    // 10⁻⁹ of the solution with its own hierarchy. Without levels (a
    // diagonal matrix of 2,000 rows) the sweeps of the matrix being solved
    // give its solution in one iteration (to rounding).
    let g = grid(10_000);
    let m = substep_matrix(g, D_EARTH);
    let mut rng = Rng::for_stream(13, "test/multigrid/close");
    let diagonal: Vec<f64> = m
        .diagonal()
        .iter()
        .map(|d| d * (1.0 + 0.1 * rng.next_f64()))
        .collect();
    let close = m.with_diagonal(diagonal);
    let b = substep_rhs(g);
    let own = Multigrid::new(close.clone());
    let mut exact = vec![0.0; g.len()];
    conjugate_gradient(&close, &own, &b, 1e-12, 100, &mut exact);
    let mg = Multigrid::new(m.clone());
    let mut x = vec![0.0; g.len()];
    let solve = conjugate_gradient(&close, &mg, &b, 1e-10, 100, &mut x);
    println!("conjugate gradient: {solve:?}");
    assert!(solve.converged() && solve.iterations <= 30, "{solve:?}");
    let (worst, largest) = error(&x, &exact);
    assert!(worst <= 1e-9 * largest, "{worst:e}");
    let ma = Multigrid::with_prolongators_of(m.clone(), &mg);
    let mut x = vec![0.0; g.len()];
    let solve = bicgstab(&close, &ma, &b, 1e-10, 100, &mut x);
    println!("BiCGSTAB: {solve:?}");
    assert!(solve.converged() && solve.iterations <= 30, "{solve:?}");
    let (worst, largest) = error(&x, &exact);
    assert!(worst <= 1e-9 * largest, "{worst:e}");

    let n = 2_000;
    let d = SparseMatrix::from_rows(vec![2.0; n], &vec![Vec::new(); n]);
    let md = Multigrid::new(d);
    assert_eq!(md.levels(), 1);
    let other = SparseMatrix::from_rows(
        (0..n).map(|i| 1.0 + i as f64).collect(),
        &vec![Vec::new(); n],
    );
    let mut x = vec![0.0; n];
    let solve = conjugate_gradient(&other, &md, &vec![1.0; n], 1e-12, 10, &mut x);
    assert_eq!(solve.iterations, 1, "{solve:?}");
    assert!(
        x.iter()
            .enumerate()
            .all(|(i, &v)| (v * (1.0 + i as f64) - 1.0).abs() <= 1e-14)
    );
}

#[test]
fn the_cycle_smooths_the_finest_level_with_the_matrix_being_solved() {
    // A hierarchy of several levels used for a matrix whose diagonal
    // differs (as the sea surface's months do): the cycle equals, bit for
    // bit, a forward sweep of that matrix from zero, its residual
    // restricted, the cycle of the hierarchy's coarser levels, the
    // correction prolonged and a backward sweep of that matrix, composed
    // here; and it differs from the cycle of the hierarchy's own matrix.
    let g = grid(10_000);
    let m = substep_matrix(g, D_EARTH);
    let mg = Multigrid::new(m.clone());
    assert!(mg.levels() >= 3, "{}", mg.levels());
    let mut rng = Rng::for_stream(14, "test/multigrid/finest");
    let diagonal: Vec<f64> = m
        .diagonal()
        .iter()
        .map(|d| d * (1.0 + 0.1 * rng.next_f64()))
        .collect();
    let close = m.with_diagonal(diagonal);
    let n = g.len();
    let r: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
    let mut work = mg.cycle_space();
    let mut z = vec![0.0; n];
    mg.cycle(&mut work, &close, &r, &mut z);
    // By hand.
    let level = &mg.levels[0];
    let mut x = vec![0.0; n];
    forward_sweep(&close, &r, &mut x);
    let mut residual = vec![0.0; n];
    residual_of(&close, &r, &x, &mut residual);
    let mut coarse_rhs = vec![0.0; level.restriction.len()];
    level.restriction.apply(&residual, &mut coarse_rhs);
    let below = Multigrid {
        levels: mg.levels[1..].to_vec(),
        coarsest: mg.coarsest.clone(),
        solver: mg.solver.clone(),
        shape: mg.shape,
    };
    let mut coarse = vec![0.0; coarse_rhs.len()];
    below.apply(&coarse_rhs, &mut coarse);
    level.prolongator.add_product(&coarse, &mut x);
    backward_sweep(&close, &r, &mut x);
    assert!(z.iter().zip(&x).all(|(a, b)| a.to_bits() == b.to_bits()));
    let mut own = vec![0.0; n];
    mg.apply(&r, &mut own);
    assert!(own.iter().zip(&z).any(|(a, b)| a.to_bits() != b.to_bits()));
}

#[test]
fn the_v_cycle_is_symmetric() {
    // For a symmetric matrix the V-cycle (a forward sweep, the coarse
    // correction, a backward sweep) is a symmetric operator B, as the
    // conjugate gradient method needs: x·By = y·Bx to 10⁻¹².
    let g = grid(10_000);
    let mg = Multigrid::new(substep_matrix(g, D_EARTH));
    assert!(mg.levels() >= 3, "{}", mg.levels());
    let mut rng = Rng::for_stream(4, "test/multigrid/symmetric");
    let n = g.len();
    for _ in 0..3 {
        let x: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
        let y: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
        let (mut bx, mut by) = (vec![0.0; n], vec![0.0; n]);
        mg.apply(&x, &mut bx);
        mg.apply(&y, &mut by);
        let xby: f64 = x.iter().zip(&by).map(|(a, b)| a * b).sum();
        let ybx: f64 = y.iter().zip(&bx).map(|(a, b)| a * b).sum();
        assert!(
            (xby - ybx).abs() <= 1e-12 * xby.abs().max(ybx.abs()),
            "{xby} against {ybx}"
        );
    }
}

#[test]
fn the_hierarchy_is_reported() {
    // The Earth-like sub-step on 10,000 cells: several levels, each at
    // most 80 % of the one before, the coarsest at most 400 cells, and an
    // operator complexity between 1 and 2.
    let g = grid(10_000);
    let mg = Multigrid::new(substep_matrix(g, D_EARTH));
    let sizes = mg.level_sizes();
    println!("levels {sizes:?}, complexity {}", mg.operator_complexity());
    assert_eq!(sizes.len(), mg.levels());
    assert_eq!(sizes[0], 10_000);
    assert_eq!(mg.len(), 10_000);
    assert!(!mg.is_empty());
    assert!(sizes.len() >= 3);
    for w in sizes.windows(2) {
        assert!((w[1] as f64) <= COARSENING_LIMIT * w[0] as f64, "{sizes:?}");
    }
    assert!(*sizes.last().unwrap() <= COARSEST_CELLS);
    let c = mg.operator_complexity();
    assert!(c > 1.0 && c < 2.0, "{c}");
}

// ---------------------------------------------------------------------------
// Unsmoothed aggregation and the W-cycle (ticket M4-27).

#[test]
fn the_unsmoothed_prolongator_is_the_aggregates() {
    // A random symmetric M-matrix of 2,000 rows: the first prolongator of
    // the unsmoothed hierarchy is 1 in the column of each cell's aggregate
    // (`aggregate` with `STRENGTH_THRESHOLD`, as the smoothed hierarchy's)
    // and empty for a cell without one, the restriction its transpose, and
    // the coarse operator `P₀ᵀ A P₀`, each entry `Σ_{i∈I} Σ_{j∈J} a_ij`
    // summed here, within 10⁻¹⁴ of the largest entry.
    let mut rng = Rng::for_stream(16, "test/multigrid/unsmoothed");
    let s = random_spd(2_000, 0.001, 0.1, &mut rng);
    let mg = Multigrid::unsmoothed(s.clone());
    assert!(mg.levels() >= 2, "{}", mg.levels());
    let aggregates = aggregate(&s, STRENGTH_THRESHOLD);
    let level = &mg.levels[0];
    assert_eq!(level.prolongator.len(), s.len());
    assert_eq!(level.prolongator.width(), aggregates.count);
    let mut without = 0;
    for (i, &a) in aggregates.cell.iter().enumerate() {
        let (columns, values) = level.prolongator.row(i);
        if a == NO_AGGREGATE {
            without += 1;
            assert!(columns.is_empty(), "row {i}");
        } else {
            assert_eq!(columns, &[a][..], "row {i}");
            assert_eq!(values, &[1.0][..], "row {i}");
        }
    }
    println!("{} aggregates, {without} cells without", aggregates.count);
    assert_eq!(level.restriction, level.prolongator.transpose());
    let nc = aggregates.count;
    let mut expected = vec![vec![0.0; nc]; nc];
    let mut largest = 0.0_f64;
    for i in 0..s.len() {
        let ai = aggregates.cell[i];
        if ai == NO_AGGREGATE {
            continue;
        }
        expected[ai as usize][ai as usize] += s.diagonal()[i];
        let (columns, values) = s.row(i);
        for (&j, &v) in columns.iter().zip(values) {
            let aj = aggregates.cell[j as usize];
            if aj != NO_AGGREGATE {
                expected[ai as usize][aj as usize] += v;
            }
        }
    }
    for row in &expected {
        for v in row {
            largest = largest.max(v.abs());
        }
    }
    let coarse = mg.levels.get(1).map_or(&mg.coarsest, |l| &l.matrix);
    let got = dense_of(coarse);
    for c in 0..nc {
        for d in 0..nc {
            assert!(
                (got[c][d] - expected[c][d]).abs() <= 1e-14 * largest,
                "({c}, {d}): {} against {}",
                got[c][d],
                expected[c][d]
            );
        }
    }
}

/// A non-symmetric M-matrix on `grid` assembled as the ocean's (ticket
/// M4-04), whose advection dominates its diffusion: the couplings
/// `c_ij = w_ij (1 + peclet · max(0, s_ij))`, with `w_ij` the Laplacian's
/// weights and `s_ij` the eastward component of the unit vector from cell
/// `i` towards cell `j` (an upwind flow towards the east, much stronger one
/// way than the other along each edge), `a_ij = −c_ij` and
/// `a_ii = Σ_j c_ij`: every row sums to zero (to rounding) but the first,
/// whose diagonal is doubled so that the matrix is non-singular.
fn skewed(grid: &SphereGrid, peclet: f64) -> SparseMatrix {
    let lap = Laplacian::new(grid);
    let n = grid.len();
    let mut diagonal = vec![0.0; n];
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        let p = grid.position(i as u32);
        let east = coords::east(p);
        let w = lap.weights(i as u32);
        let mut pairs: Vec<(u32, f64)> = Vec::new();
        for (k, &j) in grid.neighbors(i as u32).iter().enumerate() {
            let d = grid.position(j) - p;
            let s = d.dot(east) / d.length();
            let c = w[k] * (1.0 + peclet * s.max(0.0));
            diagonal[i] += c;
            pairs.push((j, -c));
        }
        pairs.sort_by_key(|e| e.0);
        rows[i] = pairs;
    }
    diagonal[0] *= 2.0;
    SparseMatrix::from_rows(diagonal, &rows)
}

#[test]
fn unsmoothed_coarse_levels_are_m_matrices() {
    // The skewed M-matrix of 10,000 cells (an advection 50 times its
    // diffusion along each edge), with the aggregates of its symmetric
    // part: on every level of the unsmoothed hierarchy, entries off the
    // diagonal ≤ 0 (sums of non-positive entries) and row sums ≥ 0 to
    // rounding (10⁻¹² of the diagonal), so each level is a weakly
    // diagonally dominant M-matrix whose Gauss–Seidel sweeps converge. The
    // smoothed prolongators of the same aggregates give coarse levels with
    // positive entries off the diagonal: the reason for the unsmoothed
    // hierarchy (ticket M4-27).
    let g = grid(10_000);
    let a = skewed(g, 50.0);
    let s = a.symmetric_part();
    let unsmoothed = Multigrid::with_prolongators_of(a.clone(), &Multigrid::unsmoothed(s.clone()));
    let smoothed = Multigrid::with_prolongators_of(a, &Multigrid::new(s));
    assert!(unsmoothed.levels() >= 3, "{}", unsmoothed.levels());
    let matrices = |mg: &Multigrid| -> Vec<SparseMatrix> {
        mg.levels
            .iter()
            .map(|l| l.matrix.clone())
            .chain(core::iter::once(mg.coarsest.clone()))
            .collect()
    };
    for (l, m) in matrices(&unsmoothed).iter().enumerate() {
        for i in 0..m.len() {
            let (_, values) = m.row(i);
            assert!(values.iter().all(|&v| v <= 0.0), "level {l}, row {i}");
            let sum: f64 = m.diagonal()[i] + values.iter().sum::<f64>();
            assert!(
                sum >= -1e-12 * m.diagonal()[i],
                "level {l}, row {i}: {sum:e}"
            );
        }
    }
    let positive: usize = matrices(&smoothed)[1..]
        .iter()
        .map(|m| {
            (0..m.len())
                .filter(|&i| m.row(i).1.iter().any(|&v| v > 0.0))
                .count()
        })
        .sum();
    println!("smoothed coarse rows with positive entries: {positive}");
    assert!(positive > 0);
}

/// The cycle of level `l` of `mg` for `b`, composed here: the forward
/// sweep from zero, the residual restricted, the next level's cycle (twice
/// for a W-cycle, the second for the coarse residual of the first and
/// added to it, unless the next level is the coarsest), the correction
/// prolonged and the backward sweep; the coarsest level solved by the
/// elimination of this module.
fn cycle_by_hand(mg: &Multigrid, l: usize, w: bool, b: &[f64]) -> Vec<f64> {
    let depth = mg.levels.len();
    if l == depth {
        return dense_solve(dense_of(&mg.coarsest), b.to_vec());
    }
    let level = &mg.levels[l];
    let a = &level.matrix;
    let mut x = vec![0.0; a.len()];
    forward_sweep(a, b, &mut x);
    let mut r = vec![0.0; a.len()];
    residual_of(a, b, &x, &mut r);
    let mut bc = vec![0.0; level.restriction.len()];
    level.restriction.apply(&r, &mut bc);
    let mut xc = cycle_by_hand(mg, l + 1, w, &bc);
    if w && l + 1 < depth {
        let mut rc = vec![0.0; bc.len()];
        residual_of(&mg.levels[l + 1].matrix, &bc, &xc, &mut rc);
        let second = cycle_by_hand(mg, l + 1, w, &rc);
        for (x, s) in xc.iter_mut().zip(&second) {
            *x += s;
        }
    }
    level.prolongator.add_product(&xc, &mut x);
    backward_sweep(a, b, &mut x);
    x
}

#[test]
fn the_w_cycle_visits_each_coarse_level_twice() {
    // The unsmoothed hierarchies of the Earth-like sub-step and of the
    // skewed M-matrix on 10,000 cells (three levels) and 40,000 cells (four
    // levels, so that a level below the first coarse one is cycled four
    // times): the cycle is the W-cycle composed here, within 10⁻¹² of the
    // largest value (the coarsest solves differ in rounding), and not the
    // V-cycle; for the symmetric sub-step it is a symmetric operator
    // (x·By = y·Bx to 10⁻¹²). With it the conjugate gradient method (the
    // sub-step) and BiCGSTAB (the skewed matrix) reach a true relative
    // residual `‖b − A x‖ / ‖b‖` of 10⁻¹⁰ (asked for 10⁻¹²). On 1,000 cells
    // (two levels: the next level is the coarsest, solved once) the W-cycle
    // is the V-cycle bit for bit.
    let mut rng = Rng::for_stream(17, "test/multigrid/w-cycle");
    for (cells, levels) in [(10_000, 3), (40_000, 4)] {
        for (a, symmetric) in [
            (substep_matrix(grid(cells), D_EARTH), true),
            (skewed(grid(cells), 50.0), false),
        ] {
            let mg = if symmetric {
                Multigrid::unsmoothed(a.clone())
            } else {
                Multigrid::with_prolongators_of(
                    a.clone(),
                    &Multigrid::unsmoothed(a.symmetric_part()),
                )
            };
            assert!(mg.levels() >= levels, "{:?}", mg.level_sizes());
            let n = a.len();
            let r: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
            let mut z = vec![0.0; n];
            mg.apply(&r, &mut z);
            let w = cycle_by_hand(&mg, 0, true, &r);
            let v = cycle_by_hand(&mg, 0, false, &r);
            let (worst, largest) = error(&z, &w);
            let (apart, _) = error(&z, &v);
            let mut x = vec![0.0; n];
            let solve = if symmetric {
                conjugate_gradient(&a, &mg, &r, 1e-12, 1_000, &mut x)
            } else {
                bicgstab(&a, &mg, &r, 1e-12, 1_000, &mut x)
            };
            let mut ax = vec![0.0; n];
            a.apply(&x, &mut ax);
            let rr: f64 = r.iter().zip(&ax).map(|(b, y)| (b - y) * (b - y)).sum();
            let bb: f64 = r.iter().map(|b| b * b).sum();
            let true_residual = (rr / bb).sqrt();
            println!(
                "{cells} cells, levels {:?}: W-cycle {worst:e}, from the V-cycle {apart:e}, of \
                 {largest:e}; {solve:?}, true residual {true_residual:e}",
                mg.level_sizes()
            );
            assert!(worst <= 1e-12 * largest, "{worst:e} of {largest:e}");
            assert!(apart > 1e-6 * largest, "{apart:e} of {largest:e}");
            assert!(solve.converged(), "{solve:?}");
            assert!(true_residual <= 1e-10, "{true_residual:e}");
            if symmetric {
                let y: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
                let mut by = vec![0.0; n];
                mg.apply(&y, &mut by);
                let rby: f64 = r.iter().zip(&by).map(|(a, b)| a * b).sum();
                let ybr: f64 = y.iter().zip(&z).map(|(a, b)| a * b).sum();
                assert!(
                    (rby - ybr).abs() <= 1e-12 * rby.abs().max(ybr.abs()),
                    "{rby} against {ybr}"
                );
            }
        }
    }
    let g = grid(1_000);
    let two = Multigrid::unsmoothed(substep_matrix(g, D_EARTH));
    assert_eq!(two.levels(), 2);
    let v = Multigrid {
        shape: Shape::V,
        ..two.clone()
    };
    let r = substep_rhs(g);
    let (mut zw, mut zv) = (vec![0.0; g.len()], vec![0.0; g.len()]);
    two.apply(&r, &mut zw);
    v.apply(&r, &mut zv);
    assert!(zw.iter().zip(&zv).all(|(a, b)| a.to_bits() == b.to_bits()));
}

#[test]
fn unsmoothed_solves_match_a_dense_solution() {
    // As `solves_match_a_dense_solution` with the unsmoothed hierarchy:
    // random symmetric M-matrices of 5 to 2,000 rows and the Earth-like
    // sub-step on 1,000 cells by the conjugate gradient method, the same
    // with advection by BiCGSTAB (the prolongators of the symmetric
    // matrix, and its W-cycle); to 10⁻¹³, within 10⁻⁹ of the largest value
    // of the dense solution.
    let mut rng = Rng::for_stream(18, "test/multigrid/unsmoothed-dense");
    let g = grid(1_000);
    let mut systems: Vec<SparseMatrix> = [5, 400, 900, 2_000]
        .iter()
        .map(|&n| random_spd(n, 0.001, 0.1, &mut rng))
        .collect();
    systems.push(substep_matrix(g, D_EARTH));
    for s in systems {
        let n = s.len();
        let b: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
        let mg = Multigrid::unsmoothed(s.clone());
        let mut x = vec![0.0; n];
        let solve = conjugate_gradient(&s, &mg, &b, 1e-13, 1_000, &mut x);
        assert!(solve.converged(), "n = {n}: {solve:?}");
        let (worst, largest) = error(&x, &dense_solve(dense_of(&s), b.clone()));
        assert!(worst <= 1e-9 * largest, "n = {n}: {worst:e} of {largest:e}");

        let a = with_advection(&s, 1.0, &mut rng);
        let ma = Multigrid::with_prolongators_of(a.clone(), &mg);
        assert_eq!(ma.shape, Shape::W);
        let mut x = vec![0.0; n];
        let solve = bicgstab(&a, &ma, &b, 1e-13, 1_000, &mut x);
        assert!(solve.converged(), "n = {n}: {solve:?}");
        let (worst, largest) = error(&x, &dense_solve(dense_of(&a), b.clone()));
        assert!(
            worst <= 1e-9 * largest,
            "n = {n} with advection: {worst:e} of {largest:e}"
        );
    }
}

#[test]
fn the_unsmoothed_hierarchy_is_reported() {
    // The Earth-like sub-step on 10,000 cells: the first coarse level has
    // the smoothed hierarchy's size (the same aggregates), each level at
    // most 80 % of the one before, the coarsest at most 400 cells, and an
    // operator complexity between 1 and the smoothed hierarchy's (the
    // tentative prolongator widens no coarse row).
    let m = substep_matrix(grid(10_000), D_EARTH);
    let mg = Multigrid::unsmoothed(m.clone());
    let smoothed = Multigrid::new(m);
    let sizes = mg.level_sizes();
    let c = mg.operator_complexity();
    println!(
        "levels {sizes:?}, complexity {c} (smoothed {:?}, {})",
        smoothed.level_sizes(),
        smoothed.operator_complexity()
    );
    assert_eq!(sizes[0], 10_000);
    assert!(sizes.len() >= 3);
    assert_eq!(sizes[1], smoothed.level_sizes()[1]);
    for w in sizes.windows(2) {
        assert!((w[1] as f64) <= COARSENING_LIMIT * w[0] as f64, "{sizes:?}");
    }
    assert!(*sizes.last().unwrap() <= COARSEST_CELLS);
    assert!(c > 1.0 && c < smoothed.operator_complexity(), "{c}");
}

#[test]
fn small_systems_are_solved_by_the_coarsest_level() {
    // 300 rows: no coarsening, the dense factorisation solves the system,
    // so one iteration reaches the tolerance; the solution matches the
    // dense one to 10⁻¹².
    let mut rng = Rng::for_stream(5, "test/multigrid/small");
    let s = random_spd(300, 0.001, 0.1, &mut rng);
    let mg = Multigrid::new(s.clone());
    assert_eq!(mg.levels(), 1);
    let b: Vec<f64> = (0..300).map(|_| rng.range_f64(-1.0, 1.0)).collect();
    let mut x = vec![0.0; 300];
    let solve = conjugate_gradient(&s, &mg, &b, 1e-12, 100, &mut x);
    assert_eq!(solve.iterations, 1, "{solve:?}");
    let (worst, largest) = error(&x, &dense_solve(dense_of(&s), b));
    assert!(worst <= 1e-12 * largest, "{worst:e}");
}

#[test]
fn a_level_that_cannot_coarsen_is_smoothed() {
    // A coupling of 10⁻⁹ on 2,000 cells: no strong connection, so no
    // aggregate; the only level is smoothed by Gauss–Seidel sweeps, which
    // solve the nearly diagonal system within two iterations.
    let g = grid(2_000);
    let m = substep_matrix(g, 1e-9);
    let mg = Multigrid::new(m.clone());
    assert_eq!(mg.levels(), 1);
    let b = substep_rhs(g);
    let mut x = vec![0.0; g.len()];
    let solve = conjugate_gradient(&m, &mg, &b, 1e-12, 100, &mut x);
    assert!(solve.converged() && solve.iterations <= 2, "{solve:?}");
}

#[test]
fn repeatable_bit_for_bit() {
    // Two hierarchies of the same matrix, two solves: the same bits.
    let g = grid(2_500);
    let b = substep_rhs(g);
    let run = || {
        let m = substep_matrix(g, D_EARTH);
        let mg = Multigrid::new(m.clone());
        let mut x = vec![0.0; g.len()];
        let solve = conjugate_gradient(&m, &mg, &b, 1e-10, 100, &mut x);
        (x, solve.iterations, solve.relative_residual)
    };
    let (x, i, r) = run();
    let (y, j, s) = run();
    assert_eq!(i, j);
    assert_eq!(r.to_bits(), s.to_bits());
    assert!(x.iter().zip(&y).all(|(a, b)| a.to_bits() == b.to_bits()));
}

#[test]
fn the_stops() {
    // A zero right-hand side gives zero at once; a start that solves a
    // diagonal system exactly is returned unchanged; an iteration limit of
    // 2 stops a hard system unconverged after 2 iterations; for both
    // solvers. (BiCGSTAB's breakdowns and restarts are those of
    // `sparse::bicgstab`, the same code, tested there.)
    let g = grid(2_500);
    let m = substep_matrix(g, 990.0 * D_EARTH);
    let mg = Multigrid::new(m.clone());
    let n = g.len();
    let mut x = vec![1.0; n];
    let solve = conjugate_gradient(&m, &mg, &vec![0.0; n], 1e-10, 100, &mut x);
    assert!(solve.converged() && solve.iterations == 0);
    assert!(x.iter().all(|&v| v == 0.0));
    let mut x = vec![0.0; n];
    let solve = conjugate_gradient(&m, &mg, &substep_rhs(g), 1e-14, 2, &mut x);
    assert!(!solve.converged() && solve.iterations == 2, "{solve:?}");
    let ma = Multigrid::with_prolongators_of(m.clone(), &mg);
    let mut x = vec![0.0; n];
    let solve = bicgstab(&m, &ma, &substep_rhs(g), 1e-14, 2, &mut x);
    assert!(!solve.converged() && solve.iterations == 2, "{solve:?}");
    let mut x = vec![1.0; n];
    let solve = bicgstab(&m, &ma, &vec![0.0; n], 1e-10, 100, &mut x);
    assert!(solve.converged() && solve.iterations == 0);
    assert!(x.iter().all(|&v| v == 0.0));
    let d = SparseMatrix::from_rows(vec![2.0, 4.0, 8.0], &[vec![], vec![], vec![]]);
    let md = Multigrid::new(d.clone());
    let mut x = vec![0.5, 0.25, 0.125];
    let solve = conjugate_gradient(&d, &md, &[1.0, 1.0, 1.0], 1e-12, 100, &mut x);
    assert_eq!(solve.iterations, 0);
    assert_eq!(x, vec![0.5, 0.25, 0.125]);
    let solve = bicgstab(&d, &md, &[1.0, 1.0, 1.0], 1e-12, 100, &mut x);
    assert_eq!(solve.iterations, 0);
    assert_eq!(x, vec![0.5, 0.25, 0.125]);
}

/// A system with a rank-one term like the sea surface's under ice (ticket
/// M4-30): `A` a random symmetric M-matrix of `n` rows with a random
/// advection (`with_advection`) and the couplings `u` on its diagonal, `s`
/// a share over about half of the rows summing to 1, `u` non-negative on
/// about a tenth, up to a typical mass; with the hierarchy of `A` on the
/// prolongators of its symmetric part. The columns of `A − s uᵀ` sum to the
/// masses, as the sea surface's (the upwelled heat returned).
fn rank_one_system(n: usize, rng: &mut Rng) -> (SparseMatrix, Multigrid, Vec<f64>, Vec<f64>) {
    let symmetric = random_spd(n, 0.001, 0.1, rng);
    let advected = with_advection(&symmetric, 1.0, rng);
    let u: Vec<f64> = (0..n)
        .map(|_| {
            if rng.below(10) == 0 {
                rng.range_f64(0.0, 0.1)
            } else {
                0.0
            }
        })
        .collect();
    let base = advected.diagonal();
    let a = advected.with_diagonal((0..n).map(|i| base[i] + u[i]).collect());
    let mut share: Vec<f64> = (0..n)
        .map(|_| {
            if rng.below(2) == 0 {
                rng.range_f64(0.5, 1.5)
            } else {
                0.0
            }
        })
        .collect();
    let total: f64 = share.iter().sum();
    for x in &mut share {
        *x /= total;
    }
    let mg = Multigrid::with_prolongators_of(a.clone(), &Multigrid::new(symmetric));
    (a, mg, share, u)
}

#[test]
fn bicgstab_rank_one_matches_a_dense_solution() {
    // Systems of 50 rows (one level, its cycle the exact inverse of `A`)
    // and 900 (several levels), to a relative residual of 10⁻¹³: within
    // 10⁻⁹ of the largest value of the dense solution of `A − s uᵀ` by
    // Gaussian elimination and of the Sherman–Morrison formula
    // `x = y + z (u·y) / (1 − u·z)` with `y = A⁻¹ b`, `z = A⁻¹ s` (dense).
    let mut rng = Rng::for_stream(16, "test/multigrid/rank_one");
    for n in [50, 900] {
        let (a, mg, share, u) = rank_one_system(n, &mut rng);
        assert!(u.iter().any(|&x| x > 0.0), "n = {n}");
        let b: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
        let mut x = vec![0.0; n];
        let solve = bicgstab_rank_one(&a, &mg, (&share, &u), &b, 1e-13, 1_000, &mut x);
        assert!(solve.converged(), "n = {n}: {solve:?}");
        let mut dense = dense_of(&a);
        for (i, row) in dense.iter_mut().enumerate() {
            for (j, v) in row.iter_mut().enumerate() {
                *v -= share[i] * u[j];
            }
        }
        let (worst, largest) = error(&x, &dense_solve(dense, b.clone()));
        assert!(worst <= 1e-9 * largest, "n = {n}: {worst:e} of {largest:e}");
        let y = dense_solve(dense_of(&a), b.clone());
        let z = dense_solve(dense_of(&a), share.clone());
        let uy: f64 = u.iter().zip(&y).map(|(p, q)| p * q).sum();
        let uz: f64 = u.iter().zip(&z).map(|(p, q)| p * q).sum();
        let formula: Vec<f64> = y
            .iter()
            .zip(&z)
            .map(|(p, q)| p + q * uy / (1.0 - uz))
            .collect();
        let (worst, largest) = error(&x, &formula);
        println!(
            "n = {n}: {} iterations, u·z = {uz:.4}, within {worst:.1e} of Sherman–Morrison",
            solve.iterations
        );
        assert!(worst <= 1e-9 * largest, "n = {n}: {worst:e} of {largest:e}");
    }
}

#[test]
fn bicgstab_rank_one_without_its_term_is_bicgstab() {
    // With `s` = 0 every product is `A x − 0`, the matrix's own: the
    // iterates of `bicgstab`, bit for bit.
    let mut rng = Rng::for_stream(17, "test/multigrid/rank_one/none");
    let (a, mg, share, u) = rank_one_system(900, &mut rng);
    let n = a.len();
    let none = vec![0.0; share.len()];
    let b: Vec<f64> = (0..n).map(|_| rng.range_f64(-1.0, 1.0)).collect();
    let (mut x, mut y) = (vec![0.0; n], vec![0.0; n]);
    let with = bicgstab_rank_one(&a, &mg, (&none, &u), &b, 1e-10, 1_000, &mut x);
    let plain = bicgstab(&a, &mg, &b, 1e-10, 1_000, &mut y);
    assert_eq!(with, plain);
    assert!(x.iter().zip(&y).all(|(p, q)| p.to_bits() == q.to_bits()));
}

#[test]
#[should_panic(expected = "one value of s and of u per row")]
fn bicgstab_rank_one_needs_one_share_per_row() {
    let mut rng = Rng::for_stream(18, "test/multigrid/rank_one/sizes");
    let (a, mg, share, u) = rank_one_system(20, &mut rng);
    bicgstab_rank_one(
        &a,
        &mg,
        (&share[1..], &u),
        &[1.0; 20],
        1e-10,
        100,
        &mut [0.0; 20],
    );
}

#[test]
#[should_panic(expected = "finite rank-one term")]
fn bicgstab_rank_one_needs_a_finite_term() {
    let mut rng = Rng::for_stream(19, "test/multigrid/rank_one/finite");
    let (a, mg, share, mut u) = rank_one_system(20, &mut rng);
    u[4] = f64::INFINITY;
    bicgstab_rank_one(
        &a,
        &mg,
        (&share, &u),
        &[1.0; 20],
        1e-10,
        100,
        &mut [0.0; 20],
    );
}

#[test]
#[should_panic(expected = "symmetric")]
fn new_needs_a_symmetric_matrix() {
    let m = SparseMatrix::from_rows(vec![2.0, 2.0], &[vec![(1, -1.0)], vec![(0, -0.5)]]);
    Multigrid::new(m);
}

#[test]
#[should_panic(expected = "Multigrid::unsmoothed needs a symmetric matrix")]
fn unsmoothed_needs_a_symmetric_matrix() {
    let m = SparseMatrix::from_rows(vec![2.0, 2.0], &[vec![(1, -1.0)], vec![(0, -0.5)]]);
    Multigrid::unsmoothed(m);
}

#[test]
#[should_panic(expected = "positive diagonal")]
fn new_needs_a_positive_diagonal() {
    let m = SparseMatrix::from_rows(vec![2.0, 0.0], &[vec![(1, -1.0)], vec![(0, -1.0)]]);
    Multigrid::new(m);
}

#[test]
#[should_panic(expected = "the size of the symmetric hierarchy")]
fn with_prolongators_of_needs_the_same_size() {
    let mut rng = Rng::for_stream(6, "test/multigrid/sizes");
    let mg = Multigrid::new(random_spd(20, 0.1, 1.0, &mut rng));
    Multigrid::with_prolongators_of(random_spd(21, 0.1, 1.0, &mut rng), &mg);
}

#[test]
#[should_panic(expected = "one right-hand side per row")]
fn conjugate_gradient_needs_one_rhs_per_row() {
    let mut rng = Rng::for_stream(7, "test/multigrid/rhs");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(m.clone());
    conjugate_gradient(&m, &mg, &[1.0; 19], 1e-10, 100, &mut [0.0; 20]);
}

#[test]
#[should_panic(expected = "the multigrid of a matrix of its size")]
fn conjugate_gradient_needs_the_hierarchy_of_its_size() {
    let mut rng = Rng::for_stream(8, "test/multigrid/hierarchy");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(random_spd(21, 0.1, 1.0, &mut rng));
    conjugate_gradient(&m, &mg, &[1.0; 20], 1e-10, 100, &mut [0.0; 20]);
}

#[test]
#[should_panic(expected = "finite right-hand side")]
fn conjugate_gradient_needs_a_finite_rhs() {
    let mut rng = Rng::for_stream(9, "test/multigrid/finite");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(m.clone());
    let mut b = vec![1.0; 20];
    b[3] = f64::NAN;
    conjugate_gradient(&m, &mg, &b, 1e-10, 100, &mut [0.0; 20]);
}

#[test]
#[should_panic(expected = "tolerance in (0, 1)")]
fn conjugate_gradient_needs_a_tolerance_below_one() {
    let mut rng = Rng::for_stream(10, "test/multigrid/tolerance");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(m.clone());
    conjugate_gradient(&m, &mg, &[1.0; 20], 1.0, 100, &mut [0.0; 20]);
}

#[test]
#[should_panic(expected = "finite positive diagonal")]
fn conjugate_gradient_needs_a_positive_diagonal() {
    let mut rng = Rng::for_stream(15, "test/multigrid/diagonal");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(m.clone());
    let mut diagonal = m.diagonal().to_vec();
    diagonal[5] = 0.0;
    conjugate_gradient(
        &m.with_diagonal(diagonal),
        &mg,
        &[1.0; 20],
        1e-10,
        100,
        &mut [0.0; 20],
    );
}

#[test]
#[should_panic(expected = "one value per row")]
fn bicgstab_needs_one_value_per_row() {
    let mut rng = Rng::for_stream(11, "test/multigrid/values");
    let m = random_spd(20, 0.1, 1.0, &mut rng);
    let mg = Multigrid::new(m.clone());
    bicgstab(&m, &mg, &[1.0; 20], 1e-10, 100, &mut [0.0; 19]);
}

#[test]
#[should_panic(expected = "one value per row")]
fn apply_needs_one_value_per_row() {
    let mut rng = Rng::for_stream(12, "test/multigrid/apply");
    let mg = Multigrid::new(random_spd(20, 0.1, 1.0, &mut rng));
    mg.apply(&[1.0; 20], &mut [0.0; 21]);
}

// ---------------------------------------------------------------------------
// The fallbacks (ticket M4-42).

/// The symmetric sub-step matrix of the fallbacks' tests on the grid of
/// 1,000 cells, `a_i m + L` (a mass of 10 times the cell's area in
/// steradians and the Laplacian's weights), and a non-symmetric M-matrix on
/// its pattern whose rows sum to the same masses: each entry off the
/// diagonal `−r`, `r` uniform in `[0, 100)` times 1 or 0.01 at random, so
/// that one direction of most edges carries a hundred times the other, as
/// the advection of the hot water worlds dominates their storage (ticket
/// M4-40), and the diagonal `Σ r + a_i m`. With the prolongators of the
/// smoothed aggregation of the symmetric matrix the coarse levels of such a
/// matrix may lose their positive diagonal (`Pᵀ A P` sees only the
/// symmetric part of `A`, which need not be positive definite), at seed 4
/// on its first coarse level; with those of the unsmoothed aggregation they
/// keep it (each coarse entry a sum of fine ones, every row summing to its
/// mass).
fn dominated_system(seed: u64) -> (SparseMatrix, SparseMatrix) {
    let g = grid(1_000);
    let n = g.len();
    let mass: Vec<f64> = (0..n as u32).map(|i| 10.0 * g.area_sr(i)).collect();
    let symmetric = Laplacian::new(g).matrix(&mass, 1.0);
    let mut rng = Rng::for_stream(seed, "test/multigrid/fallbacks");
    let mut diagonal = vec![0.0; n];
    let mut rows = vec![Vec::new(); n];
    for i in 0..n {
        let (columns, _) = symmetric.row(i);
        let mut sum = 0.0;
        for &j in columns {
            let scale = if rng.below(2) == 0 { 1.0 } else { 0.01 };
            let r = scale * 100.0 * rng.next_f64();
            rows[i].push((j, -r));
            sum += r;
        }
        diagonal[i] = sum + mass[i];
    }
    (symmetric, SparseMatrix::from_rows(diagonal, &rows))
}

/// The matrices of every level of `mg`, from the finest.
fn level_matrices(mg: &Multigrid) -> Vec<SparseMatrix> {
    mg.levels
        .iter()
        .map(|l| l.matrix.clone())
        .chain(core::iter::once(mg.coarsest.clone()))
        .collect()
}

#[test]
fn try_with_prolongators_of_returns_the_level_that_cannot_be_cycled() {
    // Seed 4 of `dominated_system`: the first coarse level of the smoothed
    // prolongators has a negative diagonal entry, which
    // `try_with_prolongators_of` returns: the entry `(Pᵀ A P)_rr` computed
    // here with dense matrices from the hierarchy's prolongator.
    let (symmetric, a) = dominated_system(4);
    let mg = Multigrid::new(symmetric);
    let failure = Multigrid::try_with_prolongators_of(a.clone(), &mg).expect_err("a failure");
    let CoarseFailure::Diagonal { level, row, value } = failure else {
        panic!("a diagonal entry, got {failure:?}");
    };
    println!("level {level}, row {row}: {value}");
    assert_eq!(level, 1);
    assert!(value < 0.0, "{value}");
    let p = dense_rows(&mg.levels[0].prolongator);
    let dense = dense_of(&a);
    let mut entry = 0.0;
    for (i, a_i) in dense.iter().enumerate() {
        for (j, &a_ij) in a_i.iter().enumerate() {
            entry += p[i][row] * a_ij * p[j][row];
        }
    }
    assert!(
        (entry - value).abs() <= 1e-9 * value.abs(),
        "{entry} against {value}"
    );
    // Every other seed of the ten tried that fails fails the same way.
    let failing: Vec<u64> = (0..10)
        .filter(|&s| {
            let (sym, m) = dominated_system(s);
            Multigrid::try_with_prolongators_of(m, &Multigrid::new(sym)).is_err()
        })
        .collect();
    println!("seeds 0 to 9 that fail: {failing:?}");
    assert!(failing.contains(&4) && failing.len() < 10);
}

#[test]
#[should_panic(expected = "a coarse level of the multigrid needs a finite positive diagonal")]
fn with_prolongators_of_still_panics_on_such_a_level() {
    let (symmetric, a) = dominated_system(4);
    Multigrid::with_prolongators_of(a, &Multigrid::new(symmetric));
}

#[test]
fn with_fallbacks_keeps_a_hierarchy_that_can_be_cycled() {
    // Where every coarse level can be cycled the hierarchy is that of
    // `with_prolongators_of`, bit for bit: the sea surface's worlds do not
    // change (ticket M4-42).
    let (symmetric, a) = dominated_system(0);
    let mg = Multigrid::new(symmetric);
    assert_eq!(
        Multigrid::with_fallbacks(a.clone(), &mg),
        Multigrid::with_prolongators_of(a, &mg)
    );
    let g = grid(2_500);
    let m = substep_matrix(g, 990.0 * D_EARTH);
    let mut rng = Rng::for_stream(9, "test/multigrid/fallbacks/keep");
    let advected = with_advection(&m, 1e3, &mut rng);
    let mg = Multigrid::new(m);
    assert_eq!(
        Multigrid::with_fallbacks(advected.clone(), &mg),
        Multigrid::with_prolongators_of(advected, &mg)
    );
}

#[test]
fn with_fallbacks_takes_the_unsmoothed_aggregation() {
    // Seed 4: the hierarchy with the prolongators of the unsmoothed
    // aggregation of the symmetric matrix, bit for bit, a W-cycle whose
    // coarse levels have positive diagonals and rows that sum to at least
    // zero (to rounding), and which preconditions BiCGSTAB to the dense
    // solution.
    let (symmetric, a) = dominated_system(4);
    let mg = Multigrid::new(symmetric.clone());
    let fallback = Multigrid::with_fallbacks(a.clone(), &mg);
    let unsmoothed = Multigrid::with_prolongators_of(a.clone(), &Multigrid::unsmoothed(symmetric));
    assert_eq!(fallback, unsmoothed);
    assert_eq!(fallback.shape, Shape::W);
    assert!(fallback.levels() >= 2, "{}", fallback.levels());
    for (l, m) in level_matrices(&fallback).iter().enumerate() {
        for i in 0..m.len() {
            let d = m.diagonal()[i];
            assert!(d > 0.0, "level {l}, row {i}: {d}");
            let sum = d + m.row(i).1.iter().sum::<f64>();
            assert!(sum >= -1e-12 * d, "level {l}, row {i}: {sum:e}");
        }
    }
    let n = a.len();
    let b: Vec<f64> = (0..n).map(|i| 1.0 + (i % 7) as f64).collect();
    let mut x = vec![0.0; n];
    let solve = bicgstab(&a, &fallback, &b, 1e-12, 1_000, &mut x);
    println!("{solve:?}");
    assert!(solve.converged());
    let exact = dense_solve(dense_of(&a), b);
    let (worst, largest) = error(&x, &exact);
    assert!(worst <= 1e-9 * largest, "{worst:e} of {largest:e}");
}

#[test]
fn the_unsmoothed_coarse_levels_of_such_matrices_keep_a_positive_diagonal() {
    // Seeds 0 to 9 of `dominated_system`: with the prolongators of the
    // unsmoothed aggregation every coarse level has a positive diagonal and
    // rows that sum to at least zero (to rounding), each coarse entry a sum
    // of fine ones and every fine row summing to its mass.
    for seed in 0..10 {
        let (symmetric, a) = dominated_system(seed);
        let unsmoothed = Multigrid::try_with_prolongators_of(a, &Multigrid::unsmoothed(symmetric))
            .expect("the unsmoothed levels can be cycled");
        assert!(unsmoothed.levels() >= 2);
        for (l, m) in level_matrices(&unsmoothed).iter().enumerate().skip(1) {
            for i in 0..m.len() {
                let d = m.diagonal()[i];
                assert!(d > 0.0, "seed {seed}, level {l}, row {i}: {d}");
                let sum = d + m.row(i).1.iter().sum::<f64>();
                assert!(
                    sum >= -1e-12 * d,
                    "seed {seed}, level {l}, row {i}: {sum:e}"
                );
            }
        }
    }
}

/// A singular matrix of three rows with a positive diagonal, the Laplacian
/// of a ring (`L 1 = 0`), whose elimination meets an exact zero pivot, and
/// a symmetric positive definite matrix of its size for the hierarchy.
fn singular_ring() -> (SparseMatrix, SparseMatrix) {
    let ring = SparseMatrix::from_rows(
        vec![2.0, 2.0, 2.0],
        &[
            vec![(1, -1.0), (2, -1.0)],
            vec![(0, -1.0), (2, -1.0)],
            vec![(0, -1.0), (1, -1.0)],
        ],
    );
    let spd = ring.with_diagonal(vec![3.0, 3.0, 3.0]);
    (spd, ring)
}

#[test]
fn a_singular_coarsest_level_is_returned_and_swept() {
    // A coarsest level of at most `COARSEST_CELLS` rows that is singular:
    // `try_with_prolongators_of` returns it, `with_fallbacks` takes the
    // single level swept (the unsmoothed hierarchy's coarsest is the same
    // singular matrix).
    let (spd, ring) = singular_ring();
    let mg = Multigrid::new(spd);
    assert_eq!(mg.levels(), 1);
    assert_eq!(
        Multigrid::try_with_prolongators_of(ring.clone(), &mg),
        Err(CoarseFailure::Singular {
            level: 0,
            column: 2
        })
    );
    let fallback = Multigrid::with_fallbacks(ring.clone(), &mg);
    assert_eq!(fallback, Multigrid::single_level(ring));
    assert_eq!(fallback.solver, Coarsest::Sweeps);
}

#[test]
#[should_panic(expected = "the coarsest level of a multigrid is singular (column 2)")]
fn with_prolongators_of_still_panics_on_a_singular_coarsest_level() {
    let (spd, ring) = singular_ring();
    Multigrid::with_prolongators_of(ring, &Multigrid::new(spd));
}

#[test]
fn with_fallbacks_takes_the_single_level_where_the_unsmoothed_fails_too() {
    // The matrix of seed 4 with each diagonal entry lowered to a tenth of
    // its entries off the diagonal plus the mass, as a frozen sea's row
    // takes in more than its mass holds (ticket M4-42): its rows sum to
    // less than zero, the unsmoothed coarse levels lose their diagonal too,
    // and the hierarchy is the matrix's single level, solved by sweeps.
    let (symmetric, a) = dominated_system(4);
    let g = grid(1_000);
    let diagonal: Vec<f64> = (0..a.len())
        .map(|i| -0.1 * a.row(i).1.iter().sum::<f64>() + 10.0 * g.area_sr(i as u32))
        .collect();
    let lowered = a.with_diagonal(diagonal);
    assert!(
        Multigrid::try_with_prolongators_of(
            lowered.clone(),
            &Multigrid::unsmoothed(symmetric.clone())
        )
        .is_err()
    );
    let fallback = Multigrid::with_fallbacks(lowered.clone(), &Multigrid::new(symmetric));
    assert_eq!(fallback, Multigrid::single_level(lowered));
    assert_eq!(fallback.levels(), 1);
    assert_eq!(fallback.solver, Coarsest::Sweeps);
}

#[test]
fn a_single_level_is_solved_exactly_or_swept() {
    // At most `COARSEST_CELLS` rows the single level's cycle is the exact
    // solve (Gaussian elimination done here); a singular one, whose
    // elimination meets a zero pivot, is swept instead of panicking; more
    // rows are swept: `COARSEST_SWEEPS` pairs of forward and backward
    // sweeps from zero, composed here.
    let mut rng = Rng::for_stream(10, "test/multigrid/single");
    let small = with_advection(&random_spd(300, 0.1, 1.0, &mut rng), 1.0, &mut rng);
    let mg = Multigrid::single_level(small.clone());
    assert_eq!(mg.levels(), 1);
    assert!(matches!(mg.solver, Coarsest::Dense(_)));
    let b: Vec<f64> = (0..300).map(|i| (i as f64).sin()).collect();
    let mut z = vec![0.0; 300];
    mg.apply(&b, &mut z);
    let exact = dense_solve(dense_of(&small), b);
    let (worst, largest) = error(&z, &exact);
    assert!(worst <= 1e-12 * largest, "{worst:e} of {largest:e}");
    let singular = SparseMatrix::from_rows(vec![1.0, 1.0], &[vec![(1, -1.0)], vec![(0, -1.0)]]);
    assert_eq!(Multigrid::single_level(singular).solver, Coarsest::Sweeps);
    let (_, large) = dominated_system(4);
    let mg = Multigrid::single_level(large.clone());
    assert_eq!(mg.solver, Coarsest::Sweeps);
    let n = large.len();
    let b: Vec<f64> = (0..n).map(|i| 1.0 + (i % 5) as f64).collect();
    let mut z = vec![0.0; n];
    mg.apply(&b, &mut z);
    let mut by_hand = vec![0.0; n];
    for _ in 0..COARSEST_SWEEPS {
        forward_sweep(&large, &b, &mut by_hand);
        backward_sweep(&large, &b, &mut by_hand);
    }
    assert_eq!(z, by_hand);
}

#[test]
#[should_panic(expected = "Multigrid::single_level needs a finite positive diagonal")]
fn a_single_level_needs_a_positive_diagonal() {
    let m = SparseMatrix::from_rows(vec![2.0, 0.0], &[vec![(1, -1.0)], vec![(0, -1.0)]]);
    Multigrid::single_level(m);
}

#[test]
fn the_symmetrised_matrix_is_the_symmetric_part_on_both_patterns() {
    // `(A + Aᵀ)/2` with dense matrices, exactly, and symmetric bit for bit,
    // for a matrix whose pattern is not symmetric (an upwind advection with
    // entries one way only, as the two layers' surface rows).
    let a = SparseMatrix::from_rows(
        vec![3.0, 2.0, 5.0, 1.5],
        &[
            vec![(1, -1.0), (3, -0.25)],
            vec![(2, -0.5)],
            vec![(0, -2.0), (1, -0.75)],
            vec![(0, -0.125)],
        ],
    );
    let s = symmetrised(&a);
    assert!(is_symmetric(&s));
    let dense = dense_of(&a);
    let expected: Vec<Vec<f64>> = (0..4)
        .map(|i| {
            (0..4)
                .map(|j| {
                    if i == j {
                        dense[i][i]
                    } else {
                        0.5 * dense[i][j] + 0.5 * dense[j][i]
                    }
                })
                .collect()
        })
        .collect();
    assert_eq!(dense_of(&s), expected);
    let (_, large) = dominated_system(3);
    assert!(is_symmetric(&symmetrised(&large)));
}

/// The system of the solves' fallbacks: seed 4 of `dominated_system` with
/// its smoothed hierarchy where it can be cycled, here the unsmoothed one
/// (`with_fallbacks`), a right-hand side and a rank-one term like the sea
/// surface's (shares over every other row summing to 1, couplings on every
/// tenth, a tenth of a mass).
fn fallback_system() -> (SparseMatrix, Multigrid, Vec<f64>, Vec<f64>, Vec<f64>) {
    let (symmetric, a) = dominated_system(4);
    let mg = Multigrid::with_fallbacks(a.clone(), &Multigrid::new(symmetric));
    let n = a.len();
    let b: Vec<f64> = (0..n).map(|i| 1.0 + (i % 7) as f64).collect();
    let mut share: Vec<f64> = (0..n).map(|i| if i % 2 == 0 { 1.0 } else { 0.0 }).collect();
    let total: f64 = share.iter().sum();
    for x in &mut share {
        *x /= total;
    }
    let g = grid(1_000);
    let u: Vec<f64> = (0..n)
        .map(|i| {
            if i % 10 == 0 {
                g.area_sr(i as u32)
            } else {
                0.0
            }
        })
        .collect();
    (a, mg, b, share, u)
}

#[test]
fn a_solve_that_converges_is_bicgstab_s_bit_for_bit() {
    let (a, mg, b, share, u) = fallback_system();
    let n = a.len();
    let start: Vec<f64> = (0..n).map(|i| 0.5 * (i % 3) as f64).collect();
    let (mut x, mut y) = (start.clone(), start.clone());
    let plain = bicgstab(&a, &mg, &b, 1e-10, 20_000, &mut x);
    let fallback = bicgstab_with_fallbacks((&a, &mg), None, &b, (1e-10, [20_000; 3]), &mut y);
    assert!(plain.converged());
    assert_eq!(plain, fallback);
    assert_eq!(x, y);
    let (mut x, mut y) = (start.clone(), start);
    let plain = bicgstab_rank_one(&a, &mg, (&share, &u), &b, 1e-10, 20_000, &mut x);
    let fallback = bicgstab_with_fallbacks(
        (&a, &mg),
        Some((&share, &u)),
        &b,
        (1e-10, [20_000; 3]),
        &mut y,
    );
    assert!(plain.converged());
    assert_eq!(plain, fallback);
    assert_eq!(x, y);
}

#[test]
fn an_unconverged_solve_is_solved_again_from_its_start() {
    // The first solve limited to one iteration does not converge; the
    // second, with the unsmoothed W-cycle of the symmetrised matrix, starts
    // again from the start (bit for bit the solve composed here), converges
    // and reaches the dense solution; its iterations are added to the
    // first's. Without the rank-one term and with it (the dense solution
    // of `A − s uᵀ`).
    let (a, mg, b, share, u) = fallback_system();
    let n = a.len();
    let start = vec![300.0; n];
    for rank_one in [None, Some((share.as_slice(), u.as_slice()))] {
        let mut x = start.clone();
        let solve = bicgstab_with_fallbacks(
            (&a, &mg),
            rank_one,
            &b,
            (1e-12, [1, 20_000, 20_000]),
            &mut x,
        );
        println!("{solve:?}");
        assert!(solve.converged());
        let second = Multigrid::unsmoothed_or_single(a.clone(), symmetrised(&a));
        let mut by_hand = start.clone();
        let again = match rank_one {
            Some(term) => bicgstab_rank_one(&a, &second, term, &b, 1e-12, 20_000, &mut by_hand),
            None => bicgstab(&a, &second, &b, 1e-12, 20_000, &mut by_hand),
        };
        assert_eq!(x, by_hand);
        assert_eq!(solve.iterations, 1 + again.iterations);
        assert_eq!(
            solve.relative_residual.to_bits(),
            again.relative_residual.to_bits()
        );
        let mut dense = dense_of(&a);
        if let Some((s, u)) = rank_one {
            for (i, row) in dense.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v -= s[i] * u[j];
                }
            }
        }
        let exact = dense_solve(dense, b.clone());
        let (worst, largest) = error(&x, &exact);
        assert!(worst <= 1e-9 * largest, "{worst:e} of {largest:e}");
    }
}

#[test]
fn then_by_the_single_level() {
    // The first two solves limited to one iteration each: the third, by the
    // single level from the start, bit for bit the solve composed here.
    let (a, mg, b, _, _) = fallback_system();
    let n = a.len();
    let start = vec![300.0; n];
    let mut x = start.clone();
    let solve = bicgstab_with_fallbacks((&a, &mg), None, &b, (1e-10, [1, 1, 20_000]), &mut x);
    println!("{solve:?}");
    assert!(solve.converged());
    let mut by_hand = start;
    let third = bicgstab(
        &a,
        &Multigrid::single_level(a.clone()),
        &b,
        1e-10,
        20_000,
        &mut by_hand,
    );
    assert_eq!(x, by_hand);
    assert_eq!(solve.iterations, 2 + third.iterations);
}

#[test]
fn a_solve_that_never_converges_keeps_its_start() {
    // Every solve limited to one iteration: none converges, and the values
    // are the start again, bit for bit, never an unconverged iterate.
    let (a, mg, b, share, u) = fallback_system();
    let n = a.len();
    let start: Vec<f64> = (0..n).map(|i| 280.0 + (i % 11) as f64).collect();
    for rank_one in [None, Some((share.as_slice(), u.as_slice()))] {
        let mut x = start.clone();
        let solve = bicgstab_with_fallbacks((&a, &mg), rank_one, &b, (1e-10, [1, 1, 1]), &mut x);
        assert!(!solve.converged());
        assert_eq!(solve.iterations, 3);
        assert_eq!(x, start);
    }
}
