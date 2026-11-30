//! Anderson's acceleration of a fixed-point iteration `x ↦ G(x)` (the
//! parent module's documentation, "Relaxation"; ticket M4-44), guarded for
//! the coupled loop with the Ekman overturning.
//!
//! D. G. Anderson (1965, "Iterative procedures for nonlinear integral
//! equations", J. ACM 12, 547–560), in the form of H. F. Walker & P. Ni
//! (2011, "Anderson acceleration for fixed-point iterations", SIAM J. Numer.
//! Anal. 49, 1715–1735, Algorithm AA with damping): with the iterate `x_k`,
//! its image `g_k = G(x_k)`, the residual `f_k = g_k − x_k` and the last
//! `m_k ≤ m` differences `Δx_j = x_{j+1} − x_j`, `Δf_j = f_{j+1} − f_j`,
//!
//! ```text
//! γ = argmin ‖f_k − Σ_j γ_j Δf_j‖_W,   x_{k+1} = x_k + β f_k − Σ_j γ_j (Δx_j + β Δf_j)
//! ```
//!
//! with the weighted norm `‖v‖²_W = Σ_i w_i v_i²` and the mixing `β`; with
//! no difference yet (`m_k = 0`) it is the relaxation `x_k + β f_k`. On a
//! linear map it is a Krylov method: with differences enough it is GMRES on
//! `(I − A) x = b` (Walker & Ni, Theorem 2.2), so it reaches the fixed point
//! whatever the eigenvalues of `A` other than 1, where the relaxation needs
//! `|1 − β (1 − λ)| < 1` for each, which no single `β` gives an iteration
//! with both a strongly oscillating mode (`λ` ≪ −1) and a slow one
//! (`λ` → 1).
//!
//! The least-squares problem is solved by its normal equations, `(ΔFᵀ W ΔF)
//! γ = ΔFᵀ W f_k`, with the diagonal multiplied by `1 + 10⁻¹⁰` and Gaussian
//! elimination with partial pivoting, every sum in order. The guards: the
//! history is cleared and the relaxation `x_k + β_r f_k` taken where the
//! weighted sum of squares of `f_k` exceeds `ρ` times the iteration
//! before's (a restart: the differences then describe another map); and
//! where a pivot vanishes, or the step gives a value that is not finite, is
//! below half the smallest value of `x_k` and `g_k` (temperatures stay
//! positive) or is at least [`ANDERSON_UPPER_FACTOR`] times their largest
//! (ticket M4-45), the history is cleared and the relaxation `x_k + β f_k`
//! taken.

/// The depth `m` of the coupled loop's acceleration: 5 (ticket M4-44, the
/// prototype's A2).
pub(crate) const ANDERSON_DEPTH: usize = 5;

/// The mixing `β` of the coupled loop's acceleration: 0.5.
pub(crate) const ANDERSON_MIXING: f64 = 0.5;

/// `ρ`, the growth of the weighted sum of squares of the residual from one
/// iteration to the next above which the acceleration restarts: 2.
pub(crate) const ANDERSON_RESTART_GROWTH: f64 = 2.0;

/// `β_r`, the relaxation of a restart: 0.2.
pub(crate) const ANDERSON_RESTART_MIXING: f64 = 0.2;

/// The factor of the largest value of the iterate and its image at or
/// above which a step is refused: 2 (ticket M4-45; in the scans of ticket
/// M4-44's review every accepted step stayed within 2.9 % above the range of
/// the year's drive and air temperatures).
pub(crate) const ANDERSON_UPPER_FACTOR: f64 = 2.0;

/// How an iteration of [`Anderson::next`] went.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum AndersonStep {
    /// Accelerated with this many differences.
    Accelerated(usize),
    /// The relaxation `x + β f`: no difference yet.
    Relaxed,
    /// The residual grew: the history cleared and `x + β_r f` taken.
    Restarted,
    /// A pivot vanished or the step left the range (above half the
    /// smallest value of the iterate and its image, below
    /// [`ANDERSON_UPPER_FACTOR`] times their largest): the history cleared
    /// and `x + β f` taken.
    Refused,
}

/// The state of Anderson's acceleration (module documentation).
#[derive(Clone, Debug)]
pub(crate) struct Anderson {
    /// `m`.
    depth: usize,
    /// `β`.
    mixing: f64,
    /// `ρ`.
    restart_growth: f64,
    /// `β_r`.
    restart_mixing: f64,
    /// The last iterates and residuals, oldest first, at most `m + 1`.
    history: Vec<(Vec<f64>, Vec<f64>)>,
    /// The weighted sum of squares of the residual of the iteration before.
    last_norm2: Option<f64>,
}

impl Anderson {
    /// The acceleration of depth `depth` (at least 1), mixing `mixing`,
    /// restart growth `restart_growth` and restart mixing `restart_mixing`
    /// (both mixings in (0, 1]).
    pub(crate) fn new(depth: usize, mixing: f64, restart_growth: f64, restart_mixing: f64) -> Self {
        debug_assert!(depth >= 1);
        debug_assert!(mixing > 0.0 && mixing <= 1.0);
        debug_assert!(restart_mixing > 0.0 && restart_mixing <= 1.0);
        Self {
            depth,
            mixing,
            restart_growth,
            restart_mixing,
            history: Vec::new(),
            last_norm2: None,
        }
    }

    /// The acceleration of the coupled loop: [`ANDERSON_DEPTH`],
    /// [`ANDERSON_MIXING`], [`ANDERSON_RESTART_GROWTH`] and
    /// [`ANDERSON_RESTART_MIXING`].
    pub(crate) fn coupled_loop() -> Self {
        Self::new(
            ANDERSON_DEPTH,
            ANDERSON_MIXING,
            ANDERSON_RESTART_GROWTH,
            ANDERSON_RESTART_MIXING,
        )
    }

    /// The next iterate from the iterate `x` and its image `g` with the
    /// weights `weights` (one each, positive), and how it was made.
    ///
    /// # Panics
    ///
    /// If `x`, `g` and `weights` differ in length, or the length differs
    /// from the history's.
    pub(crate) fn next(
        &mut self,
        x: &[f64],
        g: &[f64],
        weights: &[f64],
    ) -> (Vec<f64>, AndersonStep) {
        let len = x.len();
        assert!(
            g.len() == len && weights.len() == len,
            "the acceleration needs an image and a weight per value"
        );
        if let Some((last, _)) = self.history.last() {
            assert_eq!(
                last.len(),
                len,
                "the acceleration needs iterates of one length"
            );
        }
        let f: Vec<f64> = g.iter().zip(x).map(|(a, b)| a - b).collect();
        let mut norm2 = 0.0;
        for i in 0..len {
            norm2 += weights[i] * f[i] * f[i];
        }
        let restarted = matches!(
            self.last_norm2,
            Some(last) if norm2 > self.restart_growth * last && !self.history.is_empty()
        );
        if restarted {
            self.history.clear();
        }
        self.last_norm2 = Some(norm2);
        self.history.push((x.to_vec(), f));
        while self.history.len() > self.depth + 1 {
            self.history.remove(0);
        }
        let relax = |beta: f64, history: &[(Vec<f64>, Vec<f64>)]| {
            let (x, f) = history.last().expect("the iterate was just kept");
            x.iter()
                .zip(f)
                .map(|(x, f)| x + beta * f)
                .collect::<Vec<f64>>()
        };
        if restarted {
            return (
                relax(self.restart_mixing, &self.history),
                AndersonStep::Restarted,
            );
        }
        let k = self.history.len() - 1;
        if k == 0 {
            return (relax(self.mixing, &self.history), AndersonStep::Relaxed);
        }
        match self.accelerated(weights) {
            Some(next) if in_range(&next, x, g) => (next, AndersonStep::Accelerated(k)),
            _ => {
                let next = relax(self.mixing, &self.history);
                self.history.clear();
                (next, AndersonStep::Refused)
            }
        }
    }

    /// The step of the module documentation from the history, none where a
    /// pivot of the normal equations vanishes.
    fn accelerated(&self, weights: &[f64]) -> Option<Vec<f64>> {
        let k = self.history.len() - 1;
        let (x, f) = &self.history[k];
        let len = x.len();
        let delta_f = |j: usize, i: usize| self.history[j + 1].1[i] - self.history[j].1[i];
        let delta_x = |j: usize, i: usize| self.history[j + 1].0[i] - self.history[j].0[i];
        // The normal equations, each row with its right-hand side.
        let mut a = vec![vec![0.0; k + 1]; k];
        for (p, row) in a.iter_mut().enumerate() {
            for (q, entry) in row.iter_mut().enumerate() {
                let mut sum = 0.0;
                for (i, &w) in weights.iter().enumerate() {
                    let other = if q < k { delta_f(q, i) } else { f[i] };
                    sum += w * delta_f(p, i) * other;
                }
                *entry = sum;
            }
            row[p] *= 1.0 + 1e-10;
        }
        for c in 0..k {
            let mut pivot = c;
            for r in c + 1..k {
                if a[r][c].abs() > a[pivot][c].abs() {
                    pivot = r;
                }
            }
            a.swap(c, pivot);
            // Zero or NaN.
            let size = a[c][c].abs();
            if size.is_nan() || size <= 0.0 {
                return None;
            }
            let (upper, lower) = a.split_at_mut(c + 1);
            let pivot_row = &upper[c];
            for row in lower.iter_mut() {
                let factor = row[c] / pivot_row[c];
                for (entry, &p) in row[c..].iter_mut().zip(&pivot_row[c..]) {
                    *entry -= factor * p;
                }
            }
        }
        let mut gamma = vec![0.0; k];
        for c in (0..k).rev() {
            let mut sum = a[c][k];
            for (&entry, &g) in a[c][c + 1..k].iter().zip(&gamma[c + 1..k]) {
                sum -= entry * g;
            }
            gamma[c] = sum / a[c][c];
        }
        let beta = self.mixing;
        let mut next: Vec<f64> = (0..len).map(|i| x[i] + beta * f[i]).collect();
        for (j, &g) in gamma.iter().enumerate() {
            for (i, v) in next.iter_mut().enumerate() {
                *v -= g * (delta_x(j, i) + beta * delta_f(j, i));
            }
        }
        Some(next)
    }
}

/// Whether every value of `next` is finite, above half the smallest value
/// of `x` and `g` and below [`ANDERSON_UPPER_FACTOR`] times their largest
/// (ticket M4-45).
fn in_range(next: &[f64], x: &[f64], g: &[f64]) -> bool {
    let mut lowest = f64::INFINITY;
    let mut highest = f64::NEG_INFINITY;
    for &v in x.iter().chain(g) {
        if v < lowest {
            lowest = v;
        }
        if v > highest {
            highest = v;
        }
    }
    next.iter()
        .all(|v| v.is_finite() && *v > 0.5 * lowest && *v < ANDERSON_UPPER_FACTOR * highest)
}

#[cfg(test)]
mod tests;
