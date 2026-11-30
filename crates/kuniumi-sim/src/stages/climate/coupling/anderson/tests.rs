//! Tests of Anderson's acceleration (ticket M4-44). Reference values are
//! worked out by hand: the fixed point of a linear map, the root of a
//! secant, the relaxation of a restart or a refusal.

use super::*;

/// `G(x) = A x + b` with `A = diag(λ)`.
fn linear(lambda: &[f64], b: &[f64], x: &[f64]) -> Vec<f64> {
    x.iter()
        .zip(lambda.iter().zip(b))
        .map(|(x, (l, b))| l * x + b)
        .collect()
}

#[test]
fn the_acceleration_finds_the_fixed_point_of_a_linear_map() {
    // `G(x) = A x + b` with the eigenvalues −6 (an oscillation the
    // relaxation by 1/3 amplifies: 1 − (1 + 6)/3 = −4/3), 0.97 (a slow mode
    // it slows further: 0.99) and 0.5, and `b` such that the fixed point is
    // x* = (300, 280, 260) K, `b_i = x*_i (1 − λ_i)`. From 290 K the
    // acceleration of the coupled loop reaches it within 10⁻⁹ K in at most
    // 12 iterations (on a linear map with differences enough it is GMRES,
    // Walker & Ni 2011, Theorem 2.2, exact in three dimensions up to the
    // restarts and rounding), every step keeping at most `ANDERSON_DEPTH`
    // differences; the relaxation by 1/3 has meanwhile moved the first
    // component away from x*.
    let lambda = [-6.0, 0.97, 0.5];
    let fixed = [300.0, 280.0, 260.0];
    let b: Vec<f64> = fixed
        .iter()
        .zip(&lambda)
        .map(|(x, l)| x * (1.0 - l))
        .collect();
    let weights = [1.0; 3];
    let mut anderson = Anderson::coupled_loop();
    let mut x = vec![290.0; 3];
    let mut relaxed = vec![290.0; 3];
    let mut iterations = 0;
    let mut steps = Vec::new();
    while iterations < 40 {
        let error = x
            .iter()
            .zip(&fixed)
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()));
        if error <= 1e-9 {
            break;
        }
        let g = linear(&lambda, &b, &x);
        let (next, step) = anderson.next(&x, &g, &weights);
        if let AndersonStep::Accelerated(k) = step {
            assert!(k <= ANDERSON_DEPTH);
        }
        steps.push(step);
        x = next;
        let g = linear(&lambda, &b, &relaxed);
        relaxed = relaxed
            .iter()
            .zip(&g)
            .map(|(x, g)| x + (g - x) / 3.0)
            .collect();
        iterations += 1;
    }
    println!("{iterations} iterations, {steps:?}; x {x:?}, the relaxation {relaxed:?}");
    assert!(iterations <= 12, "{iterations} iterations");
    assert!((relaxed[0] - fixed[0]).abs() > 10.0);
}

#[test]
fn the_acceleration_of_a_line_is_its_secant() {
    // One value with `f(x) = G(x) − x` linear: from (10, f = 2) the first
    // step relaxes by the mixing 0.5 to 11; at 11, f = 3, whose square 9
    // exceeds twice the 4 before, so the history is cleared and the
    // restart's 0.2 taken, 11.6; at 11.6, f = 0.3 (the line through (11, 3)
    // and (11.6, 0.3), slope −4.5), one difference: the step is the root of
    // the secant, 11 + 3/4.5 = 11.6667 (within 10⁻⁸, the 10⁻¹⁰ on the
    // diagonal of the normal equations).
    let mut anderson = Anderson::coupled_loop();
    let w = [1.0];
    let (x1, s1) = anderson.next(&[10.0], &[12.0], &w);
    assert_eq!(s1, AndersonStep::Relaxed);
    assert_eq!(x1, vec![10.0 + 0.5 * 2.0]);
    let (x2, s2) = anderson.next(&[11.0], &[14.0], &w);
    assert_eq!(s2, AndersonStep::Restarted);
    assert_eq!(x2, vec![11.0 + 0.2 * 3.0]);
    let (x3, s3) = anderson.next(&[11.6], &[11.9], &w);
    println!("{x3:?}");
    assert_eq!(s3, AndersonStep::Accelerated(1));
    assert!((x3[0] - (11.0 + 3.0 / 4.5)).abs() <= 1e-8);
}

#[test]
fn a_step_out_of_range_is_refused() {
    // From (1, f = 1) the relaxation to 1.5; at 1.5, f = 1.1 (1.21 is less
    // than twice 1): the secant through (1, 1) and (1.5, 1.1) has its root
    // at −4, below half the smallest value (0.75), so the step is refused,
    // the history cleared and the relaxation 1.5 + 0.5 · 1.1 taken; the
    // next step relaxes again.
    let mut anderson = Anderson::coupled_loop();
    let w = [1.0];
    let (x1, _) = anderson.next(&[1.0], &[2.0], &w);
    assert_eq!(x1, vec![1.5]);
    let (x2, s2) = anderson.next(&[1.5], &[2.6], &w);
    assert_eq!(s2, AndersonStep::Refused);
    assert_eq!(x2, vec![1.5 + 0.5 * (2.6 - 1.5)]);
    let (_, s3) = anderson.next(&[2.05], &[2.5], &w);
    assert_eq!(s3, AndersonStep::Relaxed);
}

#[test]
fn a_step_at_twice_the_largest_value_is_refused() {
    // Ticket M4-45: the step is bounded from above too. One value with
    // `G(x) = 0.999 x + 10` (fixed point 10,000 K): from 300 K, f = 9.7, the
    // relaxation to 304.85; at 304.85, f = 9.69515, and the secant of a line
    // has its root at the fixed point itself, 10,000 K, at least twice the
    // largest value of the iterate and its image (314.545 K): refused, the
    // history cleared and the relaxation 304.85 + 0.5 · 9.69515 taken. With
    // the fixed point at 500 K (`G(x) = 0.9 x + 50`) the same two steps
    // reach it, below twice 329 K: accepted (within 10⁻⁷ K: the 10⁻¹⁰ on the
    // normal equations' diagonal leaves about 2 × 10⁻⁸ K of the 190 K step).
    let g = |x: f64| 0.999 * x + 10.0;
    let mut anderson = Anderson::coupled_loop();
    let w = [1.0];
    let (x1, s1) = anderson.next(&[300.0], &[g(300.0)], &w);
    assert_eq!(s1, AndersonStep::Relaxed);
    let x1 = x1[0];
    assert_eq!(x1.to_bits(), (300.0 + 0.5 * (g(300.0) - 300.0)).to_bits());
    let (x2, s2) = anderson.next(&[x1], &[g(x1)], &w);
    println!("{x1} then {x2:?}, {s2:?}");
    assert_eq!(s2, AndersonStep::Refused);
    assert_eq!(x2, vec![x1 + 0.5 * (g(x1) - x1)]);

    let g = |x: f64| 0.9 * x + 50.0;
    let mut anderson = Anderson::coupled_loop();
    let (x1, _) = anderson.next(&[300.0], &[g(300.0)], &w);
    let (x2, s2) = anderson.next(&x1, &[g(x1[0])], &w);
    println!("{x1:?} then {x2:?}, {s2:?}");
    assert_eq!(s2, AndersonStep::Accelerated(1));
    assert!((x2[0] - 500.0).abs() <= 1e-7);
}

#[test]
fn a_vanishing_pivot_is_refused() {
    // Two equal residuals: the difference is 0, the normal equations'
    // pivot vanishes, and the step is the relaxation 1.5 + 0.5 · 1.
    let mut anderson = Anderson::coupled_loop();
    let w = [1.0];
    anderson.next(&[1.0], &[2.0], &w);
    let (x2, s2) = anderson.next(&[1.5], &[2.5], &w);
    assert_eq!(s2, AndersonStep::Refused);
    assert_eq!(x2, vec![2.0]);
}

#[test]
fn the_weights_choose_the_least_squares() {
    // Two values whose residuals move along different lines: with the
    // weight on the first, the step is the first's secant root; with it on
    // the second, the second's. From x = (1, 1) with f = (1, 1) to x =
    // (1.5, 1.5) with f = (0.5, 0.7): one difference Δf = (−0.5, −0.3), Δx
    // = (0.5, 0.5); γ = Σ w Δf f / Σ w Δf², −1 or −7/3, and the step x + β f
    // − γ (Δx + β Δf) by hand: (2, 2.2), whose first value is the root of
    // the first secant, or (2.3333, 2.6667), the second's (below twice the
    // largest value, 2.2, which ticket M4-45 refuses; before it the second
    // line was f = 0.9, whose root 6 it now refuses).
    for (weights, gamma) in [([1.0, 1e-12], 0.5 / -0.5), ([1e-12, 1.0], 0.7 / -0.3)] {
        let mut anderson = Anderson::new(5, 0.5, 1e9, 0.2);
        anderson.next(&[1.0, 1.0], &[2.0, 2.0], &weights);
        let (x, step) = anderson.next(&[1.5, 1.5], &[2.0, 2.2], &weights);
        assert_eq!(step, AndersonStep::Accelerated(1));
        let expected = [
            1.5 + 0.5 * 0.5 - gamma * (0.5 + 0.5 * -0.5),
            1.5 + 0.5 * 0.7 - gamma * (0.5 + 0.5 * -0.3),
        ];
        println!("{weights:?}: {x:?} against {expected:?}");
        for (a, b) in x.iter().zip(&expected) {
            assert!((a - b).abs() <= 1e-6 * b.abs(), "{a} against {b}");
        }
    }
}
