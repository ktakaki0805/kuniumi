//! Charts drawn into pixel buffers, for images that humans and Claude Code
//! look at: bar charts of histograms ([`histogram`]) and line charts
//! ([`lines`], ticket M4-08; its layout under "Line charts").
//!
//! A chart is a row-major buffer of [`Rgb8`] pixels, top row first, ready for
//! [`crate::png::encode_rgb8`]. It holds no text: the numbers it shows, and
//! its axes, go into a text report next to it (ticket M2-06).
//!
//! # Layout
//!
//! An image `W × H` pixels holds the plot, `P = W − 2M` columns by
//! `Q = H − 2M` rows, inside a margin of [`MARGIN_PX`] (`M`) on every side,
//! all on a white [`BACKGROUND`]. Plot column `c` (image column `M + c`)
//! covers the values `[x_min + c Δ, x_min + (c + 1) Δ)` of the x axis, with
//! `Δ = (x_max − x_min)/P`; plot row `r` (image row `M + r`) counts from the
//! top. In drawing order:
//!
//! 1. [`GRID`] lines across the plot at every whole multiple of `x_step`
//!    from `x_min` to `x_max` (vertical) and of `y_step` above 0 up to
//!    `y_max` (horizontal). The value `x` lies in the column
//!    `⌊(x − x_min)/(x_max − x_min) · P⌋`, `x_max` in the last one; the value
//!    `y` on the row `Q − round(y / y_max · Q)`, `y_max` on the first. The
//!    vertical lines are `k · x_step` for `k = k₀ + j`, `k₀ =
//!    ⌈x_min / x_step⌉`, `j = 0, 1, …` while `k · x_step ≤ x_max`, at most
//!    `n + 1` of them for the `n = ⌊x_max / x_step⌋ − k₀ + 1` lines that
//!    may not outnumber the columns. More than 2⁵³ steps from 0, where
//!    `f64` no longer holds every integer, `k₀ + j` rounds to the nearest
//!    double: lines may coincide, and they fall on the columns of the
//!    doubles nearest to the multiples (ticket M2-15).
//! 2. [`AXIS`] lines just outside the plot, which nothing else touches:
//!    below it (image row `M + Q`, columns `M − 1` to `M + P − 1`) and left
//!    of it (image column `M − 1`, rows `M` to `M + Q`).
//! 3. The bars ([`Bar`]): each column shows the tallest bar that overlaps it
//!    (the first of equal ones), from the bottom of the plot up,
//!    `round(value / y_max · Q)` rows high, at least one row for a positive
//!    value and at most `Q`, in the bar's colour.
//! 4. The markers ([`Marker`]), vertical lines over the whole plot, in
//!    their colour, over the bars.
//!
//! Only `+ − × ÷`, comparisons, `floor`, `ceil`, `round` and conversions of
//! integer-valued `f64` are used, so the pixels are the same on every
//! platform. Any finite bounds work: subnormal ones, ones whose
//! difference `x_max − x_min` would overflow (the differences are then
//! taken of their halves), and ones more than 2⁵³ steps from 0 (layout
//! step 1).

use crate::Rgb8;

/// The margin around the plot (pixels): 20.
pub const MARGIN_PX: u32 = 20;

/// The colour of the background: white.
pub const BACKGROUND: Rgb8 = [255, 255, 255];

/// The colour of the grid lines: a light grey.
pub const GRID: Rgb8 = [221, 221, 221];

/// The colour of the axis lines: black.
pub const AXIS: Rgb8 = [0, 0, 0];

/// A bar: the interval `[lower, upper)` of the x axis and its height
/// `value` on the y axis, in the units of the [`Axes`].
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Bar {
    /// The lower end of the interval.
    pub lower: f64,
    /// The upper end of the interval (excluded).
    pub upper: f64,
    /// The height; a bar of height 0 or less is not drawn.
    pub value: f64,
    /// The colour.
    pub colour: Rgb8,
}

/// The ranges of the axes and the spacing of their grid lines.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Axes {
    /// The value at the left edge of the plot.
    pub x_min: f64,
    /// The value at the right edge of the plot, above `x_min`.
    pub x_max: f64,
    /// The spacing of the vertical grid lines, positive.
    pub x_step: f64,
    /// The value at the top of the plot, positive; the bottom is 0.
    pub y_max: f64,
    /// The spacing of the horizontal grid lines, positive.
    pub y_step: f64,
}

/// A vertical line at `x`, drawn over the bars; not drawn outside the range
/// of the x axis.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Marker {
    /// The value on the x axis.
    pub x: f64,
    /// The colour.
    pub colour: Rgb8,
}

/// A bar chart of `bars` on `axes`, with `markers`, `width_px × height_px`
/// pixels (module documentation).
///
/// Any axes that pass the checks below are drawn, also axes more than 2⁵³
/// steps from 0, whose vertical lines fall on the columns of the doubles
/// nearest to the multiples of `x_step` (module documentation, layout step
/// 1).
///
/// # Panics
///
/// If the image is not larger than the margins (at least 41 × 41 pixels),
/// if a bound or step of `axes` is not finite, `x_min ≥ x_max`, `y_max`
/// or a step is not positive, if there would be more grid lines than
/// columns or rows, or if a bar or marker holds a value that is not
/// finite.
pub fn histogram(
    bars: &[Bar],
    axes: &Axes,
    markers: &[Marker],
    width_px: u32,
    height_px: u32,
) -> Vec<Rgb8> {
    assert!(
        width_px > 2 * MARGIN_PX && height_px > 2 * MARGIN_PX,
        "a chart of {width_px} x {height_px} pixels is not larger than its margins"
    );
    let Axes {
        x_min,
        x_max,
        x_step,
        y_max,
        y_step,
    } = *axes;
    assert!(
        x_min.is_finite() && x_max.is_finite() && x_min < x_max,
        "a chart needs finite x_min < x_max, got {x_min} and {x_max}"
    );
    assert!(
        y_max.is_finite() && y_max > 0.0,
        "a chart needs a finite, positive y_max, got {y_max}"
    );
    assert!(
        x_step.is_finite() && x_step > 0.0 && y_step.is_finite() && y_step > 0.0,
        "a chart needs finite, positive steps, got {x_step} and {y_step}"
    );
    let (width, margin) = (width_px as usize, MARGIN_PX as usize);
    let (columns, rows) = (width_px - 2 * MARGIN_PX, height_px - 2 * MARGIN_PX);
    let first_line = (x_min / x_step).ceil();
    let x_lines = (x_max / x_step).floor() - first_line + 1.0;
    let y_lines = (y_max / y_step).floor();
    assert!(
        x_lines <= f64::from(columns) && y_lines <= f64::from(rows),
        "{x_lines} vertical and {y_lines} horizontal lines: more grid lines than \
         the {columns} columns or {rows} rows"
    );
    for bar in bars {
        assert!(
            bar.lower.is_finite() && bar.upper.is_finite() && bar.value.is_finite(),
            "a bar holds a value that is not finite: {bar:?}"
        );
    }
    for marker in markers {
        assert!(
            marker.x.is_finite(),
            "a marker holds a value that is not finite: {marker:?}"
        );
    }

    // The position of `x` in columns from the left edge of the plot. Only
    // when `x_max − x_min` overflows are the differences taken of halves,
    // which keeps them finite; those bounds are far above the subnormal
    // range, where halving is exact and commutes with rounding.
    let range = x_max - x_min;
    let at = |x: f64| {
        if range.is_finite() {
            (x - x_min) / range * f64::from(columns)
        } else {
            (0.5 * x - 0.5 * x_min) / (0.5 * x_max - 0.5 * x_min) * f64::from(columns)
        }
    };
    // The column of `x`, which lies in the range: `x_max` in the last one.
    let column = |x: f64| {
        let c = at(x).floor();
        if c < f64::from(columns) {
            c as usize
        } else {
            columns as usize - 1
        }
    };
    // The plot row of the height `y` in [0, y_max]: the top row of a bar of
    // that height.
    let row = |y: f64| {
        let r = (y / y_max * f64::from(rows)).round();
        if r < f64::from(rows) {
            rows as usize - r as usize
        } else {
            0
        }
    };
    let mut pixels = vec![BACKGROUND; width * height_px as usize];
    let mut set = |c: usize, r: usize, colour: Rgb8| {
        pixels[(margin + r) * width + margin + c] = colour;
    };

    // 1. Grid lines. The count bounds the vertical ones where `k + 1`
    // rounds to `k` (|k| ≥ 2⁵³); below that, the old `k += 1` reached the
    // same `k`, and `k · x_step ≤ x_max` implies `x_max / x_step ≥ k − 1`,
    // so it never drew more than `x_lines + 1` lines either. `x_lines` is
    // a whole number in [0, columns].
    for j in 0..=x_lines as usize {
        let x = (first_line + j as f64) * x_step;
        if x > x_max {
            break;
        }
        let c = column(x);
        for r in 0..rows as usize {
            set(c, r, GRID);
        }
    }
    let mut k = 1.0;
    while k <= y_lines {
        let r = row(k * y_step);
        for c in 0..columns as usize {
            set(c, r, GRID);
        }
        k += 1.0;
    }

    // 3. Bars: the tallest in each column, the first of equal ones.
    let mut tallest: Vec<Option<(f64, Rgb8)>> = vec![None; columns as usize];
    for bar in bars.iter().filter(|b| b.value > 0.0 && b.lower < b.upper) {
        let (lo, hi) = (at(bar.lower).floor(), at(bar.upper).ceil());
        let first = if lo > 0.0 { lo } else { 0.0 };
        let end = if hi < f64::from(columns) {
            hi
        } else {
            f64::from(columns)
        };
        let mut c = first;
        while c < end {
            let slot = &mut tallest[c as usize];
            if slot.is_none_or(|(value, _)| bar.value > value) {
                *slot = Some((bar.value, bar.colour));
            }
            c += 1.0;
        }
    }
    for (c, slot) in tallest.into_iter().enumerate() {
        if let Some((value, colour)) = slot {
            let r = (value / y_max * f64::from(rows)).round();
            let height = if r < 1.0 {
                1
            } else if r < f64::from(rows) {
                r as usize
            } else {
                rows as usize
            };
            for r in rows as usize - height..rows as usize {
                set(c, r, colour);
            }
        }
    }

    // 4. Markers.
    for marker in markers.iter().filter(|m| m.x >= x_min && m.x <= x_max) {
        let c = column(marker.x);
        for r in 0..rows as usize {
            set(c, r, marker.colour);
        }
    }

    // 2. Axis lines, outside the plot: below it and left of it.
    let bottom = (margin + rows as usize) * width;
    for x in margin - 1..margin + columns as usize {
        pixels[bottom + x] = AXIS;
    }
    for y in margin..=margin + rows as usize {
        pixels[y * width + margin - 1] = AXIS;
    }
    pixels
}

/// The ranges of the axes of a line chart ([`lines`]) and the spacing of
/// their grid lines.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LineAxes {
    /// The value at the left edge of the plot.
    pub x_min: f64,
    /// The value at the right edge of the plot, above `x_min`.
    pub x_max: f64,
    /// The spacing of the vertical grid lines, positive.
    pub x_step: f64,
    /// The value at the bottom of the plot.
    pub y_min: f64,
    /// The value at the top of the plot, above `y_min`.
    pub y_max: f64,
    /// The spacing of the horizontal grid lines, positive.
    pub y_step: f64,
}

/// A line of a line chart: its points `(x, y)` in the units of the
/// [`LineAxes`], joined in order by straight segments.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Line<'a> {
    /// The points; a single point is drawn as a dot.
    pub points: &'a [(f64, f64)],
    /// The colour.
    pub colour: Rgb8,
}

/// A line chart of `lines` on `axes`, `width_px × height_px` pixels.
///
/// # Line charts
///
/// The plot is `P × Q` pixels inside the margin of [`MARGIN_PX`] (`M`), on
/// a white [`BACKGROUND`], as for [`histogram`]. The value `(x, y)` lies at
/// `u = (x − x_min)/(x_max − x_min) · P` columns from the left edge of the
/// plot and `v = (y_max − y)/(y_max − y_min) · Q` rows from its top; the
/// pixel of a position `(u, v)` in the plot is column `⌊u⌋` and row `⌊v⌋`,
/// at most `P − 1` and `Q − 1` (so `x_max` and `y_min` fall on the last
/// column and row). In drawing order:
///
/// 1. [`GRID`] lines across the plot at every whole multiple of `x_step`
///    from `x_min` to `x_max` (vertical) and of `y_step` from `y_min` to
///    `y_max` (horizontal), on the column or row of their value.
/// 2. The lines, in order (a later one over an earlier one): each segment
///    between consecutive points is clipped to the plot (Liang–Barsky, on
///    the positions `(u, v)`), then sampled at the `n + 1` positions
///    `(u₀ + k Δu / n, v₀ + k Δv / n)`, `k = 0 … n`, with
///    `n = max(1, ⌈max(|Δu|, |Δv|)⌉)` of the clipped segment, each
///    colouring the 2 × 2 pixels whose top-left one is its pixel, within
///    the plot: lines two pixels thick. A line of one point is a dot,
///    drawn if the point lies in the plot.
/// 3. [`AXIS`] lines just outside the plot, below it and left of it, as
///    for [`histogram`].
///
/// Only `+ − × ÷`, comparisons, `floor`, `ceil` and conversions are used,
/// so the pixels are the same on every platform.
///
/// # Panics
///
/// If the image is not larger than the margins (at least 41 × 41 pixels),
/// if a bound or step of `axes` is not finite, `x_min ≥ x_max`,
/// `y_min ≥ y_max`, a range `x_max − x_min` or `y_max − y_min` is not finite,
/// a step is not positive, there would be more grid lines than columns or
/// rows, or a point is not finite.
pub fn lines(width_px: u32, height_px: u32, axes: &LineAxes, lines: &[Line<'_>]) -> Vec<Rgb8> {
    assert!(
        width_px > 2 * MARGIN_PX && height_px > 2 * MARGIN_PX,
        "a chart of {width_px} x {height_px} pixels is not larger than its margins"
    );
    let LineAxes {
        x_min,
        x_max,
        x_step,
        y_min,
        y_max,
        y_step,
    } = *axes;
    let (x_range, y_range) = (x_max - x_min, y_max - y_min);
    assert!(
        x_min < x_max && y_min < y_max && x_range.is_finite() && y_range.is_finite(),
        "a line chart needs finite x_min < x_max and y_min < y_max, got {axes:?}"
    );
    assert!(
        x_step.is_finite() && x_step > 0.0 && y_step.is_finite() && y_step > 0.0,
        "a chart needs finite, positive steps, got {x_step} and {y_step}"
    );
    for line in lines {
        assert!(
            line.points
                .iter()
                .all(|(x, y)| x.is_finite() && y.is_finite()),
            "a line holds a point that is not finite: {line:?}"
        );
    }
    let (width, margin) = (width_px as usize, MARGIN_PX as usize);
    let (columns, rows) = (width_px - 2 * MARGIN_PX, height_px - 2 * MARGIN_PX);
    let (p, q) = (f64::from(columns), f64::from(rows));
    let first_x = (x_min / x_step).ceil();
    let x_lines = (x_max / x_step).floor() - first_x + 1.0;
    let first_y = (y_min / y_step).ceil();
    let y_lines = (y_max / y_step).floor() - first_y + 1.0;
    assert!(
        x_lines <= p && y_lines <= q,
        "{x_lines} vertical and {y_lines} horizontal lines: more grid lines than \
         the {columns} columns or {rows} rows"
    );

    let u_of = |x: f64| (x - x_min) / x_range * p;
    let v_of = |y: f64| (y_max - y) / y_range * q;
    // The pixel of a position within the plot, `[0, P] × [0, Q]`.
    let column = |u: f64| {
        let c = u.floor();
        if c < p {
            c as usize
        } else {
            columns as usize - 1
        }
    };
    let row = |v: f64| {
        let r = v.floor();
        if r < q { r as usize } else { rows as usize - 1 }
    };
    let mut pixels = vec![BACKGROUND; width * height_px as usize];
    let mut set = |c: usize, r: usize, colour: Rgb8| {
        pixels[(margin + r) * width + margin + c] = colour;
    };

    // 1. Grid lines.
    for j in 0..x_lines.max(0.0) as usize {
        let x = (first_x + j as f64) * x_step;
        if x > x_max {
            break;
        }
        let c = column(u_of(x));
        for r in 0..rows as usize {
            set(c, r, GRID);
        }
    }
    for j in 0..y_lines.max(0.0) as usize {
        let y = (first_y + j as f64) * y_step;
        if y > y_max {
            break;
        }
        let r = row(v_of(y));
        for c in 0..columns as usize {
            set(c, r, GRID);
        }
    }

    // 2. The lines.
    let mut dot = |u: f64, v: f64, colour: Rgb8| {
        let (c, r) = (column(u), row(v));
        for (dc, dr) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            if c + dc < columns as usize && r + dr < rows as usize {
                set(c + dc, r + dr, colour);
            }
        }
    };
    let inside = |u: f64, v: f64| (0.0..=p).contains(&u) && (0.0..=q).contains(&v);
    for line in lines {
        let positions: Vec<(f64, f64)> = line
            .points
            .iter()
            .map(|&(x, y)| (u_of(x), v_of(y)))
            .collect();
        if let &[(u, v)] = positions.as_slice() {
            if inside(u, v) {
                dot(u, v, line.colour);
            }
            continue;
        }
        for pair in positions.windows(2) {
            let Some(((u0, v0), (u1, v1))) = clip(pair[0], pair[1], p, q) else {
                continue;
            };
            let (du, dv) = (u1 - u0, v1 - v0);
            let n = du.abs().max(dv.abs()).ceil();
            let steps = if n < 1.0 { 1 } else { n as usize };
            let n = steps as f64;
            for k in 0..=steps {
                let k = k as f64;
                dot(u0 + k * du / n, v0 + k * dv / n, line.colour);
            }
        }
    }

    // 3. Axis lines, outside the plot: below it and left of it.
    let bottom = (margin + rows as usize) * width;
    for x in margin - 1..margin + columns as usize {
        pixels[bottom + x] = AXIS;
    }
    for y in margin..=margin + rows as usize {
        pixels[y * width + margin - 1] = AXIS;
    }
    pixels
}

/// The part of the segment from `a` to `b` within `[0, p] × [0, q]`
/// (Liang–Barsky), or none if it misses the rectangle.
fn clip(a: (f64, f64), b: (f64, f64), p: f64, q: f64) -> Option<((f64, f64), (f64, f64))> {
    let (du, dv) = (b.0 - a.0, b.1 - a.1);
    let (mut t0, mut t1) = (0.0, 1.0);
    for (along, room) in [(-du, a.0), (du, p - a.0), (-dv, a.1), (dv, q - a.1)] {
        if along == 0.0 {
            if room < 0.0 {
                return None;
            }
        } else {
            let t = room / along;
            if along < 0.0 {
                if t > t0 {
                    t0 = t;
                }
            } else if t < t1 {
                t1 = t;
            }
        }
    }
    if t0 > t1 {
        return None;
    }
    let at = |t: f64| (a.0 + t * du, a.1 + t * dv);
    Some((at(t0), at(t1)))
}

#[cfg(test)]
mod tests;
