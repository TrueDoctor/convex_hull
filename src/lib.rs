use kurbo::{CubicBez, ParamCurve, ParamCurveCurvature, ParamCurveDeriv, Point, Vec2};
use poly_cool::PolyDyn;

const TOL: f64 = 1e-10;

#[derive(Clone, Debug)]
pub struct MonotoneArc {
    pub bezier: CubicBez,
    pub theta_start: f64,
    pub theta_end: f64,
    pub convex_outward: bool,
    /// Index of the original spline segment this arc came from
    pub original_segment: usize,
    /// Parameter range within the original segment
    pub original_t_start: f64,
    pub original_t_end: f64,
}

#[derive(Clone, Debug)]
pub enum HullSegment {
    Arc {
        arc_index: usize,
        t_start: f64,
        t_end: f64,
    },
    Line {
        start: Point,
        end: Point,
        arc1_index: usize,
        t1: f64,
        arc2_index: usize,
        t2: f64,
    },
}

#[derive(Clone, Debug)]
struct Bitangent {
    arc_i: usize,
    t_i: f64,
    arc_j: usize,
    t_j: f64,
    point_i: Point,
    point_j: Point,
}

// ─── Step 0: Inflection Split ───

pub fn split_at_inflections(segments: &[CubicBez]) -> Vec<MonotoneArc> {
    let mut arcs = Vec::new();
    for (seg_idx, cb) in segments.iter().enumerate() {
        let inflections = cb.inflections();
        let mut cuts: Vec<f64> = vec![0.0];
        cuts.extend(inflections.iter().filter(|&&t| t > TOL && t < 1.0 - TOL));
        cuts.push(1.0);

        for w in cuts.windows(2) {
            let (t0, t1) = (w[0], w[1]);
            if (t1 - t0) < TOL {
                continue;
            }
            let sub = cb.subsegment(t0..t1);
            let mid_t = (t0 + t1) / 2.0;
            // kurbo uses d2.cross(d) which is -standard; for CCW curves, convex-outward = negative
            let convex = cb.curvature(mid_t) < 0.0;

            let theta_s = tangent_angle(&sub, 0.0);
            let theta_e = tangent_angle_continuous(&sub, 1.0, theta_s);

            arcs.push(MonotoneArc {
                bezier: sub,
                theta_start: theta_s,
                theta_end: theta_e,
                convex_outward: convex,
                original_segment: seg_idx,
                original_t_start: t0,
                original_t_end: t1,
            });
        }
    }
    arcs
}

// ─── Step 1: Gauss Map ───

fn tangent_angle(cb: &CubicBez, t: f64) -> f64 {
    let d = cb.deriv().eval(t).to_vec2();
    d.y.atan2(d.x)
}

/// Compute tangent angle continuous with a reference angle (no wrapping jumps)
fn tangent_angle_continuous(cb: &CubicBez, t: f64, reference: f64) -> f64 {
    let raw = tangent_angle(cb, t);
    unwrap_angle(raw, reference)
}

fn unwrap_angle(angle: f64, reference: f64) -> f64 {
    let mut a = angle;
    while a - reference > std::f64::consts::PI {
        a -= 2.0 * std::f64::consts::PI;
    }
    while a - reference < -std::f64::consts::PI {
        a += 2.0 * std::f64::consts::PI;
    }
    a
}

impl MonotoneArc {
    fn theta_min(&self) -> f64 {
        self.theta_start.min(self.theta_end)
    }
    fn theta_max(&self) -> f64 {
        self.theta_start.max(self.theta_end)
    }
}

// ─── Step 3a: Candidate Pair Matching ───

pub fn find_candidate_pairs(arcs: &[MonotoneArc]) -> Vec<(usize, usize)> {
    use std::f64::consts::PI;

    #[derive(Clone, Debug)]
    struct Event {
        angle: f64,
        arc_index: usize,
        is_start: bool,
    }

    let convex_indices: Vec<usize> = arcs
        .iter()
        .enumerate()
        .filter(|(_, a)| a.convex_outward)
        .map(|(i, _)| i)
        .collect();

    // Normalize all intervals to [0, 2π), then duplicate with +2π offset
    // to handle circular wraparound in a single linear sweep.
    let mut events = Vec::new();
    for &i in &convex_indices {
        let a = &arcs[i];
        let mut lo = a.theta_min();
        let mut hi = a.theta_max();
        // Normalize to [0, 2π)
        while lo < 0.0 {
            lo += 2.0 * PI;
            hi += 2.0 * PI;
        }
        while lo >= 2.0 * PI {
            lo -= 2.0 * PI;
            hi -= 2.0 * PI;
        }

        // Add the interval and its +2π duplicate
        for offset in [0.0, 2.0 * PI] {
            events.push(Event {
                angle: lo + offset,
                arc_index: i,
                is_start: true,
            });
            events.push(Event {
                angle: hi + offset,
                arc_index: i,
                is_start: false,
            });
        }
    }

    events.sort_by(|a, b| {
        a.angle
            .partial_cmp(&b.angle)
            .unwrap()
            .then_with(|| b.is_start.cmp(&a.is_start))
    });

    let mut active: Vec<usize> = Vec::new();
    let mut pairs = Vec::new();

    for event in &events {
        if event.is_start {
            for &other in &active {
                if other == event.arc_index {
                    continue;
                }
                let (a, b) = if event.arc_index < other {
                    (event.arc_index, other)
                } else {
                    (other, event.arc_index)
                };
                pairs.push((a, b));
            }
            active.push(event.arc_index);
        } else {
            if let Some(pos) = active.iter().position(|&x| x == event.arc_index) {
                active.remove(pos);
            }
        }
    }

    pairs.sort();
    pairs.dedup();
    pairs
}

// ─── Step 3b: Polynomial Bitangent Solve ───

/// Power basis coefficients for γ(t) = d0 + d1·t + d2·t² + d3·t³
fn curve_power_basis(cb: &CubicBez) -> [Vec2; 4] {
    let p0 = cb.p0.to_vec2();
    let p1 = cb.p1.to_vec2();
    let p2 = cb.p2.to_vec2();
    let p3 = cb.p3.to_vec2();
    let d0 = p0;
    let d1 = 3.0 * (p1 - p0);
    let d2 = 3.0 * (p0 - 2.0 * p1 + p2);
    let d3 = -p0 + 3.0 * p1 - 3.0 * p2 + p3;
    [d0, d1, d2, d3]
}

/// Power basis coefficients for γ'(t) = c0 + c1·t + c2·t²
fn deriv_power_basis(cb: &CubicBez) -> [Vec2; 3] {
    let p0 = cb.p0.to_vec2();
    let p1 = cb.p1.to_vec2();
    let p2 = cb.p2.to_vec2();
    let p3 = cb.p3.to_vec2();
    let q0 = 3.0 * (p1 - p0);
    let q1 = 3.0 * (p2 - p1);
    let q2 = 3.0 * (p3 - p2);
    let c0 = q0;
    let c1 = 2.0 * (q1 - q0);
    let c2 = q0 - 2.0 * q1 + q2;
    [c0, c1, c2]
}

/// Multiply two univariate polynomials given as coefficient slices.
fn poly_mul(a: &[f64], b: &[f64]) -> Vec<f64> {
    if a.is_empty() || b.is_empty() {
        return vec![];
    }
    let mut result = vec![0.0; a.len() + b.len() - 1];
    for (i, &ai) in a.iter().enumerate() {
        for (j, &bj) in b.iter().enumerate() {
            result[i + j] += ai * bj;
        }
    }
    result
}

fn poly_add(a: &[f64], b: &[f64]) -> Vec<f64> {
    let len = a.len().max(b.len());
    let mut result = vec![0.0; len];
    for (i, &v) in a.iter().enumerate() {
        result[i] += v;
    }
    for (i, &v) in b.iter().enumerate() {
        result[i] += v;
    }
    result
}

fn poly_sub(a: &[f64], b: &[f64]) -> Vec<f64> {
    let len = a.len().max(b.len());
    let mut result = vec![0.0; len];
    for (i, &v) in a.iter().enumerate() {
        result[i] += v;
    }
    for (i, &v) in b.iter().enumerate() {
        result[i] -= v;
    }
    result
}

fn poly_scale(a: &[f64], s: f64) -> Vec<f64> {
    a.iter().map(|&c| c * s).collect()
}

/// Build the two bivariate polynomial equations for bitangent conditions.
///
/// Returns (eq1_coeffs, eq2_coeffs) where each is a Vec of coefficient polynomials in t1,
/// indexed by power of t2. So eq[k] is the polynomial coefficient of t2^k.
///
/// Eq 1: γ'_i(t1) × γ'_j(t2) = 0
///   = γ'_ix(t1) · γ'_jy(t2) - γ'_iy(t1) · γ'_jx(t2)
///
/// Eq 2: γ'_i(t1) × (γ_j(t2) - γ_i(t1)) = 0
fn build_bitangent_system(arc_i: &CubicBez, arc_j: &CubicBez) -> (Vec<Vec<f64>>, Vec<Vec<f64>>) {
    let di = deriv_power_basis(arc_i); // [c0, c1, c2] Vec2
    let dj = deriv_power_basis(arc_j); // [c0, c1, c2] Vec2
    let gi = curve_power_basis(arc_i); // [d0, d1, d2, d3] Vec2
    let gj = curve_power_basis(arc_j); // [d0, d1, d2, d3] Vec2

    // Extract x,y components as coefficient arrays in their respective parameter
    let dix: Vec<f64> = di.iter().map(|v| v.x).collect(); // poly in t1
    let diy: Vec<f64> = di.iter().map(|v| v.y).collect();
    let djx: Vec<f64> = dj.iter().map(|v| v.x).collect(); // poly in t2
    let djy: Vec<f64> = dj.iter().map(|v| v.y).collect();
    let gix: Vec<f64> = gi.iter().map(|v| v.x).collect(); // poly in t1
    let giy: Vec<f64> = gi.iter().map(|v| v.y).collect();
    let gjx: Vec<f64> = gj.iter().map(|v| v.x).collect(); // poly in t2
    let gjy: Vec<f64> = gj.iter().map(|v| v.y).collect();

    // Eq 1: sum over (k_t2) of coeff_t1_poly(t1) * t2^k_t2
    // = dix(t1) * djy(t2) - diy(t1) * djx(t2)
    // dix(t1) * djy(t2): for each power k of t2, coefficient is dix(t1) * djy[k]
    let mut eq1 = vec![vec![0.0]; 1]; // will grow
    let max_t2_eq1 = djy.len().max(djx.len());
    eq1.resize(max_t2_eq1, vec![]);
    for k in 0..djy.len() {
        eq1[k] = poly_scale(&dix, djy[k]);
    }
    for k in 0..djx.len() {
        let term = poly_scale(&diy, djx[k]);
        if eq1[k].is_empty() {
            eq1[k] = poly_scale(&term, -1.0);
        } else {
            eq1[k] = poly_sub(&eq1[k], &term);
        }
    }

    // Eq 2: dix(t1) * (gjy(t2) - giy(t1)) - diy(t1) * (gjx(t2) - gix(t1))
    // = dix(t1)*gjy(t2) - dix(t1)*giy(t1) - diy(t1)*gjx(t2) + diy(t1)*gix(t1)
    let max_t2_eq2 = gjy.len().max(gjx.len());
    let mut eq2: Vec<Vec<f64>> = vec![vec![]; max_t2_eq2];

    // Term: dix(t1) * gjy[k] * t2^k
    for k in 0..gjy.len() {
        eq2[k] = poly_add(&eq2[k], &poly_scale(&dix, gjy[k]));
    }
    // Term: -diy(t1) * gjx[k] * t2^k
    for k in 0..gjx.len() {
        eq2[k] = poly_sub(&eq2[k], &poly_scale(&diy, gjx[k]));
    }
    // Term: -dix(t1) * giy(t1) + diy(t1) * gix(t1)  → pure t1 term (t2^0)
    let pure_t1 = poly_sub(&poly_mul(&diy, &gix), &poly_mul(&dix, &giy));
    eq2[0] = poly_add(&eq2[0], &pure_t1);

    (eq1, eq2)
}

/// Compute the Sylvester resultant of two bivariate polynomials w.r.t. t2.
///
/// f has degree m in t2, g has degree n in t2.
/// Coefficients of t2^k are polynomials in t1.
/// Result is a polynomial in t1.
fn sylvester_resultant(f: &[Vec<f64>], g: &[Vec<f64>]) -> Vec<f64> {
    let m = f.len() - 1; // degree of f in t2
    let n = g.len() - 1; // degree of g in t2
    let size = m + n;

    // Build the Sylvester matrix: size × size
    // Rows 0..n-1: f shifted by t2^(n-1-i)
    // Rows n..n+m-1: g shifted by t2^(m-1-i)
    //
    // Entry (i, j) is a polynomial in t1.
    let mut matrix: Vec<Vec<Vec<f64>>> = vec![vec![vec![]; size]; size];

    // n rows from f (degree m polynomial, shifted)
    for i in 0..n {
        for k in 0..=m {
            let col = i + k;
            if col < size {
                matrix[i][col] = f[m - k].clone();
            }
        }
    }

    // m rows from g (degree n polynomial, shifted)
    for i in 0..m {
        for k in 0..=n {
            let col = i + k;
            if col < size {
                matrix[n + i][col] = g[n - k].clone();
            }
        }
    }

    // Compute determinant using Bareiss-like fraction-free elimination
    poly_matrix_determinant(&mut matrix, size)
}

/// Fraction-free Gaussian elimination (Bareiss algorithm) for a matrix of polynomials.
fn poly_matrix_determinant(matrix: &mut Vec<Vec<Vec<f64>>>, n: usize) -> Vec<f64> {
    let mut prev_pivot = vec![1.0]; // "1" polynomial

    for col in 0..n {
        // Find pivot row
        let mut pivot_row = None;
        for row in col..n {
            if !is_zero_poly(&matrix[row][col]) {
                pivot_row = Some(row);
                break;
            }
        }

        let pivot_row = match pivot_row {
            Some(r) => r,
            None => return vec![0.0], // singular
        };

        if pivot_row != col {
            matrix.swap(pivot_row, col);
        }

        let pivot = matrix[col][col].clone();

        for row in (col + 1)..n {
            for j in (col + 1)..n {
                // matrix[row][j] = (pivot * matrix[row][j] - matrix[row][col] * matrix[col][j]) / prev_pivot
                let term1 = poly_mul(&pivot, &matrix[row][j]);
                let term2 = poly_mul(&matrix[row][col], &matrix[col][j]);
                let num = poly_sub(&term1, &term2);
                matrix[row][j] = poly_div_exact(&num, &prev_pivot);
            }
            matrix[row][col] = vec![0.0];
        }

        prev_pivot = pivot;
    }

    matrix[n - 1][n - 1].clone()
}

fn is_zero_poly(p: &[f64]) -> bool {
    p.is_empty() || p.iter().all(|&c| c.abs() < 1e-20)
}

/// Exact polynomial division (for Bareiss algorithm where division is exact).
fn poly_div_exact(num: &[f64], den: &[f64]) -> Vec<f64> {
    if is_zero_poly(num) {
        return vec![0.0];
    }

    let den_trimmed = trim_poly(den);
    let num_trimmed = trim_poly(num);

    if den_trimmed.len() == 1 {
        // Scalar division
        return poly_scale(&num_trimmed, 1.0 / den_trimmed[0]);
    }

    if num_trimmed.len() < den_trimmed.len() {
        // This shouldn't happen in exact division, but handle gracefully
        return vec![0.0];
    }

    // Polynomial long division
    let mut remainder = num_trimmed.to_vec();
    let mut quotient = vec![0.0; remainder.len() - den_trimmed.len() + 1];
    let lead_den = *den_trimmed.last().unwrap();

    for i in (0..quotient.len()).rev() {
        let idx = i + den_trimmed.len() - 1;
        let coeff = remainder[idx] / lead_den;
        quotient[i] = coeff;
        for (j, &d) in den_trimmed.iter().enumerate() {
            remainder[i + j] -= coeff * d;
        }
    }

    trim_poly(&quotient).to_vec()
}

fn trim_poly(p: &[f64]) -> &[f64] {
    let mut len = p.len();
    while len > 1 && p[len - 1].abs() < 1e-20 {
        len -= 1;
    }
    &p[..len]
}

/// Find bitangent parameters for a candidate pair of arcs.
fn solve_bitangent_pair(arcs: &[MonotoneArc], arc_i: usize, arc_j: usize) -> Vec<Bitangent> {
    let cb_i = &arcs[arc_i].bezier;
    let cb_j = &arcs[arc_j].bezier;

    let (eq1, eq2) = build_bitangent_system(cb_i, cb_j);
    let resultant = sylvester_resultant(&eq1, &eq2);

    let trimmed = trim_poly(&resultant);
    if is_zero_poly(trimmed) {
        return vec![];
    }

    let result_poly = PolyDyn::new(trimmed.iter().copied());
    let t1_roots = result_poly.roots_between(0.0, 1.0, TOL);

    let mut bitangents = Vec::new();

    for &t1 in &t1_roots {
        let t2_roots = back_substitute_t2(&eq1, t1);
        for t2 in t2_roots {
            if t2 >= -TOL && t2 <= 1.0 + TOL {
                let t2c = t2.clamp(0.0, 1.0);
                let t1c = t1.clamp(0.0, 1.0);

                let residual = eval_bivariate(&eq2, t1c, t2c);
                // eq2 is γ'(t₁) × (γ(t₂) - γ(t₁)), which scales as O(L²)
                // where L is the coordinate magnitude. Use relative tolerance.
                let d = cb_i.deriv().eval(t1c);
                let disp = cb_j.eval(t2c) - cb_i.eval(t1c);
                let d_mag = (d.x * d.x + d.y * d.y).sqrt();
                let disp_mag = (disp.x * disp.x + disp.y * disp.y).sqrt();
                let scale = d_mag * disp_mag;
                if residual.abs() < 1e-6 * scale.max(1.0) {
                    bitangents.push(Bitangent {
                        arc_i,
                        t_i: t1c,
                        arc_j,
                        t_j: t2c,
                        point_i: cb_i.eval(t1c),
                        point_j: cb_j.eval(t2c),
                    });
                }
            }
        }
    }

    bitangents
}

/// Evaluate a bivariate polynomial (represented as coeffs of t2 powers, each a poly in t1).
fn eval_bivariate(eq: &[Vec<f64>], t1: f64, t2: f64) -> f64 {
    let mut result = 0.0;
    let mut t2_pow = 1.0;
    for coeffs_t1 in eq {
        let val = eval_poly(coeffs_t1, t1);
        result += val * t2_pow;
        t2_pow *= t2;
    }
    result
}

fn eval_poly(coeffs: &[f64], t: f64) -> f64 {
    if coeffs.is_empty() {
        return 0.0;
    }
    // Horner's method
    let mut result = coeffs[coeffs.len() - 1];
    for i in (0..coeffs.len() - 1).rev() {
        result = result * t + coeffs[i];
    }
    result
}

/// Given equation 1 (tangent parallelism) evaluated at a known t1,
/// solve for t2 from the resulting univariate polynomial.
/// Returns ALL valid roots in [0, 1].
fn back_substitute_t2(eq1: &[Vec<f64>], t1: f64) -> Vec<f64> {
    let coeffs: Vec<f64> = eq1.iter().map(|c| eval_poly(c, t1)).collect();

    let trimmed = trim_poly(&coeffs);
    if is_zero_poly(trimmed) {
        return vec![];
    }

    let p = PolyDyn::new(trimmed.iter().copied());
    p.roots_between(0.0, 1.0, TOL)
}

// ─── Step 4: Validate Bitangents ───

/// Validate that a bitangent is a supporting line: the entire curve lies on
/// one side of the line through the two contact points.
fn validate_bitangent(bitangent: &Bitangent, arcs: &[MonotoneArc]) -> bool {
    is_supporting_line(bitangent.point_i, bitangent.point_j, arcs)
}

/// Check that the entire curve lies on one side of the line through p1 and p2.
fn is_supporting_line(p1: Point, p2: Point, arcs: &[MonotoneArc]) -> bool {
    let dir = p2 - p1;
    let normal = Vec2::new(-dir.y, dir.x);
    if normal.hypot() < 1e-12 {
        return false;
    }

    let mut seen_positive = false;
    let mut seen_negative = false;

    for arc in arcs {
        if !check_side(
            &arc.bezier,
            p1,
            normal,
            &mut seen_positive,
            &mut seen_negative,
            0,
        ) {
            return false;
        }
    }
    true
}

fn check_side(
    cb: &CubicBez,
    line_point: Point,
    normal: Vec2,
    seen_positive: &mut bool,
    seen_negative: &mut bool,
    depth: usize,
) -> bool {
    let mut has_pos = false;
    let mut has_neg = false;
    for cp in [cb.p0, cb.p1, cb.p2, cb.p3] {
        let d = (cp - line_point).dot(normal);
        if d > 1e-8 {
            has_pos = true;
        }
        if d < -1e-8 {
            has_neg = true;
        }
    }

    if has_pos && has_neg {
        // Control polygon straddles the line — subdivide to get tighter bounds
        if depth > 20 {
            return true;
        }
        let left = cb.subsegment(0.0..0.5);
        let right = cb.subsegment(0.5..1.0);
        return check_side(
            &left,
            line_point,
            normal,
            seen_positive,
            seen_negative,
            depth + 1,
        ) && check_side(
            &right,
            line_point,
            normal,
            seen_positive,
            seen_negative,
            depth + 1,
        );
    }

    // All control points on one side (or on the line)
    if has_pos {
        *seen_positive = true;
    }
    if has_neg {
        *seen_negative = true;
    }

    !(*seen_positive && *seen_negative)
}

// ─── Step 5: Resolve Intersecting Bitangents ───

/// Test if two line segments (p1→p2) and (p3→p4) properly intersect
/// (cross each other, not just share an endpoint).
fn segments_intersect(p1: Point, p2: Point, p3: Point, p4: Point) -> bool {
    let d1 = p2 - p1;
    let d2 = p4 - p3;
    let cross = d1.x * d2.y - d1.y * d2.x;
    if cross.abs() < 1e-12 {
        return false; // parallel
    }
    let d = p3 - p1;
    let t = (d.x * d2.y - d.y * d2.x) / cross;
    let u = (d.x * d1.y - d.y * d1.x) / cross;
    // Strictly interior intersection (exclude endpoints where adjacent bitangents share points)
    let eps = 1e-8;
    t > eps && t < 1.0 - eps && u > eps && u < 1.0 - eps
}

/// Iteratively resolve intersecting bitangent lines.
///
/// When two bitangent lines cross, replace them with a single bitangent that
/// bridges the combined gap. The merged bitangent connects the "outer" pair
/// of contact arcs (first and last in ring order among the 4 contacts).
fn resolve_intersections(arcs: &[MonotoneArc], bitangents: &mut Vec<Bitangent>, debug: bool) {
    const MAX_ITERATIONS: usize = 50;
    let n = arcs.len();

    for iteration in 0..MAX_ITERATIONS {
        if bitangents.len() < 2 {
            break;
        }

        let mut found = false;
        for k in 0..bitangents.len() {
            for k2 in (k + 1)..bitangents.len() {
                let bt1 = &bitangents[k];
                let bt2 = &bitangents[k2];

                if segments_intersect(bt1.point_i, bt1.point_j, bt2.point_i, bt2.point_j) {
                    if debug {
                        eprintln!(
                            "=== INTERSECTION iter={} between bt[{}] and bt[{}] ===",
                            iteration, k, k2
                        );
                        eprintln!(
                            "  bt[{}]: arc({},{}) t=({:.4},{:.4}) pi=({:.4},{:.4}) pj=({:.4},{:.4})",
                            k,
                            bt1.arc_i,
                            bt1.arc_j,
                            bt1.t_i,
                            bt1.t_j,
                            bt1.point_i.x,
                            bt1.point_i.y,
                            bt1.point_j.x,
                            bt1.point_j.y,
                        );
                        eprintln!(
                            "  bt[{}]: arc({},{}) t=({:.4},{:.4}) pi=({:.4},{:.4}) pj=({:.4},{:.4})",
                            k2,
                            bt2.arc_i,
                            bt2.arc_j,
                            bt2.t_i,
                            bt2.t_j,
                            bt2.point_i.x,
                            bt2.point_i.y,
                            bt2.point_j.x,
                            bt2.point_j.y,
                        );
                    }

                    // Collect the 4 contact arc positions and sort by ring position
                    let mut contacts: Vec<(usize, f64)> = vec![
                        (bt1.arc_i, bt1.t_i),
                        (bt1.arc_j, bt1.t_j),
                        (bt2.arc_i, bt2.t_i),
                        (bt2.arc_j, bt2.t_j),
                    ];
                    contacts
                        .sort_by(|a, b| a.0.cmp(&b.0).then_with(|| a.1.partial_cmp(&b.1).unwrap()));

                    // The outer pair is the one with the largest gap between them
                    // (going the short way around the ring). Find the pair with
                    // the largest gap in the ring between consecutive sorted contacts.
                    let mut max_gap = 0.0_f64;
                    let mut gap_after = 0; // the index in contacts after which the max gap is
                    for ci in 0..4 {
                        let ci_next = (ci + 1) % 4;
                        let gap = if contacts[ci_next].0 > contacts[ci].0 {
                            (contacts[ci_next].0 - contacts[ci].0) as f64
                                + (contacts[ci_next].1 - contacts[ci].1)
                        } else if contacts[ci_next].0 == contacts[ci].0 {
                            contacts[ci_next].1 - contacts[ci].1
                        } else {
                            // wrap around
                            (n - contacts[ci].0 + contacts[ci_next].0) as f64
                                + (contacts[ci_next].1 - contacts[ci].1)
                        };
                        if gap > max_gap {
                            max_gap = gap;
                            gap_after = ci;
                        }
                    }

                    // The outer pair straddles the largest gap
                    let outer_a = contacts[gap_after];
                    let outer_b = contacts[(gap_after + 1) % 4];

                    if debug {
                        eprintln!(
                            "  Merging: solve bitangent between arc {} and arc {}",
                            outer_a.0, outer_b.0
                        );
                    }

                    // Remove the two intersecting bitangents (higher index first)
                    bitangents.remove(k2);
                    bitangents.remove(k);

                    // Solve for replacement bitangent between the wider gap
                    let candidates = solve_bitangent_pair(arcs, outer_a.0, outer_b.0);
                    for bt in candidates {
                        if is_supporting_line(bt.point_i, bt.point_j, arcs) {
                            if debug {
                                eprintln!(
                                    "  Replacement: arc({},{}) t=({:.4},{:.4}) pi=({:.4},{:.4}) pj=({:.4},{:.4})",
                                    bt.arc_i,
                                    bt.arc_j,
                                    bt.t_i,
                                    bt.t_j,
                                    bt.point_i.x,
                                    bt.point_i.y,
                                    bt.point_j.x,
                                    bt.point_j.y,
                                );
                            }
                            bitangents.push(bt);
                        }
                    }

                    found = true;
                    break;
                }
            }
            if found {
                break;
            }
        }

        if !found {
            break;
        }
    }
}

// ─── Step 6: Walk-Based Hull Assembly ───

/// Find the point with maximum x across all arcs. Returns (arc_index, t, point).
fn find_rightmost_point(arcs: &[MonotoneArc]) -> (usize, f64, Point) {
    let mut best_arc = 0;
    let mut best_t = 0.0;
    let mut best_point = arcs[0].bezier.eval(0.0);

    for (i, arc) in arcs.iter().enumerate() {
        // For a cubic bezier, find x-extrema by solving dx/dt = 0
        let cb = &arc.bezier;
        let d = deriv_power_basis(cb);
        // dx/dt = d[0].x + d[1].x * t + d[2].x * t^2
        // This is a quadratic in t
        let a_coeff = d[2].x;
        let b_coeff = d[1].x;
        let c_coeff = d[0].x;

        let mut candidates = vec![0.0, 1.0];
        if a_coeff.abs() > 1e-15 {
            let disc = b_coeff * b_coeff - 4.0 * a_coeff * c_coeff;
            if disc >= 0.0 {
                let sqrt_disc = disc.sqrt();
                let t1 = (-b_coeff + sqrt_disc) / (2.0 * a_coeff);
                let t2 = (-b_coeff - sqrt_disc) / (2.0 * a_coeff);
                if t1 > TOL && t1 < 1.0 - TOL {
                    candidates.push(t1);
                }
                if t2 > TOL && t2 < 1.0 - TOL {
                    candidates.push(t2);
                }
            }
        } else if b_coeff.abs() > 1e-15 {
            let t1 = -c_coeff / b_coeff;
            if t1 > TOL && t1 < 1.0 - TOL {
                candidates.push(t1);
            }
        }

        for &t in &candidates {
            let pt = cb.eval(t);
            if pt.x > best_point.x {
                best_arc = i;
                best_t = t;
                best_point = pt;
            }
        }
    }

    (best_arc, best_t, best_point)
}

/// A contact event: one endpoint of a bitangent on the arc ring.
#[derive(Clone, Debug)]
struct ContactEvent {
    arc_index: usize,
    t: f64,
    bt_index: usize,
    is_i_side: bool, // true if this is the (arc_i, t_i) side of the bitangent
}

/// Walk-based hull assembly. Determines bitangent orientation during the walk.
fn assemble_hull(arcs: &[MonotoneArc], bitangents: &[Bitangent], debug: bool) -> Vec<HullSegment> {
    if bitangents.is_empty() {
        return arcs
            .iter()
            .enumerate()
            .filter(|(_, a)| a.convex_outward)
            .map(|(i, _)| HullSegment::Arc {
                arc_index: i,
                t_start: 0.0,
                t_end: 1.0,
            })
            .collect();
    }

    let n = arcs.len();

    // Build sorted contact events
    let mut contacts: Vec<ContactEvent> = Vec::new();
    for (bi, bt) in bitangents.iter().enumerate() {
        contacts.push(ContactEvent {
            arc_index: bt.arc_i,
            t: bt.t_i,
            bt_index: bi,
            is_i_side: true,
        });
        contacts.push(ContactEvent {
            arc_index: bt.arc_j,
            t: bt.t_j,
            bt_index: bi,
            is_i_side: false,
        });
    }
    contacts.sort_by(|a, b| {
        a.arc_index
            .cmp(&b.arc_index)
            .then_with(|| a.t.partial_cmp(&b.t).unwrap())
    });

    // Find starting point: rightmost point on any convex arc (guaranteed on hull)
    let (start_arc, start_t, _start_point) = find_rightmost_point(arcs);

    if debug {
        eprintln!("=== WALK: start at arc {} t={:.4} ===", start_arc, start_t);
    }

    let mut segments = Vec::new();
    let mut cur_arc = start_arc;
    let mut cur_t = start_t;
    let mut used_bitangents = vec![false; bitangents.len()];
    let max_steps = n * 2 + bitangents.len() * 2 + 10; // safety bound

    for _step in 0..max_steps {
        // Find the next contact event ahead of (cur_arc, cur_t) walking forward
        let next_contact = find_next_contact(&contacts, cur_arc, cur_t, n, &used_bitangents);

        match next_contact {
            Some(contact) => {
                // Emit arc segments from current position to the contact point
                emit_arc_segments(
                    &mut segments,
                    arcs,
                    cur_arc,
                    cur_t,
                    contact.arc_index,
                    contact.t,
                );

                // Mark this bitangent as used
                used_bitangents[contact.bt_index] = true;

                // Jump to the other side of the bitangent
                let bt = &bitangents[contact.bt_index];
                let (jump_arc, jump_t, jump_from_point, jump_to_point) = if contact.is_i_side {
                    (bt.arc_j, bt.t_j, bt.point_i, bt.point_j)
                } else {
                    (bt.arc_i, bt.t_i, bt.point_j, bt.point_i)
                };

                if debug {
                    eprintln!(
                        "  WALK: depart arc{}@{:.4} -> arrive arc{}@{:.4} (bt {})",
                        contact.arc_index, contact.t, jump_arc, jump_t, contact.bt_index
                    );
                }

                // Emit the bitangent line segment
                segments.push(HullSegment::Line {
                    start: jump_from_point,
                    end: jump_to_point,
                    arc1_index: contact.arc_index,
                    t1: contact.t,
                    arc2_index: jump_arc,
                    t2: jump_t,
                });

                cur_arc = jump_arc;
                cur_t = jump_t;

                // Check if we've returned to the start
                if cur_arc == start_arc && (cur_t - start_t).abs() < 1e-8 {
                    break;
                }
            }
            None => {
                // No more contacts ahead — emit arcs back to start and finish
                emit_arc_segments(&mut segments, arcs, cur_arc, cur_t, start_arc, start_t);
                break;
            }
        }
    }

    segments
}

/// Find the next unused contact event after (cur_arc, cur_t) walking forward around the ring.
fn find_next_contact(
    contacts: &[ContactEvent],
    cur_arc: usize,
    cur_t: f64,
    n_arcs: usize,
    used: &[bool],
) -> Option<ContactEvent> {
    // Search forward from (cur_arc, cur_t), wrapping around the full ring
    // We need to find the contact that comes first when walking forward.
    let mut best: Option<(f64, &ContactEvent)> = None; // (distance, contact)

    for c in contacts {
        if used[c.bt_index] {
            continue;
        }

        // Compute forward distance from (cur_arc, cur_t) to (c.arc_index, c.t)
        let dist = ring_distance(cur_arc, cur_t, c.arc_index, c.t, n_arcs);
        if dist < TOL {
            continue;
        } // skip contacts at the current position

        match &best {
            Some((best_dist, _)) => {
                if dist < *best_dist {
                    best = Some((dist, c));
                }
            }
            None => {
                best = Some((dist, c));
            }
        }
    }

    best.map(|(_, c)| c.clone())
}

/// Compute forward distance from (arc1, t1) to (arc2, t2) on the arc ring.
fn ring_distance(arc1: usize, t1: f64, arc2: usize, t2: f64, n_arcs: usize) -> f64 {
    if arc1 == arc2 {
        let dt = t2 - t1;
        if dt > TOL {
            return dt;
        }
        // Wrap around the full ring
        return (n_arcs as f64) - t1 + t2;
    }
    let arc_diff = if arc2 > arc1 {
        arc2 - arc1
    } else {
        n_arcs - arc1 + arc2
    };
    (arc_diff as f64) - t1 + t2
}

/// Emit arc hull segments walking forward from (arc_from, t_from) to (arc_to, t_to),
/// following only convex arcs.
fn emit_arc_segments(
    segments: &mut Vec<HullSegment>,
    arcs: &[MonotoneArc],
    arc_from: usize,
    t_from: f64,
    arc_to: usize,
    t_to: f64,
) {
    let n = arcs.len();
    if arc_from == arc_to {
        if t_to > t_from + TOL {
            segments.push(HullSegment::Arc {
                arc_index: arc_from,
                t_start: t_from,
                t_end: t_to,
            });
        }
        return;
    }

    // Emit remainder of starting arc
    if t_from < 1.0 - TOL {
        segments.push(HullSegment::Arc {
            arc_index: arc_from,
            t_start: t_from,
            t_end: 1.0,
        });
    }

    // Emit full intermediate arcs (convex only, skip concave)
    let mut idx = (arc_from + 1) % n;
    while idx != arc_to {
        if arcs[idx].convex_outward {
            segments.push(HullSegment::Arc {
                arc_index: idx,
                t_start: 0.0,
                t_end: 1.0,
            });
        }
        idx = (idx + 1) % n;
    }

    // Emit beginning of ending arc
    if t_to > TOL {
        segments.push(HullSegment::Arc {
            arc_index: arc_to,
            t_start: 0.0,
            t_end: t_to,
        });
    }
}

// ─── Public API ───

pub fn convex_hull(segments: &[CubicBez]) -> Vec<HullSegment> {
    convex_hull_impl(segments, false)
}

pub fn convex_hull_debug(segments: &[CubicBez]) -> Vec<HullSegment> {
    convex_hull_impl(segments, true)
}

fn convex_hull_impl(segments: &[CubicBez], debug: bool) -> Vec<HullSegment> {
    let arcs = split_at_inflections(segments);

    if debug {
        eprintln!("=== ARCS ({}) ===", arcs.len());
        for (i, a) in arcs.iter().enumerate() {
            eprintln!(
                "  arc[{}]: seg={} t=[{:.4},{:.4}] θ=[{:.4},{:.4}] convex={}  p0={:.4},{:.4} p3={:.4},{:.4}",
                i,
                a.original_segment,
                a.original_t_start,
                a.original_t_end,
                a.theta_start,
                a.theta_end,
                a.convex_outward,
                a.bezier.p0.x,
                a.bezier.p0.y,
                a.bezier.p3.x,
                a.bezier.p3.y,
            );
        }
    }

    let pairs = find_candidate_pairs(&arcs);

    if debug {
        eprintln!("=== CANDIDATE PAIRS ({}) ===", pairs.len());
        for (i, j) in &pairs {
            eprintln!("  pair ({}, {})", i, j);
        }
    }

    let mut bitangents = Vec::new();
    for (i, j) in &pairs {
        let candidates = solve_bitangent_pair(&arcs, *i, *j);
        if debug && candidates.is_empty() {
            let cb_i = &arcs[*i].bezier;
            let cb_j = &arcs[*j].bezier;
            let (eq1, eq2) = build_bitangent_system(cb_i, cb_j);
            let resultant = sylvester_resultant(&eq1, &eq2);
            let trimmed = trim_poly(&resultant);
            eprintln!("=== SOLVE pair ({}, {}) → 0 candidates ===", i, j);
            eprintln!(
                "  resultant degree={} zero={}",
                trimmed.len().saturating_sub(1),
                is_zero_poly(trimmed)
            );
            if !is_zero_poly(trimmed) {
                let result_poly = PolyDyn::new(trimmed.iter().copied());
                let t1_roots = result_poly.roots_between(0.0, 1.0, TOL);
                eprintln!("  t1_roots={:?}", t1_roots);
                for &t1 in &t1_roots {
                    let t2_roots = back_substitute_t2(&eq1, t1);
                    eprintln!("  t1={:.6} → t2_roots={:?}", t1, t2_roots);
                    for t2 in &t2_roots {
                        let t2c = t2.clamp(0.0, 1.0);
                        let t1c = t1.clamp(0.0, 1.0);
                        let res1 = eval_bivariate(&eq1, t1c, t2c);
                        let res2 = eval_bivariate(&eq2, t1c, t2c);
                        eprintln!("    t2={:.6} res1={:.6e} res2={:.6e}", t2, res1, res2);
                    }
                }
            }
        }
        if debug && !candidates.is_empty() {
            eprintln!(
                "=== SOLVE pair ({}, {}) → {} candidates ===",
                i,
                j,
                candidates.len()
            );
            for bt in &candidates {
                eprintln!(
                    "  t_i={:.6} t_j={:.6}  pi=({:.4},{:.4}) pj=({:.4},{:.4})",
                    bt.t_i, bt.t_j, bt.point_i.x, bt.point_i.y, bt.point_j.x, bt.point_j.y,
                );
            }
        }
        for bt in candidates {
            let valid = validate_bitangent(&bt, &arcs);
            if debug {
                eprintln!(
                    "  VALIDATE arc({},{}) t=({:.4},{:.4}) pi=({:.4},{:.4}) pj=({:.4},{:.4}) → {}",
                    bt.arc_i,
                    bt.arc_j,
                    bt.t_i,
                    bt.t_j,
                    bt.point_i.x,
                    bt.point_i.y,
                    bt.point_j.x,
                    bt.point_j.y,
                    if valid { "ACCEPT" } else { "REJECT" },
                );
            }
            if valid {
                bitangents.push(bt);
            }
        }
    }

    if debug {
        eprintln!("=== INITIAL BITANGENTS ({}) ===", bitangents.len());
    }

    // Step 5: Resolve intersecting bitangent lines (undirected)
    resolve_intersections(&arcs, &mut bitangents, debug);

    if debug {
        eprintln!("=== FINAL BITANGENTS ({}) ===", bitangents.len());
        for (i, bt) in bitangents.iter().enumerate() {
            eprintln!(
                "  bt[{}]: arc({},{}) t=({:.4},{:.4}) pi=({:.4},{:.4}) pj=({:.4},{:.4})",
                i,
                bt.arc_i,
                bt.arc_j,
                bt.t_i,
                bt.t_j,
                bt.point_i.x,
                bt.point_i.y,
                bt.point_j.x,
                bt.point_j.y,
            );
        }
    }

    // Step 6: Walk-based assembly (determines orientation during walk)
    assemble_hull(&arcs, &bitangents, debug)
}

#[cfg(test)]
mod tests {
    use super::*;
    use kurbo::CubicBez;

    fn count_lines(hull: &[HullSegment]) -> usize {
        hull.iter()
            .filter(|s| matches!(s, HullSegment::Line { .. }))
            .count()
    }

    fn count_arcs(hull: &[HullSegment]) -> usize {
        hull.iter()
            .filter(|s| matches!(s, HullSegment::Arc { .. }))
            .count()
    }

    /// Verify all bitangent lines are supporting (entire curve on one side).
    fn assert_lines_are_supporting(hull: &[HullSegment], segs: &[CubicBez]) {
        for seg in hull {
            if let HullSegment::Line { start, end, .. } = seg {
                let dir = *end - *start;
                let normal = Vec2::new(-dir.y, dir.x);
                let mut pos = 0usize;
                let mut neg = 0usize;
                for cb in segs {
                    // Sample curve densely rather than just control points
                    for i in 0..=20 {
                        let t = i as f64 / 20.0;
                        let pt = cb.eval(t);
                        let d = (pt - *start).dot(normal);
                        if d > 1e-6 {
                            pos += 1;
                        } else if d < -1e-6 {
                            neg += 1;
                        }
                    }
                }
                assert!(
                    pos == 0 || neg == 0,
                    "Bitangent from {start:?} to {end:?} is not supporting: {pos} pts +, {neg} pts -"
                );
            }
        }
    }

    fn make_circle() -> Vec<CubicBez> {
        let k = 0.5522847498;
        vec![
            CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
            CubicBez::new((0.0, 1.0), (-k, 1.0), (-1.0, k), (-1.0, 0.0)),
            CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
            CubicBez::new((0.0, -1.0), (k, -1.0), (1.0, -k), (1.0, 0.0)),
        ]
    }

    /// G1-continuous circle with 4th quadrant replaced by 2 segments dipping inward.
    /// The midpoint (0.5, -0.5) is inside the circle (dist=0.707 < 1).
    fn make_dented_circle() -> Vec<CubicBez> {
        let k = 0.5522847498;
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        let h = 0.3;
        vec![
            CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
            CubicBez::new((0.0, 1.0), (-k, 1.0), (-1.0, k), (-1.0, 0.0)),
            CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
            // Seg A: (0,-1) → (0.5,-0.5), tangent starts horizontal right, ends at 45°
            CubicBez::new(
                (0.0, -1.0),
                (h, -1.0),
                (0.5 - h * s2, -0.5 - h * s2),
                (0.5, -0.5),
            ),
            // Seg B: (0.5,-0.5) → (1,0), tangent starts at 45°, ends vertical up
            CubicBez::new(
                (0.5, -0.5),
                (0.5 + h * s2, -0.5 + h * s2),
                (1.0, -h),
                (1.0, 0.0),
            ),
        ]
    }

    #[test]
    fn test_all_convex_circle() {
        let segs = make_circle();
        let arcs = split_at_inflections(&segs);
        assert!(arcs.iter().all(|a| a.convex_outward));
        let hull = convex_hull(&segs);
        assert!(hull.iter().all(|s| matches!(s, HullSegment::Arc { .. })));
        assert_eq!(count_lines(&hull), 0);
    }

    #[test]
    fn test_ellipse_all_convex() {
        let k = 0.5522847498;
        let sx = 2.0;
        let segs = vec![
            CubicBez::new((sx, 0.0), (sx, k), (sx * k, 1.0), (0.0, 1.0)),
            CubicBez::new((0.0, 1.0), (-sx * k, 1.0), (-sx, k), (-sx, 0.0)),
            CubicBez::new((-sx, 0.0), (-sx, -k), (-sx * k, -1.0), (0.0, -1.0)),
            CubicBez::new((0.0, -1.0), (sx * k, -1.0), (sx, -k), (sx, 0.0)),
        ];
        let arcs = split_at_inflections(&segs);
        assert!(arcs.iter().all(|a| a.convex_outward));
        let hull = convex_hull(&segs);
        assert_eq!(count_lines(&hull), 0);
    }

    #[test]
    fn test_single_dent_g1() {
        let segs = make_dented_circle();

        let arcs = split_at_inflections(&segs);
        // Should have both convex and concave arcs
        assert!(arcs.iter().any(|a| a.convex_outward));
        assert!(arcs.iter().any(|a| !a.convex_outward));

        let hull = convex_hull(&segs);
        assert!(
            count_lines(&hull) >= 1,
            "Dent should produce at least one bitangent"
        );
        assert!(count_arcs(&hull) >= 1);
        assert_lines_are_supporting(&hull, &segs);
    }

    #[test]
    fn test_two_dents_g1() {
        // Circle with dents on Q2 and Q4 (opposite quadrants)
        let k = 0.5522847498;
        let s2 = std::f64::consts::FRAC_1_SQRT_2;
        let h = 0.3;
        let segs = vec![
            // Q1: (1,0) → (0,1), normal circle arc
            CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
            // Q2 dent: (0,1) → (-0.5,0.5) → (-1,0)
            // At (0,1): tangent = (-k,0) = horizontal left
            // At (-0.5,0.5): tangent direction = (-1,-1)/√2
            // At (-1,0): tangent = (0,-k) = vertical down
            CubicBez::new(
                (0.0, 1.0),
                (-h, 1.0),
                (-0.5 + h * s2, 0.5 + h * s2),
                (-0.5, 0.5),
            ),
            CubicBez::new(
                (-0.5, 0.5),
                (-0.5 - h * s2, 0.5 - h * s2),
                (-1.0, h),
                (-1.0, 0.0),
            ),
            // Q3: (-1,0) → (0,-1), normal circle arc
            CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
            // Q4 dent: (0,-1) → (0.5,-0.5) → (1,0)
            CubicBez::new(
                (0.0, -1.0),
                (h, -1.0),
                (0.5 - h * s2, -0.5 - h * s2),
                (0.5, -0.5),
            ),
            CubicBez::new(
                (0.5, -0.5),
                (0.5 + h * s2, -0.5 + h * s2),
                (1.0, -h),
                (1.0, 0.0),
            ),
        ];

        let arcs = split_at_inflections(&segs);
        assert!(
            arcs.iter().any(|a| !a.convex_outward),
            "Should have concave arcs"
        );

        let hull = convex_hull(&segs);
        assert!(
            count_lines(&hull) >= 2,
            "Two dents should produce at least 2 bitangents, got {}",
            count_lines(&hull)
        );
        assert_lines_are_supporting(&hull, &segs);
    }
}
