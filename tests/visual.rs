use convex_hull::{HullSegment, MonotoneArc, convex_hull, convex_hull_debug, split_at_inflections};
use kurbo::{CubicBez, ParamCurve, Point};
use std::fmt::Write as FmtWrite;
use std::fs;

// ---------------------------------------------------------------------------
// Color constants (avoids Rust 2021 reserved prefix issue with #hex in format!)
// ---------------------------------------------------------------------------

const COL_HULL_ARC: &str = "#2266dd";
const COL_BITANGENT: &str = "#ee8800";
const COL_CONVEX: &str = "#22aa22";
const COL_CONCAVE: &str = "#dd2222";
const COL_CTRL_PT: &str = "#999999";
const COL_TEXT: &str = "#333333";

// ---------------------------------------------------------------------------
// SVG generation helpers
// ---------------------------------------------------------------------------

/// Bounding box tracker.
struct BBox {
    min_x: f64,
    min_y: f64,
    max_x: f64,
    max_y: f64,
}

impl BBox {
    fn new() -> Self {
        Self {
            min_x: f64::INFINITY,
            min_y: f64::INFINITY,
            max_x: f64::NEG_INFINITY,
            max_y: f64::NEG_INFINITY,
        }
    }

    fn include(&mut self, p: Point) {
        self.min_x = self.min_x.min(p.x);
        self.min_y = self.min_y.min(p.y);
        self.max_x = self.max_x.max(p.x);
        self.max_y = self.max_y.max(p.y);
    }

    fn include_cubic(&mut self, cb: &CubicBez) {
        self.include(cb.p0);
        self.include(cb.p1);
        self.include(cb.p2);
        self.include(cb.p3);
    }

    fn padded(&self, pad_frac: f64) -> (f64, f64, f64, f64) {
        let w = self.max_x - self.min_x;
        let h = self.max_y - self.min_y;
        let pad = (w.max(h)) * pad_frac;
        (
            self.min_x - pad,
            self.min_y - pad,
            w + 2.0 * pad,
            h + 2.0 * pad,
        )
    }
}

/// Format a float for SVG, avoiding unnecessary precision.
fn ff(v: f64) -> String {
    format!("{:.4}", v)
}

/// Generate an SVG path `d` attribute for a sequence of cubic Bezier segments.
fn cubic_path_d(segments: &[CubicBez]) -> String {
    if segments.is_empty() {
        return String::new();
    }
    let mut d = format!("M {} {}", ff(segments[0].p0.x), ff(segments[0].p0.y));
    for seg in segments {
        write!(
            d,
            " C {} {}, {} {}, {} {}",
            ff(seg.p1.x),
            ff(seg.p1.y),
            ff(seg.p2.x),
            ff(seg.p2.y),
            ff(seg.p3.x),
            ff(seg.p3.y)
        )
        .unwrap();
    }
    d
}

/// Generate an SVG path `d` attribute for a single cubic Bezier.
fn single_cubic_d(cb: &CubicBez) -> String {
    format!(
        "M {} {} C {} {}, {} {}, {} {}",
        ff(cb.p0.x),
        ff(cb.p0.y),
        ff(cb.p1.x),
        ff(cb.p1.y),
        ff(cb.p2.x),
        ff(cb.p2.y),
        ff(cb.p3.x),
        ff(cb.p3.y)
    )
}

/// Emit an SVG `<path>` element.
fn svg_path(svg: &mut String, d: &str, fill: &str, stroke: &str, stroke_width: f64, extra: &str) {
    write!(
        svg,
        "<path d=\"{}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{}\"{}/>\n",
        d,
        fill,
        stroke,
        ff(stroke_width),
        extra
    )
    .unwrap();
}

/// Emit an SVG `<line>` element.
fn svg_line(svg: &mut String, x1: f64, y1: f64, x2: f64, y2: f64, stroke: &str, stroke_width: f64) {
    write!(
        svg,
        "<line x1=\"{}\" y1=\"{}\" x2=\"{}\" y2=\"{}\" stroke=\"{}\" stroke-width=\"{}\" stroke-linecap=\"round\"/>\n",
        ff(x1), ff(y1), ff(x2), ff(y2), stroke, ff(stroke_width)
    )
    .unwrap();
}

/// Emit an SVG `<circle>` element.
fn svg_circle(
    svg: &mut String,
    cx: f64,
    cy: f64,
    r: f64,
    fill: &str,
    stroke: &str,
    stroke_width: f64,
    opacity: f64,
) {
    write!(
        svg,
        "<circle cx=\"{}\" cy=\"{}\" r=\"{}\" fill=\"{}\" stroke=\"{}\" stroke-width=\"{}\" opacity=\"{}\"/>\n",
        ff(cx), ff(cy), ff(r), fill, stroke, ff(stroke_width), ff(opacity)
    )
    .unwrap();
}

/// Emit an SVG `<text>` element (note: drawn in screen coords, not flipped).
fn svg_text(svg: &mut String, x: f64, y: f64, font_size: f64, fill: &str, text: &str, extra: &str) {
    write!(
        svg,
        "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"{:.1}\" fill=\"{}\" font-family=\"monospace\"{}>{}</text>\n",
        x, y, font_size, fill, extra, text
    )
    .unwrap();
}

/// Generate a full SVG document.
fn generate_svg(
    title: &str,
    segments: &[CubicBez],
    arcs: &[MonotoneArc],
    hull: &[HullSegment],
) -> String {
    // Compute bounding box
    let mut bb = BBox::new();
    for seg in segments {
        bb.include_cubic(seg);
    }
    let (vx, vy, vw, vh) = bb.padded(0.15);

    let svg_width = 800.0;
    let svg_height = 800.0 * (vh / vw);

    let stroke_w = vw * 0.004;
    let stroke_w_thick = vw * 0.008;
    let dot_r = vw * 0.008;
    let circle_r = vw * 0.012;

    let mut svg = String::new();

    // Header with Y-flip transform
    write!(
        svg,
        "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
         <svg xmlns=\"http://www.w3.org/2000/svg\"\n\
              width=\"{:.0}\" height=\"{:.0}\"\n\
              viewBox=\"{} {} {} {}\">\n\
         <title>{}</title>\n\
         <!-- Flip Y axis so math coordinates work naturally -->\n\
         <g transform=\"translate(0,{}) scale(1,-1)\">\n",
        svg_width,
        svg_height,
        ff(vx),
        ff(-(vy + vh)),
        ff(vw),
        ff(vh),
        title,
        ff(-(2.0 * vy + vh)),
    )
    .unwrap();

    // Layer 1: Original spline (thin black, semi-transparent)
    svg.push_str("<!-- Original spline -->\n");
    let path_d = cubic_path_d(segments);
    svg_path(
        &mut svg,
        &path_d,
        "none",
        "black",
        stroke_w,
        " opacity=\"0.3\"",
    );

    // Layer 2: Monotone arcs colored by classification
    svg.push_str("<!-- Monotone arcs -->\n");
    for arc in arcs {
        let color = if arc.convex_outward {
            COL_CONVEX
        } else {
            COL_CONCAVE
        };
        let d = single_cubic_d(&arc.bezier);
        svg_path(
            &mut svg,
            &d,
            "none",
            color,
            stroke_w * 1.5,
            " opacity=\"0.6\"",
        );
    }

    // Layer 3: Convex hull boundary
    svg.push_str("<!-- Convex hull boundary -->\n");
    for seg in hull {
        match seg {
            HullSegment::Arc {
                arc_index,
                t_start,
                t_end,
            } => {
                let arc_bez = &arcs[*arc_index].bezier;
                let sub = arc_bez.subsegment(*t_start..*t_end);
                let d = single_cubic_d(&sub);
                svg_path(
                    &mut svg,
                    &d,
                    "none",
                    COL_HULL_ARC,
                    stroke_w_thick,
                    " stroke-linecap=\"round\"",
                );
            }
            HullSegment::Line { start, end, .. } => {
                svg_line(
                    &mut svg,
                    start.x,
                    start.y,
                    end.x,
                    end.y,
                    COL_BITANGENT,
                    stroke_w_thick,
                );
            }
        }
    }

    // Layer 4: Bitangent contact points (small circles)
    svg.push_str("<!-- Bitangent contact points -->\n");
    for seg in hull {
        if let HullSegment::Line { start, end, .. } = seg {
            for pt in [start, end] {
                svg_circle(
                    &mut svg,
                    pt.x,
                    pt.y,
                    circle_r,
                    COL_BITANGENT,
                    "white",
                    stroke_w * 0.5,
                    1.0,
                );
            }
        }
    }

    // Layer 5: Control points (small gray dots)
    svg.push_str("<!-- Control points -->\n");
    for seg in segments {
        for pt in [seg.p0, seg.p1, seg.p2, seg.p3] {
            svg_circle(&mut svg, pt.x, pt.y, dot_r, COL_CTRL_PT, "none", 0.0, 0.5);
        }
    }

    // Close the flipped group
    svg.push_str("</g>\n");

    // Legend (in normal SVG coordinates, top-left, outside the flip group)
    let legend_font = 12.0;
    let lx = 10.0;
    let mut ly = 18.0;

    svg_text(
        &mut svg,
        lx,
        ly,
        legend_font + 2.0,
        COL_TEXT,
        title,
        " font-weight=\"bold\"",
    );
    ly += 20.0;

    // Legend items: color swatch line + label
    let legend_items: &[(&str, &str)] = &[
        (COL_CONVEX, "convex-outward arc"),
        (COL_CONCAVE, "concave arc"),
        (COL_HULL_ARC, "hull arc"),
        (COL_BITANGENT, "bitangent line"),
    ];
    for (color, label) in legend_items {
        // Small colored line
        write!(
            svg,
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"3\"/>\n",
            lx, ly - 4.0, lx + 20.0, ly - 4.0, color
        )
        .unwrap();
        svg_text(&mut svg, lx + 25.0, ly, legend_font, COL_TEXT, label, "");
        ly += 18.0;
    }

    svg.push_str("</svg>\n");
    svg
}

/// Ensure the output directory exists and write an SVG.
fn write_svg(name: &str, content: &str) {
    let dir = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("test_output");
    fs::create_dir_all(&dir).expect("failed to create test_output directory");
    let path = dir.join(format!("{}.svg", name));
    fs::write(&path, content).expect("failed to write SVG");
    eprintln!("Wrote SVG: {}", path.display());
}

/// Run the pipeline and generate an SVG; returns (arcs, hull) for further assertions.
fn run_and_visualize(
    name: &str,
    title: &str,
    segments: &[CubicBez],
) -> (Vec<MonotoneArc>, Vec<HullSegment>) {
    run_and_visualize_impl(name, title, segments, false)
}

fn run_and_visualize_debug(
    name: &str,
    title: &str,
    segments: &[CubicBez],
) -> (Vec<MonotoneArc>, Vec<HullSegment>) {
    run_and_visualize_impl(name, title, segments, true)
}

fn run_and_visualize_impl(
    name: &str,
    title: &str,
    segments: &[CubicBez],
    debug: bool,
) -> (Vec<MonotoneArc>, Vec<HullSegment>) {
    let arcs = split_at_inflections(segments);
    let hull = if debug {
        convex_hull_debug(segments)
    } else {
        convex_hull(segments)
    };
    let svg = generate_svg(title, segments, &arcs, &hull);
    write_svg(name, &svg);
    (arcs, hull)
}

// ---------------------------------------------------------------------------
// Helpers: counting and assertion utilities
// ---------------------------------------------------------------------------

fn count_lines(hull: &[HullSegment]) -> usize {
    hull.iter()
        .filter(|s| matches!(s, HullSegment::Line { .. }))
        .count()
}

fn count_arcs_in_hull(hull: &[HullSegment]) -> usize {
    hull.iter()
        .filter(|s| matches!(s, HullSegment::Arc { .. }))
        .count()
}

/// Verify every bitangent line in the hull is supporting: the entire curve
/// lies on one side (within tolerance).
fn assert_lines_are_supporting(hull: &[HullSegment], segs: &[CubicBez]) {
    use kurbo::Vec2;
    for seg in hull {
        if let HullSegment::Line { start, end, .. } = seg {
            let dir = *end - *start;
            let normal = Vec2::new(-dir.y, dir.x);
            let mut pos = 0usize;
            let mut neg = 0usize;
            for cb in segs {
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
                "Bitangent from {:?} to {:?} is not supporting: {} pts +, {} pts -",
                start,
                end,
                pos,
                neg
            );
        }
    }
}

// ---------------------------------------------------------------------------
// Shape builders
// ---------------------------------------------------------------------------

/// Standard circle approximation (4 cubic Bezier segments, CCW).
fn make_circle() -> Vec<CubicBez> {
    let k = 0.5522847498;
    vec![
        CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
        CubicBez::new((0.0, 1.0), (-k, 1.0), (-1.0, k), (-1.0, 0.0)),
        CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
        CubicBez::new((0.0, -1.0), (k, -1.0), (1.0, -k), (1.0, 0.0)),
    ]
}

/// Ellipse: circle scaled 2x horizontally (4 segments, all convex, CCW).
fn make_ellipse() -> Vec<CubicBez> {
    let k = 0.5522847498;
    let sx = 2.0;
    vec![
        CubicBez::new((sx, 0.0), (sx, k), (sx * k, 1.0), (0.0, 1.0)),
        CubicBez::new((0.0, 1.0), (-sx * k, 1.0), (-sx, k), (-sx, 0.0)),
        CubicBez::new((-sx, 0.0), (-sx, -k), (-sx * k, -1.0), (0.0, -1.0)),
        CubicBez::new((0.0, -1.0), (sx * k, -1.0), (sx, -k), (sx, 0.0)),
    ]
}

/// Circle with Q4 replaced by 2 segments dipping inward through (0.5, -0.5).
/// 5 segments total. Matches the pattern from lib.rs tests.
fn make_single_dent() -> Vec<CubicBez> {
    let k = 0.5522847498;
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    let h = 0.3;
    vec![
        CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
        CubicBez::new((0.0, 1.0), (-k, 1.0), (-1.0, k), (-1.0, 0.0)),
        CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
        // Seg A: (0,-1) -> (0.5,-0.5)
        CubicBez::new(
            (0.0, -1.0),
            (h, -1.0),
            (0.5 - h * s2, -0.5 - h * s2),
            (0.5, -0.5),
        ),
        // Seg B: (0.5,-0.5) -> (1,0)
        CubicBez::new(
            (0.5, -0.5),
            (0.5 + h * s2, -0.5 + h * s2),
            (1.0, -h),
            (1.0, 0.0),
        ),
    ]
}

/// Circle with dents on Q2 and Q4 (opposite quadrants). 6 segments.
fn make_two_opposite_dents() -> Vec<CubicBez> {
    let k = 0.5522847498;
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    let h = 0.3;
    vec![
        // Q1: normal circle arc
        CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
        // Q2 dent: (0,1) -> (-0.5,0.5) -> (-1,0)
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
        // Q3: normal circle arc
        CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
        // Q4 dent: (0,-1) -> (0.5,-0.5) -> (1,0)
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
    ]
}

/// Deep single dent: same structure as single dent but midpoint pulled much
/// further inward to (0.5, -0.15). 5 segments.
fn make_deep_single_dent() -> Vec<CubicBez> {
    let k = 0.5522847498;
    let s2 = std::f64::consts::FRAC_1_SQRT_2;
    let h = 0.3;

    // The dent midpoint is at (0.5, -0.15) -- well inside the circle.
    let mx = 0.5;
    let my = -0.15;

    vec![
        CubicBez::new((1.0, 0.0), (1.0, k), (k, 1.0), (0.0, 1.0)),
        CubicBez::new((0.0, 1.0), (-k, 1.0), (-1.0, k), (-1.0, 0.0)),
        CubicBez::new((-1.0, 0.0), (-1.0, -k), (-k, -1.0), (0.0, -1.0)),
        // Seg A: (0,-1) -> (mx, my), tangent starts horizontal right, ends at 45 deg
        CubicBez::new((0.0, -1.0), (h, -1.0), (mx - h * s2, my - h * s2), (mx, my)),
        // Seg B: (mx, my) -> (1,0), tangent starts at 45 deg, ends vertical up
        CubicBez::new((mx, my), (mx + h * s2, my + h * s2), (1.0, -h), (1.0, 0.0)),
    ]
}

/// Peanut / figure-8-like shape: narrow waist creating two concave regions.
///
/// Built as a shape with two bulges (top and bottom) connected by a pinched
/// waist. 8 segments, all G1-continuous, closed, CCW.
fn make_peanut() -> Vec<CubicBez> {
    let wx = 0.3; // waist half-width
    let r = 1.0; // bulge half-width
    let h_waist = 0.5; // handle length at waist (controls pinch)
    let h_bulge = 0.55; // handle length at bulge

    vec![
        // Seg 0: right waist (0.3, 0) -> top-right (r, r), tangent up
        CubicBez::new((wx, 0.0), (wx, h_waist), (r, r - h_bulge), (r, r)),
        // Seg 1: top-right (r, r) -> top (0, r+0.5)
        CubicBez::new((r, r), (r, r + h_bulge), (h_bulge, r + 0.5), (0.0, r + 0.5)),
        // Seg 2: top (0, r+0.5) -> top-left (-r, r)
        CubicBez::new(
            (0.0, r + 0.5),
            (-h_bulge, r + 0.5),
            (-r, r + h_bulge),
            (-r, r),
        ),
        // Seg 3: top-left (-r, r) -> left waist (-0.3, 0), tangent down
        CubicBez::new((-r, r), (-r, r - h_bulge), (-wx, h_waist), (-wx, 0.0)),
        // Seg 4: left waist (-0.3, 0) -> bottom-left (-r, -r), tangent down
        CubicBez::new((-wx, 0.0), (-wx, -h_waist), (-r, -r + h_bulge), (-r, -r)),
        // Seg 5: bottom-left (-r, -r) -> bottom (0, -r-0.5)
        CubicBez::new(
            (-r, -r),
            (-r, -r - h_bulge),
            (-h_bulge, -r - 0.5),
            (0.0, -r - 0.5),
        ),
        // Seg 6: bottom (0, -r-0.5) -> bottom-right (r, -r)
        CubicBez::new(
            (0.0, -r - 0.5),
            (h_bulge, -r - 0.5),
            (r, -r - h_bulge),
            (r, -r),
        ),
        // Seg 7: bottom-right (r, -r) -> right waist (0.3, 0), tangent up
        CubicBez::new((r, -r), (r, -r + h_bulge), (wx, -h_waist), (wx, 0.0)),
    ]
}

/// Star-like shape with 3 dents evenly spaced around a circle.
/// Dents at the midpoints of alternating 60-degree arcs (at 90, 210, 330 degrees).
/// 9 segments total (3 normal arcs + 3 dents x 2 sub-arcs each).
fn make_star_3dents() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    /// Point on unit circle at angle (degrees).
    fn circle_pt(deg: f64) -> Point {
        let r = deg * PI / 180.0;
        Point::new(r.cos(), r.sin())
    }

    /// Unit tangent (CCW) at angle on circle.
    fn circle_tan(deg: f64) -> (f64, f64) {
        let r = deg * PI / 180.0;
        (-r.sin(), r.cos())
    }

    let h_normal = 0.36; // handle length for 60-degree circular arc
    let h_dent = 0.22; // handle length for dent sub-arcs
    let dent_r = 0.55; // radius of dent midpoints (< 1.0 = inside circle)

    let mut segs = Vec::new();

    let angles = [0.0, 60.0, 120.0, 180.0, 240.0, 300.0];
    // Dent at arcs starting from 60, 180, 300 (midpoints at 90, 210, 330)
    let dent_at = [false, true, false, true, false, true];

    for i in 0..6 {
        let a0 = angles[i];
        let a1 = angles[(i + 1) % 6];

        let p0 = circle_pt(a0);
        let p3 = circle_pt(a1);
        let (tx0, ty0) = circle_tan(a0);
        let (tx1, ty1) = circle_tan(a1);

        if !dent_at[i] {
            // Normal arc
            let p1 = Point::new(p0.x + h_normal * tx0, p0.y + h_normal * ty0);
            let p2 = Point::new(p3.x - h_normal * tx1, p3.y - h_normal * ty1);
            segs.push(CubicBez::new(p0, p1, p2, p3));
        } else {
            // Dent: two sub-arcs through a midpoint pulled inward
            let a1_wrap = if a1 < a0 { a1 + 360.0 } else { a1 };
            let mid_angle_deg = (a0 + a1_wrap) / 2.0;
            let mid_rad = mid_angle_deg * PI / 180.0;
            let mid_pt = Point::new(dent_r * mid_rad.cos(), dent_r * mid_rad.sin());

            // Tangent at midpoint: perpendicular to radial direction (CCW)
            let mid_tx = -mid_rad.sin();
            let mid_ty = mid_rad.cos();

            // Sub-arc A: p0 -> mid_pt
            let p1a = Point::new(p0.x + h_dent * tx0, p0.y + h_dent * ty0);
            let p2a = Point::new(mid_pt.x - h_dent * mid_tx, mid_pt.y - h_dent * mid_ty);
            segs.push(CubicBez::new(p0, p1a, p2a, mid_pt));

            // Sub-arc B: mid_pt -> p3
            let p1b = Point::new(mid_pt.x + h_dent * mid_tx, mid_pt.y + h_dent * mid_ty);
            let p2b = Point::new(p3.x - h_dent * tx1, p3.y - h_dent * ty1);
            segs.push(CubicBez::new(mid_pt, p1b, p2b, p3));
        }
    }

    segs
}

/// Figure-8 / lemniscate-like self-intersecting curve.
///
/// Two lobes: top lobe (y > 0) and bottom lobe (y < 0), crossing near the
/// origin. The curve is genuinely self-intersecting: the bottom lobe's path
/// passes through the same region as the top lobe crossing.
///
/// 4 segments. CLOSED. Self-intersecting — NOT G1 at the crossing seams.
fn make_figure_8() -> Vec<CubicBez> {
    // Top lobe: (1,0) -> (0,1.5) -> (-1,0), curving through upper half-plane.
    // Bottom lobe: (-1,0) -> (0,-1.5) -> (1,0), curving through lower half-plane,
    // BUT with control points pulled through the interior so the curve crosses itself.
    //
    // The self-intersection is achieved by making the bottom lobe's control
    // points overshoot past the midpoint toward the opposite side.

    let hx = 1.5; // horizontal handle length for lobe
    let hy = 1.5; // vertical height of lobe peaks
    let cross = 0.8; // how far the crossing control points go through center

    vec![
        // Seg 0: (1,0) -> (0, hy) — right half of top lobe
        CubicBez::new((1.0, 0.0), (1.0, hx), (cross, hy), (0.0, hy)),
        // Seg 1: (0, hy) -> (-1,0) — left half of top lobe
        CubicBez::new((0.0, hy), (-cross, hy), (-1.0, hx), (-1.0, 0.0)),
        // Seg 2: (-1,0) -> (0,-hy) — left half of bottom lobe, crossing through interior
        // Control points pull through y>0 half to create the crossing
        CubicBez::new((-1.0, 0.0), (-1.0, -hx), (-cross, -hy), (0.0, -hy)),
        // Seg 3: (0,-hy) -> (1,0) — right half of bottom lobe, crossing back
        CubicBez::new((0.0, -hy), (cross, -hy), (1.0, -hx), (1.0, 0.0)),
    ]
}

/// Limacon with inner loop (self-intersecting).
///
/// The limacon r = b + a*cos(θ) has an inner loop when a > b.
/// Here we use a = 1.5, b = 0.5 so the curve loops through the origin region.
///
/// Constructed as a 4-segment cubic spline. CLOSED. Self-intersecting.
/// The inner loop means the hull bridges over the concave inner region.
fn make_limacon() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    // Sample the limacon r = 0.5 + 1.5*cos(t) parametrically
    // x(t) = r*cos(t), y(t) = r*sin(t)
    // But a simpler approach: build 4 Bezier segments approximating this.
    //
    // Key points at t = 0, π/2, π, 3π/2:
    //   t=0: r=2.0, pt=(2, 0)
    //   t=π/2: r=0.5, pt=(0, 0.5)
    //   t=π: r=-1.0, pt=(1, 0)  <-- negative r! pt = (1, 0) [inside-out]
    //   t=3π/2: r=0.5, pt=(0,-0.5)
    //
    // The self-intersection means the curve comes from (2,0), goes around
    // through the upper half, and when it comes back through (1,0) it overlaps
    // with where it started.
    //
    // Build this with 4 segments using direct construction of the limacon path.

    let b = 0.5_f64;
    let a = 1.5_f64;

    // Sample 5 points around the limacon (t=0..2π)
    let ts: Vec<f64> = (0..=4).map(|i| i as f64 * 2.0 * PI / 4.0).collect();
    let pts: Vec<Point> = ts
        .iter()
        .map(|&t| {
            let r = b + a * t.cos();
            Point::new(r * t.cos(), r * t.sin())
        })
        .collect();

    // Compute tangents at each sample: d/dt [r cos t, r sin t]
    // dr/dt = -a sin t
    // dx/dt = dr/dt * cos t - r sin t = -a sin t cos t - (b + a cos t) sin t
    //       = sin t (-a cos t - b - a cos t) = sin t (-b - 2a cos t)
    // dy/dt = dr/dt * sin t + r cos t = -a sin²t + (b + a cos t) cos t
    //       = -a sin²t + b cos t + a cos²t = a cos 2t + b cos t
    let tangents: Vec<(f64, f64)> = ts
        .iter()
        .map(|&t| {
            let dx = t.sin() * (-b - 2.0 * a * t.cos());
            let dy = a * (2.0 * t.cos() * t.cos() - 1.0) + b * t.cos();
            let mag = (dx * dx + dy * dy).sqrt();
            if mag < 1e-12 {
                (1.0, 0.0)
            } else {
                (dx / mag, dy / mag)
            }
        })
        .collect();

    // Build 4 cubic segments using Hermite-to-Bezier conversion.
    // Arc length between samples: 2π/4 spacing.
    // Handle length = arc_length / 3 (standard Hermite-Bezier).
    let n = 4;
    let mut segs = Vec::new();
    for i in 0..n {
        let p0 = pts[i];
        let p3 = pts[(i + 1) % (n + 1)]; // pts[n] == pts[0] since we sampled 5 pts with [4]==[0]
        // Estimate arc-length of this segment for handle scaling
        let chord = ((p3.x - p0.x).powi(2) + (p3.y - p0.y).powi(2)).sqrt();
        let h = chord / 3.0;
        let (tx0, ty0) = tangents[i];
        let (tx1, ty1) = tangents[(i + 1) % (n + 1)];
        let p1 = Point::new(p0.x + h * tx0, p0.y + h * ty0);
        let p2 = Point::new(p3.x - h * tx1, p3.y - h * ty1);
        segs.push(CubicBez::new(p0, p1, p2, p3));
    }
    segs
}

/// Trefoil: three-lobed self-intersecting curve.
///
/// A rose curve r = cos(3θ/2) variant, or simpler: three lobes arranged
/// 120 degrees apart, with each lobe overlapping the others at the center.
///
/// Construction: 6 segments (2 per lobe), with each lobe going outward and
/// back through the center region, creating 3 self-intersections.
///
/// CLOSED. Self-intersecting at 3 interior points.
fn make_trefoil() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    // Three lobe tips at angles 90°, 210°, 330° (pointing up, lower-left, lower-right)
    // Each lobe: goes from a crossing point, out to the tip, back to the next crossing.
    // Crossings are near the origin.
    //
    // Strategy: model as parametric r = cos(3θ/2) style but via direct construction.
    // Simpler: 6 nodes, alternating between "inner crossing" near origin and "outer tip".
    // Inner nodes near origin (staggered), outer nodes at lobe tips.

    let r_outer = 1.2_f64; // lobe tip radius
    let r_inner = 0.25_f64; // inner node radius (near but not at origin)
    let h_outer = 0.7_f64; // handle at outer tip
    let h_inner = 0.5_f64; // handle at inner node

    // 6 alternating points: inner(0°), outer(60°), inner(120°), outer(180°), ...
    // Wait — for a proper trefoil we want outer tips at 90°, 210°, 330°
    // and inner crossing points at 30°, 150°, 270° (between lobe pairs).
    // Actually: 6 points with 3 inners at 30°, 150°, 270° and 3 outers at 90°, 210°, 330°.

    let node_angles: Vec<f64> = (0..6)
        .map(|i| (30.0 + 60.0 * i as f64) * PI / 180.0)
        .collect();
    let node_radii = [r_inner, r_outer, r_inner, r_outer, r_inner, r_outer];

    let pts: Vec<Point> = node_angles
        .iter()
        .zip(node_radii.iter())
        .map(|(&a, &r)| Point::new(r * a.cos(), r * a.sin()))
        .collect();

    // Tangent at each node: for the trefoil, tangent points CCW around the curve.
    // At inner nodes: tangent goes roughly toward next outer tip (CCW).
    // At outer nodes: tangent is perpendicular to the radial direction (CCW).
    let handles: Vec<f64> = [h_inner, h_outer, h_inner, h_outer, h_inner, h_outer].to_vec();

    let n = 6;
    let mut segs = Vec::new();
    for i in 0..n {
        let p0 = pts[i];
        let p3 = pts[(i + 1) % n];
        let _h = handles[i];

        // Tangent direction: from previous node to next node (Catmull-Rom style)
        let prev = pts[(i + n - 1) % n];
        let next = pts[(i + 1) % n];
        let tx0 = next.x - prev.x;
        let ty0 = next.y - prev.y;
        let mag0 = (tx0 * tx0 + ty0 * ty0).sqrt();
        let (tx0, ty0) = if mag0 > 1e-12 {
            (tx0 / mag0, ty0 / mag0)
        } else {
            (1.0, 0.0)
        };

        let prev3 = pts[i];
        let next3 = pts[(i + 2) % n];
        let tx3 = next3.x - prev3.x;
        let ty3 = next3.y - prev3.y;
        let mag3 = (tx3 * tx3 + ty3 * ty3).sqrt();
        let (tx3, ty3) = if mag3 > 1e-12 {
            (tx3 / mag3, ty3 / mag3)
        } else {
            (1.0, 0.0)
        };

        // Handle length proportional to chord
        let chord = ((p3.x - p0.x).powi(2) + (p3.y - p0.y).powi(2)).sqrt();
        let hlen = chord * 0.4;

        let p1 = Point::new(p0.x + hlen * tx0, p0.y + hlen * ty0);
        let p2 = Point::new(p3.x - hlen * tx3, p3.y - hlen * ty3);
        segs.push(CubicBez::new(p0, p1, p2, p3));
    }
    segs
}

/// Asymmetric single dent: circle with a dent at 20° (not a symmetric position).
///
/// Tests that the algorithm doesn't rely on any symmetry assumption.
/// 5 segments. G1-continuous. CLOSED. CCW.
fn make_asymmetric_dent() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    // Dent midpoint at angle 20° from positive-x, radius 0.5 (inside circle).
    // The dent replaces the arc from 0° to 40° with two sub-arcs through (0.5*cos20°, 0.5*sin20°).

    fn circle_pt(deg: f64) -> Point {
        let r = deg * PI / 180.0;
        Point::new(r.cos(), r.sin())
    }

    fn circle_tan_ccw(deg: f64) -> (f64, f64) {
        let r = deg * PI / 180.0;
        (-r.sin(), r.cos())
    }

    let k = 0.5522847498_f64;

    // Main circle arcs: 40° -> 360° (= 0°), then back to 40° with the dent.
    // Simplification: use the standard 4-segment circle but replace Q1 arc with
    // a dented version.
    //
    // Actually: keep arcs for 90°->360°->0° (3 segments), then dent from 0°->40°->90°.
    // That gives 3 normal arcs + 2 dent sub-arcs = 5 segments total.

    let h_normal = k; // circle arc handle for 90° segment
    let h_dent = 0.20; // handle length for dent sub-arcs

    let p_0 = circle_pt(0.0); // (1, 0)
    let p_40 = circle_pt(40.0);
    let p_90 = circle_pt(90.0); // (0, 1)
    let p_180 = circle_pt(180.0); // (-1, 0)
    let p_270 = circle_pt(270.0); // (0, -1)

    let (tan0_x, tan0_y) = circle_tan_ccw(0.0); // (0, 1)
    let (tan40_x, tan40_y) = circle_tan_ccw(40.0);
    let (tan90_x, tan90_y) = circle_tan_ccw(90.0); // (-1, 0)
    let (tan180_x, tan180_y) = circle_tan_ccw(180.0); // (0, -1)
    let (tan270_x, tan270_y) = circle_tan_ccw(270.0); // (1, 0)

    // Dent midpoint at 20°, radius 0.5 (inside circle)
    let dent_angle = 20.0_f64 * PI / 180.0;
    let dent_r = 0.5_f64;
    let dent_pt = Point::new(dent_r * dent_angle.cos(), dent_r * dent_angle.sin());
    // Tangent at dent point: perpendicular to radial direction (CCW)
    let (dent_tx, dent_ty) = (-dent_angle.sin(), dent_angle.cos());

    vec![
        // Arc 90° -> 180° (normal circle arc, CCW)
        CubicBez::new(
            p_90,
            Point::new(p_90.x + h_normal * tan90_x, p_90.y + h_normal * tan90_y),
            Point::new(p_180.x - h_normal * tan180_x, p_180.y - h_normal * tan180_y),
            p_180,
        ),
        // Arc 180° -> 270° (normal circle arc)
        CubicBez::new(
            p_180,
            Point::new(p_180.x + h_normal * tan180_x, p_180.y + h_normal * tan180_y),
            Point::new(p_270.x - h_normal * tan270_x, p_270.y - h_normal * tan270_y),
            p_270,
        ),
        // Arc 270° -> 0° (normal circle arc)
        CubicBez::new(
            p_270,
            Point::new(p_270.x + h_normal * tan270_x, p_270.y + h_normal * tan270_y),
            Point::new(p_0.x - h_normal * tan0_x, p_0.y - h_normal * tan0_y),
            p_0,
        ),
        // Dent sub-arc A: 0° -> dent midpoint (20°, r=0.5)
        CubicBez::new(
            p_0,
            Point::new(p_0.x + h_dent * tan0_x, p_0.y + h_dent * tan0_y),
            Point::new(dent_pt.x - h_dent * dent_tx, dent_pt.y - h_dent * dent_ty),
            dent_pt,
        ),
        // Dent sub-arc B: dent midpoint -> 40° on circle (with G1 at dent)
        CubicBez::new(
            dent_pt,
            Point::new(dent_pt.x + h_dent * dent_tx, dent_pt.y + h_dent * dent_ty),
            Point::new(p_40.x - h_dent * tan40_x, p_40.y - h_dent * tan40_y),
            p_40,
        ),
        // Arc 40° -> 90° (normal circle arc, completing the loop)
        CubicBez::new(
            p_40,
            Point::new(p_40.x + h_dent * tan40_x, p_40.y + h_dent * tan40_y),
            Point::new(p_90.x - h_dent * tan90_x, p_90.y - h_dent * tan90_y),
            p_90,
        ),
    ]
}

/// Elongated ellipse (4x horizontal) with a dent on the right side.
///
/// Tests extreme aspect ratios combined with concavity.
/// 5 segments. G1-continuous. CLOSED. CCW.
fn make_elongated_with_dent() -> Vec<CubicBez> {
    let k = 0.5522847498_f64;
    let sx = 4.0_f64; // horizontal scale
    let sy = 1.0_f64; // vertical scale

    // Standard ellipse: 4 arcs, then replace Q4 (right-bottom) arc with dent.
    // Ellipse control points scaled from unit circle.
    let h = 0.30_f64; // handle for dent

    // The dent on the right side: from (0, -sy) to (sx, 0) via interior point
    // Dent midpoint: (sx * 0.6, -sy * 0.4) pulled inward to (sx * 0.3, -sy * 0.2)
    let dent_x = 2.0_f64; // inside the ellipse right portion
    let dent_y = -0.3_f64;
    let dent_pt = Point::new(dent_x, dent_y);

    // Tangent at dent: roughly along the ellipse tangent direction at that angle
    // Angle of dent point on ellipse: atan2(dent_y/sy, dent_x/sx)
    let dent_angle = (dent_y / sy).atan2(dent_x / sx);
    let dent_tx = -(dent_y / sy) / ((dent_x / sx).powi(2) + (dent_y / sy).powi(2)).sqrt();
    let dent_ty = (dent_x / sx) / ((dent_x / sx).powi(2) + (dent_y / sy).powi(2)).sqrt();
    let _ = dent_angle; // angle computed but direction via perpendicular to normal

    vec![
        // Q1: (sx, 0) -> (0, sy)
        CubicBez::new((sx, 0.0), (sx, k * sy), (sx * k, sy), (0.0, sy)),
        // Q2: (0, sy) -> (-sx, 0)
        CubicBez::new((0.0, sy), (-sx * k, sy), (-sx, k * sy), (-sx, 0.0)),
        // Q3: (-sx, 0) -> (0, -sy)
        CubicBez::new((-sx, 0.0), (-sx, -k * sy), (-sx * k, -sy), (0.0, -sy)),
        // Dent sub-arc A: (0, -sy) -> dent midpoint
        CubicBez::new(
            (0.0, -sy),
            (h, -sy),
            (dent_pt.x - h * dent_tx, dent_pt.y - h * dent_ty),
            (dent_pt.x, dent_pt.y),
        ),
        // Dent sub-arc B: dent midpoint -> (sx, 0)
        CubicBez::new(
            (dent_pt.x, dent_pt.y),
            (dent_pt.x + h * dent_tx, dent_pt.y + h * dent_ty),
            (sx, -h),
            (sx, 0.0),
        ),
    ]
}

/// Circle with 3 adjacent dents in the upper half.
///
/// Three dents at angles 30°, 90°, 150° (midpoints), spread across the upper
/// semicircle, each dipping well inside the unit circle (r = 0.40).
/// The lower semicircle is a smooth arc.
///
/// Tests that the algorithm finds multiple bitangent lines for adjacent dents
/// and that all bitangents are globally supporting.
///
/// The dents are spread so that each bitangent (e.g., 0°→60°) has the entire
/// remaining curve on the inside: the far outer arc (180°→360°→0°) curves
/// around the same inside, and the dent points (r=0.40) are also inside.
///
/// 9 segments. G1-continuous. CLOSED. CCW.
fn make_three_adjacent_dents() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    fn circle_pt(deg: f64) -> Point {
        let r = deg * PI / 180.0;
        Point::new(r.cos(), r.sin())
    }

    fn circle_tan_ccw(deg: f64) -> (f64, f64) {
        let r = deg * PI / 180.0;
        (-r.sin(), r.cos())
    }

    // Dent boundaries: 0°, 60°, 120°, 180°
    // Dent midpoints: 30°, 90°, 150°
    // Dent radius: 0.40 (clearly inside unit circle)
    let boundary_angles = [0.0_f64, 60.0, 120.0, 180.0];
    let dent_angles = [30.0_f64, 90.0, 150.0];
    let dent_r = 0.40_f64;

    let h_dent = 0.22_f64; // handle length for dent sub-arcs (for ~60° span)
    let h_big_arc = 0.5522847498_f64; // handle for 90° arc

    let mut segs = Vec::new();

    // Lower arc: 180° -> 270° -> 0° (two 90° arcs)
    let big_arc_ends: [(f64, f64); 2] = [(180.0, 270.0), (270.0, 360.0)];
    for (a0, a1) in big_arc_ends {
        let a1_actual = if a1 == 360.0 { 0.0 } else { a1 };
        let p0 = circle_pt(a0);
        let p3 = circle_pt(a1_actual);
        let (tx0, ty0) = circle_tan_ccw(a0);
        let (tx1, ty1) = circle_tan_ccw(a1_actual);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + h_big_arc * tx0, p0.y + h_big_arc * ty0),
            Point::new(p3.x - h_big_arc * tx1, p3.y - h_big_arc * ty1),
            p3,
        ));
    }

    // 3 dented arcs from 0° to 180° (upper semicircle)
    for i in 0..3 {
        let a_start = boundary_angles[i];
        let a_end = boundary_angles[i + 1];
        let a_dent = dent_angles[i];

        let p_start = circle_pt(a_start);
        let p_end = circle_pt(a_end);
        let (tx_start, ty_start) = circle_tan_ccw(a_start);
        let (tx_end, ty_end) = circle_tan_ccw(a_end);

        let dent_rad = a_dent * PI / 180.0;
        let dent_pt = Point::new(dent_r * dent_rad.cos(), dent_r * dent_rad.sin());
        let (dent_tx, dent_ty) = (-dent_rad.sin(), dent_rad.cos());

        // Sub-arc A: p_start -> dent_pt
        segs.push(CubicBez::new(
            p_start,
            Point::new(p_start.x + h_dent * tx_start, p_start.y + h_dent * ty_start),
            Point::new(dent_pt.x - h_dent * dent_tx, dent_pt.y - h_dent * dent_ty),
            dent_pt,
        ));
        // Sub-arc B: dent_pt -> p_end
        segs.push(CubicBez::new(
            dent_pt,
            Point::new(dent_pt.x + h_dent * dent_tx, dent_pt.y + h_dent * dent_ty),
            Point::new(p_end.x - h_dent * tx_end, p_end.y - h_dent * ty_end),
            p_end,
        ));
    }

    segs
}

/// Near-cusp shape: a teardrop with an extremely tight turn at the bottom tip.
///
/// The tight turn (near-cusp) tests numerical stability at nearly-degenerate
/// tangents. The shape is a teardrop: wide and rounded at the top, pinching
/// to an extremely tight but smooth point at the bottom.
///
/// Orientation: CCW (Y-up math coordinates).
/// Traversal order: start at bottom tip, go RIGHT (leftward tangent reverses
/// to rightward when CCW), up the right side, across the top, down the left
/// side, back to the tip.
///
/// G1 at the tip: the tip has a horizontal tangent. The incoming segment
/// arrives with p2=(tip_eps, tip_y) so tangent = (+tip_eps, 0) = rightward.
/// The outgoing segment departs with p1=(-tip_eps, tip_y) so tangent-in =
/// (-tip_eps, 0) = leftward... wait, that's the same direction since we
/// start at tip and go left. Let me re-examine.
///
/// For CCW traversal of the teardrop:
///   seg 0: (0, tip_y) -> (wide_x, side_y)   [right side going up-right]
///   seg 1: (wide_x, side_y) -> (0, top_y)   [right half of top arc]
///   seg 2: (0, top_y) -> (-wide_x, side_y)  [left half of top arc]
///   seg 3: (-wide_x, side_y) -> (0, tip_y)  [left side going down to tip]
///
/// G1 at tip (0->3 wrap-around junction):
///   seg 3 arrives at tip: p2=(-tip_eps, tip_y) → tangent = (tip_eps, 0) = rightward ✓
///   seg 0 departs tip: p1=(tip_eps, tip_y) → tangent = (tip_eps, 0) = rightward ✓
///
/// 4 segments. G1-continuous. CLOSED. CCW.
fn make_near_cusp() -> Vec<CubicBez> {
    let top_y = 1.2_f64;
    let wide_x = 0.8_f64;
    let side_y = 0.2_f64;
    let tip_y = -1.3_f64;
    let tip_eps = 0.04_f64; // very short handle at the near-cusp tip — nearly degenerate

    let h_top = 0.35_f64; // horizontal handle at apex (0, top_y)
    let h_side = 0.65_f64; // vertical handle at shoulder

    // G1 plan:
    //   seg0: (0,tip_y) -> (wide_x, side_y)
    //     p1 = (tip_eps, tip_y)        [departs tip rightward]
    //     p2 = (wide_x, side_y-h_side) [arrives shoulder from below = tangent straight up]
    //   seg1: (wide_x, side_y) -> (0, top_y)
    //     p1 = (wide_x, side_y+h_side) [departs shoulder upward — G1 with seg0.p2]
    //     p2 = (h_top, top_y)          [arrives apex from right]
    //   seg2: (0, top_y) -> (-wide_x, side_y)
    //     p1 = (-h_top, top_y)         [departs apex leftward — G1 with seg1.p2]
    //     p2 = (-wide_x, side_y+h_side) [arrives shoulder from above = tangent straight down]
    //   seg3: (-wide_x, side_y) -> (0, tip_y)
    //     p1 = (-wide_x, side_y-h_side) [departs shoulder downward — G1 with seg2.p2]
    //     p2 = (-tip_eps, tip_y)        [arrives tip from left — tangent rightward]

    // G1 at wrap-around (seg3 -> seg0):
    //   seg3.p2 = (-tip_eps, tip_y), seg3.p3 = (0, tip_y)
    //   tangent-out = (0 - (-tip_eps), tip_y - tip_y) = (tip_eps, 0) → rightward ✓
    //   seg0.p0 = (0, tip_y), seg0.p1 = (tip_eps, tip_y)
    //   tangent-in = (tip_eps - 0, 0) = (tip_eps, 0) → rightward ✓  (G1 satisfied)

    vec![
        // seg 0: right side, ascending from tip to right shoulder
        CubicBez::new(
            (0.0, tip_y),
            (tip_eps, tip_y),
            (wide_x, side_y - h_side),
            (wide_x, side_y),
        ),
        // seg 1: right arc, ascending from right shoulder to apex
        CubicBez::new(
            (wide_x, side_y),
            (wide_x, side_y + h_side),
            (h_top, top_y),
            (0.0, top_y),
        ),
        // seg 2: left arc, descending from apex to left shoulder
        CubicBez::new(
            (0.0, top_y),
            (-h_top, top_y),
            (-wide_x, side_y + h_side),
            (-wide_x, side_y),
        ),
        // seg 3: left side, descending from left shoulder to tip
        CubicBez::new(
            (-wide_x, side_y),
            (-wide_x, side_y - h_side),
            (-tip_eps, tip_y),
            (0.0, tip_y),
        ),
    ]
}

fn make_wiggly_5seg() -> Vec<CubicBez> {
    vec![
        CubicBez::new(
            (-1.7516635600000001, -82.21095486),
            (0.44399545, -66.20706207),
            (42.157380350000004, -65.90563719000001),
            (46.37040466, -33.04414787),
        ),
        CubicBez::new(
            (46.37040466, -33.04414787),
            (49.85648066, -5.85283799),
            (216.5, -47.74699179),
            (216.5, 0.0),
        ),
        CubicBez::new(
            (216.5, 0.0),
            (216.5, 70.62845156),
            (85.40859090000001, 111.23061242),
            (49.850724140000004, 70.41853109),
        ),
        CubicBez::new(
            (49.850724140000004, 70.41853109),
            (3.53423956, 17.258082860000002),
            (-66.58385386, 60.17025545),
            (-66.58385386, -10.45819611),
        ),
        CubicBez::new(
            (-66.58385386, -10.45819611),
            (-66.58385386, -81.08664766),
            (-17.46878492, -196.7711501),
            (-1.7516635600000001, -82.21095486),
        ),
    ]
}

fn make_asymmetric_blob() -> Vec<CubicBez> {
    vec![
        CubicBez::new(
            (0.0, -128.0),
            (119.46140438915654, -128.0),
            (216.5, -70.6284515557138),
            (216.5, 0.0),
        ),
        CubicBez::new(
            (216.5, 0.0),
            (216.5, 70.6284515557138),
            (24.567604738644995, 244.90791220458652),
            (0.0, 128.0),
        ),
        CubicBez::new(
            (0.0, 128.0),
            (-14.5, 59.0),
            (-216.5, 70.6284515557138),
            (-216.5, 0.0),
        ),
        CubicBez::new(
            (-216.5, 0.0),
            (-216.5, -70.6284515557138),
            (-119.46140438915654, -128.0),
            (0.0, -128.0),
        ),
    ]
}

/// "Deep W" shape: two very deep adjacent dents in the upper half of a circle.
///
/// Dent boundaries at 0°, 90°, 180° with dent midpoints at 45° and 135°,
/// both pulled to r=0.15 (nearly at the origin). The individual per-dent
/// bitangent lines cross each other near the top, forcing the intersection
/// resolution step to merge them into a single bitangent from ~0° to ~180°.
///
/// 6 segments. G1-continuous. CLOSED. CCW.
fn make_deep_w_dents() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    fn circle_pt(deg: f64) -> Point {
        let r = deg * PI / 180.0;
        Point::new(r.cos(), r.sin())
    }

    fn circle_tan_ccw(deg: f64) -> (f64, f64) {
        let r = deg * PI / 180.0;
        (-r.sin(), r.cos())
    }

    let k = 0.5522847498_f64;
    let h_dent = 0.35_f64;
    let dent_r = 0.15_f64;

    let boundary_angles = [0.0_f64, 90.0, 180.0];
    let dent_angles = [45.0_f64, 135.0];

    let mut segs = Vec::new();

    // Lower arc: 180° → 270° → 0° (two 90° arcs)
    for (a0, a1) in [(180.0, 270.0), (270.0, 360.0)] {
        let a1_actual = if a1 == 360.0 { 0.0 } else { a1 };
        let p0 = circle_pt(a0);
        let p3 = circle_pt(a1_actual);
        let (tx0, ty0) = circle_tan_ccw(a0);
        let (tx1, ty1) = circle_tan_ccw(a1_actual);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + k * tx0, p0.y + k * ty0),
            Point::new(p3.x - k * tx1, p3.y - k * ty1),
            p3,
        ));
    }

    // 2 deep dents from 0° to 90° to 180°
    for i in 0..2 {
        let a_start = boundary_angles[i];
        let a_end = boundary_angles[i + 1];
        let a_dent = dent_angles[i];

        let p_start = circle_pt(a_start);
        let p_end = circle_pt(a_end);
        let (tx_start, ty_start) = circle_tan_ccw(a_start);
        let (tx_end, ty_end) = circle_tan_ccw(a_end);

        let dent_rad = a_dent * PI / 180.0;
        let dent_pt = Point::new(dent_r * dent_rad.cos(), dent_r * dent_rad.sin());
        let (dent_tx, dent_ty) = (-dent_rad.sin(), dent_rad.cos());

        segs.push(CubicBez::new(
            p_start,
            Point::new(p_start.x + h_dent * tx_start, p_start.y + h_dent * ty_start),
            Point::new(dent_pt.x - h_dent * dent_tx, dent_pt.y - h_dent * dent_ty),
            dent_pt,
        ));
        segs.push(CubicBez::new(
            dent_pt,
            Point::new(dent_pt.x + h_dent * dent_tx, dent_pt.y + h_dent * dent_ty),
            Point::new(p_end.x - h_dent * tx_end, p_end.y - h_dent * ty_end),
            p_end,
        ));
    }

    segs
}

/// Circle with two adjacent dents forming one large concave bay.
///
/// Structure:
///   - Smooth lower arc: 180° → 270° → 0° (two 90° circle arcs)
///   - Dent region: 0° → 30°(r=0.35) → 60°(r=0.55) → 90°(r=0.35) → 120°
///     Four sub-arcs. The junction at 60° is pulled INSIDE the circle (r=0.55)
///     so it sits below the bitangent line from ~0° to ~120°. This makes
///     the entire 0°–120° region one contiguous concavity.
///   - Smooth upper arc: 120° → 180° (one 60° circle arc)
///
/// The hull should have exactly 1 bitangent bridging the whole bay.
///
/// 7 segments. G1-continuous. CLOSED. CCW.
fn make_two_adjacent_dips() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    fn pt_at(deg: f64, r: f64) -> Point {
        let a = deg * PI / 180.0;
        Point::new(r * a.cos(), r * a.sin())
    }

    fn tan_ccw(deg: f64) -> (f64, f64) {
        let a = deg * PI / 180.0;
        (-a.sin(), a.cos())
    }

    let k = 0.5522847498_f64;
    let h_dent = 0.22_f64;
    let h_60arc = 0.36_f64;
    let dip_r = 0.35_f64; // deep dip points at 30° and 90°
    let mid_r = 0.45_f64; // junction at 60° — well inside circle, below bitangent

    let mut segs = Vec::new();

    // Lower arc: 180° → 270° → 0°
    for (a0, a1) in [(180.0_f64, 270.0_f64), (270.0_f64, 360.0_f64)] {
        let a1_actual = if a1 == 360.0 { 0.0 } else { a1 };
        let p0 = pt_at(a0, 1.0);
        let p3 = pt_at(a1_actual, 1.0);
        let (tx0, ty0) = tan_ccw(a0);
        let (tx1, ty1) = tan_ccw(a1_actual);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + k * tx0, p0.y + k * ty0),
            Point::new(p3.x - k * tx1, p3.y - k * ty1),
            p3,
        ));
    }

    // 4 dent sub-arcs: 0° → 30°(r=dip_r) → 60°(r=mid_r) → 90°(r=dip_r) → 120°
    let nodes: [(f64, f64); 5] = [
        (0.0, 1.0),
        (30.0, dip_r),
        (60.0, mid_r),
        (90.0, dip_r),
        (120.0, 1.0),
    ];
    for i in 0..4 {
        let (a0, r0) = nodes[i];
        let (a1, r1) = nodes[i + 1];
        let p0 = pt_at(a0, r0);
        let p3 = pt_at(a1, r1);
        let (tx0, ty0) = tan_ccw(a0);
        let (tx1, ty1) = tan_ccw(a1);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + h_dent * tx0, p0.y + h_dent * ty0),
            Point::new(p3.x - h_dent * tx1, p3.y - h_dent * ty1),
            p3,
        ));
    }

    // Upper arc: 120° → 180°
    {
        let p0 = pt_at(120.0, 1.0);
        let p3 = pt_at(180.0, 1.0);
        let (tx0, ty0) = tan_ccw(120.0);
        let (tx1, ty1) = tan_ccw(180.0);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + h_60arc * tx0, p0.y + h_60arc * ty0),
            Point::new(p3.x - h_60arc * tx1, p3.y - h_60arc * ty1),
            p3,
        ));
    }

    segs
}

/// Same as `make_two_adjacent_dips` but with asymmetric dip depths.
///
///   - Dip at 30°: r=0.25 (deeper)
///   - Junction at 60°: r=0.45
///   - Dip at 90°: r=0.45 (shallower)
///
/// 7 segments. G1-continuous. CLOSED. CCW.
fn make_two_adjacent_dips_asymmetric() -> Vec<CubicBez> {
    use std::f64::consts::PI;

    fn pt_at(deg: f64, r: f64) -> Point {
        let a = deg * PI / 180.0;
        Point::new(r * a.cos(), r * a.sin())
    }

    fn tan_ccw(deg: f64) -> (f64, f64) {
        let a = deg * PI / 180.0;
        (-a.sin(), a.cos())
    }

    let k = 0.5522847498_f64;
    let h_dent = 0.22_f64;
    let h_60arc = 0.36_f64;

    let mut segs = Vec::new();

    // Lower arc: 180° → 270° → 0°
    for (a0, a1) in [(180.0_f64, 270.0_f64), (270.0_f64, 360.0_f64)] {
        let a1_actual = if a1 == 360.0 { 0.0 } else { a1 };
        let p0 = pt_at(a0, 1.0);
        let p3 = pt_at(a1_actual, 1.0);
        let (tx0, ty0) = tan_ccw(a0);
        let (tx1, ty1) = tan_ccw(a1_actual);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + k * tx0, p0.y + k * ty0),
            Point::new(p3.x - k * tx1, p3.y - k * ty1),
            p3,
        ));
    }

    // 4 dent sub-arcs: 0° → 30°(r=0.25) → 60°(r=0.45) → 90°(r=0.45) → 120°
    let nodes: [(f64, f64); 5] = [
        (0.0, 1.0),
        (30.0, 0.25),
        (60.0, 0.45),
        (90.0, 0.45),
        (120.0, 1.0),
    ];
    for i in 0..4 {
        let (a0, r0) = nodes[i];
        let (a1, r1) = nodes[i + 1];
        let p0 = pt_at(a0, r0);
        let p3 = pt_at(a1, r1);
        let (tx0, ty0) = tan_ccw(a0);
        let (tx1, ty1) = tan_ccw(a1);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + h_dent * tx0, p0.y + h_dent * ty0),
            Point::new(p3.x - h_dent * tx1, p3.y - h_dent * ty1),
            p3,
        ));
    }

    // Upper arc: 120° → 180°
    {
        let p0 = pt_at(120.0, 1.0);
        let p3 = pt_at(180.0, 1.0);
        let (tx0, ty0) = tan_ccw(120.0);
        let (tx1, ty1) = tan_ccw(180.0);
        segs.push(CubicBez::new(
            p0,
            Point::new(p0.x + h_60arc * tx0, p0.y + h_60arc * ty0),
            Point::new(p3.x - h_60arc * tx1, p3.y - h_60arc * ty1),
            p3,
        ));
    }

    segs
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[test]
fn test_visual_circle() {
    let segs = make_circle();
    let (arcs, hull) = run_and_visualize("circle", "Circle (4 segments, all convex)", &segs);

    // All arcs should be convex
    assert!(
        arcs.iter().all(|a| a.convex_outward),
        "Circle arcs should all be convex-outward"
    );
    // No bitangent lines
    assert_eq!(
        count_lines(&hull),
        0,
        "Circle hull should have no bitangent lines"
    );
    // Hull should contain arcs
    assert!(
        count_arcs_in_hull(&hull) == 4,
        "Circle hull should have at least 4 arc segments"
    );
}

#[test]
fn test_visual_ellipse() {
    let segs = make_ellipse();
    let (arcs, hull) = run_and_visualize("ellipse", "Ellipse (4 segments, 2x horizontal)", &segs);

    assert!(
        arcs.iter().all(|a| a.convex_outward),
        "Ellipse arcs should all be convex-outward"
    );
    assert_eq!(
        count_lines(&hull),
        0,
        "Ellipse hull should have no bitangent lines"
    );
}

#[test]
fn test_visual_single_dent() {
    let segs = make_single_dent();
    let (arcs, hull) = run_and_visualize(
        "single_dent",
        "Single dent (5 segments, Q4 dips inward)",
        &segs,
    );

    // Should have both convex and concave arcs
    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Should have convex arcs"
    );
    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        1,
        "Single dent should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_two_opposite_dents() {
    let segs = make_two_opposite_dents();
    let (arcs, hull) = run_and_visualize(
        "two_opposite_dents",
        "Two opposite dents (6 segments, Q2 and Q4)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        2,
        "Two opposite dents should produce exactly 2 bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_deep_single_dent() {
    let segs = make_deep_single_dent();
    let (arcs, hull) = run_and_visualize(
        "deep_single_dent",
        "Deep single dent (5 segments, midpoint near center)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        1,
        "Deep dent should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_peanut() {
    let segs = make_peanut();
    let (arcs, hull) =
        run_and_visualize_debug("peanut", "Peanut shape (8 segments, narrow waist)", &segs);

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Peanut should have concave arcs at the waist"
    );
    assert_eq!(
        count_lines(&hull),
        2,
        "Peanut should produce exactly 2 bitangent lines (one per waist side), got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_star_3dents() {
    let segs = make_star_3dents();
    let (arcs, hull) = run_and_visualize(
        "star_3dents",
        "Star with 3 dents (9 segments, dents at 90/210/330 deg)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Star should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        3,
        "Star with 3 dents should produce exactly 3 bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_figure_8() {
    let segs = make_figure_8();
    let (_arcs, hull) = run_and_visualize(
        "figure_8",
        "Figure-8 (4 segments, self-intersecting, two lobes)",
        &segs,
    );

    // The hull must be non-empty and all bitangent lines must be supporting.
    assert!(!hull.is_empty(), "Figure-8 hull should not be empty");
    assert_eq!(
        count_lines(&hull),
        0,
        "Figure-8 hull should have no bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_limacon() {
    let segs = make_limacon();
    let (_arcs, hull) = run_and_visualize(
        "limacon",
        "Limacon with inner loop (4 segments, self-intersecting)",
        &segs,
    );

    assert!(!hull.is_empty(), "Limacon hull should not be empty");
    assert_eq!(
        count_lines(&hull),
        1,
        "Limacon should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_trefoil() {
    let segs = make_trefoil();
    let (_arcs, hull) = run_and_visualize_debug(
        "trefoil",
        "Trefoil (6 segments, 3-fold self-intersecting)",
        &segs,
    );

    assert!(!hull.is_empty(), "Trefoil hull should not be empty");
    assert_eq!(
        count_lines(&hull),
        3,
        "Trefoil should produce exactly 3 bitangent lines (one per concave gap), got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_asymmetric_dent() {
    let segs = make_asymmetric_dent();
    let (arcs, hull) = run_and_visualize(
        "asymmetric_dent",
        "Asymmetric dent (6 segments, dent at 20 degrees)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Asymmetric dent should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        1,
        "Asymmetric dent should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_elongated_with_dent() {
    let segs = make_elongated_with_dent();
    let (arcs, hull) = run_and_visualize(
        "elongated_with_dent",
        "Elongated ellipse with dent (5 segments, 4x horizontal)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Elongated shape with dent should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        1,
        "Elongated shape with dent should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_three_adjacent_dents() {
    let segs = make_three_adjacent_dents();
    let (arcs, hull) = run_and_visualize_debug(
        "three_adjacent_dents",
        "Three adjacent dents (9 segments, dents at 30/90/150 deg)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Three-dent shape should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        3,
        "Three adjacent dents should produce exactly 3 bitangent lines (one per dent), got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_deep_w_dents() {
    let segs = make_deep_w_dents();
    let (arcs, hull) = run_and_visualize_debug(
        "deep_w_dents",
        "Deep W dents (6 segments, 2 deep dents forcing intersection resolution)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Deep W shape should have concave arcs"
    );
    // The two per-dent bitangents should intersect and be merged into a
    // single bitangent from ~0° to ~180°, or resolved into valid non-crossing
    // bitangents. Either way, all hull lines must be supporting.
    assert_eq!(
        count_lines(&hull),
        2,
        "Deep W shape should produce exactly 2 bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_near_cusp() {
    let segs = make_near_cusp();
    let (arcs, hull) = run_and_visualize(
        "near_cusp",
        "Near-cusp teardrop (4 segments, tight tip)",
        &segs,
    );

    // Should have both convex and concave arcs due to curvature reversal
    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Near-cusp shape should have convex arcs"
    );
    assert!(!hull.is_empty(), "Near-cusp hull should not be empty");
    assert_eq!(
        count_lines(&hull),
        0,
        "Near-cusp hull should have no bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_asymmetric_blob() {
    let segs = make_asymmetric_blob();
    let (arcs, hull) = run_and_visualize(
        "asymmetric_blob",
        "Asymmetric blob (4 segments, concave dent on left)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Should have convex arcs"
    );
    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        1,
        "Asymmetric blob should produce exactly 1 bitangent line, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_wiggly_5seg() {
    let segs = make_wiggly_5seg();
    let (arcs, hull) = run_and_visualize_debug(
        "wiggly_5seg",
        "Wiggly 5-segment shape (multiple inflections, concave regions)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Should have convex arcs"
    );
    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs"
    );
    assert_eq!(
        count_lines(&hull),
        2,
        "Wiggly 5seg should produce exactly 2 bitangent lines, got {}",
        count_lines(&hull)
    );
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_two_adjacent_dips() {
    let segs = make_two_adjacent_dips();
    let (arcs, hull) = run_and_visualize_debug(
        "two_adjacent_dips",
        "Two adjacent dips (7 segs, dents at 30/90 deg sharing boundary at 60 deg)",
        &segs,
    );

    // Both convex and concave arcs must be present
    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Should have convex arcs"
    );
    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs from the two dents"
    );

    // The two adjacent dents form a single contiguous concave bay from 0° to 120°.
    // The algorithm must find at least one bitangent line bridging that bay.
    assert!(
        count_lines(&hull) == 1,
        "Two adjacent dips should produce at 1 bitangent line, got {}",
        count_lines(&hull)
    );

    // All bitangent lines must be globally supporting (entire curve on one side).
    assert_lines_are_supporting(&hull, &segs);
}

#[test]
fn test_visual_two_adjacent_dips_asymmetric() {
    let segs = make_two_adjacent_dips_asymmetric();
    let (arcs, hull) = run_and_visualize_debug(
        "two_adjacent_dips_asymmetric",
        "Two adjacent dips asymmetric (7 segs, r=0.3 and r=0.5 dents sharing boundary at 60 deg)",
        &segs,
    );

    assert!(
        arcs.iter().any(|a| a.convex_outward),
        "Should have convex arcs"
    );
    assert!(
        arcs.iter().any(|a| !a.convex_outward),
        "Should have concave arcs from the asymmetric dents"
    );

    // Even with asymmetric depths, the concave bay must still be bridged.
    assert!(
        count_lines(&hull) == 1,
        "Asymmetric adjacent dips should produce 1 bitangent line, got {}",
        count_lines(&hull)
    );

    assert_lines_are_supporting(&hull, &segs);
}

// ---------------------------------------------------------------------------
// Sanity checks on shape construction
// ---------------------------------------------------------------------------

/// Verify that all test shapes are closed: last p3 == first p0.
#[test]
fn test_shapes_are_closed() {
    let shapes: Vec<(&str, Vec<CubicBez>)> = vec![
        ("circle", make_circle()),
        ("ellipse", make_ellipse()),
        ("single_dent", make_single_dent()),
        ("two_opposite_dents", make_two_opposite_dents()),
        ("deep_single_dent", make_deep_single_dent()),
        ("peanut", make_peanut()),
        ("star_3dents", make_star_3dents()),
        ("figure_8", make_figure_8()),
        ("limacon", make_limacon()),
        ("trefoil", make_trefoil()),
        ("asymmetric_dent", make_asymmetric_dent()),
        ("elongated_with_dent", make_elongated_with_dent()),
        ("three_adjacent_dents", make_three_adjacent_dents()),
        ("deep_w_dents", make_deep_w_dents()),
        ("near_cusp", make_near_cusp()),
        ("asymmetric_blob", make_asymmetric_blob()),
        ("wiggly_5seg", make_wiggly_5seg()),
        ("two_adjacent_dips", make_two_adjacent_dips()),
        (
            "two_adjacent_dips_asymmetric",
            make_two_adjacent_dips_asymmetric(),
        ),
    ];

    for (name, segs) in &shapes {
        let first_p0 = segs.first().unwrap().p0;
        let last_p3 = segs.last().unwrap().p3;
        let dist = ((first_p0.x - last_p3.x).powi(2) + (first_p0.y - last_p3.y).powi(2)).sqrt();
        assert!(
            dist < 1e-10,
            "Shape '{}' is not closed: first p0={:?}, last p3={:?}, dist={}",
            name,
            first_p0,
            last_p3,
            dist
        );
    }
}

/// Verify that all test shapes are G1-continuous at segment junctions:
/// (P2_i, P3_i, P1_{i+1}) must be collinear with same tangent direction.
///
/// Self-intersecting shapes (figure_8, limacon, trefoil) are excluded because
/// they are intentionally NOT G1 at their self-intersection seams.
#[test]
fn test_shapes_are_g1_continuous() {
    let shapes: Vec<(&str, Vec<CubicBez>)> = vec![
        ("circle", make_circle()),
        ("ellipse", make_ellipse()),
        ("single_dent", make_single_dent()),
        ("two_opposite_dents", make_two_opposite_dents()),
        ("deep_single_dent", make_deep_single_dent()),
        ("peanut", make_peanut()),
        ("star_3dents", make_star_3dents()),
        ("asymmetric_dent", make_asymmetric_dent()),
        ("elongated_with_dent", make_elongated_with_dent()),
        ("three_adjacent_dents", make_three_adjacent_dents()),
        ("deep_w_dents", make_deep_w_dents()),
        ("near_cusp", make_near_cusp()),
        ("asymmetric_blob", make_asymmetric_blob()),
        ("wiggly_5seg", make_wiggly_5seg()),
        ("two_adjacent_dips", make_two_adjacent_dips()),
        (
            "two_adjacent_dips_asymmetric",
            make_two_adjacent_dips_asymmetric(),
        ),
    ];

    for (name, segs) in &shapes {
        let n = segs.len();
        for i in 0..n {
            let j = (i + 1) % n;
            let p2 = segs[i].p2;
            let p3 = segs[i].p3;
            let p1_next = segs[j].p1;
            let p0_next = segs[j].p0;

            // C0: p3 == p0_next
            let c0_dist = ((p3.x - p0_next.x).powi(2) + (p3.y - p0_next.y).powi(2)).sqrt();
            assert!(
                c0_dist < 1e-10,
                "Shape '{}' seg {}->{}: C0 break, p3={:?} != p0_next={:?}",
                name,
                i,
                j,
                p3,
                p0_next
            );

            // G1: tangent leaving seg i must be parallel to tangent entering seg j
            let t_out = kurbo::Vec2::new(p3.x - p2.x, p3.y - p2.y);
            let t_in = kurbo::Vec2::new(p1_next.x - p3.x, p1_next.y - p3.y);

            let mag_out = (t_out.x * t_out.x + t_out.y * t_out.y).sqrt();
            let mag_in = (t_in.x * t_in.x + t_in.y * t_in.y).sqrt();

            // Skip if either tangent is degenerate
            if mag_out < 1e-12 || mag_in < 1e-12 {
                continue;
            }

            // Collinearity: normalized cross product ~ 0
            let cross = t_out.x * t_in.y - t_out.y * t_in.x;
            let cross_normalized = cross / (mag_out * mag_in);
            assert!(
                cross_normalized.abs() < 1e-6,
                "Shape '{}' seg {}->{}: not collinear, cross={:.2e}, t_out={:?}, t_in={:?}",
                name,
                i,
                j,
                cross_normalized,
                t_out,
                t_in
            );

            // Same direction: dot product must be positive
            let dot = t_out.x * t_in.x + t_out.y * t_in.y;
            assert!(
                dot > 0.0,
                "Shape '{}' seg {}->{}: tangent reversal, dot={:.4}",
                name,
                i,
                j,
                dot
            );
        }
    }
}
