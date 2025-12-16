use std::cmp::Ordering;

#[derive(Debug, Clone, Copy, PartialEq)]
struct Point {
    x: f64,
    y: f64,
}

impl Point {
    fn new(x: f64, y: f64) -> Self {
        Point { x, y }
    }
}

// Determines the orientation of the triplet (p, q, r).
// Returns > 0 if CCW, < 0 if CW, and 0 if collinear.
fn cross_product(p: Point, q: Point, r: Point) -> f64 {
    (q.x - p.x) * (r.y - p.y) - (q.y - p.y) * (r.x - p.x)
}

// Distance squared between two points (to avoid expensive sqrt)
fn dist_sq(p: Point, q: Point) -> f64 {
    (p.x - q.x).powi(2) + (p.y - q.y).powi(2)
}

/// Graham Scan Algorithm O(n log n)
/// Computes the convex hull of a set of points.
fn graham_scan(mut points: Vec<Point>) -> Vec<Point> {
    let n = points.len();
    if n <= 2 {
        return points;
    }

    // 1. Find the bottom-most point (and left-most if ties)
    // Swap it to index 0
    let mut min_idx = 0;
    for i in 1..n {
        if points[i].y < points[min_idx].y
            || (points[i].y == points[min_idx].y && points[i].x < points[min_idx].x)
        {
            min_idx = i;
        }
    }
    points.swap(0, min_idx);
    let p0 = points[0];

    // 2. Sort the remaining points by polar angle with respect to p0
    points[1..].sort_by(|a, b| {
        let cp = cross_product(p0, *a, *b);
        if cp > 0.0 {
            Ordering::Less // a is counter-clockwise from b
        } else if cp < 0.0 {
            Ordering::Greater // a is clockwise from b
        } else {
            // Collinear: keep the one further from p0
            if dist_sq(p0, *a) < dist_sq(p0, *b) {
                Ordering::Less
            } else {
                Ordering::Greater
            }
        }
    });

    // 3. Build the hull
    let mut hull = Vec::new();
    hull.push(points[0]);
    hull.push(points[1]);

    for i in 2..n {
        while hull.len() >= 2 {
            let top = hull[hull.len() - 1];
            let next_to_top = hull[hull.len() - 2];
            // If the turn is not CCW, pop the stack
            if cross_product(next_to_top, top, points[i]) <= 0.0 {
                hull.pop();
            } else {
                break;
            }
        }
        hull.push(points[i]);
    }

    hull
}

/// Finds the point in a convex polygon `poly` that maximizes the angle
/// relative to `p` (i.e., the tangent point).
/// This is the "tangent search" that usually runs in O(log m).
/// For simplicity here, we use a linear scan O(m), but strictly
/// speaking, Chan's algo requires binary search here for optimal complexity.
/// However, practically, linear scan on small mini-hulls is often acceptable
/// or even faster due to overhead.
///
/// Returns the index of the tangent point in `poly`.
fn find_tangent_linear(p: Point, poly: &[Point]) -> usize {
    let mut best_idx = 0;
    // We want the point q in poly such that p->q makes the "most right" turn
    // (smallest angle) relative to the previous hull edge.
    // Actually, simpler: we need the point q such that all other points
    // lie to the left of the line p->q (CCW winding).
    
    // For the very first point of the hull, we pick an arbitrary previous vector.
    // But actually, we just need to maximize the cross product logic relative to the current point p.
    // We want the point q that maximizes the turn to the right (Clockwise) 
    // compared to any other point.
    
    // In standard Jarvis, we compare points. Here we compare vertices of a polygon.
    // The "best" point q is the one where cross_product(p, q, r) >= 0 for all r in poly.
    
    for i in 1..poly.len() {
        // If poly[i] is to the right of line p->poly[best_idx], it is a better candidate
        // Note: We use relative orientation.
        // We want the right-most point (Clockwise).
        if cross_product(p, poly[best_idx], poly[i]) < 0.0 { 
            best_idx = i;
        } else if cross_product(p, poly[best_idx], poly[i]) == 0.0 {
            // If collinear, take the one furthest away
             if dist_sq(p, poly[i]) > dist_sq(p, poly[best_idx]) {
                 best_idx = i;
             }
        }
    }
    best_idx
}

/// One iteration of Chan's algorithm with a fixed guess for hull size `m`.
/// Returns Some(hull) if successful, or None if `m` was too small.
fn chans_algorithm_iteration(points: &[Point], m: usize) -> Option<Vec<Point>> {
    let n = points.len();
    
    // 1. Partition points into subsets of size m
    let mut mini_hulls = Vec::new();
    for chunk in points.chunks(m) {
        let hull = graham_scan(chunk.to_vec());
        mini_hulls.push(hull);
    }

    // 2. Run Jarvis March logic using the mini-hulls
    // Find the absolute bottom-left point to start
    let mut hull = Vec::new();
    
    // Find global lowest point
    let mut start_point = mini_hulls[0][0];
    let mut start_hull_idx = 0;
    let mut start_pt_idx = 0;

    for (h_idx, mh) in mini_hulls.iter().enumerate() {
        for (p_idx, p) in mh.iter().enumerate() {
            if p.y < start_point.y || (p.y == start_point.y && p.x < start_point.x) {
                start_point = *p;
                start_hull_idx = h_idx;
                start_pt_idx = p_idx;
            }
        }
    }

    let mut current_point = start_point;
    hull.push(start_point);

    // We iterate at most m times. If we don't close the loop by then, we abort.
    for _step in 0..m {
        let mut next_point = mini_hulls[0][0];
        // We might pick the same point initially, need to handle that carefully
        // or just rely on the loop to find a better one.
        
        // For each mini-hull, find the tangent point
        let mut best_candidate_found = false;

        for mh in &mini_hulls {
             let tangent_idx = find_tangent_linear(current_point, mh);
             let candidate = mh[tangent_idx];
             
             if candidate == current_point { continue; } // Skip self

             if !best_candidate_found {
                 next_point = candidate;
                 best_candidate_found = true;
                 continue;
             }

             // Standard Jarvis check: is candidate to the right of current->next_point?
             let cp = cross_product(current_point, next_point, candidate);
             if cp < 0.0 { // Clockwise means candidate is "more right"
                 next_point = candidate;
             } else if cp == 0.0 {
                 // Collinear: take the one further away
                 if dist_sq(current_point, candidate) > dist_sq(current_point, next_point) {
                     next_point = candidate;
                 }
             }
        }

        // Check if we closed the loop
        if next_point == start_point {
            return Some(hull);
        }

        hull.push(next_point);
        current_point = next_point;
    }

    // If we exit the loop without returning, m was too small
    None
}

/// The main entry point for Chan's Algorithm
pub(crate) fn chans_algorithm(points: Vec<Point>) -> Vec<Point> {
    let n = points.len();
    if n <= 3 {
        return graham_scan(points); // Trivial case
    }

    // We try values of m = 2^(2^t).
    // t = 1 => m = 4
    // t = 2 => m = 16
    // t = 3 => m = 256 ...
    let mut t = 1;
    loop {
        let m = std::cmp::min((2_usize).pow(2_u32.pow(t)), n);
        
        if let Some(hull) = chans_algorithm_iteration(&points, m) {
            return hull;
        }
        
        if m >= n {
            // Should not happen if logic is correct, but safety break
            // Fallback to full Graham Scan if something goes wrong
            return graham_scan(points);
        }
        t += 1;
    }
}

fn main() {
    let points = vec![
        Point::new(0.0, 0.0),
        Point::new(1.0, 4.0),
        Point::new(3.0, 1.0),
        Point::new(3.0, 3.0),
        Point::new(5.0, 5.0),
        Point::new(5.0, 0.0),
        Point::new(2.0, 2.0), // Interior point
        Point::new(1.0, 1.0), // Interior point
    ];

    let hull = chans_algorithm(points);

    println!("Convex Hull Points:");
    for p in hull {
        println!("({}, {})", p.x, p.y);
    }
}