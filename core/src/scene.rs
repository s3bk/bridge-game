//! The demo scene: a single-span through-truss bridge with a deck.
//!
//! Geometry is in metres. The deck runs along x from 0 to 12, the truss is
//! 1.8 m deep and 2.4 m wide, and both ends are fixed. The deck is a slab
//! between two longitudinal chords with a floor beam at every panel point, so
//! a wheel load travels through the floor beam into the truss, which is the
//! path a real deck takes.
//!
//! Every pair of members at a joint keeps at least 30 degrees, which is the
//! game's rule: two members that fold into each other have no joint left.

use crate::graph::{Graph, Section};
use nalgebra::Vector3;

pub struct Scene {
    pub graph: Graph,
    /// Every deck node, both sides, every panel: where a uniform deck load
    /// goes.
    pub deck_nodes: Vec<usize>,
    /// The deck surface as (left, right) node pairs along the span, so the
    /// page can draw the slab and the car can follow it.
    pub deck_line: Vec<(usize, usize)>,
    /// x of each deck line pair.
    pub deck_x: Vec<f64>,
    /// Deck height with nothing loaded.
    pub deck_y: f64,
    pub span: f64,
}

/// 30 cm^2 of S355: 1.07 MN of axial capacity, 23.6 kg per metre.
pub fn steel() -> Section {
    Section::steel(0.003)
}

pub fn demo_bridge() -> Scene {
    let mut g = Graph::new(30.0);
    let s = steel();

    let panels = 6;
    let span = 12.0;
    let panel = span / panels as f64;
    let height = 1.8;
    let half_width = 1.2;

    // Two lines of deck nodes and two of top chord, one node per line per
    // panel point.
    let mut deck: Vec<[usize; 2]> = Vec::new();
    let mut top: Vec<[usize; 2]> = Vec::new();
    for i in 0..=panels {
        let x = panel * i as f64;
        let fixed = i == 0 || i == panels;
        deck.push([
            g.add_node(Vector3::new(x, 0.0, -half_width), fixed),
            g.add_node(Vector3::new(x, 0.0, half_width), fixed),
        ]);
        top.push([
            g.add_node(Vector3::new(x, height, -half_width), false),
            g.add_node(Vector3::new(x, height, half_width), false),
        ]);
    }

    // Chords.
    for i in 0..panels {
        for k in 0..2 {
            g.add_edge(deck[i][k], deck[i + 1][k], s);
            g.add_edge(top[i][k], top[i + 1][k], s);
        }
    }

    for i in 0..=panels {
        for k in 0..2 {
            g.add_edge(deck[i][k], top[i][k], s);
        }
        // Floor beam: the car's weight arrives here.
        g.add_edge(deck[i][0], deck[i][1], s);
        g.add_edge(top[i][0], top[i][1], s);
        // Cross-frame diagonal. The four corners at a panel are a rectangle in
        // the y-z plane, and a rectangle shears into a parallelogram under any
        // transverse load. One diagonal per frame makes it two triangles,
        // which cannot. They alternate so the frames do not all lean the same
        // way.
        if i % 2 == 0 {
            g.add_edge(deck[i][0], top[i][1], s);
        } else {
            g.add_edge(deck[i][1], top[i][0], s);
        }
    }

    for i in 0..panels {
        for k in 0..2 {
            // Side diagonals, alternating so they do not cross.
            if i % 2 == 0 {
                g.add_edge(deck[i][k], top[i + 1][k], s);
            } else {
                g.add_edge(top[i][k], deck[i + 1][k], s);
            }
        }
        // One diagonal per panel in the deck plane and in the top plane, or
        // the plane shears: the transverse members and the chords alone are a
        // rectangle, and a rectangle is a mechanism.
        g.add_edge(deck[i][0], deck[i + 1][1], s);
        g.add_edge(top[i][0], top[i + 1][1], s);
    }

    let deck_nodes: Vec<usize> = deck.iter().flat_map(|d| [d[0], d[1]]).collect();
    Scene {
        graph: g,
        deck_nodes,
        deck_line: deck.iter().map(|d| (d[0], d[1])).collect(),
        deck_x: (0..=panels).map(|i| panel * i as f64).collect(),
        deck_y: 0.0,
        span,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn demo_bridge_is_connected_and_supported() {
        let sc = demo_bridge();
        assert_eq!(sc.graph.components().len(), 1);
        assert!(sc.graph.unsupported().is_empty());
    }

    #[test]
    fn demo_bridge_has_no_angle_violations() {
        let sc = demo_bridge();
        let v = sc.graph.violations();
        assert!(v.is_empty(), "{v:?}");
    }

    #[test]
    fn demo_bridge_is_statically_sound() {
        // Every joint must have at least three members or be a support, or it
        // is a hinge in a plane. And no member may be a duplicate.
        let sc = demo_bridge();
        for (i, n) in sc.graph.nodes.iter().enumerate() {
            let deg = sc.graph.incident(i).len();
            assert!(
                deg >= 3 || n.fixed,
                "node {i} has degree {deg} and is not fixed"
            );
        }
        let mut seen = std::collections::HashSet::new();
        for e in &sc.graph.edges {
            let key = (e.a.min(e.b), e.a.max(e.b));
            assert!(seen.insert(key), "duplicate member {key:?}");
        }
    }

    #[test]
    fn deck_line_runs_along_the_span() {
        let sc = demo_bridge();
        assert_eq!(sc.deck_line.len(), sc.deck_x.len());
        assert!((sc.deck_x[0] - 0.0).abs() < 1e-12);
        assert!((sc.deck_x[sc.deck_x.len() - 1] - sc.span).abs() < 1e-12);
        for w in sc.deck_x.windows(2) {
            assert!(w[1] > w[0], "deck x must increase");
        }
        // Both ends are supports, and the deck nodes are on the deck.
        for (i, &(l, r)) in sc.deck_line.iter().enumerate() {
            let x = sc.deck_x[i];
            assert!((sc.graph.nodes[l].pos.x - x).abs() < 1e-12);
            assert!((sc.graph.nodes[r].pos.x - x).abs() < 1e-12);
            assert!(sc.graph.nodes[l].pos.y.abs() < 1e-12);
            assert!(sc.graph.nodes[l].pos.z < sc.graph.nodes[r].pos.z);
        }
    }
}
