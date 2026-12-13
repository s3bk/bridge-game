//! The demo scene: a single-span deck truss with the deck on top.
//!
//! Geometry is in metres. The deck runs along x from 0 to 12 at y = 0, the
//! truss hangs 1.8 m below it and is 2.4 m wide, and both deck ends are fixed
//! to the abutments. The deck is a slab on top of the upper chord, so the car
//! drives over the bracing instead of through it: in a through truss the cross
//! frames pass through the traffic envelope, and a car drawn inside them is a
//! car driving through steel.
//!
//! The deck nodes are the upper chord nodes, which is what a deck truss means:
//! a wheel load goes into the slab, into the upper chord, and down through the
//! verticals and diagonals to the lower chord and the abutments.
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
    /// Height of the deck surface above the deck chord, in metres: the slab
    /// sits on top of the upper chord, so the car drives over the bracing
    /// instead of through it.
    pub deck_top: f64,
    pub span: f64,
    /// The gorge the bridge crosses, as (left, right) x in metres: open air
    /// between the two abutments, plateau on either side.
    pub gorge: (f64, f64),
    /// The canyon floor, in metres below the deck. A car that loses the deck
    /// falls to it and stops there instead of falling forever.
    pub canyon_floor: f64,
}

/// 30 cm^2 of S355: 1.07 MN of axial capacity, 23.6 kg per metre.
/// The demo bridge's members: a 200 mm square hollow section with an 8 mm
/// wall, in S355.
///
/// The area is what the bridge carries. At 0.003 m^2 (a 100 mm SHS) the span
/// was already past capacity at 140 kN per deck node: ten members had yielded,
/// the deck sat 2 cm down for good, and after a lorry had passed it crept back
/// over ten seconds instead of springing back, because a yielded member keeps
/// only a hundredth of its axial stiffness. A 12 m road bridge does not have
/// 100 mm chords; 0.006 m^2 is a 195 mm SHS, which is what a truss of this
/// span is built from, and it keeps the slider's normal range elastic.
pub fn steel() -> Section {
    Section::steel(0.006)
}

pub fn demo_bridge() -> Scene {
    let mut g = Graph::new(30.0);
    let s = steel();

    let panels = 6;
    let span = 12.0;
    let panel = span / panels as f64;
    let depth = 1.8;
    let half_width = 1.2;

    // The deck line is the upper chord: two lines of nodes, one per panel
    // point, with the ends fixed to the abutments. The lower chord hangs
    // below it.
    let mut deck: Vec<[usize; 2]> = Vec::new();
    let mut low: Vec<[usize; 2]> = Vec::new();
    for i in 0..=panels {
        let x = panel * i as f64;
        let fixed = i == 0 || i == panels;
        deck.push([
            g.add_node(Vector3::new(x, 0.0, -half_width), fixed),
            g.add_node(Vector3::new(x, 0.0, half_width), fixed),
        ]);
        low.push([
            g.add_node(Vector3::new(x, -depth, -half_width), false),
            g.add_node(Vector3::new(x, -depth, half_width), false),
        ]);
    }

    // Chords, top and bottom.
    for i in 0..panels {
        for k in 0..2 {
            g.add_edge(deck[i][k], deck[i + 1][k], s);
            g.add_edge(low[i][k], low[i + 1][k], s);
        }
    }

    for i in 0..=panels {
        for k in 0..2 {
            // Vertical post.
            g.add_edge(deck[i][k], low[i][k], s);
        }
        // Floor beam at the bottom and cross member at the top.
        g.add_edge(low[i][0], low[i][1], s);
        g.add_edge(deck[i][0], deck[i][1], s);
        // Cross-frame diagonal. The four corners at a panel point are a
        // rectangle in the y-z plane, and a rectangle shears into a
        // parallelogram under any transverse load. One diagonal per frame
        // makes it two triangles, which cannot. It runs from the deck down to
        // the far side of the lower chord, so it is entirely below the slab
        // and the car never meets it. They alternate so the frames do not all
        // lean the same way.
        if i % 2 == 0 {
            g.add_edge(deck[i][0], low[i][1], s);
        } else {
            g.add_edge(deck[i][1], low[i][0], s);
        }
    }

    for i in 0..panels {
        for k in 0..2 {
            // Side diagonals, alternating so they do not cross.
            if i % 2 == 0 {
                g.add_edge(deck[i][k], low[i + 1][k], s);
            } else {
                g.add_edge(low[i][k], deck[i + 1][k], s);
            }
        }
        // One diagonal per panel in the deck plane and in the lower plane, or
        // the plane shears: the transverse members and the chords alone are a
        // rectangle, and a rectangle is a mechanism. The deck-plane one is
        // under the slab, so the car drives over it.
        g.add_edge(deck[i][0], deck[i + 1][1], s);
        g.add_edge(low[i][0], low[i + 1][1], s);
    }

    let deck_nodes: Vec<usize> = deck.iter().flat_map(|d| [d[0], d[1]]).collect();
    Scene {
        graph: g,
        deck_nodes,
        deck_line: deck.iter().map(|d| (d[0], d[1])).collect(),
        deck_x: (0..=panels).map(|i| panel * i as f64).collect(),
        deck_y: 0.0,
        deck_top: 0.25,
        span,
        gorge: (0.0, span),
        canyon_floor: -14.0,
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

    #[test]
    fn the_truss_hangs_below_the_deck() {
        // The deck is the upper chord: every member that is not in the deck
        // plane must be at or below it, so nothing crosses the traffic
        // envelope above the slab.
        let sc = demo_bridge();
        let deck: std::collections::HashSet<usize> = sc.deck_nodes.iter().copied().collect();
        for e in &sc.graph.edges {
            let a = sc.graph.nodes[e.a].pos;
            let b = sc.graph.nodes[e.b].pos;
            assert!(a.y <= 1e-12 && b.y <= 1e-12, "member above the deck");
            // A member with both ends on the deck is in the deck plane, under
            // the slab; anything else goes down into the truss.
            if deck.contains(&e.a) && deck.contains(&e.b) {
                assert!(a.y.abs() < 1e-12 && b.y.abs() < 1e-12);
            }
        }
    }
}
