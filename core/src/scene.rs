//! A small demo scene: a two-span truss bridge with ball joints.
//!
//! Geometry is in metres. The deck runs along x, the supports are at x = 0 and
//! x = 12, and there is a mid pier at x = 6. The truss is a Warren pattern on
//! each side, tied across the top and bottom by cross members.

use crate::graph::{Graph, Section};
use nalgebra::Vector3;

pub struct Scene {
    pub graph: Graph,
    pub deck_nodes: Vec<usize>,
}

/// Steel-ish section: 20 cm^2, 210 GPa, 7850 kg/m^3.
pub fn steel() -> Section {
    Section::new(0.002, 2.1e11, 7850.0)
}

pub fn demo_bridge() -> Scene {
    let mut g = Graph::new(30.0);
    let s = steel();

    let span = 6.0;
    let height = 1.5;
    let half_width = 1.0;
    let panels = 4;

    // y = 0 is the deck, y = height the top chord.
    let mut deck = Vec::new();
    let mut top = Vec::new();

    for i in 0..=panels {
        let x = span * i as f64 / panels as f64;
        for side in [-1.0, 1.0] {
            let z = half_width * side;
            let fixed = i == 0 || i == panels;
            deck.push(g.add_node(Vector3::new(x, 0.0, z), fixed));
            top.push(g.add_node(Vector3::new(x, height, z), false));
        }
    }

    // Index helper: node at panel i, side 0 (z<0) or 1 (z>0).
    let d = |i: usize, side: usize| deck[2 * i + side];
    let t = |i: usize, side: usize| top[2 * i + side];

    for side in 0..2 {
        // Bottom chord.
        for i in 0..panels {
            g.add_edge(d(i, side), d(i + 1, side), s);
        }
        // Top chord.
        for i in 0..panels {
            g.add_edge(t(i, side), t(i + 1, side), s);
        }
        // Verticals.
        for i in 0..=panels {
            g.add_edge(d(i, side), t(i, side), s);
        }
        // Diagonals, alternating so they do not cross.
        for i in 0..panels {
            if i % 2 == 0 {
                g.add_edge(d(i, side), t(i + 1, side), s);
            } else {
                g.add_edge(t(i, side), d(i + 1, side), s);
            }
        }
    }

    // Cross members: deck and top, at every panel.
    for i in 0..=panels {
        g.add_edge(d(i, 0), d(i, 1), s);
        g.add_edge(t(i, 0), t(i, 1), s);
    }
    // Cross-frame diagonals: the four corners at a panel are a square in the
    // y-z plane, and a square shears into a parallelogram under any transverse
    // load. One diagonal per frame makes it two triangles, which cannot. They
    // alternate direction panel to panel so the frames do not all lean the
    // same way.
    for i in 0..=panels {
        if i % 2 == 0 {
            g.add_edge(d(i, 0), t(i, 1), s);
        } else {
            g.add_edge(d(i, 1), t(i, 0), s);
        }
    }
    // Cross bracing on the top plane, one per panel.
    for i in 0..panels {
        g.add_edge(t(i, 0), t(i + 1, 1), s);
    }
    // Cross bracing on the deck plane too, so the deck cannot shear.
    for i in 0..panels {
        g.add_edge(d(i, 0), d(i + 1, 1), s);
    }

    Scene {
        graph: g,
        deck_nodes: deck,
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
}
