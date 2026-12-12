//! Core of the bridge game: a graph of joints and members, a corotational 3D
//! beam FEM, and an HHT-alpha implicit solver with an energy ledger.
//!
//! No Bevy here on purpose. This crate builds and tests on its own, so the
//! physics can be checked without a window or a GPU.

pub mod car;
pub mod fem;
pub mod graph;
pub mod model;
pub mod scene;
pub mod so3;
pub mod solver;

pub use car::Car;
pub use graph::{Edge, Graph, Node, Section, Violation};
pub use model::{dof, Model, NodeState};
pub use solver::{Solver, StepReport};
