# bridge-game

A 3D bridge construction game. Bevy for the shell, a custom FEM solver for the
structure. This crate is the solver and the graph; it has no Bevy dependency, so
it builds and tests without a GPU.

## What is here

`core/` is `bridge-core`:

- **`graph.rs`** the bridge as a graph. Nodes are joints, edges are members.
  A node has a position and a `fixed` flag. The graph answers the build-time
  questions: which pairs of members fold closer than the minimum angle
  (`violations`), which connected pieces have no support (`unsupported`).
- **`fem.rs`** two element kernels, both conservative. A corotational axial bar
  with a geometric stiffness term, so a member in compression softens and
  buckles. A one-sided penalty spring on the angle between two members at a
  joint, active only below the minimum angle.
- **`model.rs`** the assembled system: 3 DOFs per node (ball joints, no nodal
  rotation), lumped mass, residual, tangent, and the energy terms.
- **`solver.rs`** implicit HHT-alpha with a Newton solve per step, plus the
  energy ledger.
- **`scene.rs`** a demo two-span Warren truss bridge, 20 nodes, 52 members.

## The two requirements, and where they are enforced

**Energy may leave, never appear.** HHT-alpha (`alpha` in [-1/3, 0]) is
unconditionally stable and dissipates the high-frequency modes numerically, so
energy leaves. For the other half: HHT-alpha is provably dissipative only for
linear problems, and a snap-through is not linear, so a step there can gain a
fraction of a percent. `energy_projection` therefore removes any gain from the
kinetic energy at the end of the step. The guarantee is exact, and
`StepReport::energy_projected` says how much was taken. The ledger
(`energy_error`, `ledger_ok`, `worst_gain`) is the check that it stayed exact.

**Impulse.** With ball joints and no contacts yet, internal member forces come
in equal and opposite pairs, so linear momentum is conserved by construction;
`fem::bar` returns `fa = -fb` and a test asserts it. Angular momentum about a
joint is conserved too, because the bar force is along the member. Contacts
(deck on ground, debris on deck) are where a real impulse solver is needed, and
that is not written yet.

## Run it

```
cargo test
cargo run --example demo
cargo run --example snap
```

`demo` builds the bridge, runs half a second of simulated time with 5 kN on
every deck node, and prints the ledger: 500 of 500 steps converged, mid-span
deflection 0.23 mm, worst energy gain -1.4e-7 J (negative, so nothing was
gained and the projection never fired). `snap` sweeps the load on a shallow
two-bar truss and shows the limit point: the apex sits at 0.0498 m under 1 kN,
drops to 0.0082 m at 30 kN, and is below the supports (-0.033 m) at 200 kN.
The dynamic overshoot past the limit point is why 50 kN lands back at 0.0397 m
on the far branch rather than staying down.

## Known limits

- The angle constraint is a penalty, not a Lagrange multiplier. It is stiff
  (1e7 N/rad by default) and it can be violated by a small amount under load.
  A proper constraint solver would make it exact.
- No contacts, no friction, no plasticity, no member fracture yet.
- No rotational DOFs: ball joints only, as asked. Bending stiffness needs a
  frame element with nodal rotations, which is the next element to add.
- The mass matrix is lumped. Consistent mass would be more accurate at the same
  cost per step and is a small change.
