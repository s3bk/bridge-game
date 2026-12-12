# bridge-game

A 3D bridge construction game. Bevy for the shell, a custom FEM solver for the
structure. `core/` is the solver and the graph and has no Bevy dependency, so
it builds and tests without a GPU; `web/` is the wasm shell that runs it in a
browser.

## What is here

`core/` is `bridge-core`:

- **`graph.rs`** the bridge as a graph. Nodes are joints, edges are members.
  A node has a position and a `fixed` flag. The graph answers the build-time
  questions: which pairs of members fold closer than the minimum angle
  (`violations`), which connected pieces have no support (`unsupported`).
- **`fem.rs`** two element kernels, both conservative. A corotational axial bar
  with a geometric stiffness term, so a member in compression softens and
  buckles. A one-sided penalty spring on the angle between two members at a
  joint, active only below the minimum angle (kept as an option; the game rule
  is the break below).
- **`model.rs`** the assembled system: 3 DOFs per node (ball joints, no nodal
  rotation), lumped mass, residual, tangent, the energy terms, and the joint
  rule.
- **`solver.rs`** implicit HHT-alpha with a Newton solve per step, plus the
  energy ledger.
- **`scene.rs`** a demo two-span Warren truss bridge, 20 nodes, 52 members.

`web/` is `bridge-web`, the browser shell:

- **`src/lib.rs`** a `Game` object for JS: owns the model and the solver, steps
  them, and exposes positions, member end points, axial forces, fixed flags and
  the broken joints as flat arrays.
- **`index.html`** the page: WebGL2, members coloured by axial force, mouse
  orbit and zoom, a load slider and the run's numbers.
- **`build.sh`** the wasm build and the `wasm-bindgen` step.

## Joints: the minimum angle is a failure rule

Two members meeting at a joint must keep at least `min_angle` between them,
30 degrees by default (`Graph::new(30.0)`). If the angle closes below it, the
connection is broken: the two members come apart, each ending on a node of its
own at the same position and velocity, and the rest of the joint stays welded.
With only two members at the joint the original node keeps one of them, so no
empty node is left behind. Breaking is permanent and costs no energy, so the
energy ledger stays exact across it.

`Model::break_joints` is the rule, run at the end of every solver step;
`StepReport::broke` counts what failed in that step and `Model::broken` keeps
the record (node, the two members, the angle it failed at, the nodes it
became). `joint_break` turns the rule off; `angle_spring` instead holds the
angle with a one-sided penalty spring, which is the softer behaviour and can be
violated a little under load.

The angle is measured between the two members' directions away from the joint,
so 180 degrees is a straight run and small angles are the fold that fails. A
joint whose members are exactly collinear has no preferred fold direction, which
is why the demo scenes carry a millimetre of offset.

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
cargo run --example joints
```

## In the browser

`web/` is `bridge-web`, the wasm shell: it owns the model and the solver,
steps them, and hands the page flat arrays (node positions, member end points,
axial force per member, fixed flags, broken joints). No rendering in Rust, so
the same crate can be driven by a Bevy shell later without touching the
physics.

```
./web/build.sh                     # cargo build --target wasm32 + wasm-bindgen
python3 -m http.server 8099 --directory web
# open http://127.0.0.1:8099/index.html
```

`index.html` draws it with WebGL2 directly: members coloured by axial force
(blue tension, red compression), supports amber, free joints pale, failed
joints orange, a ground grid, orbit and zoom on the mouse. The HUD shows sim
time, steps, node and member counts, the largest sag, the broken-joint count,
the worst one-step energy gain and the minimum angle; the slider sets the load
per deck node and the log lists the joints that failed. `web/pkg` is build
output and is not in the repo, so run `build.sh` first.

Checked in Chrome: the demo bridge settles to 0.0002 m of sag under 5 kN per
deck node with no joint broken and a worst gain of 1.6e-11 J; at 400 kN per
node the joints fail one after another (each between 28.6 and 30.0 deg), the
bridge breaks into pieces and the pieces fall, with the energy ledger still
showing no gain.

`demo` builds the bridge, runs half a second of simulated time with 5 kN on
every deck node, and prints the ledger: 500 of 500 steps converged, mid-span
deflection 0.23 mm, worst energy gain -1.4e-7 J (negative, so nothing was
gained and the projection never fired). `snap` sweeps the load on a shallow
two-bar truss and shows the limit point: the apex sits at 0.0498 m under 1 kN,
drops to 0.0082 m at 30 kN, and is below the supports (-0.033 m) at 200 kN.
The dynamic overshoot past the limit point is why 50 kN lands back at 0.0397 m
on the far branch rather than staying down. `joints` folds a two-member chain
under compression until its middle joint fails: it breaks at 29.4 deg against a
30 deg minimum after 0.11 s, the chain becomes two pieces on four nodes, and
the ledger stays at zero gain.

## Known limits

- The joint rule is geometric and instantaneous: it fires on the angle at the
  end of a step, so a very fast fold can overshoot the minimum by a step's
  worth of rotation before it breaks. A smaller `dt` narrows that.
- The angle spring (the alternative to breaking) is a penalty, not a Lagrange
  multiplier. It is stiff (1e7 N/rad by default) and it can be violated by a
  small amount under load. A proper constraint solver would make it exact.
- No contacts, no friction, no plasticity, no member fracture yet. A broken
  joint is a joint that came apart, not a member that tore.
- No rotational DOFs: ball joints only, as asked. Bending stiffness needs a
  frame element with nodal rotations, which is the next element to add.
- The mass matrix is lumped. Consistent mass would be more accurate at the same
  cost per step and is a small change.
