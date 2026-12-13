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
  energy ledger. Each connected piece of the structure is assembled and solved
  as its own block, so a bridge that has broken into dozens of pieces costs the
  sum of the pieces squared, not the whole node count squared.
- **`scene.rs`** a demo single-span deck truss: 28 nodes, 83 members, 12 m
  span, 1.8 m deep, 2.4 m wide, with a diagonal in every cross-frame so the
  square section cannot shear. The deck is the top chord and the truss hangs
  below it, so the car drives over the bracing instead of through it: in a
  through truss the cross frames pass through the traffic envelope.
- **`car.rs`** the car: a moving load, not a rigid body. Its weight is split
  bilinearly between the deck stations it straddles, so it travels across the
  structure the way a wheel load does. It rides the deck, so it goes down when
  the deck sags and falls when the deck is gone.

`web/` is `bridge-web`, the browser shell:

- **`src/lib.rs`** a `Game` object for JS: owns the model, the solver and the
  car, steps them, and exposes positions, member end points, axial forces,
  yielded flags, fixed flags, the deck surface, the car box and the broken
  joints as flat arrays.
- **`index.html`** the page: WebGL2, members coloured by axial force, a shaded
  deck slab and car, mouse orbit and zoom, a load slider, a car weight slider
  and a car speed slider, and the run's numbers.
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

## How a bridge fails, and why it used to explode

A member has a capacity: `Section::steel` gives it a yield force in tension and
an Euler buckling force in compression, whichever is lower
(`Section::tension_capacity`, `Section::compression_capacity`). Past its
capacity a member carries no more than that, and the work done beyond it is
dissipated instead of stored, which is what steel does. Two things follow:

- **The force is bounded.** A member at capacity cannot hand a light node an
  unbounded force, so a failure sheds load into the neighbours instead of
  flinging a piece.
- **The stored energy is bounded.** A member at capacity holds the elastic
  energy at capacity and no more. Before this, a member held the energy of
  whatever strain it had reached, and the moment its joint failed that energy
  went into a node of a few kilograms: that is what threw pieces across the
  scene. A bridge does not do that. It sags, sheds members and drops.

Two more things were needed for the same reason:

- **A load is mass, not a force.** A 400 kN deck load is a 40 t weight, and a
  weight has mass. As a bare force on a 1.4 t node it accelerated the deck at
  285 m/s^2, so the deck was at 40 m/s before a member had given way, and the
  collapse that followed was a collision rather than a failure. With the mass
  added, gravity does the work and the load falls at g like everything else.
  `Model::load_floor` still fades a point load out below a height, over
  `load_taper` metres with a smoothstep, and `Model::load_slip` fades it out
  when the node it rests on accelerates downwards faster than gravity, which
  is when a resting weight loses contact. The taper's derivative goes into the
  tangent, or Newton overshoots the fade.
- **A torn member is stress-free.** `Model::detach` resets the member's rest
  length to the length it has at the moment it comes off the joint. It was
  holding strain energy that went into the fracture; keeping the old rest
  length made it snap back to a length it no longer had any reason to hold.

Measured with `cargo run --release --example collapse -- <load_kn>`, which
prints the fastest node per frame: at 400 kN per deck node the span sags, a
member tears at 0.7 s, and the fastest node over the whole run is 43 m/s, which
is debris that has fallen twenty metres and been flicked by a member snapping.
Before these changes the same run reached 148 m/s and the pieces left the
scene.

`cargo run --release --example capacity` sweeps the load and shows where the
demo bridge gives way: it carries 200 kN per deck node with 1.3 cm of sag and
tears a member at 400 kN, which is why the page's slider stops at 400. A 30 t
lorry on the deck is 15 kN per node, a real fraction of that.

## Tearing

A member that is stretched past its fracture strain tears and carries nothing
from then on (`Model::tear_members`, `Section::fracture_strain`). The force cap
alone let a member stretch without limit, so a span could hang on members drawn
metres long; that is what "members stretched a lot without failing" was. The
strain is 0.5%, which is 1 cm on a 2 m member: real S355 reaches its yield
strain at 0.17% (355 MPa over 210 GPa) and fractures at 20-22% over its gauge
length (EN 10025-2, A5 >= 22% for t <= 16 mm), but a truss member does not get
to use that, because the connection at its end fails first and a welded or
bolted gusset has millimetres of deformation capacity, not tens of centimetres.
Compression does not tear: a member in compression buckles, and a buckled
member is still there, just useless. A torn member is left out of the drawing
and does not tie its two ends into one body.

`cargo run --release --example strain -- <load_kn>` prints the worst strain per
frame, which is how the tear limit was checked: with the limit at 2% a member
was drawn 2.04 times its length before it tore, and the bridge looked like it
was made of rubber. It is now 1.005 at the tear.

## Does it spring back?

`cargo run --release --example recover -- <load_kn> <car_t>` settles the deck,
drives the car across, takes it off again and reports the sag at each stage,
then does five passes and prints the set left after each. `ring` does the same
and prints the sag every second after the car has gone.

What they showed, at 140 kN per node and a 60 t lorry: the deck sat 2 cm down
for good and crept back over ten seconds instead of springing back, because ten
members had yielded. Past its capacity a member keeps a hundredth of its axial
stiffness (the tangent has to stay invertible), so it is nearly slack and the
deck's own weight holds it down. That was not the steel, it was the section: a
0.003 m^2 chord is a 100 mm SHS, and a 12 m road bridge does not have 100 mm
chords. At 0.006 m^2 (a 195 mm SHS) nothing yields at 140 kN, the deck springs
back to within 0.1 mm, and the same five passes leave no set at all.

## The car

`Car` is a moving load, not a rigid body: its weight is split bilinearly
between the two deck stations it straddles and the two deck lines, so eight
nodes carry it and the total is its weight however it is positioned. It drives
in from before the span, crosses, and the next one comes along. It rides the
deck, so it goes down with the sag and falls when the deck drops away under it
(`Car::settle`). It is a 30 t lorry by default: a 2 t car is one percent of
what this bridge carries and would not bend the deck at all. The page's weight
slider sets the mass from 1 to 60 t, and the load on the deck follows at once,
so a heavy lorry bends the span while it stands on it. The mass belongs to the
driver, not to the vehicle: it survives a reset and the next car inherits it.

## Stopping at the first failure

`Game::set_pause_on_break` (on by default) stops the run at the first failure
of either kind, a joint folding below the minimum angle or a member tearing, so
the failure can be looked at instead of scrolling past: `Game::step` returns
how many steps it actually took, `Game::paused_by_break` says why it stopped,
and `Game::resume` carries on. It stops once, not at every tear: a collapse is
a cascade, and stopping at each one would stop it a step at a time. The page
shows it as "resume" on the play button and logs the joint that failed.

## Run it

```
cargo test
cargo run --example demo
cargo run --example snap
cargo run --example joints
cargo run --release --example capacity
cargo run --release --example collapse -- 400
cargo run --release --example strain -- 400
cargo run --release --example recover -- 140 60
cargo run --release --example ring -- 140 60
cargo run --release --example bench -- 2000   # load in kN per deck node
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
(blue tension, red compression, orange at capacity), a shaded deck slab and the
car, supports amber, free joints pale, failed joints orange, a canyon with
plateaus either side of the gorge and rock walls down to the floor, orbit and
zoom on the mouse. The HUD shows sim time, steps, node and member counts, the
largest sag, the joint and tear counts, the worst one-step energy gain and the
minimum angle; the sliders set the load per deck node, the car's weight and its
speed, and the log lists the joints that failed. `web/pkg` is build output and
is not in the repo, so run `build.sh` first.

Checked in Chrome: the demo bridge settles to 0.006 m of sag under its own
weight plus the 30 t lorry with no joint broken and no energy gained; at 400 kN
per deck node a member tears at 0.7 s, the run stops there, and carrying on
shows the span sag into the gorge and the lorry end up on the canyon floor,
with the energy ledger still showing no gain.

### Why a falling bridge used to crawl

Two costs grew with the debris and neither was the physics:

- **One dense solve over every node.** The tangent was assembled and factored
  as a single system, so a bridge that had broken into forty pieces still paid
  for one 300x300 factorisation. It is now assembled and solved per connected
  piece (`Model::blocks`, `Model::assemble_block`): the same answer, since no
  member crosses between pieces, and the cost is the sum of the pieces squared.
- **Newton iterations that could not converge.** The clamp on one iteration's
  displacement (`max_step`, 5 cm) is smaller than the motion of a piece already
  falling at 30 m/s, so every step hit the clamp, ran all 50 iterations and
  failed. The clamp now scales with the motion the step expects, and a solve
  that stops improving its residual gives up after three stalled iterations
  instead of grinding to 50.

Measured with `cargo run --release --example bench -- <load_kn>`, which prints
the wall time of 20 steps (one frame) per block:

- Before the fix, at 2 MN per deck node, a frame after the bridge came apart
  took 29 to 58 ms in release (8.5 s in a debug build), and the cost climbed
  with the debris.
- After it, at 20 MN per node, a frame in the middle of the collapse takes 1.6
  to 2.3 ms, and the frames after a break cost about the same as the frames
  before it.

The page also adapts its steps per frame to the frame budget instead of
stepping a fixed 20, so a slow frame slows the simulation rather than dropping
the frame rate.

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
- No contacts and no friction. Debris falls through the canyon floor rather
  than landing on it, and the lorry stops on the floor only because `Car` has
  its own ground test. A real impulse solver for debris against the ground and
  against itself is the next thing the physics needs.
- No rotational DOFs: ball joints only, as asked. Bending stiffness needs a
  frame element with nodal rotations, which is the next element to add.
- The mass matrix is lumped. Consistent mass would be more accurate at the same
  cost per step and is a small change.
- The fracture strain is a single number for every member, and it is the
  connection's capacity rather than the steel's: 2%, where the material would
  take 20% over a gauge length. A real connection model would depend on the
  joint detail, which the game does not have yet.
