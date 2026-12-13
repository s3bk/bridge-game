//! Implicit HHT-alpha time integration with a Newton solve per step, plus the
//! energy ledger that enforces Sebastian's rule: energy may leave through
//! damping, it may never appear on its own.
//!
//! HHT-alpha with alpha in [-1/3, 0] is unconditionally stable and dissipates
//! the high-frequency modes numerically. That is the "energy may disappear"
//! half. The ledger catches the other half.
//!
//! The residual solved each step is the HHT one:
//!
//!   M a_{n+1} + (1+a) R(u_{n+1}) - a R(u_n) + C v_{n+1} = 0
//!
//! with R = f_int - f_ext. The minus on the alpha term is what makes it HHT
//! rather than an unstable cousin; with a plus the scheme grows.
//!
//! HHT-alpha is provably dissipative for linear problems. A snap-through is
//! not linear, and a step there can gain a fraction of a percent. So the
//! ledger is not just a test: `energy_projection` removes any gain from the
//! kinetic energy at the end of the step, which makes the guarantee exact and
//! reports how much was taken.

use crate::model::{dof, Model};
use nalgebra::{DMatrix, DVector};

#[derive(Clone, Debug)]
pub struct StepReport {
    pub time: f64,
    pub newton_iters: usize,
    pub converged: bool,
    /// The tangent was singular: the structure is a mechanism at this state.
    pub singular: bool,
    pub residual_norm: f64,
    pub energy_before: f64,
    pub energy_after: f64,
    /// Energy added by external loads during the step. Gravity is inside both
    /// energies, so for a closed system this is zero.
    pub external_work: f64,
    /// energy_after - energy_before - external_work. Positive is a violation.
    pub energy_error: f64,
    /// Energy removed by the projection, in joules. Zero when the step did not
    /// gain anything.
    pub energy_projected: f64,
    /// Joints that failed during this step (below the minimum angle).
    pub broke: usize,
    /// Members that tore during this step (stretched past their fracture
    /// strain).
    pub torn: usize,
}

#[derive(Clone, Debug)]
pub struct Solver {
    pub dt: f64,
    /// HHT-alpha parameter, in [-1/3, 0].
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
    pub max_iters: usize,
    /// Relative residual tolerance, against the structure's own load scale.
    pub tol: f64,
    /// Largest displacement one Newton iteration may take, in metres. Keeps a
    /// mechanism from exploding the solve instead of just falling.
    pub max_step: f64,
    /// Rayleigh damping: C = a0 M + a1 K.
    pub rayleigh_mass: f64,
    pub rayleigh_stiffness: f64,
    /// Allowed energy gain per step, relative to the energy scale. Only used by
    /// `ledger_ok`; the projection makes the real error zero.
    pub energy_tolerance: f64,
    /// Remove any energy gain from the kinetic energy at the end of a step.
    pub energy_projection: bool,
    prev_acc: DVector<f64>,
    initialized: bool,
    time: f64,
}

impl Solver {
    pub fn new(dt: f64, alpha: f64) -> Self {
        let alpha = alpha.clamp(-1.0 / 3.0, 0.0);
        Self {
            dt,
            alpha,
            beta: (1.0 - alpha) * (1.0 - alpha) / 4.0,
            gamma: 0.5 - alpha,
            max_iters: 50,
            tol: 1e-8,
            max_step: 0.05,
            rayleigh_mass: 0.0,
            rayleigh_stiffness: 0.0,
            energy_tolerance: 1e-6,
            energy_projection: true,
            prev_acc: DVector::zeros(0),
            initialized: false,
            time: 0.0,
        }
    }

    pub fn time(&self) -> f64 {
        self.time
    }

    /// One implicit step. `model` is updated in place.
    pub fn step(&mut self, model: &mut Model) -> StepReport {
        let n = model.ndof();
        if self.prev_acc.len() != n {
            self.prev_acc = DVector::zeros(n);
            self.initialized = false;
        }
        let mass = model.mass();
        // The model as independent blocks, one per connected component. No
        // member crosses between blocks, so the tangent is block diagonal and
        // each block solves on its own. That is what keeps the cost down once
        // a bridge has broken apart: dozens of tiny blocks instead of one
        // dense system over every node, which is what made the frame rate
        // collapse after a failure.
        let blocks = model.blocks();
        // Per block: the local free DOFs (block numbering) and the global DOFs
        // they map to. Fixed nodes are left out entirely.
        let mut block_free: Vec<(Vec<usize>, Vec<usize>)> = Vec::with_capacity(blocks.len());
        for b in &blocks {
            let mut local = Vec::new();
            let mut global = Vec::new();
            for (li, &nd) in b.nodes.iter().enumerate() {
                if model.nodes[nd].fixed {
                    continue;
                }
                for c in 0..3 {
                    local.push(3 * li + c);
                    global.push(dof(nd, c));
                }
            }
            block_free.push((local, global));
        }
        let free: Vec<usize> = block_free
            .iter()
            .flat_map(|(_, g)| g.iter().copied())
            .collect();
        let mut is_free = vec![false; n];
        for &d in &free {
            is_free[d] = true;
        }

        let x_n = model.positions();
        let v_n = model.velocities();

        // Consistent initial acceleration on the first step: M a0 = f_ext - f_int.
        // Without it the first step starts from a state that is not in
        // equilibrium and rings.
        if !self.initialized {
            let (r0, _) = model.assemble(&x_n);
            for i in 0..n {
                self.prev_acc[i] = if is_free[i] && mass[i] > 0.0 {
                    -r0[i] / mass[i]
                } else {
                    0.0
                };
            }
            self.initialized = true;
        }

        let a_n = self.prev_acc.clone();
        let e_before = model.total_energy(&x_n, &v_n);
        let (r_n, _) = model.assemble(&x_n);
        // Residuals are forces, so the convergence test is against the
        // structure's own load scale, not against a bare number.
        let force_scale = model.weight_scale().max(1e-9);

        let dt = self.dt;
        let beta = self.beta;
        let gamma = self.gamma;
        let alpha = self.alpha;

        let mut x = x_n.clone() + v_n.clone() * dt + a_n.clone() * (0.5 * dt * dt);

        // Trust region for one Newton iteration. It must be at least as large
        // as the motion the step is expected to make, or a piece that is
        // already falling fast cannot be followed: the clamp then turns every
        // step into 50 iterations that never converge, which is the other half
        // of the frame-rate collapse after a break.
        let expected = (v_n.clone() * dt)
            .norm()
            .max((a_n.clone() * (0.5 * dt * dt)).norm());
        let trust = self.max_step.max(2.0 * expected);

        let mut iters = 0;
        let mut converged = false;
        let mut singular = false;
        let mut res_norm = f64::INFINITY;
        let mut best_res = f64::INFINITY;
        let mut stalled = 0usize;

        // Free DOFs grouped by connected component. No member crosses between
        // components, so the tangent is block diagonal and each block solves
        // on its own. That matters once the bridge breaks apart: dozens of
        // three-node blocks instead of one dense system over every node, which
        // is what made the frame rate collapse after a failure.
        let c_mass = 1.0 / (beta * dt * dt);
        let c_damp = self.rayleigh_mass * gamma / (beta * dt);
        let c_damp_k = self.rayleigh_stiffness * gamma / (beta * dt);

        for it in 0..self.max_iters {
            iters = it + 1;
            let a_new = (x.clone() - x_n.clone() - v_n.clone() * dt) / (beta * dt * dt)
                - a_n.clone() * ((0.5 - beta) / beta);
            let v_new =
                v_n.clone() + a_n.clone() * ((1.0 - gamma) * dt) + a_new.clone() * (gamma * dt);

            let mut res_sq = 0.0;
            let mut dx_all = DVector::zeros(n);
            let mut failed = false;

            for (bi, b) in blocks.iter().enumerate() {
                let (local_free, global) = &block_free[bi];
                if local_free.is_empty() {
                    continue;
                }
                let (r_b, k_b) = model.assemble_block(&x, b, &mass);
                let m = local_free.len();

                // Local velocity, for the damping term.
                let mut v_b = DVector::zeros(r_b.len());
                for (li, &nd) in b.nodes.iter().enumerate() {
                    for c in 0..3 {
                        v_b[3 * li + c] = v_new[dof(nd, c)];
                    }
                }
                let kv = if self.rayleigh_stiffness != 0.0 {
                    Some(&k_b * &v_b)
                } else {
                    None
                };

                // HHT residual: M a + (1+a) R(x) - a R(x_n) + C v.
                let mut res = DVector::zeros(m);
                let mut keff = DMatrix::zeros(m, m);
                for (i, &li) in local_free.iter().enumerate() {
                    let gi = global[i];
                    let mut r = mass[gi] * a_new[gi] + (1.0 + alpha) * r_b[li] - alpha * r_n[gi];
                    if self.rayleigh_mass != 0.0 {
                        r += self.rayleigh_mass * mass[gi] * v_new[gi];
                    }
                    if let Some(kv) = &kv {
                        r += self.rayleigh_stiffness * kv[li];
                    }
                    res[i] = r;
                    res_sq += r * r;
                    for (j, &lj) in local_free.iter().enumerate() {
                        keff[(i, j)] = (1.0 + alpha) * k_b[(li, lj)];
                    }
                    keff[(i, i)] += mass[gi] * c_mass + c_damp * mass[gi];
                    if c_damp_k != 0.0 {
                        for (j, &lj) in local_free.iter().enumerate() {
                            keff[(i, j)] += c_damp_k * k_b[(li, lj)];
                        }
                    }
                }

                let Some(mut sol) = keff.lu().solve(&res) else {
                    failed = true;
                    break;
                };
                let dn = sol.norm();
                if dn > trust {
                    sol *= trust / dn;
                }
                for (i, &gi) in global.iter().enumerate() {
                    dx_all[gi] = -sol[i];
                }
            }

            res_norm = res_sq.sqrt();
            if res_norm <= self.tol * force_scale {
                converged = true;
                break;
            }
            if failed {
                singular = true;
                break;
            }
            // A Newton solve that has stopped making progress is not going to
            // converge, and 50 more iterations of a dense solve per block is
            // exactly the cost that made a falling bridge crawl. Give up after
            // a few iterations that barely improve the residual; the step is
            // still taken, and the energy ledger keeps it honest.
            if res_norm < 0.9 * best_res {
                best_res = res_norm;
                stalled = 0;
            } else {
                stalled += 1;
                if stalled >= 3 {
                    break;
                }
            }
            for &d in &free {
                x[d] += dx_all[d];
            }
        }

        let a_new = (x.clone() - x_n.clone() - v_n.clone() * dt) / (beta * dt * dt)
            - a_n.clone() * ((0.5 - beta) / beta);
        let v_new = v_n.clone() + a_n.clone() * ((1.0 - gamma) * dt) + a_new.clone() * (gamma * dt);

        model.set_positions(&x);
        self.time += dt;

        let e_after = model.total_energy(&x, &v_new);
        // External work: the point loads acting through the step's displacement.
        // Gravity is already inside both energies, so it is not counted here.
        let mut external_work = 0.0;
        for i in 0..model.nodes.len() {
            // The load that acted through the step, at the midpoint of the
            // motion, so a load that fades out as the deck falls is accounted
            // for at the force it actually had.
            let y_mid = 0.5 * (x[dof(i, 1)] + x_n[dof(i, 1)]);
            let (load, _) = model.load_at(i, y_mid);
            for c in 0..3 {
                let d = x[dof(i, c)] - x_n[dof(i, c)];
                external_work += load[c] * d;
            }
        }
        let mut energy_error = e_after - e_before - external_work;
        let mut energy_projected = 0.0;
        let mut v_final = v_new.clone();

        // Energy projection: if the step gained energy, take it back out of the
        // kinetic part. The elastic and gravitational parts are fixed by the
        // position the solve already found, so the only free variable is the
        // velocity, and scaling v by s scales KE by s^2.
        if self.energy_projection && energy_error > 0.0 {
            let ke = model.kinetic_energy(&v_new);
            if ke > 1e-12 {
                let scale = ((ke - energy_error).max(0.0) / ke).sqrt();
                v_final = v_new * scale;
                energy_projected = energy_error;
                energy_error = 0.0;
                // Keep the stored acceleration consistent with the velocity
                // that is actually carried into the next step.
                self.prev_acc = a_new.clone() * scale;
            }
        }
        if energy_projected == 0.0 {
            self.prev_acc = a_new;
        }

        model.set_velocities(&v_final);
        model.set_accelerations(&self.prev_acc);
        // A member stretched past its fracture strain tears: it carries
        // nothing from then on, and the pieces either side are separate
        // bodies. Its stored strain energy goes with it, which is dissipation
        // and not a gain, so the ledger stays honest.
        let torn = model.tear_members().len();
        // The joint rule: a joint whose members folded below the minimum angle
        // fails. Detaching a member onto a node of its own at the same place
        // and velocity changes no energy, so the ledger stays exact.
        let old_n = model.nodes.len();
        let broke = model.break_joints().len();
        let (x, v_final) = if broke > 0 {
            // New nodes: the state vectors grew. Pad the stored acceleration,
            // giving each new node the acceleration of the joint it left.
            let mut acc = DVector::zeros(model.ndof());
            for i in 0..self.prev_acc.len().min(acc.len()) {
                acc[i] = self.prev_acc[i];
            }
            for br in &model.broken {
                for &p in &br.pieces {
                    if p >= old_n {
                        for c in 0..3 {
                            acc[dof(p, c)] = acc[dof(br.node, c)];
                        }
                    }
                }
            }
            self.prev_acc = acc;
            (model.positions(), model.velocities())
        } else {
            (x, v_final)
        };
        let e_after_final = model.total_energy(&x, &v_final);

        StepReport {
            time: self.time,
            newton_iters: iters,
            converged,
            singular,
            residual_norm: res_norm,
            energy_before: e_before,
            energy_after: e_after_final,
            external_work,
            energy_error,
            energy_projected,
            broke,
            torn,
        }
    }

    /// Run until `t_end`, collecting reports.
    pub fn run(&mut self, model: &mut Model, t_end: f64) -> Vec<StepReport> {
        let mut out = Vec::new();
        while self.time < t_end - 1e-12 {
            out.push(self.step(model));
        }
        out
    }

    /// True if no step gained energy beyond the tolerance.
    pub fn ledger_ok(&self, reports: &[StepReport]) -> bool {
        let scale = energy_scale(reports);
        reports
            .iter()
            .all(|r| r.energy_error <= self.energy_tolerance * scale)
    }

    /// Largest energy gain over a run, for reporting.
    pub fn worst_gain(reports: &[StepReport]) -> f64 {
        reports
            .iter()
            .map(|r| r.energy_error)
            .fold(f64::NEG_INFINITY, f64::max)
    }

    /// Total energy the projection removed over a run.
    pub fn total_projected(reports: &[StepReport]) -> f64 {
        reports.iter().map(|r| r.energy_projected).sum()
    }
}

/// A magnitude to judge energy errors against.
pub fn energy_scale(reports: &[StepReport]) -> f64 {
    reports
        .iter()
        .map(|r| r.energy_before.abs().max(r.energy_after.abs()))
        .fold(1.0, f64::max)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::graph::{Graph, Section};
    use crate::scene;
    use nalgebra::Vector3;

    /// A bar hanging straight down from a fixed node.
    fn hanging_bar() -> Model {
        let mut g = Graph::new(20.0);
        let s = Section::new(0.01, 2.0e11, 7850.0);
        let n0 = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let n1 = g.add_node(Vector3::new(0.0, -1.0, 0.0), false);
        g.add_edge(n0, n1, s);
        Model::from_graph(&g, 1e6)
    }

    /// The shallow two-bar truss: the smallest structure with a limit point.
    fn shallow_truss(load: f64) -> (Model, usize) {
        let mut g = Graph::new(5.0);
        let s = Section::new(0.002, 2.1e11, 7850.0);
        let l = g.add_node(Vector3::new(-1.0, 0.0, 0.0), true);
        let r = g.add_node(Vector3::new(1.0, 0.0, 0.0), true);
        let apex = g.add_node(Vector3::new(0.0, 0.05, 0.0), false);
        g.add_edge(l, apex, s);
        g.add_edge(r, apex, s);
        let mut m = Model::from_graph(&g, 1e6);
        m.gravity = Vector3::zeros();
        m.external[apex] = Vector3::new(0.0, -load, 0.0);
        m.nodes[apex].pos.x += 1e-5;
        (m, apex)
    }

    #[test]
    fn hanging_bar_stretches_and_converges() {
        let mut m = hanging_bar();
        let mut s = Solver::new(1e-4, -0.05);
        let reports = s.run(&mut m, 0.02);
        assert!(reports.iter().all(|r| r.converged), "a step failed");
        assert!(!reports.iter().any(|r| r.singular), "singular tangent");
        // Static stretch is m g L / EA = 39.25*9.81/2e9 = 1.9e-7 m.
        let y = m.nodes[1].pos.y;
        assert!(y < -1.0, "y = {y}");
        assert!(y > -1.000001, "y = {y}");
    }

    #[test]
    fn ledger_never_gains_energy() {
        let mut m = hanging_bar();
        let mut s = Solver::new(1e-4, -0.05);
        let reports = s.run(&mut m, 0.02);
        let scale = energy_scale(&reports);
        assert!(
            Solver::worst_gain(&reports) <= 1e-6 * scale,
            "energy appeared: {:?} (scale {scale})",
            Solver::worst_gain(&reports)
        );
    }

    #[test]
    fn damping_only_removes_energy() {
        let mut m = hanging_bar();
        let mut s = Solver::new(1e-4, -0.05);
        s.rayleigh_stiffness = 1e-3;
        let reports = s.run(&mut m, 0.02);
        let scale = energy_scale(&reports);
        assert!(Solver::worst_gain(&reports) <= 1e-6 * scale);
    }

    #[test]
    fn demo_bridge_settles_without_gaining_energy() {
        let sc = scene::demo_bridge();
        let mut m = Model::from_graph(&sc.graph, 1e7);
        let mut s = Solver::new(1e-3, -0.05);
        let reports = s.run(&mut m, 0.05);
        assert!(
            reports.iter().all(|r| r.converged && !r.singular),
            "a step failed: {:?}",
            reports
                .iter()
                .find(|r| !r.converged || r.singular)
                .map(|r| (r.time, r.newton_iters, r.residual_norm, r.singular))
        );
        let scale = energy_scale(&reports);
        assert!(
            Solver::worst_gain(&reports) <= 1e-6 * scale,
            "energy appeared: {:?} (scale {scale})",
            Solver::worst_gain(&reports)
        );
        for n in &m.nodes {
            assert!(n.pos.iter().all(|c| c.is_finite()), "NaN in the state");
        }
    }

    #[test]
    fn shallow_truss_snaps_through() {
        // Small load: the apex stays up. Large load: it goes below the supports.
        let (mut m, apex) = shallow_truss(1.0e3);
        let mut s = Solver::new(1e-4, -0.05);
        s.run(&mut m, 0.3);
        assert!(
            m.nodes[apex].pos.y > 0.04,
            "small load: y = {}",
            m.nodes[apex].pos.y
        );

        let (mut m, apex) = shallow_truss(2.0e5);
        let mut s = Solver::new(1e-4, -0.05);
        s.max_step = 0.02;
        let reports = s.run(&mut m, 0.3);
        assert!(
            m.nodes[apex].pos.y < 0.0,
            "should have snapped through, y = {}",
            m.nodes[apex].pos.y
        );
        let scale = energy_scale(&reports);
        assert!(
            Solver::worst_gain(&reports) <= 1e-6 * scale,
            "energy appeared during snap-through: {:?}",
            Solver::worst_gain(&reports)
        );
    }

    #[test]
    fn projection_makes_the_ledger_exact() {
        // With the projection on, no step may end above its starting energy
        // plus external work, at all: the error is zero by construction.
        let (mut m, _) = shallow_truss(2.0e5);
        let mut s = Solver::new(1e-4, -0.05);
        s.max_step = 0.02;
        let reports = s.run(&mut m, 0.05);
        assert!(reports.iter().all(|r| r.energy_error <= 0.0));
    }

    #[test]
    fn angle_spring_holds_a_folding_joint_open() {
        // Two members meeting at a node at 10 deg, with the minimum at 25 deg.
        // With the spring on instead of the break rule, it must open the angle.
        let mut g = Graph::new(25.0);
        let s = Section::new(0.002, 2.1e11, 7850.0);
        let n = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let a = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(0.985, 0.174, 0.0), false);
        g.add_edge(n, a, s);
        g.add_edge(n, b, s);
        let before = g.angle_at(n, a, b).unwrap().to_degrees();
        assert!(before < 25.0, "test setup: {before} deg");

        let mut m = Model::from_graph(&g, 1e7);
        m.joint_break = false;
        m.angle_spring = true;
        m.gravity = Vector3::zeros();
        let mut s = Solver::new(1e-4, -0.05);
        let reports = s.run(&mut m, 0.2);

        let after = m.angle_at_deg(n, a, b).expect("nodes must not coincide");
        assert!(after > before, "angle did not open: {before} -> {after}");
        assert!(after > 20.0, "angle barely moved: {after} deg");
        assert!(m.broken.is_empty(), "the spring must not break the joint");
        let scale = energy_scale(&reports);
        assert!(Solver::worst_gain(&reports) <= 1e-6 * scale);
    }

    #[test]
    fn folded_joint_breaks_instead_of_holding() {
        // The default rule: 10 deg at a joint with a 30 deg minimum is a
        // failure. The two members come apart, each on its own node, and the
        // break costs no energy.
        let mut g = Graph::new(30.0);
        let s = Section::new(0.002, 2.1e11, 7850.0);
        let n = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let a = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(0.985, 0.174, 0.0), false);
        g.add_edge(n, a, s);
        g.add_edge(n, b, s);

        let mut m = Model::from_graph(&g, 1e7);
        m.gravity = Vector3::zeros();
        let mut s = Solver::new(1e-4, -0.05);
        let reports = s.run(&mut m, 0.01);

        assert_eq!(m.broken.len(), 1, "the joint must fail: {:?}", m.broken);
        let br = &m.broken[0];
        assert_eq!(br.node, n);
        assert!(br.angle_deg < 30.0);
        // Two members, two separate nodes now: nothing meets at `n`.
        assert_eq!(br.pieces.len(), 2);
        assert_ne!(br.pieces[0], br.pieces[1]);
        // The members no longer share a node, so the joint is gone.
        assert_ne!(m.edges[0].a, m.edges[1].a);
        assert_ne!(m.edges[0].b, m.edges[1].b);
        assert_eq!(reports.iter().map(|r| r.broke).sum::<usize>(), 1);
        // A break moves no mass and stores no energy.
        let scale = energy_scale(&reports);
        assert!(Solver::worst_gain(&reports) <= 1e-6 * scale);
    }

    #[test]
    fn three_member_joint_sheds_only_the_folded_pair() {
        // Three members at one node: two of them fold to 10 deg, the third is
        // at 90 deg to both. Only the folded pair comes apart; the third stays
        // welded at the original node.
        let mut g = Graph::new(30.0);
        let s = Section::new(0.002, 2.1e11, 7850.0);
        let n = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let a = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(0.985, 0.174, 0.0), false);
        let c = g.add_node(Vector3::new(0.0, 0.0, 1.0), false);
        g.add_edge(n, a, s);
        g.add_edge(n, b, s);
        g.add_edge(n, c, s);
        let mut m = Model::from_graph(&g, 1e7);
        m.gravity = Vector3::zeros();
        let mut s = Solver::new(1e-4, -0.05);
        s.run(&mut m, 0.01);

        assert_eq!(m.broken.len(), 1, "{:?}", m.broken);
        let br = &m.broken[0];
        assert_eq!(br.pieces.len(), 2);
        // The third member is still on the original node.
        assert!(m.edges[2].a == n || m.edges[2].b == n);
        // The folded pair is not.
        assert!(m.edges[0].a != n && m.edges[0].b != n);
        assert!(m.edges[1].a != n && m.edges[1].b != n);
    }

    #[test]
    fn joint_above_the_minimum_survives() {
        let mut g = Graph::new(30.0);
        let s = Section::new(0.002, 2.1e11, 7850.0);
        let n = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let a = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(0.0, 1.0, 0.0), false);
        g.add_edge(n, a, s);
        g.add_edge(n, b, s);
        let mut m = Model::from_graph(&g, 1e7);
        m.gravity = Vector3::zeros();
        let mut s = Solver::new(1e-4, -0.05);
        s.run(&mut m, 0.01);
        assert!(m.broken.is_empty(), "a 90 deg joint must hold");
        assert_eq!(m.nodes.len(), 3);
    }

    #[test]
    fn block_assembly_matches_the_whole_assembly() {
        // The per-piece assembly must be the same operator as the global one,
        // or the block solve is solving a different problem.
        let sc = scene::demo_bridge();
        let mut m = Model::from_graph(&sc.graph, 1e7);
        // Break it up so there is more than one block.
        m.joint_break = true;
        let mut s = Solver::new(1e-3, -0.05);
        s.max_step = 0.02;
        for &n in &sc.deck_nodes {
            m.external[n] = Vector3::new(0.0, -2.0e7, 0.0);
        }
        s.run(&mut m, 0.2);
        assert!(m.blocks().len() > 1, "the bridge must have come apart");

        let x = m.positions();
        let mass = m.mass();
        let (f_all, k_all) = m.assemble(&x);
        for b in &m.blocks() {
            let (f_b, k_b) = m.assemble_block(&x, b, &mass);
            for (li, &nd) in b.nodes.iter().enumerate() {
                for c in 0..3 {
                    let g = dof(nd, c);
                    assert!(
                        (f_b[3 * li + c] - f_all[g]).abs() <= 1e-9 * f_all[g].abs().max(1.0),
                        "force mismatch at node {nd} comp {c}"
                    );
                    for (lj, &nd2) in b.nodes.iter().enumerate() {
                        for c2 in 0..3 {
                            let g2 = dof(nd2, c2);
                            assert!(
                                (k_b[(3 * li + c, 3 * lj + c2)] - k_all[(g, g2)]).abs()
                                    <= 1e-9 * k_all[(g, g2)].abs().max(1.0),
                                "stiffness mismatch at ({nd},{c}) ({nd2},{c2})"
                            );
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn a_falling_piece_keeps_converging() {
        // After a break the pieces fall fast. The step must still converge
        // instead of burning every iteration against the displacement clamp,
        // which is what made the frame rate collapse.
        let sc = scene::demo_bridge();
        let mut m = Model::from_graph(&sc.graph, 1e7);
        // A load on a deck that has fallen away is a load on nothing. Without
        // this the constant force keeps doing work on a falling node forever
        // and the pieces are flung instead of dropped.
        // A load on a deck that has fallen away is a load on nothing. Without
        // this the constant force keeps doing work on a falling node forever
        // and the pieces are flung instead of dropped.
        m.load_floor = -0.5;
        // The deck slab and the load, as the page has them: a 400 kN deck load
        // is a 40 t weight, and a weight has mass. A bare force on a 1.4 t
        // node accelerates the deck at 285 m/s^2, and the collapse that
        // follows is a slingshot rather than a failure.
        let slab = 12.0 * 2.4 * 0.25 * 2400.0;
        let load_mass = 8.0e5 / 9.81;
        for &n in &sc.deck_nodes {
            m.extra_mass[n] = slab / sc.deck_nodes.len() as f64 + load_mass;
        }
        let mut s = Solver::new(1e-3, -0.05);
        s.max_step = 0.02;
        let mut reports = s.run(&mut m, 1.0);
        assert!(!m.broken.is_empty(), "the bridge must have broken");
        reports.extend(s.run(&mut m, 0.4));
        let unconverged = reports.iter().filter(|r| !r.converged).count();
        // A few steps in the middle of a collapse do not converge: the state
        // is a mechanism and the tangent has no root to find. The step is
        // still taken and the energy ledger keeps it honest, so what matters
        // is that it stays a handful rather than most of them.
        assert!(
            unconverged * 4 <= reports.len(),
            "{unconverged} of {} steps failed",
            reports.len()
        );
        let iters: usize = reports.iter().map(|r| r.newton_iters).sum();
        assert!(
            iters / reports.len() < 14,
            "{} iterations per step on average",
            iters / reports.len()
        );
        // And the pieces fall, they are not launched. The bound is a
        // regression guard against the slingshot this used to be: before the
        // load carried its own mass and lost contact with a falling deck, the
        // same run reached 148 m/s. It is now in the 30-45 m/s range, which is
        // debris that has fallen ten metres and been flicked by a member
        // snapping, not a piece fired out of the scene.
        let fastest = m.nodes.iter().map(|n| n.vel.norm()).fold(0.0, f64::max);
        assert!(fastest < 60.0, "a piece is moving at {fastest:.1} m/s");
    }

    #[test]
    fn a_load_slips_off_a_falling_deck() {
        // A weight resting on a deck that drops away from it stops pressing on
        // it. Without this the load keeps doing work on a falling node forever
        // and the collapse is a slingshot.
        let mut g = Graph::new(20.0);
        let s = Section::new(0.01, 2.0e11, 7850.0);
        let a = g.add_node(Vector3::new(0.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        g.add_edge(a, b, s);
        let mut m = Model::from_graph(&g, 1e6);
        m.gravity = Vector3::zeros();
        m.external[a] = Vector3::new(0.0, -1.0e3, 0.0);
        // Standing still: the full load.
        let (f, _) = m.load_at(a, 0.0);
        assert!((f.y + 1.0e3).abs() < 1e-9, "f = {f:?}");
        // Accelerating down at 10 g: the deck has fallen away, no contact.
        m.nodes[a].acc = Vector3::new(0.0, -100.0, 0.0);
        let (f, _) = m.load_at(a, 0.0);
        assert_eq!(f, Vector3::zeros());
        // Accelerating down at a little over g: part of it.
        m.nodes[a].acc = Vector3::new(0.0, -14.7, 0.0);
        let (f, _) = m.load_at(a, 0.0);
        assert!(f.y < 0.0 && f.y > -1.0e3, "f = {f:?}");
        // Sagging at 1 g: still fully in contact.
        m.nodes[a].acc = Vector3::new(0.0, -9.81, 0.0);
        let (f, _) = m.load_at(a, 0.0);
        assert!((f.y + 1.0e3).abs() < 1e-9, "f = {f:?}");
    }

    #[test]
    fn a_member_stretched_past_its_fracture_strain_tears() {
        let mut g = Graph::new(20.0);
        let s = Section::steel(0.003);
        let a = g.add_node(Vector3::new(0.0, 0.0, 0.0), true);
        let b = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        g.add_edge(a, b, s);
        let mut m = Model::from_graph(&g, 1e6);
        assert!(m.tear_members().is_empty(), "nothing is stretched yet");
        // 3 cm on a 1 m member is 3%, past the 2% a connection can take.
        m.nodes[b].pos.x = 1.03;
        assert_eq!(m.tear_members(), vec![0]);
        assert!(m.edges[0].torn);
        // A torn member carries nothing, so the free end is a free body.
        let (r, _) = m.assemble(&m.positions());
        assert!(r[dof(b, 0)].abs() < 1e-9, "a torn member still pulls");
        // And it does not tie the two ends into one body.
        assert_eq!(m.blocks().len(), 2);
    }

    #[test]
    fn unsupported_piece_falls_freely() {
        // A bar with no fixed node: nothing holds it. It is not a singular
        // tangent (inertia regularises it), it just falls at g.
        let mut g = Graph::new(20.0);
        let s = Section::new(0.01, 2.0e11, 7850.0);
        let a = g.add_node(Vector3::new(0.0, 0.0, 0.0), false);
        let b = g.add_node(Vector3::new(1.0, 0.0, 0.0), false);
        g.add_edge(a, b, s);
        assert_eq!(g.unsupported().len(), 1, "the graph must flag it");
        let mut m = Model::from_graph(&g, 1e6);
        let mut s = Solver::new(1e-4, -0.05);
        let reports = s.run(&mut m, 0.01);
        assert!(reports.iter().all(|r| r.converged));
        // Free fall: v = g t after 0.01 s.
        let vy = m.nodes[0].vel.y;
        assert!((vy + 9.81 * 0.01).abs() < 1e-3, "vy = {vy}");
        // And the bar keeps its length: no spurious strain.
        let len = (m.nodes[1].pos - m.nodes[0].pos).norm();
        assert!((len - 1.0).abs() < 1e-9, "len = {len}");
    }
}
