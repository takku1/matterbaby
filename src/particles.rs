//! Persistent continuum state and quadratic B-spline transfer operators.

use crate::foundation::Vec3;
use std::collections::HashMap;

#[derive(Debug, Clone)]
pub struct Particle<S = MaterialState> {
    pub mass: f64,
    pub pos: Vec3,
    pub vel: Vec3,
    pub f: [[f64; 3]; 3],
    pub fp: [[f64; 3]; 3],
    pub pbar: f64,
    /// Scalar damage (N6): 0 = intact, 1 = fully failed.
    /// Irreversible; degrades the elastic moduli by (1 - dmg)
    /// for materials carrying damage facts.
    pub dmg: f64,
    /// APIC affine velocity matrix (T-cycle T4): the local
    /// linear velocity field carried by the particle,
    /// v(x) ~ vel + c . (x - pos). Recomputed from the grid
    /// each step by apic_affine; scattered back in p2g_full.
    /// This is what removes the PIC/FLIP grid-scale null
    /// modes: a linear field now survives the particle-grid
    /// round trip exactly instead of thermalizing.
    pub c: [[f64; 3]; 3],
    state: S,
}
#[derive(Debug, Clone)]
pub struct MaterialState {
    pub mat: u32,
    pub liq: f64,
    pub temp_c: f64,
    pub porc: f64,
}
impl std::ops::Deref for Particle {
    type Target = MaterialState;
    fn deref(&self) -> &Self::Target {
        &self.state
    }
}
impl std::ops::DerefMut for Particle {
    fn deref_mut(&mut self) -> &mut Self::Target {
        &mut self.state
    }
}
impl Particle<()> {
    /// Transfer-only sample. No thermodynamic state until material assignment.
    pub fn new(mass: f64, pos: Vec3, vel: Vec3) -> Self {
        Self {
            mass,
            pos,
            vel,
            f: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            fp: [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]],
            pbar: 0.0,
            dmg: 0.0,
            c: [[0.0; 3]; 3],
            state: (),
        }
    }
    pub fn with_mat(self, db:&crate::materials::MaterialDb, mat: u32) -> crate::foundation::Result<Particle> {
        let d = db
            .resolve(mat)
            .ok_or_else(|| crate::foundation::Error::Unsupported("unknown material".into()))?;
        Ok(Particle {
            mass: self.mass,
            pos: self.pos,
            vel: self.vel,
            f: self.f,
            fp: self.fp,
            pbar: self.pbar,
            dmg: self.dmg,
            c: self.c,
            state: MaterialState {
                mat,
                liq: d.composition.phase.liquid,
                temp_c: d.reference_c,
                porc: d.composition.porosity.unwrap_or(0.),
            },
        })
    }
}
impl Particle {
    pub fn with_liq(mut self, liq: f64) -> Self {
        self.liq = liq;
        self
    }
}

fn w3(g: f64) -> (i32, [f64; 3], [f64; 3]) {
    // Quadratic B-spline at grid coordinate g (T-cycle T1;
    // signed base, negative coordinates correct). The stencil
    // spans three nodes; t = g - base lies in [0.5, 1.5).
    // Weights are the standard uniform quadratic B-spline:
    // partition of unity, C1 continuous. The third return is
    // d w / d g (dimensionless; callers divide by cell size).
    // Replaces the linear tent, whose piecewise-constant
    // gradient gave the stress operator a large grid-scale
    // null space (research/compressible_propagation.md).
    // The SAME kernel gradients feed the velocity gradient
    // and the stress divergence, keeping the pair adjoint -
    // the N1 lesson (an unmatched better gradient injected
    // 22x energy) is structural here, not a pairing choice.
    let f = (g - 0.5).floor();
    let t = g - f;
    let w = [
        0.5 * (1.5 - t) * (1.5 - t),
        0.75 - (t - 1.0) * (t - 1.0),
        0.5 * (t - 0.5) * (t - 0.5),
    ];
    let dw = [t - 1.5, -2.0 * (t - 1.0), t - 0.5];
    (f as i32, w, dw)
}

/// Per-node weights and analytic gradients (1/h factors) for MPM internal forces.
pub fn weights_and_grads(pos: Vec3, cell: f64) -> Vec<((i32, i32, i32), f64, [f64; 3])> {
    let (bx, wx, gx) = w3(pos.x / cell);
    let (by, wy, gy) = w3(pos.y / cell);
    let (bz, wz, gz) = w3(pos.z / cell);
    // gx/gy/gz are d w / d g from the B-spline definition; the
    // 1/cell factors in the gradient assembly below make them
    // physical gradients.
    let mut out = vec![];
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                let w = wx[i] * wy[j] * wz[k];
                if w == 0.0 {
                    continue;
                }
                let grad = [
                    gx[i] / cell * wy[j] * wz[k],
                    wx[i] * gy[j] / cell * wz[k],
                    wx[i] * wy[j] * gz[k] / cell,
                ];
                out.push(((bx + i as i32, by + j as i32, bz + k as i32), w, grad));
            }
        }
    }
    out
}

/// P2G scatter mass-weighted momentum; returns grid momentum map.
pub fn p2g<S>(particles: &[Particle<S>], cell: f64) -> HashMap<(i32, i32, i32), Vec3> {
    let mut grid: HashMap<(i32, i32, i32), Vec3> = HashMap::new();
    for p in particles {
        let (bx, wx, _) = w3(p.pos.x / cell);
        let (by, wy, _) = w3(p.pos.y / cell);
        let (bz, wz, _) = w3(p.pos.z / cell);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let w = wx[i] * wy[j] * wz[k];
                    if w == 0.0 {
                        continue;
                    }
                    let key = (bx + i as i32, by + j as i32, bz + k as i32);
                    let e = grid.entry(key).or_insert(Vec3::ZERO);
                    let mom = p.vel.scale(p.mass * w);
                    *e = e.add(mom);
                }
            }
        }
    }
    grid
}

/// Total momentum of grid (sum) must equal total particle momentum.
pub fn total_momentum(grid: &HashMap<(i32, i32, i32), Vec3>) -> Vec3 {
    grid.values()
        .copied()
        .reduce(|a, b| a.add(b))
        .unwrap_or(Vec3::ZERO)
}

/// Grid mass accumulator for G2P velocity (mass per node).
pub fn grid_mass<S>(particles: &[Particle<S>], cell: f64) -> HashMap<(i32, i32, i32), f64> {
    let mut m: HashMap<(i32, i32, i32), f64> = HashMap::new();
    for p in particles {
        let (bx, wx, _) = w3(p.pos.x / cell);
        let (by, wy, _) = w3(p.pos.y / cell);
        let (bz, wz, _) = w3(p.pos.z / cell);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let w = wx[i] * wy[j] * wz[k];
                    if w == 0.0 {
                        continue;
                    }
                    *m.entry((bx + i as i32, by + j as i32, bz + k as i32))
                        .or_insert(0.0) += p.mass * w;
                }
            }
        }
    }
    m
}

/// G2P gather particle velocity: v = sum(w * grid_vel) / sum(w).
pub fn g2p_vel(
    pos: Vec3,
    grid_mom: &HashMap<(i32, i32, i32), Vec3>,
    masses: &HashMap<(i32, i32, i32), f64>,
    cell: f64,
) -> Vec3 {
    let (bx, wx, _) = w3(pos.x / cell);
    let (by, wy, _) = w3(pos.y / cell);
    let (bz, wz, _) = w3(pos.z / cell);
    let mut sum = Vec3::ZERO;
    let mut wsum = 0.0;
    for i in 0..3 {
        for j in 0..3 {
            for k in 0..3 {
                let key = (bx + i as i32, by + j as i32, bz + k as i32);
                let w = wx[i] * wy[j] * wz[k];
                if w == 0.0 {
                    continue;
                }
                if let (Some(mom), Some(m)) = (grid_mom.get(&key), masses.get(&key)) {
                    if *m > 0.0 {
                        let vel = mom.scale(1.0 / m);
                        sum = sum.add(vel.scale(w));
                        wsum += w;
                    }
                }
            }
        }
    }
    if wsum > 0.0 {
        sum.scale(1.0 / wsum)
    } else {
        Vec3::ZERO
    }
}

/// Single P2G scatter producing nodal momentum, nodal mass, and
/// the mass-weighted centroid of the particles contributing to
/// each node. The centroid records where a node's momentum
/// actually came from; the nodal-field correction in the
/// volumetric backend uses it to remove the reconstruction bias
/// the nominal node positions introduce
/// (measured in research/gradient_fidelity.md: nodal velocities
/// are field values at their contributor centroids, not at the
/// node, and near a free surface every centroid is pulled
/// inward, which is exactly where the standard gradient
/// under-reads).
pub fn p2g_full<S>(
    particles: &[Particle<S>],
    cell: f64,
) -> (
    HashMap<(i32, i32, i32), Vec3>,
    HashMap<(i32, i32, i32), f64>,
    HashMap<(i32, i32, i32), Vec3>,
    HashMap<(i32, i32, i32), u32>,
) {
    let mut mom: HashMap<(i32, i32, i32), Vec3> = HashMap::new();
    let mut mass: HashMap<(i32, i32, i32), f64> = HashMap::new();
    let mut mpos: HashMap<(i32, i32, i32), Vec3> = HashMap::new();
    let mut count: HashMap<(i32, i32, i32), u32> = HashMap::new();
    for p in particles {
        let (bx, wx, _) = w3(p.pos.x / cell);
        let (by, wy, _) = w3(p.pos.y / cell);
        let (bz, wz, _) = w3(p.pos.z / cell);
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let w = wx[i] * wy[j] * wz[k];
                    if w == 0.0 {
                        continue;
                    }
                    let key = (bx + i as i32, by + j as i32, bz + k as i32);
                    *count.entry(key).or_insert(0) += 1;
                    let mw = p.mass * w;
                    *mass.entry(key).or_insert(0.0) += mw;
                    // APIC scatter (T4): the particle contributes
                    // its affine field evaluated at the node,
                    // v_p + C_p . (x_node - x_p), not just v_p.
                    let xn = Vec3::new(
                        key.0 as f64 * cell,
                        key.1 as f64 * cell,
                        key.2 as f64 * cell,
                    );
                    let dx = xn.sub(p.pos);
                    let va = Vec3::new(
                        p.vel.x + p.c[0][0] * dx.x + p.c[0][1] * dx.y + p.c[0][2] * dx.z,
                        p.vel.y + p.c[1][0] * dx.x + p.c[1][1] * dx.y + p.c[1][2] * dx.z,
                        p.vel.z + p.c[2][0] * dx.x + p.c[2][1] * dx.y + p.c[2][2] * dx.z,
                    );
                    let e = mom.entry(key).or_insert(Vec3::ZERO);
                    *e = e.add(va.scale(mw));
                    let c = mpos.entry(key).or_insert(Vec3::ZERO);
                    *c = c.add(p.pos.scale(mw));
                }
            }
        }
    }
    let cent = mpos
        .into_iter()
        .map(|(k, s)| (k, s.scale(1.0 / mass[&k])))
        .collect();
    (mom, mass, cent, count)
}

/// APIC affine reconstruction (T4): C_p = D_p^-1 sum_n
/// w_n v_n (x) (x_n - x_p), with D_p = (cell^2 / 4) I - the
/// exact second-moment matrix of the quadratic B-spline
/// kernel over a complete stencil. Nodes absent from the
/// velocity map (no mass) contribute nothing. For a linear
/// nodal field this returns its exact gradient, which is
/// the property the plain PIC scatter lacks.
pub fn apic_affine(
    pos: Vec3,
    cell: f64,
    vel: &HashMap<(i32, i32, i32), Vec3>,
) -> [[f64; 3]; 3] {
    let mut c = [[0.0; 3]; 3];
    let inv = 4.0 / (cell * cell);
    for (node, w, _) in weights_and_grads(pos, cell) {
        if let Some(v) = vel.get(&node) {
            let dx = [
                node.0 as f64 * cell - pos.x,
                node.1 as f64 * cell - pos.y,
                node.2 as f64 * cell - pos.z,
            ];
            let vv = [v.x, v.y, v.z];
            for i in 0..3 {
                for j in 0..3 {
                    c[i][j] += inv * w * vv[i] * dx[j];
                }
            }
        }
    }
    c
}

/// Standard velocity gradient at a particle: sum over stencil
/// nodes of (v_node - v_p) outer grad(w). Exact for a linear
/// field only when the nodal samples sit at their nominal
/// positions with symmetric coverage; near free surfaces it
/// under-reads (the P2 study measured 0.26-0.86).
pub fn velocity_gradient_standard(
    pos: Vec3,
    cell: f64,
    mom: &HashMap<(i32, i32, i32), Vec3>,
    masses: &HashMap<(i32, i32, i32), f64>,
    pvel: Vec3,
) -> [[f64; 3]; 3] {
    let mut g = [[0.0; 3]; 3];
    for (node, _, grad) in weights_and_grads(pos, cell) {
        let v = mom[&node].scale(1.0 / masses[&node]).sub(pvel);
        for (row, component) in g.iter_mut().zip([v.x, v.y, v.z]) {
            for j in 0..3 {
                row[j] += component * grad[j];
            }
        }
    }
    g
}

/// F evolution: F += dt * grad(v) · F (first-order, explicit).
pub fn evolve_f(f: [[f64; 3]; 3], grad: [[f64; 3]; 3], dt: f64) -> [[f64; 3]; 3] {
    let mut out = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            let mut gf = 0.0;
            for k in 0..3 {
                gf += grad[i][k] * f[k][j];
            }
            out[i][j] = f[i][j] + dt * gf;
        }
    }
    out
}

// Bare transfer fixtures have no material. Only initialized points may
// participate in constitutive or pressure updates.
impl Particle {
    /// Every current point is one parcel of one material. Composition is
    /// resolved through its material record, not a second mass field.
    pub fn inventory(&self) -> (crate::foundation::Handle, f64) {
        (crate::foundation::Handle::new(self.mat, 1), self.mass)
    }
    /// Return true if this point should use grid projection (pressure solve).
    /// Projection applies to fully liquid points in materials marked
    /// incompressible_melt in the material definition. The liquid fraction
    /// (p.liq) is the evolving physical state; the material definition's
    /// incompressible_melt flag is the constitutive model identifier.
    /// Points in materials without incompressible_melt are handled by
    /// the elastic stress path, regardless of liquid content.
    pub(crate) fn uses_projection(&self,db:&crate::materials::MaterialDb) -> bool {
        self.liq == 1.0
            && db
                .resolve(self.mat)
                .is_some_and(|d| d.incompressible_melt)
    }
    /// Return elastic moduli (shear, bulk, density) for this point.
    /// Elastic behavior is determined by the material definition's
    /// young_modulus and poisson_ratio properties, not by phase fraction.
    /// If the material definition lacks young_modulus, elasticity is
    /// unavailable regardless of phase — the mechanism is unsupported.
    pub(crate) fn elastic_parameters(&self,db:&crate::materials::MaterialDb) -> Option<(f64, f64, f64)> {
        let d = db.resolve(self.mat)?;
        let e = d.value("young_modulus")?;
        let nu = d.value("poisson_ratio")?;
        let mu = e / (2. * (1. + nu));
        let lam = 2. * mu * nu / (1. - 2. * nu);
        let rho = d.value("density")?;
        Some((mu, lam, rho))
    }

}
