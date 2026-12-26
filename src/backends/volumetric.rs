//! CPU material points with transient grid transfers and derived cell queries.

mod pressure;
use super::Backend;
use super::BackendKind;
use crate::diagnostics::Ledger;
use crate::foundation::{Aabb, Error, Handle, Result, Vec3};
use crate::materials::MaterialDb;
use std::sync::Arc;
use crate::thermodynamics::{PhaseResponse, ThermalLaw};
use crate::world::{Capabilities, Edit, Event, Sample};
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct VoxelCoord {
    pub x: i32,
    pub y: i32,
    pub z: i32,
}

#[derive(Debug, Clone)]
pub struct Voxel {
    pub material: Handle, // dominant (largest-mass) material
    pub density: f64,
    pub velocity: Vec3,
    pub temp_c: f64,
    pub phase_liquid: f64, // 0..1 liquid fraction
    pub porosity: f64,
    /// Per-species mass inventory (kg) in this voxel. No species is ever dropped
    /// by overwrite or merge; dominant material follows the largest entry.
    pub stock: Vec<(Handle, f64)>,
}

#[derive(Debug)]
pub struct VolumetricSparse {
    db:Arc<MaterialDb>,
    signature:Arc<[u8]>,
    cell: f64,
    voxels: HashMap<VoxelCoord, Voxel>,
    bodies: HashMap<Handle, BodyState>,
    next_body: u32,
    body_gen: u32,
    ledger: Ledger,
    queue: Vec<Event>,
    pressure: HashMap<VoxelCoord, f64>,
    pending_fields: Vec<(Aabb, Vec3)>,
    pending_heat: Vec<(Aabb, f64)>, // watts, applied W*dt at step
    pending_source: Vec<(Aabb, Handle, f64)>, // kg/s, applied rate*dt at step
    pending_sink: Vec<(Aabb, Handle, f64)>,
    responses: std::collections::BTreeMap<u32, (PhaseResponse, f64)>,
    liquid_box: Option<Aabb>,
    projection_errors: (f64, f64),
    boundary_impulse: Vec3,
    boundary_energy_j: f64,
    projection_impulse: Vec3,
    plastic_dissipation_j: f64,
    damage_dissipation_j: f64,
    rigid_plane: Option<(Vec3, Vec3)>,
    gravity: Vec3, // arbitrary accel vector (default -z 9.81); no hard-coded axis
    particles: Vec<crate::particles::Particle>, // MPM particle state (integrated cycle)
}

#[derive(Debug, Clone)]
struct BodyState {
    pose: Vec3,
    size: Vec3,
    mass_kg: f64,
    vel: Vec3,
    push: Vec3,
    mu: f64,
    rot: Vec3,
    vel_ang: Vec3,
}

impl VolumetricSparse {
    pub fn new(cell_m: f64) -> Self {
        Self::with_materials(cell_m,crate::materials::earth_db(),Vec3::new(0.,0.,-B)).expect("valid Earth preset and cell spacing")
    }
    /// Host-defined physical properties and external acceleration. No built-in
    /// material records are consulted in this path.
    pub fn with_materials(cell_m:f64,db:MaterialDb,gravity:Vec3)->Result<Self>{
        if !cell_m.is_finite() || cell_m<=0. || !gravity.is_finite(){return Err(Error::Invalid(gravity));}
        for material in &db.defs {
            if let Some(gf) = material.value("fracture_energy") {
                let valid = material.value("young_modulus").zip(material.value("tensile_strength"))
                    .and_then(|(e, ft)| crate::constitutive::crack_band_damage(0., e, ft, gf, cell_m));
                if valid.is_none() {
                    return Err(Error::Unsupported("invalid crack-band properties or cell too wide for fracture energy".into()));
                }
            }
        }
        let signature=db.signature()?.into();
        Ok(Self::empty(cell_m,Arc::new(db),signature,gravity))
    }
    pub fn materials(&self)->&MaterialDb{&self.db}
    fn empty(cell_m:f64,db:Arc<MaterialDb>,signature:Arc<[u8]>,gravity:Vec3)->Self{
        Self {
            db,signature,
            cell: cell_m,
            voxels: HashMap::new(),
            bodies: HashMap::new(),
            next_body: 0,
            body_gen: 1,
            ledger: Ledger::default(),
            queue: vec![],
            pressure: HashMap::new(),
            pending_fields: vec![],
            pending_heat: vec![],
            pending_source: vec![],
            pending_sink: vec![],
            liquid_box: None,
            responses: Default::default(),
            projection_errors: (0., 0.),
            boundary_impulse: Vec3::ZERO,
            boundary_energy_j: 0.,
            projection_impulse: Vec3::ZERO,
            plastic_dissipation_j: 0.,
            damage_dissipation_j: 0.,
            rigid_plane: None,
            gravity,
            particles: vec![],
        }
    }
    pub fn voxel_count(&self) -> usize {
        self.voxels.len()
    }
    pub fn body_count(&self) -> usize {
        self.bodies.len()
    }
    pub fn body_pose(&self, h: Handle) -> Option<Vec3> {
        self.bodies.get(&h).map(|b| b.pose)
    }
    pub fn body_vel(&self, h: Handle) -> Option<Vec3> {
        self.bodies.get(&h).map(|b| b.vel)
    }
    pub fn body_rot(&self, h: Handle) -> Option<Vec3> {
        self.bodies.get(&h).map(|b| b.rot)
    }
    /// Configure a fixed-pressure experiment. No conversion rate is inferred
    /// from the reference state or the numerical step size.
    pub fn set_phase_response(
        &mut self,
        material: Handle,
        response: PhaseResponse,
        pressure_pa: f64,
    ) -> Result<()> {
        if material.generation() != 1
            || !ThermalLaw::for_index(&self.db,material.index()).is_some_and(|l| l.supports(pressure_pa))
            || matches!(response,PhaseResponse::Relaxation{seconds} if !seconds.is_finite() || seconds<=0.)
        {
            return Err(Error::Unsupported(
                "missing fusion data or invalid pressure or relaxation time".into(),
            ));
        }
        self.responses
            .insert(material.index(), (response, pressure_pa));
        Ok(())
    }

    pub fn raw_inventory_kg(&self) -> f64 {
        self.particles.iter().map(|p| p.mass).sum()
    }
    pub fn matter_totals(&self) -> crate::diagnostics::MatterTotals {
        let mut t = crate::diagnostics::MatterTotals {
            mass_kg: 0.0,
            material_kg: HashMap::new(),
            element_kg: Default::default(),
            unresolved_element_kg: 0.,
            constituent_kg: Default::default(),
            uncharacterized_kg: 0.,
            missing_heat_capacity_kg: 0.,
            unsupported_mechanics_kg: 0.,
            momentum: Vec3::ZERO,
            angular_momentum: Vec3::ZERO,
            kinetic_j: 0.0,
            elastic_j: 0.0,
            eos_internal_j: 0.0,
            boundary_impulse: self.boundary_impulse,
            boundary_energy_j: self.boundary_energy_j,
            projection_impulse: self.projection_impulse,
            plastic_dissipation_j: self.plastic_dissipation_j,
            damage_dissipation_j: self.damage_dissipation_j,
            gravitational_j: 0.0,
            sensible_j: 0.0,
            latent_j: 0.,
        };
        for p in &self.particles {
            t.mass_kg += p.mass;
            {
                let (h, m) = p.inventory();
                *t.material_kg.entry(h).or_default() += m;
                if let Some(d) = self.db.resolve(h.index()) {
                    for (name, fraction) in &d.composition.mass_frac {
                        *t.constituent_kg.entry(name.clone()).or_default() += m * fraction;
                    }
                } else {
                    t.uncharacterized_kg += m;
                }
            }
            let mv = p.vel.scale(p.mass);
            t.momentum = t.momentum.add(mv);
            t.angular_momentum = t.angular_momentum.add(p.pos.cross(mv));
            t.kinetic_j += 0.5 * mv.dot(p.vel);
            if let Some((mu, lam, rho)) = p.elastic_parameters(&self.db) {
                if let Some(fe) = crate::constitutive::elastic_part(p.f, p.fp) {
                    // Damage degrades the stored-energy moduli
                    // by the same (1 - dmg) factor as the stress.
                    let keep = 1.0 - p.dmg;
                    t.elastic_j += crate::constitutive::elastic_energy_density(fe, mu * keep, lam * keep)
                        * (p.mass / rho);
                }
            }
            if let Some((rho0, b, gamma)) = crate::materials::eos_for_index(&self.db, p.mat) {
                let j = crate::constitutive::det3(p.f);
                if j > 0.0 {
                    t.eos_internal_j += p.mass
                        * crate::constitutive::eos_tait_internal_energy(rho0 / j, rho0, b, gamma);
                }
            }
            t.gravitational_j -= p.mass * self.gravity.dot(p.pos);
            if !p.uses_projection(&self.db)
                && p.elastic_parameters(&self.db).is_none()
                && crate::materials::eos_for_index(&self.db, p.mat).is_none()
            {
                t.unsupported_mechanics_kg += p.mass;
            }
            let Some(law) = ThermalLaw::for_index(&self.db,p.mat) else {
                t.missing_heat_capacity_kg += p.mass;
                continue;
            };
            let (sensible, latent) = law.energy(p);
            t.sensible_j += sensible;
            t.latent_j += latent;
        }
        // Rigid bodies: translational totals plus spin through
        // the same box inertia convention as apply_impulse_at.
        for b in self.bodies.values() {
            let mv = b.vel.scale(b.mass_kg);
            t.momentum = t.momentum.add(mv);
            t.kinetic_j += 0.5 * b.mass_kg * b.vel.dot(b.vel);
            // Body axes from the ZYX Euler state, the same
            // convention as BodyState::apply_impulse_at.
            let (sx, cx) = b.rot.x.sin_cos();
            let (sy, cy) = b.rot.y.sin_cos();
            let (sz, cz) = b.rot.z.sin_cos();
            let axes = [
                Vec3::new(cz * cy, sz * cy, -sy),
                Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
                Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
            ];
            let lengths = [b.size.x, b.size.y, b.size.z];
            let mut l_spin = Vec3::ZERO;
            for i in 0..3 {
                let inertia =
                    b.mass_kg * (lengths[(i + 1) % 3].powi(2) + lengths[(i + 2) % 3].powi(2)) / 12.0;
                l_spin = l_spin.add(axes[i].scale(inertia * b.vel_ang.dot(axes[i])));
            }
            t.angular_momentum = t.angular_momentum.add(b.pose.cross(mv)).add(l_spin);
            t.kinetic_j += 0.5 * b.vel_ang.dot(l_spin);
            t.mass_kg += b.mass_kg;
            t.gravitational_j -= b.mass_kg * self.gravity.dot(b.pose);
        }
        for (name, mass) in &t.constituent_kg {
            let Some(formula) = self.db.formulae.get(name) else {
                t.unresolved_element_kg += mass;
                continue;
            };
            for (element, fraction) in formula {
                *t.element_kg.entry(element.clone()).or_default() += mass * fraction;
            }
        }
        t.unresolved_element_kg += t.uncharacterized_kg;
        t
    }
    pub fn pending_counts(&self) -> (usize, usize, usize, usize) {
        (
            self.pending_fields.len(),
            self.pending_heat.len(),
            self.pending_source.len(),
            self.pending_sink.len(),
        )
    }
    pub fn set_gravity(&mut self, g: Vec3) {
        self.gravity = g;
    }
    pub fn gravity(&self) -> Vec3 {
        self.gravity
    }
    pub fn particle_count(&self) -> usize {
        self.particles.len()
    }
    pub fn particles(&self) -> &[crate::particles::Particle] {
        &self.particles
    }
    pub fn step_mpm(&mut self, dt: f64) {
        self.integrate_points(dt, true)
    }
    fn integrate_points(&mut self, dt: f64, stress: bool) {
        self.pressure.clear();
        self.projection_errors = (0., 0.);
        if self.particles.is_empty() {
            self.rebuild_voxels_from_particles();
            return;
        }
        use crate::particles::{evolve_f, g2p_vel, p2g_full, velocity_gradient_standard, weights_and_grads};
        let (mom_raw, masses, _, _) = p2g_full(&self.particles, self.cell);
        let db = &self.db;
        // T4: the N1 centroid correction is REMOVED, superseded
        // by the APIC affine scatter in p2g_full. The correction
        // modeled a nodal velocity as the field value at its
        // contributor centroid; the APIC-scattered momentum
        // already evaluates each particle's affine field AT the
        // node, so the premise no longer holds - and measured
        // together they diverge (the correction's scattered
        // gradients feed back through C and amplify; Riemann
        // probe blew past 47 m/s by step 20 and overflowed the
        // node index). mom0 is the raw APIC-scattered momentum.
        let mom0 = mom_raw;
        // The gradient of the APIC-scattered pre-force field (standard
        // form; the p.vel shift is a no-op over the complete
        // stencil since the kernel gradients sum to zero - the f3
        // gate below still applies).
        let grads: Vec<[[f64; 3]; 3]> = self
            .particles
            .iter()
            .map(|p| velocity_gradient_standard(p.pos, self.cell, &mom0, &masses, p.vel))
            .collect();
        // Evolve F, multiplicative Fe/Fp + hardening, Cauchy stress, internal force.
        // FLIP: accumulate nodal impulses directly. Include zero increments
        // on every mass-bearing node so interpolation retains its full support.
        let mut impulse: std::collections::HashMap<(i32, i32, i32), Vec3> =
            mom0.keys().map(|k| (*k, Vec3::ZERO)).collect();
        let mut new_fp = self.particles.iter().map(|p| p.fp).collect::<Vec<_>>();
        let mut new_pbar = self.particles.iter().map(|p| p.pbar).collect::<Vec<_>>();
        let mut new_dmg = self.particles.iter().map(|p| p.dmg).collect::<Vec<_>>();
        for (i, (p, grad)) in self.particles.iter().zip(grads.iter()).enumerate() {
            let f_new = evolve_f(p.f, *grad, dt);
            if !stress {
                continue;
            }
            let Some((mu, lam, rho)) = p.elastic_parameters(&self.db) else {
                // Compressible EOS path (N5): a material with
                // Tait facts and no elastic moduli carries a
                // pure pressure stress sigma = -p I at its
                // current density rho0 / det(F), scattered with
                // the same adjoint form as the elastic stress.
                // This is the production compressible mechanism
                // (gases); the P4 bench verified the EOS itself,
                // the n5 gate verifies propagation in-backend.
                if let Some((rho0, b, gamma)) = crate::materials::eos_for_index(db, p.mat) {
                    let j = crate::constitutive::det3(f_new);
                    if j > 0.0 {
                        let rho_cur = rho0 / j;
                        let p_eos = crate::constitutive::eos_tait(rho_cur, rho0, b, gamma);
                        let v_p = p.mass / rho0 * j;
                        for (node, _w, gw) in weights_and_grads(p.pos, self.cell) {
                            let e = impulse.entry(node).or_insert(Vec3::ZERO);
                            *e = Vec3::new(
                                e.x + v_p * p_eos * gw[0] * dt,
                                e.y + v_p * p_eos * gw[1] * dt,
                                e.z + v_p * p_eos * gw[2] * dt,
                            );
                        }
                    }
                }
                continue;
            };
            // Damage (N6): moduli degrade by (1 - dmg) with the
            // damage state at the start of the step (explicit).
            let (mu, lam) = (mu * (1.0 - p.dmg), lam * (1.0 - p.dmg));
            let y = crate::materials::yield_for_index(db, p.mat).unwrap_or(0.0);
            // Hardening from material data; absent fact = perfect
            // plasticity (no Earth-preset material carries one yet).
            let h = crate::materials::hardening_for_index(db, p.mat).unwrap_or(0.0);
            // Drucker-Prager pressure dependence from the friction
            // fact; absent friction data = constant cap. A
            // material carrying mu(I) facts instead gets a
            // rate-dependent slope: the inertial number
            // I = gamma_dot * d / sqrt(p_conf / rho) is evaluated
            // from this step's (corrected) velocity gradient and
            // the particle's current elastic confinement, and
            // mu(I) replaces the static friction coefficient.
            let slope = match crate::materials::mu_i_for_index(db, p.mat) {
                Some((mu_s, mu_2, i0, grain_d)) => {
                    let g = grad;
                    let mut dd = [[0.0; 3]; 3];
                    for i in 0..3 {
                        for j in 0..3 {
                            dd[i][j] = 0.5 * (g[i][j] + g[j][i]);
                        }
                    }
                    let gamma_dot = (2.0
                        * dd.iter().flatten().map(|x| x * x).sum::<f64>())
                    .sqrt();
                    let k_bulk = lam + 2.0 * mu / 3.0;
                    let p_conf = crate::constitutive::elastic_part(p.f, p.fp)
                        .map(|fe| {
                            let j = crate::constitutive::det3(fe);
                            if j > 0.0 && j < 1.0 { -k_bulk * j.ln() } else { 0.0 }
                        })
                        .unwrap_or(0.0);
                    let mu_eff = if p_conf > 0.0 {
                        let i_num = gamma_dot * grain_d / (p_conf / rho).sqrt();
                        crate::constitutive::mu_i(i_num, mu_s, mu_2, i0)
                    } else {
                        mu_2
                    };
                    crate::materials::dp_slope_from_friction(mu_eff)
                }
                None => crate::materials::dp_slope_for_index(db, p.mat).unwrap_or(0.0),
            };
            let (fp_new, _fe, sig, pbar_new, diss_density) =
                crate::constitutive::return_mapping_mult_h(f_new, p.fp, mu, lam, y, h, p.pbar, slope);
            new_fp[i] = fp_new;
            new_pbar[i] = pbar_new;
            // Plastic work is dissipated (it becomes heat in
            // reality; it is metered here, not thermalized -
            // routing it into particle temperature is a modeling
            // decision that changes phase behavior).
            self.plastic_dissipation_j += diss_density * (p.mass / rho);
            // Damage evolution: irreversible, driven by the max
            // principal Hencky strain of Fe against the
            // material's onset/failure facts. The energy the
            // softening releases is metered: stored energy is
            // linear in the moduli, so growth dd at fixed Fe
            // dissipates dd * U_full(fe).
            let band = db.resolve(p.mat).and_then(|m| Some((
                m.value("young_modulus")?, m.value("tensile_strength")?, m.value("fracture_energy")?,
            )));
            let legacy = crate::materials::damage_for_index(db, p.mat);
            if band.is_some() || legacy.is_some() {
                let (_, sv, _) = crate::constitutive::svd3(_fe);
                let e_max = sv.iter().fold(0.0f64, |a, &x| a.max(x.ln().max(0.0)));
                let damage = band.and_then(|(young, ft, gf)| {
                    crate::constitutive::crack_band_damage(e_max, young, ft, gf, self.cell)
                }).or_else(|| legacy.and_then(|(onset, failure)| {
                    (failure > onset).then(|| ((e_max - onset) / (failure - onset)).clamp(0., 1.))
                }));
                if let Some(target) = damage {
                    if target > p.dmg {
                        let (mu_f, lam_f, _) = p.elastic_parameters(&self.db).unwrap();
                        self.damage_dissipation_j += (target - p.dmg)
                            * crate::constitutive::elastic_energy_density(_fe, mu_f, lam_f)
                            * (p.mass / rho);
                        new_dmg[i] = target;
                    }
                }
            }
            let v_p = p.mass / rho * crate::constitutive::det3(f_new);
            for (node, _w, gw) in weights_and_grads(p.pos, self.cell) {
                let mut imp = [0.0; 3];
                for a in 0..3 {
                    for b in 0..3 {
                        imp[a] += sig[a][b] * gw[b];
                    }
                }
                let e = impulse.entry(node).or_insert(Vec3::ZERO);
                *e = Vec3::new(
                    e.x - v_p * imp[0] * dt,
                    e.y - v_p * imp[1] * dt,
                    e.z - v_p * imp[2] * dt,
                );
            }
        }
        // Uniform motion and force-free tangential slip survive the round trip.
        for p in &mut self.particles {
            let dv = g2p_vel(p.pos, &impulse, &masses, self.cell);
            p.vel = p.vel.add(dv);
        }
        // APIC affine state (T4): rebuild each particle's C
        // from the post-force nodal velocity field
        // v_new = (mom0 + impulse) / mass. Projection
        // particles receive a uniform cell impulse from
        // solve_liquid; their affine state is zeroed (uniform
        // within a cell is the only field the projection
        // represents - F7).
        {
            let vel_new: std::collections::HashMap<(i32, i32, i32), Vec3> = masses
                .iter()
                .map(|(n, m)| {
                    let mom = mom0[n].add(impulse.get(n).copied().unwrap_or(Vec3::ZERO));
                    (*n, mom.scale(1.0 / m))
                })
                .collect();
            for p in &mut self.particles {
                if p.uses_projection(&self.db) {
                    p.c = [[0.0; 3]; 3];
                } else {
                    p.c = crate::particles::apic_affine(p.pos, self.cell, &vel_new);
                }
            }
        }
        for (i, (p, grad)) in self.particles.iter_mut().zip(grads.iter()).enumerate() {
            if p.uses_projection(&self.db) {
                continue;
            }
            p.f = evolve_f(p.f, *grad, dt);
            p.fp = new_fp[i];
            p.pbar = new_pbar[i];
            p.dmg = new_dmg[i];
        }
        if self.particles.iter().any(|p| p.uses_projection(&self.db)) {
            self.solve_liquid(dt, 512, 1e-10, true);
        }
        for p in &mut self.particles {
            if !p.uses_projection(&self.db) {
                p.pos = p.pos.add(p.vel.scale(dt));
            }
        }
        // Liquid-box wall closure (2026-12-26, lab investigation):
        // the projection closes the box's boundary FACES, but
        // particles inherit whole-cell velocities (cell-marker
        // assignment), so a bottom-layer particle can hold a small
        // wall-normal velocity the face field does not have at the
        // wall, and unconstrained advection carried it through the
        // floor — every recorded lab escape was exactly this
        // (z = -0.00015..-0.0004 m, small downward velocity, mass
        // conserved). The box is a hard container everywhere else in
        // the design (step() refuses outside matter), so advected
        // positions are clamped to it and the outward wall-normal
        // velocity component is removed.
        if let Some(b) = self.liquid_box {
            // Boundary accounting (P3): what the wall removes is
            // measured, not silently dropped — impulse delivered by
            // the wall and kinetic energy dissipated by clamping
            // accumulate into the totals.
            let mut imp = Vec3::ZERO;
            let mut e_removed = 0.0f64;
            for p in &mut self.particles {
                let v_before = p.vel;
                let pos_before = p.pos;
                if p.pos.x < b.min.x {
                    p.pos.x = b.min.x;
                    if p.vel.x < 0.0 {
                        p.vel.x = 0.0;
                    }
                }
                if p.pos.x > b.max.x {
                    // Land inside the boundary cell, not on the
                    // max plane itself: a particle exactly at
                    // b.max.x belongs to the cell BEYOND the box,
                    // which the pressure system must not see (F12).
                    p.pos.x = b.max.x - 1e-9 * self.cell;
                    if p.vel.x > 0.0 {
                        p.vel.x = 0.0;
                    }
                }
                if p.pos.y < b.min.y {
                    p.pos.y = b.min.y;
                    if p.vel.y < 0.0 {
                        p.vel.y = 0.0;
                    }
                }
                if p.pos.y > b.max.y {
                    // Land inside the boundary cell, not on the
                    // max plane itself: a particle exactly at
                    // b.max.y belongs to the cell BEYOND the box,
                    // which the pressure system must not see (F12).
                    p.pos.y = b.max.y - 1e-9 * self.cell;
                    if p.vel.y > 0.0 {
                        p.vel.y = 0.0;
                    }
                }
                if p.pos.z < b.min.z {
                    p.pos.z = b.min.z;
                    if p.vel.z < 0.0 {
                        p.vel.z = 0.0;
                    }
                }
                if p.pos.z > b.max.z {
                    // Land inside the boundary cell, not on the
                    // max plane itself: a particle exactly at
                    // b.max.z belongs to the cell BEYOND the box,
                    // which the pressure system must not see (F12).
                    p.pos.z = b.max.z - 1e-9 * self.cell;
                    if p.vel.z > 0.0 {
                        p.vel.z = 0.0;
                    }
                }
                if p.pos != pos_before {
                    imp = imp.add(p.vel.sub(v_before).scale(p.mass));
                    e_removed += 0.5
                        * p.mass
                        * (v_before.dot(v_before) - p.vel.dot(p.vel));
                }
            }
            self.boundary_impulse = self.boundary_impulse.add(imp);
            self.boundary_energy_j += e_removed;
        }
        self.rebuild_voxels_from_particles();
    }

    fn rebuild_voxels_from_particles(&mut self) {
        self.voxels = self.aggregate(false);
    }
    /// Conservative Archimedes coupling between rigid bodies and the
    /// fluid aggregate (v1, 2026-12-26). For each body: displaced fluid
    /// mass is integrated over the voxel cells its axis-aligned bounds
    /// overlap (overlap volume x cell density x liquid fraction), the
    /// buoyancy impulse J = -g * m_displaced * dt is returned for
    /// application at the displaced-mass centroid (so torque follows
    /// from geometry), and the equal/opposite impulse is distributed
    /// to the fluid particles in the overlapped cells in proportion to
    /// their share of the displaced mass. Momentum is conserved by
    /// construction and measured by tests/red_f2_momentum.rs.
    /// Limitations: body rotation is not accounted in the submerged
    /// geometry (bounds are pose +/- size/2); the reaction is spread
    /// over whole cells, not a surface integral; no drag.
    /// Exact overlap of an axis-aligned cell cube with a rotated
    /// box: returns (volume, centroid) of the intersection.
    /// Method: clip the cube's 6 faces (as polygons) by the box's
    /// 6 half-spaces and the box's 6 faces by the cube's 6
    /// half-spaces (Sutherland-Hodgman; all results convex), then
    /// integrate volume and centroid over the closed surface by
    /// tetrahedral decomposition. Exact for box-cube pairs (up to
    /// f64 rounding); replaces the 2x2x2 sub-sampling whose 1/8
    /// quantization shifted floating equilibria once a body
    /// acquired any rotation (measured: draft gate flaked between
    /// z = 2.02 and z = 2.23 on identical inputs). Coplanar face
    /// pairs (e.g. a z-rotated box's top/bottom faces stay
    /// grid-aligned) are owned by exactly one pass: box faces
    /// coincident with a cell face are skipped in the box-face
    /// pass, since the cube-face pass emits the same sheet.
    fn box_cell_overlap(
        clo: Vec3,
        size: f64,
        pose: Vec3,
        axes: [Vec3; 3],
        half: Vec3,
    ) -> Option<(f64, Vec3)> {
        fn clip(poly: &[Vec3], n: Vec3, d: f64) -> Vec<Vec3> {
            // Keep the half-space n.p <= d.
            let mut out: Vec<Vec3> = Vec::new();
            if poly.is_empty() {
                return out;
            }
            for i in 0..poly.len() {
                let a = poly[i];
                let b = poly[(i + 1) % poly.len()];
                let da = n.dot(a) - d;
                let db = n.dot(b) - d;
                if da <= 0.0 {
                    out.push(a);
                }
                if (da < 0.0) != (db < 0.0) {
                    let t = da / (da - db);
                    out.push(a.add(b.sub(a).scale(t)));
                }
            }
            out
        }
        let chi = clo.add(Vec3::new(size, size, size));
        let halfs = [half.x, half.y, half.z];
        let mut tris: Vec<[Vec3; 3]> = Vec::new();
        let mut push_poly = |poly: &[Vec3]| {
            if poly.len() >= 3 {
                for i in 1..poly.len() - 1 {
                    tris.push([poly[0], poly[i], poly[i + 1]]);
                }
            }
        };
        // Cube faces (outward-wound quads), clipped by box planes.
        let c = [
            Vec3::new(clo.x, clo.y, clo.z),
            Vec3::new(chi.x, clo.y, clo.z),
            Vec3::new(chi.x, chi.y, clo.z),
            Vec3::new(clo.x, chi.y, clo.z),
            Vec3::new(clo.x, clo.y, chi.z),
            Vec3::new(chi.x, clo.y, chi.z),
            Vec3::new(chi.x, chi.y, chi.z),
            Vec3::new(clo.x, chi.y, chi.z),
        ];
        let faces: [[usize; 4]; 6] = [
            [0, 3, 2, 1], // z = clo (normal -z)
            [4, 5, 6, 7], // z = chi (+z)
            [0, 1, 5, 4], // y = clo (-y)
            [3, 7, 6, 2], // y = chi (+y)
            [0, 4, 7, 3], // x = clo (-x)
            [1, 2, 6, 5], // x = chi (+x)
        ];
        for f in faces {
            let mut poly: Vec<Vec3> = f.iter().map(|&i| c[i]).collect();
            for ax in 0..3 {
                let d = axes[ax].dot(pose) + halfs[ax];
                poly = clip(&poly, axes[ax], d);
                if poly.is_empty() {
                    break;
                }
                let d2 = -axes[ax].dot(pose) + halfs[ax];
                poly = clip(&poly, axes[ax].scale(-1.0), d2);
                if poly.is_empty() {
                    break;
                }
            }
            push_poly(&poly);
        }
        // Box faces (outward-wound), clipped by cube planes.
        let cube_planes: [(Vec3, f64); 6] = [
            (Vec3::new(-1.0, 0.0, 0.0), -clo.x),
            (Vec3::new(1.0, 0.0, 0.0), chi.x),
            (Vec3::new(0.0, -1.0, 0.0), -clo.y),
            (Vec3::new(0.0, 1.0, 0.0), chi.y),
            (Vec3::new(0.0, 0.0, -1.0), -clo.z),
            (Vec3::new(0.0, 0.0, 1.0), chi.z),
        ];
        for ax in 0..3 {
            for sgn in [-1.0f64, 1.0] {
                let ctr = pose.add(axes[ax].scale(sgn * halfs[ax]));
                // Coincident-sheet ownership: if this box face is
                // coplanar with a cell face, the cube-face pass
                // already emits that sheet (same region, correct
                // orientation); emitting it here too would count
                // its tetrahedral contribution twice (measured:
                // total overlap 10.67 for an 8 m3 cube rotated
                // about z, whose top/bottom faces stay grid-aligned).
                let n_b = axes[ax].scale(sgn);
                let coincident = [
                    (Vec3::new(1.0, 0.0, 0.0), clo.x),
                    (Vec3::new(1.0, 0.0, 0.0), chi.x),
                    (Vec3::new(0.0, 1.0, 0.0), clo.y),
                    (Vec3::new(0.0, 1.0, 0.0), chi.y),
                    (Vec3::new(0.0, 0.0, 1.0), clo.z),
                    (Vec3::new(0.0, 0.0, 1.0), chi.z),
                ]
                .iter()
                .any(|(n_c, off)| {
                    n_b.dot(*n_c).abs() > 1.0 - 1e-12
                        && (ctr.sub(Vec3::new(
                            if n_c.x != 0.0 { *off } else { ctr.x },
                            if n_c.y != 0.0 { *off } else { ctr.y },
                            if n_c.z != 0.0 { *off } else { ctr.z },
                        ))
                        .dot(*n_c))
                        .abs()
                            < 1e-9
                });
                if coincident {
                    continue;
                }
                let (j, k) = ((ax + 1) % 3, (ax + 2) % 3);
                let mut poly: Vec<Vec3> = Vec::new();
                for (sj, sk) in [(-1.0, -1.0), (1.0, -1.0), (1.0, 1.0), (-1.0, 1.0)] {
                    poly.push(
                        ctr.add(axes[j].scale(sj * halfs[j]))
                            .add(axes[k].scale(sk * halfs[k])),
                    );
                }
                // The standard corner order winds around +axes[ax];
                // the -ax face needs the opposite winding.
                if sgn < 0.0 {
                    poly.reverse();
                }
                for (n, d) in cube_planes {
                    poly = clip(&poly, n, d);
                    if poly.is_empty() {
                        break;
                    }
                }
                push_poly(&poly);
            }
        }
        // Tetrahedral integration over the closed surface.
        let mut vol6 = 0.0;
        let mut moment = Vec3::ZERO;
        for t in &tris {
            let tet6 = t[0].dot(t[1].cross(t[2]));
            vol6 += tet6;
            moment = moment.add(t[0].add(t[1]).add(t[2]).scale(tet6));
        }
        let vol = vol6 / 6.0;
        if vol.abs() < 1e-12 || vol < 0.0 {
            return None;
        }
        Some((vol, moment.scale(1.0 / (24.0 * vol))))
    }

    /// Body-fluid coupling v2 (2026-12-26): rotation-aware
    /// displaced geometry + form drag.
    ///
    /// Displaced mass is integrated over voxel cells overlapped by
    /// the body's ROTATED box (v1 used the axis-aligned bounds,
    /// which overestimates displacement for rotated bodies by up
    /// to ~2.8x at 45 degrees). Overlap is estimated by 2x2x2
    /// sub-sampling of each candidate cell in the body frame; the
    /// displaced centroid is the displaced-mass-weighted mean of
    /// inside sample points, so the buoyancy impulse applied at
    /// that centroid produces the correct restoring torque through
    /// apply_impulse_at. Form drag on the submerged part:
    /// F = -1/2 rho Cd A phi |u| u with u the body-point velocity
    /// at the centroid relative to the local fluid velocity,
    /// A the box's projected area along u, phi the submerged
    /// volume fraction, Cd = 1.0 (documented box default). The
    /// total impulse (buoyancy + drag) is applied to the body at
    /// the centroid and its exact negative is distributed to the
    /// fluid particles of the overlapped cells in proportion to
    /// displaced mass, so the exchange conserves momentum.
    /// Still NOT general traction: no surface-resolved pressure
    /// integral, no skin friction, no added-mass tensor, no
    /// angular drag beyond the centroid-offset torque.
    fn fluid_coupling(&mut self, dt: f64) -> Vec<(Handle, Vec3, Vec3)> {
        if self.bodies.is_empty() {
            return vec![];
        }
        let cell = self.cell;
        let mut cell_disp: Vec<(Handle, VoxelCoord, f64)> = vec![];
        // (handle, displaced mass, displaced volume, centroid)
        let mut totals: Vec<(Handle, f64, f64, Vec3)> = vec![];
        let mut keys: Vec<_> = self.bodies.keys().copied().collect();
        keys.sort_by_key(|h| h.index());
        for h in keys {
            let b = &self.bodies[&h];
            // Rotation axes (columns of R), same convention as
            // BodyState::apply_impulse_at.
            let (sx, cx) = b.rot.x.sin_cos();
            let (sy, cy) = b.rot.y.sin_cos();
            let (sz, cz) = b.rot.z.sin_cos();
            let axes = [
                Vec3::new(cz * cy, sz * cy, -sy),
                Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
                Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
            ];
            let half = b.size.scale(0.5);
            // Broad phase: AABB of the rotated box.
            let ext = Vec3::new(
                axes[0].x.abs() * half.x + axes[1].x.abs() * half.y + axes[2].x.abs() * half.z,
                axes[0].y.abs() * half.x + axes[1].y.abs() * half.y + axes[2].y.abs() * half.z,
                axes[0].z.abs() * half.x + axes[1].z.abs() * half.y + axes[2].z.abs() * half.z,
            );
            let lo = b.pose.sub(ext);
            let hi = b.pose.add(ext);
            let mut total = 0.0;
            let mut dvol = 0.0;
            let mut cs = Vec3::ZERO;
            for (k, v) in &self.voxels {
                let clo = Vec3::new(k.x as f64 * cell, k.y as f64 * cell, k.z as f64 * cell);
                let chi = clo.add(Vec3::new(cell, cell, cell));
                if chi.x < lo.x || clo.x > hi.x || chi.y < lo.y || clo.y > hi.y || chi.z < lo.z || clo.z > hi.z {
                    continue;
                }
                if b.rot == Vec3::ZERO {
                    // Unrotated: exact AABB overlap (v1 path) —
                    // machine-exact displaced volume, which the
                    // equilibrium-draft gates are calibrated to.
                    let ox = (hi.x.min(chi.x) - lo.x.max(clo.x)).max(0.0);
                    let oy = (hi.y.min(chi.y) - lo.y.max(clo.y)).max(0.0);
                    let oz = (hi.z.min(chi.z) - lo.z.max(clo.z)).max(0.0);
                    if ox <= 0.0 || oy <= 0.0 || oz <= 0.0 || v.phase_liquid <= 0.0 {
                        continue;
                    }
                    let dm = ox * oy * oz * v.density * v.phase_liquid;
                    if dm <= 0.0 {
                        continue;
                    }
                    let center = Vec3::new(
                        (lo.x.max(clo.x) + hi.x.min(chi.x)) * 0.5,
                        (lo.y.max(clo.y) + hi.y.min(chi.y)) * 0.5,
                        (lo.z.max(clo.z) + hi.z.min(chi.z)) * 0.5,
                    );
                    total += dm;
                    dvol += ox * oy * oz * v.phase_liquid;
                    cs = cs.add(center.scale(dm));
                    cell_disp.push((h, *k, dm));
                    continue;
                }
                // Rotated: exact convex overlap (box_cell_overlap).
                if v.phase_liquid <= 0.0 {
                    continue;
                }
                let Some((ovol, ocent)) = Self::box_cell_overlap(clo, cell, b.pose, axes, half) else {
                    continue;
                };
                let dm = ovol * v.density * v.phase_liquid;
                if dm <= 0.0 {
                    continue;
                }
                total += dm;
                dvol += ovol * v.phase_liquid;
                cs = cs.add(ocent.scale(dm));
                cell_disp.push((h, *k, dm));
                continue;
            }
            if total > 0.0 {
                totals.push((h, total, dvol, cs.scale(1.0 / total)));
            }
        }
        if totals.is_empty() {
            return vec![];
        }
        // Per-body total impulse: buoyancy + form drag.
        let mut impulses: Vec<(Handle, Vec3, Vec3)> = vec![];
        for (h, total, dvol, centroid) in &totals {
            let b = &self.bodies[h];
            let mut j = self.gravity.scale(-total * dt);
            // Form drag on the submerged part.
            let body_vol = b.size.x * b.size.y * b.size.z;
            let phi = if body_vol > 0.0 { (dvol / body_vol).clamp(0.0, 1.0) } else { 0.0 };
            if phi > 0.0 && *dvol > 0.0 {
                let rho_bar = total / dvol;
                let ck = self.vox(*centroid);
                let v_fluid = self.voxels.get(&ck).map_or(Vec3::ZERO, |v| v.velocity);
                let r = centroid.sub(b.pose);
                let v_point = b.vel.add(b.vel_ang.cross(r));
                let u = v_point.sub(v_fluid);
                let speed = u.dot(u).sqrt();
                if speed > 1e-9 {
                    let (sx2, cx2) = b.rot.x.sin_cos();
                    let (sy2, cy2) = b.rot.y.sin_cos();
                    let (sz2, cz2) = b.rot.z.sin_cos();
                    let axes = [
                        Vec3::new(cz2 * cy2, sz2 * cy2, -sy2),
                        Vec3::new(cz2 * sy2 * sx2 - sz2 * cx2, sz2 * sy2 * sx2 + cz2 * cx2, cy2 * sx2),
                        Vec3::new(cz2 * sy2 * cx2 + sz2 * sx2, sz2 * sy2 * cx2 - cz2 * sx2, cy2 * cx2),
                    ];
                    let uhat = u.scale(1.0 / speed);
                    let areas = [b.size.y * b.size.z, b.size.x * b.size.z, b.size.x * b.size.y];
                    let a_proj: f64 = (0..3).map(|i| axes[i].dot(uhat).abs() * areas[i]).sum();
                    let f_drag = u.scale(-0.5 * rho_bar * 1.0 * a_proj * phi * speed);
                    j = j.add(f_drag.scale(dt));
                    // Skin friction (N4): quadratic tangential
                    // drag over the wetted area, C_F = 0.004
                    // (documented assumed turbulent flat-plate
                    // order, same value as the traction patches).
                    // Small next to form drag for blunt bodies -
                    // which is the physics - but it is the only
                    // resistance for flow-parallel faces.
                    let a_wet = 2.0
                        * (b.size.x * b.size.y + b.size.y * b.size.z + b.size.x * b.size.z);
                    let f_skin = u.scale(-0.004 * rho_bar * a_wet * phi * speed);
                    j = j.add(f_skin.scale(dt));
                }
            }
            // N4: the impulse is applied at the traction CENTER
            // OF ACTION when the solved pressure field covers the
            // body, instead of the displaced-volume centroid. In
            // hydrostatic conditions the two points coincide (the
            // Archimedes line of action passes through the center
            // of buoyancy), so calibrated equilibria are
            // untouched; in dynamic pressure fields (waves,
            // stagnation, asymmetric flooding) the center of
            // action moves with the actual pressure distribution
            // and the body's angular response follows it. The
            // linear force itself stays the Archimedes integral:
            // applying the raw traction DIFFERENCE as an extra
            // force was tried and rejected - at coarse resolution
            // the difference is mostly solver noise, and it
            // perturbed calibrated draft trajectories (heavy/
            // light ordering margins ~1e-3) without improving
            // any measured equilibrium. Full dynamic-force
            // traction awaits a finer pressure solve.
            let apply_at = match self.surface_traction(b) {
                Some((_f_t, coa)) => coa,
                None => *centroid,
            };
            impulses.push((*h, j, apply_at));
        }
        // Equal and opposite reaction on the fluid, distributed
        // over overlapped cells in proportion to displaced mass.
        let pcells: Vec<VoxelCoord> = self.particles.iter().map(|p| self.vox(p.pos)).collect();
        for (h, j, _) in &impulses {
            let total_h: f64 = totals.iter().filter(|(th, ..)| th == h).map(|(_, t, ..)| *t).sum();
            if total_h <= 0.0 {
                continue;
            }
            for (_, k, dm) in cell_disp.iter().filter(|(bh, _, _)| bh == h) {
                let mut wsum = 0.0;
                for (p, c) in self.particles.iter().zip(&pcells) {
                    if c == k {
                        wsum += p.mass * p.liq;
                    }
                }
                if wsum <= 0.0 {
                    continue;
                }
                let cell_impulse = j.scale(-dm / total_h);
                for (p, c) in self.particles.iter_mut().zip(&pcells) {
                    if c == k {
                        let w = p.mass * p.liq;
                        if w > 0.0 {
                            let imp = cell_impulse.scale(w / wsum);
                            p.vel = p.vel.add(imp.scale(1.0 / p.mass));
                        }
                    }
                }
            }
        }
        self.rebuild_voxels_from_particles();
        impulses
    }
    /// Surface traction from the solved pressure field.
    /// Returns (force, center_of_action) or None when too few
    /// wetted patches have pressure data. Each face is sampled
    /// on a 6x6 patch grid; the pressure at a patch is
    /// reconstructed at the face point from the adjacent fluid
    /// cell's pressure and the field's central-difference
    /// gradient (exact for hydrostatic fields). Skin friction
    /// (quadratic, tangential, C_F = 0.004 - a documented
    /// assumed turbulent flat-plate order) is included per
    /// patch from the local relative tangential velocity.
    fn surface_traction(&self, b: &BodyState) -> Option<(Vec3, Vec3)> {
        const C_F: f64 = 0.004;
        let (sx, cx) = b.rot.x.sin_cos();
        let (sy, cy) = b.rot.y.sin_cos();
        let (sz, cz) = b.rot.z.sin_cos();
        let axes = [
            Vec3::new(cz * cy, sz * cy, -sy),
            Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
            Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
        ];
        let half = b.size.scale(0.5);
        let halves = [half.x, half.y, half.z];
        let cell = self.cell;
        let mut force = Vec3::ZERO;
        let mut wsum = 0.0;
        let mut coa = Vec3::ZERO;
        let mut pressured = 0usize;
        for a in 0..3 {
            for sgn in [-1.0, 1.0] {
                let n = axes[a].scale(sgn);
                let (u_ax, v_ax) = match a {
                    0 => (1, 2),
                    1 => (0, 2),
                    _ => (0, 1),
                };
                let face_area = 4.0 * halves[u_ax] * halves[v_ax];
                let patch_area = face_area / 36.0;
                for i in 0..6 {
                    for j in 0..6 {
                        let du = ((i as f64 + 0.5) / 6.0 * 2.0 - 1.0) * halves[u_ax];
                        let dv = ((j as f64 + 0.5) / 6.0 * 2.0 - 1.0) * halves[v_ax];
                        let xf = b
                            .pose
                            .add(n.scale(halves[a]))
                            .add(axes[u_ax].scale(du))
                            .add(axes[v_ax].scale(dv));
                        // Adjacent fluid cell, just outside the face.
                        let xs = xf.add(n.scale(0.3 * cell));
                        let key = self.vox(xs);
                        let Some(vox) = self.voxels.get(&key) else { continue };
                        if vox.phase_liquid <= 0.0 {
                            continue;
                        }
                        let Some(&pc) = self.pressure.get(&key) else { continue };
                        pressured += 1;
                        // Reconstruct pressure at the face point.
                        let center = Vec3::new(
                            (key.x as f64 + 0.5) * cell,
                            (key.y as f64 + 0.5) * cell,
                            (key.z as f64 + 0.5) * cell,
                        );
                        let mut grad = Vec3::ZERO;
                        {
                            let mut comps = [0.0; 3];
                            for ax in 0..3 {
                                let mut kp = key;
                                let mut km = key;
                                match ax {
                                    0 => { kp.x += 1; km.x -= 1; }
                                    1 => { kp.y += 1; km.y -= 1; }
                                    _ => { kp.z += 1; km.z -= 1; }
                                }
                                comps[ax] = match (self.pressure.get(&kp), self.pressure.get(&km)) {
                                    (Some(&pp), Some(&pm)) => (pp - pm) / (2.0 * cell),
                                    (Some(&pp), None) => (pp - pc) / cell,
                                    (None, Some(&pm)) => (pc - pm) / cell,
                                    (None, None) => 0.0,
                                };
                            }
                            grad = Vec3::new(comps[0], comps[1], comps[2]);
                        }
                        let p_face = pc + grad.dot(xf.sub(center));
                        let mut fp = n.scale(-p_face * patch_area);
                        // Skin friction on this patch.
                        let r = xf.sub(b.pose);
                        let v_point = b.vel.add(b.vel_ang.cross(r));
                        let u = v_point.sub(vox.velocity);
                        let u_t = u.sub(n.scale(u.dot(n)));
                        let ut = u_t.dot(u_t).sqrt();
                        if ut > 1e-9 {
                            fp = fp.add(u_t.scale(-C_F * vox.density * vox.phase_liquid * ut * patch_area));
                        }
                        force = force.add(fp);
                        let w = fp.dot(fp).sqrt();
                        wsum += w;
                        coa = coa.add(xf.scale(w));
                    }
                }
            }
        }
        if pressured < 8 || wsum <= 0.0 {
            return None;
        }
        Some((force, coa.scale(1.0 / wsum)))
    }
    fn aggregate(&self, liquid_only: bool) -> HashMap<VoxelCoord, Voxel> {
        let ps = self
            .particles
            .iter()
            .filter(|p| !liquid_only || p.uses_projection(&self.db));
        let cell_vol = self.cell.powi(3);
        let mut map: HashMap<VoxelCoord, Voxel> = HashMap::new();
        for p in ps {
            let k = self.vox(p.pos);
            let e = map.entry(k).or_insert_with(|| Voxel {
                material: Handle::new(p.mat, 1),
                density: 0.0,
                velocity: Vec3::ZERO,
                temp_c: p.temp_c,
                phase_liquid: p.liq,
                porosity: p.porc,
                stock: vec![],
            });
            let m_old = e.density * cell_vol;
            e.temp_c = (e.temp_c * m_old + p.temp_c * p.mass) / (m_old + p.mass);
            e.phase_liquid = (e.phase_liquid * m_old + p.liq * p.mass) / (m_old + p.mass);
            e.porosity = (e.porosity * m_old + p.porc * p.mass) / (m_old + p.mass);
            if m_old == 0.0 {
                e.velocity = p.vel;
            } else {
                e.velocity = e
                    .velocity
                    .add(p.vel.sub(e.velocity).scale(p.mass / (m_old + p.mass)));
            }
            let (h, m) = p.inventory();
            match e.stock.iter().position(|(eh, _)| *eh == h) {
                Some(i) => e.stock[i].1 += m,
                None => e.stock.push((h, m)),
            }
            e.density = e.stock.iter().map(|(_, m)| *m).sum::<f64>() / cell_vol;
            e.material = e.stock.iter().max_by(|a, b| a.1.total_cmp(&b.1)).unwrap().0;
        }
        map
    }
    /// Remove particles inside a region (Remove edit + Sink drain).
    fn drop_particles_in(&mut self, region: &Aabb) -> f64 {
        let mut kg = 0.0;
        self.particles.retain(|p| {
            if region.contains(p.pos) {
                kg += p.mass;
                false
            } else {
                true
            }
        });
        kg
    }

    fn vox(&self, at: Vec3) -> VoxelCoord {
        VoxelCoord {
            x: (at.x / self.cell).floor() as i32,
            y: (at.y / self.cell).floor() as i32,
            z: (at.z / self.cell).floor() as i32,
        }
    }

    /// Diagnostic accessor: pressure at a position (Pa), for hydrostatic profile validation.
    pub fn pressure_at(&self, at: Vec3) -> f64 {
        self.pressure.get(&self.vox(at)).copied().unwrap_or(0.0)
    }

    /// Stationary rigid-body half-space. The normal points into the allowed region.
    pub fn set_rigid_plane(&mut self, point: Vec3, normal: Vec3) -> Result<()> {
        let n = normal.norm();
        if !point.is_finite() || !n.is_finite() || n == 0.0 {
            return Err(Error::Invalid(point));
        }
        self.rigid_plane = Some((point, normal.scale(1.0 / n)));
        Ok(())
    }
    /// Last undrained impulse, if contact actually occurred.
    pub fn contact_body(&mut self, body: Handle) -> Option<Vec3> {
        self.queue.iter().rev().find_map(|e| match e {
            Event::Contact {
                body: h, impulse, ..
            } if *h == body => Some(*impulse),
            _ => None,
        })
    }

    /// Unsupported historical diagnostic.
    pub fn ngf_coop_len(_d: f64, _a: f64, _t0: f64) -> f64 {
        f64::NAN
    } // unsupported until validated
}

const B: f64 = 9.81;

impl Backend for VolumetricSparse {
    fn kind(&self) -> BackendKind {
        BackendKind::VolumetricSparse
    }
    fn material_db_version(&self)->&str{&self.db.version}
    fn capabilities(&self) -> Capabilities {
        let mut c = Capabilities::volumetric_scaffold();
        // Particle hydrostatics via the pressure projection and body
        // buoyancy via the Archimedes coupling both exist; both are
        // approximate (cell resolution, no dynamic surface integral).
        c.hydrostatics = crate::world::Support::Approximate;
        c
    }
    fn apply_edit(&mut self, e: &Edit) -> Result<()> {
        match e {
            Edit::AddMatter {
                region,
                material,
                mass_kg,
                temp_c,
                phase,
            } => {
                if material.generation() != 1 {
                    return Err(Error::StaleHandle(*material));
                }

                let def = self.db
                    .resolve(material.index())
                    .ok_or(Error::StaleHandle(*material))?;
                let temperature = temp_c.unwrap_or(def.reference_c);
                let liquid = phase.unwrap_or(def.composition.phase.liquid);
                if let Some(b) = self.liquid_box {
                    if !def.incompressible_melt
                        || liquid != 1.0
                        || !b.contains(region.min)
                        || !b.contains(region.max)
                    {
                        return Err(Error::Unsupported(
                            "only contained liquid additions in a liquid box".into(),
                        ));
                    }
                }
                let lo = region.min;
                let hi = region.max;
                if !lo.is_finite()
                    || !hi.is_finite()
                    || hi.x <= lo.x
                    || hi.y <= lo.y
                    || hi.z <= lo.z
                    || !mass_kg.is_finite()
                    || *mass_kg <= 0.0
                    || !temperature.is_finite()
                    || temperature <= -273.15
                    || !(0.0..=1.0).contains(&liquid)
                {
                    return Err(Error::Invalid(lo));
                }
                let span = hi.sub(lo);
                let volume = span.x * span.y * span.z;
                if !volume.is_finite()
                    || volume <= 0.0
                    || [lo.x, lo.y, lo.z, hi.x, hi.y, hi.z]
                        .iter()
                        .any(|x| (x / self.cell).abs() >= i32::MAX as f64 - 2.0)
                {
                    return Err(Error::Invalid(lo));
                }
                let x0 = (lo.x / self.cell).floor() as i32;
                let x1 = (hi.x / self.cell).ceil() as i32;
                let y0 = (region.min.y / self.cell).floor() as i32;
                let y1 = (region.max.y / self.cell).ceil() as i32;
                let z0 = (region.min.z / self.cell).floor() as i32;
                let z1 = (region.max.z / self.cell).ceil() as i32;
                let count = (x1 as i64 - x0 as i64) as u128
                    * (y1 as i64 - y0 as i64) as u128
                    * (z1 as i64 - z0 as i64) as u128;
                if count == 0 || count > 1_000_000 {
                    return Err(Error::Invalid(lo));
                }
                self.pressure.clear();
                for x in x0..x1 {
                    for y in y0..y1 {
                        for z in z0..z1 {
                            let clip = |i: i32, l: f64, h: f64| {
                                let a = l.max(i as f64 * self.cell);
                                let b = h.min((i as f64 + 1.0) * self.cell);
                                ((a + b) * 0.5, b - a)
                            };
                            let (cx, dx) = clip(x, lo.x, hi.x);
                            let (cy, dy) = clip(y, lo.y, hi.y);
                            let (cz, dz) = clip(z, lo.z, hi.z);
                            let kg = mass_kg * (dx * dy * dz / volume);
                            if kg <= 0.0 {
                                continue;
                            }
                            let mut p = crate::particles::Particle::new(
                                kg,
                                Vec3::new(cx, cy, cz),
                                Vec3::ZERO,
                            )
                            .with_mat(&self.db,material.index())?
                            .with_liq(liquid);

                            p.temp_c = temperature;
                            self.particles.push(p);
                        }
                    }
                }
                self.rebuild_voxels_from_particles();
                self.ledger.added_kg += mass_kg;
                Ok(())
            }
            Edit::Remove { region } => {
                self.pressure.clear();
                self.ledger.taken_kg += self.drop_particles_in(region);
                self.rebuild_voxels_from_particles();
                Ok(())
            }
            Edit::Source {
                region,
                material,
                rate_kg_s,
            } => {
                if !rate_kg_s.is_finite() || *rate_kg_s < 0.0 {
                    return Err(Error::NonFinite("rate".into()));
                }
                if material.generation() != 1 {
                    return Err(Error::StaleHandle(*material));
                }
                let def=self.db.resolve(material.index()).ok_or(Error::StaleHandle(*material))?;
                if self
                    .liquid_box
                    .is_some_and(|b| !b.contains(region.center()) || def.composition.phase.liquid != 1.0 || !def.incompressible_melt)
                {
                    return Err(Error::Unsupported(
                        "liquid box requires a liquid source inside the domain".into(),
                    ));
                }
                self.pending_source.push((*region, *material, *rate_kg_s));
                Ok(())
            }
            Edit::Sink {
                region,
                material,
                rate_kg_s,
            } => {
                if !rate_kg_s.is_finite() || *rate_kg_s < 0.0 {
                    return Err(Error::NonFinite("rate".into()));
                }
                if material.generation() != 1 || self.db.resolve(material.index()).is_none()
                {
                    return Err(Error::StaleHandle(*material));
                }
                self.pending_sink.push((*region, *material, *rate_kg_s));
                Ok(())
            }
            Edit::ForceField { region, accel } => {
                if region.min.x > region.max.x
                    || region.min.y > region.max.y
                    || region.min.z > region.max.z
                {
                    return Err(Error::Invalid(region.center()));
                }
                if !accel.is_finite() {
                    return Err(Error::NonFinite("accel".into()));
                }
                self.pending_fields.push((*region, *accel));
                Ok(())
            }
            Edit::Heat { region, watts } => {
                if !watts.is_finite() {
                    return Err(Error::NonFinite("watts".into()));
                }
                self.pending_heat.push((*region, *watts));
                Ok(())
            }
            Edit::SpawnBody {
                pose,
                size,
                mass_kg,
                mu,
            } => {
                if !pose.is_finite()
                    || !size.is_finite()
                    || size.x <= 0.0
                    || size.y <= 0.0
                    || size.z <= 0.0
                    || *mu < 0.0
                    || !mass_kg.is_finite()
                    || *mass_kg <= 0.0
                    || !mu.is_finite()
                {
                    return Err(Error::NonFinite("body".into()));
                }
                let h = Handle::new(self.next_body, self.body_gen);
                self.next_body = self.next_body.checked_add(1).ok_or(Error::Invalid(*pose))?;
                self.bodies.insert(
                    h,
                    BodyState {
                        pose: *pose,
                        size: *size,
                        mass_kg: *mass_kg,
                        vel: Vec3::ZERO,
                        push: Vec3::ZERO,
                        mu: *mu,
                        rot: Vec3::ZERO,
                        vel_ang: Vec3::ZERO,
                    },
                );
                Ok(())
            }
            Edit::SetBodyPush { body, force } => {
                if !force.is_finite() {
                    return Err(Error::Invalid(*force));
                }
                if let Some(b) = self.bodies.get_mut(body) {
                    b.push = *force;
                    Ok(())
                } else {
                    Err(Error::StaleHandle(*body))
                }
            }
            Edit::SetBodyFriction { body, mu } => {
                if *mu < 0.0 || !mu.is_finite() {
                    return Err(Error::NonFinite("mu".into()));
                }
                if let Some(b) = self.bodies.get_mut(body) {
                    b.mu = *mu;
                    Ok(())
                } else {
                    Err(Error::StaleHandle(*body))
                }
            }
            Edit::SetWeather { .. } => Err(Error::Unsupported(
                "weather forcing requires physical fluxes".into(),
            )),
        }
    }
    fn step(&mut self, dt: f64) -> Result<bool> {
        if !dt.is_finite() {
            return Err(Error::NonFinite("dt".into()));
        }
        if dt <= 0.0 {
            return Err(Error::Invalid(Vec3::ZERO));
        }
        if let Some(b) = self.liquid_box {
            if self
                .particles
                .iter()
                .any(|p| !p.uses_projection(&self.db) || !b.contains(p.pos))
                || self
                    .pending_source
                    .iter()
                    .any(|(r, _, _)| !b.contains(r.center()))
            {
                return Err(Error::Unsupported(
                    "liquid box requires contained, fully liquid matter".into(),
                ));
            }
        }
        self.pressure.clear();
        for (region, mat, rate) in self.pending_source.drain(..) {
            let kg = rate * dt;
            if kg == 0.0 {
                continue;
            }
            // Distribute over the grid cells the region overlaps —
            // one particle per clipped cell, mass proportional to
            // clipped volume — mirroring AddMatter's spatial
            // distribution. (Was: a single particle at the region
            // center regardless of region size, a point injection.)
            let lo = region.min;
            let hi = region.max;
            let span = hi.sub(lo);
            let volume = span.x * span.y * span.z;
            if !volume.is_finite() || volume <= 0.0 {
                let p = crate::particles::Particle::new(kg, region.center(), Vec3::ZERO)
                    .with_mat(&self.db, mat.index())?;
                self.particles.push(p);
                self.ledger.source_kg += kg;
                continue;
            }
            let x0 = (lo.x / self.cell).floor() as i32;
            let x1 = (hi.x / self.cell).ceil() as i32;
            let y0 = (lo.y / self.cell).floor() as i32;
            let y1 = (hi.y / self.cell).ceil() as i32;
            let z0 = (lo.z / self.cell).floor() as i32;
            let z1 = (hi.z / self.cell).ceil() as i32;
            for x in x0..x1 {
                for y in y0..y1 {
                    for z in z0..z1 {
                        let clip = |i: i32, l: f64, h: f64| {
                            let a = l.max(i as f64 * self.cell);
                            let b = h.min((i as f64 + 1.0) * self.cell);
                            ((a + b) * 0.5, b - a)
                        };
                        let (cx, dx) = clip(x, lo.x, hi.x);
                        let (cy, dy) = clip(y, lo.y, hi.y);
                        let (cz, dz) = clip(z, lo.z, hi.z);
                        let m = kg * (dx * dy * dz / volume);
                        if m <= 0.0 {
                            continue;
                        }
                        let p = crate::particles::Particle::new(
                            m,
                            Vec3::new(cx, cy, cz),
                            Vec3::ZERO,
                        )
                        .with_mat(&self.db, mat.index())?;
                        self.particles.push(p);
                    }
                }
            }
            self.ledger.source_kg += kg;
        }
        for (region, mat, rate) in self.pending_sink.drain(..) {
            let mut remaining = rate * dt;
            for p in self.particles.iter_mut().filter(|p| region.contains(p.pos)) {
                if remaining <= 0.0 {
                    break;
                }
                if p.mat == mat.index() && mat.generation() == 1 {
                    let kg = remaining.min(p.mass);
                    p.mass -= kg;
                    remaining -= kg;
                    self.ledger.sink_kg += kg;
                }
            }
        }
        self.particles.retain(|p| p.mass > 0.0);
        let mut heating = vec![0.; self.particles.len()];
        for (region, watts) in self.pending_heat.drain(..) {
            let selected = self.particles.iter().filter(|p| region.contains(p.pos));
            if selected
                .clone()
                .any(|p| ThermalLaw::for_index(&self.db,p.mat).is_none())
            {
                self.queue.push(Event::Refused {
                    reason: "heat capacity unavailable for selected matter".into(),
                });
                continue;
            }
            let mass: f64 = selected.map(|p| p.mass).sum();
            if mass > 0. {
                for (p, q) in self.particles.iter().zip(&mut heating) {
                    if region.contains(p.pos) {
                        *q += watts * dt / mass;
                    }
                }
                self.ledger.heat_in_j += watts * dt;
            }
        }
        for (p, q) in self.particles.iter_mut().zip(heating) {
            let model = self.responses.get(&p.mat).copied();
            if q != 0. || model.is_some() {
                if let Some(law) = ThermalLaw::for_index(&self.db,p.mat) {
                    let elastic = p.elastic_parameters(&self.db);
                    law.advance(p, q, dt, model, elastic);
                }
            }
            let mut a = self.gravity;
            for (r, f) in &self.pending_fields {
                if r.contains(p.pos) {
                    a = a.add(*f);
                }
            }
            p.vel = p.vel.add(a.scale(dt));
        }
        self.pending_fields.clear();
        self.step_mpm(dt);
        let converged = self.projection_errors.0 <= 1e-8 && self.projection_errors.1 <= 1e-7;
        let buoy = self.fluid_coupling(dt);
        let mut keys: Vec<_> = self.bodies.keys().copied().collect();
        keys.sort_by_key(|h| h.index());
        for h in keys {
            let b = self.bodies.get_mut(&h).unwrap();
            // A body can receive several impulses per step
            // (Archimedes + drag, plus the N4 traction
            // difference); ALL of them apply. (Before N4 the
            // coupling produced exactly one per body and a
            // find() was equivalent; with two, find() silently
            // dropped the second while its fluid reaction still
            // applied - a momentum leak the budget gates caught.)
            for (_, j, at) in buoy.iter().filter(|(bh, _, _)| *bh == h) {
                b.apply_impulse_at(*j, *at);
            }
            let dv = self.gravity.add(b.push.scale(1.0 / b.mass_kg)).scale(dt);
            let travel = b.vel.add(dv.scale(0.5)).scale(dt);
            b.vel = b.vel.add(dv);
            let contact = self
                .rigid_plane
                .and_then(|(point, n)| b.plane_impulse(point, n, travel));
            if let Some((impulse, stuck)) = contact {
                self.queue.push(Event::Contact {
                    body: h,
                    impulse,
                    stuck,
                });
                b.pose = b.pose.add(b.vel.scale(dt));
            } else {
                b.pose = b.pose.add(travel);
            }
            b.rot = b.rot.add(b.vel_ang.scale(dt));
        }
        Ok(converged
            && self
                .particles
                .iter()
                .all(|p| p.pos.is_finite() && p.vel.is_finite()))
    }
    fn drain_events(&mut self) -> Vec<Event> {
        std::mem::take(&mut self.queue)
    }
    fn point_query(&self, at: Vec3) -> Option<Sample> {
        let k = self.vox(at);
        let v = self.voxels.get(&k)?;
        Some(Sample {
            material: v.material,
            density_kg_m3: v.density,
            celsius: Some(v.temp_c),
            frozen_frac: Some(1.0 - v.phase_liquid),
            porosity: Some(v.porosity),
            velocity: Some(v.velocity),
            is_air: false,
        })
    }
    fn region_query(&self, r: Aabb) -> Vec<Sample> {
        let x0 = (r.min.x / self.cell).floor() as i32;
        let x1 = (r.max.x / self.cell).ceil() as i32;
        let y0 = (r.min.y / self.cell).floor() as i32;
        let y1 = (r.max.y / self.cell).ceil() as i32;
        let z0 = (r.min.z / self.cell).floor() as i32;
        let z1 = (r.max.z / self.cell).ceil() as i32;
        let mut out = vec![];
        for x in x0..x1 {
            for y in y0..y1 {
                for z in z0..z1 {
                    if let Some(v) = self.voxels.get(&VoxelCoord { x, y, z }) {
                        out.push(Sample {
                            material: v.material,
                            density_kg_m3: v.density,
                            celsius: Some(v.temp_c),
                            frozen_frac: Some(1.0 - v.phase_liquid),
                            porosity: Some(v.porosity),
                            velocity: Some(v.velocity),
                            is_air: false,
                        });
                    }
                }
            }
        }
        out
    }
    fn handle_alive(&self, h: Handle) -> bool {
        self.bodies.contains_key(&h)
    }
    fn inventory_kg(&self) -> f64 {
        self.raw_inventory_kg()
    }
    fn ledger(&self) -> Ledger {
        self.ledger.clone()
    }
    fn snapshot_blob(&self) -> Vec<u8> {
        let mut out = b"MBP6".to_vec();
        out.extend_from_slice(&self.signature);
        out.extend_from_slice(&self.cell.to_le_bytes());
        out.extend_from_slice(&self.ledger.added_kg.to_le_bytes());
        out.extend_from_slice(&self.ledger.taken_kg.to_le_bytes());
        out.extend_from_slice(&self.ledger.source_kg.to_le_bytes());
        out.extend_from_slice(&self.ledger.sink_kg.to_le_bytes());
        out.extend_from_slice(&self.ledger.heat_in_j.to_le_bytes());
        out.extend_from_slice(&self.next_body.to_le_bytes());
        out.extend_from_slice(&self.body_gen.to_le_bytes());
        out.extend_from_slice(&(self.bodies.len() as u32).to_le_bytes());
        let mut bs: Vec<(Handle, BodyState)> =
            self.bodies.iter().map(|(h, b)| (*h, b.clone())).collect();
        bs.sort_by_key(|(h, _)| h.index());
        for (h, b) in bs {
            out.extend_from_slice(&h.index().to_le_bytes());
            out.extend_from_slice(&h.generation().to_le_bytes());
            out.extend_from_slice(&b.pose.x.to_le_bytes());
            out.extend_from_slice(&b.pose.y.to_le_bytes());
            out.extend_from_slice(&b.pose.z.to_le_bytes());
            out.extend_from_slice(&b.size.x.to_le_bytes());
            out.extend_from_slice(&b.size.y.to_le_bytes());
            out.extend_from_slice(&b.size.z.to_le_bytes());
            out.extend_from_slice(&b.mass_kg.to_le_bytes());
            out.extend_from_slice(&b.vel.x.to_le_bytes());
            out.extend_from_slice(&b.vel.y.to_le_bytes());
            out.extend_from_slice(&b.vel.z.to_le_bytes());
            out.extend_from_slice(&b.push.x.to_le_bytes());
            out.extend_from_slice(&b.push.y.to_le_bytes());
            out.extend_from_slice(&b.push.z.to_le_bytes());
            out.extend_from_slice(&b.mu.to_le_bytes());
            out.extend_from_slice(&b.rot.x.to_le_bytes());
            out.extend_from_slice(&b.rot.y.to_le_bytes());
            out.extend_from_slice(&b.rot.z.to_le_bytes());
            out.extend_from_slice(&b.vel_ang.x.to_le_bytes());
            out.extend_from_slice(&b.vel_ang.y.to_le_bytes());
            out.extend_from_slice(&b.vel_ang.z.to_le_bytes());
        }
        // Authoritative particle state: mass, position, velocity, F, Fp, pbar, material, phase, thermals.
        out.extend_from_slice(&(self.particles.len() as u32).to_le_bytes());
        for p in &self.particles {
            out.extend_from_slice(&p.mass.to_le_bytes());
            out.extend_from_slice(&p.pos.x.to_le_bytes());
            out.extend_from_slice(&p.pos.y.to_le_bytes());
            out.extend_from_slice(&p.pos.z.to_le_bytes());
            out.extend_from_slice(&p.vel.x.to_le_bytes());
            out.extend_from_slice(&p.vel.y.to_le_bytes());
            out.extend_from_slice(&p.vel.z.to_le_bytes());
            for i in 0..3 {
                for j in 0..3 {
                    out.extend_from_slice(&p.f[i][j].to_le_bytes());
                }
            }
            for i in 0..3 {
                for j in 0..3 {
                    out.extend_from_slice(&p.fp[i][j].to_le_bytes());
                }
            }
            out.extend_from_slice(&p.pbar.to_le_bytes());
            out.extend_from_slice(&p.dmg.to_le_bytes());
            for i in 0..3 {
                for j in 0..3 {
                    out.extend_from_slice(&p.c[i][j].to_le_bytes());
                }
            }
            out.extend_from_slice(&p.mat.to_le_bytes());
            out.extend_from_slice(&p.liq.to_le_bytes());
            out.extend_from_slice(&p.temp_c.to_le_bytes());
            out.extend_from_slice(&p.porc.to_le_bytes());
        }
        fn vector(out: &mut Vec<u8>, v: Vec3) {
            for x in [v.x, v.y, v.z] {
                out.extend_from_slice(&x.to_le_bytes());
            }
        }
        // Last solved pressure is observable before the next step, but never a warm start.
        out.extend_from_slice(&self.projection_errors.0.to_le_bytes());
        out.extend_from_slice(&self.projection_errors.1.to_le_bytes());
        let mut samples: Vec<_> = self.pressure.iter().collect();
        samples.sort_by_key(|(k, _)| (k.x, k.y, k.z));
        out.extend_from_slice(&(samples.len() as u32).to_le_bytes());
        for (k, p) in samples {
            for a in [k.x, k.y, k.z] {
                out.extend_from_slice(&a.to_le_bytes());
            }
            out.extend_from_slice(&p.to_le_bytes());
        }
        out.extend_from_slice(&(self.responses.len() as u32).to_le_bytes());
        for (id, (response, pressure)) in &self.responses {
            out.extend_from_slice(&id.to_le_bytes());
            let tau = match response {
                PhaseResponse::Equilibrium => 0.,
                PhaseResponse::Relaxation { seconds } => *seconds,
            };
            out.extend_from_slice(&tau.to_le_bytes());
            out.extend_from_slice(&pressure.to_le_bytes());
        }
        vector(&mut out, self.gravity);
        out.push(self.liquid_box.is_some() as u8);
        if let Some(b) = self.liquid_box {
            vector(&mut out, b.min);
            vector(&mut out, b.max);
        }
        out.push(self.rigid_plane.is_some() as u8);
        if let Some((point, normal)) = self.rigid_plane {
            vector(&mut out, point);
            vector(&mut out, normal);
        }
        for n in [
            self.pending_fields.len(),
            self.pending_heat.len(),
            self.pending_source.len(),
            self.pending_sink.len(),
        ] {
            out.extend_from_slice(&(n as u32).to_le_bytes());
        }
        for &(r, a) in &self.pending_fields {
            vector(&mut out, r.min);
            vector(&mut out, r.max);
            vector(&mut out, a);
        }
        for &(r, w) in &self.pending_heat {
            vector(&mut out, r.min);
            vector(&mut out, r.max);
            out.extend_from_slice(&w.to_le_bytes());
        }
        for &(r, h, w) in self.pending_source.iter().chain(&self.pending_sink) {
            vector(&mut out, r.min);
            vector(&mut out, r.max);
            out.extend_from_slice(&h.index().to_le_bytes());
            out.extend_from_slice(&h.generation().to_le_bytes());
            out.extend_from_slice(&w.to_le_bytes());
        }
        // Budget counters (behavior v9): cumulative boundary and
        // projection impulses persist across snapshots so a
        // restored run keeps its budget ledger.
        vector(&mut out, self.boundary_impulse);
        out.extend_from_slice(&self.boundary_energy_j.to_le_bytes());
        vector(&mut out, self.projection_impulse);
        out.extend_from_slice(&self.plastic_dissipation_j.to_le_bytes());
        out.extend_from_slice(&self.damage_dissipation_j.to_le_bytes());
        out
    }
    fn restore(&mut self, blob: &[u8]) -> Result<()> {
        let mut candidate = Self::empty(self.cell,self.db.clone(),self.signature.clone(),self.gravity);
        candidate.decode_state(blob)?;
        *self = candidate;
        Ok(())
    }
}
impl VolumetricSparse {
    fn decode_state(&mut self, blob: &[u8]) -> Result<()> {
        struct R<'a> {
            b: &'a [u8],
            off: usize,
        }
        impl<'a> R<'a> {
            fn u32(&mut self) -> Result<u32> {
                self.b
                    .get(self.off..self.off + 4)
                    .map(|s| {
                        let v = u32::from_le_bytes(s.try_into().unwrap());
                        self.off += 4;
                        v
                    })
                    .ok_or_else(|| Error::Snapshot("truncated".into()))
            }
            fn vector(&mut self) -> Result<Vec3> {
                Ok(Vec3::new(self.f()?, self.f()?, self.f()?))
            }
            fn region(&mut self) -> Result<Aabb> {
                Ok(Aabb::new(self.vector()?, self.vector()?))
            }
            fn f(&mut self) -> Result<f64> {
                self.b
                    .get(self.off..self.off + 8)
                    .map(|s| {
                        let v = f64::from_le_bytes(s.try_into().unwrap());
                        self.off += 8;
                        v
                    })
                    .filter(|x| x.is_finite())
                    .ok_or_else(|| Error::Snapshot("truncated".into()))
            }
        }
        if !blob.starts_with(b"MBP6") {
            return Err(Error::Snapshot("backend version".into()));
        }
        if !blob[4..].starts_with(&self.signature){return Err(Error::Snapshot("material database mismatch".into()));}
        let mut r = R { b: blob, off: 4+self.signature.len() };
        self.cell = r.f()?;
        if self.cell <= 0.0 {
            return Err(Error::Snapshot("cell".into()));
        }
        self.ledger.added_kg = r.f()?;
        self.ledger.taken_kg = r.f()?;
        self.ledger.source_kg = r.f()?;
        self.ledger.sink_kg = r.f()?;
        self.ledger.heat_in_j = r.f()?;
        self.next_body = r.u32()?;
        self.body_gen = r.u32()?;
        if self.body_gen == 0 {
            return Err(Error::Snapshot("body generation".into()));
        }
        let nb = r.u32()? as usize;
        if nb > r.b.len().saturating_sub(r.off) / 168 {
            return Err(Error::Snapshot("body count absurd".into()));
        }
        self.bodies.clear();
        for _ in 0..nb {
            let h = Handle::new(r.u32()?, r.u32()?);
            let pose = Vec3::new(r.f()?, r.f()?, r.f()?);
            let size = Vec3::new(r.f()?, r.f()?, r.f()?);
            let mass_kg = r.f()?;
            let vel = Vec3::new(r.f()?, r.f()?, r.f()?);
            let push = Vec3::new(r.f()?, r.f()?, r.f()?);
            let mu = r.f()?;
            let rot = Vec3::new(r.f()?, r.f()?, r.f()?);
            let vel_ang = Vec3::new(r.f()?, r.f()?, r.f()?);
            if mass_kg <= 0.0 || mu < 0.0 || size.x <= 0.0 || size.y <= 0.0 || size.z <= 0.0 {
                return Err(Error::Snapshot("body mass".into()));
            }
            self.bodies.insert(
                h,
                BodyState {
                    pose,
                    size,
                    mass_kg,
                    vel,
                    push,
                    mu,
                    rot,
                    vel_ang,
                },
            );
            if h.generation() != self.body_gen || h.index() >= self.next_body {
                return Err(Error::Snapshot("body index".into()));
            }
        }

        self.particles.clear();
        {
            let npp = r.u32()? as usize;
            if npp > r.b.len().saturating_sub(r.off) / 308 {
                return Err(Error::Snapshot("particle count absurd".into()));
            }
            for _ in 0..npp {
                let mass = r.f()?;
                let pos = Vec3::new(r.f()?, r.f()?, r.f()?);
                let vel = Vec3::new(r.f()?, r.f()?, r.f()?);
                let mut f = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        f[i][j] = r.f()?;
                    }
                }
                let mut fp = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        fp[i][j] = r.f()?;
                    }
                }
                let pbar = r.f()?;
                let dmg = r.f()?;
                let mut cap = [[0.0; 3]; 3];
                for i in 0..3 {
                    for j in 0..3 {
                        cap[i][j] = r.f()?;
                    }
                }
                let mat = r.u32()?;
                let liq = r.f()?;
                let temp_c = r.f()?;
                let porc = r.f()?;
                if self.db.resolve(mat).is_none()
                    || mass <= 0.0
                    || temp_c <= -273.15
                    || !(0.0..=1.0).contains(&liq)
                    || !(0.0..=1.0).contains(&porc)
                    || pbar < 0.0
                    || !(0.0..=1.0).contains(&dmg)
                    || cap.iter().flatten().any(|x| !x.is_finite())
                    || [pos.x, pos.y, pos.z]
                        .iter()
                        .any(|x| (x / self.cell).abs() > i32::MAX as f64 - 2.0)
                {
                    return Err(Error::Snapshot("particle inventory or position".into()));
                }
                let mut p = crate::particles::Particle::new(mass, pos, vel)
                    .with_mat(&self.db,mat)?
                    .with_liq(liq);
                p.f = f;
                p.fp = fp;
                p.pbar = pbar;
                p.dmg = dmg;
                p.c = cap;
                p.temp_c = temp_c;
                p.porc = porc;
                self.particles.push(p);
            }
        }
        self.projection_errors = (r.f()?, r.f()?);
        let count = r.u32()? as usize;
        if count > self.particles.len() {
            return Err(Error::Snapshot("pressure count".into()));
        }
        for _ in 0..count {
            let k = VoxelCoord {
                x: r.u32()? as i32,
                y: r.u32()? as i32,
                z: r.u32()? as i32,
            };
            if self.pressure.insert(k, r.f()?).is_some() {
                return Err(Error::Snapshot("duplicate pressure".into()));
            }
        }
        for _ in 0..r.u32()? {
            let id = r.u32()?;
            let tau = r.f()?;
            let response = if tau == 0. {
                PhaseResponse::Equilibrium
            } else {
                PhaseResponse::Relaxation { seconds: tau }
            };
            if self.responses.contains_key(&id) {
                return Err(Error::Snapshot("duplicate kinetics".into()));
            }
            self.set_phase_response(Handle::new(id, 1), response, r.f()?)
                .map_err(|_| Error::Snapshot("invalid kinetics".into()))?;
        }
        self.gravity = r.vector()?;
        match blob.get(r.off) {
            Some(0) => r.off += 1,
            Some(1) => {
                r.off += 1;
                self.set_liquid_box(r.region()?)?;
            }
            _ => return Err(Error::Snapshot("liquid domain".into())),
        }
        match blob.get(r.off) {
            Some(0) => r.off += 1,
            Some(1) => {
                r.off += 1;
                let point = r.vector()?;
                let normal = r.vector()?;
                if (normal.norm() - 1.0).abs() > 1e-12 {
                    return Err(Error::Snapshot("plane normal".into()));
                }
                self.rigid_plane = Some((point, normal));
            }
            _ => return Err(Error::Snapshot("plane".into())),
        }
        let counts = [r.u32()?, r.u32()?, r.u32()?, r.u32()?];
        for _ in 0..counts[0] {
            self.pending_fields.push((r.region()?, r.vector()?));
        }
        for _ in 0..counts[1] {
            self.pending_heat.push((r.region()?, r.f()?));
        }
        for (list, n) in [
            (&mut self.pending_source, counts[2]),
            (&mut self.pending_sink, counts[3]),
        ] {
            for _ in 0..n {
                let region = r.region()?;
                let h = Handle::new(r.u32()?, r.u32()?);
                let rate = r.f()?;
                if rate < 0.0 || h.generation() != 1 || self.db.resolve(h.index()).is_none()
                {
                    return Err(Error::Snapshot("negative rate".into()));
                }
                list.push((region, h, rate));
            }
        }
        self.boundary_impulse = r.vector()?;
        self.boundary_energy_j = r.f()?;
        self.projection_impulse = r.vector()?;
        self.plastic_dissipation_j = r.f()?;
        self.damage_dissipation_j = r.f()?;
        if r.off != blob.len() {
            return Err(Error::Snapshot("trailing bytes".into()));
        }
        self.rebuild_voxels_from_particles();
        Ok(())
    }
}

impl BodyState {
    /// Apply an impulse at a world-space point: linear response plus
    /// angular response through the box inertia tensor (same axes and
    /// inertia formulas as plane_impulse).
    fn apply_impulse_at(&mut self, impulse: Vec3, at: Vec3) {
        let (sx, cx) = self.rot.x.sin_cos();
        let (sy, cy) = self.rot.y.sin_cos();
        let (sz, cz) = self.rot.z.sin_cos();
        let axes = [
            Vec3::new(cz * cy, sz * cy, -sy),
            Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
            Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
        ];
        let lengths = [self.size.x, self.size.y, self.size.z];
        let mass = self.mass_kg;
        let r = at.sub(self.pose);
        let ang = {
            let v = r.cross(impulse);
            let mut w = Vec3::ZERO;
            for i in 0..3 {
                let inertia =
                    mass * (lengths[(i + 1) % 3].powi(2) + lengths[(i + 2) % 3].powi(2)) / 12.0;
                w = w.add(axes[i].scale(v.dot(axes[i]) / inertia));
            }
            w
        };
        self.vel = self.vel.add(impulse.scale(1.0 / mass));
        self.vel_ang = self.vel_ang.add(ang);
    }
    // Single contact at the centroid of the supporting feature. First-order
    // speculative contact, zero restitution. No positional projection.
    fn plane_impulse(&mut self, point: Vec3, n: Vec3, travel: Vec3) -> Option<(Vec3, bool)> {
        let (sx, cx) = self.rot.x.sin_cos();
        let (sy, cy) = self.rot.y.sin_cos();
        let (sz, cz) = self.rot.z.sin_cos();
        let axes = [
            Vec3::new(cz * cy, sz * cy, -sy),
            Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
            Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
        ];
        let lengths = [self.size.x, self.size.y, self.size.z];
        let mut r = Vec3::ZERO;
        for (axis, l) in axes.iter().zip(lengths) {
            let d = axis.dot(n);
            if d != 0.0 {
                r = r.sub(axis.scale(0.5 * l * d.signum()));
            }
        }
        if self.pose.add(travel).add(r).sub(point).dot(n) > 0.0 {
            return None;
        }
        let mass = self.mass_kg;
        let inv_inertia = |v: Vec3| {
            let mut w = Vec3::ZERO;
            for i in 0..3 {
                let inertia =
                    mass * (lengths[(i + 1) % 3].powi(2) + lengths[(i + 2) % 3].powi(2)) / 12.0;
                w = w.add(axes[i].scale(v.dot(axes[i]) / inertia));
            }
            w
        };
        let inv_mass = |d: Vec3| 1.0 / mass + d.dot(inv_inertia(r.cross(d)).cross(r));
        let vn = self.vel.add(self.vel_ang.cross(r)).dot(n);
        if vn >= 0.0 {
            return None;
        }
        let jn = -vn / inv_mass(n);
        let normal = n.scale(jn);
        let after = self
            .vel
            .add(normal.scale(1.0 / mass))
            .add(self.vel_ang.add(inv_inertia(r.cross(normal))).cross(r));
        let slip = after.sub(n.scale(after.dot(n)));
        let speed = slip.norm();
        let mut impulse = normal;
        let mut stuck = true;
        if speed > 0.0 {
            let t = slip.scale(1.0 / speed);
            let stop = speed / inv_mass(t);
            stuck = stop <= self.mu * jn;
            impulse = normal.sub(t.scale(stop.min(self.mu * jn)));
        }
        self.vel = self.vel.add(impulse.scale(1.0 / mass));
        self.vel_ang = self.vel_ang.add(inv_inertia(r.cross(impulse)));
        Some((impulse, stuck))
    }
}

#[test]
fn stress_ablation_changes_relative_motion() {
    let run = |stress| {
        let mut v = VolumetricSparse::new(1.);
        v.set_gravity(Vec3::ZERO);
        v.apply_edit(&Edit::AddMatter {
            region: Aabb::new(Vec3::ZERO, Vec3::new(2., 1., 1.)),
            material: Handle::new(1, 1),
            mass_kg: 4000.,
            temp_c: None,
            phase: Some(0.),
        })
        .unwrap();
        v.particles[0].vel.x = 0.1;
        v.integrate_points(0.001, stress);
        let t = v.matter_totals();
        assert!((t.momentum.x - 200.).abs() < 1e-9);
        assert!((t.angular_momentum.y - 100.).abs() < 1e-9);
        v.particles()[0].vel.x - v.particles()[1].vel.x
    };
    let loaded = run(true);
    let disabled = run(false);
    println!("relative velocity {loaded} vs {disabled}");
    assert!(loaded < disabled - 1e-8);
}

#[cfg(test)]
mod f3_shear_gate {
    use super::*;
    use crate::particles::Particle;

    /// Steady-shear gate for the F gradient (review finding F3,
    /// RESOLVED BY MEASUREMENT 2026-12-26): a 13^3 snow lattice with
    /// imposed v_x = 0.5 * (z - z_c) must accumulate
    /// F[0][2] = 0.5 * t. The gradient in integrate_points subtracts
    /// p.vel node-wise, which LOOKS like a FLIP-increment gradient;
    /// because the kernel gradients sum to zero over the complete
    /// stencil, it is exactly the full grid gradient. Measured:
    /// 0.004199 vs analytic 0.004167 after 1 step, 0.050387 vs
    /// 0.05 after 12 steps (<1% high).
    ///
    /// Apparatus requirements, also measured: the cloud must extend
    /// >= 1 cell beyond the sampled particle's support in every
    /// direction. An unpadded 9^3 cloud reads 86% of the analytic
    /// gradient and a 3^3 cloud 34% — one-sided P2G coverage near a
    /// free surface biases nodal velocities, a real resolution
    /// limitation of the linear kernel, distinct from the F3 claim.
    /// Particles at exact node coordinates lose the zero-weight half
    /// of their stencil (measure-zero; AddMatter spawns at cell
    /// centers, which are safe).
    fn shear_block() -> VolumetricSparse {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..13 {
            for j in 0..13 {
                for k in 0..13 {
                    let pos = Vec3::new(
                        0.83 + 0.3 * i as f64,
                        0.83 + 0.3 * j as f64,
                        0.83 + 0.3 * k as f64,
                    );
                    let p = Particle::new(25.0, pos, Vec3::new(0.5 * (pos.z - 2.63), 0.0, 0.0))
                        .with_mat(v.materials(), 5)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v
    }

    #[test]
    fn f3_f_evolves_with_full_velocity_gradient() {
        let dt = 1.0 / 120.0;
        let center = 6 * 169 + 6 * 13 + 6;
        let mut v = shear_block();
        v.step_mpm(dt);
        let f1 = v.particles[center].f[0][2];
        assert!(
            (f1 - 0.5 * dt).abs() < 0.05 * 0.5 * dt,
            "1-step shear: F[0][2] {f1:.6} vs analytic {:.6}",
            0.5 * dt
        );
        let mut v = shear_block();
        for _ in 0..12 {
            v.step_mpm(dt);
        }
        let f12 = v.particles[center].f[0][2];
        assert!(
            (f12 - 0.05).abs() < 0.05 * 0.05,
            "12-step shear: F[0][2] {f12:.6} vs analytic 0.05"
        );
    }
}

#[cfg(test)]
mod f4_hardening_gate {
    use super::*;
    use crate::particles::Particle;

    /// F4 gate: hardening must come from material DATA, not a
    /// hardcoded 0.0 at the call site. Measured context (2026-12-26):
    /// in the Earth preset, moduli and yield live on DISJOINT
    /// materials — sand (wire 1) has Young's modulus + Poisson ratio
    /// but no yield fact; mud/lava/snow have yield but no moduli —
    /// so the production return-mapping path currently engages for
    /// NO Earth material. This gate therefore uses sand plus an
    /// explicit yield fact (the engine is general-purpose; the gate
    /// tests its data path): with a hardening_modulus fact added,
    /// repeated shear must accumulate plastic strain more slowly
    /// because the effective yield grows with pbar.
    fn shear_pbar(hardening: Option<f64>) -> f64 {
        let mut db = crate::materials::earth_db();
        let fact = |name: &str, value: f64| crate::materials::Fact {
            name: name.to_string(),
            value,
            unit: "Pa".to_string(),
            basis: crate::materials::Basis::Assumed,
            source: Some("f4 gate fixture".to_string()),
            uncertainty: None,
            valid: None,
        };
        let sand = db.defs.iter_mut().find(|d| d.wire_id == 1).unwrap();
        // F11 gave preset sand its own yield fact; the fixture
        // overrides its VALUE (a duplicate fact name is invalid).
        if let Some(y) = sand.facts.iter_mut().find(|f| f.name == "yield_stress") {
            y.value = 5.0e4;
        } else {
            sand.facts.push(fact("yield_stress", 5.0e4));
        }
        if let Some(h) = hardening {
            sand.facts.push(fact("hardening_modulus", h));
        }
        let mut v = VolumetricSparse::with_materials(1.0, db, Vec3::ZERO).unwrap();
        let mut ps = vec![];
        for i in 0..13 {
            for j in 0..13 {
                for k in 0..13 {
                    let pos = Vec3::new(
                        0.83 + 0.3 * i as f64,
                        0.83 + 0.3 * j as f64,
                        0.83 + 0.3 * k as f64,
                    );
                    let p = Particle::new(43.2, pos, Vec3::new(0.5 * (pos.z - 2.63), 0.0, 0.0))
                        .with_mat(v.materials(), 1)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let center = 6 * 169 + 6 * 13 + 6;
        for _ in 0..24 {
            v.step_mpm(1.0 / 120.0);
        }
        v.particles[center].pbar
    }

    #[test]
    fn f4_hardening_comes_from_material_data() {
        let db = crate::materials::earth_db();
        for d in &db.defs {
            assert!(
                crate::materials::hardening_for_index(&db, d.wire_id).is_none(),
                "no Earth material should carry hardening data yet"
            );
        }
        let soft = shear_pbar(None);
        let hard = shear_pbar(Some(1.0e9));
        assert!(soft > 0.0, "apparatus must actually flow plastically (pbar {soft})");
        assert!(
            hard < 0.5 * soft,
            "hardening fact must slow plastic accumulation: with {hard} vs without {soft}"
        );
    }
}

#[cfg(test)]
mod f6_energy_gate {
    use super::*;
    use crate::particles::Particle;

    /// F6 gate: stored elastic energy is (a) visible in matter_totals
    /// and (b) thermalized — not deleted — when a phase transition
    /// completes and the constitutive state resets.
    ///
    /// Apparatus: one h2o particle (wire 4, given elastic moduli as
    /// data — the Earth preset carries none for it, see F11) with a
    /// pre-strained F (simple shear 0.05) at -5 C, melted by a known
    /// heat input. Energy closure is checked across
    /// sensible + latent + elastic via matter_totals: without the
    /// reset conversion the books would come up short by exactly the
    /// stored elastic energy (~43 kJ here).
    #[test]
    fn f6_phase_reset_thermalizes_elastic_energy() {
        let mut db = crate::materials::earth_db();
        let fact = |name: &str, value: f64, unit: &str| crate::materials::Fact {
            name: name.to_string(),
            value,
            unit: unit.to_string(),
            basis: crate::materials::Basis::Assumed,
            source: Some("f6 gate fixture".to_string()),
            uncertainty: None,
            valid: None,
        };
        let h2o = db.defs.iter_mut().find(|d| d.wire_id == 4).unwrap();
        h2o.facts.push(fact("young_modulus", 9.0e9, "Pa"));
        h2o.facts.push(fact("poisson_ratio", 0.3, "1"));
        let mut v = VolumetricSparse::with_materials(1.0, db, Vec3::ZERO).unwrap();
        let mut p = Particle::new(10.0, Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO)
            .with_mat(v.materials(), 4)
            .unwrap();
        p.liq = 0.0;
        p.temp_c = -5.0;
        p.f = [[1.0, 0.05, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        v.particles = vec![p];

        let before = v.matter_totals();
        assert!(
            before.elastic_j > 1.0e4,
            "strained particle must carry visible elastic energy, got {}",
            before.elastic_j
        );
        let e_before = before.sensible_j + before.latent_j + before.elastic_j;

        let q_kg = 400_000.0;
        let law = ThermalLaw::for_index(v.materials(), 4).unwrap();
        let elastic = v.particles[0].elastic_parameters(v.materials());
        assert!(elastic.is_some());
        law.advance(
            &mut v.particles[0],
            q_kg,
            1.0 / 120.0,
            Some((crate::thermodynamics::PhaseResponse::Equilibrium, 100_000.0)),
            elastic,
        );
        assert_eq!(v.particles[0].liq, 1.0, "particle must fully melt");
        assert_eq!(v.particles[0].f, [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]);

        let after = v.matter_totals();
        assert!(
            after.elastic_j.abs() < 1e-6,
            "elastic energy must be gone from the elastic account, got {}",
            after.elastic_j
        );
        let e_after = after.sensible_j + after.latent_j + after.elastic_j;
        let supplied = q_kg * 10.0;
        let gap = (e_after - e_before - supplied).abs();
        assert!(
            gap < 0.01 * supplied,
            "energy closure across the reset: gap {gap:.1} J on {supplied:.1} J supplied \
             (missing conversion would leave a ~{:.1} J hole)",
            before.elastic_j
        );
    }
}

#[cfg(test)]
mod f5_elastic_gate {
    use super::*;
    use crate::particles::Particle;

    /// F5 gate (replaces the retired integration-level test of the
    /// same name in tests/constitutive_gates.rs, which asserted only
    /// that F stayed finite and mass was held — it certified
    /// nothing). This is a displacement-controlled uniaxial
    /// compression test: a sand lattice (13^3, the one Earth
    /// material with elastic moduli) is driven by a re-imposed
    /// converging velocity field v_x = -(x - x_c), then by the
    /// reversed field. Measured on the current code: F00 = 0.9022
    /// under load (kinematic analytic (1 - dt)^12 = 0.9045),
    /// elastic energy 2.35 MJ stored, then F00 = 0.9975 and 97% of
    /// the energy recovered on release. The free-space version of
    /// this experiment is useless — the block bounces elastically
    /// and the signal is ~1e-4 strain — which is why the drive is
    /// re-imposed every step, as in a materials-lab load frame.
    #[test]
    fn f5_elastic_compression_and_rebound() {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..13 {
            for j in 0..13 {
                for k in 0..13 {
                    let pos = Vec3::new(
                        0.83 + 0.3 * i as f64,
                        0.83 + 0.3 * j as f64,
                        0.83 + 0.3 * k as f64,
                    );
                    let p = Particle::new(43.2, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 1)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let center = 6 * 169 + 6 * 13 + 6;
        for _ in 0..12 {
            for p in &mut v.particles {
                p.vel = Vec3::new(-1.0 * (p.pos.x - 2.63), 0.0, 0.0);
                p.c = [[-1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            }
            v.step_mpm(1.0 / 120.0);
        }
        let f00_loaded = v.particles[center].f[0][0];
        let e_loaded = v.matter_totals().elastic_j;
        assert!(
            (0.88..=0.93).contains(&f00_loaded),
            "compression: F00 {f00_loaded:.4} vs kinematic analytic 0.9045"
        );
        assert!(
            e_loaded > 1.0e6,
            "stored elastic energy under load must be large: {e_loaded:.1} J"
        );
        for _ in 0..12 {
            for p in &mut v.particles {
                p.vel = Vec3::new(1.0 * (p.pos.x - 2.63), 0.0, 0.0);
                p.c = [[1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            }
            v.step_mpm(1.0 / 120.0);
        }
        let f00_free = v.particles[center].f[0][0];
        let e_free = v.matter_totals().elastic_j;
        assert!(
            (0.99..=1.01).contains(&f00_free),
            "rebound: F00 {f00_free:.4} must return to ~1"
        );
        assert!(
            e_free < 0.10 * e_loaded,
            "rebound: elastic energy {e_free:.1} J must fall below 10% of loaded {e_loaded:.1} J"
        );
    }
}

#[cfg(test)]
mod f11_engagement_gate {
    use super::*;
    use crate::particles::Particle;

    /// F11 engagement gate: preset snow (wire 5) and preset sand
    /// (wire 1), with NO fixture facts, must accumulate plastic
    /// strain (pbar > 0) under an imposed shear — the production
    /// behavior that was impossible while moduli and yield lived
    /// on disjoint preset materials. Snow yields at 50 Pa and sand
    /// at its 500 Pa cohesion floor plus the Drucker-Prager
    /// pressure term, so a 0.5 /s shear reaches both caps quickly.
    #[test]
    fn f11_preset_snow_and_sand_accumulate_pbar() {
        for (wire, rho) in [(5u32, 300.0f64), (1, 1600.0)] {
            let mut v = VolumetricSparse::new(1.0);
            v.set_gravity(Vec3::ZERO);
            let mut ps = vec![];
            for i in 0..13 {
                for j in 0..13 {
                    for k in 0..13 {
                        let pos = Vec3::new(
                            0.83 + 0.3 * i as f64,
                            0.83 + 0.3 * j as f64,
                            0.83 + 0.3 * k as f64,
                        );
                        let p = Particle::new(
                            rho * 0.027,
                            pos,
                            Vec3::new(0.5 * (pos.z - 2.63), 0.0, 0.0),
                        )
                        .with_mat(v.materials(), wire)
                        .unwrap();
                        ps.push(p);
                    }
                }
            }
            v.particles = ps;
            for _ in 0..12 {
                v.step_mpm(1.0 / 120.0);
            }
            let max_pbar = v.particles.iter().map(|p| p.pbar).fold(0.0f64, f64::max);
            assert!(
                max_pbar > 0.0,
                "wire {wire}: preset material must plastically deform in production now (max pbar {max_pbar})"
            );
        }
    }
}

#[cfg(test)]
mod p6_elasticity_gates {
    use super::*;
    use crate::particles::Particle;

    fn lattice(wire: u32, rho: f64, n: i32, vel: impl Fn(Vec3) -> Vec3) -> VolumetricSparse {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..n {
            for j in 0..n {
                for k in 0..n {
                    let pos = Vec3::new(0.83 + 0.3 * i as f64, 0.83 + 0.3 * j as f64, 0.83 + 0.3 * k as f64);
                    let p = Particle::new(rho * 0.027, pos, vel(pos)).with_mat(v.materials(), wire).unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v
    }

    /// Objectivity: an imposed rigid rotation (Omega = 1 rad/s,
    /// 0.5 rad total) must produce (nearly) NO elastic energy —
    /// the neo-Hookean energy depends on Fe Fe^T, which a rotation
    /// leaves invariant. The deleted infinitesimal-strain helper
    /// would have scored a 0.5 rad rotation as enormous strain
    /// (its E(I) = -I defect class); this gate exists so that
    /// class of error can never return. Measured residual
    /// (2026-12-26): max elastic_j 6.6e4 J vs 2.35e6 J for the
    /// equivalent shear compression — 2.8%, from transfer blurring
    /// of the rotation field plus the truncated (I + dt grad v)
    /// update; bounded at 5% here, mechanism recorded for the
    /// transfer-fidelity work (P2). F tracks R(0.5) to < 0.006.
    #[test]
    fn p6_rigid_rotation_is_objective() {
        let c = Vec3::new(2.63, 2.63, 2.63);
        let field = |pos: Vec3| Vec3::new(-(pos.y - c.y), pos.x - c.x, 0.0);
        let mut v = lattice(1, 1600.0, 13, field);
        let dt = 1.0 / 120.0;
        let mut max_e = 0.0f64;
        for _ in 0..60 {
            for p in &mut v.particles {
                p.vel = field(p.pos);
                p.c = [[0.0, -1.0, 0.0], [1.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            }
            v.step_mpm(dt);
            max_e = max_e.max(v.matter_totals().elastic_j);
        }
        assert!(max_e < 0.05 * 2.35e6, "rotation stored {max_e} J of spurious elastic energy");
        let f = v.particles()[6 * 169 + 6 * 13 + 6].f;
        let (co, si) = (0.5f64.cos(), 0.5f64.sin());
        let r = [[co, -si, 0.0], [si, co, 0.0], [0.0, 0.0, 1.0]];
        for a in 0..3 {
            for b in 0..3 {
                assert!((f[a][b] - r[a][b]).abs() < 0.02, "F[{a}][{b}] = {} vs R {}", f[a][b], r[a][b]);
            }
        }
    }

    /// Spontaneous unloading: after displacement-controlled
    /// compression (F5 apparatus), releasing the block with zeroed
    /// velocities must let internal stress do the rebound work on
    /// its own — no imposed reversal. Measured (2026-12-26):
    /// loaded elastic 1.32e6 J (less than F5's 2.35e6 because
    /// preset sand now yields), free-run minimum 1.27e5 J (9.6%),
    /// F00 recovering 0.903 -> 0.954; the unrecovered share is
    /// plastic, as it should be.
    #[test]
    fn p6_spontaneous_unloading_rebounds() {
        let mut v = lattice(1, 1600.0, 13, |pos| Vec3::new(-1.0 * (pos.x - 2.63), 0.0, 0.0));
        let dt = 1.0 / 120.0;
        for _ in 0..12 {
            for p in &mut v.particles {
                let x = p.pos.x;
                p.vel = Vec3::new(-1.0 * (x - 2.63), 0.0, 0.0);
                p.c = [[-1.0, 0.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            }
            v.step_mpm(dt);
        }
        let ctr = 6 * 169 + 6 * 13 + 6;
        let f00_loaded = v.particles()[ctr].f[0][0];
        let e_loaded = v.matter_totals().elastic_j;
        assert!(f00_loaded < 0.93 && e_loaded > 5.0e5, "apparatus: F00 {f00_loaded}, E {e_loaded}");
        for p in &mut v.particles {
            p.vel = Vec3::ZERO;
            p.c = [[0.0; 3]; 3];
        }
        let mut min_e = f64::MAX;
        for _ in 0..240 {
            v.step_mpm(dt);
            min_e = min_e.min(v.matter_totals().elastic_j);
        }
        assert!(min_e < 0.15 * e_loaded, "spontaneous release kept {min_e} of {e_loaded} J");
        assert!(
            v.particles()[ctr].f[0][0] > f00_loaded + 0.03,
            "F00 must recover spontaneously: {} vs loaded {f00_loaded}",
            v.particles()[ctr].f[0][0]
        );
    }

    /// Energy identity: matter_totals().elastic_j equals the
    /// constitutive energy density integrated over particle
    /// volumes for a known F state — the accounting wiring
    /// (volume weighting, parameter plumbing) is exact.
    #[test]
    fn p6_elastic_energy_identity() {
        let mut v = VolumetricSparse::new(1.0);
        let mut p = Particle::new(43.2, Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO).with_mat(v.materials(), 1).unwrap();
        p.f = [[1.1, 0.02, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 1.0]];
        v.particles = vec![p];
        let (mu, lam, rho) = v.particles()[0].elastic_parameters(v.materials()).unwrap();
        let expect = crate::constitutive::elastic_energy_density(v.particles()[0].f, mu, lam) * (43.2 / rho);
        let got = v.matter_totals().elastic_j;
        assert!((got - expect).abs() < 1e-6 * expect, "totals {got} vs direct {expect}");
    }
}

#[cfg(test)]
mod p3_boundary_gate {
    use super::*;
    use crate::particles::Particle;

    /// P3: wall containment is metered. A 2 kg particle fired at
    /// the floor at 3 m/s must record exactly the impulse the wall
    /// delivered (m * dv = +6 z) and the kinetic energy it removed
    /// (9 J) in the totals — the boundary terms of the energy
    /// budget that used to vanish silently.
    #[test]
    fn p3_wall_clamp_is_metered() {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        v.set_liquid_box(Aabb::new(Vec3::ZERO, Vec3::new(2., 2., 2.))).unwrap();
        let p = Particle::new(2.0, Vec3::new(1., 1., 0.6), Vec3::new(0., 0., -3.))
            .with_mat(v.materials(), 1)
            .unwrap();
        v.particles = vec![p];
        v.step_mpm(0.25);
        let t = v.matter_totals();
        assert!((t.boundary_impulse.z - 6.0).abs() < 1e-9, "impulse {:?}", t.boundary_impulse);
        assert!((t.boundary_energy_j - 9.0).abs() < 1e-9, "energy {}", t.boundary_energy_j);
        assert_eq!(v.particles()[0].pos.z, 0.0);
        assert_eq!(v.particles()[0].vel.z, 0.0);
    }

    /// Control: motion that never touches a wall records nothing.
    #[test]
    fn p3_no_contact_no_accounting() {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        v.set_liquid_box(Aabb::new(Vec3::ZERO, Vec3::new(4., 4., 4.))).unwrap();
        let p = Particle::new(2.0, Vec3::new(2., 2., 2.), Vec3::new(0.1, 0., 0.))
            .with_mat(v.materials(), 1)
            .unwrap();
        v.particles = vec![p];
        v.step_mpm(0.25);
        let t = v.matter_totals();
        assert_eq!(t.boundary_energy_j, 0.0);
        assert_eq!(t.boundary_impulse, Vec3::ZERO);
    }
}

#[cfg(test)]
mod p5_dp_gate {
    use super::*;
    use crate::particles::Particle;

    fn lattice() -> VolumetricSparse {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..13 {
            for j in 0..13 {
                for k in 0..13 {
                    let pos = Vec3::new(0.83 + 0.3 * i as f64, 0.83 + 0.3 * j as f64, 0.83 + 0.3 * k as f64);
                    let p = Particle::new(43.2, pos, Vec3::ZERO).with_mat(v.materials(), 1).unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v
    }

    fn impose(v: &mut VolumetricSparse, field: impl Fn(Vec3) -> Vec3, grad: [[f64; 3]; 3], steps: usize) {
        let dt = 1.0 / 120.0;
        for _ in 0..steps {
            for p in &mut v.particles {
                p.vel = field(p.pos);
                // Consistent APIC state (T4): an imposed
                // velocity field is imposed with its gradient.
                p.c = grad;
            }
            v.step_mpm(dt);
        }
    }

    /// P5: yield is pressure-dependent now. Two preset-sand blocks
    /// get the same shear; the one first compressed hydrostatically
    /// (J ~ 0.74, confining pressure ~1.9 MPa, Drucker-Prager cap
    /// raised by ~2.4 MPa over the 500 Pa intercept) must
    /// accumulate far less plastic strain. Before P5 the cap was
    /// constant and both blocks yielded identically.
    #[test]
    fn p5_confining_pressure_suppresses_yield() {
        let shear = |pos: Vec3| Vec3::new(0.5 * (pos.z - 2.63), 0.0, 0.0);
        let mut a = lattice();
        impose(&mut a, shear, [[0.0, 0.0, 0.5], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], 12);
        let pbar_a: f64 = a.particles.iter().map(|p| p.pbar).sum();

        let mut b = lattice();
        impose(&mut b, |pos| Vec3::new(-2.0 * (pos.x - 2.63), -2.0 * (pos.y - 2.63), -2.0 * (pos.z - 2.63)), [[-2.0, 0.0, 0.0], [0.0, -2.0, 0.0], [0.0, 0.0, -2.0]], 6);
        impose(&mut b, shear, [[0.0, 0.0, 0.5], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]], 12);
        let pbar_b: f64 = b.particles.iter().map(|p| p.pbar).sum();

        assert!(pbar_a > 0.0, "control must yield (pbar {pbar_a})");
        assert!(
            pbar_b < 0.2 * pbar_a,
            "confined block yielded {pbar_b} vs unconfined {pbar_a} — pressure dependence missing"
        );
    }
}

#[cfg(test)]
mod p1_coupling_v2_gate {
    use super::*;
    use crate::particles::Particle;

    fn pool_with_body(rot: Vec3, pose: Vec3, size: Vec3, vel: Vec3) -> VolumetricSparse {
        let mut v = VolumetricSparse::new(0.25);
        let mut ps = vec![];
        for i in 0..16 {
            for j in 0..16 {
                for k in 0..4 {
                    let pos = Vec3::new(0.125 + 0.25 * i as f64, 0.125 + 0.25 * j as f64, 0.125 + 0.25 * k as f64);
                    let p = Particle::new(1000.0 * 0.25f64.powi(3), pos, Vec3::ZERO)
                        .with_mat(v.materials(), 4)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v.rebuild_voxels_from_particles();
        let h = Handle::new(0, 1);
        v.bodies.insert(h, BodyState {
            pose,
            size,
            mass_kg: 4000.0,
            vel,
            push: Vec3::ZERO,
            mu: 0.0,
            rot,
            vel_ang: Vec3::ZERO,
        });
        v
    }

    /// Rotation-aware displacement: a 2x2x2 m cube rotated 45 deg
    /// about z with its center exactly at the waterline displaces
    /// exactly half its volume (any plane through the center
    /// bisects a centrally symmetric body) = 4000 kg of water.
    /// The v1 axis-aligned bounds read the AABB instead and
    /// overestimate ~2.8x; this gate fails on v1 geometry.
    #[test]
    fn p1_rotated_body_displaces_true_volume() {
        let mut v = pool_with_body(
            Vec3::new(0.0, 0.0, std::f64::consts::FRAC_PI_4),
            Vec3::new(2.0, 2.0, 1.0),
            Vec3::new(2.0, 2.0, 2.0),
            Vec3::ZERO,
        );
        let out = v.fluid_coupling(0.01);
        assert_eq!(out.len(), 1);
        let (_, j, _) = out[0];
        let expect = 4000.0 * 9.81 * 0.01;
        assert!(
            (j.z - expect).abs() < 0.12 * expect,
            "rotated displacement: impulse {} vs analytic {expect}",
            j.z
        );
    }

    /// Form drag: a fully submerged 1 m cube moving at 2 m/s
    /// through still water feels F = -1/2 rho Cd A |u| u
    /// = -2000 N (Cd = 1, A = 1 m2), i.e. -20 N s over dt = 0.01,
    /// alongside the 98.1 N s buoyancy of its 1000 kg displacement.
    #[test]
    fn p1_form_drag_opposes_motion() {
        let mut v = pool_with_body(
            Vec3::ZERO,
            Vec3::new(2.0, 2.0, 0.5),
            Vec3::new(1.0, 1.0, 1.0),
            Vec3::new(2.0, 0.0, 0.0),
        );
        let out = v.fluid_coupling(0.01);
        assert_eq!(out.len(), 1);
        let (_, j, _) = out[0];
        assert!((j.x + 20.0).abs() < 4.0, "drag impulse x {} vs -20", j.x);
        assert!((j.z - 98.1).abs() < 9.81, "buoyancy z {} vs 98.1", j.z);
    }
}

#[cfg(test)]
mod p1_overlap_gate {
    use super::*;

    fn axes_for(rot: Vec3) -> [Vec3; 3] {
        let (sx, cx) = rot.x.sin_cos();
        let (sy, cy) = rot.y.sin_cos();
        let (sz, cz) = rot.z.sin_cos();
        [
            Vec3::new(cz * cy, sz * cy, -sy),
            Vec3::new(cz * sy * sx - sz * cx, sz * sy * sx + cz * cx, cy * sx),
            Vec3::new(cz * sy * cx + sz * sx, sz * sy * cx - cz * sx, cy * cx),
        ]
    }

    /// The exact clipper must reproduce the AABB formula at zero
    /// rotation (known answer), and the bisection identity at 45
    /// degrees: summing overlaps over a cell grid covering a
    /// rotated cube bisected by a plane through its center gives
    /// exactly the submerged half-volume.
    #[test]
    fn p1_overlap_matches_aabb_and_bisection() {
        // Known answer without coplanar faces: a box strictly
        // inside the cell overlaps as exactly itself.
        let clo = Vec3::new(0.0, 0.0, 0.0);
        let pose = Vec3::new(0.5, 0.5, 0.5);
        let half = Vec3::new(0.3, 0.3, 0.3);
        let (vol, cent) = VolumetricSparse::box_cell_overlap(clo, 1.0, pose, axes_for(Vec3::ZERO), half).unwrap();
        assert!((vol - 0.216).abs() < 1e-9, "vol {vol}");
        assert!((cent.x - 0.5).abs() < 1e-9 && (cent.z - 0.5).abs() < 1e-9, "cent {cent:?}");
        // And a box strictly containing the cell overlaps as the cell.
        let half = Vec3::new(2.0, 2.0, 2.0);
        let (vol, _) = VolumetricSparse::box_cell_overlap(clo, 1.0, pose, axes_for(Vec3::ZERO), half).unwrap();
        assert!((vol - 1.0).abs() < 1e-9, "vol {vol}");
        // 45-degree bisection: 2x2x2 cube at waterline z = 1 in a
        // 4x4x2 cell grid (cell 0.5): total overlap of cells below
        // the waterline region must equal half the cube (4 m3).
        let axes = axes_for(Vec3::new(0.0, 0.0, std::f64::consts::FRAC_PI_4));
        let pose = Vec3::new(2.0, 2.0, 1.0);
        let half = Vec3::new(1.0, 1.0, 1.0);
        let mut sum = 0.0;
        for i in 0..8 {
            for j in 0..8 {
                for k in 0..4 {
                    let clo = Vec3::new(0.5 * i as f64, 0.5 * j as f64, 0.5 * k as f64);
                    if let Some((v, _)) = VolumetricSparse::box_cell_overlap(clo, 0.5, pose, axes, half) {
                        sum += v;
                    }
                }
            }
        }
        // Whole-cube volume is 8; the grid covers it fully.
        assert!((sum - 8.0).abs() < 1e-6, "total overlap {sum} vs cube volume 8");
    }
}

#[cfg(test)]
mod p2_fidelity {
    use super::*;
    use crate::particles::Particle;

    /// One-step shear fidelity: impose v_x = 0.5 (z - z_c) on a
    /// snow lattice, step once, return measured F[0][2] / analytic.
    fn fidelity(n: i32, spacing: f64, padded: bool) -> f64 {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let lo = if padded { -1 } else { 0 };
        let hi = if padded { n } else { n - 1 };
        let c = 0.83 + spacing * (n as f64 - 1.0) / 2.0;
        let mut ps = vec![];
        for i in lo..=hi {
            for j in lo..=hi {
                for k in lo..=hi {
                    let pos = Vec3::new(0.83 + spacing * i as f64, 0.83 + spacing * j as f64, 0.83 + spacing * k as f64);
                    let vel = Vec3::new(0.5 * (pos.z - c), 0.0, 0.0);
                    let mut p = Particle::new(300.0 * spacing.powi(3), pos, vel).with_mat(v.materials(), 5).unwrap();
                    // Consistent APIC state (T4): the imposed
                    // field v_x = 0.5 (z - c) has gradient
                    // dv_x/dz = 0.5; C carries it from step one.
                    p.c = [[0.0, 0.0, 0.5], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let dt = 1.0 / 120.0;
        v.step_mpm(dt);
        let ctr = Vec3::new(c, c, c);
        let p = v.particles.iter().min_by(|a, b| {
            a.pos.sub(ctr).dot(a.pos.sub(ctr)).partial_cmp(&b.pos.sub(ctr).dot(b.pos.sub(ctr))).unwrap()
        }).unwrap();
        p.f[0][2] / (0.5 * dt)
    }

    /// Fidelity pins (research/gradient_fidelity.md). History:
    /// the tent-kernel PIC gradient under-read at free surfaces
    /// (0.26 @ 3^3 cloud); the N1 centroid correction improved
    /// the curve (0.46 @ 3^3); the T-cycle APIC transfer makes
    /// the one-step shear fidelity EXACT (1.0000 on every
    /// configuration, measured 2026-12-26) - provided the
    /// fixture initializes the full APIC state: the imposed
    /// velocity field AND its gradient in C, the same
    /// consistency the N6 fixtures apply to preset F/dmg.
    /// With C left at zero the first step measures the raw
    /// B-spline PIC curve instead (0.19 @ 3^3) - an
    /// inconsistent-state artifact, recorded in the study.
    /// Any transfer change must not push a pinned configuration
    /// more than 0.03 BELOW its measured value.
    #[test]
    fn p2_fidelity_curve_pinned() {
        let cases: [(i32, f64, bool, f64); 6] = [
            (3, 0.3, false, 1.0),
            (5, 0.3, false, 1.0),
            (9, 0.3, false, 1.0),
            (13, 0.3, false, 1.0),
            (9, 0.3, true, 1.0),
            (13, 0.15, false, 1.0),
        ];
        for (n, sp, pad, expect) in cases {
            let got = fidelity(n, sp, pad);
            assert!(
                got > expect - 0.03 && got < expect + 0.05,
                "fidelity drift: n={n} sp={sp} pad={pad}: {got:.4} vs pinned {expect}"
            );
        }
    }
}

#[cfg(test)]
mod n2_budgets {
    use super::*;

    /// Totals cover rigid bodies: orbital + spin angular
    /// momentum and translational + rotational kinetic energy,
    /// with the box inertia convention of apply_impulse_at.
    /// Hand-computed expectations (rot = 0, axes = identity):
    /// size (2,1,0.5), m = 100 -> I = (10.4167, 35.4167, 41.6667).
    #[test]
    fn n2_body_totals_spin_and_orbit() {
        let mut v = VolumetricSparse::new(1.0);
        v.bodies.insert(Handle::new(0, 1), BodyState {
            pose: Vec3::new(1.0, 2.0, 3.0),
            size: Vec3::new(2.0, 1.0, 0.5),
            mass_kg: 100.0,
            vel: Vec3::new(0.5, -1.0, 2.0),
            push: Vec3::ZERO,
            mu: 0.0,
            rot: Vec3::ZERO,
            vel_ang: Vec3::new(0.3, 0.0, -0.2),
        });
        let t = v.matter_totals();
        assert!((t.momentum.x - 50.0).abs() < 1e-9 && (t.momentum.y + 100.0).abs() < 1e-9 && (t.momentum.z - 200.0).abs() < 1e-9, "momentum {:?}", t.momentum);
        // orbital (700, -50, -200) + spin (3.125, 0, -8.3333)
        assert!((t.angular_momentum.x - 703.125).abs() < 1e-6, "Lx {}", t.angular_momentum.x);
        assert!((t.angular_momentum.y + 50.0).abs() < 1e-9, "Ly {}", t.angular_momentum.y);
        assert!((t.angular_momentum.z + 208.3333333).abs() < 1e-6, "Lz {}", t.angular_momentum.z);
        // KE: 262.5 translational + 1.30208 rotational
        assert!((t.kinetic_j - 263.8020833).abs() < 1e-6, "KE {}", t.kinetic_j);
        assert!((t.mass_kg - 100.0).abs() < 1e-9);
    }

    /// Budget counters persist through a snapshot round-trip
    /// (behavior v9 tail fields).
    #[test]
    fn n2_snapshot_preserves_budget_counters() {
        let mut v = VolumetricSparse::new(1.0);
        v.boundary_impulse = Vec3::new(1.5, -2.5, 3.5);
        v.boundary_energy_j = 42.25;
        v.projection_impulse = Vec3::new(-7.0, 8.0, -9.0);
        let blob = v.snapshot_blob();
        let mut w = VolumetricSparse::new(1.0);
        w.restore(&blob).unwrap();
        let t = w.matter_totals();
        assert_eq!(t.boundary_impulse, Vec3::new(1.5, -2.5, 3.5));
        assert_eq!(t.boundary_energy_j, 42.25);
        assert_eq!(t.projection_impulse, Vec3::new(-7.0, 8.0, -9.0));
    }
}

#[cfg(test)]
mod n3_plasticity {
    use super::*;
    use crate::particles::Particle;

    /// Dissipation identity: with no hardening and no pressure
    /// slope, the returned dissipation density is exactly
    /// yield0 * (pbar increment); an elastic trial dissipates 0.
    #[test]
    fn n3_dissipation_identity() {
        let ident = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let f = [[1.1, 0.2, 0.0], [0.0, 0.95, 0.0], [0.0, 0.0, 1.0]];
        let (_fp, _fe, _sig, pbar, diss) =
            crate::constitutive::return_mapping_mult_h(f, ident, 1.0e7, 2.0e7, 1.0e5, 0.0, 0.0, 0.0);
        assert!(pbar > 0.0, "apparatus must yield: pbar {pbar}");
        assert!(
            (diss - 1.0e5 * pbar).abs() < 1e-6 * 1.0e5 * pbar,
            "dissipation {diss} vs yield0 * pbar {}",
            1.0e5 * pbar
        );
        let f_small = [[1.001, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (_fp, _fe, _sig, pbar2, diss2) =
            crate::constitutive::return_mapping_mult_h(f_small, ident, 1.0e7, 2.0e7, 1.0e9, 0.0, 0.0, 0.0);
        assert_eq!(pbar2, 0.0);
        assert_eq!(diss2, 0.0);
    }

    /// Production metering: pure compression (no deviatoric
    /// trial) dissipates exactly zero; shear past the cap
    /// dissipates a positive, totals-visible amount.
    #[test]
    fn n3_dissipation_metered_in_production() {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut p = Particle::new(43.2, Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO)
            .with_mat(v.materials(), 1)
            .unwrap();
        p.f = [[0.99, 0.0, 0.0], [0.0, 0.99, 0.0], [0.0, 0.0, 0.99]];
        v.particles = vec![p];
        for _ in 0..5 {
            v.step_mpm(1.0 / 240.0);
        }
        assert_eq!(v.matter_totals().plastic_dissipation_j, 0.0);

        let mut v2 = VolumetricSparse::new(1.0);
        v2.set_gravity(Vec3::ZERO);
        let mut p2 = Particle::new(43.2, Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO)
            .with_mat(v2.materials(), 1)
            .unwrap();
        p2.f = [[1.0, 0.3, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        v2.particles = vec![p2];
        v2.step_mpm(1.0 / 240.0);
        assert!(
            v2.matter_totals().plastic_dissipation_j > 0.0,
            "shear past the cap must dissipate"
        );
    }

    fn preloaded_block(wire: u32, rho: f64) -> VolumetricSparse {
        let mut v = VolumetricSparse::new(1.0);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..9 {
            for j in 0..9 {
                for k in 0..9 {
                    let pos = Vec3::new(0.83 + 0.3 * i as f64, 0.83 + 0.3 * j as f64, 0.83 + 0.3 * k as f64);
                    let mut p = Particle::new(rho * 0.027, pos, Vec3::ZERO)
                        .with_mat(v.materials(), wire)
                        .unwrap();
                    let s = 0.9997;
                    p.f = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v
    }

    /// Impose simple shear v_x = rate * (z - c) kinematically for
    /// a fixed TOTAL strain of 0.3 (12 steps at every rate, so
    /// only the rate - and therefore the inertial number -
    /// differs between runs). Returns (sum pbar, dissipation J).
    fn shear_run(wire: u32, rho: f64, rate: f64) -> (f64, f64) {
        let mut v = preloaded_block(wire, rho);
        let dt = 0.3 / (rate * 12.0);
        let c = 0.83 + 0.3 * 4.0;
        for _ in 0..12 {
            for p in &mut v.particles {
                let z = p.pos.z;
                p.vel = Vec3::new(rate * (z - c), 0.0, 0.0);
                p.c = [[0.0, 0.0, rate], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
            }
            v.step_mpm(dt);
        }
        (
            v.particles.iter().map(|p| p.pbar).sum(),
            v.matter_totals().plastic_dissipation_j,
        )
    }

    /// mu(I) in production. The observable is the DISSIPATION,
    /// not pbar: under steady imposed strain-rate flow the
    /// accumulated plastic strain is kinematically determined
    /// (each step projects the same imposed increment; the cap
    /// sets the retained elastic strain, and the two cancel in
    /// pbar - measured: fast/slow pbar ratio was 1.000). The
    /// dissipation rate is flow_stress x plastic_strain_rate,
    /// and mu(I) raises the flow stress with rate: at fixed
    /// total strain and confinement, the transitional-regime
    /// run (I ~ 0.47) must dissipate substantially more than
    /// the quasi-static run (I ~ 0.005). Predicted ratio from
    /// the yield values: ~1.36. Two quasi-static rates must
    /// agree (apparatus control: the split must come from
    /// mu(I), not from the timestep).
    #[test]
    fn n3_mu_i_rate_split() {
        let (_pa, slow_a) = shear_run(1, 1600.0, 3.0);
        let (_pb, slow_b) = shear_run(1, 1600.0, 30.0);
        let (_pf, fast) = shear_run(1, 1600.0, 3000.0);
        assert!(slow_b > 0.0, "apparatus must dissipate: {slow_b}");
        let control = slow_a / slow_b;
        assert!(
            control > 0.95 && control < 1.05,
            "quasi-static control split: {slow_a} vs {slow_b} (ratio {control:.3})"
        );
        let ratio = fast / slow_b;
        assert!(
            ratio > 1.15,
            "mu(I) rate split missing: fast dissipation {fast} vs slow {slow_b} (ratio {ratio:.3})"
        );
    }
}


#[cfg(test)]
mod n4_traction {
    use super::*;
    use crate::particles::Particle;

    /// Pool with a prescribed analytic pressure field (the
    /// solver is not run; surface_traction reads the field).
    /// Water surface at z = 2, cell 0.25, domain [0,4]x[0,4]x[0,2].
    /// extra: additional pressure as a function of cell center.
    fn pool_with_field(extra: impl Fn(Vec3) -> f64) -> (VolumetricSparse, BodyState) {
        let mut v = VolumetricSparse::new(0.25);
        v.set_gravity(Vec3::new(0.0, 0.0, -9.81));
        let mut ps = vec![];
        for i in 0..16 {
            for j in 0..16 {
                for k in 0..8 {
                    let pos = Vec3::new(
                        (i as f64 + 0.5) * 0.25,
                        (j as f64 + 0.5) * 0.25,
                        (k as f64 + 0.5) * 0.25,
                    );
                    let p = Particle::new(15.625, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 4)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        v.rebuild_voxels_from_particles();
        for k in v.voxels.keys().copied().collect::<Vec<_>>() {
            let c = Vec3::new(
                (k.x as f64 + 0.5) * 0.25,
                (k.y as f64 + 0.5) * 0.25,
                (k.z as f64 + 0.5) * 0.25,
            );
            let p_hydro = 1000.0 * 9.81 * (2.0 - c.z).max(0.0);
            v.pressure.insert(k, p_hydro + extra(c));
        }
        let b = BodyState {
            pose: Vec3::new(2.0, 2.0, 1.0),
            size: Vec3::new(1.0, 1.0, 1.0),
            vel: Vec3::ZERO,
            vel_ang: Vec3::ZERO,
            rot: Vec3::ZERO,
            mass_kg: 500.0,
            mu: 0.5,
            push: Vec3::ZERO,
        };
        (v, b)
    }

    /// Hydrostatic traction on a fully submerged 1 m cube must
    /// reproduce the Archimedes force (rho g V upward) - the
    /// reconstruction is exact for linear pressure fields, so
    /// the gate is tight.
    #[test]
    fn n4_traction_hydrostatic_matches_archimedes() {
        let (v, b) = pool_with_field(|_| 0.0);
        let (f, _coa) = v.surface_traction(&b).expect("traction must be available");
        assert!(f.x.abs() < 30.0 && f.y.abs() < 30.0, "lateral force {f:?}");
        assert!(
            (f.z - 9810.0).abs() < 0.03 * 9810.0,
            "traction F_z {} vs Archimedes 9810",
            f.z
        );
    }

    /// A linear pressure gradient adds exactly -grad(p) * V:
    /// with dp/dx = 2000 Pa/m the cube feels -2000 N in x, and
    /// the center of action shifts toward the high-pressure
    /// (+x) face.
    #[test]
    fn n4_traction_pressure_gradient() {
        let (v, b) = pool_with_field(|c| 2000.0 * (c.x - 2.0));
        let (f, coa) = v.surface_traction(&b).expect("traction must be available");
        assert!(
            (f.x + 2000.0).abs() < 0.05 * 2000.0,
            "gradient force F_x {} vs -2000",
            f.x
        );
        assert!(
            (f.z - 9810.0).abs() < 0.03 * 9810.0,
            "hydrostatic part disturbed: F_z {}",
            f.z
        );
        // The |F|-weighted center shifts only modestly (+0.028
        // measured): the hydrostatic z-forces dominate the
        // weights. Direction and a real shift are the gate.
        assert!(coa.x > 2.01, "center of action must shift +x: {coa:?}");
        assert!(coa.z < 1.0, "center of action biased to the deep face: {coa:?}");
    }
}

#[cfg(test)]
mod n5_compressible {
    use super::*;
    use crate::particles::Particle;

    /// Air is a supported mechanics material now: no mass may
    /// be reported as unsupported.
    #[test]
    fn n5_air_is_supported_mechanics() {
        let mut v = VolumetricSparse::new(0.5);
        let p = Particle::new(0.153, Vec3::new(0.25, 0.25, 0.25), Vec3::ZERO)
            .with_mat(v.materials(), 10)
            .unwrap();
        v.particles = vec![p];
        assert_eq!(v.matter_totals().unsupported_mechanics_kg, 0.0);
    }

    /// A uniformly compressed gas block (J = 0.8, gauge
    /// pressure ~ +29 kPa by the Tait law) must expand: mean
    /// speed grows from zero under the EOS pressure force.
    #[test]
    fn n5_compressed_gas_expands() {
        let mut v = VolumetricSparse::new(0.3);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let pos = Vec3::new(0.15 + 0.1 * i as f64, 0.15 + 0.1 * j as f64, 0.15 + 0.1 * k as f64);
                    let mut p = Particle::new(1.225e-3, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 10)
                        .unwrap();
                    let s = 0.8f64.powf(1.0 / 3.0);
                    p.f = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        for _ in 0..20 {
            v.step_mpm(1.0e-4);
        }
        let mean_speed: f64 = v.particles.iter().map(|p| p.vel.dot(p.vel).sqrt()).sum::<f64>()
            / v.particles.len() as f64;
        // Measured 2026-12-26: mean speed 54.7 m/s at step 5,
        // J overshoots past 1.19 by step 10 (under-damped
        // pressure oscillation). Gate at a conservative 10 m/s.
        assert!(mean_speed > 10.0, "compressed gas must expand, mean speed {mean_speed}");
    }

    /// EOS internal-energy accounting (T7b): the totals must
    /// report the Tait adiabat's stored energy for EOS
    /// matter. For the uniformly compressed block (J = 0.8,
    /// rho/rho0 = 1.25, B = 101325, gamma = 1.4) the analytic
    /// value is m * (B/rho0) [ ((1.25)^0.4 - 1)/0.4 + (0.8 - 1) ]
    /// with m = 27 * 1.225e-3 kg: ~91.7 J. Before T7b the
    /// totals reported exactly 0 J stored for this state
    /// while its pressure did work - the budget hole this
    /// gate closes.
    #[test]
    fn n5_eos_internal_energy_accounted() {
        let mut v = VolumetricSparse::new(0.3);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..3 {
            for j in 0..3 {
                for k in 0..3 {
                    let pos = Vec3::new(0.15 + 0.1 * i as f64, 0.15 + 0.1 * j as f64, 0.15 + 0.1 * k as f64);
                    let mut p = Particle::new(1.225e-3, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 10)
                        .unwrap();
                    let s = 0.8f64.powf(1.0 / 3.0);
                    p.f = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let got = v.matter_totals().eos_internal_j;
        let want = 27.0 * 1.225e-3 * crate::constitutive::eos_tait_internal_energy(1.25 * 1.225, 1.225, 101325.0, 1.4);
        assert!(
            (got - want).abs() < 0.01 * want,
            "EOS internal energy: totals {got:.2} J vs analytic {want:.2} J"
        );
        assert!(got > 50.0, "stored energy must be substantial, got {got:.2} J");
    }

    /// In-backend propagation in a CONFINED geometry
    /// (T-cycle apparatus correction). The original N5
    /// apparatus - a 0.3 m wide unconfined column read
    /// against the 1D Riemann plateau (u* ~ 16 m/s) - was
    /// geometry-dominated: lateral relief vents the
    /// compressed region sideways in ~0.44 ms, long before
    /// the axial wave reaches a station 1 m away, so its
    /// ~1 m/s station reading measured the apparatus, not
    /// the solver. In this 1.5 m wide slab the axis station
    /// 0.3 m downstream is reached at ~0.88 ms, well before
    /// lateral relief reaches the axis (~2.2 ms), so the 1D
    /// comparison applies in the measurement window.
    /// Measured (APIC, 2026-12-26): axis station at t = 2 ms
    /// reads 13.9 m/s (0.87x the acoustic plateau); the
    /// signal rings at particle scale (max |v_x| ~ 44 m/s,
    /// station peak 28 m/s) - dispersion is real and is
    /// recorded in research/compressible_propagation.md.
    /// This gate certifies plateau-scale arrival, momentum
    /// conservation, and boundedness - not a clean plateau.
    #[test]
    fn n5_riemann_confined_plateau() {
        let mut v = VolumetricSparse::new(0.1);
        v.set_gravity(Vec3::ZERO);
        let mut ps = vec![];
        for i in 0..30 {
            for j in 0..15 {
                for k in 0..15 {
                    let x = 0.05 + 0.1 * i as f64;
                    let pos = Vec3::new(x, 0.05 + 0.1 * j as f64, 0.05 + 0.1 * k as f64);
                    let mut p = Particle::new(1.225e-3, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 10)
                        .unwrap();
                    if x < 1.5 {
                        let sc = 0.91f64.powf(1.0 / 3.0);
                        p.f = [[sc, 0.0, 0.0], [0.0, sc, 0.0], [0.0, 0.0, sc]];
                    }
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let axis = |v: &VolumetricSparse| {
            let mut sum = 0.0;
            let mut cnt = 0.0;
            for p in v.particles.iter() {
                if p.pos.x > 1.7 && p.pos.x < 1.9 && (p.pos.y - 0.75).abs() < 0.15 && (p.pos.z - 0.75).abs() < 0.15 {
                    sum += p.vel.x;
                    cnt += 1.0;
                }
            }
            if cnt > 0.0 { sum / cnt } else { 0.0 }
        };
        let dt = 1.0e-4;
        let mut at_2ms = 0.0;
        let mut peak = 0.0f64;
        let mut maxvx = 0.0f64;
        for s in 1..=120 {
            v.step_mpm(dt);
            let m = axis(&v);
            if s == 20 {
                at_2ms = m;
            }
            peak = peak.max(m);
            maxvx = maxvx.max(v.particles.iter().map(|p| p.vel.x.abs()).fold(0.0f64, f64::max));
        }
        assert!(
            at_2ms > 8.0 && at_2ms < 24.0,
            "axis station at 2 ms must sit at plateau scale (~16 m/s): {at_2ms:.2}"
        );
        assert!(peak > 8.0, "disturbance must arrive at plateau scale: peak {peak:.2}");
        assert!(maxvx < 60.0, "response must stay bounded: max |v_x| {maxvx:.1}");
        let mom = v.matter_totals().momentum;
        assert!(
            mom.dot(mom).sqrt() < 1e-6,
            "internal EOS forces must conserve momentum: {mom:?}"
        );
    }

}










#[cfg(test)]
mod n6_damage {
    use super::*;
    use crate::particles::Particle;

    fn rock(wire: u32, rho: f64, f: [[f64; 3]; 3]) -> (VolumetricSparse, f64) {
        let mut v = VolumetricSparse::new(0.3);
        v.set_gravity(Vec3::ZERO);
        let mass = rho * 1.0e-3;
        let mut p = Particle::new(mass, Vec3::new(0.15, 0.15, 0.15), Vec3::ZERO)
            .with_mat(v.materials(), wire)
            .unwrap();
        p.f = f;
        v.particles = vec![p];
        (v, mass)
    }

    /// Damage law against intact rock (wire 6; onset 1.3e-4,
    /// failure 2.6e-4): below onset nothing happens; at the
    /// interval midpoint damage is exactly 1/2, the stored
    /// elastic energy halves, and the metered dissipation is
    /// the other half of the intact energy; hydrostatic tension
    /// past failure (no deviatoric yield to blunt it) drives
    /// damage to 1 and the stored energy to zero.
    #[test]
    fn n6_damage_thresholds_and_energy() {
        let f_sub = [[1.0001, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (mut v, _) = rock(6, 2650.0, f_sub);
        v.step_mpm(1.0e-4);
        assert_eq!(v.particles[0].dmg, 0.0);
        assert_eq!(v.matter_totals().damage_dissipation_j, 0.0);

        let e_mid = (1.95e-4f64).exp();
        let f_mid = [[e_mid, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
        let (mut v, mass) = rock(6, 2650.0, f_mid);
        let (mut vc, _) = rock(9, 2200.0, f_mid);
        vc.step_mpm(1.0e-4);
        let intact_j = vc.matter_totals().elastic_j * (mass / (2200.0 * 1.0e-3));
        v.step_mpm(1.0e-4);
        assert!(
            (v.particles[0].dmg - 0.5).abs() < 1e-9,
            "midpoint damage {}",
            v.particles[0].dmg
        );
        let t = v.matter_totals();
        // Stored energy at half damage is half the intact value
        // (per unit volume; the control's moduli differ, so the
        // identity is checked through the dissipation meter:
        // dissipated + stored = intact at the same Fe).
        let fe = crate::constitutive::elastic_part(
            v.particles[0].f,
            v.particles[0].fp,
        )
        .unwrap();
        let (mu, lam, rho) = v.particles[0].elastic_parameters(v.materials()).unwrap();
        let u_full = crate::constitutive::elastic_energy_density(fe, mu, lam) * (mass / rho);
        assert!(
            (t.damage_dissipation_j - 0.5 * u_full).abs() < 1e-6 * u_full,
            "dissipation {} vs half of intact {}",
            t.damage_dissipation_j,
            u_full
        );
        assert!(
            (t.elastic_j - 0.5 * u_full).abs() < 1e-6 * u_full,
            "stored {} vs half of intact {}",
            t.elastic_j,
            u_full
        );
        let _ = intact_j;

        let s = (3.0e-4f64).exp();
        let f_full = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
        let (mut v, _) = rock(6, 2650.0, f_full);
        v.step_mpm(1.0e-4);
        assert_eq!(v.particles[0].dmg, 1.0);
        assert_eq!(v.matter_totals().elastic_j, 0.0);
    }

    /// Fracture separation: two particles in hydrostatic
    /// tension transmit force when intact (they accelerate
    /// toward each other) and transmit nothing when fully
    /// damaged - the pair separates freely.
    #[test]
    fn n6_fracture_separation() {
        fn pair(wire: u32, rho: f64, dmg: f64) -> f64 {
            let mut v = VolumetricSparse::new(0.25);
            v.set_gravity(Vec3::ZERO);
            let s = (1.0e-4f64).exp();
            let mut mk = |x: f64| {
                let mut p = Particle::new(rho * 1.0e-3, Vec3::new(x, 0.125, 0.125), Vec3::ZERO)
                    .with_mat(v.materials(), wire)
                    .unwrap();
                p.f = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, s]];
                p.dmg = dmg;
                p
            };
            v.particles = vec![mk(0.35), mk(0.55)];
            for _ in 0..30 {
                v.step_mpm(1.0e-4);
            }
            (v.particles[1].vel.x - v.particles[0].vel.x).abs()
        }
        let intact = pair(9, 2200.0, 0.0);
        let damaged = pair(6, 2650.0, 1.0);
        assert!(intact > 0.05, "intact pair must transmit tension: {intact}");
        assert!(damaged < 0.005, "failed pair must not transmit: {damaged}");
    }

    /// Damage state persists through snapshots.
    #[test]
    fn n6_snapshot_preserves_damage() {
        let mut v = VolumetricSparse::new(1.0);
        let mut p = Particle::new(2.65, Vec3::new(0.5, 0.5, 0.5), Vec3::ZERO)
            .with_mat(v.materials(), 6)
            .unwrap();
        p.dmg = 0.42;
        v.particles = vec![p];
        v.damage_dissipation_j = 123.5;
        let blob = v.snapshot_blob();
        let mut w = VolumetricSparse::new(1.0);
        w.restore(&blob).unwrap();
        assert_eq!(w.particles[0].dmg, 0.42);
        assert_eq!(w.matter_totals().damage_dissipation_j, 123.5);
    }
}


#[cfg(test)]
mod n7_benchmarks {
    use super::*;
    use crate::backends::Backend;
    use crate::particles::Particle;

    #[test]
    fn projection_retains_unresolved_counterflow() {
        let mut v = VolumetricSparse::new(1.);
        for sign in [-1., 1.] {
            let pos = Vec3::new(0.5, 0.5 + sign * 0.2, 0.5);
            let p = Particle::new(500., pos, Vec3::new(sign, 0., 0.))
                .with_mat(v.materials(), 4).unwrap();
            v.particles.push(p);
        }
        assert_eq!(v.project(0.01), 0.);
        assert_eq!(v.particles[0].vel.x, -1.);
        assert_eq!(v.particles[1].vel.x, 1.);
    }

    #[test]
    fn supported_surface_offset_drives_restoring_flow() {
        let mut v = VolumetricSparse::new(1.);
        v.set_liquid_box(Aabb::new(Vec3::ZERO, Vec3::new(2., 1., 2.))).unwrap();
        for x in [0.5, 1.5] {
            let pos = Vec3::new(x, 0.5, 0.5 + (1. - x) * 0.02);
            let p = Particle::new(1000., pos, Vec3::ZERO)
                .with_mat(v.materials(), 4).unwrap();
            v.particles.push(p);
        }
        assert!(v.step(0.01).unwrap());
        assert!(v.particles[0].vel.x > 0. && v.particles[0].vel.z < 0.);
        assert!(v.particles[1].vel.z > 0.);
    }

    // Small-signal velocity step. Observe the axis before the transverse
    // release reaches it. A resolved ramp is a separate initial condition.
    #[test]
    fn acoustic_and_elastic_axis_response() {
        for (wire, rho, speed) in [(10, 1.225, 340.3), (6, 2650., 4564.)] {
            for ramp in [false, true] {
                let h = 0.1;
                let mut v = VolumetricSparse::new(h);
                v.set_gravity(Vec3::ZERO);
                for i in -9..9 {
                    for j in -6..=6 {
                        for k in -6..=6 {
                            let x = i as f64 + 0.5;
                            let pos = Vec3::new(x, j as f64, k as f64).scale(h);
                            let vx = if ramp { 0.1 * (1. - x.clamp(-1., 1.)) }
                                else if i < 0 { 0.2 } else { 0. };
                            let p = Particle::new(rho*h*h*h, pos, Vec3::new(vx,0.,0.))
                                .with_mat(v.materials(), wire).unwrap();
                            v.particles.push(p);
                        }
                    }
                }
                let mut peak = 0f64;
                let mut center = 0.;
                for _ in 0..20 {
                    v.step_mpm(0.2*h/speed);
                    center = v.particles[9*169 + 84].vel.x;
                    peak = peak.max(center);
                }
                eprintln!("wire={wire} ramp={ramp} peak={peak} final={center}");
                assert!((center - 0.1).abs() < if ramp { 0.01 } else { 0.04 });
                assert!((0.09..0.13).contains(&peak));
            }
        }
    }

    /// Inherited benchmark 1 (legacy gamematerialtest
    /// physics.rs, P8 audit): Ritter's exact dam break. The
    /// front and maximum-height profile are regression measurements.
    /// See research/transport.md for the separate mass-based profile.
    #[test]
    fn n7_dam_break_profile_and_front() {
        let mut v = VolumetricSparse::new(0.25);
        v.set_liquid_box(Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(8.0, 1.0, 1.25))).unwrap();
        let mut ps = vec![];
        for i in 0..8 {
            for j in 0..4 {
                for k in 0..4 {
                    let pos = Vec3::new(0.125 + 0.25 * i as f64, 0.125 + 0.25 * j as f64, 0.125 + 0.25 * k as f64);
                    let p = Particle::new(15.625, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 4)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        v.particles = ps;
        let dt = 1.0 / 240.0;
        for _ in 0..240 {
            Backend::step(&mut v, dt).unwrap();
        }
        let released = v.particles.iter().map(|p| 9.81*p.mass*(0.5-p.pos.z)).sum::<f64>();
        let kinetic = v.particles.iter().map(|p| 0.5*p.mass*p.vel.norm().powi(2)).sum::<f64>();
        assert!((0.35..=1.).contains(&(kinetic/released)));
        // Depth profile at t = 1 over the established region.
        let c0 = (9.81f64).sqrt();
        let mut err = 0.0;
        for c in 0..5 {
            let xc = 0.25 + 0.5 * c as f64;
            let mut top = 0.0f64;
            for p in v.particles.iter() {
                if (p.pos.x - xc).abs() < 0.25 {
                    top = top.max(p.pos.z + 0.125);
                }
            }
            let sv = (xc - 2.0) / 1.0;
            let want = if sv < -c0 { 1.0 } else if sv > 2.0 * c0 { 0.0 } else { (2.0 * c0 - sv).powi(2) / (9.0 * 9.81) };
            err += (top - want).abs();
        }
        err /= 5.0;
        assert!(err < 0.12, "dam-break profile mean error {err:.3} m");
        let front = v.particles.iter().map(|p| p.pos.x).fold(0.0f64, f64::max);
        let ratio = front / (2.0 + 2.0 * c0);
        assert!(
            ratio > 0.48 && ratio < 0.55,
            "front characterization changed: {front:.2} m (ratio {ratio:.2}); see research/transport.md"
        );
    }

    /// Inherited benchmark 2: angle of repose. The legacy
    /// solver's piles settle with steepest slope inside
    /// [0.6, 1.1] x the friction coefficient. The volumetric
    /// plasticity does NOT relax to the cone on laboratory
    /// timescales: a cylindrical pile slumps (center of mass
    /// drops, mean radius grows) but keeps slopes far above
    /// the friction band - the explicit return mapping creeps
    /// too slowly at near-cap stress states, and a 3-layer
    /// pile is barely a continuum. This gate pins the verified
    /// behavior (slumping + spreading + persistent steep
    /// slopes) so a future granular-flow improvement must
    /// update it deliberately. Full record:
    /// research/historical_benchmarks.md.
    #[test]
    fn n7_repose_characterization() {
        let mut v = VolumetricSparse::new(0.25);
        let mut ps = vec![];
        for i in 0..12 {
            for j in 0..12 {
                for k in 0..2 {
                    let pos = Vec3::new(0.125 + 0.25 * i as f64, 0.125 + 0.25 * j as f64, 0.125 + 0.25 * k as f64);
                    let p = Particle::new(1600.0 * 0.015625, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 1)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        let n_floor = ps.len();
        for i in 0..12 {
            for j in 0..12 {
                for k in 0..3 {
                    let x = 0.125 + 0.25 * i as f64;
                    let y = 0.125 + 0.25 * j as f64;
                    if (x - 1.5).hypot(y - 1.5) > 0.75 {
                        continue;
                    }
                    let pos = Vec3::new(x, y, 0.625 + 0.25 * k as f64);
                    let p = Particle::new(1600.0 * 0.015625, pos, Vec3::ZERO)
                        .with_mat(v.materials(), 1)
                        .unwrap();
                    ps.push(p);
                }
            }
        }
        let (n_pile, z0, r0) = {
            let n = (ps.len() - n_floor) as f64;
            let z: f64 = ps.iter().skip(n_floor).map(|p| p.pos.z).sum::<f64>() / n;
            let r: f64 = ps.iter().skip(n_floor).map(|p| (p.pos.x - 1.5).hypot(p.pos.y - 1.5)).sum::<f64>() / n;
            (n, z, r)
        };
        v.particles = ps;
        let dt = 1.0 / 480.0;
        for _ in 0..1200 {
            Backend::step(&mut v, dt).unwrap();
            for p in v.particles.iter_mut().take(n_floor) {
                p.vel = Vec3::ZERO;
                p.c = [[0.0; 3]; 3];
            }
        }
        let z1: f64 = v.particles.iter().skip(n_floor).map(|p| p.pos.z).sum::<f64>() / n_pile;
        let r1: f64 = v.particles.iter().skip(n_floor).map(|p| (p.pos.x - 1.5).hypot(p.pos.y - 1.5)).sum::<f64>() / n_pile;
        assert!(z1 < z0 - 0.03, "pile must slump: mean z {z0:.3} -> {z1:.3}");
        assert!(r1 > r0 + 0.05, "pile must spread: mean r {r0:.3} -> {r1:.3}");
        let mut h = [[0.0f64; 12]; 12];
        for p in v.particles.iter().skip(n_floor) {
            let ix = ((p.pos.x / 0.25) as i32).clamp(0, 11) as usize;
            let iy = ((p.pos.y / 0.25) as i32).clamp(0, 11) as usize;
            h[iy][ix] = h[iy][ix].max(p.pos.z);
        }
        let mut interior = Vec::new();
        let mut steepest = 0.0f64;
        for y in 1..11 {
            for x in 1..11 {
                if h[y][x] > 0.55 {
                    let sx = (h[y][x + 1] - h[y][x - 1]) / 0.5;
                    let sy = (h[y + 1][x] - h[y - 1][x]) / 0.5;
                    steepest = steepest.max(sx.hypot(sy));
                    if [h[y][x+1], h[y][x-1], h[y+1][x], h[y-1][x]].iter().all(|z| *z > 0.) {
                        interior.push(sx.hypot(sy));
                    }
                }
            }
        }
        interior.sort_by(f64::total_cmp);
        eprintln!("repose max={steepest} interior n={} median={:?} max={:?}",
            interior.len(), interior.get(interior.len()/2), interior.last());
        assert!(
            steepest > 0.66,
            "characterization changed: steepest slope {steepest:.2} entered the legacy repose band [0.36, 0.66] - update research/historical_benchmarks.md and this gate deliberately"
        );
    }
}

