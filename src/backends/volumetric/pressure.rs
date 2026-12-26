//! Staggered finite-volume pressure for full liquid cells. A face owns half
//! the mass of each adjacent cell. No velocity or mass persists on this grid.
use super::*;

#[derive(Clone, Copy)]
struct Face {
    other: Option<usize>,
    outward: f64,
    head: f64,
    mobility: f64,
}

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

impl VolumetricSparse {
    /// Static grid-aligned slip walls. Empty interior cells are atmosphere.
    pub fn set_liquid_box(&mut self, b: Aabb) -> Result<()> {
        let l = b.min;
        let h = b.max;
        if !l.is_finite()
            || !h.is_finite()
            || l.x >= h.x
            || l.y >= h.y
            || l.z >= h.z
            || [l.x, l.y, l.z, h.x, h.y, h.z].iter().any(|x| {
                let q = x / self.cell;
                q.abs() >= i32::MAX as f64 - 2.0 || (q - q.round()).abs() > 1e-9
            })
        {
            return Err(Error::Invalid(l));
        }
        self.liquid_box = Some(b);
        Ok(())
    }

    /// Maximum absolute face divergence in 1/s and algebraic residual in 1/s^2.
    pub fn projection_errors(&self) -> (f64, f64) {
        self.projection_errors
    }
    pub fn project(&mut self, dt: f64) -> f64 {
        self.project_with(dt, 1., 512, 1e-10)
    }

    /// The historical Jacobi relaxation parameter has no effect on CG.
    pub fn project_with(&mut self, dt: f64, _omega: f64, max_iter: usize, tol: f64) -> f64 {
        let div = self.solve_liquid(dt, max_iter, tol, false);
        self.rebuild_voxels_from_particles();
        div
    }
    pub(super) fn solve_liquid(&mut self, dt: f64, max_iter: usize, tol: f64, advect: bool) -> f64 {
        self.pressure.clear();
        let liquid = self.aggregate(true);
        let h = self.cell;
        // F12: with a liquid box, only cells whose CENTER is inside
        // the box may be unknowns. A particle sitting on the box's
        // max plane aggregates into the cell beyond the box; making
        // that cell a row while the box check zeroes the reverse
        // faces produced a NONSYMMETRIC operator (one-way faces),
        // and CG — which assumes symmetry — stagnated on it
        // (measured: cond ~50 yet no convergence in 4096 iterations;
        // the symmetric system converges in ~44). Excluded cells
        // act as atmosphere for their inside neighbors, exactly
        // like other non-system cells.
        let mut cells: Vec<_> = liquid
            .keys()
            .copied()
            .filter(|k| {
                self.liquid_box.is_none_or(|b| {
                    b.contains(
                        Vec3::new(k.x as f64 + 0.5, k.y as f64 + 0.5, k.z as f64 + 0.5).scale(h),
                    )
                })
            })
            .collect();
        cells.sort_by_key(|k| (k.x, k.y, k.z));
        let index: HashMap<_, _> = cells.iter().enumerate().map(|(i, k)| (*k, i)).collect();
        let mut centers = HashMap::new();
        for p in self
            .particles
            .iter()
            .filter(|p| p.uses_projection(&self.db))
        {
            let k = self.vox(p.pos);
            let r = centers.entry(k).or_insert(Vec3::ZERO);
            *r = r.add(p.pos.scale(p.mass));
        }
        // Only wall-supported columns can sustain a hydrostatic head.
        // Walk each column once from its load-bearing wall to the first
        // air cell. Detached components accelerate in free fall.
        let mut supported = vec![[false; 3]; cells.len()];
        if let Some(b) = self.liquid_box {
            for (axis, g) in [self.gravity.x, self.gravity.y, self.gravity.z]
                .into_iter()
                .enumerate()
            {
                if g == 0. {
                    continue;
                }
                let step = if g < 0. { 1 } else { -1 };
                let wall = if step > 0 { b.min } else { b.max };
                let start =
                    ([wall.x, wall.y, wall.z][axis] / h).round() as i32 - i32::from(step < 0);
                for mut k in cells.iter().copied() {
                    if [k.x, k.y, k.z][axis] != start {
                        continue;
                    }
                    while let Some(&i) = index.get(&k) {
                        supported[i][axis] = true;
                        match axis {
                            0 => k.x += step,
                            1 => k.y += step,
                            _ => k.z += step,
                        }
                    }
                }
            }
        }
        let mut rows = Vec::<[Face; 6]>::new();
        let mut rhs = Vec::new();
        for (i, &k) in cells.iter().enumerate() {
            let c = &liquid[&k];
            let row = std::array::from_fn(|f| {
                let axis = f / 2;
                let sign = if f % 2 == 0 { -1 } else { 1 };
                let mut adj = k;
                match axis {
                    0 => adj.x += sign,
                    1 => adj.y += sign,
                    _ => adj.z += sign,
                }
                let center =
                    Vec3::new(adj.x as f64 + 0.5, adj.y as f64 + 0.5, adj.z as f64 + 0.5).scale(h);
                if self.liquid_box.is_some_and(|b| !b.contains(center)) {
                    return Face {
                        other: None,
                        outward: 0.,
                        head: 0.,
                        mobility: 0.,
                    };
                }
                let component = |v: Vec3| [v.x, v.y, v.z][axis] * sign as f64;
                let rho = c.density;
                let (rho2, mom2) = liquid
                    .get(&adj)
                    .map_or((0., 0.), |a| (a.density, a.density * component(a.velocity)));
                // Extrapolate zero gauge pressure from the moving interface
                // to the nominal face with the hydrostatic normal gradient.
                let head = if rho2 == 0. && supported[i][axis] {
                    let centroid = centers[&k].scale(1. / (rho * h.powi(3)));
                    let offset = h + component(centroid.sub(center));
                    2. * dt * component(self.gravity) * offset / h
                } else {
                    0.
                };
                Face {
                    head,
                    other: index.get(&adj).copied(),
                    outward: (rho * component(c.velocity) + mom2) / (rho + rho2) + head,
                    mobility: 2. / ((rho + rho2) * h * h),
                }
            });
            rhs.push(-row.iter().map(|f| f.outward).sum::<f64>() / (dt * h));
            rows.push(row);
        }
        let apply = |x: &[f64], out: &mut [f64]| {
            for (i, row) in rows.iter().enumerate() {
                out[i] = row
                    .iter()
                    .map(|f| f.mobility * (x[i] - f.other.map_or(0., |j| x[j])))
                    .sum();
            }
        };
        // A sealed component has a constant null vector. Paired internal
        // fluxes give compatible RHS and zero-start CG selects zero mean.
        let mut x = vec![0.; rows.len()];
        let mut r = rhs.clone();
        let mut d = r.clone();
        let mut ad = x.clone();
        let mut rr = dot(&r, &r);
        for _ in 0..max_iter {
            if rr.sqrt() <= tol {
                break;
            }
            apply(&d, &mut ad);
            let denom = dot(&d, &ad);
            if denom <= 0. {
                break;
            }
            let alpha = rr / denom;
            for i in 0..x.len() {
                x[i] += alpha * d[i];
                r[i] -= alpha * ad[i];
            }
            let next = dot(&r, &r);
            for i in 0..x.len() {
                d[i] = r[i] + (next / rr) * d[i];
            }
            rr = next;
        }
        apply(&x, &mut ad);
        let mut residual = 0.0_f64;
        let mut divergence = 0.0_f64;
        let mut solved = Vec::new();
        for (i, row) in rows.iter().enumerate() {
            self.pressure.insert(cells[i], x[i]);
            residual = residual.max((ad[i] - rhs[i]).abs());
            let u = row
                .map(|f| f.outward + dt * h * f.mobility * (x[i] - f.other.map_or(0., |j| x[j])));
            divergence = divergence.max(u.iter().sum::<f64>().abs() / h);
            let transport = Vec3::new(u[1] - u[0], u[3] - u[2], u[5] - u[4]).scale(0.5);
            // Return pressure increments. A wall has already imposed zero
            // flux, so include the impulse that stopped its incident flow.
            let v = liquid[&cells[i]].velocity;
            let u: [f64; 6] = std::array::from_fn(|j| {
                let incident = if row[j].mobility == 0. {
                    [v.x, v.y, v.z][j / 2] * if j % 2 == 0 { -1. } else { 1. }
                } else {
                    row[j].outward - row[j].head
                };
                u[j] - incident
            });
            solved.push((
                transport,
                Vec3::new(u[1] - u[0], u[3] - u[2], u[5] - u[4]).scale(0.5),
            ));
        }
        // Meter the projection's total impulse on the fluid:
        // momentum of projection particles before vs after the
        // velocity assignment (N2 budget closure).
        let mom_before: Vec3 = self
            .particles
            .iter()
            .filter(|p| p.uses_projection(&self.db))
            .map(|p| p.vel.scale(p.mass))
            .fold(Vec3::ZERO, |a, b| a.add(b));
        for p in self
            .particles
            .iter_mut()
            .filter(|p| p.uses_projection(&self.db))
        {
            let k = VoxelCoord {
                x: (p.pos.x / h).floor() as i32,
                y: (p.pos.y / h).floor() as i32,
                z: (p.pos.z / h).floor() as i32,
            };
            // Particles in excluded (outside-box-center) cells sit
            // on the wall itself; the wall condition applies to
            // them directly.
            if let Some(&i) = index.get(&k) {
                let (transport, impulse_per_mass) = solved[i];
                p.vel = p.vel.add(impulse_per_mass);
                if advect {
                    // Advect with projected flow, keeping unresolved motion in momentum only.
                    p.pos = p.pos.add(transport.scale(dt));
                }
            } else {
                p.vel = Vec3::ZERO;
            }
        }
        let mom_after: Vec3 = self
            .particles
            .iter()
            .filter(|p| p.uses_projection(&self.db))
            .map(|p| p.vel.scale(p.mass))
            .fold(Vec3::ZERO, |a, b| a.add(b));
        self.projection_impulse = self.projection_impulse.add(mom_after.sub(mom_before));
        self.projection_errors = (divergence, residual);
        divergence
    }
}
