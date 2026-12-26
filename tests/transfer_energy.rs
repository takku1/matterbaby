use matterbaby::{
    constitutive::crack_band_damage,
    particles::{apic_affine, g2p_vel, p2g_full, Particle},
    Vec3,
};

#[test]
fn band_work_is_independent_of_width() {
    let (e, ft, g) = (40e9, 5e6, 100.);
    for h in [0.025, 0.05, 0.1, 0.2] {
        let end = 2. * g / (ft * h);
        let stress = |x| e * x * (1. - crack_band_damage(x, e, ft, g, h).unwrap());
        let mut work = 0.;
        for i in 0..10000 {
            work += stress((i as f64 + 0.5) * end / 10000.) * end / 10000.;
        }
        assert!((work * h - g).abs() < 1e-4);
        assert_eq!(stress(end), 0.);
    }
    assert!(crack_band_damage(0.01, e, ft, g, 1.).is_none());
}

#[test]
fn rotating_affine_patch_preserves_spin_and_energy() {
    let h = 0.4;
    let mut ps = vec![];
    for (i, pos) in [Vec3::new(-0.13, 0.17, 0.4), Vec3::new(0.24, -0.32, 0.21)]
        .into_iter()
        .enumerate()
    {
        let mut p = Particle::new(1. + i as f64, pos, Vec3::new(-2. * pos.y, 2. * pos.x, 0.));
        p.c = [[0., -2., 0.], [2., 0., 0.], [0.; 3]];
        ps.push(p);
    }
    let (mom, mass, _, _) = p2g_full(&ps, h);
    let vel = mom
        .iter()
        .map(|(k, v)| (*k, v.scale(1. / mass[k])))
        .collect();
    let mut spin = Vec3::ZERO;
    let mut energy = 0.;
    for (&(x, y, z), m) in &mom {
        let r = Vec3::new(x as f64, y as f64, z as f64).scale(h);
        spin = spin.add(r.cross(*m));
        energy += 0.5 * m.norm().powi(2) / mass[&(x, y, z)];
    }
    for p in ps {
        let v = g2p_vel(p.pos, &mom, &mass, h);
        let c = apic_affine(p.pos, h, &vel);
        assert!(v.sub(p.vel).norm() < 1e-12);
        for (a, b) in c.iter().flatten().zip(p.c.iter().flatten()) {
            assert!((a - b).abs() < 1e-12)
        }
        let d = h * h / 4.;
        spin = spin.sub(p.pos.cross(v).add(Vec3::new(0., 0., 4. * d)).scale(p.mass));
        energy -= 0.5 * p.mass * (v.norm().powi(2) + 8. * d);
    }
    assert!(spin.norm() < 1e-12 && energy.abs() < 1e-12);
}
