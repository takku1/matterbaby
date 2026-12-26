//! Transfer, kinematics, and inventory regressions. See ledger/test-audit.md.

use matterbaby::{Aabb, Handle, Vec3, World, WorldConfig, Advance, Edit};
use matterbaby::backends::volumetric::VolumetricSparse;

fn w() -> World<VolumetricSparse> { World::new(VolumetricSparse::new(1.0), WorldConfig::default()) }

#[test]
fn overlapping_columns_conserve_mass() {
    // U-tube: two columns connected at bottom; levels should exchange.
    let mut world = w();
    // Left column 4 high, right column 2 high, bottom 1.
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 4.0)), material: Handle::new(4, 1), mass_kg: 4000.0, phase: None, temp_c: None });
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(2.0, 0.0, 0.0), Vec3::new(3.0, 1.0, 2.0)), material: Handle::new(4, 1), mass_kg: 2000.0, phase: None, temp_c: None });
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(3.0, 1.0, 1.0)), material: Handle::new(4, 1), mass_kg: 3000.0, phase: None, temp_c: None });
    for _ in 0..60 { world.advance(Advance { requested: 1.0 / 120.0 }); }
    // No explosion; inventories held.
    let inv = world.backend().raw_inventory_kg();
    assert!((inv - 9000.0).abs() < 1e-8, "utube inv {inv}");
}

#[test]
fn unconfined_column_accelerates_without_a_pressure_gradient() {
    let mut world = w();
    let dt = 1.0 / 120.0;
    world.stage(Edit::AddMatter {
        region: Aabb::new(Vec3::ZERO, Vec3::new(1.0, 1.0, 4.0)),
        material: Handle::new(4, 1), mass_kg: 4000.0, phase: None, temp_c: None,
    });
    world.advance(Advance { requested: dt });
    let g = world.backend().gravity();
    assert!(g.norm() > 0.0);
    for z in 0..4 {
        let x = Vec3::new(0.5, 0.5, z as f64 + 0.5);
        let v = world.query_point(x).unwrap().velocity.unwrap();
        assert!(v.sub(g.scale(dt)).norm() < 1e-10, "z={z} v={v:?}");
        let pressure = world.backend().pressure_at(x);
        assert!(pressure.abs() < 1e-6, "z={z} p={pressure}");
    }
}

#[test]
fn g2p_reproduces_nonconstant_affine_nodal_velocity() {
    use matterbaby::particles::g2p_vel;
    let field = |p: Vec3| Vec3::new(1.0 + p.y - 2.0*p.z, p.x + 3.0*p.z, p.x - p.y);
    // Build the nodal maps directly from the affine field:
    // this gate certifies G2P linear precision (gather of exact
    // nodal samples reproduces an affine field exactly - the
    // B-spline first-moment identity). The original fixture
    // populated the maps by scattering particles placed AT
    // nodes, which reproduced the field only because the
    // tent kernel interpolates nodal values; the quadratic
    // B-spline scatter is a smoothing quasi-interpolation by
    // design, so scatter exactness is a separate question
    // (covered by the kernel moment identities).
    let mut mom = std::collections::HashMap::new();
    let mut masses = std::collections::HashMap::new();
    for i in -2..=1 {
        for j in -2..=2 {
            for k in -2..=2 {
                let x = Vec3::new(i as f64, j as f64, k as f64);
                mom.insert((i, j, k), field(x));
                masses.insert((i, j, k), 1.0);
            }
        }
    }
    for x in [Vec3::new(-0.6, 0.2, 0.8), Vec3::new(-0.1, 0.4, 0.3)] {
        let rec = g2p_vel(x, &mom, &masses, 1.0);
        assert!(rec.sub(field(x)).norm() < 1e-12, "{x:?} -> {rec:?}");
    }
}

#[test]
fn p2g_rigid_rotation_conserves_angular_momentum() {
    use matterbaby::particles::{Particle, p2g, total_momentum};
    let mut parts = vec![];
    for i in 0..4 {
        let a = i as f64 * std::f64::consts::FRAC_PI_2;
        parts.push(Particle::new(1.0, Vec3::new(a.cos()+0.25, a.sin()-0.6, 0.1), Vec3::new(-a.sin(), a.cos(), 0.0)));
    }
    let grid = p2g(&parts, 1.0);
    let angular = grid.iter().fold(Vec3::ZERO, |sum, (&(i,j,k), &momentum)| {
        sum.add(Vec3::new(i as f64,j as f64,k as f64).cross(momentum))
    });
    assert!(angular.sub(Vec3::new(0.0,0.0,4.0)).norm() < 1e-12, "L={angular:?}");
    let mom = total_momentum(&grid);
    assert!(mom.norm() < 1e-9, "rotation total momentum ~0: {mom:?}");
}

#[test]
fn uniform_compression_not_blowup() {
    // Isotropic compression stages: F determinant decreases; no NaN.
    use matterbaby::particles::{evolve_f};
    let grad = [[-0.1, 0.0, 0.0], [0.0, -0.1, 0.0], [0.0, 0.0, -0.1]];
    let f0 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let f1 = evolve_f(f0, grad, 0.1);
    assert_eq!(f1, [[0.99,0.0,0.0],[0.0,0.99,0.0],[0.0,0.0,0.99]]);
}

#[test]
fn simple_shear_grows_then_holds() {
    use matterbaby::particles::{evolve_f};
    let grad = [[0.0, 1.0, 0.0], [0.0, 0.0, 0.0], [0.0, 0.0, 0.0]];
    let f0 = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let f1 = evolve_f(f0, grad, 0.1);
    assert_eq!(f1[0][1], 0.1);
    assert_eq!(evolve_f(f1, [[0.0;3];3], 0.1), f1);
}

#[test]
fn regional_load_preserves_block_mass() {
    let mut world = w();
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(4.0, 1.0, 1.0)), material: Handle::new(1, 1), mass_kg: 16000.0, phase: Some(0.0), temp_c: None });
    world.stage(Edit::ForceField { region: Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(1.0, 1.0, 1.0)), accel: Vec3::new(0.0, 0.0, -9.81) });
    for _ in 0..30 { world.advance(Advance { requested: 1.0 / 120.0 }); }
    assert!((world.backend().raw_inventory_kg() - 16000.0).abs() < 1e-8);
}

#[test]
fn dense_column_preserves_mass() {
    let mut world = w();
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(2.0, 2.0, 2.0), Vec3::new(3.0, 3.0, 5.0)), material: Handle::new(1, 1), mass_kg: 48000.0, phase: Some(0.0), temp_c: None });
    for _ in 0..60 { world.advance(Advance { requested: 1.0 / 120.0 }); }
    assert!((world.backend().raw_inventory_kg() - 48000.0).abs() < 1.0, "granular inv {}", world.backend().raw_inventory_kg());
}

#[test]
fn mpm_through_world_api() {
    let mut world = w();
    world.stage(Edit::AddMatter { region: Aabb::new(Vec3::new(0.0, 0.0, 0.0), Vec3::new(2.0, 2.0, 2.0)), material: Handle::new(4, 1), mass_kg: 8000.0, phase: None, temp_c: None });
    world.advance(Advance { requested: 1.0 / 120.0 });
    assert!((world.backend().particles().iter().map(|p| p.mass).sum::<f64>() - 8000.0).abs() < 1e-8);
    assert!(world.backend().particle_count() > 0, "particles materialized");
    for p in world.backend().particles() { assert!(p.pos.x.is_finite() && p.pos.y.is_finite() && p.pos.z.is_finite()); }
}
