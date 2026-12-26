use matterbaby::backends::volumetric::VolumetricSparse;
use matterbaby::{Aabb, Backend, Edit, Handle, Vec3};
fn main() {
    println!("h,hz,seconds,front_m,profile_mae_m,released_j,kinetic_j,max_div");
    for (h, hz) in [
        (0.25, 240),
        (0.25, 480),
        (0.25, 960),
        (0.25, 1920),
        (0.125, 240),
    ] {
        let mut v = VolumetricSparse::new(h);
        v.set_liquid_box(Aabb::new(Vec3::ZERO, Vec3::new(8., 1., 1.25)))
            .unwrap();
        v.apply_edit(&Edit::AddMatter {
            region: Aabb::new(Vec3::ZERO, Vec3::new(2., 1., 1.)),
            material: Handle::new(4, 1),
            mass_kg: 2000.,
            phase: Some(1.),
            temp_c: None,
        })
        .unwrap();
        let potential = |v: &VolumetricSparse| {
            v.particles()
                .iter()
                .map(|p| 9.81 * p.mass * p.pos.z)
                .sum::<f64>()
        };
        let start = potential(&v);
        let mut div = 0f64;
        for i in 1..=hz {
            v.step(1. / hz as f64).unwrap();
            div = div.max(v.projection_errors().0);
            if i % (hz / 2) != 0 {
                continue;
            }
            let t = i as f64 / hz as f64;
            let ps = v.particles();
            let front = ps.iter().map(|p| p.pos.x).fold(0., f64::max);
            let ke = ps
                .iter()
                .map(|p| 0.5 * p.mass * p.vel.norm().powi(2))
                .sum::<f64>();
            let err = (0..5)
                .map(|j| {
                    let x = 0.25 + j as f64 * 0.5;
                    let depth = ps
                        .iter()
                        .filter(|p| (p.pos.x - x).abs() < 0.25)
                        .map(|p| p.mass / 500.)
                        .sum::<f64>();
                    let c = 9.81f64.sqrt();
                    (depth - ((2. * c - (x - 2.) / t) / (3. * c)).clamp(0., 1.).powi(2)).abs()
                })
                .sum::<f64>()
                / 5.;
            let drop = start - potential(&v);
            println!("{h},{hz},{t},{front:.5},{err:.5},{drop:.3},{ke:.3},{div:.3e}");
        }
    }
}
