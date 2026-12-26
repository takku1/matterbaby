//! Fundamental standing wave, initialized by one horizontal impulse.
//! Track horizontal center of mass relative to the initial position.
use matterbaby::{backends::volumetric::VolumetricSparse, Aabb, Backend, Edit, Handle, Vec3};
fn main() {
    let k = std::f64::consts::PI / 2.;
    let omega = (9.81 * k * k.tanh()).sqrt();
    let period = std::f64::consts::TAU / omega;
    println!("h,time_s,com_shift_m,linear_m");
    for h in [0.25, 0.125] {
        let mut v = VolumetricSparse::new(h);
        let tank = Aabb::new(Vec3::ZERO, Vec3::new(2., 0.5, 1.5));
        v.set_liquid_box(tank).unwrap();
        v.apply_edit(&Edit::AddMatter {
            region: Aabb::new(Vec3::ZERO, Vec3::new(2., 0.5, 1.)),
            material: Handle::new(4, 1),
            mass_kg: 1000.,
            phase: Some(1.),
            temp_c: None,
        })
        .unwrap();
        let dt = period / 400.;
        let amplitude = 0.01;
        // Potential A cos(k x) cosh(k z), with eta_t(x,0) = a omega cos(k x).
        let factor = amplitude * omega / k.sinh() / dt;
        for i in 0..(2. / h) as usize {
            for j in 0..(1. / h) as usize {
                let x = (i as f64 + 0.5) * h;
                let z = (j as f64 + 0.5) * h;
                let center = Vec3::new(x, 0.25, z);
                let r = Vec3::new(0.49 * h, 0.25, 0.49 * h);
                v.apply_edit(&Edit::ForceField {
                    region: Aabb::new(center.sub(r), center.add(r)),
                    accel: Vec3::new(
                        -(k * x).sin() * (k * z).cosh(),
                        0.,
                        (k * x).cos() * (k * z).sinh(),
                    )
                    .scale(factor),
                })
                .unwrap();
            }
        }
        for i in 1..=400 {
            assert!(v.step(dt).unwrap());
            if i % 100 == 0 {
                let shift = v
                    .particles()
                    .iter()
                    .map(|p| (p.pos.x - 1.) * p.mass / 1000.)
                    .sum::<f64>();
                let t = i as f64 * dt;
                let exact = -amplitude * (omega * t).sin() / k.powi(2);
                println!("{h},{t:.5},{shift:.7},{exact:.7}");
            }
        }
    }
}
