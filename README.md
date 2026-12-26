# MatterBaby

[Behavior 13 experiments and limitations](research/transport.md) cover liquid transport, surface waves, APIC, and fracture energy.

A host-independent Rust library for volumetric matter simulation. Experiments supply initial conditions, geometry and external inputs. Production physics has no scene catalog. See [current capabilities](STATUS.md), [ownership](ARCHITECTURE.md) and [measured limits](VERIFICATION.md).

```rust
use matterbaby::{Aabb, Handle, Vec3, World, WorldConfig, Advance, Edit};
use matterbaby::backends::volumetric::VolumetricSparse;

let mut world = World::new(VolumetricSparse::new(0.5), WorldConfig::default());
world.stage(Edit::AddMatter {
    region: Aabb::new(Vec3::new(0.0,0.0,0.0), Vec3::new(2.0,2.0,1.0)),
    material: Handle::new(4,1), mass_kg: 2000.0, phase: None, temp_c: Some(20.0),
});
let report = world.advance(Advance { requested: 1.0/120.0 });
assert!(report.substeps >= 1);
if let Some(s) = world.query_point(Vec3::new(1.0,1.0,0.5)) { println!("{:?}", s); }
let snapshot = world.save();
world.restore(&snapshot).unwrap();
```

Run `cargo test --no-fail-fast` for regression checks and `cargo run --release --example hydro` for the finite-volume pressure experiment. The default world has no walls. See [the formulation](ledger/pressure.md) before interpreting a result.
