//! Versioned snapshots. Backend/formulation provenance is mandatory;
//! cross-backend restore is never promised without demonstration.

use crate::foundation::{Aabb, Error, Handle, Result, Vec3};
use crate::world::{Edit, WorldConfig};

pub const FORMAT_VERSION: u32 = 6; // phase response and absolute pressure
pub const BEHAVIOR_VERSION: u32 = 12; // simulation behavior version (separate from API + schema)

#[derive(Debug, Clone)]
pub struct SnapshotHeader {
    pub format_version: u32,
    pub behavior_version: u32,
    pub backend_id: String,
    pub formulation: String, // "columns-6layer" | "material-point-mpm"
    pub precision: String,   // "i32-um" | "f64"
    pub material_db_version: String,
    pub feature_flags: Vec<String>,
    pub sim_time: f64,
}

#[derive(Debug, Clone)]
pub struct Snapshot {
    pub header: SnapshotHeader,
    pub mass_kg: f64,
    pub heat_book: i64, // legacy column checksum equivalent
    pub(crate) world: Option<Resume>,
    pub blob: Vec<u8>, // backend payload
}

impl Snapshot {
    pub fn new(
        backend_id: &str,
        formulation: &str,
        precision: &str,
        db: &str,
        sim_time: f64,
        blob: Vec<u8>,
        mass_kg: f64,
    ) -> Self {
        Self {
            header: SnapshotHeader {
                format_version: FORMAT_VERSION,
                behavior_version: BEHAVIOR_VERSION,
                backend_id: backend_id.into(),
                formulation: formulation.into(),
                precision: precision.into(),
                material_db_version: db.into(),
                feature_flags: vec![],
                sim_time,
            },
            mass_kg,
            heat_book: 0,
            world: None,
            blob,
        }
    }

    pub fn validate_for(&self, backend_id: &str) -> Result<()> {
        if self.header.backend_id != backend_id {
            return Err(Error::Snapshot(format!(
                "backend {} cannot restore {} (cross-backend unproven)",
                backend_id, self.header.backend_id
            )));
        }
        if self.header.format_version != FORMAT_VERSION {
            return Err(Error::Snapshot(format!(
                "format v{} != current v{}",
                self.header.format_version, FORMAT_VERSION
            )));
        }
        if self.header.behavior_version != BEHAVIOR_VERSION
            || !self.header.sim_time.is_finite()
            || self.header.sim_time < 0.0
            || !self.mass_kg.is_finite()
        {
            return Err(invalid());
        }
        if let Some(state) = &self.world {
            state.validate()?;
        }
        Ok(())
    }

    pub fn encode(&self) -> Vec<u8> {
        let mut w = Writer::default();
        let h = &self.header;
        w.u32(h.format_version);
        w.u32(h.behavior_version);
        for s in [
            &h.backend_id,
            &h.formulation,
            &h.precision,
            &h.material_db_version,
        ] {
            w.string(s);
        }
        w.len(h.feature_flags.len());
        for s in &h.feature_flags {
            w.string(s);
        }
        w.f(h.sim_time);
        w.f(self.mass_kg);
        w.0.extend(self.heat_book.to_le_bytes());
        w.0.push(self.world.is_some() as u8);
        if let Some(state) = &self.world {
            let c = &state.config;
            w.string(&c.backend_id);
            w.f(c.host_tick_hz);
            w.u32(c.max_substeps);
            w.f(c.budget_ms);
            w.f(c.dt_max);
            w.f(state.unprocessed);
            w.0.extend(state.stepped.to_le_bytes());
            w.len(state.pending.len());
            for e in &state.pending {
                w.edit(e);
            }
        }
        w.len(self.blob.len());
        w.0.extend(&self.blob);
        w.0
    }

    pub fn decode(bytes: &[u8]) -> Result<Self> {
        let mut r = Reader(bytes);
        let format_version = r.u32()?;
        if format_version != FORMAT_VERSION {
            return Err(Error::Snapshot(format!(
                "unsupported format v{format_version}"
            )));
        }
        let behavior_version = r.u32()?;
        let backend_id = r.string()?;
        let formulation = r.string()?;
        let precision = r.string()?;
        let material_db_version = r.string()?;
        let mut feature_flags = Vec::new();
        for _ in 0..r.len()? {
            feature_flags.push(r.string()?);
        }
        let sim_time = r.f()?;
        let mass_kg = r.f()?;
        let heat_book = i64::from_le_bytes(r.take()?);
        let world = if r.present()? {
            let config = WorldConfig {
                backend_id: r.string()?,
                host_tick_hz: r.f()?,
                max_substeps: r.u32()?,
                budget_ms: r.f()?,
                dt_max: r.f()?,
                precision: precision.clone(),
            };
            let unprocessed = r.f()?;
            let stepped = u64::from_le_bytes(r.take()?);
            let mut pending = Vec::new();
            for _ in 0..r.len()? {
                pending.push(r.edit()?);
            }
            Some(Resume {
                config,
                unprocessed,
                stepped,
                pending,
            })
        } else {
            None
        };
        if r.len()? != r.0.len() {
            return Err(invalid());
        }
        let snap = Self {
            header: SnapshotHeader {
                format_version,
                behavior_version,
                backend_id,
                formulation,
                precision,
                material_db_version,
                feature_flags,
                sim_time,
            },
            mass_kg,
            heat_book,
            blob: r.0.to_vec(),
            world,
        };
        snap.validate_for(&snap.header.backend_id)?;
        Ok(snap)
    }
}

#[derive(Debug, Clone)]
pub(crate) struct Resume {
    pub config: WorldConfig,
    pub unprocessed: f64,
    pub stepped: u64,
    pub pending: Vec<Edit>,
}

impl Resume {
    fn validate(&self) -> Result<()> {
        let c = &self.config;
        if !(c.host_tick_hz.is_finite()
            && c.host_tick_hz > 0.0
            && c.budget_ms.is_finite()
            && c.budget_ms >= 0.0
            && c.dt_max.is_finite()
            && c.dt_max > 0.0
            && c.max_substeps > 0
            && self.unprocessed.is_finite()
            && self.unprocessed >= 0.0)
        {
            return Err(invalid());
        }
        Ok(())
    }
}

fn invalid() -> Error {
    Error::Snapshot("invalid snapshot data".into())
}

#[derive(Default)]
struct Writer(Vec<u8>);
impl Writer {
    fn u32(&mut self, x: u32) {
        self.0.extend(x.to_le_bytes());
    }
    fn len(&mut self, n: usize) {
        self.0.extend((n as u64).to_le_bytes());
    }
    fn f(&mut self, x: f64) {
        self.0.extend(x.to_le_bytes());
    }
    fn string(&mut self, s: &str) {
        self.len(s.len());
        self.0.extend(s.as_bytes());
    }
    fn v(&mut self, v: Vec3) {
        self.f(v.x);
        self.f(v.y);
        self.f(v.z);
    }
    fn region(&mut self, r: Aabb) {
        self.v(r.min);
        self.v(r.max);
    }
    fn handle(&mut self, h: Handle) {
        self.u32(h.index());
        self.u32(h.generation());
    }
    fn optional(&mut self, x: Option<f64>) {
        self.0.push(x.is_some() as u8);
        if let Some(f) = x {
            self.f(f);
        }
    }
    fn edit(&mut self, e: &Edit) {
        use Edit::*;
        match *e {
            AddMatter {
                region,
                material,
                mass_kg,
                phase,
                temp_c,
            } => {
                self.0.push(0);
                self.region(region);
                self.handle(material);
                self.f(mass_kg);
                self.optional(phase);
                self.optional(temp_c);
            }
            Source {
                region,
                material,
                rate_kg_s,
            }
            | Sink {
                region,
                material,
                rate_kg_s,
            } => {
                self.0.push(if matches!(e, Source { .. }) { 1 } else { 2 });
                self.region(region);
                self.handle(material);
                self.f(rate_kg_s);
            }
            ForceField { region, accel } => {
                self.0.push(3);
                self.region(region);
                self.v(accel);
            }
            Heat { region, watts } => {
                self.0.push(4);
                self.region(region);
                self.f(watts);
            }
            Remove { region } => {
                self.0.push(5);
                self.region(region);
            }
            SpawnBody {
                pose,
                size,
                mass_kg,
                mu,
            } => {
                self.0.push(6);
                self.v(pose);
                self.v(size);
                self.f(mass_kg);
                self.f(mu);
            }
            SetBodyPush { body, force } => {
                self.0.push(7);
                self.handle(body);
                self.v(force);
            }
            SetBodyFriction { body, mu } => {
                self.0.push(8);
                self.handle(body);
                self.f(mu);
            }
            SetWeather { air_c, sun_w } => {
                self.0.push(9);
                self.f(air_c);
                self.f(sun_w);
            }
        }
    }
}

struct Reader<'a>(&'a [u8]);
impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let (bytes, rest) = self.0.split_at_checked(N).ok_or_else(invalid)?;
        self.0 = rest;
        bytes.try_into().map_err(|_| invalid())
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take()?))
    }
    fn len(&mut self) -> Result<usize> {
        usize::try_from(u64::from_le_bytes(self.take()?)).map_err(|_| invalid())
    }
    fn string(&mut self) -> Result<String> {
        let n = self.len()?;
        let (bytes, rest) = self.0.split_at_checked(n).ok_or_else(invalid)?;
        self.0 = rest;
        String::from_utf8(bytes.to_vec()).map_err(|_| invalid())
    }
    fn f(&mut self) -> Result<f64> {
        let f = f64::from_le_bytes(self.take()?);
        if !f.is_finite() {
            return Err(invalid());
        }
        Ok(f)
    }
    fn present(&mut self) -> Result<bool> {
        match self.take()? {
            [0] => Ok(false),
            [1] => Ok(true),
            _ => Err(invalid()),
        }
    }
    fn optional(&mut self) -> Result<Option<f64>> {
        if self.present()? {
            Ok(Some(self.f()?))
        } else {
            Ok(None)
        }
    }
    fn v(&mut self) -> Result<Vec3> {
        Ok(Vec3::new(self.f()?, self.f()?, self.f()?))
    }
    fn region(&mut self) -> Result<Aabb> {
        Ok(Aabb::new(self.v()?, self.v()?))
    }
    fn handle(&mut self) -> Result<Handle> {
        Ok(Handle::new(self.u32()?, self.u32()?))
    }
    fn edit(&mut self) -> Result<Edit> {
        use Edit::*;
        Ok(match self.take()? {
            [0] => AddMatter {
                region: self.region()?,
                material: self.handle()?,
                mass_kg: self.f()?,
                phase: self.optional()?,
                temp_c: self.optional()?,
            },
            [1] => Source {
                region: self.region()?,
                material: self.handle()?,
                rate_kg_s: self.f()?,
            },
            [2] => Sink {
                region: self.region()?,
                material: self.handle()?,
                rate_kg_s: self.f()?,
            },
            [3] => ForceField {
                region: self.region()?,
                accel: self.v()?,
            },
            [4] => Heat {
                region: self.region()?,
                watts: self.f()?,
            },
            [5] => Remove {
                region: self.region()?,
            },
            [6] => SpawnBody {
                pose: self.v()?,
                size: self.v()?,
                mass_kg: self.f()?,
                mu: self.f()?,
            },
            [7] => SetBodyPush {
                body: self.handle()?,
                force: self.v()?,
            },
            [8] => SetBodyFriction {
                body: self.handle()?,
                mu: self.f()?,
            },
            [9] => SetWeather {
                air_c: self.f()?,
                sun_w: self.f()?,
            },
            _ => return Err(invalid()),
        })
    }
}
