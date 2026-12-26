//! Composition-aware material science, per-property models.
//!
//! Composition alone never determines behavior (diamond vs graphite).
//! Identity spans: composition, bonding/structure, microstructure,
//! phase fractions, thermodynamic state, measured/validated parameters.

use crate::foundation::Error;
use crate::foundation::Result;
use std::collections::HashMap;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum Basis {
    Measured,
    Derived,
    Assumed,
    Predictive,
}

#[derive(Debug, Clone)]
pub struct Fact {
    pub name: String,
    pub value: f64,
    pub unit: String,
    pub basis: Basis,
    pub source: Option<String>,
    pub uncertainty: Option<f64>,
    pub valid: Option<String>,
}

#[derive(Debug, Clone, Default)]
pub struct PhaseFrac {
    pub solid: f64, // crystalline+amorphous share
    pub liquid: f64,
    pub gas: f64, // present in model, supported later
}

#[derive(Debug, Clone, Default)]
pub struct Composition {
    /// Mass fractions keyed by element/compound id ("C", "SiO2", ...).
    pub mass_frac: HashMap<String, f64>,
    pub stoichiometry: Option<String>,
    pub crystal: Option<String>, // "diamond", "graphite", "hcp", ...
    pub bonding: Option<String>, // "covalent", "ionic", "metallic", ...
    pub microstructure: Option<String>, // grain size/orientation/porosity note
    pub porosity: Option<f64>,
    pub phase: PhaseFrac,
    pub processing: Option<String>,
}

#[derive(Debug, Clone)]
pub struct MaterialDef {
    /// Stable external identity and its fixed numeric wire alias. Neither is a vector offset.
    pub id: String,
    pub wire_id: u32,
    pub reference_c: f64,
    pub incompressible_melt: bool,
    pub name: String,
    pub acts_as: String, // family: grains|paste|melt|water|snow|rock 1..4
    pub arrangement_index: Option<usize>,
    pub composition: Composition,
    pub facts: Vec<Fact>,
    pub db_version: String,
}

impl MaterialDef {
    pub fn fact(&self, name: &str) -> Option<&Fact> {
        self.facts.iter().find(|f| f.name == name)
    }
    pub fn value(&self, name: &str) -> Option<f64> {
        self.fact(name).map(|f| f.value)
    }
}

/// Per-property combination, not one universal law.
pub trait PropertyModel: Send + Sync {
    fn name(&self) -> &'static str;
    fn valid_range(&self) -> Option<String> {
        None
    }
    fn validity_error(&self) -> Result<()> {
        Ok(())
    }
}

pub struct Additive {
    pub property: String,
}
impl Additive {
    /// Mass, element inventories: sum by fraction.
    pub fn combine(frac: &[f64], val: &[f64]) -> f64 {
        frac.iter().zip(val).map(|(f, v)| f * v).sum()
    }
}
impl PropertyModel for Additive {
    fn name(&self) -> &'static str {
        "additive"
    }
}

pub struct VolumeMixture;
impl VolumeMixture {
    pub fn density(frac_mass: &[f64], rho: &[f64]) -> f64 {
        let s: f64 = frac_mass
            .iter()
            .zip(rho)
            .map(|(w, r)| w / r.max(1e-9))
            .sum();
        1.0 / s.max(1e-12)
    }
}
impl PropertyModel for VolumeMixture {
    fn name(&self) -> &'static str {
        "volume-mixture"
    }
}

pub struct Homogenization;
impl Homogenization {
    pub fn voigt(frac: &[f64], m: &[f64]) -> f64 {
        m.iter().zip(frac).map(|(x, f)| x * f).sum()
    }
    pub fn reuss(frac: &[f64], m: &[f64]) -> f64 {
        let s: f64 = frac.iter().zip(m).map(|(f, x)| f / x.max(1e-9)).sum();
        1.0 / s.max(1e-12)
    }
    pub fn hill(frac: &[f64], m: &[f64]) -> f64 {
        0.5 * (Self::voigt(frac, m) + Self::reuss(frac, m))
    }
}
impl PropertyModel for Homogenization {
    fn name(&self) -> &'static str {
        "homogenization"
    }
}

pub struct InterfaceFriction;
impl InterfaceFriction {
    /// Coulomb-like: effective mu for pair, never a bulk average.
    pub fn pair(mu_a: f64, mu_b: f64) -> f64 {
        (mu_a * mu_b).sqrt()
    }
}
impl PropertyModel for InterfaceFriction {
    fn name(&self) -> &'static str {
        "interface-friction"
    }
}

pub struct PhaseEquilibrium;
impl PhaseEquilibrium {
    pub fn refuse_universal_mean() -> Result<()> {
        Err(Error::Unsupported(
            "no universal combine for phase behavior; use phase-equilibrium data".into(),
        ))
    }
}
impl PropertyModel for PhaseEquilibrium {
    fn name(&self) -> &'static str {
        "phase-equilibrium"
    }
}

pub type Err<T> = std::result::Result<T, Error>;

#[derive(Debug, Clone, Default)]
pub struct Arrangement {
    pub bottom_to_top: Vec<String>,
    pub rock_breaks_into: String,
}
#[derive(Debug, Clone, Default)]
pub struct MaterialDb {
    pub version: String,
    pub arrangement: Arrangement,
    pub defs: Vec<MaterialDef>,
    /// Constituent identifier to elemental mass fractions.
    pub formulae: HashMap<String, Vec<(String, f64)>>,
}
/// General science elemental table — periodic table of the elements with
/// atomic numbers, symbols, and standard atomic weights. This is NOT
/// Earth-specific; any world may opt to load it or define its own
/// elemental inventory from scratch. No material records (water, rock,
/// snow) are pre-supposed; only pure element identities and masses.
/// Elements with no CIAAW standard atomic weight (no terrestrial
/// isotopic composition): Tc, Pm, and Z = 84..=118 except Th, Pa, U,
/// which do have standard weights. Their records in science_elements
/// carry isotope mass numbers instead.
fn is_mass_number(symbol: &str) -> bool {
    matches!(
        symbol,
        "Tc" | "Pm" | "Po" | "At" | "Rn" | "Fr" | "Ra" | "Ac" | "Np" | "Pu"
            | "Am" | "Cm" | "Bk" | "Cf" | "Es" | "Fm" | "Md" | "No" | "Lr"
            | "Rf" | "Db" | "Sg" | "Bh" | "Hs" | "Mt" | "Ds" | "Rg" | "Cn"
            | "Nh" | "Fl" | "Mc" | "Lv" | "Ts" | "Og"
    )
}

pub fn science_elements() -> MaterialDb {
    use crate::materials::Basis;
    let mut db = MaterialDb::new("science-elements");
    // Atomic masses, referenced to 12C = 12.0 exactly. Two kinds of
    // record, labeled per element in its fact source (F8, 2026-12-26):
    // elements with a terrestrial isotopic composition carry CIAAW
    // 2021 abridged standard atomic weights; elements without one
    // (Tc, Pm, and Po..Og except Th, Pa, U) carry the mass number of
    // their most abundant/longest-lived isotope — a bracketed
    // convention, NOT a CIAAW weight. Unspecified constituents
    // remain unresolved.
    for (symbol, mass) in [
        ("H", 1.0080),
        ("He", 4.0026),
        ("Li", 6.94),
        ("Be", 9.0122),
        ("B", 11.011),
        ("C", 12.011),
        ("N", 14.007),
        ("O", 15.999),
        ("F", 18.998),
        ("Ne", 20.180),
        ("Na", 22.990),
        ("Mg", 24.305),
        ("Al", 26.982),
        ("Si", 28.085),
        ("P", 30.974),
        ("S", 32.06),
        ("Cl", 35.45),
        ("Ar", 39.948),
        ("K", 39.098),
        ("Ca", 40.078),
        ("Sc", 44.956),
        ("Ti", 47.867),
        ("V", 50.942),
        ("Cr", 51.996),
        ("Mn", 54.938),
        ("Fe", 55.845),
        ("Co", 58.933),
        ("Ni", 58.693),
        ("Cu", 63.546),
        ("Zn", 65.38),
        ("Ga", 69.723),
        ("Ge", 72.630),
        ("As", 74.922),
        ("Se", 78.971),
        ("Br", 79.904),
        ("Kr", 83.80),
        ("Rb", 85.468),
        ("Sr", 87.62),
        ("Y", 88.906),
        ("Zr", 91.224),
        ("Nb", 92.906),
        ("Mo", 95.94),
        ("Tc", 98.0),
        ("Ru", 101.07),
        ("Rh", 102.91),
        ("Pd", 106.42),
        ("Ag", 107.87),
        ("Cd", 112.41),
        ("In", 114.82),
        ("Sn", 118.71),
        ("Sb", 121.76),
        ("Te", 127.60),
        ("I", 126.90),
        ("Xe", 131.29),
        ("Cs", 132.91),
        ("Ba", 137.33),
        ("La", 138.91),
        ("Ce", 140.12),
        ("Pr", 140.91),
        ("Nd", 144.24),
        ("Pm", 145.0),
        ("Sm", 150.36),
        ("Eu", 151.97),
        ("Gd", 157.25),
        ("Tb", 158.93),
        ("Dy", 162.50),
        ("Ho", 164.93),
        ("Er", 167.26),
        ("Tm", 168.93),
        ("Yb", 173.04),
        ("Lu", 174.97),
        ("Hf", 178.49),
        ("Ta", 180.95),
        ("W", 183.84),
        ("Re", 186.21),
        ("Os", 190.23),
        ("Ir", 192.22),
        ("Pt", 195.08),
        ("Au", 196.97),
        ("Hg", 200.59),
        ("Tl", 204.38),
        ("Pb", 207.2),
        ("Bi", 208.98),
        ("Po", (209.0)),
        ("At", (210.0)),
        ("Rn", (222.0)),
        ("Fr", (223.0)),
        ("Ra", (226.0)),
        ("Ac", (227.0)),
        ("Th", 232.04),
        ("Pa", 231.04),
        ("U", 238.03),
        ("Np", (237.0)),
        ("Pu", (244.0)),
        ("Am", (243.0)),
        ("Cm", (247.0)),
        ("Bk", (247.0)),
        ("Cf", (251.0)),
        ("Es", (252.0)),
        ("Fm", (257.0)),
        ("Md", (258.0)),
        ("No", (259.0)),
        ("Lr", (262.0)),
        ("Rf", (267.0)),
        ("Db", (268.0)),
        ("Sg", (269.0)),
        ("Bh", (270.0)),
        ("Hs", (270.0)),
        ("Mt", (276.0)),
        ("Ds", (281.0)),
        ("Rg", (282.0)),
        ("Cn", (285.0)),
        ("Nh", (284.0)),
        ("Fl", (289.0)),
        ("Mc", (289.0)),
        ("Lv", (293.0)),
        ("Ts", (294.0)),
        ("Og", (294.0)),
    ] {
        db.register_element(
            symbol,
            db.defs.len() as u32 + 1000,
            symbol,
            mass,
            crate::materials::PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
            vec![Fact {
                name: "atomic_mass".into(),
                value: mass,
                unit: "u".into(),
                basis: if is_mass_number(symbol) {
                    Basis::Derived
                } else {
                    Basis::Measured
                },
                source: Some(if is_mass_number(symbol) {
                    "Isotope mass number (bracketed convention); no CIAAW standard atomic weight exists for this element".into()
                } else {
                    "CIAAW 2021 abridged values".into()
                }),
                valid: None,
                uncertainty: None,
            }],
        )
        .unwrap();
        db.formulae.insert(symbol.into(), vec![(symbol.into(), 1.0)]);
    }
    db
}

impl MaterialDb {
    pub fn new(version: &str) -> Self {
        Self {
            version: version.to_string(),
            arrangement: Arrangement::default(),
            defs: vec![],
            formulae: HashMap::new(),
        }
    }
    pub fn register(&mut self, def: MaterialDef) -> Result<()> {
        if def.id.is_empty()
            || self
                .defs
                .iter()
                .any(|d| d.id == def.id || d.wire_id == def.wire_id)
        {
            return Err(Error::Unsupported(
                "duplicate or empty material identity".into(),
            ));
        }
        self.defs.push(def);
        Ok(())
    }
    pub fn resolve(&self, wire: u32) -> Option<&MaterialDef> {
        self.defs.iter().find(|d| d.wire_id == wire)
    }
    pub fn handle(&self, id: &str) -> Option<crate::foundation::Handle> {
        self.defs
            .iter()
            .find(|d| d.id == id)
            .map(|d| crate::foundation::Handle::new(d.wire_id, 1))
    }
}

// ---- Legacy constants, preserved from earth.toml (verbatim structure) ----
pub const ARRANGEMENT_BOTTOM_TO_TOP: &[&str] = &["rubble", "sand", "mud", "lava", "water", "snow"];

/// Yield stress (Pa) for a material handle index; None if DB has no yield fact (elastic-only).
pub fn yield_for_index(db: &MaterialDb, index: u32) -> Option<f64> {
    if let Some(def) = db.resolve(index) {
        if let Some(s) = def.value("yield_stress") {
            return Some(s);
        }
    }
    None
}

/// Isotropic hardening modulus H (Pa per unit accumulated plastic
/// strain, sigma_y = sigma_y0 + H * pbar); None if the DB carries no
/// hardening fact for the material. No Earth-preset material carries
/// one yet: production hardening is 0 (perfect plasticity) until
/// measured data is added — the value comes from data, never a
/// hardcoded constant at the call site.
/// (mu, lambda, density) for a material index when it carries the
/// full elastic fact set — the same triple the production stress
/// path requires (mirrors Particle::elastic_parameters).
pub fn elastic_for_index(db: &MaterialDb, index: u32) -> Option<(f64, f64, f64)> {
    let d = db.resolve(index)?;
    let e = d.value("young_modulus")?;
    let nu = d.value("poisson_ratio")?;
    let mu = e / (2. * (1. + nu));
    let lam = 2. * mu * nu / (1. - 2. * nu);
    let rho = d.value("density")?;
    Some((mu, lam, rho))
}

/// Drucker-Prager slope M = 6 sin(phi) / (3 - sin(phi)) with
/// phi = atan(friction), from the material's friction fact
/// (Mohr-Coulomb matched in triaxial compression). None when the
/// material carries no friction measurement: its yield then stays
/// pressure-independent rather than borrowing a slope.
/// Drucker-Prager slope from a friction coefficient
/// (tan(phi)): M = 6 sin(phi) / (3 - sin(phi)), the
/// Mohr-Coulomb triaxial-compression match.
pub fn dp_slope_from_friction(fr: f64) -> f64 {
    let sin_phi = fr / (1.0 + fr * fr).sqrt();
    6.0 * sin_phi / (3.0 - sin_phi)
}

pub fn dp_slope_for_index(db: &MaterialDb, index: u32) -> Option<f64> {
    let fr = db.resolve(index)?.value("friction")?;
    Some(dp_slope_from_friction(fr))
}

/// Damage parameters for a material, when it carries them:
/// (onset max-principal Hencky strain, failure strain). The
/// volumetric backend grows a per-particle scalar damage
/// toward 1 across this interval under tension and degrades
/// the elastic moduli by (1 - dmg).
pub fn damage_for_index(db: &MaterialDb, index: u32) -> Option<(f64, f64)> {
    let d = db.resolve(index)?;
    Some((
        d.value("tensile_strength").zip(d.value("young_modulus"))
            .map(|(ft, e)| ft / e)
            .or_else(|| d.value("damage_onset_strain"))?,
        d.value("damage_failure_strain")?,
    ))
}

/// Compressible-EOS parameters for a material, when it
/// carries them: (reference density kg/m3, Tait B in Pa,
/// Tait gamma). Materials with EOS facts and no elastic
/// moduli take the compressible pressure path in the
/// volumetric backend (sigma = -p I, p from eos_tait at the
/// particle's current density rho0 / det(F)).
pub fn eos_for_index(db: &MaterialDb, index: u32) -> Option<(f64, f64, f64)> {
    let d = db.resolve(index)?;
    Some((
        d.value("density")?,
        d.value("tait_b")?,
        d.value("tait_gamma")?,
    ))
}

/// mu(I) rheology parameters for a material, when it carries
/// them: (mu_static, mu_dynamic, I0, grain_diameter_m). The
/// production plasticity path evaluates mu(I) per particle from
/// the local shear rate and confining pressure and converts it
/// to a Drucker-Prager slope; materials without these facts use
/// their static friction slope (or none).
pub fn mu_i_for_index(db: &MaterialDb, index: u32) -> Option<(f64, f64, f64, f64)> {
    let d = db.resolve(index)?;
    Some((
        d.value("mu_i_static")?,
        d.value("mu_i_dynamic")?,
        d.value("mu_i_i0")?,
        d.value("grain_diameter")?,
    ))
}

pub fn hardening_for_index(db: &MaterialDb, index: u32) -> Option<f64> {
    db.resolve(index)?.value("hardening_modulus")
}

/// A missing friction measurement is not a material property.
pub fn friction_for_index(db: &MaterialDb, index: u32) -> Option<f64> {
    db.resolve(index)?.value("friction")
}

pub fn earth_db() -> MaterialDb {
    fn f(n: &str, v: f64, u: &str) -> Fact {
        Fact {
            name: n.to_string(),
            value: v,
            unit: u.to_string(),
            basis: Basis::Assumed,
            source: Some("earth.toml (legacy)".into()),
            uncertainty: None,
            valid: None,
        }
    }
    fn sf(n: &str, v: f64, u: &str, basis: Basis, source: &str, valid: &str) -> Fact {
        Fact {
            name: n.to_string(),
            value: v,
            unit: u.to_string(),
            basis,
            source: Some(source.into()),
            uncertainty: None,
            valid: Some(valid.into()),
        }
    }
    fn comp(
        chemistry: &[(&str, f64)],
        crystal: &str,
        bonding: &str,
        micro: &str,
        porosity: Option<f64>,
        phase: PhaseFrac,
    ) -> Composition {
        let mut c = Composition::default();
        for (k, w) in chemistry {
            c.mass_frac.insert(k.to_string(), *w);
        }
        c.crystal = Some(crystal.into());
        c.bonding = Some(bonding.into());
        c.microstructure = Some(micro.into());
        c.porosity = porosity;
        c.phase = phase;
        c
    }
    fn ice_water_facts(mut facts: Vec<Fact>) -> Vec<Fact> {
        for (key, value, unit, source) in [
            (
                "melting_point",
                0.,
                "degC",
                "Pure water reference near 1 atm",
            ),
            ("reference_pressure",100000.,"Pa","Pure water reference"),
            ("pressure_min",100000.,"Pa","Lower calibration limit of linear approximation"),
            ("pressure_max",10000000.,"Pa","Upper test limit of linear approximation"),
            (
                "melting_slope",
                -7.42e-8,
                "K/Pa",
                "Dynamics of Ice Sheets and Glaciers, pure ice pressure coefficient",
            ),
            (
                "latent_fusion",
                333500.,
                "J/kg",
                "Physics of Glaciers I, HS 2013, table of ice properties",
            ),
            (
                "solid_heat_capacity",
                2093.,
                "J/(kg K)",
                "Physics of Glaciers I, HS 2013, table of ice properties",
            ),
            (
                "heat_capacity",
                4186.,
                "J/(kg K)",
                "Legacy water reference, constant approximation",
            ),
        ] {
            let mut fact = f(key, value, unit);
            fact.source = Some(source.into());
            fact.valid = Some("Pure ice/water near melting, ambient pressure".into());
            facts.push(fact);
        }
        facts
    }
    fn loose_quartz(mut facts: Vec<Fact>) -> Vec<Fact> {
        for (name, value, unit, source, valid) in [
            (
                "heat_capacity",
                44.57 / 0.0600843,
                "J/(kg K)",
                "NIST SRD 69 quartz, 298 K",
                "Dry quartz near room temperature",
            ),
            (
                "young_modulus",
                200. * 47880.25898,
                "Pa",
                "FHWA NHI-14-007 Table 4.3a, midpoint 200 ksf",
                "Loose fine sand, small strain estimate",
            ),
            (
                "poisson_ratio",
                0.25,
                "1",
                "FHWA NHI-14-007 Table 4.3a",
                "Loose fine sand, small strain estimate",
            ),
        ] {
            let mut fact = f(name, value, unit);
            fact.source = Some(source.into());
            fact.valid = Some(valid.into());
            fact.basis = Basis::Derived;
            facts.push(fact);
        }
        facts
    }
    let mut db = MaterialDb::new("earth-reference-2");
    // CIAAW abridged atomic weights. Unspecified constituents remain unresolved.
    let formulae_table: [(&str, &[(&str, f64)]); 5] = [
        ("H2O", &[("H", 2. * 1.0080), ("O", 15.999)]),
        ("SiO2", &[("Si", 28.085), ("O", 2. * 15.999)]),
        ("N2", &[("N", 2. * 14.007)]),
        ("O2", &[("O", 2. * 15.999)]),
        ("Ar", &[("Ar", 39.948)]),
    ];
    for (formula, parts) in formulae_table {
        let molar_mass: f64 = parts.iter().map(|(_, mass)| mass).sum();
        db.formulae.insert(
            formula.into(),
            parts
                .iter()
                .map(|(e, m)| (e.to_string(), m / molar_mass))
                .collect(),
        );
    }
    db.arrangement = Arrangement {
        bottom_to_top: ARRANGEMENT_BOTTOM_TO_TOP
            .iter()
            .map(|s| s.to_string())
            .collect(),
        rock_breaks_into: "rubble".into(),
    };
    let mk = |id: &str,
              wire_id: u32,
              reference_c: f64,
              incompressible_melt: bool,
              name: &str,
              acts: &str,
              idx: Option<usize>,
              c: Composition,
              facts: Vec<Fact>| MaterialDef {
        id: id.into(),
        wire_id,
        reference_c,
        incompressible_melt,
        name: name.into(),
        acts_as: acts.into(),
        arrangement_index: idx,
        composition: c,
        facts,
        db_version: "earth-reference-2".into(),
    };
    db.register(mk(
        "silicate.rubble",
        0,
        20.,
        false,
        "rubble",
        "grains",
        Some(0),
        comp(
            &[("SiO2", 1.0)],
            "polycrystalline",
            "ionic",
            "angular rubble, cemented",
            Some(0.4),
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        vec![
            f("density", 1800.0, "kg/m3"),
            f("friction", 0.7, ""),
            f("porosity", 0.4, ""),
            f("seepage", 1e-2, "m/s"),
            f("cement_strength", 5e6, "Pa"),
            f("breaking_slip", 0.05, "m"),
            sf("young_modulus", 5.0e7, "Pa", Basis::Assumed,
                "Rockfill/rubble-fill modulus range 20-100 MPa; mid-range placeholder",
                "Angular cemented rubble, small strain"),
            sf("poisson_ratio", 0.30, "1", Basis::Assumed,
                "Typical granular rockfill 0.25-0.35",
                "Angular cemented rubble"),
            sf("yield_stress", 5e6, "Pa", Basis::Assumed,
                "Legacy cement_strength value carried as the constant yield cap (identification, not a measurement)",
                "Cemented rubble"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "quartz.loose-fine",
        1,
        20.,
        false,
        "sand",
        "grains",
        Some(1),
        comp(
            &[("SiO2", 1.0)],
            "quartz",
            "covalent",
            "rounded grains",
            Some(0.4),
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        {
            let mut v = loose_quartz(vec![
            f("density", 1600.0, "kg/m3"),
            f("friction", 0.6, ""),
            f("porosity", 0.4, ""),
            f("seepage", 1e-3, "m/s"),
            f("lift_stress", 0.8, "Pa"),
            f("settling_speed", 0.1, "m/s"),
            f("cement_strength", 5e6, "Pa"),
            f("breaking_slip", 0.05, "m"),
            ]);
            v.push(sf("yield_stress", 500.0, "Pa", Basis::Assumed,
                "Loose dry quartz sand is cohesionless: its true Drucker-Prager intercept is ~0 and the cap is carried by the pressure slope. 500 Pa is an upper-bound residual (literature reports 0-1 kPa apparent cohesion for dry sand) and a numerical floor for the return mapping, NOT a measured cohesion. The previous 2.0e4 Pa value was the pressure term M*p evaluated at 1 m of self-overburden (M = 1.24, p = 15.7 kPa) mislabeled as an intercept - it double-counted confinement once the slope was applied in production (audit finding, 2026-12-26).",
                "Loose fine sand; intercept of the pressure-dependent cap"));
            v.push(sf("mu_i_static", 0.38, "1", Basis::Derived,
                "mu(I) rheology (Jop, Forterre & Pouliquen, Nature 2006): mu_s = 0.38 measured for dry glass beads; dry quartz sand reports 0.35-0.40. Adopted as the I -> 0 friction limit for loose fine sand.",
                "Dry loose fine sand, quasi-static limit"));
            v.push(sf("mu_i_dynamic", 0.64, "1", Basis::Derived,
                "mu(I) rheology (Jop, Forterre & Pouliquen, Nature 2006): mu_2 = 0.64 for dry glass beads, the I -> infinity friction limit. Adopted for loose fine sand pending a sand-specific measurement.",
                "Dry loose fine sand, rapid-flow limit"));
            v.push(sf("mu_i_i0", 0.279, "1", Basis::Derived,
                "mu(I) rheology (Jop, Forterre & Pouliquen, Nature 2006): I_0 = 0.279 for dry glass beads, the inertial-number scale of the static-dynamic transition.",
                "Dry granular flow"));
            v.push(sf("grain_diameter", 3.0e-4, "m", Basis::Assumed,
                "Fine sand grade is 0.2-0.4 mm (Wentworth scale); mid-range 0.3 mm. Sets the inertial number I = gamma_dot * d / sqrt(p / rho).",
                "Loose fine sand"));
            v
        },
    ))
    .expect("unique built-in material");
    db.register(mk(
        "clay.suspension",
        2,
        20.,
        false,
        "mud",
        "paste",
        Some(2),
        comp(
            &[("clay", 1.0), ("SiO2", 0.0)],
            "amorphous",
            "mixed",
            "flocculated suspension",
            None,
            PhaseFrac {
                solid: 0.6,
                liquid: 0.4,
                gas: 0.0,
            },
        ),
        vec![
            f("density", 1800.0, "kg/m3"),
            f("yield_stress", 200.0, "Pa"),
            f("viscosity", 50.0, "Pa s"),
            f("bond_strength", 400.0, "Pa"),
            f("breaking_slip", 0.2, "m"),
            f("healing", 2e-3, "1/s"),
            sf("young_modulus", 5.0e4, "Pa", Basis::Derived,
                "Soft-clay correlation E ~ 250 * su with su = 200 Pa (this material's yield_stress); order-of-magnitude, pending calibration",
                "Soft saturated clay paste, small strain"),
            sf("poisson_ratio", 0.45, "1", Basis::Assumed,
                "Saturated soft paste, near-incompressible",
                "Soft saturated clay paste"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "silicate.melt",
        3,
        1150.,
        true,
        "lava",
        "melt",
        Some(3),
        comp(
            &[("SiO2", 1.0)],
            "amorphous",
            "ionic",
            "molten silicate",
            None,
            PhaseFrac {
                solid: 0.0,
                liquid: 1.0,
                gas: 0.0,
            },
        ),
        vec![
            f("density", 2700.0, "kg/m3"),
            f("yield_stress", 20.0, "Pa"),
            f("viscosity", 100.0, "Pa s"),
            f("viscosity_at", 1150.0, "C"),
            f("stiffening", 0.046, "1/C"),
            f("emissivity", 0.6, ""),
            f("heat_capacity", 1200.0, "J/(kg C)"),
            f("solid_below", 1000.0, "C"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "h2o.bulk",
        4,
        20.,
        true,
        "water",
        "water",
        Some(4),
        comp(
            &[("H2O", 1.0)],
            "liquid",
            "hydrogen-bonded",
            "pure liquid",
            None,
            PhaseFrac {
                solid: 0.0,
                liquid: 1.0,
                gas: 0.0,
            },
        ),
        ice_water_facts(vec![
            f("density", 1000.0, "kg/m3"),
            f("manning", 0.03, "s/m^(1/3)"),
            f("bond_strength", 1e5, "Pa"),
            f("ice_friction", 0.05, ""),
            f("slush_locks_at", 0.4, ""),
        ]),
    ))
    .expect("unique built-in material");
    db.register(mk(
        "h2o.sintered",
        5,
        0.,
        true,
        "snow",
        "snow",
        Some(5),
        comp(
            &[("H2O", 1.0)],
            "ice-Ih",
            "hydrogen-bonded",
            "sintered dendritic",
            None,
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        {
            let mut v = ice_water_facts(vec![
            f("density", 300.0, "kg/m3"),
            f("friction", 0.45, ""),
            f("yield_stress", 50.0, "Pa"),
            f("bond_strength", 1000.0, "Pa"),
            f("breaking_slip", 0.01, "m"),
            f("healing", 1e-4, "1/s"),
            ]);
            v.push(sf("young_modulus", 5.0e6, "Pa", Basis::Derived,
                "Mellor (1975) quasi-static band E = 0.2-20 MPa for snow density 100-350 kg/m3 (via van Herwijnen et al. 2016, J. Glaciol. 62(236)); mid-band at rho = 300 kg/m3",
                "Sintered snow near 300 kg/m3, quasi-static small strain"));
            v.push(sf("poisson_ratio", 0.25, "1", Basis::Derived,
                "Mellor (1975): snow nu in 0.2-0.33; conventional 0.25",
                "Sintered snow near 300 kg/m3"));
            v
        },
    ))
    .expect("unique built-in material");
    db.register(mk(
        "silicate.intact",
        6,
        20.,
        false,
        "rock",
        "rock 1",
        None,
        comp(
            &[("SiO2", 1.0)],
            "polycrystalline",
            "ionic",
            "intact rock",
            None,
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        vec![
            f("strength", 1e7, "Pa"),
            f("density", 2650.0, "kg/m3"),
            sf("young_modulus", 4.6e10, "Pa", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass modulus from intact granite Ei = 50 GPa at GSI 85: factor 0.93",
                "Silicate rock mass at GSI 85; placeholder pending site data"),
            sf("poisson_ratio", 0.25, "1", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass Poisson relation nu = 0.32 - 0.0015 * GSI at GSI 85 (intact granite conventionally 0.25)",
                "Silicate rock mass at GSI 85"),
            sf("yield_stress", 1e7, "Pa", Basis::Assumed,
                "Legacy strength value carried as the constant yield cap (identification, not a measurement)",
                "Silicate rock mass at GSI 85"),
            sf("tensile_strength", 5.98e6, "Pa", Basis::Derived,
                "Effective uniaxial peak from the existing onset strain times E (0.00013 * 46 GPa). Independent of plastic yield.",
                "Intact silicate rock, legacy calibration pending measurements"),
            sf("damage_failure_strain", 2.6e-4, "1", Basis::Derived,
                "Legacy terminal Hencky strain for linear damage, pending fracture energy calibration.",
                "Intact silicate rock in tension"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "silicate.weathered",
        7,
        20.,
        false,
        "rock, second kind",
        "rock 2",
        None,
        comp(
            &[("SiO2", 1.0)],
            "polycrystalline",
            "ionic",
            "weathered rock",
            None,
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        vec![
            f("strength", 3e5, "Pa"),
            f("density", 2500.0, "kg/m3"),
            sf("young_modulus", 2.0e10, "Pa", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass modulus from intact granite Ei = 50 GPa at GSI 55: factor 0.41",
                "Silicate rock mass at GSI 55; placeholder pending site data"),
            sf("poisson_ratio", 0.24, "1", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass Poisson relation nu = 0.32 - 0.0015 * GSI at GSI 55 (intact granite conventionally 0.25)",
                "Silicate rock mass at GSI 55"),
            sf("yield_stress", 3e5, "Pa", Basis::Assumed,
                "Legacy strength value carried as the constant yield cap (identification, not a measurement)",
                "Silicate rock mass at GSI 55"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "silicate.fractured",
        8,
        20.,
        false,
        "rock, third kind",
        "rock 3",
        None,
        comp(
            &[("SiO2", 1.0)],
            "polycrystalline",
            "ionic",
            "fractured rock",
            None,
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        vec![
            f("strength", 5e4, "Pa"),
            f("density", 2400.0, "kg/m3"),
            sf("young_modulus", 5.7e9, "Pa", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass modulus from intact granite Ei = 50 GPa at GSI 35: factor 0.11",
                "Silicate rock mass at GSI 35; placeholder pending site data"),
            sf("poisson_ratio", 0.27, "1", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass Poisson relation nu = 0.32 - 0.0015 * GSI at GSI 35 (intact granite conventionally 0.25)",
                "Silicate rock mass at GSI 35"),
            sf("yield_stress", 5e4, "Pa", Basis::Assumed,
                "Legacy strength value carried as the constant yield cap (identification, not a measurement)",
                "Silicate rock mass at GSI 35"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "silicate.weak",
        9,
        20.,
        false,
        "rock, fourth kind",
        "rock 4",
        None,
        comp(
            &[("SiO2", 1.0)],
            "polycrystalline",
            "ionic",
            "weak rock",
            None,
            PhaseFrac {
                solid: 1.0,
                liquid: 0.0,
                gas: 0.0,
            },
        ),
        vec![
            f("strength", 4.6e3, "Pa"),
            f("density", 2200.0, "kg/m3"),
            sf("young_modulus", 1.8e9, "Pa", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass modulus from intact granite Ei = 50 GPa at GSI 15: factor 0.036",
                "Silicate rock mass at GSI 15; placeholder pending site data"),
            sf("poisson_ratio", 0.30, "1", Basis::Derived,
                "Hoek-Diederichs (2006) rock-mass Poisson relation nu = 0.32 - 0.0015 * GSI at GSI 15 (intact granite conventionally 0.25)",
                "Silicate rock mass at GSI 15"),
            sf("yield_stress", 4.6e3, "Pa", Basis::Assumed,
                "Legacy strength value carried as the constant yield cap (identification, not a measurement)",
                "Silicate rock mass at GSI 15"),
        ],
    ))
    .expect("unique built-in material");
    db.register(mk(
        "air.dry",
        10,
        20.,
        false,
        "dry air",
        "gas",
        None,
        comp(
            &[("N2", 0.7552), ("O2", 0.2319), ("Ar", 0.0129)],
            "gas",
            "molecular",
            "dry air mixture at standard conditions",
            None,
            PhaseFrac {
                solid: 0.0,
                liquid: 0.0,
                gas: 1.0,
            },
        ),
        vec![
            sf("density", 1.225, "kg/m3", Basis::Derived,
                "International Standard Atmosphere sea level, 15 degC",
                "Dry air at 1 atm, 15 degC"),
            sf("tait_b", 101325.0, "Pa", Basis::Derived,
                "For an isentropic ideal gas p_abs = p0 (rho/rho0)^gamma, so the Tait form p = B ((rho/rho0)^gamma - 1) with B = p0 = 101325 Pa reproduces ideal-gas acoustics at the reference state; c0 = sqrt(gamma p0 / rho0) = 340 m/s",
                "Dry air near 1 atm"),
            sf("tait_gamma", 1.4, "1", Basis::Derived,
                "Heat-capacity ratio of a diatomic ideal gas",
                "Dry air, room temperature"),
            f("heat_capacity", 1005.0, "J/(kg C)"),
        ],
    ))
    .expect("unique built-in material");
    db
}


impl MaterialDb {
    /// Supply stoichiometric counts and molar masses in a consistent unit.
    /// This preserves the difference between species and elemental inventories.
    pub fn define_formula(&mut self,id:&str,atoms:&[(&str,u32,f64)])->Result<()>{
        if id.is_empty() || self.formulae.contains_key(id) || atoms.is_empty(){
            return Err(Error::Unsupported("missing or duplicate formula".into()));
        }
        let mut parts=std::collections::BTreeMap::new();
        let mut total=0.;
        for &(symbol,n,m) in atoms{
            let w=m*n as f64;
            if symbol.is_empty() || !w.is_finite() || w<=0. || parts.insert(symbol.to_string(),w).is_some(){
                return Err(Error::Unsupported("invalid elemental contribution".into()));
            }
            total+=w;
        }
        if !total.is_finite(){return Err(Error::Unsupported("invalid molar mass".into()));}
        self.formulae.insert(id.into(),parts.into_iter().map(|(s,w)|(s,w/total)).collect());
        Ok(())
    }

    /// Register a pure element with an explicit reference state. Wire aliases
    /// are assigned by the host, independent of periodic or registration order.
    pub fn register_element(&mut self,id:&str,wire_id:u32,symbol:&str,reference_c:f64,
        phase:PhaseFrac,facts:Vec<Fact>)->Result<crate::foundation::Handle>{
        if symbol.is_empty() || self.formulae.get(symbol).is_some_and(|v|v.as_slice()!=[(symbol.to_owned(),1.)]){
            return Err(Error::Unsupported("invalid elemental identity".into()));
        }
        self.register(MaterialDef{id:id.into(),wire_id,reference_c,incompressible_melt:false,
            name:id.into(),acts_as:String::new(),arrangement_index:None,
            composition:Composition{mass_frac:HashMap::from([(symbol.into(),1.)]),phase,..Composition::default()},
            facts,db_version:self.version.clone()})?;
        self.formulae.insert(symbol.into(),vec![(symbol.into(),1.)]);
        Ok(crate::foundation::Handle::new(wire_id,1))
    }

    /// Canonical physical inputs for exact restore compatibility. Display
    /// metadata and historical layer placement do not affect this signature.
    pub(crate) fn signature(&self)->Result<Vec<u8>>{
        use std::collections::{BTreeMap,BTreeSet};
        let invalid=||Error::Unsupported("invalid material properties, units or composition".into());
        let normalized=|v:&[f64]|v.iter().all(|x|x.is_finite() && *x>=0.) && (v.iter().sum::<f64>()-1.).abs()<1e-10;
        if self.version.is_empty(){return Err(invalid());}
        let mut out=format!("{:?}",self.version);
        let mut defs=self.defs.iter().collect::<Vec<_>>();
        defs.sort_by_key(|d|d.wire_id);
        let mut ids=BTreeSet::new();
        let mut wires=BTreeSet::new();
        for d in defs{
            let c=&d.composition;
            let p=&c.phase;
            let chemistry=c.mass_frac.iter().collect::<BTreeMap<_,_>>();
            if d.id.is_empty() || !ids.insert(&d.id) || !wires.insert(d.wire_id) ||
               !d.reference_c.is_finite() || d.reference_c<= -273.15 ||
               !normalized(&[p.solid,p.liquid,p.gas]) ||
               !normalized(&chemistry.values().map(|x|**x).collect::<Vec<_>>()) ||
               c.porosity.is_some_and(|p|!(0.0..=1.0).contains(&p)) { return Err(invalid()); }
            let mut props=BTreeMap::new();
            for f in &d.facts{
                if f.name.is_empty() || !f.value.is_finite() || props.insert(&f.name,(&f.unit,f.value)).is_some(){
                    return Err(invalid());
                }
                let ok=match f.name.as_str(){
                    "heat_capacity"|"solid_heat_capacity"=>f.value>0. && matches!(f.unit.as_str(),"J/(kg K)"|"J/(kg C)"),
                    "density"=>f.value>0. && f.unit=="kg/m3",
                    "young_modulus"|"latent_fusion"=>f.value>0. && f.unit==if f.name=="young_modulus"{"Pa"}else{"J/kg"},
                    "poisson_ratio"=>f.value> -1. && f.value<0.5 && f.unit=="1",
                    "pressure_min"|"pressure_max"|"reference_pressure"=>f.unit=="Pa" && f.value>=0.,
                    "melting_point"=>f.unit=="degC" && f.value> -273.15,
                    "melting_slope"=>f.unit=="K/Pa",
                    _=>true,
                };
                if !ok{return Err(invalid());}
            }
            out+=&format!("{:?}",(&d.id,d.wire_id,d.reference_c,d.incompressible_melt,p.solid,p.liquid,c.porosity,
                chemistry,&c.crystal,&c.bonding,&c.microstructure,props));
        }
        for (species,atoms) in self.formulae.iter().collect::<BTreeMap<_,_>>(){
            let mut parts=atoms.clone();
            parts.sort_by(|a,b|a.0.cmp(&b.0));
            if !normalized(&parts.iter().map(|(_,fraction)|*fraction).collect::<Vec<_>>()){return Err(invalid());}
            out+=&format!("{:?}",(species,parts));
        }
        Ok(out.into_bytes())
    }
}
