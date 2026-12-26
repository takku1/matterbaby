//! Conservation accounting, limits, determinism.

use crate::foundation::Result;

#[derive(Debug, Clone, Default, PartialEq)]
pub struct Ledger {
    pub added_kg: f64,
    pub taken_kg: f64,
    pub source_kg: f64,
    pub sink_kg: f64,      // explicit, never hidden
    pub steam_kg: f64,
    pub heat_in_j: f64,
    pub heat_out_j: f64,
    pub melted_j: f64,
    pub frozen_j: f64,
    pub refused: u64,
}
impl Ledger {
    /// Open-system close: M_final = M_init + M_in - M_out per scene.
    pub fn net(&self) -> f64 { self.added_kg + self.source_kg - self.taken_kg - self.sink_kg - self.steam_kg }
}

#[derive(Debug, Clone, PartialEq)]
pub enum Why {
    Stability,
    Method,
    Guess,
}
#[derive(Debug, Clone)]
pub struct Limit {
    pub name: String,
    pub why: Why,
    pub times: u64,
    pub amount: f64,
    pub unit: String,
}

#[derive(Debug, Clone)]
pub struct Conservation {
    pub mass_residual_kg: f64,     // must be 0 exactly for accounting
    pub energy_residual_j: f64,
    pub momentum_residual: f64,
    pub measured: bool,            // false until measured; never asserted
}

/// Historical limit names for regression reports. See MatterTotals for
/// independent measurements of the current continuum state.
pub struct Diagnostics;

impl Diagnostics {
    pub fn limits_legacy() -> Vec<Limit> {
        // Preserved names from original LIMITS (rates/stability/method/guess).
        vec![
            Limit { name: "speed cut to half a cell per step".into(), why: Why::Stability, times: 0, amount: 0.0, unit: "m of depth not moved".into() },
            Limit { name: "ground water flow rate".into(), why: Why::Stability, times: 0, amount: 0.0, unit: "m of water not moved".into() },
            Limit { name: "ground water, a fifth of what is free".into(), why: Why::Stability, times: 0, amount: 0.0, unit: "m of water not moved".into() },
            Limit { name: "contact spring sags over a tenth of a cell".into(), why: Why::Stability, times: 0, amount: 0.0, unit: "m of sag".into() },
            Limit { name: "push of soft ground on a thing".into(), why: Why::Stability, times: 0, amount: 0.0, unit: "N s".into() },
            Limit { name: "loose step under a thing too steep to be a slope".into(), why: Why::Method, times: 0, amount: 0.0, unit: "m left out".into() },
            Limit { name: "contact rounds ran out".into(), why: Why::Method, times: 0, amount: 0.0, unit: "".into() },
            Limit { name: "rock sheds at most 2 m/s".into(), why: Why::Method, times: 0, amount: 0.0, unit: "m of rock kept back".into() },
            Limit { name: "water carries at most 30% silt".into(), why: Why::Guess, times: 0, amount: 0.0, unit: "m of sand left lying".into() },
        ]
    }
    pub fn check_finite(x: f64, label: &str) -> Result<()> {
        if x.is_finite() { Ok(()) } else { Err(crate::foundation::Error::NonFinite(label.into())) }
    }
}

/// Point quadrature about the world origin for particles, plus
/// rigid-body totals (orbital and spin terms, box inertia) for
/// bodies: momentum, angular momentum and kinetic energy cover
/// BOTH subsystems so coupled budgets can close against the
/// metered boundary/projection impulses. Elastic energy is the
/// neo-Hookean strain energy of Fe = F Fp^-1 summed over
/// particles with elastic parameters. Material handles identify
/// inventories, not elements.
#[derive(Debug, Clone)]
pub struct MatterTotals {
    pub mass_kg: f64,
    /// Chemical labels as supplied by the database, including coarse
    /// constituents such as clay. No stoichiometric inference.
    pub element_kg:std::collections::BTreeMap<String,f64>,
    pub unresolved_element_kg:f64,
    pub constituent_kg:std::collections::BTreeMap<String,f64>,
    pub uncharacterized_kg:f64,
    pub missing_heat_capacity_kg:f64,
    pub unsupported_mechanics_kg:f64,
    pub material_kg: std::collections::HashMap<crate::foundation::Handle,f64>,
    pub momentum: crate::foundation::Vec3,
    pub angular_momentum: crate::foundation::Vec3,
    pub kinetic_j: f64,
    pub elastic_j: f64,
    /// Stored internal energy of EOS (compressible-path)
    /// matter, from the Tait adiabat relative to each
    /// material's reference state (T7b). Zero for matter on
    /// the elastic or projection paths.
    pub eos_internal_j: f64,
    /// Cumulative impulse delivered BY the liquid-box walls to the
    /// matter (the reaction the wall absorbs is the negative).
    pub boundary_impulse: crate::foundation::Vec3,
    /// Cumulative kinetic energy removed by liquid-box wall
    /// clamping — the boundary dissipation term of the energy
    /// budget, previously invisible.
    pub boundary_energy_j: f64,
    /// Cumulative momentum change delivered to projection
    /// (liquid) particles by the pressure solve's velocity
    /// assignment, including the wall stop for particles in
    /// outside-box cells. This is the projection's total impulse
    /// on the fluid: internal pressure exchange plus the box's
    /// no-through-flow enforcement, not separable further at
    /// this metering point.
    pub projection_impulse: crate::foundation::Vec3,
    /// Cumulative plastic dissipation: the mechanical work the
    /// return mapping has irreversibly converted out of elastic
    /// energy, summed over particles (yield_eff * d_gamma per
    /// unit reference volume). Metered, not thermalized.
    pub plastic_dissipation_j: f64,
    /// Cumulative damage dissipation: elastic energy released
    /// by damage growth (softening), summed over particles.
    /// Metered, not thermalized - same posture as plasticity.
    pub damage_dissipation_j: f64,
    pub gravitational_j: f64,
    pub sensible_j: f64,
    pub latent_j: f64,
}
