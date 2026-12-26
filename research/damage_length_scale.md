# Damage length scale and tensile calibration (T-cycle T7a, research only)

No production change was made under this item. Two
findings: one about the material record, one about the
damage model's missing length scale.

## Finding 1: one legacy number is doing two jobs

The audit asked whether rock yield strength was reused
as tensile failure strength. Confirmed from the record
itself (src/materials.rs, silicate.intact, wire 6):

- `strength` = 1e7 Pa (plain fact, no basis note).
- `yield_stress` = 1e7 Pa, Basis::Assumed, source text:
  "Legacy strength value carried as the constant yield
  cap (identification, not a measurement)".
- `damage_onset_strain` = 1.3e-4, Basis::Derived, source
  text: "sigma_t/E = 1e7 / 4.6e10 = 2.2e-4" with onset at
  ~60% of it.
- `damage_failure_strain` = 2.6e-4, Basis::Derived,
  source text: "this material's yield (carried as
  tensile strength) over its modulus ... rounded up to
  the upper end of the granite range (2-3e-4)".

So there is NO independent tensile-strength fact in the
record: the same 1e7 Pa serves as (i) the plasticity
yield cap and (ii) sigma_t for the damage strains. The
two roles are physically different quantities - for
granite, tensile strength is ~7-25 MPa while compressive
yield/UCS is ~100-250 MPa, an order of magnitude apart.
1e7 Pa is a plausible TENSILE value and a very low
compressive yield; the conflation means at least one of
the two paths is calibrated to the wrong regime, and the
record does not say which was intended.

Recommendation (future material work, not this cycle):
split the record into an explicit `tensile_strength`
fact (with a measured granite range as its basis) and a
separately-based yield cap; re-derive the damage strains
from the tensile fact only. Until then, treat rock
damage thresholds as carrying an unquantified
calibration uncertainty of up to ~10x in stress terms.

## Finding 2: the damage law has no length scale

N6's scalar damage grows with max principal Hencky
strain between two fixed strain thresholds and softens
stress by (1 - d). The fracture energy dissipated by a
particle is then ~ sigma_t * eps_f * V_p: it scales with
the particle's volume, so the energy cost of a crack
depends on resolution (in MPM terms, on particle spacing
h). Refine the discretization and the same crack gets
cheaper per unit area - classic strain-softening
localization pathology; crack paths and failure loads
will drift with h.

The standard remedy is crack-band regularization
(Bazant): hold the fracture energy per unit crack AREA
G_f (a material property, J/m^2) constant by scaling the
failure strain with the band width: eps_f(h) = eps_f,ref
* (h_ref / h), so that sigma_t * eps_f(h) * h = const ~
G_f. In this codebase the natural band width is the
particle spacing (particles carry the damage state;
grid-cell size is the alternative and is less local when
particles per cell vary). Implementation sketch for a
future cycle:

1. Add a `fracture_energy` fact (G_f, J/m^2) per brittle
   material, derived from literature K_IC via
   G_f = K_IC^2 / E (granite K_IC ~ 1-3 MPa sqrt(m)
   gives G_f ~ 20-200 J/m^2).
2. At damage evaluation, compute the effective failure
   strain from G_f and the particle's spacing
   (V_p^(1/3)) instead of the fixed fact pair; keep the
   onset strain ratio (~0.5-0.6 of failure) as now.
3. Gate: a notched-bar or single-particle-column tension
   test at two spacings must dissipate the same total
   fracture energy per unit crack area within a stated
   tolerance - that gate is what makes the regularization
   a mechanism rather than a hope.

Interaction with Finding 1: G_f derived from K_IC and
sigma_t from a tensile fact would give the damage model
two independent, measurable anchors - which is exactly
what the current single-number record lacks. Do them
together.
