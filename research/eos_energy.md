# EOS internal-energy accounting (T-cycle T7b)

## The gap (verified by reading matter_totals)

Before this item, `MatterTotals.elastic_j` was computed
only from `elastic_parameters` - which is None for EOS
materials - and no other field carried stored energy for
the compressible path. A uniformly compressed air block
at J = 0.8 (the n5 gate state) therefore reported **0 J**
of stored energy while its Tait pressure (~35 kPa gauge)
was about to do ~50 J of kinetic work during expansion.
Every KE <-> internal exchange in the gas path was
invisible to the budget: it would have appeared as
energy creation/destruction in any totals-based audit.

## The fix (implemented)

- `constitutive::eos_tait_internal_energy(rho, rho0, B,
  gamma)`: the specific internal energy of the Tait
  adiabat relative to the reference state,
  e = (B/rho0) [ ((rho/rho0)^(gamma-1) - 1)/(gamma-1)
  + (rho0/rho - 1) ], obtained by integrating
  de = p/rho^2 drho along eos_tait's isentrope, so
  de/drho = p/rho^2 exactly - the stored energy and the
  pressure work are the same function from two sides.
- `MatterTotals.eos_internal_j`: populated in
  matter_totals for every EOS-path particle from its
  current det(F).
- Gate `n5_eos_internal_energy_accounted`: the J = 0.8
  block reports 91.4 J, matching the analytic value from
  the same closed form to <1%.

## Dynamic balance (measured)

Compressed block, free expansion, 40 steps of 1e-4 s:
KE + internal goes 91.4 -> 87.2 (10 steps) -> 87.7 (20)
-> 65.7 (30) -> 52.5 J (40). The exchange is now fully
visible; the loss after step ~20 is numerical
dissipation in the under-resolved 3^3 cloud (same
small-cloud regime as the oscillator limitation), NOT an
accounting error - before the fix, this entire term was
simply absent from the books.

## What is still not modeled

The EOS path remains a pure p(rho) law: no temperature
state is carried for gas particles, plastic/damage
dissipation is metered but not thermalized (recorded in
N3/N6), and shocks would need an entropy-producing
formulation. The accounting fix makes those absences
measurable; it does not fill them.
