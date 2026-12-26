# Convergence study (T-cycle T5, 2026-12-26)

Question: which of the T-cycle's measured deficits shrink
under refinement (numerical) and which persist (physical
or formulation)? All runs under the adopted APIC scheme
unless a comparison scheme is named. Dissipation is
separated using the metered channels: plastic and damage
dissipation are exact identities in the totals (N3/N6),
boundary dissipation is metered (N2), EOS internal energy
is accounted (T7b) - whatever energy loss remains after
those channels is numerical.

## Elastic wave (bar, rock wire 6, c_P = 4564 m/s)

Front speed by scheme at production resolution
(cell 0.2 m, 1 particle/cell): tent + centroid 4508 m/s,
APIC 4609 m/s (1.010x c_P). Interface-velocity peaks:
tent 0.1150 / 0.1056, APIC 0.1047 / 0.1003 (theory
0.1000). Elastic energy (KE + elastic) after 1500 steps:
APIC retains 94.5% with NO plasticity or damage active -
that 5.5% is purely numerical dissipation, ~0.004% per
step. Verdict: converged for engineering purposes; APIC
strictly better than tent on every bar metric.

## Confined acoustic response (Riemann slab, plateau ~16)

| cell | axis @2 ms | peak | maxvx |
|---|---|---|---|
| 0.10 | 13.88 | 28.2 | 44 |
| 0.05 | 14.22 | 16.7 | 38.4 |

The axis value converges toward the plateau slowly
(error 2.12 -> 1.78 for 2x refinement). The peak drops
toward the plateau value - the deficit at fixed time is
energy parked in dispersive ringing behind the front,
not dissipation and not wave-speed error (bar: 1.01x).
Expect slow (sub-linear) amplitude convergence until the
ringing is addressed (e.g. higher-order or flux-limited
transfers - future work, not attempted here).

## Dam break (Ritter front 8.26 m at t = 1 s)

| cell | dt | front | profile err | num. dissipation share |
|---|---|---|---|---|
| 0.25 | 1/240 | 3.108 | 0.091 | 89% of released PE |
| 0.25 | 1/480 | 2.703 | 0.171 | 94% |
| 0.125 | 1/480 | 3.788 | 0.073 | 83% |

Anti-convergence in dt at fixed h (more projection steps
= more dissipation) and only weak convergence in h. The
projection path's dissipation is a formulation property
(cell-marker velocities, partially-filled-cell
exclusion), not a resolution property. No transfer
change (tent, B-spline PIC, APIC) moves the front at all.
Verdict: NOT converged and not convergable within this
formulation; the fix is the surface-aware projection
work flagged since F7/N7.

## EOS expansion (27-particle compressed block)

With T7b accounting, KE + internal energy is traceable:
91.4 J stored at J = 0.8; after 4 ms of free expansion
KE 15.0 J + internal 37.5 J = 52.5 J - 43% numerically
dissipated in an under-resolved 3^3 cloud (the same
small-cloud regime as the oscillator limitation in
gradient_fidelity.md). The accounting is exact; the
dissipation is the small-cloud transfer cost, recorded
not tuned.

## Two-particle oscillator

Halving and quartering dt does not restore the analytic
mode under APIC (see gradient_fidelity.md). The damping
is spatial (kernel/transfer), not temporal.

## Summary

- Elastic/acoustic SPEED: converged (1.01x c_P).
- Acoustic AMPLITUDE at fixed time: converging slowly,
  dispersion-limited.
- Dam front: formulation-limited; refinement is not the
  lever.
- Repose: not a convergence question at current
  resolutions - see historical_benchmarks.md (T6
  exonerates the cohesion floor).
