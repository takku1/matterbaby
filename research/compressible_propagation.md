# Compressible propagation in the volumetric backend (N5, 2026-12-26)

## What was built

A production compressible path: a material carrying Tait EOS
facts (`tait_b`, `tait_gamma`, `density`) and no elastic moduli
now produces a pure pressure stress sigma = -p I in
`integrate_points`, with p = eos_tait(rho0/det(F)) scattered
through the same adjoint form as the elastic stress. Dry air
(wire 10) is the first such material: B = p0 = 101325 Pa and
gamma = 1.4 reproduce ideal-gas isentropic acoustics at the
reference state (c0 = sqrt(gamma B / rho0) = 340 m/s). The DB
signature check that rejected gas-phase compositions was
relaxed (the mechanics path now exists), and the volumetric
capability for gas reports Approximate.

Verified: air reports zero unsupported-mechanics mass; a
uniformly compressed block (J = 0.8, +37 kPa) expands
violently (mean particle speed 54.7 m/s in 0.5 ms, J
overshoots to 1.20 - an under-damped pressure oscillation);
momentum is conserved exactly by the internal forces.

## What does NOT work yet: coherent acoustic propagation

A Riemann step (left half J = 0.91, +14 kPa, right half
ambient) should send a shock 1 m down the column in ~2.9 ms
with a plateau velocity u* ~ 16 m/s. Measured instead:

- the interface region oscillates at particle scale
  (+/- 9 m/s) and the oscillation decays in place;
- the station mean 1 m downstream peaks at ~1 m/s (about
  6% of the Riemann plateau), arriving as a slow bulk
  pressurization rather than a front;
- threshold-crossing "speeds" are ill-defined (135 m/s for a
  single-particle 0.3 m/s crossing, ~100 m/s at station-mean
  1 m/s, no consistent value) - the signature of a front that
  thermalizes into grid-scale modes instead of propagating;
- the same experiment with an elastic material (sand bar,
  c_p ~ 204 m/s) shows the same localization, so the defect
  is in the shared transfer/stress discretization, not the
  EOS branch.

## Mechanism

Per-particle stress with linear (tent) kernels: the discrete
force operator -sum_p V_p sigma_p grad(w_p) has a large null
space (hourglass/checkerboard modes). A step in sigma excites
exactly those modes; the grid cannot see alternating particle
velocities, so the front's energy parks in non-propagating
modes. Adding particles per cell (2x2x2) did not cure it -
the null space is a property of the gradient operator's rank,
not of quadrature density.

## Fix direction (future work, in order)

1. Quadratic B-spline kernels (3x3x3 stencil): grad(w) becomes
   linear per cell, the null space shrinks drastically, and
   the N1 gradient-fidelity deficit improves at the same time.
   This is a transfer-wide change; every calibrated gate must
   be re-measured.
2. APIC/MLS transfers (already the N1 open item): the affine
   modes remove the checkerboard degeneracy by construction.

Until one of those lands, compressible flow in the production
backend is a LOCAL pressure response (containment, expansion,
buoyancy-adjacent work), not a wave propagator. The P4 bench
solver remains the verified acoustic reference for the EOS
itself.

## T-cycle correction (2026-12-26): the narrow column was the apparatus

The N5 in-backend Riemann apparatus (0.3 m wide column)
turns out to be geometry-dominated: lateral relief vents
a 0.3 m column in ~0.44 ms (0.15 m at c = 340 m/s), so its
~1 m/s station readings measured the venting, not the
solver. A confined slab (1.5 m wide, axis station 0.3 m
downstream, lateral relief time 2.2 ms) gives the honest
picture for the ~16 m/s Riemann plateau (u* = 15.98):

| scheme | axis @2 ms | peak | max particle vx |
|---|---|---|---|
| tent + centroid (cell 0.1) | 16.4 @ step 20 | 32.3 | 84-99 |
| APIC (cell 0.1) | 13.88 | 28.2 | 44 |
| APIC (cell 0.05) | 14.22 | 16.7 | 38.4 |

Coherent propagation DOES emerge in the backend. APIC's
axis response at fixed time rises slightly more slowly
than tent's, but with 2.5x less particle-scale violence
(maxvx), and refinement moves the axis value toward the
plateau (13.88 -> 14.22 for 2x refinement - slow,
ringing/dispersion-limited convergence, not a speed
error: the bar front runs at 1.01x c_P). The old narrow
column's peak-B diagnostic, for continuity: tent 0.701,
B-spline PIC 1.037, APIC 0.167 - APIC vents a narrow
column laterally more faithfully, which is precisely why
the confined apparatus replaced it. The n5 gate is now
`n5_riemann_confined_plateau` on the confined apparatus.

Verdict update: the backend IS a wave propagator for
elastic/acoustic response at these resolutions; the
remaining defect is dispersion/ringing behind the front,
not propagation speed or coherence.
