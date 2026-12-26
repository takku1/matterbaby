# Historical analytic benchmarks (N7, 2026-12-26)

Inherited from the legacy gamematerialtest suite (P8 audit,
research/legacy_comparison.md): solver-independent analytic
targets the volumetric engine should eventually meet. Two
were attempted this cycle; both are recorded with their
measurements, met or not.

## Dam break (Ritter)

Legacy target: mean depth-profile error < 1% against Ritter's
exact solution (dry bed, h0 = 1 m).

Volumetric measurement (cell 0.25, liquid box, t = 1 s):
- Depth profile behind the front tracks Ritter well: mean
  error 0.09 m over the first five columns (per-column
  got/want: 0.71/0.73, 0.59/0.64, 0.64/0.56, 0.60/0.48,
  0.60/0.41). The profile shape is right; it is the profile
  of an earlier time.
- Front position: 3.11 m vs Ritter 8.26 m (0.38x). The whole
  evolution runs on a slowed clock.

Interpretation: the projection + cell-marker discretization
(F7) transports the rarefaction at a fraction of the
shallow-water speed. The pressure system excludes partially
filled cells, so the driving gradient acts through fewer
layers than the continuum, and the cell-velocity assignment
dissipates the front. The same ~0.4x wave-speed factor was
measured independently for the EOS gas path (N5) - wave
transport is this discretization's systematic weakness, and
the fix family is the same (better transfers: quadratic
B-splines / APIC; a surface-aware pressure system for the
liquid).

Gates: profile error < 0.12 m (passes at 0.09); front ratio
pinned to [0.30, 0.50] as a characterization.

## Angle of repose

Legacy target: settled piles show steepest slope within
[0.6, 1.1] x the friction coefficient (sand mu = 0.6, so
[0.36, 0.66]).

Volumetric measurement (sand cylinder r = 0.75 m, h = 0.75 m
on a kinematic particle floor, 2.5 s at dt = 1/480): the
pile slumps (mean height drops, mean radius grows) but the
steepest heightfield slope stays ~2.5 - it does NOT relax to
the repose cone. A taller pile (6 layers, 5 s) behaved
worse (elastic bounce artifacts at marginal CFL).

Interpretation: two stacked causes. (1) The explicit return
mapping creeps: at stress states near the Drucker-Prager
cap, each step removes only the trial overshoot produced in
that step, so sustained near-cap flow is far slower than the
physical avalanche timescale. (2) Resolution: a 3-layer pile
is barely a continuum; the surface layer whose failure IS
the repose mechanism is one particle thick and its stress
state is dominated by the block's elastic response. Real
repose is an emergent property of sustained granular flow -
which is also what mu(I) describes at finite shear rate -
but the quasi-static creep path to it is not captured by
this integrator at these resolutions and timescales.

Gate: characterization (slumping + spreading + slopes
remaining above the band), so a future improvement must
update the record deliberately. Repose remains an OPEN
benchmark, not a met one.

## T0 verification of the dam-break reference (T-cycle, 2026-12-26)

Before attributing the 0.38x front ratio to the solver, the
N7 apparatus and its analytic reference were re-derived from
Ritter's solution (dry bed, dam at x0, reservoir depth h0,
t after instantaneous removal):

  h(x,t) = (2 c0 - xi)^2 / (9 g),  xi = (x - x0)/t,
  front at x0 + 2 c0 t,  c0 = sqrt(g h0).

Apparatus as built (tests in src/backends/volumetric.rs,
mod n7_benchmarks):
- Water block x in [0, 2] (8 columns of 0.25 m), y in [0, 1],
  z in [0, 1]: FOUR particle layers at spacing 0.25 m, top
  surface at exactly 1.0 m. So h0 = 1.0 m as the reference
  assumes (an early misreading suggested 1.25 m; the fill is
  k in 0..4, not 0..5).
- Particle mass 15.625 kg = 1000 kg/m^3 x 0.25^3 m^3: water.
- Dry bed (no particles x > 2), zero initial velocity, dam
  plane at x0 = 2, measurement at t = 1 s (240 steps of
  1/240 s). The code's want-profile and front reference
  (2 + 2 sqrt(g) = 8.26 m) reproduce Ritter exactly for
  these parameters, including h(dam) = 4 h0 / 9 and the
  rarefaction head at x0 - c0 t.

Two apparatus limitations, neither of which explains the
shortfall:
1. Domain length: the box ends at x = 8.0 m but the Ritter
   front at t = 1 s is at 8.26 m. A perfect solver's front
   would strike the far wall at t = 6/(2 c0) = 0.96 s, so
   the measurable ratio in THIS box caps near 0.97, and the
   last ~4% of the run is wall-contaminated for a correct
   solver. The measured front (3.11 m) is nowhere near the
   wall, so the wall does not contaminate the N7 number.
2. Finite reservoir: Ritter assumes a semi-infinite
   reservoir. Here the reservoir is 2 m = 2 h0 long; the
   rarefaction head reaches the left wall at t = 2/c0 =
   0.64 s and reflects. After that, even a perfect solver
   departs from Ritter (reservoir depletion), which
   inflates the late-time PROFILE error at the leftmost
   columns. The front itself is fed from the dam region;
   wall-reflected signals travel at most at u + c =
   4 c0/3 and by t = 1 s can have influenced only the
   region x <~ 3.5 m - they cannot produce a 5.15 m front
   shortfall.

Verdict: the analytic reference is CORRECT as implemented;
the 0.38x front ratio is a solver transport property, not
an apparatus artifact. For cleaner future front numbers,
T3/T5 also measure in a lengthened box (x in [0, 12]) where
neither limitation binds at t = 1 s; the inherited gate
keeps the original box so its record stays comparable.

## T-cycle re-measurement (2026-12-26, APIC transfers)

**Dam break.** Front at t = 1 s: **3.108 m** - identical
in the 8 m and 12 m boxes, and unchanged under B-spline
and APIC transfers (profile error 0.091). The liquid path
is a pressure projection with cell-marker velocities; the
particle transfer scheme does not touch it, and T0
verified the Ritter reference itself (h0 = 1.0 m, front
8.26 m at t = 1 s; the 8 m box additionally caps any
measurable ratio at ~0.97). Refinement study (long box):

| cell | dt | front (m) | profile err | numerical dissipation |
|---|---|---|---|---|
| 0.25 | 1/240 | 3.108 | 0.091 | 89% of released PE |
| 0.25 | 1/480 | 2.703 | 0.171 | 94% |
| 0.125 | 1/480 | 3.788 | 0.073 | 83% |

Halving dt at fixed h makes the front SLOWER - the
dissipation is per-projection-step, not CFL-type. Spatial
refinement helps (0.38x -> 0.46x Ritter) but the front
does not converge to Ritter in this path. The blocker is
the projection/cell-marker formulation itself (F7),
exactly as N7 recorded; it is future work, not a transfer
problem.

**Angle of repose.** APIC: pile height 0.875 -> 0.554,
radius 0.529 -> 0.772, steepest slope **2.082** (tent:
-> 0.778 / -> 0.612 / ~2.5). APIC slumps and spreads
substantially more, but the steepest slope remains far
above the physical band [0.36, 0.66]. Yield-intercept
sensitivity (T6, harness-only scaling of the sand
record's 500 Pa yield_stress): scale 0 -> steepest
2.728 (z -> 0.747, r -> 0.588); scale 1 -> 2.082;
scale 2 -> 1.976. **The 500 Pa cohesion floor is NOT
implicated in the repose failure** - removing it makes
the pile slump LESS in this apparatus (a zero cap also
zeroes the surface stress transmission that drives
flow). Repose remains OPEN; the standing N7 mechanisms
(return-mapping creep, single-particle layers) are still
the suspects, and the floor is exonerated by measurement.
