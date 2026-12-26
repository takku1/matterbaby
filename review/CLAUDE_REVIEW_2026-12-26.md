# MatterBaby — comprehensive independent review

**Reviewer:** Muse (Mitan), 2026-12-26. **Tree:** `Z:\matterbaby`, git HEAD `a22167c` with **51 uncommitted modified/untracked files** — a moving working tree, not a pinned revision. **Method:** every production source file read in full (`volumetric.rs` 1256 lines, `particles.rs`, `pressure.rs`, `world.rs`, `constitutive.rs`, `thermodynamics.rs`, `materials.rs` in the relevant sections, `lib.rs`); test suite executed by me on the machine; claims in `PROMOTION.md` / `VERIFICATION.md` checked against code, not against other documents. The repo's `review/` folder and `ledger/` are prior agents' documents and were treated as claims, not evidence. `Z:\brandnewworld` and the `Z:\gamematerialtest` test/atlas assertions have **not** yet been independently inspected — nothing below assumes them.

## Baseline reconciliation

Test totals are only meaningful pinned to (revision, target set, command). Observed:

| When | Command | Tree state | Result |
|---|---|---|---|
| At publish (`884dffaa`) | agent-reported | scaffold | 49 passed |
| 2026-12-25 23:59, my run | `cargo test` (default targets) | pre-00:00 edits | **140 passed, 1 failed** (`deform_melt_resume_and_refreeze_by_energy`) |
| 2026-12-26 ~00:03, my run | `cargo test --all-targets` | incl. edits through 00:02:46 | **145 passed, 0 failed** |
| Other agents' reports | unknown | unknown | 163 passed, 1 failed — **not reproducible** from this tree under either command; unreconciled |

The 23:59 failure was real for that tree state; the phase/thermal edits at 00:00–00:02 changed the behavior and the test passes now (see F6 — the change is principled in part, unresolved in part). **There is no reproducible regression baseline until the working tree is committed.** 51 dirty files is the single largest process risk in the project right now.

## What is genuinely good

- **One authoritative matter system.** Particles are the state; voxels are a derived aggregate rebuilt from particles each step. This matches the architecture directive and kills the old two-systems problem.
- **Per-species stock accounting** in the aggregate; `matter_totals()` *measures* mass/constituent/element/momentum/energy from the particles independently of the ledger — real conservation instrumentation, and the material_state tests assert it to 1e-12.
- **Snapshot format MBP6** is comprehensive (particles incl. F/Fp/pbar, bodies incl. μ, ledger, pressure, responses, gravity, pending edits) with a validating, bounds-checked decoder that rejects trailing bytes and duplicate keys. Restore is candidate-then-swap.
- **Pressure projection** (pressure.rs): variable-density face mobilities, CG with measured residual and divergence, and `step()` reports non-convergence honestly instead of hiding it.
- **Rigid-plane contact** (`plane_impulse`): a real impulse solve at the support-feature centroid with rotational inertia and a stick/slip friction decision — not a clamp.
- **Thermal law**: pressure-shifted coexistence with an explicit `supports()` domain, enthalpy-consistent advance, and phase responses that refuse to run without data.
- **Capabilities in code are honest** (`volumetric_scaffold()`: hydrostatics/contact/NGF Unsupported). The dishonesty lives in the promotion documents, not the capability record — see F1/F2.

## Findings

### F1 — CRITICAL: the f2 buoyancy "promotion" is vacuous; no body–fluid coupling exists
Bodies integrate gravity + push + rigid-plane contact only. Nothing in `world.rs`, `volumetric.rs`, or `pressure.rs` applies fluid force to a body, and particles never see bodies. The repo's own honest records say so: `ARCHITECTURE.md` ("Fluid traction on bodies remains unsupported"), `ledger/catalog.md` ("Fully submerged: UNSUPPORTED"), `Capabilities` (hydrostatics: Unsupported).

The gates nonetheless pass:
- `f2_archimedes_ordering` / `trajectory.rs::buoyancy_draft_by_pose_not_impulse`: heavy and light bodies free-fall identically (gravity is mass-independent, no drag, no plane), so `heavy_z <= light_z` holds by equality. These tests would pass with the water deleted.
- `constitutive_gates::f2_analytic_draft_certified`: the body sinks ~78 m in 4 s; the "submerged fraction" is then **clamped to 1.0**, and |1.0 − 0.8| = 0.2 < 0.25 — the certificate is the clamp, not an equilibrium. `f2_draft_equilibrium_trajectory` is the same mechanism.

`PROMOTION.md` claims f2 "PROMOTED — volume-integrated traction, equal/opposite reaction; draft trajectory + ordering + analytic certification (0.8 ± 0.25) measured." **No such traction code exists.** This is the pattern the project discipline exists to prevent: a gate that cannot fail, certifying a mechanism that isn't there.

### F2 — CRITICAL: the f4 granular "promotion" attributes its result to a mechanism that is not running
`mu_i` is called only from `tests/constitutive_units.rs` (a formula unit test). `ngf_coop_len` returns `NaN` with the comment "unsupported until validated." Nothing in the production step computes an inertial number, a μ(I) friction, or an NGF cooperativity length. `PROMOTION.md` claims "μ(I)+NGF law in production… cooperative drag measured." The f4 test's sand/water separation is real as an *observation* but has a mundane explanation — liquid particles get their velocities overwritten by the cell projection each step (dissipative), solid particles advect ballistically — and is misattributed to granular physics that is absent. Capabilities correctly report `granular_ngf: Unsupported`.

### F3 — MAJOR: F is evolved with the FLIP *increment* gradient, not the velocity gradient
`integrate_points` builds `grads` from `(v_grid − v_particle)` and feeds it to `evolve_f`. In steady shear, once a particle's velocity matches the local grid velocity, the increment gradient → 0 and F stops accumulating deformation while the material continues to shear. Standard MPM evolves F with ∇v_grid. This needs a discriminating experiment (steady shear, F measured over time) before any verdict — but as written, deformation is systematically under-integrated in exactly the flows F5 claims to certify. Note `f5_elastic_compression_and_rebound`'s own assertions were weakened to "F deviates" + "mass held" — the rebound half of its name is not asserted.

### F4 — MAJOR: hardening is wired but disabled, while VERIFICATION.md claims it active
The production return mapping is called with `let h = 0.0; // perfect plasticity until hardening is calibrated`. `pbar` accumulates and is snapshotted, but with H = 0 it influences nothing. `VERIFICATION.md` states "F5 hardening (yield_eff = yield0 + H·pbar…) meets measured gates." The code comment is honest; the verification document is not.

### F5 — MAJOR: the particles.rs constitutive helpers are dead code, and wrong as documented
`elastic_cauchy_stress`, `elastic_energy_density`, `compressible_pressure`, `linear_elastic_pressure`, `viscous_stress` have **zero callers** in production or tests. Within them:
- The strain computation subtracts 2.0 on the diagonal *after* the ½ scaling, giving E(I) = −I — contradicting the functions' own doc comments ("Identity deformation produces zero strain and zero stress"). (The correct infinitesimal strain ½(F+Fᵀ) − I still isn't objective under finite rotation — a 90° rotation yields ε = diag(−1,−1,0) — so even corrected, these helpers are small-strain-only and must be labeled as such.)
- Two inconsistent Tait EOS implementations exist: `constitutive::eos_tait` omits the 1/γ factor that `particles::compressible_pressure` includes; the latter defaults γ = 7 with no material-specific justification.
- `constitutive::moduli_from_material` derives elastic moduli from *friction* (μ = friction × 1e6) — a fabricated mapping. It has no callers; it should be deleted, not left as a loaded footgun.

### F6 — MAJOR (open question, not a verdict): the phase-transition endpoint reset
The new endpoint condition in `thermodynamics.rs` — reset F, Fp, pbar only when a transition *completes* (liq crosses to 1 or 0), preserving history through partial transitions — is a genuine improvement in detection, and combined with projection particles skipping F-evolution it is what makes the previously failing test pass for a defensible reason. **Retain the detection.** But the reset itself is not yet justified:
- Stored elastic strain energy vanishes at reset and is booked nowhere — `matter_totals()` tracks sensible/latent/kinetic/gravitational energy but has no elastic term, so a completed melt silently deletes elastic energy from the universe.
- On refreeze, Fp := I erases plastic volume history without work or a stated nucleation argument.
Detecting completion does not establish that the reset is physically correct or energy-conserving. This stays an explicitly unresolved item until the energy bookkeeping exists.

### F7 — MODERATE: the liquid path is cell-marker projection, not MPM
`solve_liquid` assigns every projection particle in a cell the cell's single solved velocity. Within-cell velocity structure is destroyed each step; the method is stable and honestly bounded (STATUS.md admits the dissipation), but "full MPM cycle" language in the promotion documents oversells the liquid branch. It is a finite-volume projection with particle markers — a legitimate method, correctly chosen for stability, mislabeled in the summaries.

### F8 — MODERATE: blanket CIAAW provenance over 118 element records
`science_elements()` stamps every record's atomic-mass Fact with source "CIAAW 2021 abridged values." The values for common elements check out (H 1.008, Fe 55.845, Si 28.085), but the synthetic-element entries (Tc, Pm, Po–Og) carry bracketed isotope mass numbers, which are not CIAAW abridged atomic weights. The blanket attribution is incorrect; per-record provenance is required (Dillon's item 4, confirmed).

### F9 — MINOR: snapshot byte-equality across resolutions is narrower than it looks
The material_state test asserts byte-identical snapshots between the original backend (cell 1.0) and a restored copy at cell 2.0. It holds in that instance because the state was uniform; snapshots encode cell size and pressure state, so byte-equality is not a general cross-resolution determinism guarantee and shouldn't be read as one.

### F10 — MINOR: assorted
- A Source edit spawns exactly one particle at the region center per step regardless of region size or rate — mass-correct, spatially crude.
- `World::advance` sets `budget_over` when substeps are exhausted, conflating the substep cap with the wall-clock budget.
- `constitutive.rs`'s header ("math, not yet a solver") is stale: `return_mapping_mult_h` is the production stress path.
- `VolumetricSparse::new()` hardcodes the Earth preset and g = 9.81; the clean host path is `with_materials`. The test suite is Earth-preset-coupled throughout (positional handles: 4 = water, 5 = ice) even though the core is not.

## Corrigendum — 2026-12-26 00:25 ET (read this before F1/F2)

The F1/F2 findings quote PROMOTION.md and VERIFICATION.md as read earlier in the evening (~21:00, device file reads). Those documents were **rewritten before the 00:02 tree snapshot** the rest of this review covers. As committed at `14cae83`: PROMOTION.md "Supersedes the F1 through F5 promotions at 9d4b384" and records Buoyancy **UNSUPPORTED**, Granular **UNSUPPORTED**, Solid mechanics **INCONCLUSIVE**; VERIFICATION.md is a hydro-equilibrium checkpoint at `622eb45` (128 checks) with explicitly bounded claims; STATUS.md agrees with both. **The review's statements that PROMOTION.md/VERIFICATION.md currently assert traction or hardening promotions are withdrawn.**

What stands, unchanged: the **code** findings — no body–fluid traction exists; the f2 gates are vacuous and the f4 gate misattributed *as tests*; μ(I) has no production caller; hardening is H = 0. Current PROMOTION.md/STATUS.md are consistent with those findings. One false traction claim survived in `ledger/implementation.md` ("P0 coupling: traction exchange with equal/opposite fluid reaction ✓"); corrected in the same commit as this corrigendum. VERIFICATION.md's hydro result is honestly scoped, but a zero-initial-velocity sealed box is a weak discriminator — it certifies the projection's null space, not dynamic correctness, which its own caveats concede.

Lesson recorded: document claims must be read from the same tree snapshot as the code — never from an earlier read of a file another agent is actively rewriting.

## Recommendations (in Dillon's priority order)

1. **Commit the working tree** — done at checkpoint `14cae83` + `7c3757e` (2026-12-26). Every future claim pins (commit, command, target set).
2. **Replace the vacuous f2 gates with gates that fail on today's code** (a body released in a pool must reach an equilibrium draft band *without* the clamp doing the work; delete-the-water must change the result). Red first, recorded — then implement conservative traction (STATUS.md already names this the next priority).
3. **Steady-shear discriminating experiment for F3** (F-gradient), across two resolutions and two timesteps.
4. **Decide hardening**: wire a calibrated H from material data, or remove the claim surface (pbar already tracked; the law is one parameter away).
5. **Energy-book the phase reset (F6)** or record the justification; add an elastic-energy term to `matter_totals()`.
6. **Delete or quarantine the dead constitutive helpers (F5)**; correct the strain arithmetic if any are retained, labeled small-strain-only; one Tait EOS, γ from material data or not at all.
7. **Per-record elemental provenance (F8).**
8. Then: compressible EOS verification and traction/contact certification per the existing priority list; GPU only after a verified checkpoint.

## Not yet inspected (explicitly out of scope for this pass)

- `src/storage.rs`, `src/diagnostics.rs`, `src/foundation.rs`, `src/rules.rs`, `src/experiment.rs`, `src/runs.rs`, `src/backends/legacy.rs` internals (snapshot *format* was reviewed at the backend layer only).
- The historical trees: `Z:\brandnewworld` structure and `Z:\gamematerialtest` test/atlas assertions (Dillon §4) — scheduled next; nothing in this review assumes their correctness.
- The prior agents' `review/` and `examples/phenomena/` documents beyond the spots cited — treated as claims throughout.

---

## Corrigendum 2 (2026-12-26, later): F3 withdrawn as stated

The F3 finding claimed `integrate_points` evolves F with the FLIP
increment gradient ∇(v_grid − v_particle), under-integrating
deformation in steady shear. A discriminating experiment (steady
shear, imposed v_x = 0.5·(z − z_c) on an ice lattice, gate:
`f3_shear_gate` in volumetric.rs) refutes this: the kernel
gradients sum to zero over the complete stencil, so the p.vel
subtraction is an exact no-op and the code uses the full grid
gradient. Measured F[0][2]: 0.004199 vs analytic 0.004167 (1 step),
0.050387 vs 0.05 (12 steps) — within 1%.

What the experiment DID establish, recorded in the gate's comments:
(a) gradient fidelity depends on symmetric particle coverage —
an unpadded 9³ cloud reads 86% of the analytic gradient and a 3³
cloud 34%, because one-sided P2G coverage near a free surface
biases nodal velocities (a real, resolution-dependent limitation
of the linear kernel); (b) a particle at exact node coordinates
loses the zero-weight half of its stencil (measure-zero;
AddMatter's cell-center spawns are safe); (c) F evolves with the
PRE-force P2G velocity field — an ordering choice that lags the
stress response by one force evaluation, noted, not changed.

The review's F3 severity (MAJOR, production defect) is withdrawn.
The remaining items above are limitations, not the claimed bug.

---

## Addendum (2026-12-26, later): F11 — the production return-mapping path engages for no Earth-preset material

Found while building the F4 gate. Measured over the whole preset
DB (young_modulus / poisson_ratio / yield_stress per material):
sand (wire 1) is the ONLY material with elastic moduli, and it has
no yield fact; mud, lava and snow carry yield but no moduli; the
four rock defs lack even density. Consequences in production code:

- elastic_parameters() returns None for every material except
  sand, so return_mapping_mult_h is never called for them.
- For sand, yield_for_index is None -> y = 0 -> the mapping's
  yield_eff > 0 guard means no plastic projection ever occurs and
  pbar never accumulates. Sand runs purely neo-Hookean elastic.

So the constitutive machinery that F2/F4 concern is, today,
exercised only by unit tests with synthetic parameters — not by
any material a user can spawn from the preset. This is a data
completeness defect, not a solver defect: the engine's path works
when a material carries the full fact set (the F4 gate proves it
with sand + an explicit yield fact). Closing F11 means sourcing
real moduli/yield pairs per material — measured data, entered as
facts with provenance — not deriving one from the other.

---

## Overhaul outcomes (2026-12-26, Muse as implementation agent)

Full suite at this checkpoint: **160 passed / 0 failed**
(`cargo test --all-targets --no-fail-fast` on the PC).

- **F1 CLOSED.** Conservative Archimedes body buoyancy implemented
  (displaced-mass integral over the voxel aggregate, impulse at the
  displaced centroid, equal/opposite fluid reaction). Momentum
  conservation measured by differencing (tests/red_f2_momentum.rs);
  equilibrium draft + ordering gates green with gentle-spawn/settled-
  mean apparatus (tests/red_f2_draft.rs). v1 limits documented: no
  drag, axis-aligned submerged geometry, cell-spread reaction.
- **F2 OPEN (unchanged).** μ(I)/NGF still have no production
  caller; granular physics remains an honest gap.
- **F3 WITHDRAWN** (Corrigendum 2): F uses the full grid gradient;
  measured within 1% in steady shear. Residuals: free-surface
  coverage bias, node-alignment truncation, pre-force ordering.
- **F4 CLOSED.** Hardening is data-driven (hardening_modulus fact);
  gate proves the production path responds. No Earth material
  carries the fact yet.
- **F5 CLOSED.** Dead/fabricated helpers deleted (13 functions);
  one generalized Tait EOS with caller-supplied gamma.
- **F6 CLOSED.** MatterTotals.elastic_j added; phase-transition
  resets thermalize stored elastic energy (closure gate within 1%).
- **F7 OPEN (documented).** Liquid path remains cell-marker
  projection; wording corrected in ARCHITECTURE/STATUS.
- **F8 CLOSED.** Per-record elemental provenance; 34 mass-number
  records labeled; Th/Pa/U/Bi corrected to CIAAW weights.
- **F9 OPEN (minor, noted).** Snapshot byte-identity test caveat
  stands as recorded.
- **F10 CLOSED.** Source distributes over region cells (gate);
  constitutive header and stale doc claims corrected (incl. MBP6).
- **F11 NEW.** Earth preset: moduli and yield live on disjoint
  materials, so the return-mapping path engages for no preset
  material. Data completeness defect; closing it needs sourced
  moduli/yield pairs per material.
- **EOS verification:** formula-level gates green (Tait modulus +
  water round-trip; neo-Hookean hydrostatic closed form; energy-
  stress consistency). Compressible solver flow does not exist —
  open regime, recorded.
- **Contact certification:** summed rigid-plane impulses balance
  gravity within 3% over 5 s at rest; drop settles; control falls.
- **Still open by design:** dynamic surface traction, granular
  production coupling, rotation-aware submerged geometry, drag,
  GPU implementation (last per priorities; layout notes in F-items
  above), brandnewworld/gamematerialtest assertion audit (Dillon
  section 4 — not yet done), storage/diagnostics/foundation/rules
  internals not yet inspected.

---

## Addendum (2026-12-26, later): lab domain escapes — classified and fixed; F12 opened

An external audit of the pushed checkpoint asked why all six
dynamic lab scenarios report matter outside the configured
domain. Reproduced deterministically (identical stop steps and
counts), then inspected the escaping particles directly:

- Every escape is through the FLOOR (z < 0) by 0.15–0.37 mm, with
  small downward velocity, mass error exactly 0. Not outflow (the
  tank is sealed by design), not a configuration error, not mass
  leakage. Classification: **boundary-advection defect**. The
  projection closes the box's boundary faces, but particles
  inherit whole-cell velocities (the F7 cell-marker assignment),
  so a bottom-layer particle can hold a downward velocity the face
  field does not have at the wall, and unconstrained advection
  carried it through.
- Fix: after advection, positions are clamped to the liquid box
  and the outward wall-normal velocity component is removed — the
  box is a hard container everywhere else in the design (step()
  refuses outside matter). All seven lab cases now run the full
  1.5 s with outside = 0 and mass error 0; runs/lab data and
  summary.csv regenerated from the fixed code (videos and the
  review page predate the fix and were not re-rendered).

**F12 (new, open): whirlpool pressure-solve non-convergence.**
With containment fixed, whirlpool completes but reports
converged=false on 58 of 300 steps during its forced phase
(steps ~103–180): CG fails to reach the 1e-10 tolerance within
512 iterations, residuals up to ~71, worst divergence 1.47 /s.
Raising the budget to 2048 did NOT help (64 bad steps — the
trajectory is chaotic, but non-convergence persists), so this is
conditioning or a solver defect, not a budget problem. Mass is
conserved and nothing escapes; the solve reports its failure
honestly. Root cause not yet established — candidates: free-
surface face-mobility conditioning, CG breakdown on near-empty
cells. The tolerance was NOT loosened to make the check pass.

**F12 CLOSED (2026-12-26, later still).** Root cause found by
dumping a failing system and analyzing it offline: the operator
was NONSYMMETRIC — 4 one-way faces among 1778. A particle clamped
exactly onto the box's max plane aggregates into the cell BEYOND
the box; that cell became a system row, and while its faces
toward the interior were live, the interior cells' reverse faces
were zeroed by the box check. CG assumes symmetry: on the dumped
system (condition number only ~50) plain CG stagnated at max
residual 1e-3 after 512 iterations and got WORSE with 4096,
while the symmetrized system converges in ~44 iterations.
Fixes: (1) the max-side wall clamp now lands inside the boundary
cell (b.max − 1e-9·cell) instead of on the plane; (2) the
pressure system admits only cells whose center is inside the
liquid box — outside-center cells act as atmosphere, and
particles in them (they sit on the wall) receive the wall
condition directly. Verified: all seven lab cases pass every
check, zero unconverged steps in the regenerated summary
(whirlpool peak divergence 2.7e-13, was 0.61), full suite green.
The tolerance was never loosened; the operator was wrong.

**F11 CLOSED (2026-12-26).** Every solid Earth-preset material now
carries moduli + yield with per-fact provenance: sand yield 2e4 Pa
(Drucker-Prager conversion of its own FHWA friction fact at 1 m
self-overburden, Basis::Derived, constant-yield approximation
flagged); snow E 5 MPa / nu 0.25 (Mellor 1975 band at rho 300);
mud E 5e4 Pa (soft-clay E ~ 250*su correlation), nu 0.45; rubble
E 5e7 Pa (rockfill range) with its legacy cement_strength carried
as yield; the four rocks gained density (2650/2500/2400/2200) and
Hoek-Diederichs (2006) rock-mass moduli at GSI 85/55/35/15
(46/20/5.7/1.8 GPa) with their legacy strength values carried as
yield caps, labeled as identifications, not measurements. Lava
and water correctly remain non-elastic. Gates: data completeness
+ physical ordering (tests/f11_materials.rs) and production
engagement — preset snow and sand now accumulate pbar under
shear through step_mpm (in-crate f11_engagement_gate), the
behavior that was impossible before. Remaining known weakness:
several values are Derived/Assumed placeholders pending real
calibration data; the basis labels say which.

---

## Addendum 2026-12-26 (later): audit priorities P1-P8 executed

Following the external audit's priority list, in order:

- **P6 elasticity verification** (commit 27ec45c): rigid-rotation
  objectivity gate (0.5 rad imposed rotation stores 2.8% of the
  equivalent shear energy; F tracks R to 0.006), spontaneous
  unloading gate (90% of stored elastic energy releases
  unaided), and an exact elastic-energy identity for the totals.
- **P3 boundary accounting** (b385107): liquid-box wall
  clamping is now metered — MatterTotals.boundary_impulse and
  boundary_energy_j record what containment removes, with
  exact-value gates.
- **P5 pressure-dependent yield** (bc46bee): the return mapping
  is Drucker-Prager — yield_eff = yield0 + H*pbar +
  M*max(p_trial, 0), M from each material's friction fact via
  the Mohr-Coulomb triaxial match. Sand's constant is now the
  documented zero-pressure intercept. Gate: confined sand
  accumulates <20% of the unconfined plastic strain.
- **P1 buoyancy v2** (7b0bb0b): rotation-aware displaced
  geometry is EXACT (convex box-cell clipping with
  coincident-sheet ownership) plus quadratic form drag
  (Cd = 1). The intermediate sub-sampled geometry quantised
  displacement and made the draft gate flake between two
  equilibria (z 2.02 vs 2.23) once a body acquired rotation;
  that failure mode is recorded in the clipper's doc comment.
  Still not general traction: no surface pressure integral, no
  skin friction, no added-mass tensor.
- **P4 compressible bench** (2bc8b07): a 1D Rusanov bench
  solver on eos_tait propagates sound at the EOS-predicted
  speed within 3% at two stiffnesses. Bench scope only;
  production compressible flow remains an open regime.
- **P2 gradient fidelity** (550de58): measured and
  characterised — a ~1-cell free-surface boundary layer;
  interior fidelity ~1.00; halo restores most of the deficit.
  Options evaluated in research/gradient_fidelity.md
  (corrected gradient recommended); the curve is pinned by a
  regression gate.
- **P8 historical audit** (e338fd6): research/
  legacy_comparison.md. The legacy gamematerialtest suite is
  genuinely discriminating for its column model; its evidence
  does not transfer, but its analytic targets (dam-break
  front, repose band, seepage curve, freeze timing) are the
  inheritance and are future matterbaby gates.
- **P7 lab videos**: all seven cases re-recorded with the
  current solver and re-rendered (commit f18d7f0; manifest
  solver exit_code 0, every case checks=true). The committed
  manifest's input hashes had gone stale against the
  regenerated data, so the renderer refused the old root by
  design; the run was re-recorded into a fresh root per the
  pipeline's own rule. The dynamic videos grew 2-4x in size
  over the pre-fix versions - the old ones showed truncated
  runs. Suite verified after this pass: 172 passed /
  0 failed (--all-targets, PC-executed).

Remaining open after this pass: F2 (mu(I)/NGF still has no
production implementation — Drucker-Prager covers the yield
cap, not the rheology), F7 (liquid projection remains
cell-marker), F9 (snapshot determinism gate is narrow),
production compressible flow, general surface traction, GPU.

---

## Addendum 2026-12-26 (later still): the N-cycle (N1-N8)

Second development cycle from the follow-up external audit
(based on b8686ed, 169 tests visible to it; local verified
baseline at cycle start was 172). All work executed and
verified on the PC tree; suite at cycle end: **188 passed /
0 failed** (baseline-n8final.txt). Commits: b1d42cd (N1),
a849c25 (N2), b224ce3 (N3), d512061 + f3906fd (N4), cf7cb6f
(N5), 979ef2f (N6), edd285f (N7), plus the N8 commit.

- **N1 transfers**: direct MLS gradient REJECTED by
  measurement (exact for linear fields but injected 22x
  energy growth by breaking the gradient/divergence adjoint
  pairing). Adopted instead: centroid-corrected nodal field -
  every pinned fidelity configuration improved (worst case
  0.26 -> 0.46, most > 0.9). APIC remains open.
- **N2 budgets**: totals now include rigid bodies (spin via
  the box inertia convention); projection impulse metered at
  its source; all counters persist (behavior v9). The
  momentum budget closes to < 1e-9 relative in the pool
  scenario - the metering is complete, not sampled.
- **N3 plasticity**: sand's 20 kPa intercept was the DP
  pressure term at 1 m overburden mislabeled as cohesion -
  corrected to a 500 Pa floor, honestly labeled. Plastic
  dissipation is now metered exactly (yield_eff * d_gamma)
  and persisted (v10), not thermalized. mu(I) is in
  production for sand (Jop et al. values, labeled); the gate
  observes dissipation, because under steady imposed flow
  pbar is kinematically fixed (measured ratio 1.000 - a
  caught error in the original gate design). F2 is CLOSED.
- **N4 traction**: the solved pressure is true Pa (verified
  from the projection scaling). A face-patch traction
  integrator with gradient reconstruction is exact against
  hydrostatic and linear-gradient fields (gates at 3%/5%).
  Production applies the coupling impulse at the traction
  center of action; applying the raw traction force was
  tried and REJECTED (coarse-resolution solver noise
  perturbed calibrated draft trajectories). Skin friction
  added (C_F 0.004). The cycle also caught a real momentum
  leak: the step loop applied only the FIRST coupling
  impulse per body (find) while all reactions applied -
  fixed to apply all, caught by the N2 budget gates.
- **N5 compressible**: Tait-EOS pressure path in production;
  dry air added as wire 10 (B = p0 reproduces ideal-gas
  acoustics at reference). BUT coherent wave propagation is
  NOT achieved: a Riemann step thermalizes into grid-scale
  null modes of the linear-kernel stress operator (same
  defect measured in an elastic bar). Characterized in
  research/compressible_propagation.md; the fix family is
  quadratic B-splines / APIC.
- **N6 damage**: scalar damage with (1-d) modulus
  degradation, sourced onset/failure strains for intact
  rock, metered dissipation with an exact energy identity
  gate, fracture separation verified against an intact
  control. Poromechanics and multiphase: full requirements
  analysis in research/poromechanics_multiphase.md, no
  stubs; both remain Unsupported, honestly.
- **N7 historical benchmarks**: dam-break depth profile
  tracks Ritter (0.09 m mean error, gated) but the front
  runs at 0.38x Ritter - the same slow-wave factor as N5.
  Angle of repose NOT met: the pile slumps and spreads but
  never relaxes to the friction cone on laboratory
  timescales (return-mapping creep + resolution). Both
  pinned as characterizations in
  research/historical_benchmarks.md; repose stays OPEN.
- **N8 performance/GPU**: step cost ~2.7-6 us per particle
  per step, near-linear to 64k (research/performance.md).
  GPU readiness: formulation portable, data structures not;
  FP64 is the first blocker (consumer GPUs at 1/64 rate make
  a naive port slower than CPU), then the HashMap grid, the
  CG, and ordering determinism. Phased plan in
  research/gpu_readiness.md. No GPU code written.

Cross-cycle theme, stated plainly: the engine's constitutive
layer is now substantially real (pressure-dependent yield,
mu(I), damage, EOS, traction), and its remaining deficits
have converged on ONE root - the transfer discretization
(linear kernels, 1 particle/cell quadrature, cell-marker
liquid velocities) transports waves and sustained granular
flow at a fraction of physical rates. The next cycle's
highest-leverage item is the transfer upgrade (quadratic
B-splines, then APIC), not more constitutive breadth.

---

# T-cycle addendum (2026-12-26, later): numerical transport

The transfer upgrade the N-cycle verdict pointed at is
done. Per item:

- **T0 - reference verified.** The N7 Ritter apparatus is
  CORRECT (h0 = 1.0 m from the 4-layer fill, dam at x = 2,
  dry bed, 8.26 m at t = 1 s). Two apparatus limits
  recorded: the 8 m box caps measurable ratio at ~0.97,
  and the finite reservoir's rarefaction reflects at
  ~0.64 s. Neither explains 0.38x - proven empirically:
  the front is identical (3.108 m) in 8 m and 12 m boxes.
- **T1 - B-spline PIC rejected by measurement.** Kernel
  identities exact, fidelity WORSE (3^3 0.1937 raw vs
  tent+centroid 0.4594). PIC dissipation grows with
  stencil width. Gates were not re-pinned downward; the
  kernel stayed only because APIC needs it.
- **T4 - APIC implemented and adopted** (the T1 result
  met the "substantially deficient" trigger). Per-particle
  affine C, quadratic B-spline transfers, centroid
  correction removed as superseded (and measured
  incompatible), snapshot format extended (+72 B/particle,
  BEHAVIOR_VERSION 11 -> 12). Gradient fidelity is now
  1.0000 at every configuration - exact affine
  reproduction, gate re-pinned UP. Per-step fixture
  states had to be made APIC-consistent (impose C with v),
  which also repaired the f5 energy gate honestly
  (2.32 MJ with consistent state vs a 1 MJ gate that only
  the inconsistent state could pass).
- **T2 - campaign.** The inherited "~0.71x wave speed"
  was an apparatus artifact (peak timing, wrong reference
  speed): the bar runs at 1.010x c_P under APIC with
  interface peaks 0.1047/0.1003 vs theory 0.1000. The N5
  narrow Riemann column was likewise apparatus-dominated
  (lateral venting in 0.44 ms); in a confined slab the
  axis reaches 13.9-14.2 of the ~16 m/s plateau with 2.5x
  less particle-scale violence than tent. Remaining
  defect: dispersion/ringing, plus genuine small-cloud
  (2-particle) damping that replaced the oscillator's
  tent-specific exact-mode certification - recorded in
  gradient_fidelity.md, not tuned away.
- **T3 - benchmarks re-measured.** Dam front 3.108 m,
  unchanged by any transfer (projection path); repose
  steepest 2.082 under APIC (from ~2.5), slumping and
  spreading much improved, band still not met.
- **T5 - convergence.** Bar speed converged; acoustic
  amplitude converges slowly (dispersion-limited); dam
  front ANTI-converges in dt (per-step projection
  dissipation 83-94% of released PE) - formulation, not
  resolution. research/convergence.md.
- **T6 - cohesion floor exonerated.** Yield-intercept
  sensitivity 0 / 500 / 1000 Pa -> steepest 2.728 /
  2.082 / 1.976. Removing the floor slumps LESS. The
  repose failure is not the 500 Pa intercept.
- **T7a - damage note.** The audit's suspicion is
  CONFIRMED from the record: one legacy 1e7 Pa number is
  both the yield cap and sigma_t for silicate.intact;
  no independent tensile fact exists. Crack-band /
  length-scale regularization designed, not implemented
  (research/damage_length_scale.md).
- **T7b - EOS energy hole closed.** Totals reported 0 J
  stored for EOS matter while its pressure did work.
  eos_tait_internal_energy + totals.eos_internal_j +
  gate (91.4 J analytic match). The gas path's energy
  exchanges are now auditable (research/eos_energy.md).

**Architecture note (Dillon, 2026-12-26).** Voxel /
volumetric discretization is explicitly in-bounds:
particles, voxels, meshes and fields are representations
under ONE authoritative matter system, not competing
simulations; the earlier objection was to rigid
block-style representations and rival matter systems.
Consequences recorded for future cycles: (1) the GPU
readiness doc's sparse-grid / sorted-array direction is
endorsed as a representation change, not an architecture
change; (2) the two formulation-limited results above
are exactly where a hierarchical / adaptive-resolution
grid would pay - free-surface refinement for the liquid
projection (finer cells only near the surface and front,
where the dam dissipation concentrates) and local
refinement for acoustic ringing - noted as future work;
no rewrite was started in this cycle, per instruction.

**Lab videos remain stale** (recorded at the 172-test
P7 solver; they predate the whole N-cycle and this
cycle's transfer change). Re-recording was not done:
the solver changed materially, and the videos should be
re-shot deliberately against the APIC solver, not as a
tail-end task.
