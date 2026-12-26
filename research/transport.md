# Behavior 13 | Pressure, transport and material tests

Baseline e1808a0. Local release builds on Windows. Old snapshots use a different behavior version. Rerun with cargo run --release --example transport and cargo run --release --example surface_wave. Raw [transport](transport.csv) and [wave](surface_wave.csv) samples include intermediate times. The [lab index](../runs/lab-v13/README.md) links seven separate short-tank recordings. To reproduce them set MATTERBABY_LAB_DIR to runs/lab-v13, run the phenomena example, then run py examples/phenomena/side_view.py runs/lab-v13.

## What changed

For a cell with mass M and mean velocity v, overwriting particle velocities by v deletes exactly sum(m_p |v_p-v|^2)/2 even at zero pressure. The old face averaging also smoothed neighboring means. Now the transport velocity is the projected face mean. Stored particle velocity receives only the mean signed face change, including the change from incident flow to zero at walls. The zero-pressure counterflow test isolates this distinction. Stored kinetic energy includes unresolved motion. A gain in this quantity alone cannot establish accurate transport.

With outward face signs, a shared face contributes w (p_i-p_j), w=2/((rho_i+rho_j) h^2). Thus x^T A x is the sum over internal faces of w (x_i-x_j)^2 plus atmospheric terms w x_i^2. Wall terms vanish. This gives symmetric positive semidefinite CG with a constant gauge in sealed components. The divergence check concerns faces. Particle remapping does not enforce the same constraint.

For a contiguous column touching a supporting box wall, estimate interface displacement delta along the outward normal from the mass centroid relative to the cell center. This assumes centered samples displaced with the surface. Extrapolating p=0 back to the nominal face gives p_b = -rho (g dot n) delta. Add 2 dt (g dot n) delta / h to predicted outward velocity before forming the RHS. Include this impulse when returning the pressure change. The matrix stays unchanged. Applying this term to unsupported surfaces broke the 200-step free-fall test. Wall connectivity approximates support and cannot represent arbitrary embedded geometry, arches or dynamic normal acceleration. The method is sensitive to biased sampling.

## Dam break

One second, 2 m reservoir, 1 m depth and width, 8 m domain. Each pair uses identical initialization. MAE uses mass in five 0.5 m bins divided by reference density and bin area. The existing maximum-height gate remains below 0.12 m. The front regression interval moved from 0.30-0.50 to 0.48-0.55 of Ritter. K/drop is final kinetic energy divided by lost gravitational potential, including all numerical and wall effects.

h (m) | Hz | front before / after (m) | MAE before / after (m) | K/drop before / after
---|---|---|---|---
0.25 | 240 | 3.108 / 4.154 | 0.153 / 0.065 | 11.2% / 40.8%
0.25 | 480 | 2.703 / 3.999 | 0.212 / 0.076 | 6.2% / 40.3%
0.125 | 240 | 4.231 / 5.235 | 0.074 / 0.049 | 23.4% / 45.5%

The 8.264 m shallow-water reference exceeds the tank. Reflections start at the back wall around 0.64 s. At 0.5 s the coarse 240 Hz front improves from 2.446 to 2.814 m versus 5.132 m ideal, while mass MAE stays 0.159 m. At 1920 Hz the 1 s front falls to 3.701 m. No timestep convergence claim. In the separate lab dam breach, occupied cell volume falls from 0.781 to 0.311 cubic metres despite conserved mass. This proxy counts occupied cells and cannot measure partial fill. At the prescribed density the particles require more volume than those cells provide. Face divergence below 2e-13/s in the transport sweep does not prevent clustering.

Rejected trials at 0.25 m included advection by stored velocity (4.242 m, maximum-height error 0.150 m) and linear interpolation of the two projected normal faces per axis (4.167 m, error 0.131 m). Changing atmospheric mobility by using the centroid distance with a 0.01h floor produced 4119.6 J kinetic from 3265.3 J released at 480 Hz and 0.5 s. Restricting distance to [0.25h,0.75h] gave 3177, 4218 and 5265 J at 1 s for 240, 480 and 960 Hz. Rejected for sensitivity.

## Standing wave

For length L=2, depth H=1 and amplitude a=0.01 m, k=pi/L, omega^2=g k tanh(kH). Start flat with the velocity potential a omega cos(kx) cosh(kz)/(k sinh(kH)). Integrating the linear surface elevation against x gives horizontal center shift -2a sin(omega t)/(L H k^2). At three quarters of a period the target is +4.053 mm. Fixed-face increment transport gave -16.823 and -18.520 mm for h=0.25 and 0.125. The supported head gives +3.283 and +4.008 mm. Full-period residuals are +2.928 and +1.547 mm. Phase error remains.

## Other mechanisms

* [APIC](https://arxiv.org/abs/1603.06188) has quadratic kernel second moment D=h^2 I/4. The rotating patch in tests/transfer_energy.rs checks angular momentum including affine spin and kinetic energy including m tr(C D C^T)/2 to 1e-12. This covers an affine transfer round trip only.
* Run cargo test --release --lib n7_ -- --nocapture. For a 0.2 to 0 m/s step on an 18 by 13 by 13 patch, the expected linear plateau is 0.1. At four cell transit times the gas and rock axis values were 0.07328 and 0.07344. Resolving the initial transition over two cells gave 0.09844 and 0.09849. Peaks fell from about 0.112 to 0.109. This changes the input spectrum. No production filtering was introduced. The earlier [bar speed](convergence.md) remains a historical measurement.
* Repose maximum was 1.990. Requiring all four adjacent bins to contain pile samples gave 28 interior slopes, upper median 0.451 and maximum 0.738. Empty bins treated as height zero dominate the original statistic. The interior statistic excludes the toe and still exceeds the 0.66 maximum. Keep the original gate and measure a fitted surface with floor height and particle radius in a refinement study before changing friction.
* Rock tensile peak is now independent of plastic yield. The effective peak 5.98 MPa preserves the prior 0.00013 onset at 46 GPa. For materials supplying fracture_energy in J/m^2, use a [crack band](https://doi.org/10.1007/BF02486267) of width h. Linear tensile stress softening from ft at e0=ft/E to zero at ef=2Gf/(h ft) gives area Gf/h. Damage is 1-(e0/e)(ef-e)/(ef-e0) on the descending branch with irreversible maximum history. Reject ef <= e0. Quadrature at four widths tests the uniaxial envelope. Multiaxial work, actual localization width and plastic coupling remain unverified. The Earth preset retains legacy strain softening until a defensible Gf is available.

## Spatial representation and cost

The next comparison should use fractional occupancy alpha_i=sum_p(m_p/rho_ref,p W_ip)/h^3 with partition-of-unity weights. Record excess above one before clipping. Estimate shared open face area from reconstructed geometry separately from cell volume. Following the [variational coupling approach](https://uwspace.uwaterloo.ca/items/f5cb877f-1b56-4ff5-81d9-f7473a5e7f1a), let B sum oriented area-weighted fluxes and M be diagonal dual fluid mass. Minimize half the M-weighted squared velocity change subject to prescribed wall flux. The pressure matrix B M^-1 B^T pairs divergence and gradient. Test sliver aggregation against conditioning, displaced volume and energy. No cut cells ship here.

[SPGrid](https://pages.cs.wisc.edu/~aanjneya/papers/SSPGASS/SPGrid.pdf) motivates sparse fixed-size tiles with separate contiguous arrays for mass, momentum, pressure and active flags. Preserve particle ownership. Compare sorted active tile keys and deterministic segmented reductions against hash scatter before a GPU port. For 2:1 balanced refinement, use four shared fine fluxes at each coarse face and their transpose for pressure forces. Require constant pressure null modes, affine transfer moments and conservation through split/merge. Sparse allocation alone provides no change in resolution.

Single release bench_steps run, ms/step, with some concurrent build activity. Repeat in isolation for performance decisions.

Particles | Elastic | Liquid
---|---|---
1000 | 3.20 | 4.51
4096 | 15.15 | 22.21
17576 | 74.30 | 111.89
64000 | 473.84 | 543.29
