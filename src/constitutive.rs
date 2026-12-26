//! Constitutive models. return_mapping_mult_h IS the production
//! stress path of the particle solver (neo-Hookean Fe/Fp return
//! mapping with optional data-driven hardening), and
//! elastic_energy_density/elastic_part serve production energy
//! accounting. mu_i has a production caller since N3: materials
//! carrying mu(I) facts get a rate-dependent Drucker-Prager
//! slope evaluated per particle in the volumetric backend. The
//! remaining functions (eos_linear, eos_tait, stress_trace) are
//! bench/reference formulas: unit-pinned and honestly labeled.

/// Linear EOS pressure p = K * (J - 1) with density coupling (MPa scale).
pub fn eos_linear(j: f64, bulk_pa: f64) -> f64 { bulk_pa * (j - 1.0).max(-0.9) }

/// Tait EOS (compressible liquid branch) — the crate's single Tait
/// form: p = B * ((rho/rho0)^gamma - 1), where B = rho0 * c0^2 / gamma
/// (the bulk modulus at rho0 is gamma * B). gamma is a material
/// property (about 7 for water) supplied by the caller from material
/// data; it is never defaulted here. Reference/bench form: the liquid
/// production path is the pressure projection, not this EOS.
pub fn eos_tait(rho: f64, rho0: f64, b_pa: f64, gamma: f64) -> f64 { b_pa * ((rho / rho0.max(1e-9)).powf(gamma) - 1.0) }

/// Specific internal energy (J/kg) of the Tait adiabat,
/// relative to the reference state (e(rho0) = 0):
///   e = (B/rho0) [ ((rho/rho0)^(gamma-1) - 1)/(gamma-1)
///                  + (rho0/rho - 1) ].
/// Derived by integrating de = p/rho^2 drho along the
/// isentrope of eos_tait, so de/drho = p/rho^2 exactly:
/// pressure work and stored energy are the same function
/// seen from two sides (T-cycle T7b - before this existed,
/// the totals reported ZERO stored energy for EOS matter
/// while its pressure did work, an invisible budget hole).
pub fn eos_tait_internal_energy(rho: f64, rho0: f64, b_pa: f64, gamma: f64) -> f64 {
    if !(rho > 0.0) || !(rho0 > 0.0) || (gamma - 1.0).abs() < 1e-12 {
        return 0.0;
    }
    let r = rho / rho0;
    (b_pa / rho0) * ((r.powf(gamma - 1.0) - 1.0) / (gamma - 1.0) + (1.0 / r - 1.0))
}

/// mu(I) friction: mu(phi) = phi_1 + (phi_2 - phi_1) * I/(I0 + I).
pub fn mu_i(i: f64, phi1: f64, phi2: f64, i0: f64) -> f64 { phi1 + (phi2 - phi1) * i / (i0 + i.max(0.0)).max(1e-12) }

/// Neo-Hookean trace stress (small-strain proxy): tau = mu * tr + lambda*ln(J).
pub fn stress_trace(j: f64, mu: f64, lam: f64) -> f64 { mu * (j - 1.0) + lam * j.ln().max(-4.0) }

pub fn det3(f: [[f64; 3]; 3]) -> f64 {
    f[0][0] * (f[1][1] * f[2][2] - f[1][2] * f[2][1])
    - f[0][1] * (f[1][0] * f[2][2] - f[1][2] * f[2][0])
    + f[0][2] * (f[1][0] * f[2][1] - f[1][1] * f[2][0])
}

pub fn inv3(f: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let d = det3(f);
    if !d.is_finite() || d.abs() < 1e-15 { return None; }
    let inv_d = 1.0 / d;
    Some([[ (f[1][1]*f[2][2]-f[1][2]*f[2][1]) * inv_d, (f[0][2]*f[2][1]-f[0][1]*f[2][2]) * inv_d, (f[0][1]*f[1][2]-f[0][2]*f[1][1]) * inv_d ],
          [ (f[1][2]*f[2][0]-f[1][0]*f[2][2]) * inv_d, (f[0][0]*f[2][2]-f[0][2]*f[2][0]) * inv_d, (f[0][2]*f[1][0]-f[0][0]*f[1][2]) * inv_d ],
          [ (f[1][0]*f[2][1]-f[1][1]*f[2][0]) * inv_d, (f[0][1]*f[2][0]-f[0][0]*f[2][1]) * inv_d, (f[0][0]*f[1][1]-f[0][1]*f[1][0]) * inv_d ]])
}

pub fn mat_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { let mut s = 0.0; for k in 0..3 { s += a[i][k] * b[k][j]; } o[i][j] = s; } }
    o
}

pub fn mat_transpose(a: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut o = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { o[i][j] = a[j][i]; } }
    o
}

/// One-sided Jacobi SVD: F = U diag(s) Vt. Robust for 3x3, signed coords fine.
pub fn svd3(f: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [f64; 3], [[f64; 3]; 3]) {
    let mut a = f;
    let mut v = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let tol = 1e-14;
    for _ in 0..100 {
        let mut off: f64 = 0.0;
        for (p, q) in [(0, 1), (0, 2), (1, 2)] {
            let alpha = a[0][p] * a[0][p] + a[1][p] * a[1][p] + a[2][p] * a[2][p];
            let beta = a[0][q] * a[0][q] + a[1][q] * a[1][q] + a[2][q] * a[2][q];
            let gamma = a[0][p] * a[0][q] + a[1][p] * a[1][q] + a[2][p] * a[2][q];
            if alpha <= 0.0 || beta <= 0.0 || gamma.abs() <= tol * (alpha * beta).sqrt() { continue; }
            off = off.max(gamma.abs() / (alpha * beta).sqrt());
            let zeta = (beta - alpha) / (2.0 * gamma);
            let t = zeta.signum() / (zeta.abs() + (1.0 + zeta * zeta).sqrt());
            let c = 1.0 / (1.0 + t * t).sqrt();
            let s = c * t;
            for i in 0..3 {
                let ap = a[i][p]; let aq = a[i][q];
                a[i][p] = c * ap - s * aq; a[i][q] = s * ap + c * aq;
            }
            for i in 0..3 {
                let vp = v[i][p]; let vq = v[i][q];
                v[i][p] = c * vp - s * vq; v[i][q] = s * vp + c * vq;
            }
        }
        if off <= tol { break; }
    }
    let mut sig = [0.0; 3];
    let mut u = [[0.0; 3]; 3];
    for i in 0..3 {
        let n = (a[0][i]*a[0][i] + a[1][i]*a[1][i] + a[2][i]*a[2][i]).sqrt();
        sig[i] = n;
        if n > 1e-15 { for r in 0..3 { u[r][i] = a[r][i] / n; } }
    }
    // Vt = v^T.
    let mut vt = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { vt[i][j] = v[j][i]; } }
    (u, sig, vt)
}

/// Polar decomposition F = R S (R rotation, S symmetric stretch).
pub fn polar(f: [[f64; 3]; 3]) -> ([[f64; 3]; 3], [[f64; 3]; 3]) {
    let (u, sig, vt) = svd3(f);
    let r = mat_mul(u, vt);
    // S = V diag(sig) V^T ; V = vt^T.
    let v = mat_transpose(vt);
    let mut vs = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { let mut s = 0.0; for k in 0..3 { s += v[i][k] * sig[k] * v[j][k]; } vs[i][j] = s; } }
    (r, vs)
}

/// Multiplicative return mapping: Fe = F Fp^-1, project log-strain to yield, rebuild.
/// Isotropic hardening: effective yield grows with accumulated plastic strain pbar.
/// Returns (Fp_new, Fe_new, Cauchy stress via neo-Hookean, pbar_new).
pub fn return_mapping_mult(f: [[f64; 3]; 3], fp: [[f64; 3]; 3], mu: f64, lam: f64, yield_stress: f64) -> ([[f64; 3]; 3], [[f64; 3]; 3], [[f64; 3]; 3]) {
    let (fp2, fe2, s2, _p, _d) = return_mapping_mult_h(f, fp, mu, lam, yield_stress, 0.0, 0.0, 0.0);
    (fp2, fe2, s2)
}

/// Hardening return mapping with optional Drucker-Prager pressure
/// dependence: yield_eff = yield0 + H * pbar + slope * max(p, 0),
/// where p is the trial confining pressure -K ln(J_trial),
/// K = lam + 2 mu / 3. slope = 0 recovers the constant von Mises
/// cap. The slope comes from the material's friction fact via the
/// Mohr-Coulomb triaxial match M = 6 sin(phi) / (3 - sin(phi)),
/// phi = atan(friction) — see materials::dp_slope_for_index.
/// Tension never strengthens.
///
/// The fifth return value is the plastic dissipation density
/// (per unit reference volume) of this return: in this
/// normalization the von Mises stress at yield and the
/// equivalent plastic strain increment combine to exactly
/// yield_eff * d_gamma, with d_gamma the pbar increment.
pub fn return_mapping_mult_h(f: [[f64; 3]; 3], fp: [[f64; 3]; 3], mu: f64, lam: f64, yield0: f64, hardening: f64, pbar: f64, dp_slope: f64) -> ([[f64; 3]; 3], [[f64; 3]; 3], [[f64; 3]; 3], f64, f64) {
    let fp_inv = match inv3(fp) { Some(i) => i, None => return (fp, f, [[0.0; 3]; 3], pbar, 0.0) };
    let fe = mat_mul(f, fp_inv);
    let (r, s_mat) = polar(fe);
    // Principal stretches from symmetric S eigen frame via SVD of S (diag of sig of fe).
    let (_u2, sig, vt2) = svd3(fe);
    let v = mat_transpose(vt2);
    let j_trial = det3(fe).max(1e-12);
    let p_trial = -(lam + 2.0 * mu / 3.0) * j_trial.ln();
    let yield_eff = yield0 + hardening * pbar + dp_slope * p_trial.max(0.0);
    let mut e_log = [0.0; 3];
    for i in 0..3 { e_log[i] = sig[i].max(1e-12).ln(); }
    let mean = (e_log[0] + e_log[1] + e_log[2]) / 3.0;
    let dev = [e_log[0]-mean, e_log[1]-mean, e_log[2]-mean];
    let n = (dev[0]*dev[0] + dev[1]*dev[1] + dev[2]*dev[2]).sqrt();
    let n_y = yield_eff / (2.0 * mu * 1.5).max(1e-12);
    let mut scale = 1.0;
    if yield_eff > 0.0 && n > n_y && n > 1e-15 { scale = n_y / n; }
    let e_new = [mean + dev[0]*scale, mean + dev[1]*scale, mean + dev[2]*scale];
    // Rebuild elastic stretch: S_e = V diag(exp(e_new)) V^T ; Fe_new = R S_e.
    let mut d = [[0.0; 3]; 3];
    for i in 0..3 { for j in 0..3 { let mut s = 0.0; for k in 0..3 { s += v[i][k] * e_new_gauss(k, e_new) * v[j][k]; } d[i][j] = s; } }
    // (helper below avoids closure issues)
    let fe_new = mat_mul(r, d);
    // Neo-Hookean Cauchy: sigma = (mu/J)(Fe Fe^T - I) + (lam/J) ln J I.
    let j = det3(fe_new).max(1e-12);
    let feft = mat_mul(fe_new, mat_transpose(fe_new));
    let mut sig_c = [[0.0; 3]; 3];
    for i in 0..3 { for j2 in 0..3 {
        sig_c[i][j2] = (mu * (feft[i][j2] - if i == j2 { 1.0 } else { 0.0 }) + lam * j.ln() * if i == j2 { 1.0 } else { 0.0 }) / j;
    } }
    let fe_inv = match inv3(fe_new) { Some(i) => i, None => return (fp, fe_new, sig_c, pbar, 0.0) };
    let fp_new = mat_mul(fe_inv, f);
    let _ = s_mat;
    // Accumulated plastic strain from projected deviatoric adjustment.
    let d_gamma = (n - n * scale).max(0.0) / 1.5;
    let pbar_new = pbar + d_gamma;
    (fp_new, fe_new, sig_c, pbar_new, yield_eff * d_gamma)
}

#[inline] fn e_new_gauss(k: usize, e: [f64; 3]) -> f64 { e[k].exp() }

/// Elastic strain-energy density (per unit REFERENCE volume) of the
/// same compressible neo-Hookean model whose stress return_mapping
/// uses: Psi = (mu/2)(tr(Fe Fe^T) - 3) - mu ln J + (lam/2)(ln J)^2,
/// J = det(Fe). Zero at Fe = I. Used for energy accounting
/// (MatterTotals::elastic_j) and for thermalizing stored elastic
/// energy at completed phase transitions.
pub fn elastic_energy_density(fe: [[f64; 3]; 3], mu: f64, lam: f64) -> f64 {
    let j = det3(fe).max(1e-12);
    let mut tr = 0.0;
    for i in 0..3 {
        for k in 0..3 {
            tr += fe[i][k] * fe[i][k];
        }
    }
    let ln_j = j.ln();
    (mu / 2.0) * (tr - 3.0) - mu * ln_j + (lam / 2.0) * ln_j * ln_j
}

/// Elastic part of the deformation, Fe = F Fp^-1; None if Fp is singular.
pub fn elastic_part(f: [[f64; 3]; 3], fp: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    inv3(fp).map(|inv| mat_mul(f, inv))
}

/// Scalar stiffness loss for a one-cell crack band in uniaxial tension.
/// SI units. The total stress-strain area times width equals Gf.
/// None means the elastic branch alone exceeds the energy budget or
/// the supplied parameters are invalid.
pub fn crack_band_damage(strain: f64, young: f64, strength: f64, energy: f64, width: f64) -> Option<f64> {
    if !strain.is_finite() || [young, strength, energy, width].iter().any(|x| !x.is_finite() || *x <= 0.) {
        return None;
    }
    let onset = strength / young;
    let end = 2. * energy / (width * strength);
    if !end.is_finite() || onset <= 0. || end <= onset {
        return None;
    }
    Some(if strain <= onset {
        0.
    } else if strain >= end {
        1.
    } else {
        1. - (onset / strain) * ((end - strain) / (end - onset))
    })
}
