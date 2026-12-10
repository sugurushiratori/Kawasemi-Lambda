// Viscosity and surface tension from a measured damping rate and frequency
// (oscillating-drop method): JavaScript port of odrop_inversion.py, the
// companion code of S. Shiratori et al., "Explicit Corrections for Finite
// Viscosity and Ambient Gas to the Lamb and Rayleigh Formulas for the
// Oscillating-Drop Method", arXiv:2612.08740.
//
//   gasCorrection()  (Gamma, omega) in a quiescent gas -> (Gamma_c, omega_c) in vacuum
//   exact()          (Gamma_c, omega_c) -> (nu, sigma), exact viscous-drop dispersion relation
//   series()         the explicit series in zeta^(1/2), zeta = Gamma/omega
//
// SI units: Gamma [1/s], omega [rad/s] (= 2 pi f), R [m], rho [kg/m^3],
// rho_g [kg/m^3], mu_g [Pa s]; nu [m^2/s], sigma [N/m].

// ------------------------------------------------------------------ complex numbers
const C = (re, im = 0) => ({ re, im });
const add = (a, b) => C(a.re + b.re, a.im + b.im);
const sub = (a, b) => C(a.re - b.re, a.im - b.im);
const mul = (a, b) => C(a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re);
const scl = (a, s) => C(a.re * s, a.im * s);
const cabs = (a) => Math.hypot(a.re, a.im);
function div(a, b) {
  if (Math.abs(b.re) >= Math.abs(b.im)) {
    const r = b.im / b.re, d = b.re + b.im * r;
    return C((a.re + a.im * r) / d, (a.im - a.re * r) / d);
  }
  const r = b.re / b.im, d = b.re * r + b.im;
  return C((a.re * r + a.im) / d, (a.im * r - a.re) / d);
}
function csqrt(z) {   // principal root, Re >= 0
  const m = cabs(z);
  if (m === 0) return C(0, 0);
  const re = Math.sqrt(0.5 * (m + Math.abs(z.re)));
  if (z.re >= 0) return C(re, z.im / (2 * re));
  return C(Math.abs(z.im) / (2 * re), z.im >= 0 ? re : -re);
}

// ------------------------------------------------------------------ spherical Bessel ratios
// q i_{l+1}(q) / i_l(q) for complex q with Re q >= 0, as a function of q^2:
//   rho_n = q^2 / (2n + 3 + rho_{n+1}),   rho_n = q i_{n+1} / i_n
// evaluated by the modified Lentz method.
export function besselIRatio(l, q2) {
  const tiny = 1e-300, eps = 1e-16;
  let f = C(tiny), Cn = C(tiny), Dn = C(0);
  // continued fraction b0 + a1/(b1 + a2/(b2 + ...)) with b0 = 0, a_k = q^2, b_k = 2(l+k) + 1
  for (let k = 1; k < 100000; k++) {
    const b = C(2 * (l + k) + 1), a = q2;
    Dn = add(b, mul(a, Dn));
    if (cabs(Dn) < tiny) Dn = C(tiny);
    Cn = add(b, div(a, Cn));
    if (cabs(Cn) < tiny) Cn = C(tiny);
    Dn = div(C(1), Dn);
    const delta = mul(Cn, Dn);
    f = mul(f, delta);
    if (cabs(sub(delta, C(1))) < eps) return f;
  }
  throw new Error('continued fraction for i_{l+1}/i_l did not converge');
}

// q k_{l-1}(q) / k_l(q) for complex q (Re q > 0). k_n(q) = (pi/2) e^{-q}/q * s_n(q),
// s_n(q) = sum_{k=0}^{n} (n+k)!/(k!(n-k)!) (2q)^{-k}  (finite sums).
function sk(n, q) {
  const w = div(C(1), scl(q, 2));
  let term = C(1), s = C(1);
  for (let k = 1; k <= n; k++) {
    term = scl(mul(term, w), ((n + k) * (n - k + 1)) / k);
    s = add(s, term);
  }
  return s;
}
export function besselKRatio(l, q) {
  return mul(q, div(sk(l - 1, q), sk(l, q)));
}

// ------------------------------------------------------------------ checks
function check(Gamma, omega, R, rho, l) {
  if (!Number.isInteger(l) || l < 2) throw new RangeError('l must be an integer >= 2');
  for (const [name, v] of [['Gamma', Gamma], ['omega', omega], ['R', R], ['rho', rho]])
    if (!(Number.isFinite(v) && v > 0)) throw new RangeError(name + ' must be finite and positive');
}

// ------------------------------------------------------------------ explicit series
export function coefficients(l = 2) {
  const a = l - 1, b = 2 * l + 1, r2 = Math.SQRT2;
  const c = [1,
    (r2 * Math.sqrt(a) * (l + 1)) / b ** 1.5,
    (3 * a * (l + 1) ** 2) / b ** 3,
    (r2 * (l + 1) * (29 * l ** 4 + 56 * l ** 3 + 4 * l + 19)) / (4 * Math.sqrt(a) * b ** 4.5),
    ((l + 1) * (28 * l ** 6 + 36 * l ** 5 + 2 * l ** 4 + 15 * l ** 3 + 72 * l ** 2 + 22 * l - 13)) / (a * b ** 6),
    (r2 * (l + 1) * (1783 * l ** 8 + 3088 * l ** 7 - 3456 * l ** 6 - 8120 * l ** 5 - 3398 * l ** 4 - 3840 * l ** 3
      - 7496 * l ** 2 - 2480 * l + 591)) / (32 * a ** 1.5 * b ** 7.5)];
  const d = [1, 0, 0,
    (2 * r2 * Math.sqrt(a) * (l + 1)) / b ** 1.5,
    (6 * l ** 3 + 14 * l ** 2 + 8 * l - 1) / b ** 3,
    (r2 * (l + 1) * (13 * l ** 4 - 24 * l ** 3 - 60 * l ** 2 - 40 * l + 3)) / (2 * Math.sqrt(a) * b ** 4.5),
    (2 * (l + 1) ** 2 * (16 * l ** 4 + 4 * l ** 3 - 37 * l ** 2 - 38 * l + 1)) / b ** 6];
  return { c, d };
}

export function series(Gamma, omega, R, rho, l = 2, nterms = 6) {
  if (!Number.isInteger(nterms) || nterms < 1 || nterms > 6) throw new RangeError('nterms must be an integer between 1 and 6');
  check(Gamma, omega, R, rho, l);
  const s = Math.sqrt(Gamma / omega);
  const { c, d } = coefficients(l);
  const A = (l - 1) * (2 * l + 1), B = l * (l - 1) * (l + 2);
  const nd = [1, 4, 5, 6, 7][Math.min(nterms, 5) - 1];
  let sn = 0, ss = 0;
  for (let k = 0; k < nterms; k++) sn += c[k] * s ** k;
  for (let k = 0; k < nd; k++) ss += d[k] * s ** k;
  return { nu: (R * R * Gamma / A) * sn, sigma: (rho * R ** 3 * omega ** 2 / B) * ss };
}

// ------------------------------------------------------------------ exact inversion (vacuum)
// right-hand side F of the dispersion relation (viscous units); depends on q only through q^2
function rhs(nu, lam, R, l) {
  const q2 = scl(lam, (R * R) / nu);
  const Q = besselIRatio(l, q2);
  const A = (l - 1) * (2 * l + 1), B = l * (l - 1) * (l + 2);
  const q4 = mul(q2, q2);
  const num = sub(add(q4, scl(q2, 2 * A)), add(scl(mul(Q, q2), 2), scl(Q, 4 * B)));
  return div(mul(q2, num), sub(scl(Q, 2), q2));
}

// Brent's method (as scipy.optimize.brentq)
function brentq(f, a, b, xtol = 1e-14, rtol = 1e-14, maxiter = 200) {
  let fa = f(a), fb = f(b);
  if (fa === 0) return a;
  if (fb === 0) return b;
  if (Math.sign(fa) === Math.sign(fb)) throw new Error('root not bracketed');
  let c = a, fc = fa, d = b - a, e = d;
  for (let it = 0; it < maxiter; it++) {
    if (Math.sign(fb) === Math.sign(fc)) { c = a; fc = fa; d = b - a; e = d; }
    if (Math.abs(fc) < Math.abs(fb)) { a = b; b = c; c = a; fa = fb; fb = fc; fc = fa; }
    const tol = 2 * Number.EPSILON * Math.abs(b) + 0.5 * (xtol + rtol * Math.abs(b));
    const m = 0.5 * (c - b);
    if (Math.abs(m) <= tol || fb === 0) return b;
    if (Math.abs(e) >= tol && Math.abs(fa) > Math.abs(fb)) {
      let p, q, r;
      const s = fb / fa;
      if (a === c) { p = 2 * m * s; q = 1 - s; }
      else { q = fa / fc; r = fb / fc; p = s * (2 * m * q * (q - r) - (b - a) * (r - 1)); q = (q - 1) * (r - 1) * (s - 1); }
      if (p > 0) q = -q; else p = -p;
      if (2 * p < Math.min(3 * m * q - Math.abs(tol * q), Math.abs(e * q))) { e = d; d = p / q; }
      else { d = m; e = d; }
    } else { d = m; e = d; }
    a = b; fa = fb;
    b += Math.abs(d) > tol ? d : (m > 0 ? tol : -tol);
    fb = f(b);
  }
  throw new Error('Brent: no convergence');
}

function bracketAndSolve(lam, R, l, lo) {
  const f = (x) => rhs(Math.exp(x), lam, R, l).im;
  const flo = f(lo);
  let hi = lo, found = false;
  for (let k = 0; k < 60; k++) {
    hi += Math.log(1.25);
    if (Math.sign(f(hi)) !== Math.sign(flo)) { found = true; break; }
  }
  if (!found) throw new Error('no sign change of Im F found');
  return { nu: Math.exp(brentq(f, lo, hi)), hi };
}

// Exact inversion: nu is the real root of Im F(nu) = 0 above the Lamb value; sigma from Re F.
// Returns { nu, sigma, Ssigma } (Ssigma = d ln sigma / d ln Gamma when warn is true).
export function exact(Gamma, omega, R, rho, l = 2, warn = true) {
  check(Gamma, omega, R, rho, l);
  const lam = C(-Gamma, omega);
  const A = (l - 1) * (2 * l + 1), B = l * (l - 1) * (l + 2);
  const lo = Math.log((R * R * Gamma) / A);
  const { nu, hi } = bracketAndSolve(lam, R, l, lo);
  const F = rhs(nu, lam, R, l);
  if (Math.abs(F.im) > 1e-8 * cabs(F)) throw new Error("Brent's method did not converge to a root");
  const sigma = (rho * nu * nu * F.re) / (B * R);
  const out = { nu, sigma, Ssigma: null };
  if (warn) {
    const h = 1e-4, lam1 = C(-Gamma * (1 + h), omega);
    const g = (x) => rhs(Math.exp(x), lam1, R, l).im;
    const nu1 = Math.exp(brentq(g, lo, hi + Math.log(1.25)));
    const sigma1 = (rho * nu1 * nu1 * rhs(nu1, lam1, R, l).re) / (B * R);
    out.Ssigma = Math.log(sigma1 / sigma) / Math.log1p(h);
  }
  return out;
}

// ------------------------------------------------------------------ gas correction
// closed-form first-order gas shift of lambda, Eq. (11) of the paper
function gasClosed(lam, R, rho, rhoG, muG, l) {
  const qg = csqrt(scl(lam, (R * R * rhoG) / muG));
  const Pm = besselKRatio(l, qg);                    // q k_{l-1}/k_l
  const P = add(C(2 * l + 1), Pm);                   // q k_{l+1}/k_l
  const qg2 = mul(qg, qg);
  const t1 = mul(scl(div(qg2, Pm), -muG / R), add(scl(P, l), C((l + 1) * (2 * l + 1))));
  const br = add(t1, C((2 * (l * l - 1) * (2 * l + 1) * muG) / R));
  return div(mul(lam, br), C(0, 2 * lam.im * (l + 1) * rho * R));
}

// U, V, U', V' at r = 1 of curl curl(r S(r) Y e_r), S = i_l(qr)/i_l(q) ('i') or k_l(qr)/k_l(q) ('k')
function vort(l, q, kind) {
  let dS;
  if (kind === 'i') dS = add(besselIRatio(l, mul(q, q)), C(l));
  else dS = sub(C(l), add(C(2 * l + 1), besselKRatio(l, q)));
  const L = l * (l + 1);
  const d2S = sub(add(mul(q, q), C(L)), scl(dS, 2));
  return [C(L), add(C(1), dS), scl(sub(dS, C(1)), L), add(sub(dS, C(1)), d2S)];
}

function det3(M) {
  const t = (a, b, c) => mul(a, sub(mul(b[0], c[1]), mul(b[1], c[0])));
  return add(sub(t(M[0][0], [M[1][1], M[1][2]], [M[2][1], M[2][2]]), t(M[0][1], [M[1][0], M[1][2]], [M[2][0], M[2][2]])),
    t(M[0][2], [M[1][0], M[1][1]], [M[2][0], M[2][1]]));
}

// 3x3 determinant of the drop with eps times the gas traction (units R = rho = nu = 1)
function D2(lam, l, K, rr, mr, eps) {
  const [Ui, Vi, dUi, dVi] = vort(l, csqrt(lam), 'i');
  const U = [C(l), Ui], V = [C(1), Vi];
  const sig = [add(lam, C(2 * l * (l - 1))), scl(dUi, 2)];
  const tau = [C(2 * (l - 1)), add(sub(dVi, Vi), Ui)];
  const [Uo, Vo, dUo, dVo] = vort(l, csqrt(scl(lam, rr / mr)), 'k');
  // A = [[-(l+1), Uo], [1, Vo]], S = [[rr lam + 2 mr (l+1)(l+2), 2 mr dUo], [-2 mr (l+2), mr (dVo - Vo + Uo)]]
  const a00 = C(-(l + 1)), a01 = Uo, a10 = C(1), a11 = Vo;
  const detA = sub(mul(a00, a11), mul(a01, a10));
  const Ai = [[div(a11, detA), div(scl(a01, -1), detA)], [div(scl(a10, -1), detA), div(a00, detA)]];
  const S = [[add(scl(lam, rr), C(2 * mr * (l + 1) * (l + 2))), scl(dUo, 2 * mr)],
    [C(-2 * mr * (l + 2)), scl(add(sub(dVo, Vo), Uo), mr)]];
  const T = [0, 1].map((i) => [0, 1].map((j) => scl(add(mul(S[i][0], Ai[0][j]), mul(S[i][1], Ai[1][j])), eps)));
  const M = [
    [U[0], U[1], scl(lam, -1)],
    [sub(sub(tau[0], mul(T[1][0], U[0])), mul(T[1][1], V[0])), sub(sub(tau[1], mul(T[1][0], U[1])), mul(T[1][1], V[1])), C(0)],
    [sub(sub(sig[0], mul(T[0][0], U[0])), mul(T[0][1], V[0])), sub(sub(sig[1], mul(T[0][0], U[1])), mul(T[0][1], V[1])), C(K)],
  ];
  return det3(M);
}

// gas shift by expansion of the exact two-fluid determinant in the gas strength,
// at the vacuum eigenvalue lamC of the current estimate (nu, sigma)
function gasRefined(lamC, nu, sigma, R, rho, rhoG, muG, l, order) {
  const ts = (R * R) / nu;
  const lt = scl(lamC, ts);
  const K = ((l - 1) * (l + 2) * sigma * R) / (rho * nu * nu);
  const rr = rhoG / rho, mr = muG / (rho * nu);
  const D = (x, e) => D2(x, l, K, rr, mr, e);
  const D0 = D(lt, 0), Dp = D(lt, 1), Dm = D(lt, -1);
  const De = scl(sub(Dp, Dm), 0.5), Dee = sub(add(Dp, Dm), scl(D0, 2));
  const h = 1e-4 * cabs(lt), H = C(h);
  const Dl = scl(sub(D(add(lt, H), 0), D(sub(lt, H), 0)), 1 / (2 * h));
  const d1 = scl(div(De, Dl), -1);
  if (order === 1) return scl(d1, 1 / ts);
  const Dll = scl(add(sub(D(add(lt, H), 0), scl(D0, 2)), D(sub(lt, H), 0)), 1 / (h * h));
  const Del = scl(add(sub(sub(D(add(lt, H), 1), D(add(lt, H), -1)), D(sub(lt, H), 1)), D(sub(lt, H), -1)), 1 / (4 * h));
  const d2 = scl(div(add(add(Dee, scl(mul(Del, d1), 2)), mul(Dll, mul(d1, d1))), Dl), -1);
  return scl(add(d1, scl(d2, 0.5)), 1 / ts);
}

// Remove the effect of a quiescent, unbounded continuum gas.
// refine: 0 closed form (Eq. 11); 1, 2: drop treated exactly, first/second order in the gas.
// mfp: optional mean free path of the gas [m] for the continuum check.
// Returns { Gamma, omega, load, warnings } with the vacuum values; load = Delta Gamma_g / Gamma_c.
export function gasCorrection(Gamma, omega, R, rho, rhoG, muG, l = 2, refine = 0, mfp = null) {
  if (![0, 1, 2].includes(refine)) throw new RangeError('refine must be 0, 1 or 2');
  check(Gamma, omega, R, rho, l);
  if (!(Number.isFinite(rhoG) && Number.isFinite(muG) && rhoG > 0 && muG > 0))
    throw new RangeError('rho_g and mu_g must be finite and positive');
  const warnings = [];
  const lam = C(-Gamma, omega);
  let lamC = sub(lam, gasClosed(lam, R, rho, rhoG, muG, l));
  if (-lamC.re <= 0) throw new RangeError('the gas correction exceeds the measured damping rate');
  let Kn = null;
  if (mfp !== null) {
    const dg = (R * Math.SQRT2) / cabs(csqrt(scl(lam, (R * R * rhoG) / muG)));
    Kn = mfp / Math.min(R, dg);
    if (Kn > 0.01) warnings.push('knudsen');
  }
  const load = Gamma / -lamC.re - 1;
  if (load > 1) warnings.push('gasDominates');
  else if (refine === 0 && load > 0.1) warnings.push('useRefine');
  if (refine) {
    for (let it = 0; it < 2; it++) {
      const { nu, sigma } = exact(-lamC.re, lamC.im, R, rho, l, false);
      lamC = sub(lam, gasRefined(lamC, nu, sigma, R, rho, rhoG, muG, l, refine));
    }
  }
  return { Gamma: -lamC.re, omega: lamC.im, load, Kn, warnings };
}

// ------------------------------------------------------------------ gas properties
import { GASES, GAS_T0, GAS_DT } from './gases.js';
// viscosity [Pa s], density [kg/m^3] and mean free path [m] of Ar or He at T [K] and p [Pa];
// mu and rho T interpolated log-log in T, rho scaled with p (the gas is ideal to < 1e-3 here)
export function gasProps(gas, T, p) {
  const g = GASES[gas];
  const n = g.mu.length, Tmax = GAS_T0 + GAS_DT * (n - 1);
  if (!(T >= GAS_T0 && T <= Tmax)) throw new RangeError(`T must be between ${GAS_T0} and ${Tmax} K`);
  if (!(p > 0)) throw new RangeError('p must be positive');
  const x = (T - GAS_T0) / GAS_DT, i = Math.min(n - 2, Math.floor(x));
  const T0 = GAS_T0 + GAS_DT * i, T1 = T0 + GAS_DT, w = Math.log(T / T0) / Math.log(T1 / T0);
  const lin = (a, b) => Math.exp((1 - w) * Math.log(a) + w * Math.log(b));
  const mu = lin(g.mu[i], g.mu[i + 1]);
  const rho = (lin(g.rho[i] * T0, g.rho[i + 1] * T1) / T) * (p / 101325);
  const mfp = (mu / p) * Math.sqrt((Math.PI * 8.314462618 * T) / (2 * g.M));
  return { mu, rho, mfp, extrapolated: T > g.Tmax };
}
