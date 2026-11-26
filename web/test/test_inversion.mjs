// Tests of src/inversion.js against odrop_inversion.py (the companion code of the article):
// reference values in test/inversion_reference.json (written by scipy/mpmath/CoolProp).
import { readFileSync } from 'node:fs';
import { besselIRatio, besselKRatio, series, exact, gasCorrection, gasProps } from '../src/inversion.js';

const ref = JSON.parse(readFileSync(new URL('./inversion_reference.json', import.meta.url)));
let fails = 0, n = 0;
function close(name, a, b, tol) {
  n++;
  const e = Math.abs(a - b) / Math.max(Math.abs(b), 1e-300);
  if (!(e <= tol)) { fails++; console.log(`FAIL ${name}: ${a} vs ${b} (rel ${e.toExponential(2)})`); }
  return e;
}
let worst = {};
const track = (k, e) => { worst[k] = Math.max(worst[k] || 0, e); };

for (const b of ref.bessel) {
  if (b.I) {
    const z = besselIRatio(b.l, { re: b.q2[0], im: b.q2[1] });
    const m = Math.hypot(b.I[0], b.I[1]);
    track('bessel i', close(`i ratio l=${b.l}`, Math.hypot(z.re - b.I[0], z.im - b.I[1]) / m + 1, 1, 1e-13));
  }
  if (b.Kr) {
    const z = besselKRatio(b.l, { re: b.q[0], im: b.q[1] });
    const m = Math.hypot(b.Kr[0], b.Kr[1]);
    track('bessel k', close(`k ratio l=${b.l}`, Math.hypot(z.re - b.Kr[0], z.im - b.Kr[1]) / m + 1, 1, 1e-13));
  }
}
for (const s of ref.series) {
  const r = series(s.G, s.w, s.R, s.rho, s.l, s.N);
  track('series', close(`series nu l=${s.l} N=${s.N}`, r.nu, s.nu, 1e-13));
  track('series', close(`series sigma l=${s.l} N=${s.N}`, r.sigma, s.sigma, 1e-13));
}
for (const s of ref.exact) {
  const r = exact(s.G, s.w, s.R, s.rho, s.l, true);
  track('exact vs python', close(`exact nu l=${s.l}`, r.nu, s.nu, 1e-11));
  track('exact vs python', close(`exact sigma l=${s.l}`, r.sigma, s.sigma, 1e-11));
  // back to the properties that produced the root (only for the least-damped oscillatory
  // mode; two roots of the reference set, l = 5, 6 at Oh = 0.4, are not: Gamma/omega > 1)
  if (s.G / s.w < 1) {
    track('exact vs truth', close(`exact nu true l=${s.l}`, r.nu, s.nu_true, 1e-9));
    track('exact vs truth', close(`exact sigma true l=${s.l}`, r.sigma, s.sigma_true, 1e-9));
  }
}
for (const g of ref.gas) {
  for (const k of [0, 1, 2]) {
    const c = gasCorrection(g.G, g.w, g.R, g.rho, g.rg, g.mg, g.l, k);
    const r = exact(c.Gamma, c.omega, g.R, g.rho, g.l, false);
    const [Gc, wc, nu, sg] = g['r' + k];
    const tag = `${g.name}/${g.gas} p=${g.p} l=${g.l} refine=${k}`;
    track('gas vs python', close(tag + ' Gamma_c', c.Gamma, Gc, 1e-9));
    track('gas vs python', close(tag + ' omega_c', c.omega, wc, 1e-11));
    track('gas vs python', close(tag + ' nu', r.nu, nu, 1e-9));
    track('gas vs python', close(tag + ' sigma', r.sigma, sg, 1e-9));
  }
}
// gas properties against CoolProp (interpolated table; density scaled with p)
for (const g of ref.gasprops) {
  const r = gasProps(g.gas, g.T, g.p);
  track('gas mu', close(`${g.gas} mu T=${g.T}`, r.mu, g.mu, 1e-3));   // mu is taken at 101325 Pa: 8e-4 at 293 K, 2 atm
  track('gas rho', close(`${g.gas} rho T=${g.T} p=${g.p}`, r.rho, g.rho, 2e-3));
}
// invalid input
for (const bad of [() => exact(-1, 1, 1e-3, 1000), () => exact(1, 1, 1e-3, 1000, 1), () => gasCorrection(1, 1, 1e-3, 1000, 0, 1e-5)]) {
  n++; try { bad(); fails++; console.log('FAIL: invalid input accepted'); } catch (e) { /* expected */ }
}
for (const [k, v] of Object.entries(worst)) console.log(`max relative difference, ${k}: ${v.toExponential(2)}`);
console.log(`${n - fails}/${n} checks passed`);
if (fails) process.exit(1);
