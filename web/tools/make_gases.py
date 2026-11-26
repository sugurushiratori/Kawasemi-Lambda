"""Usage: python3 make_gases.py ../src/gases.js [--ref ../test/inversion_reference.json]

web/src/gases.js: viscosity and density (at 101325 Pa) of Ar and He, 200-4000 K, from CoolProp
(Ar: Lemmon & Jacobsen 2004; He: Arp et al. 1998 / Ortiz-Vega et al.), as used in the article."""
import sys, numpy as np, CoolProp, CoolProp.CoolProp as CP
T = np.arange(200, 4001, 10)
lines = ['// Ar and He: viscosity mu [Pa s] and density rho [kg/m^3] at 101325 Pa on a 10 K grid,',
         f'// 200-4000 K, from CoolProp {CoolProp.__version__} (as in the article; the correlations are fitted up to',
         '// 2000 K and extrapolated above). Written by a script from CoolProp; do not edit by hand.',
         'export const GAS_T0 = 200, GAS_DT = 10;', 'export const GASES = {']
for key, fl in (('Ar', 'Argon'), ('He', 'Helium')):
    mu = [CP.PropsSI('V', 'T', t, 'P', 101325, fl) for t in T]
    rho = [CP.PropsSI('D', 'T', t, 'P', 101325, fl) for t in T]
    M = CP.PropsSI('M', fl); Tmax = CP.PropsSI('Tmax', fl)
    lines.append(f"  {key}: {{ M: {M!r}, Tmax: {Tmax:g},")
    lines.append('    mu: [' + ', '.join(f'{v:.6e}' for v in mu) + '],')
    lines.append('    rho: [' + ', '.join(f'{v:.6e}' for v in rho) + '] },')
lines.append('};')
open(sys.argv[1], 'w').write('\n'.join(lines) + '\n')
# interpolation check (log-log linear in T for mu, log-log for rho*T)
err = 0
for key, fl in (('Ar', 'Argon'), ('He', 'Helium')):
    mu = np.array([CP.PropsSI('V', 'T', t, 'P', 101325, fl) for t in T])
    for t in np.arange(210, 3990, 7.3):
        m = np.exp(np.interp(np.log(t), np.log(T), np.log(mu)))
        err = max(err, abs(m / CP.PropsSI('V', 'T', t, 'P', 101325, fl) - 1))
print('max interpolation error of mu', err)

if '--ref' in sys.argv:
    import json
    f = sys.argv[sys.argv.index('--ref') + 1]
    d = json.load(open(f)); pts = []
    for fl, k in (('Argon', 'Ar'), ('Helium', 'He')):
        for t in (293.15, 1000, 1687, 1728, 2327.5, 3695):
            for p in (101325, 10132.5, 2e5):
                pts.append({'gas': k, 'T': t, 'p': p, 'mu': CP.PropsSI('V', 'T', t, 'P', p, fl), 'rho': CP.PropsSI('D', 'T', t, 'P', p, fl)})
    d['gasprops'] = pts
    json.dump(d, open(f, 'w'), indent=0)
