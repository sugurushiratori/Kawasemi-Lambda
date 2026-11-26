"""Reference values for web/test/test_inversion.mjs (test/inversion_reference.json).

Uses odrop_inversion.py and scripts/two_fluid.py, the companion code of the article (not part of
this repository), with scipy, mpmath and CoolProp:
    python3 make_inversion_reference.py <directory of odrop_inversion.py> ../test/inversion_reference.json
The entry "gasprops" (CoolProp values for the check of src/gases.js) is added by make_gases.py --ref."""
import sys, json, warnings
import numpy as np
sys.path.insert(0, sys.argv[1])
sys.path.insert(0, sys.argv[1] + '/scripts')
from odrop_inversion import series, exact, gas_correction
from scipy.special import ive, kve
import mpmath as mp
from two_fluid import root, vacuum_root
import CoolProp.CoolProp as CP
warnings.simplefilter('ignore')
mp.mp.dps = 30
out = {'bessel': [], 'series': [], 'exact': [], 'gas': []}
rng = np.random.default_rng(1)
for l in (2, 3, 4, 6):
    for q2 in (complex(-3, 40), complex(-300, 2000), complex(-1e4, 3e4), complex(-2, 1.5), complex(5, 0.3), complex(-1e5, 2.2e5)):
        q = np.sqrt(q2)
        out['bessel'].append({'l': l, 'q2': [q2.real, q2.imag],
                              'I': [*(lambda z: (z.real, z.imag))(q * ive(l + 1.5, q) / ive(l + 0.5, q))]})
    for qk in (complex(0.02, 0.018), complex(0.6, 0.5), complex(5, 4.7), complex(60, 55)):
        z = qk * kve(l - 0.5, qk) / kve(l + 0.5, qk)
        out['bessel'][-1].setdefault('K', [])
        out['bessel'].append({'l': l, 'q': [qk.real, qk.imag], 'Kr': [z.real, z.imag]})
# synthetic measurements: exact vacuum roots for a range of Oh (rho = 3000, R = 1 mm)
R, rho = 1e-3, 3000.0
for l in (2, 3, 4, 5, 6):
    for Oh in (1e-3, 3e-3, 0.01, 0.03, 0.1, 0.2, 0.4):
        lam = vacuum_root(l, mp.mpf(Oh))
        if abs(lam.imag) < 1e-20: continue
        sig = 0.8; mu = Oh * np.sqrt(rho * sig * R); nu = mu / rho; ts = R**2 / nu
        G = float(-lam.real / ts); w = float(lam.imag / ts)
        n, s = exact(G, w, R, rho, l, warn=False)
        out['exact'].append({'l': l, 'G': G, 'w': w, 'R': R, 'rho': rho, 'nu': float(n), 'sigma': float(s), 'nu_true': nu, 'sigma_true': sig})
        for N in (1, 2, 4, 5, 6):
            n, s = series(G, w, R, rho, l, N)
            out['series'].append({'l': l, 'N': N, 'G': G, 'w': w, 'R': R, 'rho': rho, 'nu': float(n), 'sigma': float(s)})
# gas: two-fluid exact "measurements" for melts in Ar/He
M = [('Ni', 1728, 7890, 1.739, 4.7), ('Si', 1687, 2520, 0.732, 0.574), ('Al2O3', 2327, 3000, 0.650, 30), ('Slag6', 1792, 2824, 0.548, 250)]
for name, T, rho, sig, eta in M:
    mu = eta * 1e-3; nu = mu / rho
    for gas, fl in (('Ar', 'Argon'), ('He', 'Helium')):
        for p in (101325., 10132.5):
            for l in (2, 3):
                Oh = mp.mpf(mu) / mp.sqrt(rho * sig * R); ts = R**2 / nu
                rg = CP.PropsSI('D', 'T', T, 'P', p, fl); mg = CP.PropsSI('V', 'T', T, 'P', p, fl)
                lam0 = vacuum_root(l, Oh)
                lamg = root(l, Oh, mp.mpf(rg) / rho, mp.mpf(mg) / mu, lam0)
                G = float(-lamg.real / ts); w = float(lamg.imag / ts)
                rec = {'name': name, 'gas': gas, 'p': p, 'T': T, 'l': l, 'G': G, 'w': w, 'R': R, 'rho': rho, 'rg': rg, 'mg': mg,
                       'nu_true': nu, 'sigma_true': sig}
                for ref in (0, 1, 2):
                    Gc, wc = gas_correction(G, w, R, rho, rg, mg, l, refine=ref)
                    n, s = exact(Gc, wc, R, rho, l, warn=False)
                    rec[f'r{ref}'] = [float(Gc), float(wc), float(n), float(s)]
                out['gas'].append(rec)
json.dump(out, open(sys.argv[2], 'w'), indent=0)
print(len(out['bessel']), len(out['series']), len(out['exact']), len(out['gas']))
