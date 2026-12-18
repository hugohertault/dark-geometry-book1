# (c) Hugo Hertault 2026, MIT License
"""Monotonicity of the trace ratio and of two variants of it (Chapter 7).

I        = (1 - 3 w_tot)/10                 trace ratio of the Hubble diamond
I_clock  = I - Omega_b/10                   dark-sector share: (eps + 4V)/(10 rho_tot)
I_f      = I + (f - 1) Omega_m/10           trace ratio with a weight f for cold matter (f = 5/4: Section 6.5)

The script reads the posterior chains of the companion code of "Closing the dark clock" (free dark-energy
density at four spline nodes, fitted to DESI DR2 BAO + Pantheon+ + Planck distance priors) and applies the
criterion of that paper to each quantity: derivative with respect to z, computed analytically, non-positive at
the 2001 points of step 0.001 on 0 <= z <= 2. The three spline families of the paper are treated in turn.

With L = d ln rho_tot / d ln a = 10 I - 4, a conserved component of density fraction Omega_i and equation of
state w_i obeys d Omega_i / d ln a = -Omega_i (3 + 3 w_i + L), so that
    dI_clock/dln a = dI/dln a + Omega_b (10 I - 1)/10,
    dI_f/dln a     = dI/dln a - (f - 1) Omega_m (10 I - 1)/10.

Needs the package `closure` and the archived chains of
    https://github.com/hugohertault/dark-clock-closure   (doi:10.5281/zenodo.24894299)
    pip install -e /path/to/dark-clock-closure

Usage:  python3 b1_ch7_iclock.py
Output: b1_ch7_iclock.json
"""
import os, json
import numpy as np
from closure.trace import history_spline, VARIANTS
from closure.constants import OB
from closure.paths import res

HERE = os.path.dirname(os.path.abspath(__file__))
Z = np.linspace(0, 2.0, 2001)
EPS = 1e-12
WEIGHTS = (0.5, 1.25, 1.5)


def max_drop(row):
    """largest relative decrease in time of a history ordered by increasing z."""
    past_max = np.maximum.accumulate(row[::-1])
    return float(np.max((past_max - row[::-1])/past_max))


def summary(A, dAdz, chi):
    mono = dAdz.max(axis=1) <= EPS
    viol = ~mono
    drop = np.array([max_drop(r) for r in A[viol]])
    zv = Z[np.argmax(dAdz[viol], axis=1)]
    return dict(fraction_monotone=float(mono.mean()),
                chi2_best_sample=float(chi.min()), chi2_best_monotone_sample=float(chi[mono].min()),
                median_relative_drop_nonmonotone=float(np.median(drop)),
                z_largest_violation_16_50_84=np.percentile(zv, [16, 50, 84]).tolist(),
                today_16_50_84=np.percentile(A[:, 0], [16, 50, 84]).tolist(),
                fraction_increasing_today=float((dAdz[:, 0] < 0).mean()))


out = {}
for variant in VARIANTS:
    d = np.load(res(f'chain_{variant}.npz'))
    ch = d['chain'].reshape(-1, 6); chi = -2*d['logp'].reshape(-1)
    n = len(ch)
    I = np.empty((n, len(Z))); dI = np.empty_like(I); Ob = np.empty_like(I); Om = np.empty_like(I)
    for k, s in enumerate(ch):
        b = history_spline(Z, s[0], s[1], s[2:], **VARIANTS[variant])
        I[k], dI[k] = b['I'], b['dIdlna']
        Ob[k] = b['rho_b']/b['rho']
        Om[k] = (b['rho_b'] + s[1]*(1 + Z)**3)/b['rho']
    todz = -1/(1 + Z)                                   # d/dz = -(1/(1+z)) d/dln a
    r = dict(n_samples=n, I=summary(I, dI*todz, chi),
             I_clock=summary(I - Ob/10, (dI + Ob*(10*I - 1)/10)*todz, chi))
    for f in WEIGHTS:
        r[f'I_f={f}'] = summary(I + (f - 1)*Om/10, (dI - (f - 1)*Om*(10*I - 1)/10)*todz, chi)
    out[variant] = r
    print(variant)
    for name, v in r.items():
        if isinstance(v, dict):
            print('  %-9s monotone %.3f   drop %.3f   z_viol %.2f   today %.3f   rising today %.3f' % (
                name, v['fraction_monotone'], v['median_relative_drop_nonmonotone'],
                v['z_largest_violation_16_50_84'][1], v['today_16_50_84'][1], v['fraction_increasing_today']))

json.dump(out, open(os.path.join(HERE, 'b1_ch7_iclock.json'), 'w'), indent=1)
