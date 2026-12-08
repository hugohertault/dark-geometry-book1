"""Second law for the share of the clock (Chapter 7).

I       = (1 - 3 w_tot)/10                      saturation of the Hubble diamond
I_clock = (eps + 4V)/(10 rho_tot) = I - rho_b/(10 rho_tot)

Tests dI/dt >= 0 and dI_clock/dt >= 0 on a posterior chain of the free dark-energy model
(four spline nodes) fitted to DESI DR2 BAO + Pantheon+ + Planck distance priors.

Needs the package `closure` of the companion code of "Closing the dark clock":
    https://github.com/hugohertault/dark-clock-closure   (doi:10.5281/zenodo.24894299)
    pip install -e /path/to/dark-clock-closure

Usage:
    python3 b1_ch7_iclock.py                 # chain of the book, b1_ch7_chain.npz
    python3 b1_ch7_iclock.py path/to/chain   # e.g. results/second_law_chain.npz of the companion code,
                                             # regenerated there by analyses/02_second_law/mcmc.py
Output: b1_ch7_iclock.json
"""
import sys, os, json
import numpy as np
from closure.trace import SplineDE, saturation_spline
from closure.constants import OB, OMR

HERE = os.path.dirname(os.path.abspath(__file__))
path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, 'b1_ch7_chain.npz')
d = np.load(path)
ch = d['ch'] if 'ch' in d else d['chain']
lp = d['lp'] if 'lp' in d else d['logp']
chi = -2*lp

ZG = np.linspace(0, 3.0, 301)
XG = -np.log1p(ZG)
TOL = 1e-4
m2 = ZG <= 2.0

I = np.empty((len(ch), len(ZG))); Ic = np.empty_like(I)
for k, s in enumerate(ch):
    h, omc, q = s[0], s[1], s[2:]
    I[k] = saturation_spline(ZG, h, omc, q)[0]
    rde = (h**2 - omc - OB - OMR)*np.exp(SplineDE(q).lnrho(XG))
    rho = (omc + OB)*(1 + ZG)**3 + OMR*(1 + ZG)**4 + rde
    Ic[k] = I[k] - OB*(1 + ZG)**3/(10*rho)


def monotone(A):
    """A increasing in time <=> decreasing with z, on 0 < z < 2."""
    return np.all(np.diff(A[:, m2], axis=1) <= TOL, axis=1)


def drop(A):
    """largest relative decrease of A in time."""
    A = A[:, m2]; best = np.zeros(len(A))
    for i in range(A.shape[1]):
        later = A[:, :i+1].min(axis=1)
        best = np.maximum(best, (A[:, i] - later)/A[:, i])
    return best


res = {}
for name, A in [('I', I), ('I_clock', Ic)]:
    mo = monotone(A); dr = drop(A)
    zv = [ZG[m2][np.argmax(np.diff(A[k, m2]))] for k in np.where(~mo)[0][:4000]]
    res[name] = dict(fraction_monotone_0_2=float(mo.mean()), chi2_min=float(chi.min()),
                     chi2_min_monotone=float(chi[mo].min()),
                     drop_quantiles_50_84_95=np.percentile(dr, [50, 84, 95]).tolist(),
                     z_violation_16_50_84=np.percentile(zv, [16, 50, 84]).tolist() if zv else None,
                     today=[float(np.median(A[:, 0])), float(A[:, 0].std())],
                     increasing_today=float((A[:, 0] > A[:, 1]).mean()))
res['n'] = int(len(ch)); res['bestfit'] = ch[chi.argmin()].tolist()
print(json.dumps(res, indent=1))
json.dump(res, open(os.path.join(HERE, 'b1_ch7_iclock.json'), 'w'), indent=1)
