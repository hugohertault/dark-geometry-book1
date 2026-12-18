# (c) Hugo Hertault 2026, MIT License
"""Bound on the modular energy of comoving dust in a diamond of de Sitter space.

de Sitter = hyperboloid X.X = L^2 in 5d Minkowski (-,+,+,+,+). A static patch is a wedge
{X.(a+b) > 0, X.(a-b) > 0}, a spacelike unit, b timelike unit, a.b = 0; in the Bunch-Davies
state its modular Hamiltonian is 2 pi times the boost charge, for any quantum field theory.
For a particle of unit mass at X with velocity U the charge is
    E_P = (X.a)(-U.b) + (U.a)(X.b).
A diamond D contained in P obeys  Delta K_D <= 2 pi E_P (monotonicity of relative entropy).
Diamond: edge = sphere of proper radius R on the flat (clock) slice tau = 0; dust comoving
with the flat slicing. w(r) = min over patches containing D of E_P; flat limit w = R - r.
f = <K>_bound / (2 pi rho V R / 5) = 15 int w r^2 dr / R^4."""
import numpy as np
from scipy.optimize import minimize
L = 1.0
def dot(x, y): return -x[0]*y[0] + x[1]*y[1] + x[2]*y[2]     # components (0, 1, 4)
def frame(p):
    u, ph, ps = p
    b = np.array([np.cosh(u), np.sinh(u)*np.cos(ph), np.sinh(u)*np.sin(ph)])
    eA = np.array([np.sinh(u), np.cosh(u)*np.cos(ph), np.cosh(u)*np.sin(ph)])
    eB = np.array([0.0, -np.sin(ph), np.cos(ph)])
    return np.cos(ps)*eA + np.sin(ps)*eB, b
def point(r): return np.array([r*r/(2*L), r, L - r*r/(2*L)])
def vel(r): return np.array([1 + r*r/(2*L*L), r/L, -r*r/(2*L*L)])
def E(p, r):
    a, b = frame(p); X, U = point(r), vel(r)
    return dot(X, a)*(-dot(U, b)) + dot(U, a)*dot(X, b)
def cons(p, R):
    a, b = frame(p); out = []
    for c in (1.0, -1.0):
        X = np.array([R*R/(2*L), R*c, L - R*R/(2*L)])
        out += [dot(X, a + b), dot(X, a - b)]
    # past and future tips of the diamond: on the axis at conformal times -L -+ R
    for sgn in (1.0, -1.0):
        e = L/(L + sgn*R); X0 = np.array([L*(e - 1/e)/2, 0.0, L*(e + 1/e)/2])
        out += [dot(X0, a + b), dot(X0, a - b)]
    return np.array(out)
def w(r, R, rng):
    best = np.inf
    starts = [np.array([0.0, np.pi/2, 0.0])] + [np.array([rng.normal(0, 0.7), rng.uniform(0, 2*np.pi), rng.uniform(0, 2*np.pi)]) for _ in range(60)]
    for p0 in starts:
        if np.any(cons(p0, R) < -1e-9): continue
        best = min(best, E(p0, r))
        res = minimize(E, p0, args=(r,), constraints=[{'type': 'ineq', 'fun': cons, 'args': (R,)}], method='SLSQP', bounds=[(-4, 4), (-1, 8), (-1, 8)], options={'maxiter': 300, 'ftol': 1e-12})
        if res.success and np.all(cons(res.x, R) > -1e-7): best = min(best, res.fun)
    return best
rng = np.random.default_rng(0)
print('# R/L   f_bound   w(0)/R   w(R/2)/(R/2)   [flat: 1.25, 1, 1]')
print('# central patch, E/L at r = 0, R/2, R for R = 0.9:', [float(round(E(np.array([0.0, np.pi/2, 0.0]), r), 6)) for r in (0, 0.45, 0.9)])
for R in [0.05, 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99]:
    rs = np.linspace(0, R, 25); ws = np.array([w(r, R, rng) for r in rs])
    f = 15*np.trapezoid(ws*rs**2, rs)/R**4
    print(R, round(f, 4), round(ws[0]/R, 4), round(ws[12]/(R/2), 4))
