# (c) Hugo Hertault 2026, MIT License
"""Modular Hamiltonian of a ball on a slice of the clock in de Sitter space, massive free scalar,
Bunch-Davies state, angular momentum l (default 0) (radial lattice, comoving, spacing 1 at a = 1).

Each lattice mode of comoving wavenumber k evolves as a de Sitter mode,
    f_k(eta) ~ (-eta)^{3/2} H^{(1)}_nu(-k eta),  nu = sqrt(9/4 - m^2 L^2),
normalised by the Wronskian. At eta = -L (a = 1) the state is Gaussian with correlators
X = <phi phi>, P = <pi pi>, C = <{phi, pi}>/2 (C does not vanish: the slice is not a moment of
time symmetry). The reduced state of the ball has K = (1/2) xi^T k xi, xi = (phi, pi),
    k = sigma^{-1/2} h(-A^2) sigma^{-1/2},  A = sigma^{1/2} J sigma^{1/2},
    h(y) = sqrt(y) ln[(sqrt(y) + 1/2)/(sqrt(y) - 1/2)].
A lump of cold matter at rest with respect to the clock, of profile b, has (average over the
phase of the oscillation)  Delta K / E = beta = [b k_pp b / b.b + b k_ff b / b.W.b] / 2,
with W the matrix of squared frequencies of the lattice at a = 1.
Compared with the conformal weight 2 pi (R^2 - r^2)/(2R), the bound 2 pi (R - r) and the
central static patch 2 pi L.
usage: n  m  R/L  dps  NT  s  [l]    (R/L = 0 gives flat spacetime)"""
import sys
from mpmath import mp, mpf, mpc, matrix, sqrt, pi, log, eigsy, exp, hankel1, re, im, conj
mp.dps = int(sys.argv[4]); n = int(sys.argv[1]); m = mpf(sys.argv[2]); x = mpf(sys.argv[3]); NT = int(sys.argv[5]); s = mpf(sys.argv[6])
ell = int(sys.argv[7]) if len(sys.argv) > 7 else 0
R = mpf(n) + mpf(1)/2
Km = matrix(NT, NT)
for j in range(1, NT+1):
    i = j-1
    Km[i, i] += mpf(ell*(ell+1))/mpf(j)**2 + (mpf(j)+mpf(1)/2)**2/mpf(j)**2
    if j > 1: Km[i, i] += (mpf(j)-mpf(1)/2)**2/mpf(j)**2
    if j < NT: Km[i, i+1] = Km[i+1, i] = -(mpf(j)+mpf(1)/2)**2/(mpf(j)*(j+1))
ek, Ok = eigsy(Km)
if x == 0:
    L = None
    xs = [1/(2*sqrt(e+m*m)) for e in ek]; ps = [sqrt(e+m*m)/2 for e in ek]; cs = [mpf(0)]*NT
else:
    L = R/x; nu = sqrt(mpc(mpf(9)/4 - m*m*L*L))
    xs, ps, cs = [], [], []
    for e in ek:
        z = sqrt(e)*L
        H = hankel1(nu, z); dH = hankel1(nu-1, z) - nu/z*H
        f = L**1.5*H; df = -mpf(3)/2*sqrt(L)*H - sqrt(e)*L**1.5*dH     # d/d eta at eta = -L
        w = abs(2*im(f*conj(df)))
        xs.append(abs(f)**2/w); ps.append(abs(df)**2/w); cs.append(re(conj(f)*df)/w)
    print('# purity check, max |X P - C^2 - 1/4| =', mp.nstr(max(abs(a*b-c*c-mpf(1)/4) for a, b, c in zip(xs, ps, cs)), 3))
def fun(v):
    D = matrix(NT, NT)
    for i in range(NT): D[i, i] = v[i]
    return (Ok*D*Ok.T)[0:n, 0:n]
X, P, C = fun(xs), fun(ps), fun(cs)
N2 = 2*n
sig = matrix(N2, N2)
for i in range(n):
    for j in range(n):
        sig[i, j] = X[i, j]; sig[n+i, n+j] = P[i, j]; sig[i, n+j] = C[i, j]; sig[n+j, i] = C[i, j]
def dg(v):
    D = matrix(N2, N2)
    for i in range(N2): D[i, i] = v[i]
    return D
es, Os = eigsy(sig)
sh = Os*dg([sqrt(e) for e in es])*Os.T; shi = Os*dg([1/sqrt(e) for e in es])*Os.T
J = matrix(N2, N2)
for i in range(n): J[i, n+i] = 1; J[n+i, i] = -1
A = sh*J*sh
B = -(A*A); B = (B + B.T)/2
eb, Ob = eigsy(B)
assert min(eb) > mpf(1)/4, 'precision too low: raise dps'
print('# min nu - 1/2 =', mp.nstr(min(sqrt(e) for e in eb) - mpf(1)/2, 5))
def h(y):
    v = sqrt(y); return v*log((v+mpf(1)/2)/(v-mpf(1)/2))
k = shi*Ob*dg([h(e) for e in eb])*Ob.T*shi
print('# r/R  beta/(2 pi R)  conformal  bound   pi-part  phi-part  (m R = %s, R/L = %s, s = %s)' % (mp.nstr(m*R, 4), mp.nstr(x, 3), mp.nstr(s, 3)))
for r0 in range(int(3*s)+1, n-int(3*s)+1, max(1, n//14)):
    b = [exp(-(mpf(j)-r0)**2/(2*s*s)) for j in range(1, n+1)]
    bb = sum(v*v for v in b)
    kpp = sum(b[i]*k[n+i, n+j]*b[j] for i in range(n) for j in range(n))
    kff = sum(b[i]*k[i, j]*b[j] for i in range(n) for j in range(n))
    bWb = sum(b[i]*Km[i, j]*b[j] for i in range(n) for j in range(max(0, i-1), min(n, i+2))) + m*m*bb
    r = mpf(r0); beta = (kpp/bb + kff/bWb)/2
    print(mp.nstr(r/R, 3), mp.nstr(beta/(2*pi*R), 5), mp.nstr((R*R-r*r)/(2*R*R), 5), mp.nstr((R-r)/R, 5), mp.nstr(kpp/bb/(2*pi*R), 5), mp.nstr(kff/bWb/(2*pi*R), 5))
