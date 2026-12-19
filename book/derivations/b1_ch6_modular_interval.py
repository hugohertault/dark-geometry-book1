# (c) Hugo Hertault 2026, MIT License
"""Modular Hamiltonian of an interval for a massive free scalar on a lattice (1+1 d).
K = pi N pi + phi M phi, from the vacuum correlators X=<phi phi>, P=<pi pi> restricted
to the interval (Casini-Huerta). Effective inverse temperature seen by a localized coherent
excitation at rest: beta_pi = 2 bNb/(b.b), beta_phi = 2 aMa/(a(-lap+m^2)a).
Compared with the conformal value 2 pi x(L-x)/L and with the Rindler bound 2 pi min(x, L-x).
usage: n  m  [dps] [width]      e.g.  20 1.0 120 1.5"""
import sys
from mpmath import mp, mpf, matrix, cos, sqrt, pi, log, eigsy, exp, sin
mp.dps = int(sys.argv[3]) if len(sys.argv) > 3 else 250
n = int(sys.argv[1]); m = mpf(sys.argv[2]); NR = 4000
ks = [2*pi*k/NR for k in range(NR)]
om = [sqrt(m*m + 4*sin(k/2)**2) for k in ks]
Xd = [sum(cos(ks[k]*d)/(2*om[k]) for k in range(NR))/NR for d in range(n)]
Pd = [sum(cos(ks[k]*d)*om[k]/2 for k in range(NR))/NR for d in range(n)]
X = matrix(n, n); P = matrix(n, n)
for i in range(n):
    for j in range(n):
        X[i, j] = Xd[abs(i-j)]; P[i, j] = Pd[abs(i-j)]
# symmetric form: X^{1/2} P X^{1/2} = O nu^2 O^T
ex, Ox = eigsy(X)
Xh = Ox*matrix([[sqrt(ex[i]) if i == j else 0 for j in range(n)] for i in range(n)])*Ox.T
Xmh = Ox*matrix([[1/sqrt(ex[i]) if i == j else 0 for j in range(n)] for i in range(n)])*Ox.T
S = Xh*P*Xh
e2, O = eigsy(S)
nu = [sqrt(e2[i]) for i in range(n)]
assert min(nu) > mpf(1)/2, 'increase precision or check the volume'
print('min nu-1/2 =', mp.nstr(min(nu) - mpf(1)/2, 5), ' max nu =', mp.nstr(max(nu), 5))
g = [log((v + mpf(1)/2)/(v - mpf(1)/2))/(2*v) for v in nu]       # eps/nu... g(nu)
G = O*matrix([[g[i] if i == j else 0 for j in range(n)] for i in range(n)])*O.T
N = Xh*G*Xh            # coefficient of pi pi
M = Xmh*(O*matrix([[g[i]*e2[i] if i == j else 0 for j in range(n)] for i in range(n)])*O.T)*Xmh   # coefficient of phi phi
s = mpf(sys.argv[4]) if len(sys.argv) > 4 else min(mpf(4),mpf(n)/8)
print('# x/L  beta_pi/(2piL)  beta_phi/(2piL)  conformal  rindler_bound   (m L = %s, s = %s)' % (mp.nstr(m*n, 4), mp.nstr(s, 3)))
for x0 in range(int(3*s), n - int(3*s), max(1, n//16)):
    b = matrix([exp(-(mpf(i) - x0)**2/(2*s*s)) for i in range(n)])
    bb = sum(b[i]**2 for i in range(n))
    bNb = (b.T*N*b)[0]
    # energy of a phi displacement: 1/2 a(-lap+m^2)a on the infinite lattice (zero extension)
    grad = b[0]**2 + b[n-1]**2 + sum((b[i+1] - b[i])**2 for i in range(n-1))
    aKa = grad + m*m*bb
    bMb = (b.T*M*b)[0]
    L = mpf(n); xx = mpf(x0) + mpf(1)/2
    print(mp.nstr(xx/L, 3), mp.nstr(2*bNb/bb/(2*pi*L), 5), mp.nstr(2*bMb/aKa/(2*pi*L), 5),
          mp.nstr(xx*(L - xx)/L/L, 5), mp.nstr(min(xx, L - xx)/L, 5))
