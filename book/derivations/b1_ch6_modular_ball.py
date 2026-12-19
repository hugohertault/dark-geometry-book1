# (c) Hugo Hertault 2026, MIT License
"""Modular Hamiltonian of a ball for a massive free scalar in 3+1 d, angular momentum l (radial lattice).
H_l = 1/2 sum_j [ pi_j^2 + (j+1/2)^2 (phi_{j+1}/(j+1) - phi_j/j)^2 + (l(l+1)/j^2 + m^2) phi_j^2 ],  j = 1..NT.
Ball = sites 1..n. K = pi N pi + phi M phi. A spherical shell at rest at radius r sees
beta = 2 b N b / b.b ; compared with the conformal value 2 pi (R^2-r^2)/(2R) and with the
Rindler bound 2 pi (R - r).
usage: n  m  dps  NT  s  [l]      e.g.  12 1.0 60 60 1.5"""
import sys
from mpmath import mp, mpf, matrix, sqrt, pi, log, eigsy, exp
mp.dps = int(sys.argv[3]); n = int(sys.argv[1]); m = mpf(sys.argv[2]); NT = int(sys.argv[4]); s = mpf(sys.argv[5]); ell = int(sys.argv[6]) if len(sys.argv) > 6 else 0
Km = matrix(NT, NT)
for j in range(1, NT+1):
    i = j-1
    Km[i, i] += m*m + mpf(ell*(ell+1))/mpf(j)**2 + (mpf(j)+mpf(1)/2)**2/mpf(j)**2
    if j > 1: Km[i, i] += (mpf(j)-mpf(1)/2)**2/mpf(j)**2
    if j < NT:
        Km[i, i+1] = Km[i+1, i] = -(mpf(j)+mpf(1)/2)**2/(mpf(j)*(j+1))
ek, Ok = eigsy(Km)
def fun(f):
    D = matrix(NT, NT)
    for i in range(NT): D[i, i] = f(ek[i])
    return Ok*D*Ok.T
Xf = fun(lambda e: 1/(2*sqrt(e))); Pf = fun(lambda e: sqrt(e)/2)
X = Xf[0:n, 0:n]; P = Pf[0:n, 0:n]
ex, Ox = eigsy(X)
def dg(v): 
    D = matrix(n, n)
    for i in range(n): D[i, i] = v[i]
    return D
Xh = Ox*dg([sqrt(e) for e in ex])*Ox.T
e2, O = eigsy(Xh*P*Xh)
nu = [sqrt(e) for e in e2]
assert min(nu) > mpf(1)/2, 'increase precision or check the volume'
print('min nu-1/2 =', mp.nstr(min(nu)-mpf(1)/2, 5))
g = [log((v+mpf(1)/2)/(v-mpf(1)/2))/(2*v) for v in nu]
N = Xh*O*dg(g)*O.T*Xh
R = mpf(n) + mpf(1)/2
print('# r/R  beta/(2 pi R)  conformal  rindler   (m R = %s, s = %s)' % (mp.nstr(m*R, 4), mp.nstr(s, 3)))
for r0 in range(int(3*s)+1, n-int(3*s)+1, max(1, n//14)):
    b = matrix([exp(-(mpf(j)-r0)**2/(2*s*s)) for j in range(1, n+1)])
    bb = sum(b[i]**2 for i in range(n)); bNb = (b.T*N*b)[0]
    r = mpf(r0)
    print(mp.nstr(r/R, 3), mp.nstr(2*bNb/bb/(2*pi*R), 5), mp.nstr((R*R-r*r)/(2*R*R), 5), mp.nstr((R-r)/R, 5))
