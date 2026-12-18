# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.6: the trace identity for comoving causal diamonds.
#   (a) flat slices, D dimensions: I = dK/dS_BH = 8 pi G l^2 (-T)/((D-2)(D^2-1)) = R l^2/(2(D^2-1))
#   (b) Hubble radius, D=4: I = (1-3w)/10 = (1-q)/5 = 2/5 + Hdot/(5H^2)
#   (c) curved slices, D=4: I = (R a^2/6) g_k(chi0)
#   (d) de Sitter space: closed slicing, Smarr ratio, displaced edge; table of Section 6.3
import sympy as sp

G, rho, p, a, ell, D = sp.symbols('G rho p a ell D', positive=True)

# (a) ---------------------------------------------------------------------------
# unit-ball volume Omega_{D-1}/(D-1) is kept symbolic: it cancels in the ratio
c = sp.symbols('c', positive=True)                 # V = c l^(D-1), A = (D-1) c l^(D-2)
V = c*ell**(D-1); A = (D-1)*c*ell**(D-2)
K = 2*sp.pi*rho*V*ell/(D+1)                        # uniform density, <r^2> = (D-1) l^2/(D+1)
# flow of a comoving ball: dl/dlna = l, drho/dlna = -(D-1)(rho+p)
dK = sp.diff(K, ell)*ell + sp.diff(K, rho)*(-(D-1)*(rho+p))
dS = sp.diff(A/(4*G), ell)*ell
I_flow = sp.simplify(dK/dS)
minusT = rho - (D-1)*p
I_thm = 8*sp.pi*G*ell**2*minusT/((D-2)*(D**2-1))
print('(a) dK/dS_BH - 8 pi G l^2 (-T)/((D-2)(D^2-1)) =', sp.simplify(I_flow - I_thm))
Ricci = 16*sp.pi*G*minusT/(D-2)                    # trace of Einstein's equations
print('    equals R l^2/(2(D^2-1)):', sp.simplify(I_thm - Ricci*ell**2/(2*(D**2-1))) == 0)

# (b) ---------------------------------------------------------------------------
w, H = sp.symbols('w H', positive=True)
I4 = I_thm.subs(D, 4).subs(p, w*rho).subs(rho, 3*H**2/(8*sp.pi*G)).subs(ell, 1/H)
print('(b) Hubble radius, D=4: I =', sp.simplify(I4), ' [(1-3w)/10]')
q = (1+3*w)/2
print('    (1-q)/5 - I =', sp.simplify((1-q)/5 - I4), ';  2/5 + Hdot/(5H^2) - I =',
      sp.simplify(sp.Rational(2, 5) - sp.Rational(3, 2)*(1+w)/5 - I4))

# (c) ---------------------------------------------------------------------------
chi, chi0 = sp.symbols('chi chi0', positive=True)
def g_k(k):
    s, cfun = (sp.sin, sp.cos) if k == 1 else (sp.sinh, sp.cosh)
    sgn = 1 if k == 1 else -1
    # |zeta| = a (c(chi) - c(chi0))/s(chi0) up to the sign of k; K = 2 pi rho a^4 * 4 pi W
    W = sp.integrate(sgn*(cfun(chi)-cfun(chi0))*s(chi)**2, (chi, 0, chi0))/s(chi0)
    return sp.simplify(3*W/s(chi0)**2)
gp = g_k(1); gm = g_k(-1)
J = chi0/2 - sp.sin(2*chi0)/4
print('(c) g_{+1} - [1 - 3 cot J/sin^2] =', sp.simplify(gp - (1 - 3*sp.cot(chi0)*J/sp.sin(chi0)**2)))
print('    g_{+1} =', sp.series(gp, chi0, 0, 6), '\n    g_{-1} =', sp.series(gm, chi0, 0, 6))

# (d) ---------------------------------------------------------------------------
x = sp.symbols('x', positive=True)
I_closed = 2*gp                                    # R a^2/6 = 2 at the moment of time symmetry
gx = x**2/3 - sp.sqrt(1-x**2)*(sp.asin(x) - x*sp.sqrt(1-x**2))/(2*x)   # K_Lambda = (3 pi L^2/G) g(x)
I_edge = sp.simplify(3*sp.diff(gx, x)/(2*x))
I_smarr = 3*gx/x**2                                # 2 K_Lambda/((D-2) S_BH), S_BH = pi L^2 x^2/G
print('(d) closed slicing: I -> %s on the horizon; I = 1 at l/L = %.4f'
      % (sp.limit(I_closed, chi0, sp.pi/2), sp.sin(sp.nsolve(I_closed - 1, chi0, 1.2))))
print('    displaced edge: I = 1 at l/L = %.4f' % sp.re(sp.nsolve(I_edge - 1, x, 0.9)))
print('    Smarr ratio:', sp.series(I_smarr, x, 0, 5), ' [R l^2/60 = x^2/5];  on the horizon:',
      sp.limit(I_smarr, x, 1))
print('    l/L     flat   closed    edge   Smarr')
for xv in [0.1, 0.3, 0.5, 0.7, 0.8, 0.9, 0.99]:
    print('    %.2f  %.4f  %.4f  %.4f  %.4f' % (xv, 0.4*xv**2, I_closed.subs(chi0, sp.asin(xv)).evalf(),
          I_edge.subs(x, xv).evalf(), I_smarr.subs(x, xv).evalf()))
