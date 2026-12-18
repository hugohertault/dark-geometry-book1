# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.5: checks for "Gravity as Thermodynamics"
import sympy as sp
# (a) Raychaudhuri near equilibrium: theta' = -R_kk  => theta = -lam R_kk ; Clausius => T_kk = (eta/2pi) R_kk
lam,Rkk,Tkk,kap,eta,G=sp.symbols('lambda R_kk T_kk kappa eta G',positive=True)
dQ=-kap*lam*Tkk                 # integrand of heat flux (per d lam dA)
dS=eta*(-lam*Rkk)               # integrand of eta*delta A
sol=sp.solve(sp.Eq(dQ,kap/(2*sp.pi)*dS),Tkk)[0]
print('Clausius: T_kk =',sol,' ; with eta=1/4G: R_kk =',sp.simplify(Rkk*Tkk/sol.subs(eta,1/(4*G))),'= 8 pi G T_kk')
# (b) small geodesic ball in n = d-1 space dimensions, scalar curvature Rs:
#     V = V0 (1 - Rs l^2/(6(n+2))),  A = A0 (1 - Rs l^2/(6n)).  Area change at fixed volume:
n,l,Rs,dl=sp.symbols('n ell R_s dl')
V=l**n*(1-Rs*l**2/(6*(n+2))); A=l**(n-1)*(1-Rs*l**2/(6*n))     # up to the constant Omega factors (V0 = Omega l^n/n, A0 = Omega l^(n-1))
# choose l' = l(1+x) so that V(l') = l^n at first order in Rs
x=Rs*l**2/(6*n*(n+2))
dA=sp.series(A.subs(l,l*(1+x)),Rs,0,2).removeO()-l**(n-1)
dA=sp.simplify(dA/l**(n-1))
print('delta A / A0 at fixed V =',sp.factor(dA),' expected -Rs l^2/(2n(n+2))')
assert sp.simplify(dA+Rs*l**2/(2*n*(n+2)))==0
d=sp.symbols('d'); G00,T00=sp.symbols('G_00 T_00')
dA_J=-(l**d/(d**2-1))*G00                                   # Jacobson's formula / Omega
print('matches -l^d G00/(d^2-1) with Rs = 2 G00:',sp.simplify((dA*l**(n-1)).subs({Rs:2*G00,n:d-1})-dA_J)==0)
dK=2*sp.pi*l**d*T00/(d**2-1)
print('equilibrium eta dA + dK = 0 ->',sp.solve(sp.Eq(eta*dA_J+dK,0),G00)[0].subs(eta,1/(4*G)),' (= 8 pi G T_00)')
# (c) vacuum energy carries no heat: T_ab = -rho g_ab => T_kk = 0 for null k (trivial); dust: T_kk = eps (u.k)^2
# (d) dilation of a ball: delta A - k delta V = 0 with k=(d-2)/l
Om,s=sp.symbols('Omega s')
Ab=Om*(l*sp.exp(s))**(d-2); Vb=Om*(l*sp.exp(s))**(d-1)/(d-1)
print('dilation: dA - k dV =',sp.simplify((sp.diff(Ab,s)-(d-2)/l*sp.diff(Vb,s)).subs(s,0)))
