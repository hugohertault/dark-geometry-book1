# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.13 checks: R^2 inflation numbers, reheating, dilution of the dust, history of the trace ratio.
import sympy as sp, numpy as np, math
from scipy.integrate import quad
from scipy.optimize import brentq
# (1) trace equation of f(R) = R + R^2/(6 M^2):  f'R - 2f + 3 box f' = kappa T
R,M,boxR=sp.symbols('R M boxR'); f=R+R**2/(6*M**2)
tr=sp.simplify(sp.diff(f,R)*R-2*f+3*boxR*sp.diff(f,R,2))
print('trace equation LHS:',tr,'  -> box R = M^2 (R + kappa T)')
# (2) slow roll, Einstein frame, M_P = 1
al=math.sqrt(2/3)
V=lambda p:(1-math.exp(-al*p))**2
dV=lambda p:2*al*math.exp(-al*p)*(1-math.exp(-al*p))
d2V=lambda p:2*al**2*math.exp(-al*p)*(2*math.exp(-al*p)-1)
eps=lambda p:0.5*(dV(p)/V(p))**2; eta=lambda p:d2V(p)/V(p)
pend=brentq(lambda p:eps(p)-1,0.1,5)
Nof=lambda p:quad(lambda q:V(q)/dV(q),pend,p)[0]
As=2.1e-9
for N in (50,55,60):
    p=brentq(lambda q:Nof(q)-N,pend,12)
    ns=1-6*eps(p)+2*eta(p); r=16*eps(p)
    # A_s = V/(24 pi^2 eps), V = (3/4) M^2 (1-e^{-al p})^2
    Msc=math.sqrt(As*24*math.pi**2*eps(p)/(0.75*V(p)))
    print(f'N={N}: n_s={ns:.4f} (1-2/N={1-2/N:.4f})  r={r:.4f} (12/N^2={12/N**2:.4f})  M={Msc:.2e} M_P')
# (3) reheating through 4 Higgs scalars
MP=2.435e18; Mg=1.3e-5*MP
Gam=4*Mg**3/(192*math.pi*MP**2); g=106.75
Trh=(90/(math.pi**2*g))**0.25*math.sqrt(Gam*MP)
print(f'M={Mg:.2e} GeV  Gamma={Gam:.2e} GeV  T_rh={Trh:.2e} GeV')
# (4) dust: dilution and required abundance
print('dilution of pre-existing dust over 60 e-folds: e^-180 =',f'{math.exp(-180):.1e}', ' velocity e^-60 =',f'{math.exp(-60):.1e}')
rho_dm_over_s=0.12*1.0537e-5/2891.2   # GeV
print(f'rho_dm/s = {rho_dm_over_s*1e9:.3f} eV')
for T in (Trh,1.0,1e-3):
    print(f'  eps/rho_rad at T={T:.1e} GeV : {(4/3)*rho_dm_over_s/T:.1e}')
# (5) trace ratio of the Hubble diamond, I = (1-3w)/10
for name,w in [('inflation',-1),('scalaron oscillations',0),('radiation',sp.Rational(1,3)),('matter',0),('de Sitter future',-1)]:
    print(f'  I({name}) = {sp.Rational(1,10)*(1-3*w)}')
