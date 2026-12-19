# (c) Hugo Hertault 2026, MIT License
# Book 1: can the scalaron create the dust of the clock?  Robustness of the coincidence rho_dm/s ~ 3 (M/M_P)^4 T_rh.
import sympy as sp, numpy as np, math
from scipy.integrate import solve_ivp
# ---------- (1) conservation in FRW for f(R) + clock + matter (M_P = 1)
# field equations: F G_mn + ... = T_mn + eps u_m u_n - V g_mn ; the f(R) side is identically conserved
# (generalised Bianchi identity), matter is conserved, hence  d(eps a^3)/dt = -a^3 dV/dt : check with the
# explicit FRW equations of R + R^2/(6M^2).
t=sp.symbols('t'); M=sp.symbols('M',positive=True)
a=sp.Function('a')(t); H=sp.diff(a,t)/a; R=6*(sp.diff(H,t)+2*H**2)
F=1+R/(3*M**2); f=R+R**2/(6*M**2)
rho_eff=3*F*H**2-(F*R-f)/2+3*H*sp.diff(F,t)                 # = rho_total (00 equation)
p_eff=-2*F*sp.diff(H,t)-3*F*H**2+(F*R-f)/2-sp.diff(F,t,2)-2*H*sp.diff(F,t)   # = p_total (ii equation)
print('(1) d(rho_eff)/dt + 3H(rho_eff+p_eff) =',sp.simplify(sp.diff(rho_eff,t)+3*H*(rho_eff+p_eff)),
      ' -> total source conserved identically; with conserved matter the clock obeys  (eps a^3)\' = -a^3 V\'')
# ---------- (2) scale-free potential V = alpha/t^2 from the end of inflation: matter-like era then radiation
def abundance(te,trh,tend_factor=1e6):
    # eps a^3 = int a^3 * 2 alpha / t^3 dt ; a ~ t^(2/3) until trh, t^(1/2) after ; returns eps/(alpha*rho) at late time * (t/trh)^(-1/2)
    a=lambda u:(u/trh)**(2/3) if u<trh else (u/trh)**0.5
    from scipy.integrate import quad
    tl=trh*tend_factor
    # Evaluate in log(t/t_rh), keeping a and the original piecewise powers.
    Ih=quad(lambda y:2.,math.log(te/trh),0.)[0]
    Ir=quad(lambda y:2.*math.exp(-y/2),0.,math.log(tend_factor))[0]
    assert abs(Ih+Ir-2*math.log(trh/te)-4*(1-tend_factor**(-0.5)))<1e-10
    I=(Ih+Ir)/trh**2
    eps=I/a(tl)**3; rho=3/(4*tl**2)
    return eps/rho/ (a(tl))          # eps/rho_rad grows as a: coefficient c in eps/rho = c*alpha*(a/a_rh)
MP=2.435e18
for Trh,lab in [(3.1e9,'Higgs minimally coupled'),(1.4e7,'Higgs conformally coupled')]:
    Hrh=math.pi*math.sqrt(106.75/90)*Trh**2/MP; Hinf=0.5*1.3e-5*MP
    te,trh=2/(3*Hinf),1/(2*Hrh)
    c=abundance(te,trh)
    # eps/rho_rad = c alpha T_rh/T (g* constant) -> eps/s = (3/4) c alpha T_rh
    alpha=0.437/(0.75*c*Trh*1e9)
    print(f'(2) T_rh={Trh:.1e} GeV ({lab}): ln(t_rh/t_e)={math.log(trh/te):.1f}  c={c:.1f}  (3/4)c={0.75*c:.1f}  alpha needed={alpha:.1e}   (M/M_P)^4={(1.3e-5)**4:.1e}  3(M/M_P)^4 T_rh={3*(1.3e-5)**4*Trh*1e9:.3f} eV')
