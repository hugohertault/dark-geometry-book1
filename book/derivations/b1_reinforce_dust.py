# (c) Hugo Hertault 2026, MIT License
# Book 1, reinforcement of ch.7 and ch.13.
# (A) isocurvature of dust created by the potential V(phi), separate-universe calculation
# (B) exact criterion for d I_clock/dt >= 0 and its consequences for dust creation
# Units 8 pi G = 1.
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp, quad

# ---------- (A1) analytic, sudden drop at clock time ts in a radiation patch with time shift d
t,ts,d,DV=sp.symbols('t t_s delta DeltaV',positive=True)
eps=DV*((ts-d)/(t-d))**sp.Rational(3,2)          # eps a^3 conserved after creation, a ~ (t-d)^(1/2)
rho=3/(4*(t-d)**2)
S=sp.series(sp.log(eps)-sp.Rational(3,4)*sp.log(rho),d,0,2).removeO().coeff(d,1)
print('(A1) S/delta =',sp.simplify(S),'  = -3 H_s  with H_s = 1/(2 t_s)')

# ---------- (A2) numerical, smooth drop of width s
def patch(delta,ts=1.0,s=0.05,DV=1e-6,tend=400.0):
    Vp=lambda t:-DV/(2*s)*4*np.exp(-2*abs((t-ts)/s))/(1+np.exp(-2*abs((t-ts)/s)))**2          # dV/dt, V = DV (1 - tanh((t-ts)/s))/2
    H=lambda t:1/(2*(t-delta))
    f=lambda t,y:[-3*H(t)*y[0]-Vp(t)]
    sol=solve_ivp(f,[0.2,tend],[0.0],rtol=1e-11,atol=1e-30,max_step=0.01 if tend<5 else np.inf,dense_output=True,method='LSODA')
    return sol.y[0,-1],3/(4*(tend-delta)**2)
dl=1e-3
e1,r1=patch(+dl); e0,r0=patch(-dl)
Snum=(np.log(e1/e0)-0.75*np.log(r1/r0))/(2*dl)
print(f'(A2) smooth drop: S/delta numerical = {Snum:.4f} ; analytic -3H_s = {-1.5:.4f}')

# ---------- (A3) gradual creation, V = c/t^2 switched on at t_i (radiation era)
def Sgrad(ti,tend=1e6,dl=1e-4):
    out=[]
    for dd in (+dl,-dl):
        I=quad(lambda u:(u-dd)**1.5*2/u**3,ti,tend,limit=400)[0]
        out.append((np.log(I/(tend-dd)**1.5),np.log(3/(4*(tend-dd)**2))))
    return ((out[0][0]-out[1][0])-0.75*(out[0][1]-out[1][1]))/(2*dl)
print(f'(A3) V=c/t^2 from t_i=1: S/delta = {Sgrad(1.0):.4f} ; analytic -H_i = -1/(2 t_i) = -0.5')

# ---------- (A4) numbers: S/zeta = -3 H_s/H_inf with delta = zeta/H_inf
MP=2.435e18; Hinf=0.5*1.3e-5*MP
for T,g in [(3e9,106.75),(1e2,100),(1.0,75),(1e-3,10.75)]:
    Hs=np.pi*np.sqrt(g/90)*T**2/MP
    print(f'     T_s={T:8.1e} GeV  H_s={Hs:.1e} GeV   |S/zeta| = {3*Hs/Hinf:.1e}')

# ---------- (B1) exact derivative of x = (eps+4V)/rho_tot with exchange eps' + 3H eps = -V'
tt=sp.symbols('t'); e=sp.Function('e')(tt); V=sp.Function('V')(tt); r=sp.Function('r')(tt)
H,w=sp.symbols('H w')
x=(e+4*V)/r
dx=sp.diff(x,tt).subs({sp.diff(e,tt):-3*H*e-sp.diff(V,tt),sp.diff(r,tt):-3*H*(1+w)*r})
print('(B1) dx/dt - (3/rho)[V\' + H(w eps + 4(1+w)V)] =',sp.simplify(dx-3/r*(sp.diff(V,tt)+H*(w*e+4*(1+w)*V))))
# (B2) V = alpha/t^2 (M_P=1): kappa = -dlnV/dlna = 2/(H t): radiation 4, matter 3; bound kappa <= 4(1+w)
for name,ww in [('radiation',sp.Rational(1,3)),('matter',0)]:
    Ht=sp.Rational(2,3)/(1+ww); print(f'(B2) {name}: kappa = {2/Ht}, allowed if <= {4*(1+ww)} (+ w eps/V)')
# (B3) abundance from V = alpha/t^2 switched on at T_i in the radiation era: eps/rho_r = 4 f (T_i/T - 1), f = V/rho_r = 4 alpha/3
print('(B3) required f*T_i = 0.58 eV/4 = %.3f eV ; for T_i = 3e9 GeV: f = %.1e'%(0.58/4,0.58/4/3e18))
