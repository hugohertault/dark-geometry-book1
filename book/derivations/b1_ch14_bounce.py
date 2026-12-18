# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.14 checks (units 8 pi G = 1 unless stated).
import sympy as sp, math
t,em,w=sp.symbols('t epsilon_m w',positive=True)
# (1) limiting-curvature Friedmann equation 3H^2 = eps(1-eps/eps_m), general w
a=(1+sp.Rational(3,4)*(1+w)**2*em*t**2)**(1/(3*(1+w)))
H=sp.diff(a,t)/a; eps=em*a**(-3*(1+w))
print('3H^2 - eps(1-eps/eps_m) =',sp.simplify(3*H**2-eps*(1-eps/em)))
# (2) dust: volume v = v_min a^3 = v_min + (3/4) M t^2 with M = eps_m v_min  (same as quantum parabola of ch.10)
vmin,M=sp.symbols('v_min M',positive=True)
v=vmin*a.subs(w,0)**3
print('v(t) =',sp.expand(v.subs(em,M/vmin)))
# (3) maximum of H^2 and where
e=sp.symbols('e',positive=True); H2=e*(1-e/em)/3
es=sp.solve(sp.diff(H2,e),e)[0]; print('H^2 max at eps =',es,' value',sp.simplify(H2.subs(e,es)))
# R = 6(Hdot + 2H^2) for dust solution: bounded?
aa=a.subs(w,0); Hh=sp.diff(aa,t)/aa; R=sp.simplify(6*(sp.diff(Hh,t)+2*Hh**2))
print('R(t=0) =',sp.simplify(R.subs(t,0)),'  Hdot(0) =',sp.simplify(sp.diff(Hh,t).subs(t,0)))
# effective NEC: rho_eff + p_eff = -2 Hdot  (<0 at the bounce)
# (4) minimal horizon entropy S = pi/(G H^2), H^2max = (8 pi G/3) eps_m/4 -> S_min = (3/2) rho_Pl/eps_m
for name,x in [('eps_m = rho_Pl',1.0),('LQC rho_c = 0.41 rho_Pl',0.41),('eps_m = 1e-12 rho_Pl (GUT-like)',1e-12)]:
    print(f'S_min [{name}] = {1.5/x:.3g}')
# (5) Raychaudhuri focusing time of the clock congruence: theta' <= -theta^2/3 -> t <= 3/|theta0|
# (6) clock time from horizon to r=0 in Schwarzschild (PG): tau = (2/3) r_s / c
G,c,Msun=6.6743e-11,2.99792458e8,1.98847e30
for m in (10,4.3e6):
    rs=2*G*m*Msun/c**2; print(f'M={m:g} Msun: clock time horizon->centre = {2*rs/(3*c):.3g} s')
