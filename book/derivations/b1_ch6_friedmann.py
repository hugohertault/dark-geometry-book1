# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.6: modular energy of a causal diamond in a spatially flat Friedmann universe
# ds^2 = a(eta)^2 (-d eta^2 + dr^2 + r^2 dOmega^2). Diamond: tips at eta0 -/+ Rc on r=0, edge r=Rc at eta=eta0.
import sympy as sp
eta,r,th,ph,eta0,Rc=sp.symbols('eta r theta phi eta0 R_c',real=True)
a=sp.Function('a')(eta)
g=a**2*sp.diag(-1,1,r**2,r**2*sp.sin(th)**2); X=[eta,r,th,ph]
s=eta-eta0
zeta=[(Rc**2-s**2-r**2)/(2*Rc), -s*r/Rc, 0, 0]          # conformal Killing vector, unit surface gravity
Lie=sp.zeros(4,4)
for i in range(4):
    for j in range(4):
        Lie[i,j]=sum(zeta[c]*sp.diff(g[i,j],X[c])+g[c,j]*sp.diff(zeta[c],X[i])+g[i,c]*sp.diff(zeta[c],X[j]) for c in range(4))
alpha=sp.simplify(Lie[2,2]/(2*g[2,2]))
print('(a) zeta is a conformal Killing vector of FLRW:',sp.simplify(Lie-2*alpha*g)==sp.zeros(4,4))
print('    conformal factor alpha =',sp.factor(alpha))
print('    zeta null on the diamond boundary r = Rc -/+ s:',sp.simplify((-zeta[0]**2+zeta[1]**2).subs(r,Rc-s))==0)
# (b) modular energy on the comoving (clock) slice eta=eta0, uniform density rho:
#     K = 2 pi Int zeta^a T_ab u^b dV,  u = (1/a) d_eta, T_ab u^b = -rho u_a  -> zeta^a T_ab u^b = zeta^eta a rho (sign: energy)
rho=sp.symbols('rho',positive=True); A0=sp.symbols('a0',positive=True)
integrand=zeta[0].subs(eta,eta0)*A0*rho*A0**3*4*sp.pi*r**2
K=2*sp.pi*sp.integrate(integrand,(r,0,Rc))
ell=A0*Rc; V=sp.Rational(4,3)*sp.pi*ell**3
print('(b) K_clock - (2 pi/5) rho V ell =',sp.simplify(K-2*sp.pi*rho*V*ell/5),' (flat formula is exact on the clock slice)')
# (c) the current J^a = T^{ab} zeta_b is conserved only for traceless T:  div J = alpha * T
#     -> for vacuum energy and dust the flux depends on the slice.
# (d) de Sitter in flat slicing, a = -L/eta: clock slice vs maximal (static) slice
L,x,G=sp.symbols('L x G',positive=True)
K_clock=sp.pi*L**2/G*x**4/5                                   # (8 pi^2/15) rho_L ell^4, rho_L = 3/(8 pi G L^2), ell = x L
gx=x**2/3-sp.sqrt(1-x**2)*(sp.asin(x)-x*sp.sqrt(1-x**2))/(2*x)
K_max=3*sp.pi*L**2/G*gx
print('(d) K_max - K_clock =',sp.series(sp.simplify((K_max-K_clock)*G/(sp.pi*L**2)),x,0,10),' in units pi L^2/G')
print('    at the horizon x=1: K_clock = pi L^2/(5G), K_max = pi L^2/G')
I_flat=sp.simplify(sp.diff(K_clock,x)/sp.diff(sp.pi*L**2*x**2/G,x)); print('    I(x), flat slicing =',I_flat,'  -> 2/5 at the horizon')
# (e) the diamond in flat slicing exists only for Rc < |eta0|, i.e. x = ell/L < 1 in de Sitter
# (f) Hubble diamond, ell = 1/H, with Friedmann H^2 = 8 pi G rho/3 and the weights (trace identity): I = (1-3w)/10
w=sp.symbols('w'); H=sp.symbols('H',positive=True)
I_H=sp.simplify(8*sp.pi*G*(1/H**2)*(rho*(1-3*w))/(2*15)).subs(rho,3*H**2/(8*sp.pi*G))
print('(f) Hubble diamond on clock slices: I =',sp.simplify(I_H))
# (g) constant w: particle horizon d_p H = 2/(1+3w) (w>-1/3), event horizon d_E H = -2/(1+3w) (w<-1/3)
tt,t0,ww=sp.symbols('t t0 w',positive=True)
for wv in [sp.Rational(1,3),0,sp.Rational(-2,3),sp.Rational(-9,10)]:
    n=sp.Rational(2,3)/(1+wv); aa=tt**n; Hh=n/t0
    if wv>sp.Rational(-1,3): d=t0**n*sp.integrate(1/aa,(tt,0,t0)); lab='particle'
    else: d=t0**n*sp.integrate(1/aa,(tt,t0,sp.oo)); lab='event'
    print('(g) w=%s: %s horizon x H = %s'%(wv,lab,sp.simplify(d*Hh)))
