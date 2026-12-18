# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.6: weighted vacuum energy of a causal diamond in exact de Sitter space (D=4), maximal slice;
# ratio of variations when the edge is displaced, and the Smarr relation
# Conformal Killing vector of a dS diamond (Jacobson-Visser 2019), static coordinates
#   ds^2 = -f dt^2 + dr^2/f + r^2 dOmega^2, f = 1 - r^2/L^2, edge at r=R on t=0.
import sympy as sp
t,r,th,ph,L,R,kap=sp.symbols('t r theta phi L R kappa',positive=True)
f=1-r**2/L**2
g=sp.diag(-f,1/f,r**2,r**2*sp.sin(th)**2); X=[t,r,th,ph]
sR=sp.sqrt(1-R**2/L**2); sr=sp.sqrt(f)
zeta=[L**2*kap/R*(1-sR/sr*sp.cosh(t/L)), -L**2*kap/R*(r/L)*sR*sr*sp.sinh(t/L),0,0]
# (a) conformal Killing equation  L_zeta g = 2 alpha g
Lie=sp.zeros(4,4)
for a in range(4):
    for b in range(4):
        Lie[a,b]=sum(zeta[c]*sp.diff(g[a,b],X[c])+g[c,b]*sp.diff(zeta[c],X[a])+g[a,c]*sp.diff(zeta[c],X[b]) for c in range(4))
alpha=sp.simplify(Lie[2,2]/(2*g[2,2]))
print('conformal Killing eq. satisfied:',sp.simplify(Lie-2*alpha*g)==sp.zeros(4,4))
norm0=sp.simplify(sp.sqrt(f)*zeta[0].subs(t,0))
print('|zeta| on t=0:',norm0,';  vanishes at r=R:',sp.simplify(norm0.subs(r,R))==0)
# (b) modular energy of a uniform density rho: K = (2 pi/kappa) rho Int |zeta| dV
x,y=sp.symbols('x y',positive=True)
gx=x**2/3-sp.sqrt(1-x**2)*(sp.asin(x)-x*sp.sqrt(1-x**2))/(2*x)       # K = 8 pi^2 rho L^4 g(x), x=R/L
num=sp.Integral((sp.sqrt(1-y**2)-sp.sqrt(1-sp.Rational(1,4)))/sp.Rational(1,2)*y**2/sp.sqrt(1-y**2),(y,0,sp.Rational(1,2))).evalf()
print('closed form vs numerical integral at x=1/2: %.12f %.12f'%(gx.subs(x,sp.Rational(1,2)).evalf(),num))
print('small-x expansion of g:',sp.series(gx,x,0,8))
# (c) ratio of the variations of K_Lambda and of A/4G when the edge is displaced, rho_Lambda = 3/(8 pi G L^2):
#     I_edge(x) = 3 g'(x)/(2x)
Ix=sp.simplify(3*sp.diff(gx,x)/(2*x))
print('I(x) series:',sp.series(Ix,x,0,6))
for xv in [0.1,0.3,0.5,0.7,0.8,0.9,0.95,0.99]:
    print('  x=%.2f  I_edge=%.4f  I_flat=%.4f'%(xv,Ix.subs(x,xv).evalf(),0.4*xv**2))
xs=sp.nsolve(Ix-1,x,0.9); print('I=1 at x = R/L =',xs)
print('limit of I(x)*sqrt(1-x^2) at x->1:',sp.limit(Ix*sp.sqrt(1-x**2),x,1))
# I_edge(x) is monotonic
print('dI/dx at root:',sp.diff(Ix,x).subs(x,xs).evalf())
# (d) Smarr formula of Jacobson-Visser (d=4): 2 kappa A - 3 kappa k V = 2 V_zeta Lambda, with V_zeta = 4 pi kappa L^4 g(x)
h=sp.asin(x)-x*sp.sqrt(1-x**2)
A_=4*sp.pi*L**2*x**2; V_=2*sp.pi*L**3*h; k_=2*sp.sqrt(1-x**2)/(L*x); Vz=4*sp.pi*kap*L**4*gx
print('Smarr identity holds:',sp.simplify(2*kap*A_-3*kap*k_*V_-2*Vz*3/L**2)==0)
# hence K_Lambda = A/4G - 3 k V/(8G)
Gn,I_=sp.symbols('G I',positive=True)
K_L=2*sp.pi*(3/(8*sp.pi*Gn*L**2))*Vz/kap
print('K_Lambda - (A/4G - 3kV/8G) =',sp.simplify(K_L-(A_/(4*Gn)-3*k_*V_/(8*Gn))))
print('K_Lambda at x=1:',sp.simplify(K_L.subs(x,1)),' (= pi L^2/G = Gibbons-Hawking entropy)')
# (e) monotonicity of I(x) on (0,1)
import numpy as np
fI=sp.lambdify(x,Ix,'numpy'); xv=np.linspace(1e-3,0.999,20000); iv=fI(xv)
print('I(x) strictly increasing on (0,1):',bool(np.all(np.diff(iv)>0)),' range: %.2e .. %.1f'%(iv[0],iv[-1]))
kV=sp.lambdify(x,(k_*V_).subs(L,1),'numpy')(xv); print('max of kV at x = %.4f'%xv[np.argmax(kV)])
print('I_edge = 1 at (R/L)^2 = %.4f'%(float(sp.re(xs))**2))
