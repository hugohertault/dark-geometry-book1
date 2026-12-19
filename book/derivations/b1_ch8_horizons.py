# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.8: horizons and the clock
import sympy as sp, math
T,r,th,ph,G,M,L=sp.symbols('T r theta phi G M L',positive=True)
def ricci(g,X):
    gi=g.inv(); n=4
    Gam=[[[sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(n))/2 for c in range(n)] for b in range(n)] for a in range(n)]
    Ric=sp.zeros(n,n)
    for b in range(n):
        for c in range(n):
            Ric[b,c]=sp.simplify(sum(sp.diff(Gam[a][b][c],X[a])-sp.diff(Gam[a][b][a],X[c])+sum(Gam[a][a][d]*Gam[d][b][c]-Gam[a][c][d]*Gam[d][b][a] for d in range(n)) for a in range(n)))
    return Ric
X=[T,r,th,ph]
for name,v2,lam in [('Schwarzschild',2*G*M/r,0),('de Sitter',r**2/L**2,3/L**2),('Schwarzschild-de Sitter',2*G*M/r+r**2/L**2,3/L**2)]:
    v=-sp.sqrt(v2) if name=="de Sitter" else sp.sqrt(v2)
    g=sp.Matrix([[-1+v2,v,0,0],[v,1,0,0],[0,0,r**2,0],[0,0,0,r**2*sp.sin(th)**2]])   # ds^2 = -dT^2 + (dr + v dT)^2 + r^2 dOmega^2
    gi=g.inv()
    Ric=ricci(g,X)
    print('%-24s g^TT = %s ; R_ab - Lambda g_ab = 0: %s'%(name,sp.simplify(gi[0,0]),sp.simplify(Ric-lam*g)==sp.zeros(4,4)))
    # clock phi = T: u^mu = -g^{mu nu} d_nu T ; geodesic: u^a nabla_a u_b = 0 follows from u_b = -d_b phi with unit norm
    u=[-gi[m,0] for m in range(4)]; print('   u^mu =',[sp.simplify(c) for c in u[:2]],' (radial coordinate velocity -v; spatial slices T=const are flat)')
# Cai-Kim: Clausius at the apparent horizon r_A = 1/H  ->  Hdot = -4 pi G (rho+p); with continuity -> H^2 = 8 pi G rho/3 + const
t=sp.symbols('t'); H=sp.Function('H')(t); rho=sp.Function('rho')(t); p=sp.Function('p')(t)
rA=1/H; dE=4*sp.pi*rA**3*H*(rho+p); TdS=(1/(2*sp.pi*rA))*sp.diff(sp.pi*rA**2/G,t)
sol=sp.solve(sp.Eq(dE,TdS),sp.diff(H,t))[0]; print('Clausius at the Hubble horizon: Hdot =',sol)
expr=sp.diff(H**2-8*sp.pi*G*rho/3,t).subs(sp.diff(H,t),sol).subs(sp.diff(rho,t),-3*H*(rho+p))
print('d/dt (H^2 - 8 pi G rho/3) =',sp.simplify(expr),' -> integration constant Lambda/3')
# the number
N=1.5*3**256; print('3/2 * 3^256 = %.4e'%N)
G_,c,hb,Mpc=6.67430e-11,2.99792458e8,1.054571817e-34,3.0856775814e22; lP2=hb*G_/c**3
for h in [0.674,0.70,0.73]:
    RH=c/(100e3*h/Mpc); print('  h=%.3f: S(Hubble sphere) = %.3e ; ratio N/S = %.2f'%(h,math.pi*RH**2/lP2,N/(math.pi*RH**2/lP2)))
# Page time
print('half-entropy time / evaporation time (constant emission coefficient) =',1-2**-1.5)
