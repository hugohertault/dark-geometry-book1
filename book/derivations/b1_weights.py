# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.1: conformal weights under a constant rescaling g -> e^{2w} g in D dimensions
import sympy as sp
D,w,W=sp.symbols('D w W')  # W: equation of state
length=1; area=D-2; vol=D-1
rho=-(D-1)*(1+W)                 # adiabatic fluid
E=rho+vol
K=rho+vol+length                 # modular Hamiltonian ~ rho V l
SBek=E+length                    # 2 pi E R
SBH=area
print('weight K       =',sp.simplify(K))
for name,val in [('vacuum',-1),('dust',0),('radiation',1/(D-1))]:
    print(f'  {name:9s} K weight =',sp.simplify(K.subs(W,val)))
print('S_Bek weight   =',sp.simplify(SBek),' (= K weight:',sp.simplify(SBek-K)==0,')')
ratio=sp.simplify(area-SBek)
print('weight of S_ent/S_Bek (area-law S_ent) =',ratio,' ; D=4:',sp.expand(ratio.subs(D,4)))
print('e^{D sigma} has weight D; match requires', sp.solve(sp.Eq(ratio,D),W))
# variation identity: delta S/delta sigma = 2 g_{mn} dS/dg_{mn}; EH: dS/dg_mn = -(1/16piG) sqrt(-g) G^mn, G^m_m=(1-D/2)R
G,R,T=sp.symbols('G R T')
eq=sp.Eq(-2*(1-D/2)*R/(16*sp.pi*G)+T,0)
print('trace equation: R =',sp.simplify(sp.solve(eq,R)[0]))
