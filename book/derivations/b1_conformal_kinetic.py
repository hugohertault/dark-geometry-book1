# (c) Hugo Hertault 2026, MIT License
import sympy as sp
t,x,y,z=sp.symbols('t x y z'); X=[t,x,y,z]
s=sp.Function('s')(t,x,y,z)
g=sp.diag(-1,1,1,1)*sp.exp(2*s); gi=g.inv()
def Gam(a,b,c): return sum(gi[a,d]*(sp.diff(g[d,b],X[c])+sp.diff(g[d,c],X[b])-sp.diff(g[b,c],X[d])) for d in range(4))/2
G=[[[sp.simplify(Gam(a,b,c)) for c in range(4)] for b in range(4)] for a in range(4)]
def Ric(b,c): return sum(sp.diff(G[a][b][c],X[a])-sp.diff(G[a][b][a],X[c])+sum(G[a][a][d]*G[d][b][c]-G[a][c][d]*G[d][b][a] for d in range(4)) for a in range(4))
R=sp.simplify(sum(gi[b,c]*Ric(b,c) for b in range(4) for c in range(4)))
L=sp.simplify(sp.exp(4*s)*R/2)  # M^2=1
# homogeneous sigma(t): reduce
st=sp.Function('S')(t)
Lt=sp.simplify(L.subs(s,st).doit())
print('sqrt(-g)R/2 =',Lt)
# integrate by parts: remove total derivative d/dt(3 e^{2S} S')
tot=sp.diff(3*sp.exp(2*st)*sp.diff(st,t),t)
print('after IBP:',sp.simplify(Lt-tot), '  (minus sign of Sdot^2 => ghost-like kinetic term)')
