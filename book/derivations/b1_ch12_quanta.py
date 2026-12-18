# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.12 checks.
# (a) quadratic Hamiltonian of the clock around uniform dust in flat space: no oscillator.
# (b) size of the leading quantum correction to Newton's potential.
import sympy as sp, math
eps,dp,pix,e=sp.symbols('epsbar deltap pi_x e',real=True)
# H density = p*sqrt(1+(grad phi)^2), p = epsbar + e*deltap, grad phi = e*pi_x
H=sp.series((eps+e*dp)*sp.sqrt(1+(e*pix)**2),e,0,4).removeO()
for n in range(4): print(f'H order {n}:',sp.simplify(H.coeff(e,n)))
# mode k: H2 = epsbar k^2 pi^2/2, no deltap^2 term -> pi_dot = 0, deltap_dot = -epsbar k^2 pi
k,t=sp.symbols('k t',positive=True); pi0,dp0=sp.symbols('pi0 dp0')
M=sp.Matrix([[0,0],[-eps*k**2,0]])   # d/dt (pi, deltap)
print('eigenvalues of the linear flow:',M.eigenvals(),'  nilpotent:',M**2==sp.zeros(2))
print('solution:',(sp.eye(2)+M*t)*sp.Matrix([pi0,dp0]))
# with Newtonian gravity: delta'' = 4 pi G epsbar delta -> omega^2 = -4 pi G epsbar (no oscillator either)
# (b) 41/(10 pi) * l_P^2 / r^2
lP=1.616255e-35
for name,r in [('1 micron',1e-6),('1 m',1.0),('1 AU',1.496e11)]:
    print(f'quantum correction at r={name:9s}: {41/(10*math.pi)*lP**2/r**2:.2e}')
G,c=6.6743e-11,2.99792458e8
print('classical 3G(m1+m2)/rc^2, Sun at 1 AU:',3*G*1.989e30/(1.496e11*c**2))
