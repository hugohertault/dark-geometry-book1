# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.11 checks: clock configurations in Minkowski space and their symmetries.
import sympy as sp
t,x,y,z,v,w=sp.symbols('t x y z v w',real=True)
X=(t,x,y,z); eta=sp.diag(-1,1,1,1)
def norm(phi): return sp.simplify(sum(eta[i,i]*sp.diff(phi,X[i])**2 for i in range(4)))
def box(phi): return sp.simplify(sum(eta[i,i]*sp.diff(phi,X[i],2) for i in range(4)))
g=1/sp.sqrt(1-v**2)
# 1. rest clock and boosted clock
print('rest clock      :',norm(t))
print('boosted clock   :',norm(g*(t-v*x)))
# 2. Milne clock: boost invariant, not translation invariant
tp,xp=sp.symbols('tp xp',real=True)
milne=sp.sqrt(t**2-x**2-y**2-z**2)
print('Milne clock     :',norm(milne), ' expansion box(phi)*phi =',sp.simplify(box(milne)*milne))
boosted=milne.subs({t:g*(tp+v*xp),x:g*(xp+v*tp)},simultaneous=True)
print('Milne boost inv.:',sp.simplify(boosted**2-(tp**2-xp**2-y**2-z**2)))
# 3. no Poincare-invariant clock: a constant unit timelike u is moved by boosts
u=sp.Matrix([1,0,0,0]); L=sp.Matrix([[g,-g*v,0,0],[-g*v,g,0,0],[0,0,1,0],[0,0,0,1]])
print('boost of u      :',(L*u).T)
# 4. perturbation phi = t + pi: constraint to second order
pi=sp.Function('pi')(t,x,y,z); e=sp.symbols('e')
c=sp.expand(norm(t+e*pi)+1)
print('O(e)  constraint:',sp.simplify(c.coeff(e,1)))
print('O(e^2)constraint:',sp.simplify(c.coeff(e,2)))
# 5. Lorentz factor of an observer w.r.t. the clock, numbers
import math
c0=299792.458
for name,vv in [('Solar System / CMB',369.8),('Galactic rotation',230.0),('Earth orbit',29.8)]:
    b=vv/c0; print(f'{name:20s} v={vv:6.1f} km/s  gamma-1 = {1/math.sqrt(1-b*b)-1:.2e}')
