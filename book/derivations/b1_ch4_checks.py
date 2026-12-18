# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.4: checks for "Why a pointwise law fails"
import sympy as sp, random
# (a) composition: ratio of the union is a weighted mean, never the product (for ratios in (0,1))
random.seed(1); ok=True
for _ in range(100000):
    SA,SB=random.uniform(.01,10),random.uniform(.01,10)
    BA,BB=SA/random.uniform(.01,.99),SB/random.uniform(.01,.99)   # bounds, ratios in (0,1)
    IA,IB=SA/BA,SB/BB; IU=(SA+SB)/(BA+BB)
    ok&= min(IA,IB)-1e-12<=IU<=max(IA,IB)+1e-12 and IA*IB<min(IA,IB)
print('union ratio is between I_A and I_B, product is below both:',ok)
# (b) relative entropy is additive on product states (2x2 examples), so exp(-S_rel) factorises
import numpy as np
def logm(M):
    w,v=np.linalg.eigh(M); return v@np.diag(np.log(w))@v.conj().T
def rnd(d):
    A=np.random.randn(d,d)+1j*np.random.randn(d,d); r=A@A.conj().T; return r/np.trace(r).real
def Srel(r,s): return np.trace(r@(logm(r)-logm(s))).real
np.random.seed(0); r1,s1,r2,s2=rnd(2),rnd(2),rnd(3),rnd(3)
print('S(r1 x r2 || s1 x s2) - S(r1||s1) - S(r2||s2) = %.2e'%(Srel(np.kron(r1,r2),np.kron(s1,s2))-Srel(r1,s1)-Srel(r2,s2)))
# (c) Aczel: continuous solutions of F(xy)=F(x)F(y) are powers; check that a power solves it for any n
x,y,n=sp.symbols('x y n',positive=True)
print('power law solves multiplicative Cauchy eq for every n:',sp.simplify((x*y)**n-x**n*y**n)==0)
# (d) dust in comoving clock coordinates (N=1, N^i=0): d_t(sqrt(-g) eps)=0. FLRW check with potential
t=sp.symbols('t'); a=sp.Function('a')(t); eps=sp.Function('epsilon')(t); V=sp.Function('V')(t)
cont=sp.diff(eps,t)+3*sp.diff(a,t)/a*eps+sp.diff(V,t)          # exchange equation of the clock
lhs=sp.diff(a**3*eps,t)+a**3*sp.diff(V,t)
print('d_t(sqrt(-g) eps) + sqrt(-g) V_dot = a^3 * (exchange eq):',sp.simplify(lhs-a**3*cont)==0)
# radiation does not obey sqrt(-g) rho = const
rho_r=a**-4; print('d_t(a^3 rho_rad)/(a^3 rho_rad) =',sp.simplify(sp.diff(a**3*rho_r,t)/(a**3*rho_r)),'(non zero)')
