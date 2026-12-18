# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.2: canonical analysis of the dark clock (mimetic scalar with multiplier)
import sympy as sp
# --- (a) elimination of the multiplier -------------------------------------
N,sh,lam,phid,X,p,V=sp.symbols('N sqrt_h lambda phidot_n X p_phi V',positive=True)  # X = h^{ij} d_i phi d_j phi, phidot_n = (phidot - N^i d_i phi)/N
L=N*sh*(lam/2*(phid**2-X-1)-V)            # Lagrangian density of the clock sector
pphi=sp.diff(L,phid)/N                     # dL/d(phidot) = (1/N) dL/d(phidot_n)
print('p_phi =',pphi)
Hn=sp.simplify((p*phid-L/N).subs(phid,p/(sh*lam)))   # per unit lapse
print('H/N   =',sp.simplify(Hn))
C=sp.diff(Hn,lam)                          # secondary constraint from p_lambda ~ 0
sol=sp.solve(C,lam); print('lambda =',sol)
Hred=sp.simplify(Hn.subs(lam,sol[0])); print('H/N reduced =',Hred, ' expected p*sqrt(1+X)+sqrt_h*V')
assert sp.simplify(Hred-(p*sp.sqrt(1+X)+sh*V))==0
# --- (b) DeWitt supermetric on the pure-trace direction ----------------------
c=sp.symbols('c'); h=sp.eye(3); pi=c*h
quad=sum(pi[i,j]*pi[i,j] for i in range(3) for j in range(3))-sp.Rational(1,2)*pi.trace()**2
print('pi_ij pi^ij - pi^2/2 on pure trace =',quad,'(negative)')
# --- (c) clock gauge, FLRW: H_phys = H^G + sqrt(h) V(t), units 8 pi G = 1 ---
t=sp.symbols('t'); a=sp.Function('a')(t); pa=sp.Function('p_a')(t); Vt=sp.Function('V')(t)
A,P=sp.symbols('A P')
H=-P**2/(12*A)+A**3*Vt
adot=sp.diff(H,P).subs({A:a,P:pa}); pdot=-sp.diff(H,A).subs({A:a,P:pa})
pa_sol=sp.solve(sp.Eq(sp.diff(a,t),adot),pa)[0]            # p_a = -6 a adot
eq=sp.simplify((sp.diff(pa_sol,t)-pdot.subs(pa,pa_sol))/(-3*a**2))
print('acceleration eq: 0 =',sp.expand(eq),'  i.e. 2 addot/a + H^2 = V')
eps=sp.simplify((-H.subs({A:a,P:pa_sol}))/a**3)             # dust density = -H_phys/a^3
print('eps =',eps,'  i.e. 3H^2 = eps + V')
Hub=sp.diff(a,t)/a
exch=sp.simplify(sp.diff(eps,t)+3*Hub*eps+sp.diff(Vt,t))
exch=sp.simplify(exch.subs(sp.diff(a,t,2),sp.solve(eq,sp.diff(a,t,2))[0]))
print('exchange: eps_dot + 3H eps + V_dot =',exch)
assert exch==0
