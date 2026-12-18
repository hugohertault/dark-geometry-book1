# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.10: flat FLRW + dark clock in clock time (units 8 pi G = hbar = c = 1)
import sympy as sp, numpy as np
# (a) canonical map: x = (2 sqrt6/3) sqrt(V0) a^{3/2}  =>  H_phys = -p^2/2 + (3 Lambda/8) x^2,  x^2 = (8/3) v
a,pa,V0,Lam=sp.symbols('a p_a V_0 Lambda',positive=True)
x=2*sp.sqrt(6)/3*sp.sqrt(V0)*a**sp.Rational(3,2); p=pa/sp.diff(x,a)
H_a=-pa**2/(12*a*V0)+V0*a**3*Lam
print('(a) H(a,p_a) - [-p^2/2 + 3 Lambda x^2/8] =',sp.simplify(H_a-(-p**2/2+3*Lam*x**2/8)),';  x^2/v =',sp.simplify(x**2/(V0*a**3)))
# classical: Lambda=0 -> x linear in t -> a ~ t^(2/3); Lambda>0: x'' = (3 Lambda/4) x -> a^3 ~ sinh^2(sqrt(3 Lambda) t/2)
t=sp.symbols('t',positive=True); xs=sp.sinh(sp.sqrt(3*Lam)*t/2)
print('    x = sinh(sqrt(3 Lambda) t/2) solves x\'\' = (3 Lambda/4) x:',sp.simplify(sp.diff(xs,t,2)-3*Lam/4*xs)==0,' (the LambdaCDM solution a^3 ~ sinh^2)')
# (b) quantum, Lambda=0, Dirichlet condition at x=0: odd extension of a free packet. <x^2>(t) is an exact parabola.
N=2**14; Lbox=400.0; X=np.linspace(-Lbox/2,Lbox/2,N,endpoint=False); dx=X[1]-X[0]; k=2*np.pi*np.fft.fftfreq(N,dx)
x0,k0,s=30.0,-2.0,3.0
g=lambda y: np.exp(-(y-x0)**2/(4*s**2)+1j*k0*y)
psi0=g(X)-g(-X); psi0/=np.sqrt((abs(psi0)**2).sum()*dx/2)          # normalised on the half line
ts=np.linspace(0,30,61); x2=[]
for tt in ts:
    # H = -p^2/2  ->  psi(t) = exp(+i k^2 t/2) psi0 in momentum space
    psi=np.fft.ifft(np.exp(1j*k**2*tt/2)*np.fft.fft(psi0)); half=X>0
    x2.append(((X[half]**2)*abs(psi[half])**2).sum()*dx)
x2=np.array(x2); c=np.polyfit(ts,x2,2); res=np.abs(np.polyval(c,ts)-x2).max()
p2=((k**2)*abs(np.fft.fft(psi0))**2).sum()/(abs(np.fft.fft(psi0))**2).sum()
tb=-c[1]/(2*c[0]); xmin=np.polyval(c,tb)
print('(b) <x^2>(t) parabola: max residual %.2e ; coefficient of t^2 = %.5f vs <p^2> = %.5f'%(res,c[0],p2))
print('    bounce at t_b = %.3f, min <x^2> = %.4f ; bound 9/(4<p^2>) = %.4f ; product <x^2>_min <p^2> = %.3f >= 2.25'%(tb,xmin,9/(4*p2),xmin*p2))
# (c) the bound in physical units: v_min >= (27 pi/8) l_P^4 / (G M/c^2)
G,c_,hb=6.67430e-11,2.99792458e8,1.054571817e-34; lP=np.sqrt(hb*G/c_**3)
for M,name in [(1.5e53,'observable universe'),(2e30,'one solar mass'),(2.18e-8,'one Planck mass')]:
    v=27*np.pi/8*lP**4/(G*M/c_**2); print('(c) M = %-20s v_min >= %.1e m^3 = %.1e Planck volumes'%(name,v,v/lP**3))
