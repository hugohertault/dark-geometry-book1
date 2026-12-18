# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.7: the trace ratio of the Hubble diamond, I = (1-3 w_tot)/10, through cosmic history
# (illustrative LambdaCDM parameters; the table of the chapter uses the fits of the companion repository)
import numpy as np, sympy as sp
from scipy.integrate import quad
# (a) kinematic identities
t=sp.symbols('t'); a=sp.Function('a')(t); H=sp.diff(a,t)/a
q=-sp.diff(a,t,2)*a/sp.diff(a,t)**2; j=sp.diff(a,t,3)*a**2/sp.diff(a,t)**3
w=-1-2*sp.diff(H,t)/(3*H**2); I=(1-3*w)/10
print('I - (1-q)/5 =',sp.simplify(I-(1-q)/5))
print('dI/dt - (H/5)(j - q - 2q^2) =',sp.simplify(sp.diff(I,t)-H/5*(j-q-2*q**2)))
R=6*(sp.diff(H,t)+2*H**2); print('I - R/(30 H^2) =',sp.simplify(I-R/(30*H**2)))
# (b) LambdaCDM history (Om=0.31, Or=9.0e-5)
Om,Or=0.31,9.0e-5; OL=1-Om-Or
def I_lcdm(z):
    rm,rr=Om*(1+z)**3,Or*(1+z)**4; return (rm+4*OL)/(10*(rm+rr+OL))
for z in [1e6,3400,1100,10,2,1,0.5,0]: print('  z=%-8g I=%.3f'%(z,I_lcdm(z)))
zacc=(2*OL/Om)**(1/3)-1; print('  acceleration starts (I=1/5) at z = %.2f ; I there = %.3f'%(zacc,I_lcdm(zacc)))
# (c) a mass threshold in the radiation era: photons + 3 neutrinos + e+e- of mass m at temperature T (common T)
def fermi(x):   # rho/T^4 and p/T^4 per degree of freedom, x=m/T
    rho=quad(lambda y: y**2*np.sqrt(y*y+x*x)/(np.exp(np.sqrt(y*y+x*x))+1),0,60)[0]/(2*np.pi**2)
    p=quad(lambda y: y**4/(3*np.sqrt(y*y+x*x))/(np.exp(np.sqrt(y*y+x*x))+1),0,60)[0]/(2*np.pi**2)
    return rho,p
xs=np.logspace(-2,1.5,200); Iv=[]
for x in xs:
    re,pe=fermi(x); rrad=(2+7/8*6)*np.pi**2/30
    rho=rrad+4*re; p=rrad/3+4*pe; Iv.append((rho-3*p)/(10*rho))
Iv=np.array(Iv); k=Iv.argmax()
print('(c) e+e- threshold: I rises from %.1e to a maximum %.4f at m/T = %.2f, then falls back to %.1e'%(Iv[0],Iv[k],xs[k],Iv[-1]))
print('    -> w_tot dips to %.4f and returns to 1/3: I is not monotonic'%((1-10*Iv[k])/3))
