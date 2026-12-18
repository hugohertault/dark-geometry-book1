# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.3: numbers and identities for entropy bounds (SI units, entropies in units of k_B)
import math, sympy as sp
G=6.67430e-11; c=2.99792458e8; hbar=1.054571817e-34; Msun=1.98847e30; Mpc=3.0856775814e22
lP=math.sqrt(hbar*G/c**3)
S_BH=lambda M: 4*math.pi*G*M**2/(hbar*c)
S_Bek=lambda E,R: 2*math.pi*E*R/(hbar*c)
print('l_P =',lP)
print('S_BH(1 Msun)       = %.3e'%S_BH(Msun))
print('S_BH(10 Msun)      = %.3e'%S_BH(10*Msun))
print('S_BH(Sgr A*, 4.3e6)= %.3e'%S_BH(4.3e6*Msun))
print('S_BH(M87*, 6.5e9)  = %.3e'%S_BH(6.5e9*Msun))
print('S_Bek(70 kg, 1 m)  = %.3e  (bits: %.2e)'%(S_Bek(70*c**2,1),S_Bek(70*c**2,1)/math.log(2)))
# Sun: actual thermodynamic entropy ~ 1e58 vs bound
Rsun=6.957e8
print('S_Bek(Sun)         = %.3e ; S_BH(1 Msun)/S_Bek(Sun) = %.2e'%(S_Bek(Msun*c**2,Rsun),S_BH(Msun)/S_Bek(Msun*c**2,Rsun)))
# identity: black hole saturates Bekenstein bound: 2 pi M R with R=2GM equals A/4G
M,Gs,R,H=sp.symbols('M G R H',positive=True)
print('S_Bek(R=2GM) - A/4G =',sp.simplify(2*sp.pi*M*(2*Gs*M)-4*sp.pi*(2*Gs*M)**2/(4*Gs)))
# identity: Hubble sphere of a flat universe: M = (4pi/3) R^3 rho_c with R=1/H  ->  R = 2GM
Mh=sp.Rational(4,3)*sp.pi*(1/H)**3*3*H**2/(8*sp.pi*Gs)
print('2 G M_Hubble * H =',sp.simplify(2*Gs*Mh*H),' (=1: Hubble radius = Schwarzschild radius)')
H0=67.4e3/Mpc; RH=c/H0; OL=0.685
print('Hubble radius = %.3e m ; S = pi R_H^2/l_P^2 = %.3e'%(RH,math.pi*RH**2/lP**2))
RdS=RH/math.sqrt(OL)
print('de Sitter radius = %.3e m ; S_dS = %.3e'%(RdS,math.pi*RdS**2/lP**2))
print('ratio S_obs(3.1e104)/S_CEH(2.6e122) = %.1e'%(3.1e104/2.6e122))
