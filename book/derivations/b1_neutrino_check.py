# (c) Hugo Hertault 2026, MIT License
# Book 1: does the neutrino mass scale fix the abundance of the dust or the vacuum energy?  (hbar=c=k=1, eV)
import math
h=0.674; rho_c=1.0537e-5*h*h*1e9/ (1.0/ (1.97327e-5)**3)   # eV^4 : GeV/cm^3 -> eV * (eV^3 per cm^-3)
# 1 cm^-1 = 1.97327e-5 eV  ->  1 cm^-3 = (1.97327e-5 eV)^3
rho_c=1.0537e-5*h*h*1e9*(1.97327e-5)**3
Odm,Ob,OL=0.12/h**2,0.0224/h**2,0.685
T0=2.7255*8.617333e-5; s0=2891.2*(1.97327e-5)**3; ngam=410.7*(1.97327e-5)**3
print(f'rho_dm/s = {Odm*rho_c/s0:.3f} eV ; rho_b/s = {Ob*rho_c/s0:.3f} eV ; rho_Lambda^(1/4) = {(OL*rho_c)**0.25*1e3:.2f} meV')
# (1) if neutrinos were the dust: required sum of masses
nnu=ngam*9/11
print(f'(1) dust mass per relic neutrino = {Odm*rho_c/nnu:.2f} eV -> sum m_nu = {3*Odm*rho_c/nnu:.1f} eV  (bounds: < 0.1 eV; oscillations: > 0.059 eV)')
# (2) trace of relativistic neutrinos, rho-3p = g m^2 T^2/48 (fermions, g=2 per species), vs needed dust
for m in (0.0086,0.05,0.1):
    for T in (1e6,1.0):
        tr=2*m*m*T*T/48; rr=math.pi**2/30*3.36*T**4
        print(f'(2) m={m} eV, T={T:g} eV: neutrino trace/rho_rad = {tr/rr:.1e} ; dust needed = {0.58/T:.1e}')
# (3) reading f*T_i = 0.145 eV with f ~ 1: creation at T_i ~ 0.15 eV
print(f'(3) T_i = 0.145 eV  <->  z = {0.145/T0:.0f}   (recombination z=1090, equality z=3400)')
# (4) vacuum energy vs neutrino energy density at the non-relativistic transition T = m/3.15
for m in (0.0086,0.05):
    T=m/3.15; rho=7*math.pi**2/120*T**4
    print(f'(4) m={m*1e3:.1f} meV: rho_nu(T=m/3.15) = {rho:.2e} eV^4 = {rho/(OL*rho_c):.1f} rho_Lambda')
mstar=3.15*(OL*rho_c/(7*math.pi**2/120))**0.25
print(f'    equality with rho_Lambda for m = {mstar*1e3:.1f} meV  (sqrt(Delta m^2_sol) = 8.6 meV)')
