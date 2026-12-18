# (c) Hugo Hertault 2026, MIT License
# Book 1: primordial black holes formed in the scalaron-oscillation era, their evaporation and Planck-mass remnants.
import math
G,c,hb,kB=6.6743e-11,2.99792458e8,1.054572e-34,1.380649e-23
GeV=1.602177e-10; g_per_GeV=1.78266e-24
MPl=math.sqrt(hb*c/G)*1e3            # Planck mass in g  (2.18e-5 g)
MP_red=2.435e18                       # GeV
print(f'Planck mass = {MPl:.3e} g')
def tau(M_g):                         # standard lifetime with Standard Model emission: 407 s (M/1e10 g)^3 (f(M)=15.35)
    return 407.0*(M_g/1e10)**3
print(f'check: tau(1e9 g) = {tau(1e9):.2f} s')
def T_evap(M_g,g=106.75):             # universe dominated by PBHs: all mass -> radiation at t = tau, H = 2/(3 tau)
    H=2/(3*tau(M_g))*hb/GeV           # GeV
    return (90/(math.pi**2*g))**0.25*math.sqrt(H*MP_red)
def rem_over_s(M_g,kappa=1.0):        # rho_rem/s in eV when PBHs dominate before evaporating
    return kappa*MPl/M_g*0.75*T_evap(M_g)*1e9
for M in (1e3,1e5,1e6,1e7,1e9):
    Hf=4*math.pi*MP_red**2/(M/g_per_GeV)     # Hubble rate when the horizon mass is M
    print(f'M_i={M:.0e} g: T_H={MP_red**2/(M/g_per_GeV):.1e} GeV  T_evap={T_evap(M):.1e} GeV  rho_rem/s={rem_over_s(M):.2e} eV  (H at formation ~ {Hf:.1e} GeV)')
# solve rho_rem/s = 0.437 eV  (scales as M^-5/2)
M0=1e6; Msol=M0*(rem_over_s(M0)/0.437)**(1/2.5)
print(f'remnants = all dark matter (PBH-dominated case, m_rem = M_Pl) for M_i = {Msol:.2e} g ; H at formation {4*math.pi*MP_red**2/(Msol/g_per_GeV):.1e} GeV')
print('scalaron era: H from 1.6e13 GeV (end of inflation) to ~10 GeV (reheating)')
print(f'scalaron emitted only if T_H > M = 3e13 GeV, i.e. M_BH < {MP_red**2/3e13*g_per_GeV:.2f} g')
