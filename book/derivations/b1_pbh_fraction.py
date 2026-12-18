# (c) Hugo Hertault 2026, MIT License
# Book 1: fraction of the scalaron condensate that collapses to black holes before reheating.
# Two published criteria are applied to the Starobinsky numbers. Units M_P (reduced) = 1 unless stated.
import math
from scipy.special import erfc
MP=2.435e18; M=1.3e-5
# end of inflation (eps=1): rho_end = (3/2) V(phi_end), phi_end = 0.940
al=math.sqrt(2/3); Vend=0.75*M*M*(1-math.exp(-al*0.940))**2; rho_end=1.5*Vend; H_end=math.sqrt(rho_end/3)
Gam=M**3/(48*math.pi); rho_G=3*Gam**2
print(f'rho_end^(1/4) = {rho_end**0.25*MP:.2e} GeV ; H_end = {H_end*MP:.2e} GeV ; rho_Gamma^(1/4) = {rho_G**0.25*MP:.2e} GeV')
growth=(rho_end/rho_G)**(1/3)          # a_rh/a_end in a matter-like phase
P_end=H_end**2/(8*math.pi**2)          # curvature spectrum at eps ~ 1 (order of magnitude)
sig=1.2*math.sqrt(P_end)               # density contrast (6/5) zeta
print(f'expansion during the scalaron phase a_rh/a_end = {growth:.1e} ({math.log(growth):.1f} e-folds)')
print(f'sigma at k_end ~ {sig:.1e} ; linear growth to reheating: sigma*a_rh/a_end = {sig*growth:.0f}  -> nonlinear after {math.log(1/sig):.1f} e-folds')
# required fraction for Planck-mass relics = dark matter (evaporation after reheating, no PBH domination)
g_per_GeV=1.78266e-24; MPl_g=2.176e-5; Trh=(90/(math.pi**2*106.75))**0.25*math.sqrt(Gam)*MP
def beta_needed(Mg): return 0.437e-9*Mg/(MPl_g*0.75*Trh)
MH_end=4*math.pi/H_end*MP*g_per_GeV
print(f'horizon mass at the end of inflation = {MH_end:.1f} g ; T_rh = {Trh:.1e} GeV')
for Mg in (MH_end,1e3,1e6): print(f'  M_i = {Mg:8.1e} g : beta needed at reheating = {beta_needed(Mg):.1e}')
# criterion A (Harada et al. 2016, anisotropic collapse in a matter era): beta = 0.05556 sigma^5
bA=0.05556*sig**5; print(f'criterion A (non-spherical collapse)   : beta ~ {bA:.1e}')
print(f'   sigma that would give the needed beta: {(beta_needed(MH_end)/0.05556)**0.2:.1e} to {(beta_needed(1e6)/0.05556)**0.2:.1e}')
# criterion B (Martin-Papanikolaou-Vennin 2020): collapse if delta > delta_c(k) = (3pi/2)^(2/3) [ (k/k_end)^3 sqrt(rho_end/rho_G) - 1 ]^(-2/3)
for x in (1.0,0.3,0.1,0.03):
    dc=(1.5*math.pi)**(2/3)*((x**3)*math.sqrt(rho_end/rho_G)-1)**(-2/3)
    print(f'criterion B, k/k_end={x:4}: delta_c = {dc:.1e}, delta_c/sigma = {dc/sig:.2f}, beta = {0.5*erfc(dc/sig/math.sqrt(2)):.2e}')
