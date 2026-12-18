# (c) Hugo Hertault 2026, MIT License
# Book 1, ch.15 checks: orders of magnitude of the local effects of the clock.
import math
G,c,Msun,AU,yr=6.6743e-11,2.99792458e8,1.98847e30,1.495978707e11,3.15576e7
rho=0.4*1.78266e-27*1e6                      # 0.4 GeV/cm^3 in kg/m^3
print(f'local dark matter density: {rho:.2e} kg/m^3 = {rho*1e-3:.1e} g/cm^3')
print(f'ratio to Pitjev-Pitjeva bound at Saturn (1.1e-20 g/cm^3): {1.1e-20/(rho*1e-3):.1e}')
Lam=1.1e-52; H0=67.4e3/3.0857e22
arc=180*3600/math.pi
for name,a,e,P in [('Mercury',0.3871,0.2056,0.2408),('Earth',1.0,0.0167,1.0),('Saturn',9.58,0.0565,29.46)]:
    am=a*AU
    Min=4*math.pi/3*am**3*rho/Msun
    dw_dm=-4*math.pi**2*rho*am**3*math.sqrt(1-e*e)/Msun        # rad per orbit
    dw_L=math.pi*Lam*c**2*am**3*math.sqrt(1-e*e)/(G*Msun)
    print(f'{name:8s} M_dm(<a)={Min:.1e} Msun  precession dm={dw_dm*100/P*arc:.1e} "/cy  Lambda={dw_L*100/P*arc:.1e} "/cy  (H0 r/c)^2={(H0*am/c)**2:.1e}')
print('GR precession of Mercury: 42.98 "/cy')
# the combination 8 pi G rho l^2/(30 c^2) = (1/5) G M/(R c^2) for a uniform ball
print('laboratory, water ball of 1 m :',f'{8*math.pi*G*1000*1/(30*c*c):.1e}')
for name,M,R in [('Earth',5.972e24,6.371e6),('Sun',Msun,6.957e8),('white dwarf',0.6*Msun,8.8e6),('neutron star',1.4*Msun,1.2e4)]:
    print(f'{name:13s} GM/Rc^2={G*M/(R*c*c):.2e}   I = {G*M/(5*R*c*c):.1e}')
# Milky Way at the Sun: I for a ball of radius 8 kpc with mean density from v=230 km/s
v=2.3e5; print('Galaxy inside the solar circle: I = v^2/(5c^2) =',f'{v*v/(5*c*c):.1e}')
