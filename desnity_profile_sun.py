# -*- coding: utf-8 -*-
"""
Created on Thu Nov 20 15:33:42 2025

@author: Alexander Kiehn
"""

import math
import numpy as np
import matplotlib.pyplot as plt
import matplotlib.ticker as ticker
from scipy.integrate import cumtrapz

G       = 6.67430e-11       # Gravitationskonstante [m^3 kg^-1 s^-2]
M_sun   = 1.989e30          # Sonnenmasse [kg]
R_sun   = 6.95e8            # Sonnenradius [m]

''' a) '''

def density_sun(r):

    R = 6.95 * 10**5 #in km
    
    ro = 519*(r/R)**4 - 1630*(r/R)**3 + 1844*(r/R)**2 - 889*(r/R) + 155
    
    return ro

R = 6.95 * 10**5 #in km
    
r_s = np.linspace(10**(-30), R, 1000)

plt.figure()
plt.plot(r_s,density_sun(r_s))
plt.gca().xaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().ticklabel_format(axis="x", style="sci", scilimits=(0,0))
plt.xlabel("r $[km]$")
plt.ylabel("ρ(r) $[g/cm^3]$")
plt.title("Density Profile of the Sun")
plt.grid()
plt.show
plt.savefig("Desnity_profile.png", dpi=300)  # Standard ist 100 dpi


''' c) '''

def internal_mass(r,ro):
    
    ro_SI = ro * 1000
    r_SI = r * 1000
    
    dV = 4 * math.pi * r**2
    
    M = 4 * np.pi * cumtrapz(ro_SI * r_SI**2, r_SI, initial=0) #* (10**5)**3 * 10**(-3)
    
    return M

plt.figure()
plt.plot(r_s,internal_mass(r_s,density_sun(r_s)))
plt.gca().xaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().ticklabel_format(axis="x", style="sci", scilimits=(0,0))
plt.gca().ticklabel_format(axis="y", style="sci", scilimits=(0,0))
plt.xlabel("r $[km]$")
plt.ylabel("M(r) $[kg]$")
plt.title("Mass Profile of the Sun")
plt.grid()
plt.show
plt.savefig("internal_mass.png", dpi=300)  # Standard ist 100 dpi


''' d) '''

def total_mass(ro,r):
    
    R = 6.95 * 10**5 #in km
    M_tot = 4 * np.pi * cumtrapz(ro * r**2, r, initial=0)
    
    return M_tot[-1] *(10**5)**3 * 10**(-3)

print("M_tot =",total_mass(density_sun(r_s), r_s),"kg")

''' e) '''

def pressure_profile(M,ro,r):
    
    ro_SI = ro * 1000        # g/cm³ → kg/m³
    r_SI  = r * 1e3          # km → m
    f = - G * M * ro_SI / r_SI**2
    
    P_rev = cumtrapz(f[::-1], r_SI[::-1], initial=0)
    P = P_rev[::-1]
    
    return P


''' f) '''

r_s1 = np.linspace(10**(-30), R, 1000)

def core_pressure(P):
    
    P_c = P[0]
    
    return P_c

print("P_c =",core_pressure(pressure_profile(internal_mass(r_s,density_sun(r_s)), density_sun(r_s1), r_s)),"Pa")

''' g) '''

k_B = 1.380649e-23  # J/K
m_H = 1.673e-27     # kg
mu_m  = 0.61           # mittleres Molekulargewicht
mu_H = 0.5
mu_He = 1.3

def mu_profile(r):
    
   # r_SI  = r * 1e3 
    
    mu = np.where(r <= 0.2*R, 4.0/3.0, 0.5)
    
    return mu

''' not used formula
def temp_profile(ro,P,r,mu):
    
    ro_SI = ro * 1000        # g/cm³ → kg/m³
    r_SI  = r * 1e3          # km → m
    
    T = mu * m_H * P / (ro_SI * k_B)
    
    return T '''

def temp_profile(ro,P,r,mu):
    
    ro=ro*1000
    T = np.zeros_like(P)
    nonzero = ro > 0.0
    T[nonzero] = P[nonzero] * mu[nonzero] * m_H / (ro[nonzero] * k_B)
    return T


''' h) '''

def core_temp(T):
    
    T_c = T[0]
    
    return T_c

print("T_c =", core_temp(temp_profile(density_sun(r_s), pressure_profile(internal_mass(r_s,density_sun(r_s)), density_sun(r_s),r_s), r_s,mu_profile(r_s))),"K")

''' i) '''

plt.figure()
plt.plot(r_s, pressure_profile( internal_mass(r_s,density_sun(r_s)), density_sun(r_s), r_s))
plt.gca().xaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().ticklabel_format(axis="x", style="sci", scilimits=(0,0))
plt.gca().ticklabel_format(axis="y", style="sci", scilimits=(0,0))
plt.xlabel("r $[km]$")
plt.ylabel("P $[Pa]$")
plt.title("Pressure Profile of the Sun")
plt.grid()
plt.show
plt.savefig("Pressure_Profile.png", dpi=300)  # Standard ist 100 dpi


''' j) '''

plt.figure()
plt.plot(r_s, temp_profile(ro = density_sun(r_s), P = pressure_profile(M = internal_mass(r_s, density_sun(r_s)), ro = density_sun(r_s), r = r_s), r = r_s, mu = mu_profile(r_s)))
plt.gca().xaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().yaxis.set_major_formatter(ticker.ScalarFormatter(useMathText=True))
plt.gca().ticklabel_format(axis="x", style="sci", scilimits=(0,0))
plt.gca().ticklabel_format(axis="y", style="sci", scilimits=(0,0))
plt.xlabel("r $[km]$")
plt.ylabel("T $[K]$")
plt.title("Temperature Profile of the Sun")
plt.grid()
plt.show
plt.savefig("Temperature_Profile.png", dpi=300)  # Standard ist 100 dpi


