# -*- coding: utf-8 -*-
"""
Created on Fri Dec 18 11:52:56 2026

@author: ah85yt3
"""
#%%# Imports
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import simpson
import time

import pyva.models as mds
import pyva.systems.infiniteLayers as iL
import pyva.properties.materialClasses as matC
from pyva.systems.acousticRadiators import HalfSpace

#%% Model parameters
start_total = time.perf_counter()

# Experimental data form Allard 2009 Figure 12.8
freq_exp = np.array([100, 125, 160, 200, 250, 320, 400, 500, 630, 800, 1000, 1250, 1600, 2000, 2500, 3200, 4000, 5000])
R_exp = np.array([0.28, 0.27, 0.5, 0.98, 1.12, 1.16, 1.23, 1.19, 1.08, 1.04, 1.01, 1.02, 0.99, 0.98, 1.01, 1.0, 0.99, 1.09])



air = matC.Fluid(eta=0)
air_s  = matC.Fluid(eta = 0.01)
half_space = HalfSpace(fluid=air_s)
slip_air   = iL.FluidLayer(0.00001, air_s)


#Material data from Allard 2009 Table 12.2 
Lx=1.829
Ly=1.829
frame_allard = matC.IsoMat(E=80e3, rho0=8.8, nu=0.35, eta=0.14)
foam_allard = matC.PoroElasticMat(
   solid_mat=frame_allard, flow_res=10.9e3,
   porosity=0.99, tortuosity=1.02,
   length_visc=100e-6, length_therm=130e-6,
   limp=False)
thickness_allard = 0.0762  # m; 3-inch example
layer_allard = iL.PoroElasticLayer(foam_allard, thickness_allard)
TMM_allard = mds.TMmodel((layer_allard,slip_air))

n=50
frequencies = np.logspace(1, 3.7, n)
omega_values = 2 * np.pi * frequencies
theta_max=np.deg2rad(78)
theta = np.linspace(0, theta_max, 90)
k  = air_s.wavenumber(omega_values)
kx = (k[:, None] ) * np.sin(theta)[None, :]

#%% Averaged Radiation Efficiency Calculation

def calculate_sigma(methods=("Villot", "Allard", "Bonfiglio", "Hopkins")):

    method_functions = {
        "Villot": half_space.averaged_geometrical_radiation_efficiency_villot,
        "Allard": half_space.averaged_geometrical_radiation_efficiency,
        "Bonfiglio":half_space.averaged_geometrical_radiation_efficiency_bonfiglio,
        "Hopkins": half_space.averaged_geometrical_radiation_efficiency_hopkins}  
    # Validate selected methods
    for method in methods:
        sigma_results = {method: np.zeros((len(omega_values), len(theta)),dtype=complex)for method in methods}

    for i, omega in enumerate(omega_values):
        print('Calculation frequency (' , i+1 , '/' ,len(omega_values) , ') = ',frequencies[i], 'Hz')
        for j, angle in enumerate(theta):
            for method in methods:
                for method in methods:
                    sigma_results[method][i, j] = method_functions[method](omega, angle, Lx, Ly)
    return sigma_results

# The calculations of the Villot and Allard methods are very time-consuming.
# Write the method name same as example 
#sigma_results = calculate_sigma(["Villot","Hopkins"])

sigma_results = calculate_sigma(["Hopkins"])

##Timers
end_part1 = time.perf_counter()
part1_time=end_part1-start_total
print(f"Total execution1 time: {part1_time:.2f} seconds")

#%% Absorption Coefficient Calculation

Zm = np.empty(kx.shape, dtype=complex)

for i in range(omega_values.size):
    for j in range(theta.size):
        Z_signal = TMM_allard.impedance_allard(omega_values[i], kx[i, j])
        Zm[i, j] = np.asarray(Z_signal.ydata).item()

ZA = Zm / (air.rho0 * air.c0)

def absorption(ZA, ZR_avg, theta):
    theta = np.asarray(theta)
    integrand = ((4 * np.real(ZA)/ np.abs(ZA + ZR_avg)**2 )* np.sin(theta) [None, :])
    numerator = simpson(integrand,x=theta,axis=1)
    denominator = simpson(np.cos(theta) * np.sin(theta),x=theta)
    return numerator / denominator

absorption_results = {}

for method_name, sigma_avg in sigma_results.items():
    ZR_avg = np.asarray(sigma_avg)
    alpha = absorption(ZA=ZA,ZR_avg=ZR_avg,theta=theta)
    absorption_results[method_name] = alpha

alpha_TMM = TMM_allard.absorption_diffuse(omega_values,theta_max,allard=True,signal = False)

##Timers
end_part2 = time.perf_counter()
part2_time=end_part2-start_total
print(f"Total execution2 time: {part2_time:.2f} seconds")


#%% fig1 # Plot Absorption Coefficient

plt.figure(figsize=(10, 6))
plt.plot(freq_exp, R_exp,marker='o',markeredgecolor='black',label='Experimental data')
#plt.semilogx(frequencies, absorption_results['Villot'],label='Villot' )
#plt.semilogx(frequencies, absorption_results['Allard'],label='Allard' )
#plt.semilogx(frequencies, absorption_results['Bonfiglio'],label='Bonfiglio' )
plt.semilogx(frequencies, absorption_results['Hopkins'],label='Hopkins' )
plt.semilogx(frequencies,alpha_TMM,"k--",linewidth=2,label="TMM - Infinite")
plt.xlabel("Frequency [Hz]")
plt.ylabel("Absorption Coefficient")
plt.title("Diffuse Field Absorption")
plt.grid(True)
plt.legend()
plt.tight_layout()
plt.subplots_adjust(bottom=0.2)
plt.figtext(0.5, 0.05,f"Lx= {Lx:.2f} m, Ly= {Ly:.2f} m, n= {n}, Time= {part2_time:.2f} s",ha="center",fontsize=10)
plt.show()