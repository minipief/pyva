#%%# Imports
import numpy as np
import matplotlib.pyplot as plt
from scipy import integrate
import time

import pyva.models as mds
import pyva.systems.infiniteLayers as iL
import pyva.properties.materialClasses as matC
from pyva.systems.acousticRadiators import HalfSpace
import pyva.properties.structuralPropertyClasses as stPC


#%%# Model parameters
plt.close('all')


# Experimental data from Villot et al. 2001
freq_exp = np.array([100, 125, 160, 200, 250, 315, 400, 500,630, 800, 1000, 1250, 1600, 2000, 2500, 3150, 4000])
R_exp = np.array([23.0, 21.5, 20.8, 21.9, 22.4, 20.0, 16.4, 20.0,29.0, 34.8, 34.8, 36.8, 45.0, 48.1, 52.0, 55.4, 58.7])


# Fluid
air = matC.Fluid(eta=0)
half_space = HalfSpace(fluid=air)

# Material data from Villot et al. 2001

Lx = 1.3
Ly = 1.3

h_steel = 0.75e-3
h_wool = 30e-3
h_laminate = 3e-3

steel = matC.IsoMat(E=210e9, rho0=7850.0, nu=0.30, eta=0.03)
steel_plate = stPC.PlateProp(h_steel, steel)
steel_layer = iL.SolidLayer(steel_plate)
wool_skeleton = matC.IsoMat(E=0.4e6, rho0=90.0, nu=0.0, eta=0.18)
mineral_wool = matC.PoroElasticMat(solid_mat=wool_skeleton,flow_res=34e3,porosity=0.955,tortuosity=1.0,length_visc=40e-6,length_therm=80e-6,limp=False)
wool_layer = iL.PoroElasticLayer(mineral_wool, h_wool)
laminate = matC.IsoMat(E=0.6e9, rho0=1360.0, nu=0.15, eta=0.15)
laminate_plate = stPC.PlateProp(h_laminate, laminate)
laminate_layer = iL.SolidLayer(laminate_plate)
model = mds.TMmodel((steel_layer, wool_layer, laminate_layer))


n=50
frequencies = np.linspace(50, 4000, n)
omega_values = 2 * np.pi * frequencies
theta = np.linspace(0, np.deg2rad(89.9), 10)


#%%# Transfer Matrix Calculation
start_total = time.perf_counter()

def finite_transmission_diffuse(theta, tau_infinite, sigma_R):
    tau_finite = tau_infinite * sigma_R * np.cos(theta)
    numerator = integrate.simpson(tau_finite * np.sin(theta) * np.cos(theta), x=theta)
    denominator = integrate.simpson(np.sin(theta) * np.cos(theta), x=theta)
    return numerator / denominator

def transmission_loss(tau):
    return -10 * np.log10(tau)

# The calculations of the Villot and Allard methods are very time-consuming. You can comment on them to perform the simulation quickly.

results = {
    "Infinite": np.zeros(len(frequencies)),
    "Villot": np.zeros(len(frequencies)),
    "Allard": np.zeros(len(frequencies)),
    "Hopkins": np.zeros(len(frequencies))}

for i, omega in enumerate(omega_values):
    print(' Calculation frequency (',i+1,'/',n, ') = ',frequencies[i],' Hz')
    k0 = air.wavenumber(omega)
    tau_infinite = np.zeros(len(theta))
    sigma_villot = np.zeros(len(theta))
    sigma_allard = np.zeros(len(theta))
    sigma_hopkins = np.zeros(len(theta))

    for j, angle in enumerate(theta):
        kt = k0 * np.sin(angle)
        tau_infinite[j] = np.asarray(model.transmission_allard(omega, kt, fluids=(air, air), signal=False)).item()
        sigma_villot[j] = (half_space.averaged_geometrical_radiation_efficienty_villot(omega, angle, Lx, Ly))
        sigma_allard[j] = -1*half_space.averaged_geometrical_radiation_efficienty(omega, angle, Lx, Ly) *Lx*Ly
        sigma_hopkins[j] = (half_space.averaged_geometrical_radiation_efficienty_hopkins(omega, angle, Lx, Ly))
        
    tau_diffuse_infinite = model.transmission_diffuse(omega,theta_max=theta[-1],fluids=(air, air),signal=False,allard=True) 
    results["Infinite"][i] = np.asarray(tau_diffuse_infinite).item()
    results["Villot"][i] = finite_transmission_diffuse(theta, tau_infinite, sigma_villot)
    results["Allard"][i] = finite_transmission_diffuse(theta, tau_infinite, sigma_allard)
    results["Hopkins"][i] = finite_transmission_diffuse(theta, tau_infinite, sigma_hopkins)
    

TL = {name: transmission_loss(tau) for name, tau in results.items()}

##Timers
end_total = time.perf_counter()
total_time=end_total-start_total
print(f"Total execution time: {total_time:.2f} seconds")

#%% fig1 # Plot TL
plt.figure(figsize=(10, 6))
plt.plot(freq_exp, R_exp,marker='o',markeredgecolor='black',label='Experimental data Villot et al. 2001')
#plt.semilogx(frequencies, TL['Villot'],label='Villot' )
plt.semilogx(frequencies, TL['Infinite'],label='TMM' )
#plt.semilogx(frequencies, TL['Allard'],label='Allard' )
plt.semilogx(frequencies, TL['Hopkins'],label='Hopkins' )
plt.xlabel("Frequency (Hz)")
plt.ylabel("Transmission Loss (dB)")
plt.title("Finite Plate Transmission Loss Comparison")
plt.grid(True, which="both")
plt.legend()
plt.tight_layout()
plt.subplots_adjust(bottom=0.2)
plt.figtext(0.5, 0.05,f"Lx= {Lx:.2f} m, Ly= {Ly:.2f} m, n= {n} , kt=k0*sin(theta), Time= {total_time:.2f} s",ha="center",fontsize=10)
plt.show()

#%% fig2 # Plot TL difference
tau_hopkins = np.asarray(results["Hopkins"])
tau_allard = np.asarray(results["Allard"])
tau_villot = np.asarray(results["Villot"])
tau_tmm = np.asarray(results["Infinite"])

with np.errstate(divide="ignore", invalid="ignore"):
    diff_allard = (tau_allard - tau_hopkins) / tau_hopkins
    diff_villot = (tau_villot - tau_hopkins) / tau_hopkins
    diff_tmm = (tau_tmm - tau_hopkins) / tau_hopkins
fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogx(frequencies,diff_allard,marker="o",label="Allard / Hopkins")
ax.semilogx(frequencies,diff_villot,marker="o",label="Villot / Hopkins")
ax.semilogx(frequencies, diff_tmm,marker="o",label="TMM / Hopkins")

ax.axhline(0, color="black", linestyle="--", linewidth=1)
ax.set_xlabel("Frequency [Hz]")
ax.set_ylabel("(TL Method - TL Hopkins) / TL Hopkins")
ax.set_title("Relative Difference in Transmission Loss")
plt.subplots_adjust(bottom=0.5)
plt.ticklabel_format(axis='y', style='plain', useOffset=False)
ax.grid(True, which="both")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.2)
plt.figtext(0.5, 0.05,f"Lx= {Lx:.2f} m, Ly= {Ly:.2f} m, n= {n} , kt=k0*sin(theta), Time= {total_time:.2f} s",ha="center",fontsize=10)
plt.show()



