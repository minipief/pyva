
#%%# Imports
import numpy as np
import matplotlib.pyplot as plt
import pyva.properties.materialClasses as matC
import pyva.properties.structuralPropertyClasses as stPC
import time

from pyva.systems.acousticRadiators import BendingWaveRadiator
from pyva.systems.acousticRadiators import HalfSpace


#%% Model parameters
start_total = time.perf_counter()

air = matC.Fluid()
aluminum = matC.IsoMat(E=69e9,rho0=2700,nu=0.3)
Lx, Ly = 0.75, 0.45
rho0 = matC.Fluid().rho0
plate = stPC.PlateProp(thickness=0.005,material=aluminum)

n=10
omega = 2 * np.pi * np.logspace(1, 4, n)
frequencies = omega/ (2*np.pi)
bending  = BendingWaveRadiator(fluid= air)
half_space = HalfSpace(fluid=air)


# Corresponding wavenumber
k0 = matC.Fluid().wavenumber(omega)
kt = plate.wavenumber_B(omega)
theha=np.deg2rad(45)
kx=kt*np.sin(theha)
ky=kt*np.cos(theha)

#%% Calculating Averaged_geometrical_radiation_efficienty
start_total = time.perf_counter()

def radiation_efficiency_db(sigma):
    sigma_db = 10 * np.log10(sigma)
    return sigma_db

results = {
    "Leppington": np.zeros(len(omega)),
    "Villot": np.zeros(len(omega)),
    "Allard": np.zeros(len(omega)),
    "Hopkins": np.zeros(len(omega)),
    "Bonfiglio": np.zeros(len(omega))}

sigma_leppington = np.zeros(len(omega))
sigma_villot = np.zeros(len(omega))
sigma_allard = np.zeros(len(omega))
sigma_hopkins = np.zeros(len(omega))
sigma_bonfiglio = np.zeros(len(omega))

for i, w in enumerate(omega):
        print(' Calculation frequency (',i+1,'/',n, ') = ',frequencies[i],' Hz')
        sigma_leppington[i] = np.asarray(half_space.radiation_efficiency_leppington(np.atleast_1d(w),np.atleast_1d(kx[i]),np.atleast_1d(ky[i]),Lx,Ly,simple_muGT1=True)).item()
        sigma_villot[i] = (bending.averaged_geometrical_radiation_efficiency_villot(w, kt[i], Lx, Ly))
        sigma_allard[i] = bending .averaged_geometrical_radiation_efficiency(w, kt[i], Lx, Ly)
        sigma_hopkins[i] = (bending .averaged_geometrical_radiation_efficiency_hopkins(w, kt[i], Lx, Ly))
        sigma_bonfiglio[i] = (bending .averaged_geometrical_radiation_efficiency_bonfiglio(w, kt[i], Lx, Ly))

results["Leppington"] = radiation_efficiency_db(sigma_leppington)
results["Villot"] = radiation_efficiency_db(sigma_villot)
results["Allard"] = radiation_efficiency_db(sigma_allard)
results["Hopkins"] = radiation_efficiency_db(sigma_hopkins)
results["Bonfiglio"] = radiation_efficiency_db(sigma_bonfiglio)

##Timers
end_total = time.perf_counter()
total_time=end_total-start_total
print(f"Total execution time: {total_time:.2f} seconds")

#%% fig1 # Plot radiation efficiency
fig, ax = plt.subplots(figsize=(9, 5))
ax.set_title("Radiation Efficiency")
ax.set(xlabel="Frequnecy (Hz)", ylabel="Radiation Efficiency Factor")
ax.semilogx(frequencies, sigma_leppington,marker='o', label="Leppington")
ax.semilogx(frequencies, sigma_villot,marker='o', label="villot")
ax.semilogx(frequencies,sigma_allard ,marker='o',label="Allard")
ax.semilogx(frequencies,sigma_bonfiglio ,marker='o',label="Bonfiglio")
#ax.semilogx(frequnecy, ratio, linestyle='--', label='kt / k0')
ax.grid(True, which="both")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, n = {n} ",ha="center",fontsize=10)
#plt.ylim(-50, 50)
plt.show()



#%% fig2 # Plot radiation efficiency in dB
fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogx(frequencies,results["Leppington"],marker='o',label="Leppington")
ax.semilogx(frequencies,results["Villot"],marker='o',label="Villot")
ax.semilogx(frequencies,results["Allard"],marker='o',label="Allard")
ax.semilogx(frequencies,results["Bonfiglio"],marker='o',label="Bonfiglio")
ax.semilogx(frequencies,results["Hopkins"],marker='o',label="Hopkins")
#ax.semilogx(frequnecy, ratio, linestyle='--', label='kt / k0')
ax.set_xlabel("Frequency [Hz]")
ax.set_ylabel("Radiation Efficiency [dB]")
ax.set_title("Radiation Efficiency")
ax.grid(True, which="both")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, n = {n}",ha="center",fontsize=10)
#plt.ylim(-50, 50)
plt.show()

#%% fig3 # Plot Sigma difference

fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogx(frequencies,(sigma_leppington-sigma_hopkins)/sigma_hopkins ,marker='o',label="Leppington/Hopkins")
ax.semilogx(frequencies,(sigma_villot - sigma_hopkins)/sigma_hopkins,marker='o',label="Villot/Hopkins")
ax.semilogx(frequencies,(sigma_allard - sigma_hopkins)/sigma_hopkins,marker='o',label="Allard/Hopkins")
ax.semilogx(frequencies,(sigma_bonfiglio - sigma_hopkins)/sigma_hopkins,marker='o',label="Bonfiglio/Hopkins")
ax.set_xlabel("Frequency [Hz]")
ax.set_ylabel("(RE Hopkins- Re Methode) / RE Hopkins")
ax.set_title("Radiation efficiency Comparison")
ax.grid(True, which="both")
ax.legend()
ax.axhline(0, color="black", linestyle="--", linewidth=1)
fig.tight_layout()
plt.subplots_adjust(bottom=0.2)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, n = {n}",ha="center",fontsize=10)
#plt.ylim(-50, 50)
plt.show()
