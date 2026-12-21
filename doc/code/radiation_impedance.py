#%%# Imports
import numpy as np
import matplotlib.pyplot as plt
import pyva.properties.materialClasses as matC
from pyva.systems.acousticRadiators import HalfSpace


#%%# Model parameters


air = matC.Fluid()
Lx, Ly = 0.75, 0.5
thata_deg=60.0
theta = np.deg2rad(thata_deg)

#phi = np.deg2rad(0.0)
rho0 = matC.Fluid().rho0

# Start with X; set to XXXXX after confirming runtime and results.
n=10
omega = 2 * np.pi * np.logspace(1, 3, n)
frequencies = omega/ (2*np.pi)
k0 = matC.Fluid().wavenumber(omega)
kt = k0*np.sin(theta)
radiator = HalfSpace(fluid=matC.Fluid())
sigma_R_EQ12_15 = np.zeros_like(omega)



#%% Calculating averaged_geometrical_radiation_efficienty ARI_Allard

sigma_R_Allard = np.zeros_like(omega)    
i= w= 0

for i, w in enumerate(omega):
    print('Calculating Allard','Omega (',i+1,'/',n, ') = ',w,' rad/s')
    sigma_R_Allard[i] = radiator.averaged_geometrical_radiation_efficiency(w, theta, Lx, Ly)
print ('----------------------')
  

#%% radiation_impedance_Bonfiglio


Z_Bonfiglio = np.zeros_like(omega) 
i= w= 0

for i, w in enumerate(omega):
    print('Calculating Bonfiglio','Omega (',i+1,'/',n, ') = ',w,' rad/s')
    Z_Bonfiglio[i] = radiator.averaged_geometrical_radiation_efficiency_bonfiglio(w, theta, Lx, Ly)
sigma_R_Bonfiglio = Z_Bonfiglio.real 

print ('----------------------')


#%% averaged_radiation_efficiency_Villot

sigma_R_villot = np.zeros_like(omega) 
i= w= 0

for i, w in enumerate(omega):
    print('Calculating villot','Omega (',i+1,'/',n, ') = ',w,' rad/s')
    sigma_R_villot[i] = radiator.averaged_geometrical_radiation_efficiency_villot(w, theta, Lx, Ly)
    
print ('----------------------')



#%% averaged_radiation_efficiency_Hopkins

sigma_R_Hopkins = np.zeros_like(omega) 
i=  0

for i  in range(len(omega)):
    print('ARI_Hopkins','Omega (',i+1,'/',n, ') = ',omega[i],' rad/s')
    sigma_R_Hopkins[i] = radiator.averaged_geometrical_radiation_efficiency_hopkins(omega[i], theta, Lx, Ly)
    
print ('----------------------')

#%% Convert radiation efficiency to decibels
def radiation_efficiency_db(sigma):
    sigma_db = 10 * np.log10(sigma)
    return sigma_db


sigma_Allard_db = radiation_efficiency_db(sigma_R_Allard)
sigma_villot_db = radiation_efficiency_db(sigma_R_villot)
sigma_Bonfiglio_db = radiation_efficiency_db(sigma_R_Bonfiglio)
sigma_Hopkins_db = radiation_efficiency_db(sigma_R_Hopkins)

#%% fig1
fig, ax = plt.subplots(figsize=(9, 5))
ax.set(xlabel="Frequnecy (Hz)", ylabel="Radiation Efficiency Factor")
ax.semilogx(frequencies, sigma_R_Allard,marker='o', label="Allard")
ax.semilogx(frequencies, sigma_R_villot,marker='o', label="Villot")
ax.semilogx(frequencies, sigma_R_Bonfiglio,marker='o', label="Bonfiglio")
ax.semilogx(frequencies, sigma_R_Hopkins,marker='o', label="Hopkins")
ax.grid(True, which="both")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, Theta={thata_deg} degree, n = {n}",ha="center",fontsize=10)
plt.show()
#%% fig2 # Plot radiation efficiency in dB
fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogx(frequencies,sigma_Allard_db,label="Allard")
ax.semilogx(frequencies,sigma_villot_db,marker='o',label="Villot")
ax.semilogx(frequencies,sigma_Bonfiglio_db,marker='o',label="Bonfiglio")
ax.semilogx(frequencies, sigma_Hopkins_db,marker='o', label="Hopkins")
ax.set_xlabel("Frequency [Hz]")
ax.set_ylabel("Radiation Efficiency [dB]")
ax.set_title("Radiation Efficiency Comparison")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, Theta={thata_deg} degree, n = {n}",ha="center",fontsize=10)
ax.grid(True, which="both", alpha=0.4)
plt.show()

#%% fig3 # Plot Sigma difference
fig, ax = plt.subplots(figsize=(9, 5))
ax.semilogx(frequencies,(sigma_R_Allard-sigma_R_Hopkins)/sigma_R_Hopkins ,marker='o',label="Allard / Hopkins")
ax.semilogx(frequencies,(sigma_R_Hopkins - sigma_R_villot)/sigma_R_Hopkins,marker='o',label="Villot / Hopkins")
ax.semilogx(frequencies,(sigma_R_Bonfiglio - sigma_R_villot)/sigma_R_Hopkins,marker='o',label="Bonfiglio / Hopkins")
#ax.semilogx(frequnecy, ratio, linestyle='--', label='kt / k0')
ax.set_xlabel("Frequency [Hz]")
ax.set_ylabel("(Hopkins- Andere Methode) / Hopkins")
ax.set_title("Hopkinsa vs Andere Methoden")
ax.axhline(0, color="black", linestyle="--", linewidth=1)
ax.grid(True, which="both")
ax.legend()
fig.tight_layout()
plt.subplots_adjust(bottom=0.2)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, Theta={thata_deg} degree, n = {n}",ha="center",fontsize=10)
#plt.ylim(-50, 50)
plt.show()
