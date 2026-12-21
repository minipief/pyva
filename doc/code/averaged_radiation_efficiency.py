# -*- coding: utf-8 -*-
"""
Created on Tue Dec  8 09:08:19 2026

@author: ah85yt3
"""
#%%# Imports
import numpy as np
import matplotlib.pyplot as plt
import time
import pyva.properties.materialClasses as matC
from pyva.systems.acousticRadiators import HalfSpace


#%%# Model parameters
plt.close('all')

# Fluid
air = matC.Fluid(eta=0)
half_space = HalfSpace(fluid=air)

# Plate dimensions [m]
Lx = 2
Ly = 1

# Frequencies [Hz]
n=10
#frequencies = np.logspace(10, 4, n)
frequencies = [100, 500, 1000 , 2000, 5000]
m=10

# Radiation angle [rad]
theta = np.linspace(0, np.pi, m)

#%% averaged_radiation_efficiency_Villot
start_total = time.perf_counter()
plt.figure(figsize=(9, 6))
i=w=angle=0

for frequency in frequencies:
    omega = 2 * np.pi * frequency
    sigma_villot = np.zeros_like(theta , dtype=float)
    i=i+1
    
    for w, angle in enumerate(theta):    
        print('Calculating Villot ','frequency (',i,'/',len(frequencies), ') = ',frequency,' rad/s' , "Theta (" ,w+1, '/' ,m, ') =', angle , "rad" )
        sigma_villot[w] = (half_space.averaged_geometrical_radiation_efficiency_villot(omega, angle, Lx, Ly))

    sigma_db_villot = 10 * np.log10(sigma_villot)
    plt.plot(theta, sigma_db_villot, label=f'{frequency} Hz')
    
reference = 1 / np.abs(np.cos(theta))
reference_db = 10 * np.log10(reference)

plt.plot(theta, reference_db, 'k--',label='abs(1/cos(theta))')

plt.xlabel('Radiation angle (rad)')
plt.ylabel('Radiation efficiency (dB)')
plt.title('averaged_radiation_efficiency_Villot')

plt.xlim(0, np.pi)
plt.ylim(-10, 15)
plt.grid(True)
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, m = {m}",ha="center",fontsize=10)
plt.legend()
plt.show()

#%% averaged_radiation_efficiency_Allard

plt.figure(figsize=(9, 6))
i=w=angle=0

for frequency in frequencies:
    omega = 2 * np.pi * frequency
    sigma_EQ_Allard = np.zeros_like(theta ,dtype=float)
    i=i+1

    for w, angle in enumerate(theta):
        
        print('Calculating Allard ','frequency (',i,'/', len(frequencies), ') = ',frequency,' rad/s' , "Theta (" ,w+1, '/' ,m, ') =', angle , "rad" )

        sigma_EQ_Allard[w] = half_space.averaged_geometrical_radiation_efficiency(omega, angle, Lx, Ly)

    sigma_db_EQ_Allard = 10 * np.log10(sigma_EQ_Allard)

    plt.plot(theta, sigma_db_EQ_Allard, label=f'{frequency} Hz')
    
reference = 1 / np.abs(np.cos(theta))
reference_db = 10 * np.log10(reference)

plt.plot(theta, reference_db, 'k--',label='abs(1/cos(theta))')

plt.xlabel('Radiation angle (rad)')
plt.ylabel('Radiation efficiency (dB)')
plt.title('averaged_radiation_efficiency_Allard')
plt.xlim(0, np.pi)
plt.ylim(-10, 10)
plt.grid(True)
plt.legend()
plt.show()


#%% averaged_radiation_efficiency_Bonfiglio

plt.figure(figsize=(9, 6))
sigma_db_Bonfiglio = sigma_Bonfiglio = np.zeros((len(frequencies), len(theta)))

for i, frequency in enumerate(frequencies):   
    omega = 2 * np.pi * frequency
    
    for w, angle in enumerate(theta):
        
        print('Calculating Bonfiglio ','frequency (',i+1,'/',len(frequencies), ') = ',frequency,' rad/s' , "Theta (" ,w+1, '/' ,m, ') =', angle , "rad" )
        sigma_Bonfiglio[i,w] = half_space.averaged_geometrical_radiation_efficiency_bonfiglio(omega, angle, Lx, Ly)

    sigma_db_Bonfiglio[i,:] = 10 * np.log10(sigma_Bonfiglio[i, :])

    plt.plot(theta, sigma_db_Bonfiglio[i,:], label=f'{frequency} Hz')
    
reference = 1 / np.abs(np.cos(theta))
reference_db = 10 * np.log10(reference)

plt.plot(theta, reference_db, 'k--',label='abs(1/cos(theta))')

plt.xlabel('Radiation angle (rad)')
plt.ylabel('Radiation efficiency (dB)')
plt.title('Averaged_radiation_efficiency_Bonfiglio')
plt.xlim(0, np.pi)
plt.ylim(-10, 10)
plt.grid(True)
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, m = {m}",ha="center",fontsize=10)
plt.legend()
plt.show()
#%% averaged_radiation_efficiency_Hopkins

plt.figure(figsize=(9, 6))
sigma_db_Hopkins = sigma_Hopkins = np.zeros((len(frequencies), len(theta)))

for i, frequency in enumerate(frequencies):   
    omega = 2 * np.pi * frequency
    
    for w, angle in enumerate(theta):
        
        print('Calculating Hopkins ','frequency (',i+1,'/',len(frequencies), ') = ',frequency,' rad/s' , "Theta (" ,w+1, '/' ,m, ') =', angle , "rad" )
        sigma_Hopkins[i,w] = half_space.averaged_geometrical_radiation_efficiency_hopkins(omega, angle, Lx, Ly)

    sigma_db_Hopkins[i,:] = 10 * np.log10(sigma_Hopkins[i, :])

    plt.plot(theta, sigma_db_Hopkins[i,:], label=f'{frequency} Hz')
    
reference = 1 / np.abs(np.cos(theta))
reference_db = 10 * np.log10(reference)

plt.plot(theta, reference_db, 'k--',label='abs(1/cos(theta))')

plt.xlabel('Radiation angle (rad)')
plt.ylabel('Radiation efficiency (dB)')
plt.title('Averaged_radiation_efficiency_Hopkins')
plt.xlim(0, np.pi)
plt.ylim(-10, 10)
plt.grid(True)
plt.subplots_adjust(bottom=0.25)
plt.figtext(0.5, 0.05,f"Lx = {Lx:.2f} m, Ly = {Ly:.2f} m, m = {m}",ha="center",fontsize=10)
plt.legend()
plt.show()


#%% Timers
end_total = time.perf_counter()
total_time=end_total-start_total
print(f"Total execution time: {total_time:.2f} seconds")