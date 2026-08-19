
#Code plots Morse, centrifugal and effective potentials for Ar-Ar scattering, for given quantum numbers

import numpy as np
import matplotlib.pyplot as plt

r = np.linspace(2.5, 15, 500)

#Morse potential

r_e = 7.1053
bet = 0.89305
D_e = 4.456e-4

V_morse = D_e*(np.exp(-2*bet*(r-r_e))-2*np.exp(-bet*(r-r_e)))

#centrifugal potential

mu = 39.948*1822.888486/2
l = 10

V_centr = l*(l+1)/(2*mu*(r**2))

#effective potential
V_eff = V_morse + V_centr

plt.plot(r, V_morse, color="blue")
plt.plot(r, V_centr, color="red")
plt.axhline(0, color="black", linestyle="--", linewidth=0.5)
plt.plot(r, V_eff, color="green")
plt.xlabel("Position, r")
plt.ylabel("Potential, V(r)")
plt.ylim(-0.0006, 0.0006)
plt.grid()
plt.title("Potential dependence on distance r for Ar-Ar scatterings classical treatment, l=10")
plt.text(3, 0.0003, r"$V_{centrifugal}$", color="red")
plt.text(8, -0.0004,r"$V_{Morse}$", color="blue")
plt.text(9, -0.0002,r"$V_{effective}$", color="green")
plt.show()
