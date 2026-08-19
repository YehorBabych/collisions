
#code plots quantum phase shift for different orbital angular momenta for Ar-Ar scattering with Morse potential

import numpy as np
from scipy.special import spherical_jn, spherical_yn
import matplotlib.pyplot as plt

#array of positions r, from r_min to r_max with step h

h = 0.02
r_min = 5.5
r_max = 25

r = np.arange(r_min, r_max+h, h)

#array of Morse potential values for all positions r

r_e = 7.1053
bet = 0.89305
D_e = 4.456e-4

V = D_e*(np.exp(-2*bet*(r-r_e))-2*np.exp(-bet*(r-r_e)))

#R is calculated using Numerov's method, and then the phase shift is calculated from the asymptotic behavior of the wave function. The phase shift is stored in the array delt for each orbital angular momentum l. Finally, the phase shifts are plotted against l.

E = 0.0005
mu = 39.948*1822.888486/2

l = np.arange(0, 100, 1)
delt = np.zeros(len(l))  

for l_val in l:
    
    k2 = 2*mu*(E - V) - l_val*(l_val+1)/r**2
    kappa0 = np.sqrt(2*mu*(V[0]-E) + l_val*(l_val+1)/r[0]**2)

    R = np.zeros(len(r), dtype = complex)
    R[0]=1e-10
    R[1]=(1+kappa0*h)*(1e-10) #tu może być +-

    for i in range(1, len(r)-1):
        R[i+1]=((2-(5*(h**2)*k2[i])/6)*R[i]-(1+((h**2)*k2[i-1]/12))*R[i-1])/(1+((h**2)*k2[i+1])/12)

    k = np.sqrt(2*mu*E)
    x = k * r

    j_hat = x * spherical_jn(l_val, x)
    y_hat = x * spherical_yn(l_val, x)

    M = np.array([
        [j_hat[-1], y_hat[-1]],
        [j_hat[-2], y_hat[-2]]
    ])

    vec = np.array([k*R[-1], k*R[-2]])

    AB = np.linalg.solve(M, vec)

    norm = np.sqrt(AB[0]**2 + AB[1]**2)

    AB /= norm

    delt[l_val] = np.arctan(AB[1]/AB[0])

plt.plot(l, delt, color="blue")
plt.xlabel("Orbital angular momentum l")
plt.ylabel(r"Phase shift $\delta_l$")
plt.title("Quantum phase shifts for different orbital angular momenta")
plt.grid(True)
plt.show()
