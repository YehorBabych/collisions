
#code shows the dependence of deflection angle \theta on the impact parameter b
#for Morse potential in Ar-Ar collisions for special energy E < V_eff_min

import numpy as np
from scipy.optimize import root_scalar
from scipy.integrate import quad
import matplotlib.pyplot as plt

r_e = 7.1053
bet = 0.89305
D_e = 4.456e-4

def vmorse(r):
    V = D_e*(np.exp(-2*bet*(r-r_e))-2*np.exp(-bet*(r-r_e)))
    return V

def term(r, E, b):
    val = 1-((b**2)/(r**2))-(vmorse(r)/E)
    return val


def r_min_f(E, b):
    sol = root_scalar(term, args=(E, b), bracket=[1.0, 15.0])
    r_min = sol.root
    return r_min

def integrand(r, E, b):
    return (r**(-2))*((1-(b**2)/(r**2)-vmorse(r)/E)**(-0.5))

def integration(E, b):
    return quad(integrand, r_min_f(E, b), np.inf, args=(E, b))[0]

b_val = np.linspace(0, 15, 700)
Theta_val_norm = [np.degrees(np.pi - 2*b*integration(0.006, b)) for b in b_val] #E > V_min
plt.plot(b_val, Theta_val_norm, color="blue") 

Theta_val_less = [np.degrees(np.pi - 2*b*integration(3e-4, b)) for b in b_val] #E < V_min
plt.plot(b_val, Theta_val_less, color="red") 

plt.xlabel("Impact parameter, b")
plt.ylabel(r"Deflection angle, $\Theta$")
plt.text(5, 5, r"$E>V_{min}$", color="blue")
plt.text(5, 100, r"$E<V_{min}$", color="red")
plt.title("Dependence of the deflection angle on the impact parameter in Ar–Ar collisions using the Morse potential (classical treatment)")
plt.show()