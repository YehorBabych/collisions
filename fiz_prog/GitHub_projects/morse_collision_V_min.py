
#this code calculates the turning point in collisions with Morse potential using SciPy numerical methods
#and plots the turning point as a function of the impact parameter for special energy E < V_eff_min

import numpy as np
from scipy.optimize import root_scalar
import matplotlib.pyplot as plt

r_e = 7.1053
bet = 0.89305
D_e = 4.456e-4

#function that returns the Morse potential for a given distance r
def vmorse(r):
    V = D_e*(np.exp(-2*bet*(r-r_e))-2*np.exp(-bet*(r-r_e)))
    return V

#function that returns the value of the term in the equation for the turning point
def term(r, E, b):
    val = 1-((b**2)/(r**2))-(vmorse(r)/E)
    return val

#function numerically counts the turning point for a given impact parameter b

def r_min_f(E, b):
    sol = root_scalar(term, args=(E, b), bracket=[1.0, 15.0])
    r_min = sol.root
    return r_min

b_val = np.linspace(0, 15, 700)

r_min_norm = [r_min_f(0.002, b) for b in b_val] #energy E > V_eff_min
r_min_less = [r_min_f(3e-4, b) for b in b_val] #energy E < V_eff_min

plt.plot(b_val, r_min_norm, color="blue") 
plt.plot(b_val, r_min_less, color="red") 
plt.xlabel("Impact parameter, b")
plt.ylabel("Turning point, $r_{min}$")
plt.text(7.7, 8, r"$E>V_{min}$", color="blue")
plt.text(4, 6.5, r"$E \leq V_{min}$", color="red")
plt.title("Dependence of the turning point on the impact parameter in Ar–Ar collisions using the Morse potential (classical treatment)")
plt.show()