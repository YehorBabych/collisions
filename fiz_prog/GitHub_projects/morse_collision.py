
#this code calculates the turning point in collisions with Morse potential using SciPy numerical methods
#and plots the turning point as a function of the impact parameter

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
E_val = 0.006
def r_min_f(b):
    sol = root_scalar(term, args=(E_val, b), bracket=[1.0, 15.0])
    r_min = sol.root
    return r_min

b_val = np.linspace(0, 10, 500)
r_min = [r_min_f(b) for b in b_val]
plt.plot(b_val, r_min, color="blue") 
plt.xlabel("Impact parameter, b")
plt.ylabel("Turning point, $r_{min}$")
plt.text(7, 8, r"$r_{min}(b)$", color="blue")
plt.title("Dependence of the turning point on the impact parameter in Ar–Ar collisions using the Morse potential (classical treatment)")
plt.show()