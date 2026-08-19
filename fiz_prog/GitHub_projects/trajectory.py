
#Code plots trajectory of Ar-Ar collision with Morse potential using classical treatment.
#The trajectory shows the relative motion of the two atoms in the center-of-mass frame, with the origin at the center of mass.
#The trajectory is calculated by numerically solving the equations of motion for the system, 
#which are derived from Newton's second law and the Morse potential. 

import numpy as np
from scipy.optimize import root_scalar
from scipy.integrate import quad, solve_ivp
import matplotlib.pyplot as plt

r_e = 7.1053
bet = 0.89305
D_e = 4.456e-4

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

#counts the derivative of the Morse potential with respect to r
def dvdr(r):
    dvdr = 2*bet*D_e*(np.exp(-bet*(r-r_e))-np.exp(-2*bet*(r-r_e))) #comes from analytical differentiation of the Morse potential
    return dvdr

mu = 39.948*1822.888486/2
E_val = 4.456e-4
b_val = 10.3799450113

r_0 = 15


#equations of motion for the Ar-Ar collision with Morse potential in polar coordinates
def equations(t, y, E, b):
    r = y[0]
    vr = y[1]
    phi = y[2]

    drdt = vr
    dv_rdt = (2*E*b**2)/(mu*r**3) - dvdr(r)/mu
    dphidt = b*np.sqrt(2*E/mu)/(r**2)
    
    return [drdt, dv_rdt, dphidt]

y_0 = np.array([r_0, -np.sqrt((2/mu)*(E_val-vmorse(r_0)-(b_val**2)*E_val/(r_0**2))), 0])

t = np.linspace(0, 6000000, 6000000)

#nummerically solves the equations of motion 
sol = solve_ivp(equations, (t[0], t[-1]), y_0, args=(E_val, b_val), t_eval=t, rtol=1e-9, atol=1e-12)

x = sol.y[0]*np.cos(sol.y[2])
y = sol.y[0]*np.sin(sol.y[2])

plt.plot(x, y)
plt.xlabel("x (a.u.)")
plt.ylabel("y (a.u.)")
plt.title(f"Trajectory of Ar-Ar collision with Morse potential, E = {E_val}, b = {b_val}")
plt.grid()
plt.show()