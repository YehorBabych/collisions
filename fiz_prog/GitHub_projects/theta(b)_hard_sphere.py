import numpy as np
from scipy.optimize import root_scalar
from scipy.integrate import quad
import matplotlib.pyplot as plt

x = np.linspace(0, 1, 200)
thera = np.degrees(2*np.arcsin(x))

plt.plot(x, thera, color="blue") 
plt.xlabel("Reduced impact parameter, x")
plt.ylabel("Scattering angle, $\Theta$")
plt.text(0.3, 65, r"$\Theta(x)$", color="blue")
plt.title(r"Dependence of the scattering angle on the reduced impact parameter x = $\frac{b}{\sigma}$ in Ar–Ar collisions" "\n" "using the hard sphere potential (classical treatment)")
plt.show()