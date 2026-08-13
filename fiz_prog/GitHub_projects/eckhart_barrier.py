
#this code shows the graph of the Eckhart barrier potential

import numpy as np
import matplotlib.pyplot as plt

a = 1
v_0 = 8e-4

h = 0.02
x_min = -20
x_max = 20

x = np.linspace(x_min, x_max, int((x_max-x_min)/h + 1))
V = v_0 / (np.cosh(a * x)) ** 2

plt.xlabel("position, x")
plt.ylabel(r"$potential, V(x)$")
plt.title("Eckhart barrier potential depedence on position. $v_0$ = 8e-4, a = 1")
plt.grid(True)
plt.plot(x, V, color="green")

plt.text(2, 0.0007, r"$V(x)$", color="green")
plt.show()
