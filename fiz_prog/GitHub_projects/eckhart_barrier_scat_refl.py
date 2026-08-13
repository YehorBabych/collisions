import numpy as np
import matplotlib.pyplot as plt

a = 1
v_0 = 8e-4
m = 1822
h_l = 1

h = 0.02
x_min = -20
x_max = 20

x = np.arange(x_min, x_max+h, h)
V = v_0 / (np.cosh(a*x)**2)

energies = np.linspace(1e-5, 2e-3, 300)

R_values = []
S_values = []

for enrg in energies:

    k = np.sqrt((2*m*(enrg-V))/(h_l**2)+0j)
    k_infty = np.sqrt(2*m*enrg)
    psi = np.zeros(len(x), dtype = complex)
    psi[0]=np.exp(1j*k_infty*x[0])
    psi[1]=np.exp(1j*k_infty*x[1])

    for i in range(1, len(x)-1):
        psi[i+1]=((2-(5*(h**2)*(k[i]**2))/6)*psi[i]-(1+((h**2)*(k[i-1]**2)/12))*psi[i-1])/(1+((h**2)*(k[i+1]**2))/12)

    M = np.array([
        [np.exp(1j*k_infty*x[-2]), np.exp(-1j*k_infty*x[-2])],
        [np.exp(1j*k_infty*x[-1]), np.exp(-1j*k_infty*x[-1])]
    ])

    vec = np.array([psi[-2], psi[-1]])

    AB = np.linalg.solve(M, vec)

    A = AB[0]
    B = AB[1]

    R = -B/np.conj(A)
    S = A-(B*np.conj(B))/np.conj(A)

    R_mod = np.abs(R)**2
    S_mod = np.abs(S)**2

    R_values.append(R_mod)
    S_values.append(S_mod)

plt.xlabel("Energy")
plt.ylabel(r"$|R|^2(E)$ and $|S|^2(E)$")
plt.title("Reflection and scattering coefficients in the Eckhart's barrier problem")
plt.grid(True)
plt.plot(energies, R_values, color="blue")
plt.plot(energies, S_values, color="red")

plt.text(0.000105, 0.874, r"$|R|^2(E)$", color="blue")
plt.text(0.000105, 0.048, r"$|S|^2(E)$", color="red")
plt.show()