
# Collisions

Projects and numerical simulations developed during my studies in Collision and Quantum Scattering Theory.
Most of the problems are based on *Quantum Molecular Collision Theory* by Millard H. Alexander.
The solutions are presented via graphs, but the code can be easily modified to output numerical values.

The project is conducted under the supervision by prof. dr Piotr Wcisło

## Technologies

* **Language:** Python 3.14
* **Calculations:** NumPy, SciPy
* **Visualisation:** Matplotlib


## Physical models and methods

* Eckhart barrier

$$V = \frac{V_0}{{\cosh(ax)}^2}$$

Used for analyzing quantum reflection and transmission through a potential barrier.

![Eckart barrier](fiz_prog/GitHub_projects/graphs/Eckhart_barrier.png)

* Morse potential

$$V(r) = D_e \left(1 - e^{-a(r - r_e)}\right)^2$$

Models interatomic interactions in $\text{Ar}-\text{Ar}$ collisions.

* Hard sphere potential

$$V(r) = \begin{cases} \infty, & r \le \sigma \\ 0, & r > \sigma \end{cases}$$

Represents the potential in particle collisions with a $180^\circ$ deflection angle.

* Numerov's method

$$\psi_{n+1} = \frac{2\left(1 - \frac{5h^2}{12} k^2_n\right) \psi_n - \left(1 + \frac{h^2}{12} k^2_{n-1}\right) \psi_{n-1}}{1 + \frac{h^2}{12} k^2_{n+1}}$$

Used for numerical integration of the Schrödinger equation in the Eckart potential barrier problem and for the radial part of the wave function.

