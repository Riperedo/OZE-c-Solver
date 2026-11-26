# Rotational Invariant Representations for Dipolar Fluids

## Convention Used in This Solver

This codebase adopts the **Patey (1977) / Fries & Patey (1985) convention**, expanding the pair correlation function $h(12)$ in rotational invariants $\Phi^{mnl}(12)$:

$$h(12) = h^{000}(r) + h^{110}(r)\,\Phi^{110}(12) + h^{112}(r)\,\Phi^{112}(12) + \dots$$

where for dipolar particles:
- $\Phi^{000}(12) = 1$
- $\Phi^{110}(12) = \Delta(12) = \hat{s}_1 \cdot \hat{s}_2$
- $\Phi^{112}(12) = D(12) = 3(\hat{s}_1 \cdot \hat{r})(\hat{s}_2 \cdot \hat{r}) - (\hat{s}_1 \cdot \hat{s}_2)$

Consequently, the Patey radial coefficients $(h^{000}, h^{110}, h^{112})$ are numerically identical to Wertheim's $(h_s, h_\Delta, h_D)$.

---

## Ornstein-Zernike Equation in Fourier Space

Using the spherical Hankel transform convention $\tilde{f}^{mnl}(k) = 4\pi i^l \int_0^\infty r^2 f^{mnl}(r) j_l(kr)\,dr$, the indirect correlation projections $\tilde{\eta}^{mnl}(k) = \tilde{h}^{mnl}(k) - \tilde{c}^{mnl}(k)$ for Basis Set I ($000, 110, 112$) satisfy:

$$\tilde{\eta}^{000}(k) = \rho\,\tilde{c}^{000}(k)\,\tilde{h}^{000}(k)$$

$$\tilde{\eta}^{110}(k) = \frac{\rho}{3}\left[2\,\tilde{c}^{112}(k)\,\tilde{h}^{112}(k) + \tilde{c}^{110}(k)\,\tilde{h}^{110}(k)\right]$$

$$\tilde{\eta}^{112}(k) = \frac{\rho}{3}\left[\tilde{c}^{112}(k)\,\tilde{h}^{112}(k) + \tilde{c}^{112}(k)\,\tilde{h}^{110}(k) + \tilde{c}^{110}(k)\,\tilde{h}^{112}(k)\right]$$

---

## Blum $\chi$-Mode Decoupling (Basis Set I)

Defining the longitudinal ($\chi = 0$) and transverse ($\chi = 1$) combinations:

$$f^0(k) = \tilde{f}^{110}(k) + 2\,\tilde{f}^{112}(k), \qquad f^1(k) = \tilde{f}^{110}(k) - \tilde{f}^{112}(k)$$

direct substitution into the coupled equations above yields **two independent scalar OZ equations**, both with a minus sign in the denominator:

$$\tilde{\eta}^0(k) = \frac{\rho}{3}\,C^0(k)\,H^0(k) \implies H^0(k) = \frac{C^0(k)}{1 - \frac{\rho}{3} C^0(k)}, \qquad S^0(k) = \frac{1}{1 - \frac{\rho}{3} C^0(k)}$$

$$\tilde{\eta}^1(k) = \frac{\rho}{3}\,C^1(k)\,H^1(k) \implies H^1(k) = \frac{C^1(k)}{1 - \frac{\rho}{3} C^1(k)}, \qquad S^1(k) = \frac{1}{1 - \frac{\rho}{3} C^1(k)}$$

Note that because $\tilde{C}^{112}(0) = -\frac{4\pi}{3}\beta\mu^2 < 0$, the longitudinal combination $C^0(0)$ is negative ($S^0(0) < 1$), whereas the transverse combination $C^1(0)$ is positive ($S^1(0) > 1$), reproducing Wertheim's exact dielectric constant $\epsilon = S^1(0) / S^0(0) > 1$.

Inverse transformation back to Patey projections:

$$\tilde{H}^{110}(k) = \frac{H^0(k) + 2\,H^1(k)}{3}, \qquad \tilde{H}^{112}(k) = \frac{H^0(k) - H^1(k)}{3}$$

$$S^{110}(k) = \frac{S^0(k) + 2\,S^1(k)}{3}, \qquad S^{112}(k) = \frac{S^0(k) - S^1(k)}{3}$$

For Basis Set II (Mode 2, $m, n \le 2$), the solver generalizes this decoupling in `src/solver_mode2.c` across blocks $\chi = 0, 1, 2$, accounting for the Wigner $3\text{-}j$ parity $(-1)^\chi$ in both the forward transform and the matrix inversion.

---

## Generalized Even-Parity Rotational-Invariant Basis (`src/basis_nonspherical.c`)

For centrosymmetric uniaxial particles such as hard ellipsoids of revolution (Potential 17; Talbot, Perera & Patey 1990), all indices $(m, n, l)$ are even and satisfy particle-exchange symmetry $f^{mnl}(r) = f^{nml}(r)$. The module `src/basis_nonspherical.c` automates channel enumeration up to $m, n \le 8, l \le 12$ (e.g., 29 unique / 43 full channels at $m, n \le 6, l \le 10$):

$$F_{mn,\chi}(k) = \sum_{l=|m-n|}^{m+n} \begin{pmatrix} m & n & l \\ \chi & -\chi & 0 \end{pmatrix} \tilde{F}^{mnl}(k), \qquad \left[\mathbf{I} - (-1)^\chi \rho\,\tilde{\mathbf{C}}_\chi(k)\right]\tilde{\mathbf{H}}_\chi(k) = \tilde{\mathbf{C}}_\chi(k)$$

for all $\chi = 0, 1, \dots, m_{\max}$, with exact inverse Blum transform:

$$\tilde{F}^{mnl}(k) = (2l + 1) \sum_{\chi=0}^{\min(m,n)} (2 - \delta_{\chi,0}) \begin{pmatrix} m & n & l \\ \chi & -\chi & 0 \end{pmatrix} F_{mn,\chi}(k).$$

---

## References

- Wertheim, M. S. (1971). *J. Chem. Phys.*, **55**, 4291.
- Blum, L. & Torruella, A. J. (1972). *J. Chem. Phys.*, **56**, 303.
- Patey, G. N. (1977). *Mol. Phys.*, **34**, 427.
- Fries, P. H. & Patey, G. N. (1985). *J. Chem. Phys.*, **82**, 429.
- Gray, C. G. & Gubbins, K. E. (1984). *Theory of Molecular Fluids*, Vol. 1. Oxford.
- Talbot, J., Perera, A., & Patey, G. N. (1990). *Mol. Phys.*, **70**(2), 285–297.
