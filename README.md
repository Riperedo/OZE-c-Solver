# OZE_c_solver: Ornstein-Zernike Equation Solver

[![CI](https://github.com/Riperedo/OZE-c-Solver/actions/workflows/ci.yml/badge.svg)](https://github.com/Riperedo/OZE-c-Solver/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Language: C](https://img.shields.io/badge/Language-C99-orange.svg)](https://en.wikipedia.org/wiki/C99)

A high-performance, reentrant C99 solver for the **Ornstein-Zernike (OZ) integral equation** in classical and colloidal statistical mechanics. It computes total correlation functions $h(r)$, direct correlation functions $c(r)$, indirect correlation functions $\gamma(r) = h(r) - c(r)$, radial distribution functions $g(r)$, and static structure factors $S(k)$.

The package supports standard isotropic simple fluids, **dipolar hard-sphere** fluids using rotational invariant projections in Blum's $\chi$-space for both Basis Set I (Mode 1: $000, 110, 112$) and Basis Set II (Mode 2: $000, 110, 112, 022, 202, 220, 222, 224$), and **hard ellipsoids of revolution** (Potential 17) via a generalized even-parity rotational-invariant engine up to $m, n \le 8, l \le 12$ (29 unique / 43 full channels at the Talbot, Perera & Patey 1990 $m,n \le 6, l \le 10$ truncation).

---

## Key Features

- **Isotropic Closures (Single-Pass, Reentrant C99)**:
  - **PY** (Percus-Yevick)
  - **HNC** (Hypernetted-Chain)
  - **RY** (Rogers-Young with virial/compressibility thermodynamic self-consistency and hard-core contact virial support)
- **Non-Spherical Dipolar Closures (Mode 1 & Mode 2)**:
  - **MSA** (Mean Spherical Approximation, Blum & Wertheim formulation)
  - **LHNC / RLHNC** (Linearized / Reference Linearized Hypernetted-Chain)
  - **QHNC** (Quadratic Hypernetted-Chain with Wigner $9\text{-}j$ tensor couplings)
  - **RHNC** (Reference Hypernetted-Chain with selectable Percus-Yevick or Verlet-Weis 1972 hard-sphere reference)
- **Non-Spherical Hard Ellipsoids of Revolution (Potential 17, Generalized Basis up to $m,n \le 8, l \le 12$)**:
  - **PY** and **HNC** closures via 16x symmetry-reduced separable Gauss-Legendre angular quadrature and exact convex-body contact distance evaluation
  - Arbitrary even spherical Bessel Hankel transforms up to $l = 12$ and decoupled symmetric Blum $\chi$-block $k$-space OZ inversion
  - Exact contact-virial pressure $Z_v$, isothermal compressibility $1/S^{000}(0)$, and nematic orientational stability diagnostics ($D_2, g_2, \tilde{C}^{mm0}(0)$)
- **Numerical Performance & Robustness**:
  - Full IEEE-754 double-precision fast sine transforms ($O(N \log N)$)
  - Shared Walker-Ni Anderson mixing ($M = 4$) with scale-invariant Tikhonov regularization and damped Picard fallback
  - Exact $O(N \log N)$ DST for $l=0$ channels + symmetric single-matrix BLAS (`cblas_dgemv`) for $l=2, 4$, plus optional `--fast-hankel` $O(N \log N)$ Fries-Patey recursion ($O(N)$ RAM)
  - Automatic pole-avoiding geometric temperature continuation (`--ramp`) for strongly coupled dipolar regimes ($y > 0.65$)
  - Warm-start support via `--init-gamma` (isotropic) and `--init-sk` (Mode 1 dipolar)
- **Verification & Academic Benchmark Pipelines**:
  - Automated C unit test suite (`make test-unit`), ASan/UBSan target (`make asan`), and quantitative physics validation (`make test-physics`)
  - Automated academic benchmark suites and LaTeX report generators (`make py-all`, `make mc-all`, `make benchmark-all`, `make report`)

---

## Requirements & Dependencies

- **C Compiler**: GCC ($\ge 9.0$) or Clang with C99 support (optional OpenMP via `make OPENMP=1`)
- **Scientific Libraries**: [GNU Scientific Library (GSL)](https://www.gnu.org/software/gsl/) (includes `gsl_cblas`)
- **Python / Plotting** (Optional, for validation and benchmark reports): Python 3.8+, NumPy, Matplotlib, Gnuplot, pdfLaTeX

### Installing Dependencies

```bash
# Ubuntu / Debian
sudo apt-get update
sudo apt-get install -y gcc libgsl-dev python3 python3-numpy python3-matplotlib gnuplot texlive-latex-base texlive-latex-extra

# Fedora / RHEL
sudo dnf install -y gcc gsl-devel python3 python3-numpy python3-matplotlib gnuplot texlive-scheme-basic

# macOS (Homebrew)
brew install gcc gsl python gnuplot
```

---

## Quick Start

### 1. Compilation
```bash
make clean
make              # Standard optimized build (-std=c99 -Wall -Wextra -O2)
make OPENMP=1     # Optional OpenMP-accelerated kernel initialization
make asan         # AddressSanitizer + UndefinedBehaviorSanitizer build
```

### 2. Running Verification Tests
```bash
make test-all     # Runs C unit tests, spherical, Mode 1, Mode 2, and quantitative physics tests
```

---

## Command-Line Interface (CLI)

```bash
./build/facdes_solver --closure <CLOSURE> --potential <ID> [OPTIONS]
```

### Core CLI Arguments

| Argument | Type | Description | Example |
| :--- | :--- | :--- | :--- |
| `--closure` | `string` | Closure relation (`PY`, `HNC`, `RY`, `MSA`, `LHNC`, `RLHNC`, `QHNC`, `RHNC`) | `RHNC` |
| `--potential` | `int` | Interaction potential ID (`1` to `17`) | `14` |
| `--volfactor` | `double` | Packing fraction $\eta = \frac{\pi}{6} \rho \sigma^3$ | `0.418879` |
| `--temp` | `double` | Reduced temperature $T^*$ | `1.0` |
| `--nodes` | `int` | Radial discretization nodes $N$ (must be a power of 2 for isotropic and `--fast-hankel`) | `4096` |
| `--knodes` | `int` | Fourier output nodes (optional for potentials 14 and 15) | `1024` |

### Optional & Advanced Flags

| Flag | Type | Description | Default |
| :--- | :--- | :--- | :--- |
| `--dipole` | `double` | Reduced dipole moment $\mu^*$ (required for potentials 14 and 15) | `0.0` |
| `--rmax` | `double` | Radial cutoff domain $r_{\max} / \sigma$ | `15.0` (dipolar) / `40.0` (isotropic) |
| `--output-dir`, `--out` | `string` | Output directory (created recursively if missing) | `output` |
| `--gamma`, `--save-gamma` | flag | Export indirect correlation function $\gamma(r)$ profiles | Disabled |
| `--thermo` | flag | Compute and export thermodynamic summary (`*_thermo.dat`) | Disabled |
| `--init-gamma` | `string` | Prior $\gamma(r)$ `.dat` seed for isotropic warm-start | None |
| `--init-sk` | `string` | Analytical/prior $S(k)$ `.dat` seed (`k S000 S110 S112`) for Mode 1 warm-start | None |
| `--ramp` | flag | Enable geometric temperature continuation annealing (auto-enabled when $y > 0.65$) | Auto when $y > 0.65$ |
| `--temp-start` | `double` | Initial high temperature for continuation annealing | $2 T^*$ (or $T^* y / 0.5$) |
| `--temp-steps` | `int` | Number of intermediate continuation stages | `10` |
| `--hs-ref` | `py\|vw` | Hard-sphere reference model: Percus-Yevick (`py`) or Verlet-Weis 1972 (`vw`) | `py` (Mode 1) / `vw` (Mode 2) |
| `--fast-hankel` | flag | $O(N \log N)$ Fries-Patey DST Hankel backend ($O(N)$ RAM, requires $N = 2^p$) | Disabled (BLAS matrix) |
| `--tol` | `double` | Convergence tolerance override | `1e-4` (iso) / `1e-6` (dipolar) |
| `--max-iter` | `int` | Maximum iteration count override | `5000` (iso) / `800`–`1000` (dipolar) |
| `--mix` | `double` | Picard/Anderson mixing factor $\alpha \in (0, 1]$ | Adaptive |
| `--kmax` | `double` | Maximum $k$ for interpolated Fourier grid | $15\pi \approx 47.1239$ |
| `--lambda_a` | `double` | Attractive / potential range / power exponent parameter | `0.0` |
| `--lambda_r` | `double` | Repulsive / screening / smoothness parameter | `0.0` |
| `--temp2` | `double` | Secondary temperature / shoulder width | `1.0` |
| `--aspect-ratio`, `--kappa` | `double` | Ellipsoid aspect ratio $a/b$ ($>1$ prolate, $<1$ oblate, Potential 17) | `3.0` |
| `--rho-cp` | `double` | Close-packing reduced density $\rho/\rho_{\text{cp}}$ (Potential 17) | `0.5` |
| `--mmax`, `--lmax` | `int` | Even rotational-invariant basis cutoffs $m,n \le m_{\max}$, $l \le l_{\max}$ (Potential 17) | `6`, `10` |
| `--quad-theta`, `--quad-phi` | `int` | Half-range polar and azimuthal angular quadrature nodes (Potential 17) | `32`, `48` |
| `--rho-steps` | `int` | Density continuation steps for high-density ellipsoids (Potential 17) | Auto |
| `--help-potential` | `int` | Display detailed parameter help for potential `<ID>` | None |

---

## Interaction Potentials Catalog

| ID | Potential Name | Functional Form / Physics |
| :-: | :--- | :--- |
| **1** | Inverse Power Law (IPL) | $\beta U(r) = (1/T^*) (\sigma / r)^\lambda$ |
| **2** | Truncated Lennard-Jones | Repulsive WCA LJ truncated at minimum |
| **3** | Truncated Lennard-Jones 2 | Shifted LJ potential with minimum at $r=\sigma$ |
| **4** | Double Yukawa | Hard core + Attractive & Repulsive Yukawa |
| **5** | Attractive Yukawa | Hard core + $-(1/T^*) \frac{\exp[-\lambda (r-\sigma)]}{r/\sigma}$ |
| **6** | Repulsive Yukawa | Hard core + $(1/T^*) \frac{\exp[-\lambda (r-\sigma)]}{r/\sigma}$ |
| **7** | Hard Sphere (HS) | $U(r) = \infty$ ($r < \sigma$), $0$ ($r \ge \sigma$) |
| **8** | Square Shoulder | Hard core + step barrier for $\sigma \le r \le T_2$ |
| **9** | Down-Hill Potential | Hard core + linearly decreasing repulsive shoulder |
| **10** | Gaussian Core Model | $\beta U(r) = (1/T^*) \exp(-(r/\sigma)^2)$ |
| **11** | Linear Ramp | Hard core + linearly decreasing ramp ($\sigma \le r \le 1.56\sigma$) |
| **12** | Soft-Core Power Step | $\beta U(r) = (1/T^*) (1 - r/\sigma)^n$ ($r < \sigma$) |
| **13** | Hertzian Soft Spheres | $\beta U(r) = (1/T^*) (1 - r/\sigma)^{5/2}$ ($r < \sigma$) |
| **14** | **Dipolar Hard Spheres (Mode 1)** | Hard cores + point dipoles ($000, 110, 112$) |
| **15** | **DHS Extended (Mode 2)** | Hard cores + point dipoles up to $m, n \le 2$ (8 projections) |
| **16** | Soft Shoulder | Hard core + $\frac{1}{2T^*}[1 - \tanh(\alpha(r - \lambda))]$ ($r \ge \sigma$) |
| **17** | **Hard Ellipsoids of Revolution** | Hard convex uniaxial cores ($a/b$, prolate/oblate, $m,n \le 8, l \le 12$) |

---

## Output Files

All outputs are written to the directory specified by `--output-dir` (default: `output/`):

- **Isotropic fluids (Potentials 1–13, 16)**:
  - `<out>/<CLOSURE>_SdeK.dat`: Static structure factor $S(k)$ (`k  S(k)`).
  - `<out>/<CLOSURE>_GdeR.dat`: Radial distribution function $g(r)$ (`r  g(r)`).
  - `<out>/<CLOSURE>_GammaDeR.dat`: Indirect correlation function $\gamma(r)$ (written when `--save-gamma` is passed).
- **Dipolar Mode 1 (Potential 14)**:
  - `<out>/output_dipolar.dat`: Real-space projections (`r h000 h110 h112 c000 c110 c112`).
  - `<out>/output_dipolar_k.dat`: Fourier-space correlations (`k H000 H110 H112 C000 C110 C112`).
  - `<out>/output_dipolar_sk.dat`: Structure factors (`k S000 S110 S112 S10 S11`).
  - `<out>/output_dipolar_gamma.dat`: Indirect correlations (`r gamma000 gamma110 gamma112`, written with `--save-gamma`).
- **Dipolar Mode 2 (Potential 15)**:
  - `<out>/mode2_r_profiles.dat`: Real-space projections (`r g000 h110 h112 h022 h202 h220 h222 h224`).
  - `<out>/mode2_c_profiles.dat`: Direct correlations (`r c000 c110 c112 c022 c202 c220 c222 c224`).
  - `<out>/mode2_k_profiles.dat`: Fourier projections (`k S000(1+rho*H000) rho*H110 ... rho*H224`).
  - `<out>/mode2_gamma_profiles.dat`: Indirect correlations (written with `--save-gamma`).
- **Hard Ellipsoids of Revolution (Potential 17)**:
  - `<out>/ellipsoid_g_mnx.dat`: Intermolecular-frame spherical harmonic projections (`r/z g000 g200 g220 g221 g222 g400 g420 g440`).
  - `<out>/ellipsoid_g_mnl.dat`: All symmetry-unique rotational invariants $g^{mnl}(r)$.
  - `<out>/ellipsoid_sk.dat`: Reciprocal-space structure factors (`k S000 rho*H220 rho*H440 ...`).
  - `<out>/ellipsoid_thermo.dat`: Compressibility, virial EOS $Z_v$, $B_2/V_e$, orientational stability $D_2, g_2$, and $\tilde{C}^{mm0}(0)$ (written with `--thermo`).
  - `<out>/ellipsoid_eta_mnl.dat` & `ellipsoid_c_mnl.dat`: Indirect and direct correlations for warm-starting via `--init-gamma` (written with `--save-gamma`).

---

## Benchmark Reproducibility & Reports

```bash
make py-all         # Percus-Yevick hard-sphere analytical benchmark & PDF report
make mc-all         # Fries & Patey (1985) + Patey-Levesque-Weis (1979) MC benchmark & PDF report
make benchmark-all  # Wertheim analytical MSA benchmark pipeline
make report         # Compile MSA benchmark PDF report
```

Reports live under `reports/`:
- `reports/user_manual/`
- `reports/hard_ellipsoids_talbot1990/`
- `reports/py_hard_sphere_benchmark/`
- `reports/gamma_warmstart_benchmark/`
- `reports/msa_benchmark/`
- `reports/monte_carlo_benchmark/`
- `reports/mode2_benchmark/`

---

## Repository Structure

```
OZE_c_solver/
├── src/                          # C99 source modules
│   ├── main.c                    # CLI parser & solver dispatcher
│   ├── facdes2Y.c                # Single-pass isotropic OZ API & spline interpolation
│   ├── structures.c              # Reentrant isotropic potentials, PY/HNC/RY closures & Ng solver
│   ├── math_aux.c                # Double-precision FFT/DST, quadrature & filesystem helpers
│   ├── structures_nonspherical.c # ProjectionMatrix and RHNCWorkspace allocation/cleanup
│   ├── closures_nonspherical.c   # Mode 1 & Mode 2 closures (MSA, LHNC/RLHNC, QHNC, RHNC)
│   ├── anderson_mixer.c          # Reusable Walker-Ni Anderson acceleration module
│   ├── hankel_transforms.c       # Accurate j0..j12, BLAS symmetric & fast O(N log N) Hankel engine
│   ├── basis_nonspherical.c      # Generalized even-parity rotational-invariant basis & chi-OZ engine
│   ├── hs_reference.c            # Unified Percus-Yevick & Verlet-Weis (1972) HS reference
│   ├── solver_dipolar.c          # Dipolar Mode 1 (Basis Set I) OZ solver
│   ├── solver_mode2.c            # Dipolar Mode 2 (Basis Set II) OZ solver
│   └── solver_ellipsoid.c        # Hard Ellipsoids of Revolution (Potential 17) OZ solver
├── include/                      # Public headers
├── tests/                        # C unit tests & Python quantitative physics validation suite
├── examples/                     # Runnable example shell scripts
├── reports/                      # Academic benchmark suites, plots & LaTeX reports
├── test/                         # Reference analytical & Monte Carlo datasets
├── data/                         # Precomputed analytical S(k) warm-start tables
├── docs/                         # Theory, user guide & developer documentation
├── .github/workflows/ci.yml      # GitHub Actions CI workflow (build, tests, ASan/UBSan)
├── Makefile                      # Build automation & test/benchmark targets
├── LICENSE                       # MIT License
└── README.md                     # Project overview
```

---

## References

1. **Fries, P. H. & Patey, G. N.** (1985). *The solution of the RHNC equation for dipolar hard spheres and the calculation of the dielectric constant*. The Journal of Chemical Physics, 82(1), 429–446.
2. **Patey, G. N., Levesque, D., & Weis, J. J.** (1979). *Structure of dipolar fluids: A comparison of theoretical and Monte Carlo results*. Molecular Physics, 38(1), 219–232.
3. **Wertheim, M. S.** (1971). *Exact solution of the mean spherical model for fluids of hard spheres with dipoles*. The Journal of Chemical Physics, 55(9), 4291–4298.
4. **Blum, L.** (1972). *Mean spherical model for asymmetric electrolytes and dipolar hard spheres*. The Journal of Chemical Physics, 57(5), 1862–1869.
5. **Verlet, L. & Weis, J. J.** (1972). *Equilibrium theory of simple liquids*. Physical Review A, 5(2), 939–952.
6. **Hansen, J.-P. & McDonald, I. R.** (2013). *Theory of Simple Liquids* (4th ed.). Academic Press.
7. **Talbot, J., Perera, A., & Patey, G. N.** (1990). *A comparison between molecular-dynamics and theoretical results for the structure of fluids of hard ellipsoids*. Molecular Physics, 70(2), 285–297.

---

## Authors & Acknowledgments

- **Ricardo Peredo Ortiz** — *Institute of Physics, Autonomous University of San Luis Potosí (UASLP)*
- **Jonathan Josué Elisea Espinoza** — *Institute of Physics, Autonomous University of San Luis Potosí (UASLP)*
- **Non-Equilibrium Soft Matter Group** — *Instituto de Física, UASLP*

## License

This project is open-source software licensed under the [MIT License](LICENSE).
