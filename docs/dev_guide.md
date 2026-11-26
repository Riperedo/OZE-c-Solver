# Developer Guide — OZE_c_solver

This guide is intended for developers and researchers maintaining or extending **OZE_c_solver**.

---

## 1. Modular Architecture

```
OZE_c_solver/
├── src/
│   ├── main.c                    # CLI entry point, input validation & solver dispatch
│   ├── facdes2Y.c                # Single-pass isotropic OZ API & GSL Steffen interpolation
│   ├── structures.c              # Reentrant OZIsotropicWorkspace, potentials, PY/HNC/RY & Ng solver
│   ├── math_aux.c                # Full double-precision FFT/DST (sinft_dp), quadrature & mkdir -p
│   ├── structures_nonspherical.c # ProjectionMatrix & RHNCWorkspace lifecycle management
│   ├── closures_nonspherical.c   # Mode 1 & Mode 2 closures (MSA, LHNC/RLHNC, QHNC, RHNC)
│   ├── anderson_mixer.c          # Shared Walker-Ni Anderson acceleration with Picard fallback
│   ├── hankel_transforms.c       # Spherical Bessels j0..j12, BLAS symmetric & fast O(N log N) engine
│   ├── basis_nonspherical.c      # Generalized even-parity rotational-invariant basis & chi-OZ engine
│   ├── hs_reference.c            # Unified Percus-Yevick & Verlet-Weis (1972) hard-sphere reference
│   ├── solver_dipolar.c          # Dipolar Mode 1 (000, 110, 112) solver
│   ├── solver_mode2.c            # Dipolar Mode 2 (8 projections, m,n <= 2) solver
│   └── solver_ellipsoid.c        # Hard Ellipsoids of Revolution (Potential 17, m,n <= 8, l <= 12) solver
├── include/                      # Matching C99 header files
└── tests/
    ├── test_unit.c               # C unit tests (FFT precision, Bessels, Hankel, Anderson, closures)
    └── test_physics_validation.py# Quantitative validation vs Wertheim-Thiele, Wertheim MSA & CLI checks
```

---

## 2. Execution Flow

### Isotropic Solver (`facdes2Y.c` + `structures.c`)
1. `main.c` validates input ranges and power-of-2 `--nodes`, populates `IsotropicConfig`, and calls `solve_isotropic_oz()`.
2. `oz_workspace_create()` allocates a self-contained `OZIsotropicWorkspace` (zero global state).
3. `oz_init_system()` evaluates $U(r)$ and $U_p(r) = -r \, dU/dr$ on the radial grid.
4. `oz_solve_isotropic()` runs Ng acceleration over either a 100-step density ramp or a single warm-start solve (`--init-gamma`). For Rogers-Young (`RY`), a reentrant `RYState` matches virial and compressibility equations of state (including the hard-core contact virial term for discontinuous potentials).
5. `oz_build_outputs()` computes $S(k)$ and $\tilde{C}(k)$ in $O(N \log N)$ via double-precision `fftm_radial_3d()`, writes `<CLOSURE>_SdeK.dat`, `<CLOSURE>_GdeR.dat`, and optional `<CLOSURE>_GammaDeR.dat` in a single pass.

### Non-Spherical Solvers (`solver_dipolar.c`, `solver_mode2.c` & `solver_ellipsoid.c`)
1. `HankelContext` precomputes grids and symmetric Bessel kernels (`cblas_dgemv` for even $l \in [2, 12]$; exact $O(N \log N)$ DST for $l = 0$ whenever $N$ is a power of 2; or full $O(N \log N)$ Fries-Patey recursion for $l \le 4$ with `--fast-hankel`).
2. For dipolar fluids (`solver_dipolar.c`, `solver_mode2.c`), `compute_hs_reference()` prepares the Percus-Yevick or Verlet-Weis (1972) reference system, automatic geometric temperature continuation starts safely below the unscreened Clausius-Mossotti pole ($y_{\text{start}} = 0.50$), and each iteration applies analytical dipolar tail splitting, Blum $\chi$-mode OZ inversion, `RHNCWorkspace` closure evaluation, and `AndersonMixer` acceleration.
3. For generalized hard ellipsoids of revolution (`solver_ellipsoid.c`, Potential 17), `NonSphericalBasis` (`basis_nonspherical.c`) automatically enumerates all symmetry-unique even-parity $(m \le n, l)$ channels up to $m_{\max} \le 8, l_{\max} \le 12$ and precomputes exact Wigner $3j$ Blum $\chi$-transform tables. Real-space PY and HNC closures use exact rank-2 Woodbury/Brent convex-body contact evaluation inside a 16-fold symmetry-reduced, three-zone separable angular quadrature parallelized with OpenMP, decoupled symmetric $k$-space OZ blocks $[I - (-1)^\chi \rho C_\chi(k)] H_\chi(k) = C_\chi(k)$, and density-continuation / `--init-gamma` warm-starting with `AndersonMixer`.

---

## 3. Adding a New Isotropic Potential

1. Add a new `case ID:` in `oz_compute_potential()` inside `src/structures.c`, defining both `U[idx]` and `Up[idx] = -r * dU/dr`.
2. Update `potential_has_hard_core()` and `oz_apply_closure()` in `src/structures.c` to indicate whether the potential has a hard-core exclusion at $r < \sigma$ or is pure soft-core (`sigmaAux = 0`).
3. Document the new potential in `display_potential_options()` and `print_potential_help()` in `src/main.c`.
4. Add a unit and physics regression test in `tests/test_unit.c` and `tests/test_physics_validation.py`.

---

## 4. Coding & Verification Standards

- **Language Standard**: Strict C99 (`-std=c99 -D_POSIX_C_SOURCE=200809L -Wall -Wextra`), zero compiler warnings.
- **Language Policy**: All code, comments, CLI messages, scripts, and documentation must be in **US English**.
- **Memory Safety**: Verify all allocations (`malloc`/`calloc`/`realloc`), release resources on error paths, and verify with `make asan`.
- **Testing**: Run `make test-all` and `make asan` before opening a pull request.
