# User Guide — OZE_c_solver

Welcome to the **OZE_c_solver** user guide. This document explains how to build, run, and validate the Ornstein-Zernike solver for isotropic colloidal fluids, dipolar hard-sphere fluids, and hard ellipsoids of revolution.

---

## 1. Prerequisites and Compilation

Install GCC (or Clang) and the GNU Scientific Library (`libgsl-dev` / `gsl-devel` / `gsl`), then compile from the repository root:

```bash
make clean && make
```

Optional build targets:
- `make OPENMP=1` — enables OpenMP multi-threaded Hankel kernel initialization.
- `make debug` — unoptimized build with debug symbols (`-g -O0`).
- `make asan` — AddressSanitizer + UndefinedBehaviorSanitizer build for memory checking.

---

## 2. Basic Execution Syntax

```bash
./build/facdes_solver --closure <CLOSURE> --potential <ID> \
                      --volfactor <ETA> --temp <T*> --nodes <N> [OPTIONS]
```

Use `./build/facdes_solver --help` for the full flag list or `./build/facdes_solver --help-potential <ID>` (equivalently `./build/facdes_solver --potential <ID>`) for potential-specific instructions.

---

## 3. Practical Usage Examples

### Example 1: Isotropic Percus-Yevick Hard Spheres with Gamma Warm-Start
```bash
# Cold start + save gamma(r) seed
./build/facdes_solver --closure PY --potential 7 \
                      --volfactor 0.40 --temp 1.0 --nodes 4096 --knodes 1024 \
                      --save-gamma --output-dir output

# Instant warm-start at higher packing fraction
./build/facdes_solver --closure PY --potential 7 \
                      --volfactor 0.50 --temp 1.0 --nodes 4096 --knodes 1024 \
                      --init-gamma output/PY_GammaDeR.dat --save-gamma --output-dir output
```

### Example 2: Isotropic Hertzian Fluid with Rogers-Young Closure
```bash
./build/facdes_solver --closure RY --potential 13 \
                      --volfactor 0.30 --temp 0.5 --nodes 2048 --knodes 512 \
                      --output-dir output
```

### Example 3: Dipolar Hard Spheres (Mode 1, RHNC with Verlet-Weis Reference)
```bash
./build/facdes_solver --closure RHNC --potential 14 \
                      --volfactor 0.418879 --temp 1.0 --dipole 1.41421356 \
                      --nodes 2048 --rmax 20.0 --hs-ref vw --save-gamma \
                      --output-dir output/dhs_mode1
```

### Example 4: Dipolar Hard Spheres (Mode 2, QHNC with Continuation Ramp & Fast Hankel)
```bash
./build/facdes_solver --closure QHNC --potential 15 \
                      --volfactor 0.418879 --temp 1.0 --dipole 1.41421356 \
                      --nodes 2048 --rmax 15.0 --ramp --temp-start 4.5 --temp-steps 6 \
                      --save-gamma --output-dir output/dhs_mode2

# Ultra-fast O(N log N) low-memory run (MSA, < 10 MB RAM at N=2048)
./build/facdes_solver --closure MSA --potential 15 \
                      --volfactor 0.418879 --temp 1.0 --dipole 1.0 \
                      --nodes 2048 --rmax 15.0 --fast-hankel --output-dir output/dhs_fast
```

### Example 5: Hard Ellipsoids of Revolution (Potential 17, Talbot, Perera & Patey 1990)
```bash
# Prolate hard ellipsoids (a/b = 3, rho/rho_cp = 0.5, HNC, m,n <= 6, l <= 10)
./build/facdes_solver --closure HNC --potential 17 \
                      --aspect-ratio 3.0 --rho-cp 0.5 --nodes 1024 --rmax 10.24 \
                      --mmax 6 --lmax 10 --quad-theta 32 --quad-phi 48 \
                      --thermo --save-gamma --output-dir output/ellipsoid_p3_05

# Oblate hard ellipsoids (a/b = 1/3, rho/rho_cp = 0.5, HNC)
./build/facdes_solver --closure HNC --potential 17 \
                      --aspect-ratio 0.3333333333 --rho-cp 0.5 --nodes 1024 --rmax 20.48 \
                      --mmax 6 --lmax 10 --quad-theta 32 --quad-phi 48 \
                      --thermo --output-dir output/ellipsoid_ob13_05

# Warm-start continuation to a higher density along an isotherm
./build/facdes_solver --closure HNC --potential 17 \
                      --aspect-ratio 3.0 --rho-cp 0.55 --nodes 1024 --rmax 10.24 \
                      --init-gamma output/ellipsoid_p3_05/ellipsoid_eta_mnl.dat \
                      --thermo --save-gamma --output-dir output/ellipsoid_p3_055
```

---

## 4. Output Files

All results are written into the directory specified by `--output-dir` (default: `output/`):

- **Isotropic Systems (Potentials 1–13, 16)**:
  - `<out>/<CLOSURE>_SdeK.dat`: Static structure factor $S(k)$.
  - `<out>/<CLOSURE>_GdeR.dat`: Radial distribution function $g(r)$.
  - `<out>/<CLOSURE>_GammaDeR.dat`: Indirect correlation function $\gamma(r)$ (requires `--save-gamma`).
- **Dipolar Mode 1 (Potential 14)**:
  - `<out>/output_dipolar.dat`: Real-space projections `r h000 h110 h112 c000 c110 c112`.
  - `<out>/output_dipolar_k.dat`: Fourier-space correlations `k H000 H110 H112 C000 C110 C112`.
  - `<out>/output_dipolar_sk.dat`: Structure factors `k S000 S110 S112 S10 S11`.
  - `<out>/output_dipolar_gamma.dat`: Indirect correlations `r gamma000 gamma110 gamma112` (requires `--save-gamma`).
- **Dipolar Mode 2 (Potential 15)**:
  - `<out>/mode2_r_profiles.dat`: `r g000 h110 h112 h022 h202 h220 h222 h224`.
  - `<out>/mode2_c_profiles.dat`: `r c000 c110 c112 c022 c202 c220 c222 c224`.
  - `<out>/mode2_k_profiles.dat`: `k S000(1+rho*H000) rho*H110 ... rho*H224`.
  - `<out>/mode2_gamma_profiles.dat`: Indirect correlations (requires `--save-gamma`).
- **Hard Ellipsoids of Revolution (Potential 17)**:
  - `<out>/ellipsoid_g_mnx.dat`: Eight intermolecular spherical-harmonic projections `r/z g000 g200 g220 g221 g222 g400 g420 g440`.
  - `<out>/ellipsoid_g_mnl.dat`: All symmetry-unique rotational invariants $g^{mnl}(r)$.
  - `<out>/ellipsoid_sk.dat`: Reciprocal-space structure factors & direct correlations (`k*z S000 H220 H440 C000 C220 C440 S220 S440 S02_0 S22_0 S22_1 S22_2`).
  - `<out>/ellipsoid_thermo.dat`: Compressibility $1/S^{000}(0)$, contact-virial $Z_v$, $B_2/V_e$, nematic stability $D_2, g_2$, and $\tilde{C}^{mm0}(0)$ (requires `--thermo`).
  - `<out>/ellipsoid_eta_mnl.dat` & `<out>/ellipsoid_c_mnl.dat`: Indirect and direct correlations for warm-start continuation (requires `--save-gamma`).

---

## 5. Automated Verification & Benchmark Reports

```bash
make test-all       # Full C unit, spherical, Mode 1, Mode 2, hard ellipsoids & physics test suite
make py-all         # Percus-Yevick analytical benchmark & PDF report
make mc-all         # Monte Carlo comparison benchmark & PDF report
make benchmark-all  # Wertheim analytical MSA benchmark pipeline
make ellipsoid-all  # Hard ellipsoids (Talbot et al. 1990) benchmark, EOS & phase diagram report
```
