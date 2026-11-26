#ifndef OZE_STRUCTURES_H
#define OZE_STRUCTURES_H

#include "math_aux.h"
#include <stdbool.h>
#include <stddef.h>

/**
 * @brief Interaction parameters for a single fluid species.
 */
typedef struct species {
    double diameter;
    double temperature;
    double lambda;
    double temperature2; /**< Secondary temperature / width parameter (Double Yukawa, Shoulder, etc.). */
    double lambda2;      /**< Secondary range / steepness parameter. */
} species;

/**
 * @brief Self-contained workspace for the isotropic Ornstein-Zernike solver (zero global state).
 */
typedef struct {
    int nrows;                  /**< Number of radial / Fourier nodes (power of 2). */
    int ncols;                  /**< Number of pair correlation channels (3 for binary mixture). */
    double rho;                 /**< Current total number density rho*. */
    double dr;                  /**< Real-space grid spacing dr = rmax / nrows. */
    double rmax;                /**< Real-space cutoff r_max. */
    double x[2];                /**< Species mole fractions (x[0] + x[1] = 1). */
    double *r;                  /**< Real-space grid r[i] = i * dr. */
    double *q;                  /**< Fourier-space grid q[i] = i * pi / rmax. */
    double *U;                  /**< Pair potential beta * u(r) [nrows * ncols]. */
    double *Up;                 /**< Virial term -r * d(beta * u)/dr [nrows * ncols]. */
    double *sigmaVec;           /**< Pair diameters sigma_{11}, sigma_{12}, sigma_{22} [ncols]. */
    double shoulder_width[3];   /**< Outer discontinuity radius (e.g. Square Shoulder width). */
    double *ong_Ck;             /**< Reusable scratch buffer for ONg C(k) [nrows * ncols]. */
    double *ong_S;              /**< Reusable scratch buffer for ONg S(k) [nrows * ncols]. */
    double *fft_scratch;        /**< Reusable 1D FFT scratch buffer [nrows]. */
    const char *init_gamma_file;/**< Optional path to warm-start gamma(r) file (not owned). */
    int max_ng_iter;            /**< Maximum iterations per Ng solve (default 5000). */
} OZIsotropicWorkspace;

/**
 * @brief Thermodynamic properties computed from converged isotropic correlation functions.
 */
typedef struct {
    double rho;             /**< Total number density rho*. */
    double eta;             /**< Packing fraction eta = (pi/6)*rho. */
    double Z_virial;        /**< Virial compressibility factor beta * P_v / rho. */
    double inv_chi_c;       /**< Inverse compressibility 1 / S(0) = beta * (dP/drho)_c. */
    double S0;              /**< Zero-wavevector structure factor S(0) = rho * k_B * T * kappa_T. */
    double beta_u_ex;       /**< Excess internal energy per particle beta * U_ex / N. */
    double beta_mu_ex_hnc;  /**< HNC closed-form excess chemical potential beta * mu_ex. */
    double ry_alpha;        /**< Converged Rogers-Young mixing parameter (0 if non-RY). */
    double g_contact;       /**< Extrapolated contact value g(sigma+) (0 if soft-core). */
} OZThermoSummary;

/**
 * @brief Allocates and initializes an OZIsotropicWorkspace.
 */
OZIsotropicWorkspace *oz_workspace_create(int nrows, int ncols, double rmax);

/**
 * @brief Frees all memory owned by an OZIsotropicWorkspace.
 */
void oz_workspace_free(OZIsotropicWorkspace *ws);

/**
 * @brief Loads a 2-column gamma(r) warm-start file and interpolates onto r_grid.
 */
int load_init_gamma(const char *filename, const double *r_grid,
                    double *gammaInput, int nrows_val, int ncols_val);

/**
 * @brief Initializes grid coordinates, species diameters, and pair potential arrays U / Up.
 */
int oz_init_system(OZIsotropicWorkspace *ws, double fv, double xnu,
                   species species1, species species2, int potentialID);

/**
 * @brief Evaluates pair potential U(r) and virial derivative Up(r) = -r * dU/dr.
 */
int oz_compute_potential(OZIsotropicWorkspace *ws, species species1, species species2,
                         int potentialID, double xnu);

/**
 * @brief Solves the isotropic Ornstein-Zernike equation using Ng acceleration and continuation.
 *
 * Populates Sk, Gr, Gamma (if non-NULL), and FT_Cr (if non-NULL) in a single pass.
 *
 * @return 0 on convergence, -1 on error or non-convergence.
 */
int oz_solve_isotropic(OZIsotropicWorkspace *ws,
                       double *Sk, double *Gr, double *Gamma, double *FT_Cr,
                       int potentialID, int closureID,
                       double alpha, double tol, int nrho,
                       OZThermoSummary *thermo_out);

/**
 * @brief Computes thermodynamic properties (virial pressure, inverse compressibility, excess energy).
 */
int oz_compute_thermo(const OZIsotropicWorkspace *ws, int potentialID,
                      const double *gamma, const double *cFuncMatrix,
                      double *pv1, double *chic, double *ener);

/**
 * @brief Applies closure relation (1=PY, 2=HNC, 3=RY) to compute c(r) from gamma(r).
 */
void oz_apply_closure(const OZIsotropicWorkspace *ws,
                      const double *gamma, int potentialID, int closureID,
                      double *cFuncMatrix, double T, double alpha);

/* Legacy global warm-start helpers retained for backward API compatibility */
void set_init_gamma_file(const char *filename);
const char *get_init_gamma_file(void);

#endif /* OZE_STRUCTURES_H */
