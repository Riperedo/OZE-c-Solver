#ifndef SOLVER_ELLIPSOID_H
#define SOLVER_ELLIPSOID_H

#include "basis_nonspherical.h"
#include "hankel_transforms.h"

/**
 * @brief Closure selection for hard ellipsoids of revolution (Potential 17).
 */
typedef enum {
    ELLIPSOID_CLOSURE_PY  = 0, /**< Percus-Yevick closure: c(r, Omega) = 0 outside hard core. */
    ELLIPSOID_CLOSURE_HNC = 1  /**< Hypernetted-Chain closure: c(r, Omega) = exp(eta) - 1 - eta outside core. */
} EllipsoidClosure;

/**
 * @brief Configuration for the Hard Ellipsoids of Revolution Ornstein-Zernike solver
 *        (Talbot, Perera & Patey, Mol. Phys. 70, 285 (1990)).
 */
typedef struct {
    EllipsoidClosure closure;   /**< ELLIPSOID_CLOSURE_PY or ELLIPSOID_CLOSURE_HNC. */
    double aspect_ratio;        /**< Length-to-breadth ratio kappa = a / b (> 1 prolate, < 1 oblate). */
    double rho_cp_frac;         /**< Reduced density relative to close packing: rho / rho_cp = rho*a*b^2 / sqrt(2). */
    int m_max;                  /**< Highest even molecular rank m, n (2, 4, 6, or 8; default 6). */
    int l_max;                  /**< Highest even intermolecular rank l (default min(2*m_max, 10)). */
    int nodes;                  /**< Number of radial / k-space grid points N (default 1024). */
    double rmax;                /**< Radial cutoff r_max / z, where z = min(a, b) (<= 0 uses Talbot et al. default). */
    int quad_theta_half;        /**< Gauss-Legendre nodes on cos(theta) in (0, 1) (default 32 -> 64 full). */
    int quad_phi;               /**< Midpoint nodes on phi_12 in (0, pi) for straddling pairs (default 48 -> 96 full). */
    int ramp_steps;             /**< Number of density continuation stages (<= 0 uses automatic schedule). */
    int use_ramp;               /**< Force explicit density continuation ramp if non-zero. */
    const char *init_eta_file;  /**< Optional warm-start file with prior eta^{mnl}(r) channels. */
    const char *output_dir;     /**< Output directory path (defaults to "output"). */
    int save_gamma;             /**< 1 to export c^{mnl}(r) and eta^{mnl}(r) profiles. */
    int save_thermo;            /**< 1 to export ellipsoid_thermo.dat summary. */
    double tol;                 /**< Convergence RMS tolerance (<= 0 uses default 1e-6). */
    int max_iter;               /**< Maximum iterations on final stage (<= 0 uses default 600). */
    double mix_alpha;           /**< Initial mixing parameter alpha in (0, 1] (<= 0 uses adaptive default). */
} EllipsoidSolverConfig;

/**
 * @brief Exact Perram-Wertheim (1985) hard-ellipsoid contact distance sigma_c / z
 *        (where z = min(a, b) = 1.0) for two identical uniaxial ellipsoids of revolution
 *        with aspect ratio kappa = a / b.
 *
 * @param kappa Aspect ratio a / b (> 0).
 * @param c1    cos(theta_1) = rhat . u_1.
 * @param c2    cos(theta_2) = rhat . u_2.
 * @param c12   u_1 . u_2.
 * @return Exact contact separation sigma_c / min(a, b).
 */
double ellipsoid_perram_wertheim_contact(double kappa, double c1, double c2, double c12);

/**
 * @brief Exact Isihara (1950) second virial coefficient B_2 / V_e for uniaxial hard ellipsoids
 *        of revolution with aspect ratio kappa = a / b.
 */
double ellipsoid_isihara_B2_over_Ve(double kappa);

/**
 * @brief Runs the generalized Hard Ellipsoids of Revolution OZ solver (HNC or PY).
 *
 * @return 0 on full convergence, non-zero on error or non-convergence (e.g. beyond HNC spinodal).
 */
int solver_ellipsoid_run(const EllipsoidSolverConfig *cfg);

#endif /* SOLVER_ELLIPSOID_H */
