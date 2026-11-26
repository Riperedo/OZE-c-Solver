#ifndef FACDES2Y_DOT_H
#define FACDES2Y_DOT_H

#include "math_aux.h"
#include "structures.h"
#include <gsl/gsl_math.h>
#include <gsl/gsl_spline.h>
#include <gsl/gsl_vector.h>
#include <stdbool.h>

/**
 * @brief Unified configuration for single-pass isotropic Ornstein-Zernike calculations.
 */
typedef struct {
    int closure_id;              /**< 1=PY, 2=HNC, 3=RY. */
    int potential_id;            /**< Potential ID (1..13, 16). */
    double volume_factor;        /**< Packing fraction eta. */
    double temp;                 /**< Reduced temperature T*. */
    double temp2;                /**< Secondary temperature / shoulder width T2*. */
    double lambda_a;             /**< Attractive / range parameter. */
    double lambda_r;             /**< Repulsive / steepness parameter. */
    int nodes;                   /**< Radial/Fourier grid size (power of 2). */
    double rmax;                 /**< Radial cutoff r_max (<= 0 uses default 40.0). */
    int nrho;                    /**< Density ramp steps (<= 0 uses default 100). */
    double tol;                  /**< Ng L2 tolerance (<= 0 uses default 1e-4). */
    int max_ng_iter;             /**< Max iterations per Ng step (<= 0 uses default 5000). */
    double alpha_init;           /**< Initial Rogers-Young alpha (<= 0 uses default 1.0). */
    int save_gamma;              /**< 1 to export <CLOSURE>_GammaDeR.dat. */
    int save_thermo;             /**< 1 to print and export <CLOSURE>_thermo.dat. */
    const char *output_dir;      /**< Output directory (defaults to "output"). */
    const char *init_gamma_file; /**< Optional warm-start gamma(r) input file. */
} IsotropicConfig;

/**
 * @brief Solves the isotropic OZ equation in a single pass, writes S(k), g(r), and optional gamma(r),
 *        and optionally interpolates S(k) and g(r) onto caller-provided grids.
 *
 * @return 0 on success, -1 on error or non-convergence.
 */
int solve_isotropic_oz(const IsotropicConfig *cfg,
                       const gsl_vector *k_interp, double *sk_interp_out,
                       const gsl_vector *r_interp, double *gr_interp_out);

/**
 * @brief Interpolates (xInput, yInput) onto xOutput using GSL Steffen monotonic splines.
 *
 * @return 0 on success, -1 on invalid arguments or allocation failure.
 */
int interpolationFunc(const double *xInput, const double *yInput,
                      const double *xOutput, double *yOutput,
                      int nrowsInput, int nrowsOutput);

/* Legacy wrapper API retained for source compatibility */
void ck_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void is_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void sk_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gr_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gamma_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
               const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);

void ck_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void is_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void sk_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gr_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gamma_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
              const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);

void ck_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void is_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void sk_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gr_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);
void gamma_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
              const gsl_vector *r, double *OutputVec, int potentialNumber, int nodesFacdes2Y);

int facdes2YFunc(int nodes, int nrho, double rmax, int potentialID, int closureID,
                 double sigma1, double sigma2, double Temperature, double Temperature2,
                 double lambda_a, double lambda_r, double volumeFactor,
                 double d, double alpha, double EZ, int OutputFlag,
                 double *ykVec, double *rkVec);

#endif /* FACDES2Y_DOT_H */
