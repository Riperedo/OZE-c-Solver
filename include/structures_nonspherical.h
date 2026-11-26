#ifndef STRUCTURES_NONSPHERICAL_H
#define STRUCTURES_NONSPHERICAL_H

#include "hankel_transforms.h"
#include "hs_reference.h"

/**
 * @brief Structure holding rotational invariant projections (real or Fourier space).
 *
 * Mode 1 (Basis Set I, 3 projections): 000, 110, 112.
 * Mode 2 (Basis Set II, 8 projections): 000, 110, 112, 022, 202, 220, 222, 224.
 */
typedef struct {
    int n_projections;      /**< Number of rotational invariant projections. */
    int n_points;           /**< Number of spatial or Fourier grid points. */
    double **data;          /**< 2D array [n_projections][n_points]. */
    char **labels;          /**< Projection labels (e.g., "000", "110", "112"). */
} ProjectionMatrix;

/**
 * @brief Reusable workspace for integro-differential RHNC closures (avoids per-iteration malloc).
 */
typedef struct {
    int n_projections;      /**< Number of channels (3 for Mode 1, 8 for Mode 2). */
    int n_points;           /**< Radial grid size. */
    double **D;             /**< Source term buffers [n_projections][n_points]. */
    double **d_eta;         /**< Radial derivative buffers [n_projections][n_points]. */
} RHNCWorkspace;

/**
 * @brief Unified configuration for Dipolar Mode 1 (potential 14) and Mode 2 (potential 15) solvers.
 */
typedef struct {
    int closure_id;                 /**< 0=MSA, 1=LHNC/RLHNC, 2=QHNC, 3=RHNC. */
    double temp;                    /**< Target reduced temperature T*. */
    double rho;                     /**< Number density rho* = 6*eta / (pi*sigma^3). */
    double dipole_moment;           /**< Reduced dipole moment mu*. */
    int nodes;                      /**< Number of radial / Fourier grid points N. */
    double rmax;                    /**< Maximum radial cutoff r_max / sigma. */
    const char *output_dir;         /**< Output directory path (defaults to "output"). */
    double temp_start;              /**< Initial temperature for annealing ramp (<= 0 disables). */
    int ramp_steps;                 /**< Number of continuation stages (when temp_start > temp). */
    const char *init_sk_file;       /**< Optional analytical S(k) warm-start file (Mode 1). */
    int save_gamma;                 /**< 1 to export indirect correlation gamma(r) profiles. */
    int save_thermo;                /**< 1 to compute and export thermodynamic summary .dat file. */
    double tol;                     /**< Convergence RMS tolerance (<= 0 uses default 1e-6). */
    int max_iter;                   /**< Max iterations for final stage (<= 0 uses default). */
    double mix_alpha;               /**< Picard/Anderson mixing parameter (<= 0 uses adaptive default). */
    HSReferenceModel hs_ref;        /**< Hard-sphere reference model (HS_REF_PY or HS_REF_VW). */
    HankelBackend hankel_backend;   /**< HANKEL_BACKEND_MATRIX or HANKEL_BACKEND_FAST. */
} DipolarSolverConfig;

ProjectionMatrix *create_projection_matrix(int n_projections, int n_points);
void free_projection_matrix(ProjectionMatrix *pm);
void set_projection_label(ProjectionMatrix *pm, int index, const char *label);

RHNCWorkspace *rhnc_workspace_create(int n_projections, int n_points);
void rhnc_workspace_free(RHNCWorkspace *ws);

/**
 * @brief Computes and writes dipolar thermodynamic properties (u_ex, Z_v, epsilon, g_K, 1/S000(0))
 *        from converged structural projections.
 */
int write_dipolar_thermo_summary(const char *filepath, const char *label,
                                 const double *r, const double *k, int nodes,
                                 double rho, double temp, double dipole_moment, double sigma,
                                 const double *h000, const double *h112,
                                 const double *H000_k, const double *H110_k,
                                 const double *C110_k, const double *C112_k);

/* Unified solver entry points (return 0 on convergence, non-zero on error/non-convergence) */
int solver_dipolar_run(const DipolarSolverConfig *cfg);
int solver_mode2_run(const DipolarSolverConfig *cfg);

/* Legacy wrapper entry points retained for API compatibility */
int solver_dipolar(int closureID, double temp, double rho, double dipole_moment,
                   int nodes, double rmax, const char *output_dir,
                   double temp_start, int ramp_steps, const char *init_sk_file);

int solver_mode2_core(int closureID, double temp, double rho, double dipole_moment,
                      int nodes, double rmax, const char *output_dir);

/* Mode 1 (Basis Set I) closure prototypes */
void closure_MSA_dipolar(double **c, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma);
void closure_LHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                          double beta_mu2, double sigma);
void closure_QHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                          double beta_mu2, double sigma);
int closure_RHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma,
                         const double *c_HS, const double *h_HS,
                         const double *d_ln_g_HS, const double *d_eta_HS,
                         RHNCWorkspace *ws);

/* Mode 2 (Basis Set II) closure prototypes */
void closure_MSA_mode2(double **c, double **eta, const double *r, int n_points,
                       double beta_mu2, double sigma);
void closure_RLHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma,
                         const double *c_HS, const double *h_HS);
void closure_QHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                        double beta_mu2, double sigma,
                        const double *c_HS, const double *h_HS);
int closure_RHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                       double beta_mu2, double sigma,
                       const double *c_HS, const double *h_HS,
                       const double *d_ln_g_HS, const double *d_eta_HS,
                       RHNCWorkspace *ws);

#endif /* STRUCTURES_NONSPHERICAL_H */
