#ifndef HS_REFERENCE_H
#define HS_REFERENCE_H

#include "hankel_transforms.h"

/**
 * @brief Hard-sphere reference model for RHNC / RLHNC / QHNC closures.
 */
typedef enum {
    HS_REF_PY = 0, /**< Analytical Percus-Yevick (Wertheim-Thiele) hard-sphere reference. */
    HS_REF_VW = 1  /**< Verlet-Weis (1972) simulation-fitted hard-sphere reference. */
} HSReferenceModel;

/**
 * @brief Computes hard-sphere reference correlation functions and radial derivatives
 *        strictly in the physical fluid domain (r > sigma).
 *
 * @param model     HS_REF_PY or HS_REF_VW.
 * @param c_HS      Output direct correlation function c_HS(r), length nodes.
 * @param h_HS      Output total correlation function h_HS(r), length nodes.
 * @param d_ln_g_HS Output radial derivative d(ln g_HS)/dr for r > sigma (0 inside core), length nodes.
 * @param d_eta_HS  Output radial derivative d(eta_HS)/dr for r > sigma (0 inside core), length nodes.
 * @param rho       Number density rho* = 6 * eta / (pi * sigma^3).
 * @param sigma     Hard-sphere diameter sigma.
 * @param hankel    Initialized HankelContext (provides r, k, dr, nodes, and l=0 transforms).
 * @return 0 on success, -1 on invalid arguments or allocation failure.
 */
int compute_hs_reference(HSReferenceModel model,
                         double *c_HS,
                         double *h_HS,
                         double *d_ln_g_HS,
                         double *d_eta_HS,
                         double rho,
                         double sigma,
                         HankelContext *hankel);

#endif /* HS_REFERENCE_H */
