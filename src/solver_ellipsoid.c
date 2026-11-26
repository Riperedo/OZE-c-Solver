/**
 * @file solver_ellipsoid.c
 * @brief Generalized non-spherical Ornstein-Zernike solver for Hard Ellipsoids of Revolution
 *        (Talbot, Perera & Patey, Mol. Phys. 70(2), 285-297 (1990)).
 *
 * Implements:
 *   - Exact Perram-Wertheim (1985) contact distance via closed-form rank-2 Woodbury inversion
 *     and Brent 1D concave maximization.
 *   - 16x symmetry-reduced separable angular synthesis/analysis over (cos theta_1, cos theta_2, phi_12)
 *     with 3-case overlap-band acceleration (core / non-overlap / straddling boundary).
 *   - Arbitrary even-parity basis up to m, n <= 8, l <= 12 via NonSphericalBasis.
 *   - Percus-Yevick (PY) and Hypernetted-Chain (HNC) closures with density continuation
 *     and Anderson acceleration.
 *   - Compressibility, exact contact-virial EOS, orientational spinodal stability diagnostics,
 *     and HNC/DFT bifurcation kernels C^{mm0}(k=0).
 */

#include "solver_ellipsoid.h"
#include "anderson_mixer.h"
#include "math_aux.h"
#include "structures_nonspherical.h"
#include <gsl/gsl_integration.h>
#include <gsl/gsl_sf_legendre.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/** Close-packing volume fraction for affine-FCC hard ellipsoids: pi / (3 * sqrt(2)). */
#define ELLIPSOID_ETA_CP (M_PI / (3.0 * M_SQRT2))

double ellipsoid_perram_wertheim_contact(double kappa, double c1, double c2, double c12) {
    const double eps = kappa * kappa - 1.0;
    const double scale = (kappa >= 1.0) ? 1.0 : (1.0 / kappa);

    if (fabs(eps) < 1.0e-13) {
        return 1.0;
    }

    double one_m_c12sq = 1.0 - c12 * c12;
    if (one_m_c12sq < 0.0) {
        one_m_c12sq = 0.0;
    }
    const double c1sq = c1 * c1;
    const double c2sq = c2 * c2;
    const double c1c2c12 = c1 * c2 * c12;
    const double eps2 = eps * eps;
    const double one_p_eps = 1.0 + eps;

    /* Evaluate strictly concave S_tilde(lam) = lam*(1-lam) * rhat^T G_tilde(lam)^{-1} rhat */
    #define EVAL_STILDE(lam_val, out_val)                                                   \
        do {                                                                                \
            double _lam = (lam_val);                                                        \
            double _oml = 1.0 - _lam;                                                       \
            double _a = _oml * eps;                                                         \
            double _b = _lam * eps;                                                         \
            double _den = one_p_eps + _lam * _oml * eps2 * one_m_c12sq;                     \
            double _num = _a * c1sq * (1.0 + _b) + _b * c2sq * (1.0 + _a)                   \
                          - 2.0 * _a * _b * c1c2c12;                                        \
            (out_val) = _lam * _oml * (1.0 - _num / _den);                                  \
        } while (0)

    /* Fast exact path for symmetric orientations (c1^2 == c2^2 => maximum is exactly lam = 0.5) */
    if (fabs(c1sq - c2sq) < 1.0e-14) {
        double fhalf;
        EVAL_STILDE(0.5, fhalf);
        return (0.5 / sqrt(fhalf)) * scale;
    }

    /* Brent's 1D maximization on (0, 1) */
    const double gr = 0.3819660112501051;
    double lo = 1.0e-12;
    double hi = 1.0 - 1.0e-12;
    double x = 0.5, w = 0.5, v = 0.5;
    double fx;
    EVAL_STILDE(x, fx);
    double fw = fx, fv = fx;
    double d = 0.0, e = 0.0;

    for (int iter = 0; iter < 60; iter++) {
        double xm = 0.5 * (lo + hi);
        double tol1 = 1.0e-11 * fabs(x) + 1.0e-14;
        double tol2 = 2.0 * tol1;
        if (fabs(x - xm) <= (tol2 - 0.5 * (hi - lo))) {
            break;
        }
        double p = 0.0, q = 0.0, r = 0.0;
        if (fabs(e) > tol1) {
            r = (x - w) * (fx - fv);
            q = (x - v) * (fx - fw);
            p = (x - v) * q - (x - w) * r;
            q = 2.0 * (q - r);
            if (q > 0.0) {
                p = -p;
            } else {
                q = -q;
            }
            double etemp = e;
            e = d;
            if (fabs(p) < fabs(0.5 * q * etemp) && p > q * (lo - x) && p < q * (hi - x)) {
                d = p / q;
                double u = x + d;
                if ((u - lo) < tol2 || (hi - u) < tol2) {
                    d = (x < xm) ? tol1 : -tol1;
                }
            } else {
                e = (x < xm) ? (hi - x) : (lo - x);
                d = gr * e;
            }
        } else {
            e = (x < xm) ? (hi - x) : (lo - x);
            d = gr * e;
        }
        double u = (fabs(d) >= tol1) ? (x + d) : (x + ((d > 0.0) ? tol1 : -tol1));
        double fu;
        EVAL_STILDE(u, fu);
        if (fu >= fx) {
            if (u < x) {
                hi = x;
            } else {
                lo = x;
            }
            v = w; fv = fw;
            w = x; fw = fx;
            x = u; fx = fu;
        } else {
            if (u < x) {
                lo = u;
            } else {
                hi = u;
            }
            if (fu >= fw || w == x) {
                v = w; fv = fw;
                w = u; fw = fu;
            } else if (fu >= fv || v == x || v == w) {
                v = u; fv = fu;
            }
        }
    }

    #undef EVAL_STILDE

    return (0.5 / sqrt(fx)) * scale;
}

double ellipsoid_isihara_B2_over_Ve(double kappa) {
    if (fabs(kappa - 1.0) < 1.0e-12) {
        return 4.0;
    }
    const double Ve = (4.0 * M_PI / 3.0) * kappa;
    if (kappa > 1.0) {
        double e = sqrt(1.0 - 1.0 / (kappa * kappa));
        double S = 2.0 * M_PI * (1.0 + (kappa / e) * asin(e));
        double Rbar = 0.5 * kappa * (1.0 + ((1.0 - e * e) / (2.0 * e)) * log((1.0 + e) / (1.0 - e)));
        return 1.0 + (Rbar * S) / Ve;
    } else {
        double e = sqrt(1.0 - kappa * kappa);
        double S = 2.0 * M_PI * (1.0 + ((kappa * kappa) / (2.0 * e)) * log((1.0 + e) / (1.0 - e)));
        double Rbar = 0.5 * (kappa + (1.0 / e) * asin(e));
        return 1.0 + (Rbar * S) / Ve;
    }
}

/**
 * @brief Separable 1D Gauss-Legendre + azimuthal cosine angular quadrature grid.
 */
typedef struct {
    int n_th;           /**< Number of positive Gauss-Legendre nodes on cos(theta) in (0, 1). */
    int n_ph;           /**< Number of midpoint azimuthal nodes on phi_12 in (0, pi). */
    int n_pairs;        /**< Number of unique upper-triangular pairs = n_th * (n_th + 1) / 2. */
    int m_max;          /**< Highest molecular harmonic degree m. */
    int n_chi;          /**< Number of chi modes = m_max + 1. */
    double *c_nodes;    /**< cos(theta) nodes [n_th] in (0, 1). */
    double *w_nodes;    /**< Gauss-Legendre weights [n_th], sum = 1.0. */
    double *phi_nodes;  /**< phi_12 nodes [n_ph] in (0, pi). */
    double *cos_chi_ph; /**< Precomputed cos(chi * phi_ip) [n_chi * n_ph]. */
    double *P_chi;      /**< Precomputed sqrt(4*pi)*sphPlm(m, chi, c_i): flat per chi block. */
    int P_offset[NONSPHERICAL_MAX_M + 1]; /**< Offset of chi block [d_chi * n_th] inside P_chi. */

    /* Precomputed Perram-Wertheim contact distances (allocated for fine overlap grid only) */
    double *sigma_c;    /**< Exact contact distance [n_pairs * n_ph]. */
    double *sc_min;     /**< Minimum contact distance over phi for each pair [n_pairs]. */
    double *sc_max;     /**< Maximum contact distance over phi for each pair [n_pairs]. */
    double B2_over_Ve;  /**< Numerical second virial ratio B2 / V_e on this grid. */
} AngularQuadGrid;

static void angular_quad_free(AngularQuadGrid *q) {
    if (!q) {
        return;
    }
    free(q->c_nodes);
    free(q->w_nodes);
    free(q->phi_nodes);
    free(q->cos_chi_ph);
    free(q->P_chi);
    free(q->sigma_c);
    free(q->sc_min);
    free(q->sc_max);
    free(q);
}

static AngularQuadGrid *angular_quad_create(const NonSphericalBasis *basis,
                                            int n_th_half,
                                            int n_ph,
                                            double kappa,
                                            int build_contact_table) {
    if (!basis || n_th_half < 4 || n_ph < 8) {
        return NULL;
    }

    AngularQuadGrid *q = calloc(1, sizeof(AngularQuadGrid));
    if (!q) {
        return NULL;
    }

    q->n_th = n_th_half;
    q->n_ph = n_ph;
    q->n_pairs = n_th_half * (n_th_half + 1) / 2;
    q->m_max = basis->m_max;
    q->n_chi = basis->n_chi;

    q->c_nodes = malloc((size_t)n_th_half * sizeof(double));
    q->w_nodes = malloc((size_t)n_th_half * sizeof(double));
    q->phi_nodes = malloc((size_t)n_ph * sizeof(double));
    q->cos_chi_ph = malloc((size_t)q->n_chi * (size_t)n_ph * sizeof(double));

    int total_P = 0;
    for (int chi = 0; chi < q->n_chi; chi++) {
        q->P_offset[chi] = total_P;
        total_P += basis->chi_dim[chi] * n_th_half;
    }
    q->P_chi = malloc((size_t)total_P * sizeof(double));

    if (!q->c_nodes || !q->w_nodes || !q->phi_nodes || !q->cos_chi_ph || !q->P_chi) {
        angular_quad_free(q);
        return NULL;
    }

    /* Positive half of 2*n_th_half-point Gauss-Legendre rule on [-1, 1] */
    gsl_integration_glfixed_table *gl = gsl_integration_glfixed_table_alloc((size_t)(2 * n_th_half));
    if (!gl) {
        angular_quad_free(q);
        return NULL;
    }
    int pos_idx = 0;
    for (size_t i = 0; i < (size_t)(2 * n_th_half); i++) {
        double xi = 0.0, wi = 0.0;
        gsl_integration_glfixed_point(-1.0, 1.0, i, &xi, &wi, gl);
        if (xi > 0.0 && pos_idx < n_th_half) {
            q->c_nodes[pos_idx] = xi;
            q->w_nodes[pos_idx] = wi; /* full [-1,1] weights on positive half sum to 1.0 */
            pos_idx++;
        }
    }
    gsl_integration_glfixed_table_free(gl);

    /* Midpoint azimuthal nodes on (0, pi) */
    for (int ip = 0; ip < n_ph; ip++) {
        double phi = ((double)ip + 0.5) * M_PI / (double)n_ph;
        q->phi_nodes[ip] = phi;
        for (int chi = 0; chi < q->n_chi; chi++) {
            q->cos_chi_ph[chi * n_ph + ip] = cos((double)chi * phi);
        }
    }

    /* Normalized associated Legendre polynomials: sqrt(4*pi) * sphPlm(m, chi, x) */
    const double sqrt_4pi = sqrt(4.0 * M_PI);
    for (int chi = 0; chi < q->n_chi; chi++) {
        int d = basis->chi_dim[chi];
        int first_rank = basis->chi_first_rank[chi];
        double *P_blk = &q->P_chi[q->P_offset[chi]];
        for (int r = 0; r < d; r++) {
            int m = 2 * (first_rank + r);
            for (int it = 0; it < n_th_half; it++) {
                P_blk[r * n_th_half + it] = sqrt_4pi * gsl_sf_legendre_sphPlm(m, chi, q->c_nodes[it]);
            }
        }
    }

    if (build_contact_table) {
        q->sigma_c = malloc((size_t)q->n_pairs * (size_t)n_ph * sizeof(double));
        q->sc_min = malloc((size_t)q->n_pairs * sizeof(double));
        q->sc_max = malloc((size_t)q->n_pairs * sizeof(double));
        if (!q->sigma_c || !q->sc_min || !q->sc_max) {
            angular_quad_free(q);
            return NULL;
        }

        double avg_s3 = 0.0;
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 4) reduction(+:avg_s3)
        #endif
        for (int i1 = 0; i1 < n_th_half; i1++) {
            double c1 = q->c_nodes[i1];
            double s1 = sqrt(fmax(0.0, 1.0 - c1 * c1));
            double w1 = q->w_nodes[i1];
            int row_pair_base = i1 * n_th_half - (i1 * (i1 - 1)) / 2;

            for (int i2 = i1; i2 < n_th_half; i2++) {
                double c2 = q->c_nodes[i2];
                double s2 = sqrt(fmax(0.0, 1.0 - c2 * c2));
                double w2 = q->w_nodes[i2];
                double sym_w = (i1 == i2) ? (w1 * w2) : (2.0 * w1 * w2);
                int pair_idx = row_pair_base + (i2 - i1);
                double *sc_row = &q->sigma_c[(size_t)pair_idx * (size_t)n_ph];

                double smin = 1.0e30;
                double smax = 0.0;
                double pair_s3 = 0.0;
                for (int ip = 0; ip < n_ph; ip++) {
                    double c12 = c1 * c2 + s1 * s2 * q->cos_chi_ph[1 * n_ph + ip];
                    double sc = ellipsoid_perram_wertheim_contact(kappa, c1, c2, c12);
                    sc_row[ip] = sc;
                    if (sc < smin) smin = sc;
                    if (sc > smax) smax = sc;
                    pair_s3 += sc * sc * sc;
                }
                q->sc_min[pair_idx] = smin;
                q->sc_max[pair_idx] = smax;
                avg_s3 += sym_w * (pair_s3 / (double)n_ph);
            }
        }

        /* V_e / z^3 = (pi/6) * (kappa if kappa>=1 else 1/kappa^2) */
        double Ve_z3 = (M_PI / 6.0) * ((kappa >= 1.0) ? kappa : (1.0 / (kappa * kappa)));
        q->B2_over_Ve = ((2.0 * M_PI / 3.0) * avg_s3) / Ve_z3;
    }

    return q;
}

/**
 * @brief Evaluates the hard-ellipsoid closure (PY or HNC) at a single radial slice r_i
 *        in either the overlap shell (fine grid with 3-case acceleration) or exterior (smooth HNC grid).
 *
 * @return 0 on success, 1 if HNC exponential overflow occurred (|eta| > 40).
 */
static int apply_ellipsoid_closure_slice(const NonSphericalBasis *basis,
                                         const AngularQuadGrid *q_fine,
                                         const AngularQuadGrid *q_ext,
                                         EllipsoidClosure closure,
                                         double r_val,
                                         int in_overlap_zone,
                                         const double *eta_mnl,
                                         double *c_mnl_out) {
    const AngularQuadGrid *q = in_overlap_zone ? q_fine : q_ext;
    const int n_th = q->n_th;
    const int n_chi = basis->n_chi;

    double eta_chi[256];
    double c_chi[256];
    nonspherical_fwd_chi_point(basis, eta_mnl, eta_chi);

    /* Allocate small thread-local scratch buffers on stack (n_th <= 64 supported cleanly) */
    double T_buf[NONSPHERICAL_MAX_BLOCK_DIM * 64];
    double eta_hat[NONSPHERICAL_MAX_M + 1];
    double c_hat[NONSPHERICAL_MAX_M + 1];

    /* Store c_hat_grid[chi][i1 * n_th + i2] */
    double *c_hat_grid = calloc((size_t)n_chi * (size_t)n_th * (size_t)n_th, sizeof(double));
    double *eta_hat_grid = malloc((size_t)n_chi * (size_t)n_th * (size_t)n_th * sizeof(double));
    if (!c_hat_grid || !eta_hat_grid) {
        free(c_hat_grid);
        free(eta_hat_grid);
        return 2;
    }

    /* Step A: Separable theta synthesis -> eta_hat_grid[chi][i1, i2] */
    for (int chi = 0; chi < n_chi; chi++) {
        const int d = basis->chi_dim[chi];
        const double *E_blk = &eta_chi[basis->chi_offset[chi]];
        const double *P_blk = &q->P_chi[q->P_offset[chi]];
        const double sgn = ((chi & 1) != 0) ? -1.0 : 1.0;
        double *eh_blk = &eta_hat_grid[(size_t)chi * (size_t)n_th * (size_t)n_th];

        for (int r = 0; r < d; r++) {
            for (int i2 = 0; i2 < n_th; i2++) {
                double acc = 0.0;
                for (int c = 0; c < d; c++) {
                    acc += E_blk[r * d + c] * P_blk[c * n_th + i2];
                }
                T_buf[r * n_th + i2] = acc;
            }
        }
        for (int i1 = 0; i1 < n_th; i1++) {
            for (int i2 = i1; i2 < n_th; i2++) {
                double acc = 0.0;
                for (int r = 0; r < d; r++) {
                    acc += P_blk[r * n_th + i1] * T_buf[r * n_th + i2];
                }
                double val = sgn * acc;
                eh_blk[i1 * n_th + i2] = val;
                eh_blk[i2 * n_th + i1] = val;
            }
        }
    }

    /* Step B: Azimuthal synthesis + pointwise closure + azimuthal analysis */
    int overflow = 0;
    const int n_ph = q->n_ph;
    const double inv_n_ph = 1.0 / (double)n_ph;
    const int n_ph_smooth = q_ext->n_ph;
    const double inv_n_ph_smooth = 1.0 / (double)n_ph_smooth;

    int pair_idx = 0;
    for (int i1 = 0; i1 < n_th; i1++) {
        for (int i2 = i1; i2 < n_th; i2++, pair_idx++) {
            for (int chi = 0; chi < n_chi; chi++) {
                eta_hat[chi] = eta_hat_grid[(size_t)chi * (size_t)n_th * (size_t)n_th + (size_t)(i1 * n_th + i2)];
            }

            if (in_overlap_zone && r_val <= q->sc_min[pair_idx]) {
                /* Case 1: Strictly inside hard core for ALL phi -> exact analytical phi-integral */
                c_hat[0] = -1.0 - eta_hat[0];
                for (int chi = 1; chi < n_chi; chi++) {
                    c_hat[chi] = -eta_hat[chi];
                }
            } else if (!in_overlap_zone || r_val >= q->sc_max[pair_idx]) {
                /* Case 2: Strictly outside hard core for ALL phi */
                if (closure == ELLIPSOID_CLOSURE_PY) {
                    for (int chi = 0; chi < n_chi; chi++) {
                        c_hat[chi] = 0.0;
                    }
                } else {
                    /* Smooth HNC exterior: use compact n_ph_smooth azimuthal grid */
                    for (int chi = 0; chi < n_chi; chi++) {
                        c_hat[chi] = 0.0;
                    }
                    for (int ip = 0; ip < n_ph_smooth; ip++) {
                        double eta_val = eta_hat[0];
                        for (int chi = 1; chi < n_chi; chi++) {
                            eta_val += 2.0 * eta_hat[chi] * q_ext->cos_chi_ph[chi * n_ph_smooth + ip];
                        }
                        if (eta_val > 40.0 || !isfinite(eta_val)) {
                            overflow = 1;
                            eta_val = 40.0;
                        }
                        double c_val = exp(eta_val) - 1.0 - eta_val;
                        c_hat[0] += c_val;
                        for (int chi = 1; chi < n_chi; chi++) {
                            c_hat[chi] += c_val * q_ext->cos_chi_ph[chi * n_ph_smooth + ip];
                        }
                    }
                    for (int chi = 0; chi < n_chi; chi++) {
                        c_hat[chi] *= inv_n_ph_smooth;
                    }
                }
            } else {
                /* Case 3: Straddling contact surface -> fine azimuthal quadrature */
                const double *sc_row = &q->sigma_c[(size_t)pair_idx * (size_t)n_ph];
                for (int chi = 0; chi < n_chi; chi++) {
                    c_hat[chi] = 0.0;
                }
                for (int ip = 0; ip < n_ph; ip++) {
                    double eta_val = eta_hat[0];
                    for (int chi = 1; chi < n_chi; chi++) {
                        eta_val += 2.0 * eta_hat[chi] * q->cos_chi_ph[chi * n_ph + ip];
                    }
                    double c_val;
                    if (r_val < sc_row[ip]) {
                        c_val = -1.0 - eta_val;
                    } else if (closure == ELLIPSOID_CLOSURE_PY) {
                        c_val = 0.0;
                    } else {
                        if (eta_val > 40.0 || !isfinite(eta_val)) {
                            overflow = 1;
                            eta_val = 40.0;
                        }
                        c_val = exp(eta_val) - 1.0 - eta_val;
                    }
                    c_hat[0] += c_val;
                    for (int chi = 1; chi < n_chi; chi++) {
                        c_hat[chi] += c_val * q->cos_chi_ph[chi * n_ph + ip];
                    }
                }
                for (int chi = 0; chi < n_chi; chi++) {
                    c_hat[chi] *= inv_n_ph;
                }
            }

            for (int chi = 0; chi < n_chi; chi++) {
                double *ch_blk = &c_hat_grid[(size_t)chi * (size_t)n_th * (size_t)n_th];
                ch_blk[i1 * n_th + i2] = c_hat[chi];
                ch_blk[i2 * n_th + i1] = c_hat[chi];
            }
        }
    }

    /* Step C: Separable theta analysis -> c_chi symmetric block matrices */
    for (int chi = 0; chi < n_chi; chi++) {
        const int d = basis->chi_dim[chi];
        double *C_blk = &c_chi[basis->chi_offset[chi]];
        const double *P_blk = &q->P_chi[q->P_offset[chi]];
        const double sgn = ((chi & 1) != 0) ? -1.0 : 1.0;
        const double *ch_blk = &c_hat_grid[(size_t)chi * (size_t)n_th * (size_t)n_th];

        /* T_buf[c * n_th + i1] = sum_{i2} w[i2] * P[c][i2] * c_hat[i1, i2] */
        for (int c = 0; c < d; c++) {
            for (int i1 = 0; i1 < n_th; i1++) {
                double acc = 0.0;
                for (int i2 = 0; i2 < n_th; i2++) {
                    acc += q->w_nodes[i2] * P_blk[c * n_th + i2] * ch_blk[i1 * n_th + i2];
                }
                T_buf[c * n_th + i1] = acc;
            }
        }
        for (int r = 0; r < d; r++) {
            for (int c = r; c < d; c++) {
                double acc = 0.0;
                for (int i1 = 0; i1 < n_th; i1++) {
                    acc += q->w_nodes[i1] * P_blk[r * n_th + i1] * T_buf[c * n_th + i1];
                }
                double val = sgn * acc;
                C_blk[r * d + c] = val;
                C_blk[c * d + r] = val;
            }
        }
    }

    nonspherical_inv_chi_point(basis, c_chi, c_mnl_out);

    free(c_hat_grid);
    free(eta_hat_grid);
    return overflow;
}

/**
 * @brief Evaluates full-grid hard-ellipsoid closure c_new[u][ir] from eta[u][ir].
 *
 * Exploits three spatial zones:
 *   Zone 1 (r <= 1.0): exact full overlap -> c^{mnl} = -delta_{m0,n0,l0} - eta^{mnl}.
 *   Zone 2 (1.0 < r < z_max): fine angular quadrature with 3-case boundary acceleration.
 *   Zone 3 (r >= z_max): zero for PY; smooth exterior angular quadrature for HNC.
 */
static int apply_ellipsoid_closure_all(const NonSphericalBasis *basis,
                                       const AngularQuadGrid *q_fine,
                                       const AngularQuadGrid *q_ext,
                                       EllipsoidClosure closure,
                                       const double *r_grid,
                                       double dr,
                                       int nodes,
                                       double z_max,
                                       const double *const *eta,
                                       double **c_new) {
    const int n_unique = basis->n_unique;
    const int idx000 = basis->idx_000;
    const int is_sphere = (fabs(z_max - 1.0) < 1.0e-12) ? 1 : 0;
    int any_overflow = 0;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 4) reduction(|:any_overflow)
    #endif
    for (int ir = 0; ir < nodes; ir++) {
        double r_val = r_grid[ir];

        /* Exact spherical limit (kappa == 1.0): sub-cell core fraction at r = 1.0 eliminates O(dr) bias */
        if (is_sphere) {
            double r_lo = r_val - 0.5 * dr;
            double r_hi = r_val + 0.5 * dr;
            if (r_hi <= 1.0) {
                for (int u = 0; u < n_unique; u++) {
                    c_new[u][ir] = ((u == idx000) ? -1.0 : 0.0) - eta[u][ir];
                }
            } else if (r_lo >= 1.0) {
                for (int u = 0; u < n_unique; u++) {
                    if (u == idx000 && closure == ELLIPSOID_CLOSURE_HNC) {
                        double ev = eta[u][ir];
                        if (ev > 40.0 || !isfinite(ev)) { any_overflow = 1; ev = 40.0; }
                        c_new[u][ir] = exp(ev) - 1.0 - ev;
                    } else {
                        c_new[u][ir] = 0.0;
                    }
                }
            } else {
                double f_core = (1.0 - r_lo) / dr;
                for (int u = 0; u < n_unique; u++) {
                    if (u == idx000) {
                        double ev = eta[u][ir];
                        double c_in = -1.0 - ev;
                        double c_out = 0.0;
                        if (closure == ELLIPSOID_CLOSURE_HNC) {
                            if (ev > 40.0 || !isfinite(ev)) { any_overflow = 1; ev = 40.0; }
                            c_out = exp(ev) - 1.0 - ev;
                        }
                        c_new[u][ir] = f_core * c_in + (1.0 - f_core) * c_out;
                    } else {
                        c_new[u][ir] = -f_core * eta[u][ir];
                    }
                }
            }
            continue;
        }

        /* Zone 1: Inner hard core (r <= min(a,b) = 1.0) */
        if (r_val <= 1.0 - 1.0e-12) {
            for (int u = 0; u < n_unique; u++) {
                c_new[u][ir] = ((u == idx000) ? -1.0 : 0.0) - eta[u][ir];
            }
            continue;
        }

        /* Zone 3 (PY): Outside maximum contact diameter -> c = 0 identically */
        if (r_val >= z_max + 1.0e-12 && closure == ELLIPSOID_CLOSURE_PY) {
            for (int u = 0; u < n_unique; u++) {
                c_new[u][ir] = 0.0;
            }
            continue;
        }

        double eta_pt[64];
        double c_pt[64];
        for (int u = 0; u < n_unique; u++) {
            eta_pt[u] = eta[u][ir];
        }

        int in_overlap = (r_val < z_max + 1.0e-12) ? 1 : 0;
        int rc = apply_ellipsoid_closure_slice(basis, q_fine, q_ext, closure,
                                               r_val, in_overlap, eta_pt, c_pt);
        if (rc != 0) {
            any_overflow = 1;
        }
        for (int u = 0; u < n_unique; u++) {
            c_new[u][ir] = c_pt[u];
        }
    }

    return any_overflow;
}

/**
 * @brief 4-point Lagrange cubic interpolation on uniform radial grid r[i] = (i+1)*dr.
 */
static double interp_uniform_cubic(const double *f, int nodes, double dr, double r_target) {
    double pos = r_target / dr - 1.0;
    if (pos <= 0.0) {
        return f[0];
    }
    if (pos >= (double)(nodes - 1)) {
        return f[nodes - 1];
    }
    int i0 = (int)floor(pos) - 1;
    if (i0 < 0) i0 = 0;
    if (i0 > nodes - 4) i0 = nodes - 4;

    double t = pos - (double)i0; /* in [0, 3] */
    double f0 = f[i0];
    double f1 = f[i0 + 1];
    double f2 = f[i0 + 2];
    double f3 = f[i0 + 3];

    double L0 = -(t - 1.0) * (t - 2.0) * (t - 3.0) / 6.0;
    double L1 =  t * (t - 2.0) * (t - 3.0) / 2.0;
    double L2 = -t * (t - 1.0) * (t - 3.0) / 2.0;
    double L3 =  t * (t - 1.0) * (t - 2.0) / 6.0;
    return L0 * f0 + L1 * f1 + L2 * f2 + L3 * f3;
}

/**
 * @brief Computes exact contact-virial compressibility factor Z_v = beta*P / rho:
 *        Z_v = 1 + (2*pi*rho / 3) * < sigma_c(Omega)^3 * y(sigma_c(Omega), Omega) >_Omega
 *        where y(r, Omega) = exp(eta) for HNC and (1 + eta) for PY, interpolated smoothly
 *        from the converged indirect correlation eta^{mnl}(r) at exact contact r = sigma_c(Omega).
 */
static double compute_ellipsoid_virial_Z(const NonSphericalBasis *basis,
                                         const AngularQuadGrid *q_fine,
                                         EllipsoidClosure closure,
                                         double rho,
                                         double dr,
                                         int nodes,
                                         const double *const *eta) {
    const int n_th = q_fine->n_th;
    const int n_ph = q_fine->n_ph;
    const int n_unique = basis->n_unique;
    const int n_chi = basis->n_chi;

    double avg_s3_y = 0.0;

    #ifdef _OPENMP
    #pragma omp parallel for schedule(dynamic, 2) reduction(+:avg_s3_y)
    #endif
    for (int i1 = 0; i1 < n_th; i1++) {
        double eta_pt[64];
        double eta_chi[256];
        double w1 = q_fine->w_nodes[i1];
        int row_pair_base = i1 * n_th - (i1 * (i1 - 1)) / 2;

        for (int i2 = i1; i2 < n_th; i2++) {
            double w2 = q_fine->w_nodes[i2];
            double sym_w = (i1 == i2) ? (w1 * w2) : (2.0 * w1 * w2);
            int pair_idx = row_pair_base + (i2 - i1);
            const double *sc_row = &q_fine->sigma_c[(size_t)pair_idx * (size_t)n_ph];

            double pair_acc = 0.0;
            for (int ip = 0; ip < n_ph; ip++) {
                double rc = sc_row[ip];
                for (int u = 0; u < n_unique; u++) {
                    eta_pt[u] = interp_uniform_cubic(eta[u], nodes, dr, rc);
                }
                nonspherical_fwd_chi_point(basis, eta_pt, eta_chi);

                double eta_val = 0.0;
                for (int chi = 0; chi < n_chi; chi++) {
                    const int d = basis->chi_dim[chi];
                    const double *E_blk = &eta_chi[basis->chi_offset[chi]];
                    const double *P_blk = &q_fine->P_chi[q_fine->P_offset[chi]];
                    const double sgn = ((chi & 1) != 0) ? -1.0 : 1.0;
                    const double mult = (chi == 0) ? 1.0 : (2.0 * q_fine->cos_chi_ph[chi * n_ph + ip]);

                    double bil = 0.0;
                    for (int r = 0; r < d; r++) {
                        double p1 = P_blk[r * n_th + i1];
                        double row_sum = 0.0;
                        for (int c = 0; c < d; c++) {
                            row_sum += E_blk[r * d + c] * P_blk[c * n_th + i2];
                        }
                        bil += p1 * row_sum;
                    }
                    eta_val += mult * sgn * bil;
                }

                double y_contact = (closure == ELLIPSOID_CLOSURE_HNC)
                                   ? exp(fmin(eta_val, 40.0))
                                   : (1.0 + eta_val);
                pair_acc += rc * rc * rc * y_contact;
            }
            avg_s3_y += sym_w * (pair_acc / (double)n_ph);
        }
    }

    return 1.0 + (2.0 * M_PI * rho / 3.0) * avg_s3_y;
}

/**
 * @brief Exact k=0 spatial integral C^{mm0}(k=0) = 4*pi * int_0^{r_max} r^2 c^{mm0}(r) dr.
 */
static double integrate_k0_moment(const double *r, const double *f, int nodes, double dr) {
    /* Trapezoidal rule including exact r=0 endpoint where r^2 f(r) = 0 */
    double sum = 0.0;
    for (int i = 0; i < nodes - 1; i++) {
        sum += r[i] * r[i] * f[i];
    }
    sum += 0.5 * r[nodes - 1] * r[nodes - 1] * f[nodes - 1];
    return 4.0 * M_PI * dr * sum;
}

/**
 * @brief Optional warm-start loader for eta^{mnl}(r) from a previous ellipsoid_eta_mnl.dat file.
 */
static int load_eta_warmstart(const char *filepath, const NonSphericalBasis *basis,
                              const double *r, int nodes, double **eta) {
    FILE *fp = fopen(filepath, "r");
    if (!fp) {
        fprintf(stderr, "Warning: Could not open ellipsoid warm-start file '%s'; using cold start.\n", filepath);
        return -1;
    }

    /* Count data rows */
    char line[4096];
    int cap = 1024;
    int nrows = 0;
    double *r_in = malloc((size_t)cap * sizeof(double));
    double **vals_in = calloc((size_t)basis->n_unique, sizeof(double *));
    if (!r_in || !vals_in) {
        fclose(fp);
        free(r_in);
        free(vals_in);
        return -1;
    }
    for (int u = 0; u < basis->n_unique; u++) {
        vals_in[u] = malloc((size_t)cap * sizeof(double));
        if (!vals_in[u]) {
            for (int j = 0; j < u; j++) free(vals_in[j]);
            free(vals_in);
            free(r_in);
            fclose(fp);
            return -1;
        }
    }

    while (fgets(line, sizeof(line), fp)) {
        if (line[0] == '#' || line[0] == '\n' || line[0] == '\r') {
            continue;
        }
        if (nrows >= cap) {
            cap *= 2;
            double *tmp_r = realloc(r_in, (size_t)cap * sizeof(double));
            if (!tmp_r) break;
            r_in = tmp_r;
            int alloc_ok = 1;
            for (int u = 0; u < basis->n_unique; u++) {
                double *tmp_v = realloc(vals_in[u], (size_t)cap * sizeof(double));
                if (!tmp_v) { alloc_ok = 0; break; }
                vals_in[u] = tmp_v;
            }
            if (!alloc_ok) break;
        }

        char *ptr = line;
        char *endptr = NULL;
        double rv = strtod(ptr, &endptr);
        if (endptr == ptr) continue;
        r_in[nrows] = rv;
        ptr = endptr;
        for (int u = 0; u < basis->n_unique; u++) {
            double vv = strtod(ptr, &endptr);
            if (endptr == ptr) {
                vv = 0.0;
            } else {
                ptr = endptr;
            }
            vals_in[u][nrows] = vv;
        }
        nrows++;
    }
    fclose(fp);

    if (nrows < 2) {
        for (int u = 0; u < basis->n_unique; u++) free(vals_in[u]);
        free(vals_in);
        free(r_in);
        return -1;
    }

    /* Linearly interpolate onto current radial grid */
    for (int i = 0; i < nodes; i++) {
        double ri = r[i];
        if (ri <= r_in[0]) {
            for (int u = 0; u < basis->n_unique; u++) eta[u][i] = vals_in[u][0];
        } else if (ri >= r_in[nrows - 1]) {
            for (int u = 0; u < basis->n_unique; u++) eta[u][i] = 0.0;
        } else {
            int lo = 0, hi = nrows - 1;
            while (hi - lo > 1) {
                int mid = (lo + hi) / 2;
                if (r_in[mid] <= ri) lo = mid; else hi = mid;
            }
            double t = (ri - r_in[lo]) / (r_in[hi] - r_in[lo]);
            for (int u = 0; u < basis->n_unique; u++) {
                eta[u][i] = (1.0 - t) * vals_in[u][lo] + t * vals_in[u][hi];
            }
        }
    }

    for (int u = 0; u < basis->n_unique; u++) free(vals_in[u]);
    free(vals_in);
    free(r_in);
    return 0;
}

int solver_ellipsoid_run(const EllipsoidSolverConfig *cfg) {
    if (!cfg || cfg->aspect_ratio <= 0.0 || cfg->rho_cp_frac <= 0.0 || cfg->nodes <= 1) {
        fprintf(stderr, "Error: Invalid configuration passed to solver_ellipsoid_run.\n");
        return 1;
    }

    const double kappa = cfg->aspect_ratio;
    const double rho_cp_target = cfg->rho_cp_frac;
    const double z_max = (kappa >= 1.0) ? kappa : (1.0 / kappa);
    const double eta_target = ELLIPSOID_ETA_CP * rho_cp_target;
    const double Ve_z3 = (M_PI / 6.0) * ((kappa >= 1.0) ? kappa : (1.0 / (kappa * kappa)));
    const double rho_target = eta_target / Ve_z3;

    const int m_max = (cfg->m_max > 0) ? cfg->m_max : 6;
    const int l_max = (cfg->l_max > 0) ? cfg->l_max : ((2 * m_max < 10) ? (2 * m_max) : 10);
    const int nodes = cfg->nodes;

    /* Default rmax following Talbot, Perera & Patey (1990): dr = 0.01 for a/b <= 3 (prolate),
     * dr = 0.02 for a/b = 5 and oblate a/b = 1/3 at N = 1024. */
    double rmax = cfg->rmax;
    if (rmax <= 0.0) {
        double dr_def = (z_max <= 3.01 && kappa >= 1.0) ? 0.01 : 0.02;
        rmax = dr_def * (double)nodes;
        if (rmax < 3.0 * z_max) {
            rmax = 3.0 * z_max;
        }
    }

    const int n_th_half = (cfg->quad_theta_half > 0) ? cfg->quad_theta_half : 32;
    const int n_ph = (cfg->quad_phi > 0) ? cfg->quad_phi : 48;
    const int n_th_ext = (m_max >= 6) ? 10 : 8;
    const int n_ph_ext = (m_max >= 6) ? 16 : 12;

    if (n_th_half > 64) {
        fprintf(stderr, "Error: --quad-theta must be <= 64 (half-interval points, got %d).\n", n_th_half);
        return 1;
    }

    const char *out_dir = (cfg->output_dir && cfg->output_dir[0] != '\0') ? cfg->output_dir : "output";
    const char *closure_name = (cfg->closure == ELLIPSOID_CLOSURE_HNC) ? "HNC" : "PY";
    const double tol = (cfg->tol > 0.0) ? cfg->tol : 1.0e-6;
    const int max_iter_final = (cfg->max_iter > 0) ? cfg->max_iter : 600;

    int status = 1;
    NonSphericalBasis *basis = NULL;
    HankelContext *hankel = NULL;
    AngularQuadGrid *q_fine = NULL;
    AngularQuadGrid *q_ext = NULL;
    AndersonMixer *mixer = NULL;
    ProjectionMatrix *c_mat = NULL;
    ProjectionMatrix *c_new_mat = NULL;
    ProjectionMatrix *eta_mat = NULL;
    ProjectionMatrix *h_mat = NULL;
    ProjectionMatrix *C_k = NULL;
    ProjectionMatrix *H_k = NULL;
    double *N_k = NULL;
    double *c_flat = NULL;
    double *c_new_flat = NULL;
    double *c_next_flat = NULL;
    double *rho_stages = NULL;

    basis = nonspherical_basis_create(m_max, l_max);
    if (!basis) {
        fprintf(stderr, "Error: Failed to construct non-spherical basis (m_max=%d, l_max=%d).\n", m_max, l_max);
        goto cleanup;
    }

    printf("\n=========================================================================\n");
    printf("Initializing Hard Ellipsoids of Revolution OZ Solver (Potential 17)\n");
    printf("Closure: %s | Aspect Ratio a/b: %.4f (%s)\n",
           closure_name, kappa, (kappa > 1.0 + 1e-12) ? "prolate" : ((kappa < 1.0 - 1e-12) ? "oblate" : "sphere"));
    printf("Basis: m,n <= %d, l <= %d (%d unique / %d full rotational invariants)\n",
           basis->m_max, basis->l_max, basis->n_unique, basis->n_full);
    printf("Target rho/rho_cp: %.5f | Packing eta: %.5f | rho*z^3: %.5f\n",
           rho_cp_target, eta_target, rho_target);
    printf("Grid: N = %d, rmax/z = %.3f (dr/z = %.5f) | Quad: n_th=%d (full %d), n_ph=%d\n",
           nodes, rmax, rmax / (double)nodes, n_th_half, 2 * n_th_half, n_ph);
    printf("=========================================================================\n");

    hankel = hankel_context_create(nodes, rmax, basis->l_max, HANKEL_BACKEND_MATRIX);
    q_fine = angular_quad_create(basis, n_th_half, n_ph, kappa, 1);
    q_ext  = angular_quad_create(basis, n_th_ext, n_ph_ext, kappa, 0);

    const int n_unique = basis->n_unique;
    const size_t total_dim = (size_t)n_unique * (size_t)nodes;

    c_mat     = create_projection_matrix(n_unique, nodes);
    c_new_mat = create_projection_matrix(n_unique, nodes);
    eta_mat   = create_projection_matrix(n_unique, nodes);
    h_mat     = create_projection_matrix(n_unique, nodes);
    C_k       = create_projection_matrix(n_unique, nodes);
    H_k       = create_projection_matrix(n_unique, nodes);
    mixer     = anderson_mixer_create(5, total_dim, 0.35);

    N_k         = malloc((size_t)nodes * sizeof(double));
    c_flat      = malloc(total_dim * sizeof(double));
    c_new_flat  = malloc(total_dim * sizeof(double));
    c_next_flat = malloc(total_dim * sizeof(double));

    if (!hankel || !q_fine || !q_ext || !c_mat || !c_new_mat || !eta_mat ||
        !h_mat || !C_k || !H_k || !mixer || !N_k || !c_flat || !c_new_flat || !c_next_flat) {
        fprintf(stderr, "Error: Memory allocation failed in solver_ellipsoid_run.\n");
        goto cleanup;
    }

    for (int u = 0; u < n_unique; u++) {
        set_projection_label(c_mat, u, basis->channels[u].label);
        set_projection_label(eta_mat, u, basis->channels[u].label);
        set_projection_label(h_mat, u, basis->channels[u].label);
        set_projection_label(C_k, u, basis->channels[u].label);
        set_projection_label(H_k, u, basis->channels[u].label);
    }

    const double b2_exact = ellipsoid_isihara_B2_over_Ve(kappa);
    printf("Perram-Wertheim B2/Ve check: numerical = %.7f | Isihara exact = %.7f (rel err = %.2e)\n",
           q_fine->B2_over_Ve, b2_exact, fabs(q_fine->B2_over_Ve - b2_exact) / b2_exact);

    /* Optional warm-start from prior eta file */
    int warm_loaded = 0;
    if (cfg->init_eta_file && cfg->init_eta_file[0] != '\0') {
        if (load_eta_warmstart(cfg->init_eta_file, basis, hankel->r, nodes, eta_mat->data) == 0) {
            warm_loaded = 1;
            printf("Loaded warm-start indirect correlation eta^{mnl}(r) from: %s\n", cfg->init_eta_file);
        }
    }

    /* Construct density continuation schedule */
    int num_stages = 1;
    if (!warm_loaded && (cfg->use_ramp || cfg->ramp_steps > 1 || rho_cp_target > 0.25)) {
        if (cfg->ramp_steps > 1) {
            num_stages = cfg->ramp_steps;
        } else {
            double step_sz = (cfg->closure == ELLIPSOID_CLOSURE_HNC) ? 0.08 : 0.12;
            num_stages = (int)ceil(rho_cp_target / step_sz);
            if (num_stages < 2) num_stages = 2;
            if (num_stages > 16) num_stages = 16;
        }
    }

    rho_stages = malloc((size_t)num_stages * sizeof(double));
    if (!rho_stages) {
        fprintf(stderr, "Error: Allocation failed for rho_stages.\n");
        goto cleanup;
    }
    if (num_stages == 1) {
        rho_stages[0] = rho_cp_target;
    } else {
        double rho_start = fmin(0.05, 0.5 * rho_cp_target);
        for (int s = 0; s < num_stages; s++) {
            double frac = (double)s / (double)(num_stages - 1);
            rho_stages[s] = rho_start + frac * (rho_cp_target - rho_start);
        }
        rho_stages[num_stages - 1] = rho_cp_target;
        printf("Density continuation enabled: %d stages from rho/rho_cp = %.4f up to %.4f\n",
               num_stages, rho_stages[0], rho_cp_target);
    }

    /* Initialize c from Mayer step (eta = 0) or from loaded warm-start eta */
    apply_ellipsoid_closure_all(basis, q_fine, q_ext, cfg->closure,
                                hankel->r, hankel->dr, nodes, z_max,
                                (const double *const *)eta_mat->data, c_mat->data);

    int final_converged = 0;
    int final_iters = 0;
    double final_rms = 1.0;

    for (int stage = 0; stage < num_stages; stage++) {
        const double stage_rho_cp = rho_stages[stage];
        const double stage_rho = (ELLIPSOID_ETA_CP * stage_rho_cp) / Ve_z3;
        const int is_final = (stage == num_stages - 1);
        const double stage_tol = is_final ? tol : fmax(tol * 20.0, 1.0e-4);
        const int stage_max_iter = is_final ? max_iter_final : 180;

        double alpha_mix = (cfg->mix_alpha > 0.0)
                           ? cfg->mix_alpha
                           : ((cfg->closure == ELLIPSOID_CLOSURE_HNC) ? 0.25 : 0.35);
        if (stage_rho_cp > 0.45 && cfg->mix_alpha <= 0.0) {
            alpha_mix = (cfg->closure == ELLIPSOID_CLOSURE_HNC) ? 0.15 : 0.25;
        }
        anderson_mixer_reset(mixer);
        anderson_mixer_set_alpha(mixer, alpha_mix);

        if (num_stages > 1) {
            printf(">>> [Stage %d/%d] rho/rho_cp = %.5f (rho*z^3 = %.5f, alpha = %.2f) <<<\n",
                   stage + 1, num_stages, stage_rho_cp, stage_rho, alpha_mix);
        }

        int converged = 0;
        int iter_done = 0;
        double rms_err = 1.0;
        int consec_unstable = 0;

        for (int iter = 0; iter < stage_max_iter; iter++) {
            iter_done = iter + 1;

            /* 1. Forward Hankel transforms for all unique channels */
            for (int u = 0; u < n_unique; u++) {
                hankel_forward(hankel, basis->channels[u].l, c_mat->data[u], C_k->data[u]);
            }

            /* 2. Solve k-space OZ matrix blocks across all chi */
            OZKSpaceDiag oz_diag;
            nonspherical_solve_oz_kspace(basis, (const double *const *)C_k->data, H_k->data,
                                         nodes, stage_rho, 0, &oz_diag);

            /* 3. Inverse Hankel transforms of smooth indirect correlation N_k = H_k - C_k -> eta(r) */
            for (int u = 0; u < n_unique; u++) {
                for (int ik = 0; ik < nodes; ik++) {
                    N_k[ik] = H_k->data[u][ik] - C_k->data[u][ik];
                }
                hankel_inverse(hankel, basis->channels[u].l, N_k, eta_mat->data[u]);
            }

            /* 4. Apply angular hard-ellipsoid closure (PY or HNC) */
            int ovf = apply_ellipsoid_closure_all(basis, q_fine, q_ext, cfg->closure,
                                                  hankel->r, hankel->dr, nodes, z_max,
                                                  (const double *const *)eta_mat->data,
                                                  c_new_mat->data);

            /* 5. Flatten and compute RMS residual */
            double sum_sq = 0.0;
            int has_nan = 0;
            for (int u = 0; u < n_unique; u++) {
                size_t off = (size_t)u * (size_t)nodes;
                for (int i = 0; i < nodes; i++) {
                    double cv = c_mat->data[u][i];
                    double nv = c_new_mat->data[u][i];
                    if (!isfinite(nv)) {
                        has_nan = 1;
                    }
                    double diff = nv - cv;
                    sum_sq += diff * diff;
                    c_flat[off + (size_t)i] = cv;
                    c_new_flat[off + (size_t)i] = nv;
                }
            }
            rms_err = sqrt(sum_sq / (double)total_dim);

            if (has_nan || ovf || oz_diag.singular_count > 0 || oz_diag.n_nonpos_blocks > 0) {
                consec_unstable++;
                if (has_nan || ovf || consec_unstable >= 15) {
                    /* Damp back and switch to conservative Picard if transient; abort if persistent */
                    if (alpha_mix > 0.03 && !has_nan && consec_unstable < 30) {
                        alpha_mix *= 0.5;
                        anderson_mixer_reset(mixer);
                        anderson_mixer_set_alpha(mixer, alpha_mix);
                        for (int u = 0; u < n_unique; u++) {
                            for (int i = 0; i < nodes; i++) {
                                c_mat->data[u][i] = (1.0 - alpha_mix) * c_mat->data[u][i]
                                                    + alpha_mix * c_new_mat->data[u][i];
                            }
                        }
                        continue;
                    }
                    fprintf(stderr, "Solver aborted at stage %d (rho/rho_cp = %.5f, iter %d): "
                                    "instability detected (nonpos_blocks=%d, singular=%d, ovf=%d, rms=%.3e).\n",
                            stage + 1, stage_rho_cp, iter_done,
                            oz_diag.n_nonpos_blocks, oz_diag.singular_count, ovf, rms_err);
                    goto cleanup;
                }
            } else {
                consec_unstable = 0;
            }

            if (is_final && (iter == 0 || (iter + 1) % 25 == 0 || rms_err < stage_tol)) {
                printf("  Iter %4d | RMS error: %.3e | nonpos blocks: %d\n",
                       iter_done, rms_err, oz_diag.n_nonpos_blocks);
            }

            if (rms_err < stage_tol && oz_diag.n_nonpos_blocks == 0) {
                /* Accept final updated c */
                for (int u = 0; u < n_unique; u++) {
                    memcpy(c_mat->data[u], c_new_mat->data[u], (size_t)nodes * sizeof(double));
                }
                converged = 1;
                break;
            }

            /* 6. Update via Anderson mixer (or Picard on first 2 iterations of each stage) */
            if (iter < 2 || oz_diag.n_nonpos_blocks > 0) {
                for (size_t k = 0; k < total_dim; k++) {
                    c_next_flat[k] = (1.0 - alpha_mix) * c_flat[k] + alpha_mix * c_new_flat[k];
                }
            } else {
                anderson_mixer_step(mixer, c_flat, c_new_flat, c_next_flat);
            }

            for (int u = 0; u < n_unique; u++) {
                memcpy(c_mat->data[u], &c_next_flat[(size_t)u * (size_t)nodes], (size_t)nodes * sizeof(double));
            }
        }

        if (!converged) {
            fprintf(stderr, "Error: Hard-ellipsoid %s solver did not converge at rho/rho_cp = %.5f "
                            "(final RMS = %.3e after %d iterations).\n",
                    closure_name, stage_rho_cp, rms_err, iter_done);
            goto cleanup;
        }

        if (is_final) {
            final_converged = 1;
            final_iters = iter_done;
            final_rms = rms_err;
        }
    }

    /* Final consistent evaluation of C_k, H_k (with exact eigenvalues), eta(r), h(r) = c(r) + eta(r) */
    for (int u = 0; u < n_unique; u++) {
        hankel_forward(hankel, basis->channels[u].l, c_mat->data[u], C_k->data[u]);
    }
    OZKSpaceDiag final_diag;
    nonspherical_solve_oz_kspace(basis, (const double *const *)C_k->data, H_k->data,
                                 nodes, rho_target, 1, &final_diag);
    for (int u = 0; u < n_unique; u++) {
        for (int ik = 0; ik < nodes; ik++) {
            N_k[ik] = H_k->data[u][ik] - C_k->data[u][ik];
        }
        hankel_inverse(hankel, basis->channels[u].l, N_k, eta_mat->data[u]);
        for (int ir = 0; ir < nodes; ir++) {
            h_mat->data[u][ir] = c_mat->data[u][ir] + eta_mat->data[u][ir];
        }
    }

    /* Convert h^{mnl} -> g^{mnl} (only g^{000} = 1 + h^{000}; all other g^{mnl} = h^{mnl}) */
    const int idx000 = basis->idx_000;
    for (int ir = 0; ir < nodes; ir++) {
        h_mat->data[idx000][ir] += 1.0;
    }

    /* Ensure output directory exists */
    if (ensure_directory_recursive(out_dir) != 0) {
        fprintf(stderr, "Error: Could not create output directory '%s'.\n", out_dir);
        goto cleanup;
    }

    /* Export 1: Intermolecular-frame spherical harmonic projections g_{mn,chi}(r) (Talbot et al. Eq. 5) */
    {
        char path[512];
        snprintf(path, sizeof(path), "%s/ellipsoid_g_mnx.dat", out_dir);
        FILE *fp = fopen(path, "w");
        if (!fp) {
            fprintf(stderr, "Error: Could not write '%s'.\n", path);
            goto cleanup;
        }
        fprintf(fp, "# Hard Ellipsoids of Revolution (%s): a/b = %.6f, rho/rho_cp = %.6f, eta = %.6f, m_max = %d, l_max = %d\n",
                closure_name, kappa, rho_cp_target, eta_target, basis->m_max, basis->l_max);
        fprintf(fp, "# Spherical-harmonic projections g_{mn,chi}(r) (Talbot, Perera & Patey 1990, Eqs. 3 & 5)\n");
        fprintf(fp, "# r/z\tg_000\tg_200\tg_220\tg_221\tg_222\tg_400\tg_420\tg_440\n");
        for (int ir = 0; ir < nodes; ir++) {
            double g000 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 0, 0, 0);
            double g200 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 2, 0, 0);
            double g220 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 2, 2, 0);
            double g221 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 2, 2, 1);
            double g222 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 2, 2, 2);
            double g400 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 4, 0, 0);
            double g420 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 4, 2, 0);
            double g440 = nonspherical_eval_chi_proj(basis, (const double *const *)h_mat->data, ir, 4, 4, 0);
            fprintf(fp, "%.8f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                    hankel->r[ir], g000, g200, g220, g221, g222, g400, g420, g440);
        }
        fclose(fp);
        printf("Saved %s\n", path);
    }

    /* Export 2: Full unique rotational invariant projections g^{mnl}(r) (Talbot et al. Eq. 1a) */
    {
        char path[512];
        snprintf(path, sizeof(path), "%s/ellipsoid_g_mnl.dat", out_dir);
        FILE *fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "# Rotational invariants g^{mnl}(r) (%s, a/b=%.6f, rho/rho_cp=%.6f)\n",
                    closure_name, kappa, rho_cp_target);
            fprintf(fp, "# r/z");
            for (int u = 0; u < n_unique; u++) {
                fprintf(fp, "\tg_%s", basis->channels[u].label);
            }
            fprintf(fp, "\n");
            for (int ir = 0; ir < nodes; ir++) {
                fprintf(fp, "%.8f", hankel->r[ir]);
                for (int u = 0; u < n_unique; u++) {
                    fprintf(fp, "\t%.8e", h_mat->data[u][ir]);
                }
                fprintf(fp, "\n");
            }
            fclose(fp);
        }
    }

    /* Export 3: Fourier-space structure factors and direct correlation functions */
    {
        char path[512];
        snprintf(path, sizeof(path), "%s/ellipsoid_sk.dat", out_dir);
        FILE *fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "# k*z\tS000(k)\tH220(k)\tH440(k)\tC000(k)\tC220(k)\tC440(k)"
                        "\tS220(k)\tS440(k)\tS02_0(k)\tS22_0(k)\tS22_1(k)\tS22_2(k)\n");
            for (int ik = 0; ik < nodes; ik++) {
                double S000 = 1.0 + rho_target * H_k->data[idx000][ik];
                double H220 = (basis->idx_220 >= 0) ? H_k->data[basis->idx_220][ik] : 0.0;
                double H440 = (basis->idx_440 >= 0) ? H_k->data[basis->idx_440][ik] : 0.0;
                double C000 = C_k->data[idx000][ik];
                double C220 = (basis->idx_220 >= 0) ? C_k->data[basis->idx_220][ik] : 0.0;
                double C440 = (basis->idx_440 >= 0) ? C_k->data[basis->idx_440][ik] : 0.0;
                double S220 = 1.0 + (rho_target / sqrt(5.0)) * H220;
                double S440 = 1.0 + (rho_target / 3.0) * H440;
                double S02_0 = (basis->m_max >= 2)
                               ? (rho_target * nonspherical_eval_chi_proj(basis, (const double *const *)H_k->data, ik, 0, 2, 0))
                               : 0.0;
                double S22_0 = (basis->m_max >= 2)
                               ? (1.0 + rho_target * nonspherical_eval_chi_proj(basis, (const double *const *)H_k->data, ik, 2, 2, 0))
                               : 1.0;
                double S22_1 = (basis->m_max >= 2)
                               ? (1.0 - rho_target * nonspherical_eval_chi_proj(basis, (const double *const *)H_k->data, ik, 2, 2, 1))
                               : 1.0;
                double S22_2 = (basis->m_max >= 2)
                               ? (1.0 + rho_target * nonspherical_eval_chi_proj(basis, (const double *const *)H_k->data, ik, 2, 2, 2))
                               : 1.0;
                fprintf(fp, "%.8f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e"
                            "\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                        hankel->k[ik], S000, H220, H440, C000, C220, C440,
                        S220, S440, S02_0, S22_0, S22_1, S22_2);
            }
            fclose(fp);
        }
    }

    /* Export 4 (optional): c^{mnl}(r) and eta^{mnl}(r) profiles for warm-start / analysis */
    if (cfg->save_gamma) {
        char path_c[512], path_e[512];
        snprintf(path_c, sizeof(path_c), "%s/ellipsoid_c_mnl.dat", out_dir);
        snprintf(path_e, sizeof(path_e), "%s/ellipsoid_eta_mnl.dat", out_dir);
        FILE *fpc = fopen(path_c, "w");
        FILE *fpe = fopen(path_e, "w");
        if (fpc && fpe) {
            fprintf(fpc, "# r/z");
            fprintf(fpe, "# r/z");
            for (int u = 0; u < n_unique; u++) {
                fprintf(fpc, "\tc_%s", basis->channels[u].label);
                fprintf(fpe, "\teta_%s", basis->channels[u].label);
            }
            fprintf(fpc, "\n");
            fprintf(fpe, "\n");
            for (int ir = 0; ir < nodes; ir++) {
                fprintf(fpc, "%.8f", hankel->r[ir]);
                fprintf(fpe, "%.8f", hankel->r[ir]);
                for (int u = 0; u < n_unique; u++) {
                    fprintf(fpc, "\t%.10e", c_mat->data[u][ir]);
                    fprintf(fpe, "\t%.10e", eta_mat->data[u][ir]);
                }
                fprintf(fpc, "\n");
                fprintf(fpe, "\n");
            }
        }
        if (fpc) fclose(fpc);
        if (fpe) fclose(fpe);
    }

    /* Compute thermodynamic & orientational stability metrics */
    const double C000_k0 = integrate_k0_moment(hankel->r, c_mat->data[idx000], nodes, hankel->dr);
    const double C220_k0 = (basis->idx_220 >= 0)
                           ? integrate_k0_moment(hankel->r, c_mat->data[basis->idx_220], nodes, hankel->dr)
                           : 0.0;
    const double C440_k0 = (basis->idx_440 >= 0)
                           ? integrate_k0_moment(hankel->r, c_mat->data[basis->idx_440], nodes, hankel->dr)
                           : 0.0;
    const double C660_k0 = (basis->idx_660 >= 0)
                           ? integrate_k0_moment(hankel->r, c_mat->data[basis->idx_660], nodes, hankel->dr)
                           : 0.0;

    const double inv_chi_T = 1.0 - rho_target * C000_k0;
    const double S000_k0   = (fabs(inv_chi_T) > 1.0e-12) ? (1.0 / inv_chi_T) : NAN;
    const double D2 = 1.0 - (rho_target / sqrt(5.0)) * C220_k0;
    const double g2 = (fabs(D2) > 1.0e-12) ? (1.0 / D2) : NAN;
    const double D4 = 1.0 - (rho_target / 3.0) * C440_k0;
    const double D6 = 1.0 - (rho_target / sqrt(13.0)) * C660_k0;
    const double Z_virial = compute_ellipsoid_virial_Z(basis, q_fine, cfg->closure,
                                                       rho_target, hankel->dr, nodes,
                                                       (const double *const *)eta_mat->data);

    printf("\n--- Thermodynamic & Stability Summary (%s, a/b=%.4f, rho/rho_cp=%.5f) ---\n",
           closure_name, kappa, rho_cp_target);
    printf("  Compressibility route: 1/S000(0) = %.6f | S000(0) = %.6f\n", inv_chi_T, S000_k0);
    printf("  Virial route:          Z_v = beta*P/rho = %.6f\n", Z_virial);
    printf("  Nematic stability:     D2 = 1 - (rho/sqrt(5))*C220(0) = %.6f | g2 = %.6f\n", D2, g2);
    printf("  Higher-rank stability: D4 = %.6f | D6 = %.6f\n", D4, D6);
    printf("  Min finite-k eig:      lambda_min = %.6f (chi = %d, k*z = %.4f)\n",
           final_diag.min_eig, final_diag.min_eig_chi,
           (final_diag.min_eig_kidx >= 0) ? hankel->k[final_diag.min_eig_kidx] : 0.0);

    if (cfg->save_thermo) {
        char path[512];
        snprintf(path, sizeof(path), "%s/ellipsoid_thermo.dat", out_dir);
        FILE *fp = fopen(path, "w");
        if (fp) {
            fprintf(fp, "# Hard Ellipsoids of Revolution Thermodynamic & Stability Summary\n");
            fprintf(fp, "# closure %s\n", closure_name);
            fprintf(fp, "kappa\t%.10g\n", kappa);
            fprintf(fp, "rho_cp\t%.10g\n", rho_cp_target);
            fprintf(fp, "eta\t%.10g\n", eta_target);
            fprintf(fp, "rho_star\t%.10g\n", rho_target);
            fprintf(fp, "m_max\t%d\n", basis->m_max);
            fprintf(fp, "l_max\t%d\n", basis->l_max);
            fprintf(fp, "B2_Ve_num\t%.10g\n", q_fine->B2_over_Ve);
            fprintf(fp, "B2_Ve_exact\t%.10g\n", b2_exact);
            fprintf(fp, "C000_k0\t%.10g\n", C000_k0);
            fprintf(fp, "C220_k0\t%.10g\n", C220_k0);
            fprintf(fp, "C440_k0\t%.10g\n", C440_k0);
            fprintf(fp, "C660_k0\t%.10g\n", C660_k0);
            fprintf(fp, "inv_chi_T\t%.10g\n", inv_chi_T);
            fprintf(fp, "S000_k0\t%.10g\n", S000_k0);
            fprintf(fp, "Z_virial\t%.10g\n", Z_virial);
            fprintf(fp, "D2\t%.10g\n", D2);
            fprintf(fp, "g2\t%.10g\n", g2);
            fprintf(fp, "D4\t%.10g\n", D4);
            fprintf(fp, "D6\t%.10g\n", D6);
            fprintf(fp, "min_eig_allk\t%.10g\n", final_diag.min_eig);
            fprintf(fp, "min_eig_chi\t%d\n", final_diag.min_eig_chi);
            fprintf(fp, "min_eig_k\t%.10g\n",
                    (final_diag.min_eig_kidx >= 0) ? hankel->k[final_diag.min_eig_kidx] : 0.0);
            fprintf(fp, "converged\t%d\n", final_converged);
            fprintf(fp, "iterations\t%d\n", final_iters);
            fprintf(fp, "final_rms\t%.10e\n", final_rms);
            fclose(fp);
            printf("Saved %s\n", path);
        }
    }

    status = 0;

cleanup:
    free(rho_stages);
    free(c_next_flat);
    free(c_new_flat);
    free(c_flat);
    free(N_k);
    anderson_mixer_free(mixer);
    free_projection_matrix(H_k);
    free_projection_matrix(C_k);
    free_projection_matrix(h_mat);
    free_projection_matrix(eta_mat);
    free_projection_matrix(c_new_mat);
    free_projection_matrix(c_mat);
    angular_quad_free(q_ext);
    angular_quad_free(q_fine);
    hankel_context_free(hankel);
    nonspherical_basis_free(basis);
    return status;
}
