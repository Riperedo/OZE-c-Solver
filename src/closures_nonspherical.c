/**
 * @file closures_nonspherical.c
 * @brief Non-spherical closure relations (MSA, LHNC/RLHNC, QHNC, RHNC) for Basis Sets I and II.
 */

#include "structures_nonspherical.h"
#include <math.h>
#include <stdlib.h>

/**
 * @brief Computes radial derivatives d(eta_p)/dr strictly in the fluid domain r > sigma
 *        using a 2nd-order one-sided difference at contact (i_core) and central differences elsewhere.
 */
static void compute_eta_derivatives_outside_core(double **eta, double **d_eta,
                                                 const double *r, int n_proj, int n_points,
                                                 double sigma, int *out_i_core) {
    double dr = (n_points > 1) ? (r[1] - r[0]) : 1.0;

    int i_core = 0;
    while (i_core < n_points && r[i_core] <= sigma) {
        i_core++;
    }
    *out_i_core = i_core;

    for (int p = 0; p < n_proj; p++) {
        for (int i = 0; i < i_core; i++) {
            d_eta[p][i] = 0.0;
        }
        if (i_core < n_points - 2) {
            d_eta[p][i_core] = (-3.0 * eta[p][i_core] + 4.0 * eta[p][i_core + 1] - eta[p][i_core + 2]) / (2.0 * dr);
        } else if (i_core < n_points - 1) {
            d_eta[p][i_core] = (eta[p][i_core + 1] - eta[p][i_core]) / dr;
        } else if (i_core < n_points) {
            d_eta[p][i_core] = 0.0;
        }

        for (int i = i_core + 1; i < n_points - 1; i++) {
            d_eta[p][i] = (eta[p][i + 1] - eta[p][i - 1]) / (2.0 * dr);
        }

        if (n_points > 1 && n_points - 1 > i_core) {
            d_eta[p][n_points - 1] = (eta[p][n_points - 1] - eta[p][n_points - 2]) / dr;
        }
    }
}

/* =========================================================================
 * MODE 1 (Basis Set I: 3 projections: 000, 110, 112)
 * ========================================================================= */

void closure_MSA_dipolar(double **c, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            c[0][i] = 0.0;
            c[1][i] = 0.0;
            c[2][i] = beta_mu2 / (ri * ri * ri);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }
}

void closure_LHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                          double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h000 = h[0][i];
            double g000 = h000 + 1.0;
            double dipole = beta_mu2 / (ri * ri * ri);

            if (g000 > 1e-12) {
                c[0][i] = h000 - log(g000);
            } else {
                c[0][i] = -1.0;
            }

            c[1][i] = h000 * eta[1][i];
            c[2][i] = dipole + h000 * (eta[2][i] + dipole);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }
}

void closure_QHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                          double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h000 = h[0][i];
            double g000 = h000 + 1.0;
            double dipole = beta_mu2 / (ri * ri * ri);

            double term112 = eta[2][i] + dipole;
            double term110 = eta[1][i];
            /* Patey, Levesque & Weis (1979) Eqs. (5c)-(5f):
             * B(r)/g000(r)^2 = (1/6)*eta110^2 + (1/3)*(eta112 + beta*mu^2/r^3)^2 */
            double quad_term = (1.0 / 6.0) * term110 * term110 + (1.0 / 3.0) * term112 * term112;

            if (g000 > 1e-12) {
                c[0][i] = h000 - log(g000) + quad_term;
            } else {
                c[0][i] = -1.0;
            }

            c[1][i] = h000 * eta[1][i];
            c[2][i] = dipole + h000 * term112;
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }
}

int closure_RHNC_dipolar(double **c, double **h, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma,
                         const double *c_HS, const double *h_HS,
                         const double *d_ln_g_HS, const double *d_eta_HS,
                         RHNCWorkspace *ws) {
    if (n_points <= 1) {
        return -1;
    }

    int own_ws = 0;
    if (!ws || ws->n_projections < 3 || ws->n_points < n_points) {
        ws = rhnc_workspace_create(3, n_points);
        if (!ws) {
            return -1;
        }
        own_ws = 1;
    }

    double dr = r[1] - r[0];
    int i_core = 0;
    compute_eta_derivatives_outside_core(eta, ws->d_eta, r, 3, n_points, sigma, &i_core);

    for (int i = 0; i < i_core; i++) {
        ws->D[0][i] = 0.0;
        ws->D[1][i] = 0.0;
        ws->D[2][i] = 0.0;
    }

    for (int i = i_core; i < n_points; i++) {
        double ri = r[i];
        double r2 = ri * ri;
        double r4 = r2 * r2;

        double X_prime0 = ws->d_eta[0][i] - d_eta_HS[i];
        double X_prime1 = ws->d_eta[1][i];
        double X_prime2 = ws->d_eta[2][i] - (3.0 * beta_mu2 / r4);

        double h0 = h[0][i];
        double h1 = h[1][i];
        double h2 = h[2][i];
        double dlg = d_ln_g_HS[i];

        /* Short-range derivative terms of Fries & Patey (1985) Eq. (30);
         * the dipolar potential term -beta*Delta_u^{112}(r) = +beta*mu^2/r^3 is added analytically below. */
        ws->D[0][i] = h0 * X_prime0 + (1.0 / 3.0) * h1 * X_prime1 + (2.0 / 3.0) * h2 * X_prime2
                    + (h0 - h_HS[i]) * dlg;
        ws->D[1][i] = h0 * X_prime1 + h1 * X_prime0 + h1 * dlg;
        ws->D[2][i] = h0 * X_prime2 + h2 * X_prime0 + h2 * dlg;
    }

    double Delta_c0 = 0.0;
    double Delta_c1 = 0.0;
    double Delta_c2 = 0.0;

    for (int i = n_points - 1; i >= 0; i--) {
        if (i >= i_core) {
            if (i < n_points - 1) {
                Delta_c0 -= 0.5 * dr * (ws->D[0][i] + ws->D[0][i + 1]);
                Delta_c1 -= 0.5 * dr * (ws->D[1][i] + ws->D[1][i + 1]);
                Delta_c2 -= 0.5 * dr * (ws->D[2][i] + ws->D[2][i + 1]);
            }
            double ri = r[i];
            c[0][i] = Delta_c0 + c_HS[i];
            c[1][i] = Delta_c1;
            c[2][i] = Delta_c2 + beta_mu2 / (ri * ri * ri);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }

    if (own_ws) {
        rhnc_workspace_free(ws);
    }
    return 0;
}

/* =========================================================================
 * MODE 2 (Basis Set II: 8 projections: 000, 110, 112, 022, 202, 220, 222, 224)
 * ========================================================================= */

void closure_MSA_mode2(double **c, double **eta, const double *r, int n_points,
                       double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            for (int p = 0; p < 8; p++) {
                c[p][i] = 0.0;
            }
            c[2][i] = beta_mu2 / (ri * ri * ri);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }
}

void closure_RLHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                         double beta_mu2, double sigma,
                         const double *c_HS, const double *h_HS) {
    (void)h;
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double g_ref = h_HS[i] + 1.0;
            if (g_ref < 1e-12) {
                g_ref = 1e-12;
            }
            double dipole = beta_mu2 / (ri * ri * ri);

            c[0][i] = c_HS[i];
            c[1][i] = (g_ref - 1.0) * eta[1][i];
            c[2][i] = (g_ref - 1.0) * eta[2][i] + g_ref * dipole;

            for (int p = 3; p < 8; p++) {
                c[p][i] = (g_ref - 1.0) * eta[p][i];
            }
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }
}

void closure_QHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                        double beta_mu2, double sigma,
                        const double *c_HS, const double *h_HS) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h0 = h[0][i];
            double g0 = h0 + 1.0;
            if (g0 < 1e-12) {
                g0 = 1e-12;
            }

            double g_ref = h_HS[i] + 1.0;
            if (g_ref < 1e-12) {
                g_ref = 1e-12;
            }

            double dipole = beta_mu2 / (ri * ri * ri);
            double X110 = eta[1][i];
            double X112 = eta[2][i] + dipole;

            double X110_sq = X110 * X110;
            double X112_sq = X112 * X112;
            double X_cross = X110 * X112;

            // Mode 0: 000
            double B0 = (1.0 / 6.0) * X110_sq + (1.0 / 3.0) * X112_sq;
            c[0][i] = c_HS[i] + (h0 - h_HS[i]) - log(g0 / g_ref) + B0;

            // Mode 1: 110 (coupled to dipole-dependent g000 per Patey, Levesque & Weis 1979 Eq. 5e)
            c[1][i] = (g0 - 1.0) * eta[1][i];

            // Mode 2: 112 (coupled to dipole-dependent g000 per Patey, Levesque & Weis 1979 Eq. 5d)
            c[2][i] = (g0 - 1.0) * eta[2][i] + g0 * dipole;

            // Mode 3 & 4: (022) and (202)
            double c_022 = (g0 - 1.0) * eta[3][i]
                         + g0 * ((1.0 / 3.0) * X_cross + (1.0 / 6.0) * X112_sq);
            c[3][i] = c_022;
            c[4][i] = c_022;

            // Mode 5: (220)
            c[5][i] = (g0 - 1.0) * eta[5][i]
                    + g0 * ((1.0 / 3.0) * X110_sq + (1.0 / 15.0) * X112_sq);

            // Mode 6: (222)
            c[6][i] = (g0 - 1.0) * eta[6][i]
                    + g0 * ((1.0 / 3.0) * X_cross - (1.0 / 21.0) * X112_sq);

            // Mode 7: (224)
            c[7][i] = (g0 - 1.0) * eta[7][i] + g0 * ((3.0 / 70.0) * X112_sq);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }
}

int closure_RHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points,
                       double beta_mu2, double sigma,
                       const double *c_HS, const double *h_HS,
                       const double *d_ln_g_HS, const double *d_eta_HS,
                       RHNCWorkspace *ws) {
    if (n_points <= 1) {
        return -1;
    }

    int own_ws = 0;
    if (!ws || ws->n_projections < 8 || ws->n_points < n_points) {
        ws = rhnc_workspace_create(8, n_points);
        if (!ws) {
            return -1;
        }
        own_ws = 1;
    }

    double dr = r[1] - r[0];
    int i_core = 0;
    compute_eta_derivatives_outside_core(eta, ws->d_eta, r, 8, n_points, sigma, &i_core);

    for (int p = 0; p < 8; p++) {
        for (int i = 0; i < i_core; i++) {
            ws->D[p][i] = 0.0;
        }
    }

    for (int i = i_core; i < n_points; i++) {
        double ri = r[i];
        double r2 = ri * ri;
        double r4 = r2 * r2;

        double W_prime[8];
        W_prime[0] = ws->d_eta[0][i] - d_eta_HS[i];
        W_prime[1] = ws->d_eta[1][i];
        W_prime[2] = ws->d_eta[2][i] - (3.0 * beta_mu2 / r4);
        for (int p = 3; p < 8; p++) {
            W_prime[p] = ws->d_eta[p][i];
        }

        double hp[8];
        for (int p = 0; p < 8; p++) {
            hp[p] = h[p][i];
        }

        double dlg = d_ln_g_HS[i];

        // Mode 0: (000)
        ws->D[0][i] = hp[0] * W_prime[0] + (1.0 / 3.0) * hp[1] * W_prime[1] + (2.0 / 3.0) * hp[2] * W_prime[2]
                    + (4.0 / 5.0) * hp[3] * W_prime[3] + (4.0 / 5.0) * hp[4] * W_prime[4]
                    + (0.2) * hp[5] * W_prime[5] + (14.0 / 25.0) * hp[6] * W_prime[6]
                    + (224.0 / 5.0) * hp[7] * W_prime[7]
                    + (hp[0] - h_HS[i]) * dlg;

        // Mode 1: (110)
        ws->D[1][i] = hp[0] * W_prime[1] + hp[1] * W_prime[0]
                    + (2.0 / 5.0) * (hp[1] * W_prime[5] + hp[5] * W_prime[1])
                    + (4.0 / 5.0) * (hp[2] * W_prime[3] + hp[3] * W_prime[2] + hp[2] * W_prime[4] + hp[4] * W_prime[2])
                    + (14.0 / 25.0) * (hp[2] * W_prime[6] + hp[6] * W_prime[2])
                    + hp[1] * dlg;

        // Mode 2: (112)
        ws->D[2][i] = hp[0] * W_prime[2] + hp[2] * W_prime[0]
                    + (2.0 / 5.0) * (hp[1] * W_prime[3] + hp[3] * W_prime[1] + hp[1] * W_prime[4] + hp[4] * W_prime[1])
                    + (7.0 / 25.0) * (hp[1] * W_prime[6] + hp[6] * W_prime[1])
                    + (2.0 / 5.0) * (hp[2] * W_prime[3] + hp[3] * W_prime[2] + hp[2] * W_prime[4] + hp[4] * W_prime[2])
                    + (1.0 / 25.0) * (hp[2] * W_prime[5] + hp[5] * W_prime[2])
                    - (2.0 / 25.0) * (hp[2] * W_prime[6] + hp[6] * W_prime[2])
                    + (144.0 / 25.0) * (hp[2] * W_prime[7] + hp[7] * W_prime[2])
                    + hp[2] * dlg;

        // Mode 3: (022)
        ws->D[3][i] = hp[0] * W_prime[3] + hp[3] * W_prime[0]
                    + (1.0 / 3.0) * (hp[1] * W_prime[2] + hp[2] * W_prime[1] + hp[2] * W_prime[2])
                    + (4.0 / 7.0) * hp[3] * W_prime[3]
                    + (0.2) * (hp[4] * W_prime[5] + hp[5] * W_prime[4])
                    + (0.4) * (hp[4] * W_prime[6] + hp[6] * W_prime[4])
                    + (4.8) * (hp[4] * W_prime[7] + hp[7] * W_prime[4])
                    + (0.2) * (hp[5] * W_prime[6] + hp[6] * W_prime[5])
                    - (3.0 / 35.0) * hp[6] * W_prime[6]
                    + (48.0 / 35.0) * (hp[6] * W_prime[7] + hp[7] * W_prime[6])
                    + (160.0 / 7.0) * hp[7] * W_prime[7]
                    + hp[3] * dlg;

        // Mode 4: (202) - Symmetric to (022)
        ws->D[4][i] = hp[0] * W_prime[4] + hp[4] * W_prime[0]
                    + (1.0 / 3.0) * (hp[1] * W_prime[2] + hp[2] * W_prime[1] + hp[2] * W_prime[2])
                    + (4.0 / 7.0) * hp[4] * W_prime[4]
                    + (0.2) * (hp[3] * W_prime[5] + hp[5] * W_prime[3])
                    + (0.4) * (hp[3] * W_prime[6] + hp[6] * W_prime[3])
                    + (4.8) * (hp[3] * W_prime[7] + hp[7] * W_prime[3])
                    + (0.2) * (hp[5] * W_prime[6] + hp[6] * W_prime[5])
                    - (3.0 / 35.0) * hp[6] * W_prime[6]
                    + (48.0 / 35.0) * (hp[6] * W_prime[7] + hp[7] * W_prime[6])
                    + (160.0 / 7.0) * hp[7] * W_prime[7]
                    + hp[4] * dlg;

        // Mode 5: (220)
        ws->D[5][i] = hp[0] * W_prime[5] + hp[5] * W_prime[0]
                    + (2.0 / 3.0) * hp[1] * W_prime[1] + (2.0 / 15.0) * hp[2] * W_prime[2]
                    + (4.0 / 5.0) * (hp[3] * W_prime[4] + hp[4] * W_prime[3]
                                     + hp[3] * W_prime[6] + hp[6] * W_prime[3]
                                     + hp[4] * W_prime[6] + hp[6] * W_prime[4])
                    + (2.0 / 7.0) * hp[5] * W_prime[5]
                    - (6.0 / 35.0) * hp[6] * W_prime[6]
                    + (128.0 / 7.0) * hp[7] * W_prime[7]
                    + hp[5] * dlg;

        // Mode 6: (222)
        ws->D[6][i] = hp[0] * W_prime[6] + hp[6] * W_prime[0]
                    + (1.0 / 3.0) * (hp[1] * W_prime[2] + hp[2] * W_prime[1]) - (2.0 / 21.0) * hp[2] * W_prime[2]
                    + (4.0 / 7.0) * (hp[3] * W_prime[4] + hp[4] * W_prime[3])
                    + (2.0 / 7.0) * (hp[3] * W_prime[5] + hp[5] * W_prime[3] + hp[4] * W_prime[5] + hp[5] * W_prime[4])
                    - (6.0 / 49.0) * (hp[3] * W_prime[6] + hp[6] * W_prime[3] + hp[4] * W_prime[6] + hp[6] * W_prime[4])
                    + (96.0 / 49.0) * (hp[3] * W_prime[7] + hp[7] * W_prime[3] + hp[4] * W_prime[7] + hp[7] * W_prime[4])
                    - (3.0 / 49.0) * (hp[5] * W_prime[6] + hp[6] * W_prime[5])
                    + (82.0 / 343.0) * hp[6] * W_prime[6]
                    + (816.0 / 343.0) * (hp[6] * W_prime[7] + hp[7] * W_prime[6])
                    - (3200.0 / 343.0) * hp[7] * W_prime[7]
                    + hp[6] * dlg;

        // Mode 7: (224)
        ws->D[7][i] = hp[0] * W_prime[7] + hp[7] * W_prime[0]
                    + (3.0 / 35.0) * hp[2] * W_prime[2]
                    + (3.0 / 35.0) * (hp[3] * W_prime[4] + hp[4] * W_prime[3])
                    + (6.0 / 245.0) * (hp[3] * W_prime[6] + hp[6] * W_prime[3] + hp[4] * W_prime[6] + hp[6] * W_prime[4])
                    + (20.0 / 49.0) * (hp[3] * W_prime[7] + hp[7] * W_prime[3] + hp[4] * W_prime[7] + hp[7] * W_prime[4])
                    + (4.0 / 49.0) * (hp[5] * W_prime[7] + hp[7] * W_prime[5])
                    + (51.0 / 1715.0) * hp[6] * W_prime[6]
                    - (40.0 / 343.0) * (hp[6] * W_prime[7] + hp[7] * W_prime[6])
                    + (864.0 / 343.0) * hp[7] * W_prime[7]
                    + hp[7] * dlg;
    }

    double Delta_c[8] = {0.0};

    for (int i = n_points - 1; i >= 0; i--) {
        if (i >= i_core) {
            if (i < n_points - 1) {
                for (int p = 0; p < 8; p++) {
                    Delta_c[p] -= 0.5 * dr * (ws->D[p][i] + ws->D[p][i + 1]);
                }
            }
            double ri = r[i];
            c[0][i] = Delta_c[0] + c_HS[i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = Delta_c[p];
            }
            /* Analytical -beta*Delta_u^{112}(r) = +beta*mu^2/r^3 per Fries & Patey (1985) Eq. (30) */
            c[2][i] += beta_mu2 / (ri * ri * ri);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }

    if (own_ws) {
        rhnc_workspace_free(ws);
    }
    return 0;
}
