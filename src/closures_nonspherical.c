#include "structures_nonspherical.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/**
 * @brief Applies the Mean Spherical Approximation (MSA) closure for Mode 1 (3 projections).
 */
void closure_MSA_dipolar(double **c, double **eta, double *r, int n_points, double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            c[0][i] = 0.0; 
            c[1][i] = 0.0;
            c[2][i] = beta_mu2 / pow(ri, 3.0);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }
}

/**
 * @brief Applies the Linearized HNC (LHNC) closure for Mode 1.
 */
void closure_LHNC_dipolar(double **c, double **h, double **eta, double *r, int n_points, double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h000 = h[0][i];
            double g000 = h000 + 1.0;
            double dipole = beta_mu2 / pow(ri, 3.0);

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

/**
 * @brief Applies the Quadratic HNC (QHNC) closure for Mode 1.
 */
void closure_QHNC_dipolar(double **c, double **h, double **eta, double *r, int n_points, double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h000 = h[0][i];
            double g000 = h000 + 1.0;
            double dipole = beta_mu2 / pow(ri, 3.0);
            
            double term112 = eta[2][i] + dipole;
            double term110 = eta[1][i];
            double quad_term = (term112 * term112 + term110 * term110) / 6.0;

            if (g000 > 1e-12) {
                c[0][i] = h000 - log(g000) + log(1.0 + quad_term);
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

/**
 * @brief Applies the exact Reference Hypernetted-Chain (RHNC) closure for Mode 1.
 */
void closure_RHNC_dipolar(double **c, double **h, double **eta, double *r, int n_points, 
                          double beta_mu2, double sigma, 
                          const double *c_HS, const double *h_HS, 
                          const double *d_ln_g_HS, const double *d_eta_HS) {
    double dr = r[1] - r[0];

    double *D0 = malloc(n_points * sizeof(double));
    double *D1 = malloc(n_points * sizeof(double));
    double *D2 = malloc(n_points * sizeof(double));

    for (int i = 0; i < n_points; i++) {
        if (r[i] <= sigma) {
            D0[i] = 0.0;
            D1[i] = 0.0;
            D2[i] = 0.0;
            continue;
        }

        double d_eta0 = (i < n_points - 1 && i > 0) ? (eta[0][i + 1] - eta[0][i - 1]) / (2.0 * dr) : 0.0;
        double d_eta1 = (i < n_points - 1 && i > 0) ? (eta[1][i + 1] - eta[1][i - 1]) / (2.0 * dr) : 0.0;
        double d_eta2 = (i < n_points - 1 && i > 0) ? (eta[2][i + 1] - eta[2][i - 1]) / (2.0 * dr) : 0.0;

        double r4 = pow(r[i], 4.0);
        double X_prime0 = d_eta0 - d_eta_HS[i];
        double X_prime1 = d_eta1;
        double X_prime2 = d_eta2 - (3.0 * beta_mu2 / r4);

        double h0 = h[0][i];
        double h1 = h[1][i];
        double h2 = h[2][i];

        D0[i] = h0 * X_prime0 + (1.0 / 3.0) * h1 * X_prime1 + (2.0 / 3.0) * h2 * X_prime2 + (h0 - h_HS[i]) * d_ln_g_HS[i];
        D1[i] = h0 * X_prime1 + h1 * X_prime0 + h1 * d_ln_g_HS[i];
        D2[i] = h0 * X_prime2 + h2 * X_prime0 + h2 * d_ln_g_HS[i] - (3.0 * beta_mu2 / r4);
    }

    double Delta_c0 = 0.0;
    double Delta_c1 = 0.0;
    double Delta_c2 = 0.0;

    for (int i = n_points - 1; i >= 0; i--) {
        if (r[i] > sigma) {
            if (i < n_points - 1) {
                Delta_c0 -= 0.5 * dr * (D0[i] + D0[i + 1]);
                Delta_c1 -= 0.5 * dr * (D1[i] + D1[i + 1]);
                Delta_c2 -= 0.5 * dr * (D2[i] + D2[i + 1]);
            }
            c[0][i] = Delta_c0 + c_HS[i];
            c[1][i] = Delta_c1;
            c[2][i] = Delta_c2;
        } else {
            c[0][i] = -1.0 - eta[0][i];
            c[1][i] = -eta[1][i];
            c[2][i] = -eta[2][i];
        }
    }

    free(D0);
    free(D1);
    free(D2);
}

// =========================================================================
// MODE 2 (Basis Set II: 8 projections: 000, 110, 112, 022, 202, 220, 222, 224)
// =========================================================================

/**
 * @brief Applies the Mean Spherical Approximation (MSA) for Basis Set II.
 */
void closure_MSA_mode2(double **c, double **eta, const double *r, int n_points, double beta_mu2, double sigma) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            for (int p = 0; p < 8; p++) {
                c[p][i] = 0.0;
            }
            c[2][i] = beta_mu2 / (ri * ri * ri); // 112 projection
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }
}

/**
 * @brief Applies the Reference Linearized HNC (RLHNC) closure for Basis Set II.
 */
void closure_RLHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points, 
                         double beta_mu2, double sigma, const double *c_HS, const double *h_HS) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double g_ref = h_HS[i] + 1.0;
            if (g_ref < 1e-12) g_ref = 1e-12;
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

/**
 * @brief Applies the Quadratic HNC (QHNC) closure for Basis Set II.
 * Uses exact Wigner 9-j product expansion tensor couplings for the cavity logarithm.
 */
void closure_QHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points, 
                        double beta_mu2, double sigma, const double *c_HS, const double *h_HS) {
    for (int i = 0; i < n_points; i++) {
        double ri = r[i];
        if (ri > sigma) {
            double h0 = h[0][i];
            double g0 = h0 + 1.0;
            if (g0 < 1e-12) g0 = 1e-12;

            double g_ref = h_HS[i] + 1.0;
            if (g_ref < 1e-12) g_ref = 1e-12;

            double dipole = beta_mu2 / (ri * ri * ri);
            double X110 = eta[1][i];
            double X112 = eta[2][i] + dipole;

            double X110_sq = X110 * X110;
            double X112_sq = X112 * X112;
            double X_cross = X110 * X112;

            // Mode 0: 000
            double B0 = (1.0 / 6.0) * X110_sq + (1.0 / 3.0) * X112_sq;
            c[0][i] = c_HS[i] + (h0 - h_HS[i]) - log(g0 / g_ref) + B0;

            // Mode 1: 110
            c[1][i] = (g_ref - 1.0) * eta[1][i];

            // Mode 2: 112
            c[2][i] = (g_ref - 1.0) * eta[2][i] + g_ref * dipole;

            // Higher modes generated by quadratic tensor product:
            // Mode 3 & 4: (022) and (202)
            double c_022 = (g_ref - 1.0) * eta[3][i] + g_ref * ((1.0 / 3.0) * X_cross + (1.0 / 6.0) * X112_sq);
            c[3][i] = c_022;
            c[4][i] = c_022;

            // Mode 5: (220)
            c[5][i] = (g_ref - 1.0) * eta[5][i] + g_ref * ((1.0 / 3.0) * X110_sq + (1.0 / 15.0) * X112_sq);

            // Mode 6: (222)
            c[6][i] = (g_ref - 1.0) * eta[6][i] + g_ref * ((1.0 / 3.0) * X_cross - (1.0 / 21.0) * X112_sq);

            // Mode 7: (224)
            c[7][i] = (g_ref - 1.0) * eta[7][i] + g_ref * ((3.0 / 70.0) * X112_sq);
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }
}

/**
 * @brief Applies the exact Reference Hypernetted-Chain (RHNC) closure for Basis Set II.
 * Evaluates the full integro-differential formulation using Fries & Patey (1985) Eq. (30).
 */
void closure_RHNC_mode2(double **c, double **h, double **eta, const double *r, int n_points, 
                        double beta_mu2, double sigma, 
                        const double *c_HS, const double *h_HS, 
                        const double *d_ln_g_HS, const double *d_eta_HS) {
    double dr = r[1] - r[0];

    double *D[8];
    for (int p = 0; p < 8; p++) {
        D[p] = calloc(n_points, sizeof(double));
    }

    double *d_eta[8];
    for (int p = 0; p < 8; p++) {
        d_eta[p] = calloc(n_points, sizeof(double));
    }

    // Find first point outside the hard core
    int i_core = 0;
    while (i_core < n_points && r[i_core] <= sigma) {
        i_core++;
    }

    // Compute derivatives for all eta channels strictly in the domain r >= sigma
    for (int p = 0; p < 8; p++) {
        if (i_core < n_points - 2) {
            d_eta[p][i_core] = (-3.0 * eta[p][i_core] + 4.0 * eta[p][i_core + 1] - eta[p][i_core + 2]) / (2.0 * dr);
        } else if (i_core < n_points - 1) {
            d_eta[p][i_core] = (eta[p][i_core + 1] - eta[p][i_core]) / dr;
        }
        for (int i = i_core + 1; i < n_points - 1; i++) {
            d_eta[p][i] = (eta[p][i + 1] - eta[p][i - 1]) / (2.0 * dr);
        }
        if (n_points > 1) {
            d_eta[p][n_points - 1] = (eta[p][n_points - 1] - eta[p][n_points - 2]) / dr;
        }
    }

    for (int i = 0; i < n_points; i++) {
        if (r[i] <= sigma) {
            continue;
        }

        double ri = r[i];
        double r4 = ri * ri * ri * ri;

        double W_prime[8];
        W_prime[0] = d_eta[0][i] - d_eta_HS[i];
        W_prime[1] = d_eta[1][i];
        W_prime[2] = d_eta[2][i] - (3.0 * beta_mu2 / r4);
        for (int p = 3; p < 8; p++) {
            W_prime[p] = d_eta[p][i];
        }

        double hp[8];
        for (int p = 0; p < 8; p++) {
            hp[p] = h[p][i];
        }

        double dlg = d_ln_g_HS[i];

        // Mode 0: (000)
        D[0][i] = hp[0] * W_prime[0] + (1.0 / 3.0) * hp[1] * W_prime[1] + (2.0 / 3.0) * hp[2] * W_prime[2]
                + (4.0 / 5.0) * hp[3] * W_prime[3] + (4.0 / 5.0) * hp[4] * W_prime[4]
                + (0.2) * hp[5] * W_prime[5] + (14.0 / 25.0) * hp[6] * W_prime[6] + (224.0 / 5.0) * hp[7] * W_prime[7]
                + (hp[0] - h_HS[i]) * dlg;

        // Mode 1: (110)
        D[1][i] = hp[0] * W_prime[1] + hp[1] * W_prime[0]
                + (2.0 / 5.0) * (hp[1] * W_prime[5] + hp[5] * W_prime[1])
                + (4.0 / 5.0) * (hp[2] * W_prime[3] + hp[3] * W_prime[2] + hp[2] * W_prime[4] + hp[4] * W_prime[2])
                + (14.0 / 25.0) * (hp[2] * W_prime[6] + hp[6] * W_prime[2])
                + hp[1] * dlg;

        // Mode 2: (112)
        D[2][i] = hp[0] * W_prime[2] + hp[2] * W_prime[0]
                + (2.0 / 5.0) * (hp[1] * W_prime[3] + hp[3] * W_prime[1] + hp[1] * W_prime[4] + hp[4] * W_prime[1])
                + (7.0 / 25.0) * (hp[1] * W_prime[6] + hp[6] * W_prime[1])
                + (2.0 / 5.0) * (hp[2] * W_prime[3] + hp[3] * W_prime[2] + hp[2] * W_prime[4] + hp[4] * W_prime[2])
                + (1.0 / 25.0) * (hp[2] * W_prime[5] + hp[5] * W_prime[2])
                - (2.0 / 25.0) * (hp[2] * W_prime[6] + hp[6] * W_prime[2])
                + (144.0 / 25.0) * (hp[2] * W_prime[7] + hp[7] * W_prime[2])
                + hp[2] * dlg - (3.0 * beta_mu2 / r4);

        // Mode 3: (022)
        D[3][i] = hp[0] * W_prime[3] + hp[3] * W_prime[0]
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
        D[4][i] = hp[0] * W_prime[4] + hp[4] * W_prime[0]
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
        D[5][i] = hp[0] * W_prime[5] + hp[5] * W_prime[0]
                + (2.0 / 3.0) * hp[1] * W_prime[1] + (2.0 / 15.0) * hp[2] * W_prime[2]
                + (4.0 / 5.0) * (hp[3] * W_prime[4] + hp[4] * W_prime[3] + hp[3] * W_prime[6] + hp[6] * W_prime[3] + hp[4] * W_prime[6] + hp[6] * W_prime[4])
                + (2.0 / 7.0) * hp[5] * W_prime[5]
                - (6.0 / 35.0) * hp[6] * W_prime[6]
                + (128.0 / 7.0) * hp[7] * W_prime[7]
                + hp[5] * dlg;

        // Mode 6: (222)
        D[6][i] = hp[0] * W_prime[6] + hp[6] * W_prime[0]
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
        D[7][i] = hp[0] * W_prime[7] + hp[7] * W_prime[0]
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
        if (r[i] > sigma) {
            if (i < n_points - 1) {
                for (int p = 0; p < 8; p++) {
                    Delta_c[p] -= 0.5 * dr * (D[p][i] + D[p][i + 1]);
                }
            }
            c[0][i] = Delta_c[0] + c_HS[i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = Delta_c[p];
            }
        } else {
            c[0][i] = -1.0 - eta[0][i];
            for (int p = 1; p < 8; p++) {
                c[p][i] = -eta[p][i];
            }
        }
    }

    for (int p = 0; p < 8; p++) {
        free(D[p]);
        free(d_eta[p]);
    }
}
