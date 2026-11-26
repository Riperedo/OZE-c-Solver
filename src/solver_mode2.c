#include "structures_nonspherical.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <sys/stat.h>

// ----------------------------------------------------
// Accurate Taylor-Expanded Spherical Bessel Functions
// ----------------------------------------------------

static inline double bessel_j0_accurate(double x) {
    if (fabs(x) < 0.2) {
        double x2 = x * x;
        return 1.0 - x2 / 6.0 + (x2 * x2) / 120.0 - (x2 * x2 * x2) / 5040.0;
    }
    return sin(x) / x;
}

static inline double bessel_j2_accurate(double x) {
    if (fabs(x) < 0.2) {
        double x2 = x * x;
        return x2 * (1.0 / 15.0 - x2 / 210.0 + (x2 * x2) / 7560.0 - (x2 * x2 * x2) / 498960.0);
    }
    double x2 = x * x;
    double x3 = x2 * x;
    double sx = sin(x);
    double cx = cos(x);
    return ((3.0 / x3 - 1.0 / x) * sx - (3.0 / x2) * cx);
}

static inline double bessel_j4_accurate(double x) {
    if (fabs(x) < 0.2) {
        double x2 = x * x;
        double x4 = x2 * x2;
        return x4 * (1.0 / 945.0 - x2 / 20790.0 + (x2 * x2) / 864864.0 - (x2 * x2 * x2) / 57081024.0);
    }
    double x2 = x * x;
    double x3 = x2 * x;
    double x4 = x2 * x2;
    double x5 = x4 * x;
    double sx = sin(x);
    double cx = cos(x);
    return ((105.0 / x5 - 45.0 / x3 + 1.0 / x) * sx + (10.0 / x2 - 105.0 / x4) * cx);
}

static inline double analytical_dipolar_tail_k_mode2(double k, double beta_mu2, double sigma) {
    double x = k * sigma;
    double j1_over_x;
    if (x < 1e-4) {
        j1_over_x = 1.0 / 3.0 - (x * x) / 30.0 + (x * x * x * x) / 840.0;
    } else {
        j1_over_x = (sin(x) - x * cos(x)) / (x * x * x);
    }
    return -4.0 * M_PI * beta_mu2 * j1_over_x;
}

/**
 * @brief Solves a small linear system A * x = b of dimension n (n <= 6)
 *        using Gaussian elimination with partial pivoting.
 */
static int solve_small_system_mode2(int n, double A[6][6], double b[6], double x[6]) {
    double initial_norm = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            if (fabs(A[i][j]) > initial_norm) initial_norm = fabs(A[i][j]);
        }
    }
    if (initial_norm < 1e-30) return 0;

    for (int i = 0; i < n; i++) {
        int max_row = i;
        double max_val = fabs(A[i][i]);
        for (int k = i + 1; k < n; k++) {
            if (fabs(A[k][i]) > max_val) {
                max_val = fabs(A[k][i]);
                max_row = k;
            }
        }
        if (max_val < 1e-12 * initial_norm) return 0;
        if (max_row != i) {
            for (int k = i; k < n; k++) {
                double tmp = A[i][k];
                A[i][k] = A[max_row][k];
                A[max_row][k] = tmp;
            }
            double tmp = b[i];
            b[i] = b[max_row];
            b[max_row] = tmp;
        }
        for (int k = i + 1; k < n; k++) {
            double factor = A[k][i] / A[i][i];
            for (int j = i; j < n; j++) {
                A[k][j] -= factor * A[i][j];
            }
            b[k] -= factor * b[i];
        }
    }
    for (int i = n - 1; i >= 0; i--) {
        if (fabs(A[i][i]) < 1e-12 * initial_norm) return 0;
        double sum = b[i];
        for (int j = i + 1; j < n; j++) {
            sum -= A[i][j] * x[j];
        }
        x[i] = sum / A[i][i];
    }
    return 1;
}

// ----------------------------------------------------
// Hard Sphere Reference System (Percus-Yevick)
// ----------------------------------------------------

static void compute_HS_reference_mode2(double *c_HS, double *h_HS, double *d_ln_g_HS, double *d_eta_HS,
                                      const double *r, const double *k, int nodes, double dr, 
                                      double rho, double sigma,
                                      const double *K0_fwd, const double *K0_inv) {
    double eta_vol = rho * M_PI * (sigma * sigma * sigma) / 6.0;
    
    // Verlet-Weis (1972) effective packing fraction and diameter
    double eta_W = eta_vol * (1.0 - eta_vol / 16.0);
    double d_W = sigma * cbrt(eta_W / eta_vol);
    double rho_W = 6.0 * eta_W / (M_PI * d_W * d_W * d_W);
    
    double one_minus_eta_W = 1.0 - eta_W;
    double one_minus_eta_W4 = one_minus_eta_W * one_minus_eta_W * one_minus_eta_W * one_minus_eta_W;
    double lambda1_W = ((1.0 + 2.0 * eta_W) * (1.0 + 2.0 * eta_W)) / one_minus_eta_W4;
    double lambda2_W = -((1.0 + 0.5 * eta_W) * (1.0 + 0.5 * eta_W)) / one_minus_eta_W4;
    
    // 1. Solve PY on effective Verlet-Weis core
    double *c_py_W = calloc(nodes, sizeof(double));
    for (int i = 0; i < nodes; i++) {
        if (r[i] < d_W) {
            double x = r[i] / d_W;
            c_py_W[i] = -lambda1_W - 6.0 * eta_W * lambda2_W * x - 0.5 * eta_W * lambda1_W * (x * x * x);
        } else {
            c_py_W[i] = 0.0;
        }
    }
    
    double *C_k_W = malloc(nodes * sizeof(double));
    for (int i = 0; i < nodes; i++) {
        double sum = 0.0;
        const double *row = &K0_fwd[i * nodes];
        for (int j = 0; j < nodes; j++) {
            sum += row[j] * c_py_W[j];
        }
        C_k_W[i] = sum;
    }
    
    double *H_k_W = malloc(nodes * sizeof(double));
    for (int i = 0; i < nodes; i++) {
        double denom = 1.0 - rho_W * C_k_W[i];
        H_k_W[i] = (fabs(denom) > 1e-12) ? C_k_W[i] / denom : 0.0;
    }
    
    double *h_py_W = malloc(nodes * sizeof(double));
    for (int i = 0; i < nodes; i++) {
        double sum = 0.0;
        const double *row = &K0_inv[i * nodes];
        for (int j = 0; j < nodes; j++) {
            sum += row[j] * H_k_W[j];
        }
        h_py_W[i] = sum;
    }
    
    // 2. Add Verlet-Weis correction delta_g
    double g_CS = (1.0 - 0.5 * eta_vol) / pow(1.0 - eta_vol, 3.0);
    double g_py_at_d = (1.0 + 0.5 * eta_W) / pow(1.0 - eta_W, 2.0);
    double A = sigma * (g_CS - g_py_at_d);
    double mu_vw = 24.0 * A / (eta_W * g_py_at_d * sigma);
    
    double *g_VW = calloc(nodes, sizeof(double));
    for (int i = 0; i < nodes; i++) {
        if (r[i] >= sigma) {
            double delta_g = (A * sigma / r[i]) * exp(-mu_vw * (r[i] - sigma)) * cos(mu_vw * (r[i] - sigma));
            g_VW[i] = h_py_W[i] + 1.0 + delta_g;
            if (g_VW[i] < 1e-12) g_VW[i] = 1e-12;
            h_HS[i] = g_VW[i] - 1.0;
        } else {
            g_VW[i] = 0.0;
            h_HS[i] = -1.0;
        }
    }
    
    // 3. Compute reference c_HS by OZ inversion: C(k) = H(k) / (1 + rho H(k))
    double *H_k_VW = malloc(nodes * sizeof(double));
    for (int i = 0; i < nodes; i++) {
        double sum = 0.0;
        const double *row = &K0_fwd[i * nodes];
        for (int j = 0; j < nodes; j++) {
            sum += row[j] * h_HS[j];
        }
        H_k_VW[i] = sum;
    }
    
    double *C_k_VW = malloc(nodes * sizeof(double));
    for (int i = 0; i < nodes; i++) {
        double denom = 1.0 + rho * H_k_VW[i];
        C_k_VW[i] = (fabs(denom) > 1e-12) ? H_k_VW[i] / denom : 0.0;
    }
    
    for (int i = 0; i < nodes; i++) {
        double sum = 0.0;
        const double *row = &K0_inv[i * nodes];
        for (int j = 0; j < nodes; j++) {
            sum += row[j] * C_k_VW[j];
        }
        c_HS[i] = sum;
    }
    
    // 4. Compute cavity logarithm and derivatives strictly in the physical domain r >= sigma
    double *ln_g_HS = malloc(nodes * sizeof(double));
    double *eta_HS = malloc(nodes * sizeof(double));
    int i_core = 0;
    while (i_core < nodes && r[i_core] <= sigma) {
        i_core++;
    }

    for (int i = 0; i < nodes; i++) {
        if (i >= i_core) {
            double g_val = h_HS[i] + 1.0;
            if (g_val < 1e-12) g_val = 1e-12;
            ln_g_HS[i] = log(g_val);
            eta_HS[i] = h_HS[i]; // for r >= sigma, c_HS = 0 so eta_HS = h_HS
        } else {
            ln_g_HS[i] = 0.0;
            eta_HS[i] = 0.0;
        }
    }
    
    for (int i = 0; i < nodes; i++) {
        if (i < i_core) {
            d_ln_g_HS[i] = 0.0;
            d_eta_HS[i] = 0.0;
        } else if (i == i_core) {
            // Forward difference at contact boundary
            if (i_core < nodes - 2) {
                d_ln_g_HS[i] = (-3.0 * ln_g_HS[i] + 4.0 * ln_g_HS[i + 1] - ln_g_HS[i + 2]) / (2.0 * dr);
                d_eta_HS[i] = (-3.0 * eta_HS[i] + 4.0 * eta_HS[i + 1] - eta_HS[i + 2]) / (2.0 * dr);
            } else {
                d_ln_g_HS[i] = (ln_g_HS[i + 1] - ln_g_HS[i]) / dr;
                d_eta_HS[i] = (eta_HS[i + 1] - eta_HS[i]) / dr;
            }
        } else if (i == nodes - 1) {
            d_ln_g_HS[i] = (ln_g_HS[nodes - 1] - ln_g_HS[nodes - 2]) / dr;
            d_eta_HS[i] = (eta_HS[nodes - 1] - eta_HS[nodes - 2]) / dr;
        } else {
            d_ln_g_HS[i] = (ln_g_HS[i + 1] - ln_g_HS[i - 1]) / (2.0 * dr);
            d_eta_HS[i] = (eta_HS[i + 1] - eta_HS[i - 1]) / (2.0 * dr);
        }
    }
    
    free(c_py_W);
    free(C_k_W);
    free(H_k_W);
    free(h_py_W);
    free(g_VW);
    free(H_k_VW);
    free(C_k_VW);
    free(ln_g_HS);
    free(eta_HS);
}

// ----------------------------------------------------
// Blum Chi-Mode OZ Inversion in k-Space
// ----------------------------------------------------

void solve_oz_k_space_mode2(ProjectionMatrix *C_mat, ProjectionMatrix *H_mat, int nodes, double rho) {
    const double sqrt5 = sqrt(5.0);
    const double coeff_02 = 2.0 * sqrt5 / 5.0; // 2/sqrt(5)

    for (int i = 0; i < nodes; i++) {
        double C000 = C_mat->data[0][i];
        double C110 = C_mat->data[1][i];
        double C112 = C_mat->data[2][i];
        double C022 = C_mat->data[3][i];
        double C202 = C_mat->data[4][i];
        double C220 = C_mat->data[5][i];
        double C222 = C_mat->data[6][i];
        double C224 = C_mat->data[7][i];

        // 1. Chi = 0 Block
        double C0_00 = C000;
        double C0_02 = coeff_02 * C022;
        double C0_20 = coeff_02 * C202;
        double C0_22 = 0.2 * C220 + 0.4 * C222 + 4.8 * C224;
        double C0_11 = (1.0 / 3.0) * C110 + (2.0 / 3.0) * C112;

        // (0, 2) coupled 2x2 system (P = +1)
        double D0 = (1.0 - rho * C0_00) * (1.0 - rho * C0_22) - rho * rho * C0_02 * C0_20;
        double H0_00 = 0.0, H0_02 = 0.0, H0_20 = 0.0, H0_22 = 0.0;
        if (fabs(D0) > 1e-12) {
            H0_00 = (C0_00 * (1.0 - rho * C0_22) + rho * C0_02 * C0_20) / D0;
            H0_02 = C0_02 / D0;
            H0_20 = C0_20 / D0;
            H0_22 = (C0_22 * (1.0 - rho * C0_00) + rho * C0_02 * C0_20) / D0;
        }

        // (1, 1) scalar in chi=0
        double denom0_11 = 1.0 - rho * C0_11;
        double H0_11 = (fabs(denom0_11) > 1e-12) ? C0_11 / denom0_11 : 0.0;

        // 2. Chi = 1 Block (P = -1, (-)^{\chi+1} P = -1 => denominator is 1 - rho * C1)
        double C1_11 = (-1.0 / 3.0) * C110 + (1.0 / 3.0) * C112;
        double C1_22 = -0.2 * C220 - 0.2 * C222 + 3.2 * C224;

        double denom1_11 = 1.0 - rho * C1_11;
        double H1_11 = (fabs(denom1_11) > 1e-12) ? C1_11 / denom1_11 : 0.0;

        double denom1_22 = 1.0 - rho * C1_22;
        double H1_22 = (fabs(denom1_22) > 1e-12) ? C1_22 / denom1_22 : 0.0;

        // 3. Chi = 2 Block (P = +1, (-)^{\chi+1} P = -1 => denominator is 1 - rho * C2)
        double C2_22 = 0.2 * C220 - 0.4 * C222 + 0.8 * C224;
        double denom2_22 = 1.0 - rho * C2_22;
        double H2_22 = (fabs(denom2_22) > 1e-12) ? C2_22 / denom2_22 : 0.0;

        // 4. Inverse Chi-Transforms
        H_mat->data[0][i] = H0_00;
        H_mat->data[1][i] = H0_11 - 2.0 * H1_11;
        H_mat->data[2][i] = H0_11 + H1_11;
        H_mat->data[3][i] = (sqrt5 / 2.0) * H0_02;
        H_mat->data[4][i] = (sqrt5 / 2.0) * H0_20;
        H_mat->data[5][i] = H0_22 - 2.0 * H1_22 + 2.0 * H2_22;
        H_mat->data[6][i] = (5.0 / 7.0) * H0_22 - (5.0 / 7.0) * H1_22 - (10.0 / 7.0) * H2_22;
        H_mat->data[7][i] = (3.0 / 28.0) * H0_22 + (1.0 / 7.0) * H1_22 + (1.0 / 28.0) * H2_22;
    }
}

// ----------------------------------------------------
// Main Mode 2 Solver Function
// ----------------------------------------------------

void solver_mode2_core(int closureID, double temp, double rho, double dipole_moment, 
                       int nodes, double rmax, const char *output_dir) {
    
    printf("\n=========================================================================\n");
    printf("Initializing Extended Mode 2 Solver (Basis Set II: m,n <= 2)...\n");
    printf("Closure: %d (0=MSA, 1=RLHNC, 2=QHNC, 3=RHNC)\n", closureID);
    printf("Temperature (T*): %.4f, Dipole Moment (mu*): %.4f (beta*mu^2 = %.4f)\n", 
           temp, dipole_moment, (1.0 / temp) * dipole_moment * dipole_moment);
    printf("Density (rho*): %.4f, Nodes: %d, rmax: %.2f\n", rho, nodes, rmax);
    printf("=========================================================================\n");

    const int n_projections = 8;
    const int mode_l[8] = {0, 0, 2, 2, 2, 0, 2, 4};
    const char *labels[8] = {"000", "110", "112", "022", "202", "220", "222", "224"};

    ProjectionMatrix *h = create_projection_matrix(n_projections, nodes);
    ProjectionMatrix *c = create_projection_matrix(n_projections, nodes);
    ProjectionMatrix *eta = create_projection_matrix(n_projections, nodes);
    ProjectionMatrix *C_k = create_projection_matrix(n_projections, nodes);
    ProjectionMatrix *H_k = create_projection_matrix(n_projections, nodes);

    for (int p = 0; p < n_projections; p++) {
        set_projection_label(h, p, labels[p]);
        set_projection_label(c, p, labels[p]);
        set_projection_label(eta, p, labels[p]);
        set_projection_label(C_k, p, labels[p]);
        set_projection_label(H_k, p, labels[p]);
    }

    double dr = rmax / nodes;
    double dk = M_PI / rmax;
    double *r = malloc(nodes * sizeof(double));
    double *k = malloc(nodes * sizeof(double));

    for (int i = 0; i < nodes; i++) {
        r[i] = (i + 1) * dr;
        k[i] = (i + 1) * dk;
    }

    // Precompute orthogonal Hankel transform kernel matrices for l=0, 2, 4
    double *K0_fwd = malloc(nodes * nodes * sizeof(double));
    double *K0_inv = malloc(nodes * nodes * sizeof(double));
    double *K2_fwd = malloc(nodes * nodes * sizeof(double));
    double *K2_inv = malloc(nodes * nodes * sizeof(double));
    double *K4_fwd = malloc(nodes * nodes * sizeof(double));
    double *K4_inv = malloc(nodes * nodes * sizeof(double));

    for (int i = 0; i < nodes; i++) {
        for (int j = 0; j < nodes; j++) {
            double kr = k[i] * r[j];
            double v0 = bessel_j0_accurate(kr);
            double v2 = bessel_j2_accurate(kr);
            double v4 = bessel_j4_accurate(kr);

            K0_fwd[i * nodes + j] = 4.0 * M_PI * dr * (r[j] * r[j]) * v0;
            K0_inv[i * nodes + j] = (dk / (2.0 * M_PI * M_PI)) * (k[j] * k[j]) * v0;

            K2_fwd[i * nodes + j] = -4.0 * M_PI * dr * (r[j] * r[j]) * v2;
            K2_inv[i * nodes + j] = -(dk / (2.0 * M_PI * M_PI)) * (k[j] * k[j]) * v2;

            K4_fwd[i * nodes + j] = 4.0 * M_PI * dr * (r[j] * r[j]) * v4;
            K4_inv[i * nodes + j] = (dk / (2.0 * M_PI * M_PI)) * (k[j] * k[j]) * v4;
        }
    }

    double sigma = 1.0;
    double beta = 1.0 / temp;
    double beta_mu2 = beta * dipole_moment * dipole_moment;

    // Hard Sphere Reference System
    double *c_HS = malloc(nodes * sizeof(double));
    double *h_HS = malloc(nodes * sizeof(double));
    double *d_ln_g_HS = malloc(nodes * sizeof(double));
    double *d_eta_HS = malloc(nodes * sizeof(double));
    compute_HS_reference_mode2(c_HS, h_HS, d_ln_g_HS, d_eta_HS, r, k, nodes, dr, rho, sigma, K0_fwd, K0_inv);

    // Initial Guess
    for (int p = 0; p < n_projections; p++) {
        for (int i = 0; i < nodes; i++) {
            if (p == 0) {
                c->data[p][i] = c_HS[i];
            } else if (p == 2 && r[i] > sigma) {
                c->data[p][i] = beta_mu2 / (r[i] * r[i] * r[i]);
            } else {
                c->data[p][i] = 0.0;
            }
        }
    }

    // Anderson Acceleration Setup (Depth M=4)
    const int M_DEPTH = 4;
    int total_dim = n_projections * nodes;
    double *c_hist[4];
    double *d_hist[4];
    for (int m = 0; m < M_DEPTH; m++) {
        c_hist[m] = malloc(total_dim * sizeof(double));
        d_hist[m] = malloc(total_dim * sizeof(double));
    }

    ProjectionMatrix *c_new = create_projection_matrix(n_projections, nodes);
    double tolerance = 1e-6;
    int max_iter = 1000;
    int hist_count = 0;
    double alpha_picard = 0.40;

    printf("Starting Picard / Anderson Iteration...\n");

    for (int iter = 0; iter < max_iter; iter++) {
        // 1. Forward Hankel Transform c(r) -> C(k) with dipolar tail splitting
        for (int p = 0; p < n_projections; p++) {
            int l = mode_l[p];
            const double *K_fwd = (l == 0) ? K0_fwd : ((l == 2) ? K2_fwd : K4_fwd);

            if (p == 2) {
                for (int i = 0; i < nodes; i++) {
                    double sum = 0.0;
                    const double *row = &K_fwd[i * nodes];
                    for (int j = 0; j < nodes; j++) {
                        double c_core = (r[j] < sigma) ? c->data[2][j] : (c->data[2][j] - beta_mu2 / (r[j] * r[j] * r[j]));
                        sum += row[j] * c_core;
                    }
                    C_k->data[2][i] = sum + analytical_dipolar_tail_k_mode2(k[i], beta_mu2, sigma);
                }
            } else {
                for (int i = 0; i < nodes; i++) {
                    double sum = 0.0;
                    const double *row = &K_fwd[i * nodes];
                    for (int j = 0; j < nodes; j++) {
                        sum += row[j] * c->data[p][j];
                    }
                    C_k->data[p][i] = sum;
                }
            }
        }

        // 2. OZ Inversion in k-space
        solve_oz_k_space_mode2(C_k, H_k, nodes, rho);

        // 3. Inverse Hankel Transform of N(k) = H(k) - C(k) to obtain eta(r)
        for (int p = 0; p < n_projections; p++) {
            int l = mode_l[p];
            const double *K_inv = (l == 0) ? K0_inv : ((l == 2) ? K2_inv : K4_inv);

            for (int i = 0; i < nodes; i++) {
                double sum = 0.0;
                const double *row = &K_inv[i * nodes];
                for (int j = 0; j < nodes; j++) {
                    double N_kj = H_k->data[p][j] - C_k->data[p][j];
                    sum += row[j] * N_kj;
                }
                eta->data[p][i] = sum;
                h->data[p][i] = c->data[p][i] + sum;
            }
        }

        // 4. Apply Selected Closure
        if (closureID == 0) {
            closure_MSA_mode2(c_new->data, eta->data, r, nodes, beta_mu2, sigma);
        } else if (closureID == 1) {
            closure_RLHNC_mode2(c_new->data, h->data, eta->data, r, nodes, beta_mu2, sigma, c_HS, h_HS);
        } else if (closureID == 2) {
            closure_QHNC_mode2(c_new->data, h->data, eta->data, r, nodes, beta_mu2, sigma, c_HS, h_HS);
        } else if (closureID == 3) {
            closure_RHNC_mode2(c_new->data, h->data, eta->data, r, nodes, beta_mu2, sigma, c_HS, h_HS, d_ln_g_HS, d_eta_HS);
        }

        // 5. Compute Error Norm
        double diff_sq = 0.0;
        double *d_curr = malloc(total_dim * sizeof(double));
        double *c_curr = malloc(total_dim * sizeof(double));
        int idx = 0;
        for (int p = 0; p < n_projections; p++) {
            for (int i = 0; i < nodes; i++) {
                double diff = c_new->data[p][i] - c->data[p][i];
                d_curr[idx] = diff;
                c_curr[idx] = c->data[p][i];
                diff_sq += diff * diff;
                idx++;
            }
        }
        double error = sqrt(diff_sq / (double)total_dim);

        if (iter % 10 == 0 || error < tolerance) {
            printf("  [Iter %4d] RMS Error = %.4e\n", iter, error);
        }

        if (error < tolerance) {
            printf("✓ Convergence achieved in %d iterations! Final RMS Error: %.4e\n", iter, error);
            free(d_curr);
            free(c_curr);
            break;
        }

        // 6. Walker-Ni Multi-Vector Anderson Acceleration
        if (hist_count < M_DEPTH) {
            memcpy(c_hist[hist_count], c_curr, total_dim * sizeof(double));
            memcpy(d_hist[hist_count], d_curr, total_dim * sizeof(double));
            hist_count++;
        } else {
            double *tmp_c = c_hist[0];
            double *tmp_d = d_hist[0];
            for (int m = 0; m < M_DEPTH - 1; m++) {
                c_hist[m] = c_hist[m + 1];
                d_hist[m] = d_hist[m + 1];
            }
            c_hist[M_DEPTH - 1] = tmp_c;
            d_hist[M_DEPTH - 1] = tmp_d;
            memcpy(c_hist[M_DEPTH - 1], c_curr, total_dim * sizeof(double));
            memcpy(d_hist[M_DEPTH - 1], d_curr, total_dim * sizeof(double));
        }

        int applied_anderson = 0;
        if (hist_count >= 2) {
            int m = hist_count;
            int K = m - 1;
            double Amat[6][6] = {{0}};
            double bvec[6] = {0};
            double gamma_vec[6] = {0};

            for (int j = 0; j < K; j++) {
                for (int k_idx = j; k_idx < K; k_idx++) {
                    double dot = 0.0;
                    for (int idx_pt = 0; idx_pt < total_dim; idx_pt++) {
                        double dd_j = d_hist[j][idx_pt] - d_hist[K][idx_pt];
                        double dd_k = d_hist[k_idx][idx_pt] - d_hist[K][idx_pt];
                        dot += dd_j * dd_k;
                    }
                    Amat[j][k_idx] = dot;
                    Amat[k_idx][j] = dot;
                }

                double dot_rhs = 0.0;
                for (int idx_pt = 0; idx_pt < total_dim; idx_pt++) {
                    double dd_j = d_hist[j][idx_pt] - d_hist[K][idx_pt];
                    dot_rhs += dd_j * d_hist[K][idx_pt];
                }
                bvec[j] = -dot_rhs;
            }

            double max_diag = 0.0;
            for (int j = 0; j < K; j++) {
                if (Amat[j][j] > max_diag) max_diag = Amat[j][j];
            }
            double lambda = (max_diag > 1e-16) ? 1e-4 * max_diag : 1e-12;
            for (int j = 0; j < K; j++) {
                Amat[j][j] += lambda;
            }

            if (solve_small_system_mode2(K, Amat, bvec, gamma_vec)) {
                double gamma_last = 1.0;
                for (int j = 0; j < K; j++) {
                    gamma_last -= gamma_vec[j];
                }

                double max_w = fabs(gamma_last);
                for (int j = 0; j < K; j++) {
                    if (fabs(gamma_vec[j]) > max_w) max_w = fabs(gamma_vec[j]);
                }
                if (max_w > 5.0) {
                    double scale = 5.0 / max_w;
                    for (int j = 0; j < K; j++) gamma_vec[j] *= scale;
                    gamma_last = 1.0;
                    for (int j = 0; j < K; j++) gamma_last -= gamma_vec[j];
                }

                int val_valid = 1;
                for (int pt = 0; pt < total_dim; pt++) {
                    double val = 0.0;
                    for (int j = 0; j < K; j++) {
                        val += gamma_vec[j] * (c_hist[j][pt] + alpha_picard * d_hist[j][pt]);
                    }
                    val += gamma_last * (c_hist[K][pt] + alpha_picard * d_hist[K][pt]);
                    if (isnan(val) || isinf(val) || fabs(val) > 1e6) {
                        val_valid = 0;
                        break;
                    }
                }

                if (val_valid) {
                    idx = 0;
                    for (int p = 0; p < n_projections; p++) {
                        for (int i = 0; i < nodes; i++) {
                            double val = 0.0;
                            for (int j = 0; j < K; j++) {
                                val += gamma_vec[j] * (c_hist[j][idx] + alpha_picard * d_hist[j][idx]);
                            }
                            val += gamma_last * (c_hist[K][idx] + alpha_picard * d_hist[K][idx]);
                            c->data[p][i] = val;
                            idx++;
                        }
                    }
                    applied_anderson = 1;
                } else {
                    hist_count = 0;
                }
            }
        }

        if (!applied_anderson) {
            for (int p = 0; p < n_projections; p++) {
                for (int i = 0; i < nodes; i++) {
                    c->data[p][i] += alpha_picard * (c_new->data[p][i] - c->data[p][i]);
                }
            }
        }


        free(d_curr);
        free(c_curr);
    }

    // ----------------------------------------------------
    // Save Results
    // ----------------------------------------------------
    mkdir(output_dir, 0777);

    char fname_r[512], fname_c[512], fname_k[512];
    snprintf(fname_r, sizeof(fname_r), "%s/mode2_r_profiles.dat", output_dir);
    snprintf(fname_c, sizeof(fname_c), "%s/mode2_c_profiles.dat", output_dir);
    snprintf(fname_k, sizeof(fname_k), "%s/mode2_k_profiles.dat", output_dir);

    FILE *f_r = fopen(fname_r, "w");
    FILE *f_c = fopen(fname_c, "w");
    FILE *f_k = fopen(fname_k, "w");

    if (f_r && f_c && f_k) {
        fprintf(f_r, "# r\tg000\th110\th112\th022\th202\th220\th222\th224\n");
        fprintf(f_c, "# r\tc000\tc110\tc112\tc022\tc202\tc220\tc222\tc224\n");
        fprintf(f_k, "# k\tS000\tS110\tS112\tS022\tS202\tS220\tS222\tS224\n");

        for (int i = 0; i < nodes; i++) {
            fprintf(f_r, "%.6f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                    r[i], h->data[0][i] + 1.0, h->data[1][i], h->data[2][i],
                    h->data[3][i], h->data[4][i], h->data[5][i], h->data[6][i], h->data[7][i]);

            fprintf(f_c, "%.6f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                    r[i], c->data[0][i], c->data[1][i], c->data[2][i],
                    c->data[3][i], c->data[4][i], c->data[5][i], c->data[6][i], c->data[7][i]);

            fprintf(f_k, "%.6f\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\t%.8e\n",
                    k[i], 1.0 + rho * H_k->data[0][i], rho * H_k->data[1][i], rho * H_k->data[2][i],
                    rho * H_k->data[3][i], rho * H_k->data[4][i], rho * H_k->data[5][i],
                    rho * H_k->data[6][i], rho * H_k->data[7][i]);
        }

        fclose(f_r);
        fclose(f_c);
        fclose(f_k);
        printf("✓ Saved Mode 2 output files:\n  - %s\n  - %s\n  - %s\n", fname_r, fname_c, fname_k);
    }

    // Free memory
    free_projection_matrix(h);
    free_projection_matrix(c);
    free_projection_matrix(eta);
    free_projection_matrix(C_k);
    free_projection_matrix(H_k);
    free_projection_matrix(c_new);

    free(r);
    free(k);
    free(K0_fwd);
    free(K0_inv);
    free(K2_fwd);
    free(K2_inv);
    free(K4_fwd);
    free(K4_inv);
    free(c_HS);
    free(h_HS);
    free(d_ln_g_HS);
    free(d_eta_HS);

    for (int m = 0; m < M_DEPTH; m++) {
        free(c_hist[m]);
        free(d_hist[m]);
    }
}
