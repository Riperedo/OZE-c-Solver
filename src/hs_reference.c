/**
 * @file hs_reference.c
 * @brief Unified Percus-Yevick and Verlet-Weis (1972) hard-sphere reference systems.
 *
 * Uses exact Wertheim-Thiele Fourier transforms for c_PY(k), analytical
 * reciprocal-space Verlet-Weis (1972) corrections with step-discontinuity
 * subtraction to eliminate Gibbs ringing at r = sigma+, and discrete OZ
 * self-consistency projection so that (c_HS, h_HS, d_ln_g_HS, d_eta_HS) are
 * simultaneously smooth, alias-free, and strictly positive in S_HS(k -> 0).
 */

#include "hs_reference.h"
#include "math_aux.h"
#include <math.h>
#include <stdlib.h>

/**
 * Exact Wertheim-Thiele analytical 3D Fourier transform c_hat_PY(k; d, eta)
 * for hard spheres of diameter d and packing fraction eta.
 */
static double py_chat_exact(double k, double d, double eta) {
    double x = k * d;
    double one_m = 1.0 - eta;
    double one_m4 = one_m * one_m * one_m * one_m;
    double l1 = (1.0 + 2.0 * eta) * (1.0 + 2.0 * eta) / one_m4;
    double l2 = -(1.0 + 0.5 * eta) * (1.0 + 0.5 * eta) / one_m4;

    double t1, t2, t3;
    if (x < 0.1) {
        double x2 = x * x;
        double x4 = x2 * x2;
        double x6 = x4 * x2;
        t1 = l1 * (1.0 / 3.0 - x2 / 30.0 + x4 / 840.0 - x6 / 45360.0);
        t2 = 6.0 * eta * l2 * (1.0 / 4.0 - x2 / 24.0 + x4 / 720.0 - x6 / 40320.0);
        t3 = 0.5 * eta * l1 * (1.0 / 6.0 - x2 / 48.0 + x4 / 1200.0 - x6 / 50400.0);
    } else {
        double sx = sin(x);
        double cx = cos(x);
        double x2 = x * x;
        double x3 = x2 * x;
        double x4 = x2 * x2;
        double x6 = x4 * x2;
        t1 = l1 * (sx - x * cx) / x3;
        t2 = 6.0 * eta * l2 * (2.0 * x * sx - (x2 - 2.0) * cx - 2.0) / x4;
        t3 = 0.5 * eta * l1 * ((4.0 * x3 - 24.0 * x) * sx
                             - (x4 - 12.0 * x2 + 24.0) * cx + 24.0) / x6;
    }

    return -4.0 * M_PI * (d * d * d) * (t1 + t2 + t3);
}

int compute_hs_reference(HSReferenceModel model,
                         double *c_HS,
                         double *h_HS,
                         double *d_ln_g_HS,
                         double *d_eta_HS,
                         double rho,
                         double sigma,
                         HankelContext *hankel) {
    if (!c_HS || !h_HS || !d_ln_g_HS || !d_eta_HS || !hankel || rho <= 0.0 || sigma <= 0.0) {
        return -1;
    }

    const int nodes = hankel->nodes;
    const double dr = hankel->dr;
    const double *r = hankel->r;
    const double *k = hankel->k;
    const size_t n = (size_t)nodes;

    double *C_k = calloc(n, sizeof(double));
    double *H_k = calloc(n, sizeof(double));
    double *ln_g_HS = calloc(n, sizeof(double));
    double *eta_HS = calloc(n, sizeof(double));

    if (!C_k || !H_k || !ln_g_HS || !eta_HS) {
        free(C_k);
        free(H_k);
        free(ln_g_HS);
        free(eta_HS);
        return -1;
    }

    double eta_vol = rho * M_PI * (sigma * sigma * sigma) / 6.0;

    if (model == HS_REF_PY) {
        double one_m = 1.0 - eta_vol;
        double one_m4 = one_m * one_m * one_m * one_m;
        double lambda1 = (1.0 + 2.0 * eta_vol) * (1.0 + 2.0 * eta_vol) / one_m4;
        double lambda2 = -(1.0 + 0.5 * eta_vol) * (1.0 + 0.5 * eta_vol) / one_m4;

        for (int i = 0; i < nodes; i++) {
            if (r[i] <= sigma) {
                double x = r[i] / sigma;
                c_HS[i] = -lambda1 - 6.0 * eta_vol * lambda2 * x - 0.5 * eta_vol * lambda1 * (x * x * x);
            } else {
                c_HS[i] = 0.0;
            }
        }

        hankel_forward(hankel, 0, c_HS, C_k);
        for (int i = 0; i < nodes; i++) {
            double denom = 1.0 - rho * C_k[i];
            H_k[i] = (fabs(denom) > 1e-12) ? (C_k[i] / denom) : 0.0;
        }
        hankel_inverse(hankel, 0, H_k, h_HS);
    } else {
        // Verlet-Weis (1972) effective packing fraction and hard-core diameter
        double eta_W = eta_vol * (1.0 - eta_vol / 16.0);
        double d_W = sigma * cbrt(eta_W / eta_vol);

        double one_m = 1.0 - eta_W;
        double one_m2 = one_m * one_m;
        double one_m3 = one_m2 * one_m;
        double one_m4 = one_m2 * one_m2;

        double *c_ext_vw = malloc(n * sizeof(double));
        double *N_k = malloc(n * sizeof(double));
        if (!c_ext_vw || !N_k) {
            free(c_ext_vw);
            free(N_k);
            free(C_k);
            free(H_k);
            free(ln_g_HS);
            free(eta_HS);
            return -1;
        }

        // 1. Exact Wertheim-Thiele H_PY(k; d_W, eta_W)
        for (int i = 0; i < nodes; i++) {
            double ck_w = py_chat_exact(k[i], d_W, eta_W);
            double denom = 1.0 - rho * ck_w;
            H_k[i] = (fabs(denom) > 1e-12) ? (ck_w / denom) : 0.0;
        }

        // 2. Verlet-Weis (1972) Eqs. (20)-(22) short-range correction parameters
        double g_py_at_d = (1.0 + 0.5 * eta_W) / one_m2;
        double dg_py_at_d = -4.5 * eta_W * (1.0 + eta_W) / one_m3;
        double g_py_at_sigma = g_py_at_d + dg_py_at_d * (sigma / d_W - 1.0);
        if (g_py_at_sigma < 1.0) {
            g_py_at_sigma = g_py_at_d;
        }

        double A = sigma * 0.75 * eta_W * eta_W * (1.0 - 0.7117 * eta_W - 0.114 * eta_W * eta_W) / one_m4;

        // 4-point Gauss-Legendre quadrature over the sub-cell shell [d_W, sigma]
        static const double gl_x[4] = {
            -0.8611363115940526, -0.3399810435848563,
             0.3399810435848563,  0.8611363115940526
        };
        static const double gl_w[4] = {
            0.3478548451374538, 0.6521451548625461,
            0.6521451548625461, 0.3478548451374538
        };
        double half_shell = 0.5 * (sigma - d_W);
        double mid_shell = 0.5 * (sigma + d_W);
        double rq[4], wq[4], gq[4];
        double shell_vol_integral = 0.0;
        for (int q = 0; q < 4; q++) {
            rq[q] = mid_shell + half_shell * gl_x[q];
            wq[q] = half_shell * gl_w[q];
            double frac = (sigma > d_W) ? ((rq[q] - d_W) / (sigma - d_W)) : 0.0;
            gq[q] = g_py_at_d + (g_py_at_sigma - g_py_at_d) * frac;
            shell_vol_integral += 4.0 * M_PI * wq[q] * rq[q] * rq[q] * gq[q];
        }

        double mu_vw = (shell_vol_integral > 1e-15 && A > 1e-15)
                     ? (2.0 * M_PI * A * sigma * sigma / shell_vol_integral)
                     : (24.0 * A / (eta_W * g_py_at_d * sigma));

        // 3. Exact alias-free reciprocal-space H_VW(k) -> C_VW(k) with step-jump subtraction
        //    Subtracting a scaled PY polynomial removes the 1/k^2 jump discontinuity at r=sigma,
        //    eliminating Gibbs ringing in the exterior Verlet-Weis direct correlation tail c_HS(r > sigma).
        double one_m_e = 1.0 - eta_vol;
        double one_m_e4 = (one_m_e * one_m_e) * (one_m_e * one_m_e);
        double g_py_contact = (1.0 + 0.5 * eta_vol) / (one_m_e * one_m_e);
        double g_vw_contact = g_py_at_sigma + A;
        double jump_scale = g_vw_contact / g_py_contact;
        double l1_e = (1.0 + 2.0 * eta_vol) * (1.0 + 2.0 * eta_vol) / one_m_e4;
        double l2_e = -(1.0 + 0.5 * eta_vol) * (1.0 + 0.5 * eta_vol) / one_m_e4;

        double mu2 = mu_vw * mu_vw;
        double four_mu4 = 4.0 * mu2 * mu2;
        for (int i = 0; i < nodes; i++) {
            double ki = k[i];
            double k2 = ki * ki;
            double k4 = k2 * k2;
            double denom_dg = k4 + four_mu4;
            double ic = mu_vw * (k2 + 2.0 * mu2) / denom_dg;
            double is = (k2 * ki) / denom_dg;
            double dg_hat = (4.0 * M_PI * A * sigma / ki) * (sin(ki * sigma) * ic + cos(ki * sigma) * is);

            double shell_hat = 0.0;
            for (int q = 0; q < 4; q++) {
                shell_hat += wq[q] * rq[q] * gq[q] * sin(ki * rq[q]);
            }
            shell_hat *= (4.0 * M_PI / ki);

            double h_vw_k = H_k[i] + dg_hat - shell_hat;
            double s_vw_k = 1.0 + rho * h_vw_k;
            if (s_vw_k < 1e-8) {
                s_vw_k = 1e-8;
            }
            double ck_vw = h_vw_k / s_vw_k;
            C_k[i] = ck_vw - jump_scale * py_chat_exact(ki, sigma, eta_vol);
        }

        // Inverse transform smooth residual Delta C(k) -> smooth Delta c(r)
        hankel_inverse(hankel, 0, C_k, c_HS);
        for (int i = 0; i < nodes; i++) {
            if (r[i] <= sigma) {
                double x = r[i] / sigma;
                double c_jump = jump_scale * (-l1_e - 6.0 * eta_vol * l2_e * x - 0.5 * eta_vol * l1_e * (x * x * x));
                c_HS[i] += c_jump;
                c_ext_vw[i] = 0.0;
            } else {
                c_ext_vw[i] = c_HS[i];
            }
        }

        // 4. Project (c_HS, h_HS) to exact discrete OZ self-consistency on the active grid:
        //    keep the smooth Verlet-Weis exterior tail c_ext_vw(r > sigma) fixed while enforcing
        //    h_HS(r <= sigma) = -1 via Picard relaxation of c_HS(r <= sigma).
        for (int it = 0; it < 120; it++) {
            hankel_forward(hankel, 0, c_HS, C_k);
            for (int i = 0; i < nodes; i++) {
                double denom = 1.0 - rho * C_k[i];
                H_k[i] = (fabs(denom) > 1e-12) ? (C_k[i] / denom) : 0.0;
                N_k[i] = H_k[i] - C_k[i];
            }
            hankel_inverse(hankel, 0, N_k, eta_HS);

            double max_diff = 0.0;
            for (int i = 0; i < nodes; i++) {
                if (r[i] <= sigma) {
                    double c_target = -1.0 - eta_HS[i];
                    double diff = fabs(c_target - c_HS[i]);
                    if (diff > max_diff) {
                        max_diff = diff;
                    }
                    c_HS[i] = 0.5 * c_HS[i] + 0.5 * c_target;
                } else {
                    c_HS[i] = c_ext_vw[i];
                }
            }
            if (max_diff < 1e-10) {
                break;
            }
        }

        // Final consistent h_HS = c_HS + eta_HS (exact zero-Gibbs hard core)
        hankel_forward(hankel, 0, c_HS, C_k);
        for (int i = 0; i < nodes; i++) {
            double denom = 1.0 - rho * C_k[i];
            H_k[i] = (fabs(denom) > 1e-12) ? (C_k[i] / denom) : 0.0;
            N_k[i] = H_k[i] - C_k[i];
        }
        hankel_inverse(hankel, 0, N_k, eta_HS);
        for (int i = 0; i < nodes; i++) {
            h_HS[i] = (r[i] <= sigma) ? -1.0 : (c_HS[i] + eta_HS[i]);
        }

        free(c_ext_vw);
        free(N_k);
    }

    // Compute cavity log(g_HS) and indirect correlation eta_HS = h_HS - c_HS strictly in r > sigma
    int i_core = 0;
    while (i_core < nodes && r[i_core] <= sigma) {
        i_core++;
    }

    for (int i = 0; i < nodes; i++) {
        if (i >= i_core) {
            double g_val = h_HS[i] + 1.0;
            if (g_val < 1e-12) {
                g_val = 1e-12;
            }
            ln_g_HS[i] = log(g_val);
            eta_HS[i] = h_HS[i] - c_HS[i];
        } else {
            ln_g_HS[i] = 0.0;
            eta_HS[i] = 0.0;
        }
    }

    // Compute radial derivatives using 2nd-order one-sided difference at r = sigma+
    for (int i = 0; i < nodes; i++) {
        if (i < i_core) {
            d_ln_g_HS[i] = 0.0;
            d_eta_HS[i] = 0.0;
        } else if (i == i_core) {
            if (i_core < nodes - 2) {
                d_ln_g_HS[i] = (-3.0 * ln_g_HS[i] + 4.0 * ln_g_HS[i + 1] - ln_g_HS[i + 2]) / (2.0 * dr);
                d_eta_HS[i] = (-3.0 * eta_HS[i] + 4.0 * eta_HS[i + 1] - eta_HS[i + 2]) / (2.0 * dr);
            } else if (i_core < nodes - 1) {
                d_ln_g_HS[i] = (ln_g_HS[i + 1] - ln_g_HS[i]) / dr;
                d_eta_HS[i] = (eta_HS[i + 1] - eta_HS[i]) / dr;
            } else {
                d_ln_g_HS[i] = 0.0;
                d_eta_HS[i] = 0.0;
            }
        } else if (i == nodes - 1) {
            d_ln_g_HS[i] = (ln_g_HS[nodes - 1] - ln_g_HS[nodes - 2]) / dr;
            d_eta_HS[i] = (eta_HS[nodes - 1] - eta_HS[nodes - 2]) / dr;
        } else {
            d_ln_g_HS[i] = (ln_g_HS[i + 1] - ln_g_HS[i - 1]) / (2.0 * dr);
            d_eta_HS[i] = (eta_HS[i + 1] - eta_HS[i - 1]) / (2.0 * dr);
        }
    }

    free(C_k);
    free(H_k);
    free(ln_g_HS);
    free(eta_HS);
    return 0;
}
