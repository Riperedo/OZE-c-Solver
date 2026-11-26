/**
 * @file solver_mode2.c
 * @brief Extended Mode 2 (Basis Set II: 8 projections, m,n <= 2) Dipolar Hard Spheres OZ solver.
 */

#include "structures_nonspherical.h"
#include "anderson_mixer.h"
#include "hankel_transforms.h"
#include "hs_reference.h"
#include "math_aux.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief Blum chi-mode Ornstein-Zernike inversion in k-space for Basis Set II (8 projections).
 */
void solve_oz_k_space_mode2(ProjectionMatrix *C_mat, ProjectionMatrix *H_mat, int nodes, double rho) {
    const double sqrt5 = sqrt(5.0);
    const double coeff_02 = 2.0 * sqrt5 / 5.0; // 2 / sqrt(5)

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

        // (1, 1) scalar in chi = 0
        double denom0_11 = 1.0 - rho * C0_11;
        double H0_11 = (fabs(denom0_11) > 1e-12) ? (C0_11 / denom0_11) : 0.0;

        // 2. Chi = 1 Block (C1_* carries (-1)^1 parity sign, so 1 - (-1)^1 * rho * C1 = 1 + rho * C1)
        double C1_11 = (-1.0 / 3.0) * C110 + (1.0 / 3.0) * C112;
        double C1_22 = -0.2 * C220 - 0.2 * C222 + 3.2 * C224;

        double denom1_11 = 1.0 + rho * C1_11;
        double H1_11 = (fabs(denom1_11) > 1e-12) ? (C1_11 / denom1_11) : 0.0;

        double denom1_22 = 1.0 + rho * C1_22;
        double H1_22 = (fabs(denom1_22) > 1e-12) ? (C1_22 / denom1_22) : 0.0;

        // 3. Chi = 2 Block
        double C2_22 = 0.2 * C220 - 0.4 * C222 + 0.8 * C224;
        double denom2_22 = 1.0 - rho * C2_22;
        double H2_22 = (fabs(denom2_22) > 1e-12) ? (C2_22 / denom2_22) : 0.0;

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

int solver_mode2_run(const DipolarSolverConfig *cfg) {
    if (!cfg || cfg->nodes <= 1 || cfg->rmax <= 0.0 || cfg->temp <= 0.0 ||
        cfg->rho <= 0.0 || cfg->dipole_moment <= 0.0) {
        fprintf(stderr, "Error: Invalid parameters passed to solver_mode2_run.\n");
        return 1;
    }

    const int n_projections = 8;
    const int mode_l[8] = {0, 0, 2, 2, 2, 0, 2, 4};
    const char *labels[8] = {"000", "110", "112", "022", "202", "220", "222", "224"};

    const int nodes = cfg->nodes;
    const int closureID = cfg->closure_id;
    const double rho = cfg->rho;
    const double temp = cfg->temp;
    const double dipole_moment = cfg->dipole_moment;
    const double rmax = cfg->rmax;
    const double sigma = 1.0;
    const char *out_dir = (cfg->output_dir && cfg->output_dir[0] != '\0') ? cfg->output_dir : "output";
    const double tolerance = (cfg->tol > 0.0) ? cfg->tol : 1e-6;
    const int max_iter_final = (cfg->max_iter > 0) ? cfg->max_iter : 1000;

    printf("\n=========================================================================\n");
    printf("Initializing Extended Mode 2 Solver (Basis Set II: m,n <= 2)...\n");
    printf("Closure: %d (0=MSA, 1=RLHNC, 2=QHNC, 3=RHNC)\n", closureID);
    printf("HS Reference: %s\n", (cfg->hs_ref == HS_REF_PY) ? "Percus-Yevick" : "Verlet-Weis (1972)");
    printf("Temperature (T*): %.4f, Dipole Moment (mu*): %.4f (beta*mu^2 = %.4f)\n",
           temp, dipole_moment, (1.0 / temp) * dipole_moment * dipole_moment);
    printf("Density (rho*): %.4f, Nodes: %d, rmax: %.2f\n", rho, nodes, rmax);
    printf("=========================================================================\n");

    int status = 1;
    ProjectionMatrix *h = NULL;
    ProjectionMatrix *c = NULL;
    ProjectionMatrix *eta = NULL;
    ProjectionMatrix *C_k = NULL;
    ProjectionMatrix *H_k = NULL;
    ProjectionMatrix *c_new = NULL;
    HankelContext *hankel = NULL;
    AndersonMixer *mixer = NULL;
    RHNCWorkspace *rhnc_ws = NULL;

    double *c_HS = NULL;
    double *h_HS = NULL;
    double *d_ln_g_HS = NULL;
    double *d_eta_HS = NULL;
    double *T_stages = NULL;
    double *tail_r = NULL;
    double *tail_k = NULL;
    double *c_core_2 = NULL;
    double *N_k = NULL;
    double *c_flat = NULL;
    double *c_new_flat = NULL;
    double *c_next_flat = NULL;

    const size_t n = (size_t)nodes;
    const size_t total_dim = (size_t)n_projections * n;

    h = create_projection_matrix(n_projections, nodes);
    c = create_projection_matrix(n_projections, nodes);
    eta = create_projection_matrix(n_projections, nodes);
    C_k = create_projection_matrix(n_projections, nodes);
    H_k = create_projection_matrix(n_projections, nodes);
    c_new = create_projection_matrix(n_projections, nodes);
    hankel = hankel_context_create(nodes, rmax, 4, cfg->hankel_backend);
    mixer = anderson_mixer_create(4, total_dim, 0.40);
    if (closureID == 3) {
        rhnc_ws = rhnc_workspace_create(n_projections, nodes);
    }

    c_HS = malloc(n * sizeof(double));
    h_HS = malloc(n * sizeof(double));
    d_ln_g_HS = malloc(n * sizeof(double));
    d_eta_HS = malloc(n * sizeof(double));
    tail_r = malloc(n * sizeof(double));
    tail_k = malloc(n * sizeof(double));
    c_core_2 = malloc(n * sizeof(double));
    N_k = malloc(n * sizeof(double));
    c_flat = malloc(total_dim * sizeof(double));
    c_new_flat = malloc(total_dim * sizeof(double));
    c_next_flat = malloc(total_dim * sizeof(double));

    if (!h || !c || !eta || !C_k || !H_k || !c_new || !hankel || !mixer ||
        (closureID == 3 && !rhnc_ws) ||
        !c_HS || !h_HS || !d_ln_g_HS || !d_eta_HS ||
        !tail_r || !tail_k || !c_core_2 || !N_k || !c_flat || !c_new_flat || !c_next_flat) {
        fprintf(stderr, "Error: Memory allocation failed in solver_mode2_run.\n");
        goto cleanup;
    }

    for (int p = 0; p < n_projections; p++) {
        set_projection_label(h, p, labels[p]);
        set_projection_label(c, p, labels[p]);
        set_projection_label(eta, p, labels[p]);
        set_projection_label(C_k, p, labels[p]);
        set_projection_label(H_k, p, labels[p]);
    }

    const double *r = hankel->r;
    const double *k = hankel->k;

    if (compute_hs_reference(cfg->hs_ref, c_HS, h_HS, d_ln_g_HS, d_eta_HS, rho, sigma, hankel) != 0) {
        fprintf(stderr, "Error: Failed to compute hard-sphere reference for Mode 2.\n");
        goto cleanup;
    }

    // Temperature continuation schedule (auto-enabled when y > 0.65 to avoid unscreened Clausius-Mossotti pole)
    double target_y = (4.0 * M_PI / 9.0) * rho * (dipole_moment * dipole_moment) / temp;
    double eff_temp_start = cfg->temp_start;
    int eff_ramp_steps = cfg->ramp_steps;
    if (!(eff_temp_start > temp && eff_ramp_steps > 1) && target_y > 0.65) {
        eff_temp_start = temp * (target_y / 0.50);
        int auto_steps = (int)ceil(log(target_y / 0.50) / log(1.30)) + 2;
        if (auto_steps < 3) auto_steps = 3;
        if (auto_steps > 20) auto_steps = 20;
        eff_ramp_steps = auto_steps;
        printf("Auto-Continuation Enabled (y = %.3f > 0.65): %d stages from T* = %.4f down to %.4f\n",
               target_y, eff_ramp_steps, eff_temp_start, temp);
    }

    int num_stages = (eff_temp_start > temp && eff_ramp_steps > 1) ? eff_ramp_steps : 1;
    T_stages = malloc((size_t)num_stages * sizeof(double));
    if (!T_stages) {
        fprintf(stderr, "Error: Memory allocation failed for T_stages.\n");
        goto cleanup;
    }
    if (num_stages > 1) {
        double ratio = pow(temp / eff_temp_start, 1.0 / (double)(num_stages - 1));
        for (int s = 0; s < num_stages; s++) {
            T_stages[s] = eff_temp_start * pow(ratio, (double)s);
        }
        T_stages[num_stages - 1] = temp;
        if (cfg->temp_start > temp && cfg->ramp_steps > 1) {
            printf("Temperature Continuation Enabled: %d stages from T*=%.4f down to T*=%.4f\n",
                   num_stages, eff_temp_start, temp);
        }
    } else {
        T_stages[0] = temp;
    }

    int final_converged = 0;
    double final_error = 1.0;

    printf("Starting Picard / Anderson Iteration...\n");

    for (int stage = 0; stage < num_stages; stage++) {
        double current_T = T_stages[stage];
        double beta = 1.0 / current_T;
        double beta_mu2 = beta * dipole_moment * dipole_moment;

        for (int i = 0; i < nodes; i++) {
            double ri = r[i];
            tail_r[i] = (ri > sigma) ? (beta_mu2 / (ri * ri * ri)) : 0.0;
            tail_k[i] = analytical_dipolar_tail_k(k[i], beta_mu2, sigma);
        }

        if (num_stages > 1) {
            printf("\n>>> [Mode 2 Continuation Stage %d/%d] Target T* = %.4f (beta*mu^2 = %.3f) <<<\n",
                   stage + 1, num_stages, current_T, beta_mu2);
        }

        if (stage == 0) {
            if (closureID == 0) {
                /* Initialize MSA directly with zero exterior tail on non-dipolar projections */
                closure_MSA_mode2(c->data, eta->data, r, nodes, beta_mu2, sigma);
            } else {
                for (int p = 0; p < n_projections; p++) {
                    for (int i = 0; i < nodes; i++) {
                        if (p == 0) {
                            c->data[p][i] = c_HS[i];
                        } else if (p == 2) {
                            c->data[p][i] = tail_r[i];
                        } else {
                            c->data[p][i] = 0.0;
                        }
                    }
                }
            }
        } else {
            // Pole-preserving continuation predictor keeping 1 - (rho/3)*C1(0) > 0
            double prev_T = T_stages[stage - 1];
            double prev_beta_mu2 = (dipole_moment * dipole_moment) / prev_T;
            double prev_y = (4.0 * M_PI / 9.0) * rho * prev_beta_mu2;
            double new_y = (4.0 * M_PI / 9.0) * rho * beta_mu2;
            double d1_old = 1.0 - (rho / 3.0) * (C_k->data[1][0] - C_k->data[2][0]);
            double s_scr = (1.0 - d1_old) - prev_y;
            double kappa = (prev_beta_mu2 > 0.0) ? (beta_mu2 / prev_beta_mu2) : 1.0;
            if (s_scr < -0.05 && d1_old > 1e-4) {
                kappa = (new_y - 1.0 + d1_old) / (-s_scr);
                if (kappa < 1.0) kappa = 1.0;
                if (kappa > 2.5) kappa = 2.5;
            }
            for (int i = 0; i < nodes; i++) {
                double ri = r[i];
                double prev_tail = (ri > sigma) ? (prev_beta_mu2 / (ri * ri * ri)) : 0.0;
                double c2_short = c->data[2][i] - prev_tail;
                c->data[1][i] *= kappa;
                if (closureID == 0 && ri > sigma) {
                    c->data[2][i] = tail_r[i];
                } else {
                    c->data[2][i] = kappa * c2_short + tail_r[i];
                }
            }
        }

        double stage_y = (4.0 * M_PI / 9.0) * rho * beta_mu2;
        double default_alpha = (closureID == 3 || stage_y > 1.8) ? 0.15
                             : ((closureID == 2 && stage_y > 0.7) ? 0.20 : 0.35);
        double alpha_picard = (cfg->mix_alpha > 0.0) ? cfg->mix_alpha : default_alpha;
        anderson_mixer_reset(mixer);
        anderson_mixer_set_alpha(mixer, alpha_picard);

        double stage_tol = (stage < num_stages - 1) ? 1e-4 : tolerance;
        int max_iter_stage = (stage < num_stages - 1) ? 300 : max_iter_final;
        double error = 1.0;
        int iter = 0;

        for (iter = 0; iter < max_iter_stage; iter++) {
            // 1. Forward Hankel Transform c(r) -> C(k) with dipolar tail splitting
            for (int p = 0; p < n_projections; p++) {
                int l = mode_l[p];
                if (p == 2) {
                    for (int j = 0; j < nodes; j++) {
                        c_core_2[j] = c->data[2][j] - tail_r[j];
                    }
                    hankel_forward(hankel, 2, c_core_2, C_k->data[2]);
                    for (int i = 0; i < nodes; i++) {
                        C_k->data[2][i] += tail_k[i];
                    }
                } else {
                    hankel_forward(hankel, l, c->data[p], C_k->data[p]);
                }
            }

            // 2. OZ Inversion in k-space
            solve_oz_k_space_mode2(C_k, H_k, nodes, rho);

            // 3. Inverse Hankel Transform N(k) = H(k) - C(k) -> eta(r)
            for (int p = 0; p < n_projections; p++) {
                int l = mode_l[p];
                for (int j = 0; j < nodes; j++) {
                    N_k[j] = H_k->data[p][j] - C_k->data[p][j];
                }
                hankel_inverse(hankel, l, N_k, eta->data[p]);
                for (int i = 0; i < nodes; i++) {
                    h->data[p][i] = c->data[p][i] + eta->data[p][i];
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
                if (closure_RHNC_mode2(c_new->data, h->data, eta->data, r, nodes,
                                       beta_mu2, sigma, c_HS, h_HS, d_ln_g_HS, d_eta_HS, rhnc_ws) != 0) {
                    fprintf(stderr, "Error: Mode 2 RHNC closure evaluation failed.\n");
                    goto cleanup;
                }
            }

            // 5. Compute RMS Error Norm and flatten vectors
            double diff_sq = 0.0;
            size_t idx = 0;
            for (int p = 0; p < n_projections; p++) {
                for (int i = 0; i < nodes; i++) {
                    double cur = c->data[p][i];
                    double nw = c_new->data[p][i];
                    double diff = nw - cur;
                    c_flat[idx] = cur;
                    c_new_flat[idx] = nw;
                    diff_sq += diff * diff;
                    idx++;
                }
            }
            error = sqrt(diff_sq / (double)total_dim);

            if (!isfinite(error)) {
                fprintf(stderr, "Error: Non-finite residual detected in Mode 2 at iteration %d.\n", iter);
                goto cleanup;
            }

            if (iter % 10 == 0 || error < stage_tol) {
                printf("  [Iter %4d] RMS Error = %.4e\n", iter, error);
            }

            if (error < stage_tol) {
                printf("Convergence achieved in %d iterations! Final RMS Error: %.4e\n", iter, error);
                break;
            }

            // 6. Walker-Ni Anderson Acceleration / Picard fallback
            anderson_mixer_step(mixer, c_flat, c_new_flat, c_next_flat);
            idx = 0;
            for (int p = 0; p < n_projections; p++) {
                for (int i = 0; i < nodes; i++) {
                    c->data[p][i] = c_next_flat[idx++];
                }
            }

            if (closureID == 0) {
                for (int i = 0; i < nodes; i++) {
                    if (r[i] > sigma) {
                        for (int p = 0; p < n_projections; p++) {
                            c->data[p][i] = (p == 2) ? tail_r[i] : 0.0;
                        }
                    }
                }
            }
        }

        if (stage == num_stages - 1) {
            final_error = error;
            final_converged = (error < stage_tol);
        }
    }

    if (!final_converged) {
        fprintf(stderr, "Warning: Mode 2 solver did not converge within %d iterations (final error = %.4e >= %.4e).\n",
                max_iter_final, final_error, tolerance);
    }

    // Final exact k-space transform from converged c(r)
    for (int p = 0; p < n_projections; p++) {
        int l = mode_l[p];
        if (p == 2) {
            for (int j = 0; j < nodes; j++) {
                c_core_2[j] = c->data[2][j] - tail_r[j];
            }
            hankel_forward(hankel, 2, c_core_2, C_k->data[2]);
            for (int i = 0; i < nodes; i++) {
                C_k->data[2][i] += tail_k[i];
            }
        } else {
            hankel_forward(hankel, l, c->data[p], C_k->data[p]);
        }
    }
    solve_oz_k_space_mode2(C_k, H_k, nodes, rho);

    // Save Results
    if (ensure_directory_recursive(out_dir) != 0) {
        fprintf(stderr, "Error: Could not create output directory '%s'.\n", out_dir);
        goto cleanup;
    }

    char fname_r[512], fname_c[512], fname_k[512], fname_g[512];
    snprintf(fname_r, sizeof(fname_r), "%s/mode2_r_profiles.dat", out_dir);
    snprintf(fname_c, sizeof(fname_c), "%s/mode2_c_profiles.dat", out_dir);
    snprintf(fname_k, sizeof(fname_k), "%s/mode2_k_profiles.dat", out_dir);

    FILE *f_r = fopen(fname_r, "w");
    FILE *f_c = fopen(fname_c, "w");
    FILE *f_k = fopen(fname_k, "w");

    if (!f_r || !f_c || !f_k) {
        fprintf(stderr, "Error: Could not open Mode 2 output files in '%s'.\n", out_dir);
        if (f_r) fclose(f_r);
        if (f_c) fclose(f_c);
        if (f_k) fclose(f_k);
        goto cleanup;
    }

    fprintf(f_r, "# r\tg000\th110\th112\th022\th202\th220\th222\th224\n");
    fprintf(f_c, "# r\tc000\tc110\tc112\tc022\tc202\tc220\tc222\tc224\n");
    fprintf(f_k, "# k\tS000(1+rho*H000)\trho*H110\trho*H112\trho*H022\trho*H202\trho*H220\trho*H222\trho*H224\n");

    for (int i = 0; i < nodes; i++) {
        fprintf(f_r, "%.10f\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\n",
                r[i], h->data[0][i] + 1.0, h->data[1][i], h->data[2][i],
                h->data[3][i], h->data[4][i], h->data[5][i], h->data[6][i], h->data[7][i]);

        fprintf(f_c, "%.10f\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\n",
                r[i], c->data[0][i], c->data[1][i], c->data[2][i],
                c->data[3][i], c->data[4][i], c->data[5][i], c->data[6][i], c->data[7][i]);

        fprintf(f_k, "%.10f\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\n",
                k[i], 1.0 + rho * H_k->data[0][i], rho * H_k->data[1][i], rho * H_k->data[2][i],
                rho * H_k->data[3][i], rho * H_k->data[4][i], rho * H_k->data[5][i],
                rho * H_k->data[6][i], rho * H_k->data[7][i]);
    }

    fclose(f_r);
    fclose(f_c);
    fclose(f_k);

    printf("Saved Mode 2 output files:\n  - %s\n  - %s\n  - %s\n", fname_r, fname_c, fname_k);

    if (cfg->save_gamma) {
        snprintf(fname_g, sizeof(fname_g), "%s/mode2_gamma_profiles.dat", out_dir);
        FILE *f_g = fopen(fname_g, "w");
        if (f_g) {
            fprintf(f_g, "# r\tgamma000\tgamma110\tgamma112\tgamma022\tgamma202\tgamma220\tgamma222\tgamma224\n");
            for (int i = 0; i < nodes; i++) {
                fprintf(f_g, "%.10f\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\t%.12e\n",
                        r[i], eta->data[0][i], eta->data[1][i], eta->data[2][i],
                        eta->data[3][i], eta->data[4][i], eta->data[5][i], eta->data[6][i], eta->data[7][i]);
            }
            fclose(f_g);
            printf("  - %s\n", fname_g);
        } else {
            fprintf(stderr, "Error: Could not open %s for writing.\n", fname_g);
            goto cleanup;
        }
    }

    if (cfg->save_thermo) {
        snprintf(fname_g, sizeof(fname_g), "%s/mode2_thermo.dat", out_dir);
        write_dipolar_thermo_summary(fname_g, "Mode 2 DHS", r, k, nodes,
                                     rho, temp, dipole_moment, sigma,
                                     h->data[0], h->data[2],
                                     H_k->data[0], H_k->data[1],
                                     C_k->data[1], C_k->data[2]);
    }

    status = final_converged ? 0 : 1;

cleanup:
    free_projection_matrix(h);
    free_projection_matrix(c);
    free_projection_matrix(eta);
    free_projection_matrix(C_k);
    free_projection_matrix(H_k);
    free_projection_matrix(c_new);
    hankel_context_free(hankel);
    anderson_mixer_free(mixer);
    rhnc_workspace_free(rhnc_ws);
    free(c_HS);
    free(h_HS);
    free(d_ln_g_HS);
    free(d_eta_HS);
    free(T_stages);
    free(tail_r);
    free(tail_k);
    free(c_core_2);
    free(N_k);
    free(c_flat);
    free(c_new_flat);
    free(c_next_flat);
    return status;
}

int solver_mode2_core(int closureID, double temp, double rho, double dipole_moment,
                      int nodes, double rmax, const char *output_dir) {
    DipolarSolverConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.closure_id = closureID;
    cfg.temp = temp;
    cfg.rho = rho;
    cfg.dipole_moment = dipole_moment;
    cfg.nodes = nodes;
    cfg.rmax = rmax;
    cfg.output_dir = output_dir;
    cfg.hs_ref = HS_REF_VW;
    cfg.hankel_backend = HANKEL_BACKEND_MATRIX;
    return solver_mode2_run(&cfg);
}
