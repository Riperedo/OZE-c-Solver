/**
 * @file solver_dipolar.c
 * @brief Dipolar Hard Spheres (Mode 1 / Basis Set I: 000, 110, 112) Ornstein-Zernike solver.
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
 * @brief Loads a 4-column analytical structure factor file (k, S000, S110, S112)
 *        and linearly interpolates onto the solver's k-grid.
 */
static int load_analytical_sk(const char *filepath, const double *k_grid, int nodes,
                              double *S000_out, double *S110_out, double *S112_out) {
    FILE *f = fopen(filepath, "r");
    if (!f) {
        fprintf(stderr, "Error: Could not open init-sk file: %s\n", filepath);
        return -1;
    }

    int cap = 2048;
    double *k_file = malloc((size_t)cap * sizeof(double));
    double *s000_file = malloc((size_t)cap * sizeof(double));
    double *s110_file = malloc((size_t)cap * sizeof(double));
    double *s112_file = malloc((size_t)cap * sizeof(double));
    if (!k_file || !s000_file || !s110_file || !s112_file) {
        free(k_file);
        free(s000_file);
        free(s110_file);
        free(s112_file);
        fclose(f);
        return -1;
    }

    int count = 0;
    char line[512];
    while (fgets(line, sizeof(line), f)) {
        const char *p = line;
        while (*p == ' ' || *p == '\t') {
            p++;
        }
        if (*p == '#' || *p == '\n' || *p == '\r' || *p == '\0') {
            continue;
        }
        double kv, s0, s1, s2;
        if (sscanf(p, "%lf %lf %lf %lf", &kv, &s0, &s1, &s2) == 4) {
            if (count >= cap) {
                int new_cap = cap * 2;
                double *nk = realloc(k_file, (size_t)new_cap * sizeof(double));
                double *n0 = realloc(s000_file, (size_t)new_cap * sizeof(double));
                double *n1 = realloc(s110_file, (size_t)new_cap * sizeof(double));
                double *n2 = realloc(s112_file, (size_t)new_cap * sizeof(double));
                if (!nk || !n0 || !n1 || !n2) {
                    free(nk ? nk : k_file);
                    free(n0 ? n0 : s000_file);
                    free(n1 ? n1 : s110_file);
                    free(n2 ? n2 : s112_file);
                    fclose(f);
                    return -1;
                }
                k_file = nk;
                s000_file = n0;
                s110_file = n1;
                s112_file = n2;
                cap = new_cap;
            }
            if (count > 0 && kv <= k_file[count - 1]) {
                continue;
            }
            k_file[count] = kv;
            s000_file[count] = s0;
            s110_file[count] = s1;
            s112_file[count] = s2;
            count++;
        }
    }
    fclose(f);

    if (count < 2) {
        fprintf(stderr, "Error: Insufficient data points in %s (found %d)\n", filepath, count);
        free(k_file);
        free(s000_file);
        free(s110_file);
        free(s112_file);
        return -1;
    }

    for (int i = 0; i < nodes; i++) {
        double target_k = k_grid[i];
        if (target_k <= k_file[0]) {
            S000_out[i] = s000_file[0];
            S110_out[i] = s110_file[0];
            S112_out[i] = s112_file[0];
        } else if (target_k >= k_file[count - 1]) {
            double k_max_f = k_file[count - 1];
            double decay = exp(-(target_k - k_max_f) / 10.0);
            S000_out[i] = 1.0 + (s000_file[count - 1] - 1.0) * decay;
            S110_out[i] = 1.0 + (s110_file[count - 1] - 1.0) * decay;
            S112_out[i] = s112_file[count - 1] * decay;
        } else {
            int low = 0;
            int high = count - 1;
            while (low <= high) {
                int mid = low + (high - low) / 2;
                if (k_file[mid] <= target_k) {
                    low = mid + 1;
                } else {
                    high = mid - 1;
                }
            }
            int idx = high;
            if (idx < 0) {
                idx = 0;
            }
            if (idx >= count - 1) {
                idx = count - 2;
            }
            double denom = k_file[idx + 1] - k_file[idx];
            double t = (denom > 0.0) ? ((target_k - k_file[idx]) / denom) : 0.0;
            S000_out[i] = s000_file[idx] + t * (s000_file[idx + 1] - s000_file[idx]);
            S110_out[i] = s110_file[idx] + t * (s110_file[idx + 1] - s110_file[idx]);
            S112_out[i] = s112_file[idx] + t * (s112_file[idx + 1] - s112_file[idx]);
        }
    }

    free(k_file);
    free(s000_file);
    free(s110_file);
    free(s112_file);
    return 0;
}

/**
 * @brief Solves the OZ equation in k-space for Dipolar Hard Spheres via Blum/Wertheim chi-decoupling.
 *
 * From Patey's coupled k-space OZ equations:
 *   eta0 = (rho/3) * C0 * H0  (chi=0, C0 = C110 + 2*C112) => denom0 = 1 - (rho/3) * C0
 *   eta1 = (rho/3) * C1 * H1  (chi=1, C1 = C110 - C112)   => denom1 = 1 - (rho/3) * C1
 * Recovery: H110 = (H0 + 2 * H1) / 3,  H112 = (H0 - H1) / 3.
 */
void solve_oz_k_space(double **C_k, double **H_k, int nodes, double rho) {
    for (int i = 0; i < nodes; i++) {
        double C000 = C_k[0][i];
        double C110 = C_k[1][i];
        double C112 = C_k[2][i];

        double denom000 = 1.0 - rho * C000;
        H_k[0][i] = (fabs(denom000) > 1e-12) ? (C000 / denom000) : 0.0;

        double C0 = C110 + 2.0 * C112;
        double C1 = C110 - C112;

        double denom0 = 1.0 - (rho / 3.0) * C0;
        double denom1 = 1.0 - (rho / 3.0) * C1;

        double H0 = (fabs(denom0) > 1e-12) ? (C0 / denom0) : 0.0;
        double H1 = (fabs(denom1) > 1e-12) ? (C1 / denom1) : 0.0;

        H_k[1][i] = (H0 + 2.0 * H1) / 3.0;
        H_k[2][i] = (H0 - H1) / 3.0;
    }
}

int solver_dipolar_run(const DipolarSolverConfig *cfg) {
    if (!cfg || cfg->nodes <= 1 || cfg->rmax <= 0.0 || cfg->temp <= 0.0 ||
        cfg->rho <= 0.0 || cfg->dipole_moment <= 0.0) {
        fprintf(stderr, "Error: Invalid parameters passed to solver_dipolar_run.\n");
        return 1;
    }

    const int n_projections = 3;
    const int nodes = cfg->nodes;
    const int closureID = cfg->closure_id;
    const double rho = cfg->rho;
    const double temp = cfg->temp;
    const double dipole_moment = cfg->dipole_moment;
    const double rmax = cfg->rmax;
    const double sigma = 1.0;
    const char *out_dir = (cfg->output_dir && cfg->output_dir[0] != '\0') ? cfg->output_dir : "output";
    const double tolerance = (cfg->tol > 0.0) ? cfg->tol : 1e-6;
    const int max_iter_final = (cfg->max_iter > 0) ? cfg->max_iter : 800;

    printf("Initializing Dipolar Solver (Mode 1)...\n");
    printf("Closure: %d (0=MSA, 1=LHNC, 2=QHNC, 3=RHNC)\n", closureID);
    printf("Dipole Moment (mu): %.4f, Temperature (T*): %.4f\n", dipole_moment, temp);
    printf("Density (rho): %.4f, rmax: %.2f, nodes: %d\n", rho, rmax, nodes);
    if (closureID == 3) {
        printf("HS Reference: %s\n", (cfg->hs_ref == HS_REF_VW) ? "Verlet-Weis (1972)" : "Percus-Yevick");
    }

    int status = 1;
    ProjectionMatrix *h = NULL;
    ProjectionMatrix *c = NULL;
    ProjectionMatrix *eta = NULL;
    ProjectionMatrix *C_k = NULL;
    ProjectionMatrix *H_k = NULL;
    ProjectionMatrix *c_new_mat = NULL;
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

    h = create_projection_matrix(n_projections, nodes);
    c = create_projection_matrix(n_projections, nodes);
    eta = create_projection_matrix(n_projections, nodes);
    C_k = create_projection_matrix(n_projections, nodes);
    H_k = create_projection_matrix(n_projections, nodes);
    c_new_mat = create_projection_matrix(n_projections, nodes);
    hankel = hankel_context_create(nodes, rmax, 2, cfg->hankel_backend);

    const size_t n = (size_t)nodes;
    const size_t total_dim = (size_t)n_projections * n;
    mixer = anderson_mixer_create(4, total_dim, 0.4);

    tail_r = malloc(n * sizeof(double));
    tail_k = malloc(n * sizeof(double));
    c_core_2 = malloc(n * sizeof(double));
    N_k = malloc(n * sizeof(double));
    c_flat = malloc(total_dim * sizeof(double));
    c_new_flat = malloc(total_dim * sizeof(double));
    c_next_flat = malloc(total_dim * sizeof(double));

    if (!h || !c || !eta || !C_k || !H_k || !c_new_mat || !hankel || !mixer ||
        !tail_r || !tail_k || !c_core_2 || !N_k || !c_flat || !c_new_flat || !c_next_flat) {
        fprintf(stderr, "Error: Memory allocation failed in solver_dipolar_run.\n");
        goto cleanup;
    }

    const double *r = hankel->r;
    const double *k = hankel->k;

    if (closureID == 3) {
        c_HS = malloc(n * sizeof(double));
        h_HS = malloc(n * sizeof(double));
        d_ln_g_HS = malloc(n * sizeof(double));
        d_eta_HS = malloc(n * sizeof(double));
        rhnc_ws = rhnc_workspace_create(n_projections, nodes);
        if (!c_HS || !h_HS || !d_ln_g_HS || !d_eta_HS || !rhnc_ws) {
            fprintf(stderr, "Error: Memory allocation failed for RHNC reference.\n");
            goto cleanup;
        }
        if (compute_hs_reference(cfg->hs_ref, c_HS, h_HS, d_ln_g_HS, d_eta_HS, rho, sigma, hankel) != 0) {
            fprintf(stderr, "Error: Failed to compute hard-sphere reference.\n");
            goto cleanup;
        }
    }

    // Determine temperature continuation schedule.
    // When dipolar coupling y = (4*pi/9)*rho*(mu^2/T*) > 0.65 without an analytical warm-start,
    // an unscreened cold start crosses the Clausius-Mossotti pole (1 - y <= 0); auto-enable
    // a fast geometric temperature ramp starting safely at y = 0.50.
    int has_init_sk = (cfg->init_sk_file != NULL && cfg->init_sk_file[0] != '\0');
    double target_y = (4.0 * M_PI / 9.0) * rho * (dipole_moment * dipole_moment) / temp;
    double eff_temp_start = cfg->temp_start;
    int eff_ramp_steps = cfg->ramp_steps;
    if (!has_init_sk && !(eff_temp_start > temp && eff_ramp_steps > 1) && target_y > 0.65) {
        eff_temp_start = temp * (target_y / 0.50);
        int auto_steps = (int)ceil(log(target_y / 0.50) / log(1.30)) + 2;
        if (auto_steps < 3) auto_steps = 3;
        if (auto_steps > 20) auto_steps = 20;
        eff_ramp_steps = auto_steps;
        printf("Auto-Continuation Enabled (y = %.3f > 0.65): %d stages from T* = %.4f down to %.4f\n",
               target_y, eff_ramp_steps, eff_temp_start, temp);
    }

    int num_stages = has_init_sk ? 1 :
                     ((eff_temp_start > temp && eff_ramp_steps > 1) ? eff_ramp_steps : 1);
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

    for (int stage = 0; stage < num_stages; stage++) {
        double current_T = T_stages[stage];
        double beta = 1.0 / current_T;
        double beta_mu2 = beta * dipole_moment * dipole_moment;

        // Precompute real-space and analytical k-space dipolar tail once per stage
        for (int i = 0; i < nodes; i++) {
            double ri = r[i];
            tail_r[i] = (ri > sigma) ? (beta_mu2 / (ri * ri * ri)) : 0.0;
            tail_k[i] = analytical_dipolar_tail_k(k[i], beta_mu2, sigma);
        }

        if (num_stages > 1) {
            printf("\n>>> [Continuation Stage %d/%d] Target T* = %.4f (beta*mu^2 = %.3f) <<<\n",
                   stage + 1, num_stages, current_T, beta_mu2);
        }

        if (stage == 0) {
            if (has_init_sk) {
                printf("Loading Analytical S(k) from %s for Direct Warm-Start...\n", cfg->init_sk_file);
                double *S000_in = malloc(n * sizeof(double));
                double *S110_in = malloc(n * sizeof(double));
                double *S112_in = malloc(n * sizeof(double));
                double *C000_k = malloc(n * sizeof(double));
                double *C110_k = malloc(n * sizeof(double));
                double *C112_core_k = malloc(n * sizeof(double));
                if (!S000_in || !S110_in || !S112_in || !C000_k || !C110_k || !C112_core_k) {
                    free(S000_in); free(S110_in); free(S112_in);
                    free(C000_k); free(C110_k); free(C112_core_k);
                    fprintf(stderr, "Error: Memory allocation failed for init-sk buffers.\n");
                    goto cleanup;
                }

                if (load_analytical_sk(cfg->init_sk_file, k, nodes, S000_in, S110_in, S112_in) == 0) {
                    for (int i = 0; i < nodes; i++) {
                        double s000 = (fabs(S000_in[i]) > 1e-12) ? S000_in[i] : 1e-12;
                        C000_k[i] = (1.0 - 1.0 / s000) / rho;

                        double S0_val = S110_in[i] + 2.0 * S112_in[i];
                        double S1_val = S110_in[i] - S112_in[i];
                        if (fabs(S0_val) < 1e-12) S0_val = (S0_val >= 0.0) ? 1e-12 : -1e-12;
                        if (fabs(S1_val) < 1e-12) S1_val = (S1_val >= 0.0) ? 1e-12 : -1e-12;

                        // Exact inversion of S0 = 1 / (1 - (rho/3)*C0) and S1 = 1 / (1 - (rho/3)*C1)
                        double C0_val = (3.0 / rho) * (1.0 - 1.0 / S0_val);
                        double C1_val = (3.0 / rho) * (1.0 - 1.0 / S1_val);

                        C110_k[i] = (C0_val + 2.0 * C1_val) / 3.0;
                        double C112_val = (C0_val - C1_val) / 3.0;
                        C112_core_k[i] = C112_val - tail_k[i];
                    }

                    hankel_inverse(hankel, 0, C000_k, c->data[0]);
                    hankel_inverse(hankel, 0, C110_k, c->data[1]);
                    hankel_inverse(hankel, 2, C112_core_k, c->data[2]);

                    for (int j = 0; j < nodes; j++) {
                        if (r[j] > sigma) {
                            if (closureID == 0) {
                                c->data[0][j] = 0.0;
                                c->data[1][j] = 0.0;
                                c->data[2][j] = tail_r[j];
                            } else {
                                c->data[2][j] += tail_r[j];
                            }
                        }
                    }
                    printf("Analytical direct correlation initialization c(r) complete.\n");
                } else {
                    closure_MSA_dipolar(c->data, eta->data, r, nodes, beta_mu2, sigma);
                }

                free(S000_in);
                free(S110_in);
                free(S112_in);
                free(C000_k);
                free(C110_k);
                free(C112_core_k);
            } else {
                if (closureID == 3) {
                    for (int i = 0; i < nodes; i++) {
                        c->data[0][i] = c_HS[i];
                        c->data[1][i] = 0.0;
                        c->data[2][i] = tail_r[i];
                    }
                } else {
                    closure_MSA_dipolar(c->data, eta->data, r, nodes, beta_mu2, sigma);
                }
            }
        } else {
            // Pole-preserving continuation predictor for anisotropic direct correlations:
            // scale short-range dipolar screening so 1 - (rho/3)*C1(0) remains strictly positive
            // and never jumps across the ferroelectric pole onto the unphysical eps < 0 branch.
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
                             : ((closureID == 2 && stage_y > 0.7) ? 0.20
                             : ((current_T < 0.3 || stage_y > 1.5) ? 0.20 : 0.35));
        double alpha = (cfg->mix_alpha > 0.0) ? cfg->mix_alpha : default_alpha;
        anderson_mixer_reset(mixer);
        anderson_mixer_set_alpha(mixer, alpha);

        int iter = 0;
        double error = 1.0;
        double stage_tol = (stage < num_stages - 1) ? 1e-4 : tolerance;
        int max_iter_stage = (stage < num_stages - 1) ? 300 : max_iter_final;

        while (iter < max_iter_stage && error > stage_tol) {
            // A. Forward Hankel Transforms c(r) -> C(k) with dipolar tail splitting
            hankel_forward(hankel, 0, c->data[0], C_k->data[0]);
            hankel_forward(hankel, 0, c->data[1], C_k->data[1]);
            for (int j = 0; j < nodes; j++) {
                c_core_2[j] = c->data[2][j] - tail_r[j];
            }
            hankel_forward(hankel, 2, c_core_2, C_k->data[2]);
            for (int i = 0; i < nodes; i++) {
                C_k->data[2][i] += tail_k[i];
            }

            // B. Solve OZ in k-space
            solve_oz_k_space(C_k->data, H_k->data, nodes, rho);

            // C. Inverse Hankel Transforms N(k) = H(k) - C(k) -> eta(r)
            for (int p = 0; p < n_projections; p++) {
                int order = (p == 2) ? 2 : 0;
                for (int j = 0; j < nodes; j++) {
                    N_k[j] = H_k->data[p][j] - C_k->data[p][j];
                }
                hankel_inverse(hankel, order, N_k, eta->data[p]);
                for (int i = 0; i < nodes; i++) {
                    h->data[p][i] = c->data[p][i] + eta->data[p][i];
                }
            }

            // D. Apply Closure Relation into c_new_mat
            if (closureID == 0) {
                closure_MSA_dipolar(c_new_mat->data, eta->data, r, nodes, beta_mu2, sigma);
            } else if (closureID == 1) {
                closure_LHNC_dipolar(c_new_mat->data, h->data, eta->data, r, nodes, beta_mu2, sigma);
            } else if (closureID == 2) {
                closure_QHNC_dipolar(c_new_mat->data, h->data, eta->data, r, nodes, beta_mu2, sigma);
            } else if (closureID == 3) {
                if (closure_RHNC_dipolar(c_new_mat->data, h->data, eta->data, r, nodes,
                                         beta_mu2, sigma, c_HS, h_HS, d_ln_g_HS, d_eta_HS, rhnc_ws) != 0) {
                    fprintf(stderr, "Error: RHNC closure evaluation failed.\n");
                    goto cleanup;
                }
            }

            // E. Compute L2 RMS residual and flatten arrays for Anderson mixer
            double err_sq = 0.0;
            size_t idx = 0;
            for (int p = 0; p < n_projections; p++) {
                for (int i = 0; i < nodes; i++) {
                    double cur = c->data[p][i];
                    double nw = c_new_mat->data[p][i];
                    double diff = nw - cur;
                    c_flat[idx] = cur;
                    c_new_flat[idx] = nw;
                    err_sq += diff * diff;
                    idx++;
                }
            }
            error = sqrt(err_sq / (double)total_dim);

            if (!isfinite(error)) {
                fprintf(stderr, "Error: Non-finite residual detected at iteration %d.\n", iter);
                goto cleanup;
            }

            if (iter % 10 == 0 || error <= stage_tol) {
                printf("Iter %4d: Error = %.5e\n", iter, error);
            }

            if (error <= stage_tol) {
                iter++;
                break;
            }

            // F. Anderson mixing / damped Picard update
            anderson_mixer_step(mixer, c_flat, c_new_flat, c_next_flat);
            idx = 0;
            for (int p = 0; p < n_projections; p++) {
                for (int i = 0; i < nodes; i++) {
                    c->data[p][i] = c_next_flat[idx++];
                }
            }

            // Enforce exact asymptotic tail outside hard core for MSA
            if (closureID == 0) {
                for (int i = 0; i < nodes; i++) {
                    if (r[i] > sigma) {
                        c->data[0][i] = 0.0;
                        c->data[1][i] = 0.0;
                        c->data[2][i] = tail_r[i];
                    }
                }
            }

            iter++;
        }

        if (num_stages > 1) {
            printf(">>> Stage %d/%d (T*=%.4f) completed in %d iterations (Error = %.3e) <<<\n",
                   stage + 1, num_stages, current_T, iter, error);
        }

        if (stage == num_stages - 1) {
            final_error = error;
            final_converged = (error <= stage_tol);
        }
    }

    if (!final_converged) {
        fprintf(stderr, "Warning: Dipolar solver did not converge within %d iterations (final error = %.4e > %.4e).\n",
                max_iter_final, final_error, tolerance);
    }

    // Final exact k-space transform from converged c(r)
    hankel_forward(hankel, 0, c->data[0], C_k->data[0]);
    hankel_forward(hankel, 0, c->data[1], C_k->data[1]);
    for (int j = 0; j < nodes; j++) {
        c_core_2[j] = c->data[2][j] - tail_r[j];
    }
    hankel_forward(hankel, 2, c_core_2, C_k->data[2]);
    for (int i = 0; i < nodes; i++) {
        C_k->data[2][i] += tail_k[i];
    }
    solve_oz_k_space(C_k->data, H_k->data, nodes, rho);

    // Ensure output directory exists
    if (ensure_directory_recursive(out_dir) != 0) {
        fprintf(stderr, "Error: Could not create output directory '%s'.\n", out_dir);
        goto cleanup;
    }

    char path_buf[512];

    // Write output_dipolar.dat
    snprintf(path_buf, sizeof(path_buf), "%s/output_dipolar.dat", out_dir);
    FILE *fp = fopen(path_buf, "w");
    if (fp) {
        fprintf(fp, "# r h000 h110 h112 c000 c110 c112\n");
        for (int i = 0; i < nodes; i++) {
            fprintf(fp, "%.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
                    r[i],
                    h->data[0][i], h->data[1][i], h->data[2][i],
                    c->data[0][i], c->data[1][i], c->data[2][i]);
        }
        fclose(fp);
        printf("Written %s\n", path_buf);
    } else {
        fprintf(stderr, "Error: Could not open %s for writing.\n", path_buf);
        goto cleanup;
    }

    // Write output_dipolar_gamma.dat when requested
    if (cfg->save_gamma) {
        snprintf(path_buf, sizeof(path_buf), "%s/output_dipolar_gamma.dat", out_dir);
        FILE *fp_gamma = fopen(path_buf, "w");
        if (fp_gamma) {
            fprintf(fp_gamma, "# r gamma000 gamma110 gamma112\n");
            for (int i = 0; i < nodes; i++) {
                fprintf(fp_gamma, "%.12e %.12e %.12e %.12e\n",
                        r[i], eta->data[0][i], eta->data[1][i], eta->data[2][i]);
            }
            fclose(fp_gamma);
            printf("Written %s\n", path_buf);
        } else {
            fprintf(stderr, "Error: Could not open %s for writing.\n", path_buf);
            goto cleanup;
        }
    }

    // Write output_dipolar_k.dat
    snprintf(path_buf, sizeof(path_buf), "%s/output_dipolar_k.dat", out_dir);
    FILE *fp_k = fopen(path_buf, "w");
    if (fp_k) {
        fprintf(fp_k, "# k H000 H110 H112 C000 C110 C112\n");
        for (int i = 0; i < nodes; i++) {
            fprintf(fp_k, "%.12e %.12e %.12e %.12e %.12e %.12e %.12e\n",
                    k[i],
                    H_k->data[0][i], H_k->data[1][i], H_k->data[2][i],
                    C_k->data[0][i], C_k->data[1][i], C_k->data[2][i]);
        }
        fclose(fp_k);
        printf("Written %s\n", path_buf);
    } else {
        fprintf(stderr, "Error: Could not open %s for writing.\n", path_buf);
        goto cleanup;
    }

    // Write output_dipolar_sk.dat
    snprintf(path_buf, sizeof(path_buf), "%s/output_dipolar_sk.dat", out_dir);
    FILE *fp_sk = fopen(path_buf, "w");
    if (fp_sk) {
        fprintf(fp_sk, "# k S000 S110 S112 S10 S11\n");
        for (int i = 0; i < nodes; i++) {
            double C110 = C_k->data[1][i];
            double C112 = C_k->data[2][i];

            double C0 = C110 + 2.0 * C112;
            double C1 = C110 - C112;

            double denom0 = 1.0 - (rho / 3.0) * C0;
            double denom1 = 1.0 - (rho / 3.0) * C1;

            double S0 = (fabs(denom0) > 1e-12) ? (1.0 / denom0) : 1e12;
            double S1 = (fabs(denom1) > 1e-12) ? (1.0 / denom1) : 1e12;

            double S000 = 1.0 + rho * H_k->data[0][i];
            double S110 = (S0 + 2.0 * S1) / 3.0;
            double S112 = (S0 - S1) / 3.0;

            fprintf(fp_sk, "%.12e  %.12e  %.12e  %.12e  %.12e  %.12e\n",
                    k[i], S000, S110, S112, S0, S1);
        }
        fclose(fp_sk);
        printf("Written %s\n", path_buf);
    } else {
        fprintf(stderr, "Error: Could not open %s for writing.\n", path_buf);
        goto cleanup;
    }

    if (cfg->save_thermo) {
        snprintf(path_buf, sizeof(path_buf), "%s/output_dipolar_thermo.dat", out_dir);
        write_dipolar_thermo_summary(path_buf, "Mode 1 DHS", r, k, nodes,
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
    free_projection_matrix(c_new_mat);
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

int solver_dipolar(int closureID, double temp, double rho, double dipole_moment,
                   int nodes, double rmax, const char *output_dir,
                   double temp_start, int ramp_steps, const char *init_sk_file) {
    DipolarSolverConfig cfg;
    memset(&cfg, 0, sizeof(cfg));
    cfg.closure_id = closureID;
    cfg.temp = temp;
    cfg.rho = rho;
    cfg.dipole_moment = dipole_moment;
    cfg.nodes = nodes;
    cfg.rmax = rmax;
    cfg.output_dir = output_dir;
    cfg.temp_start = temp_start;
    cfg.ramp_steps = ramp_steps;
    cfg.init_sk_file = init_sk_file;
    cfg.save_gamma = 1;
    cfg.hs_ref = HS_REF_PY;
    cfg.hankel_backend = HANKEL_BACKEND_MATRIX;
    return solver_dipolar_run(&cfg);
}
