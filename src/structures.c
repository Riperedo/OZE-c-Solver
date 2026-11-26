/**
 * @file structures.c
 * @brief Reentrant isotropic Ornstein-Zernike equation solver (PY, HNC, RY) with Ng acceleration.
 */

#include "structures.h"
#include "math_aux.h"
#include <gsl/gsl_errno.h>
#include <gsl/gsl_interp.h>
#include <gsl/gsl_spline.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Legacy global warm-start path kept only for backward-compatible wrapper functions */
static char g_legacy_init_gamma_filepath[512] = "";

void set_init_gamma_file(const char *filename) {
    if (filename != NULL && filename[0] != '\0') {
        snprintf(g_legacy_init_gamma_filepath, sizeof(g_legacy_init_gamma_filepath), "%s", filename);
    } else {
        g_legacy_init_gamma_filepath[0] = '\0';
    }
}

const char *get_init_gamma_file(void) {
    if (g_legacy_init_gamma_filepath[0] != '\0') {
        return g_legacy_init_gamma_filepath;
    }
    return NULL;
}

/**
 * @brief Internal state for Rogers-Young alpha search (replaces non-reentrant static variables).
 */
typedef struct {
    double dif[2];
    int step_count;
} RYState;

OZIsotropicWorkspace *oz_workspace_create(int nrows, int ncols, double rmax) {
    if (!is_power_of_two(nrows) || ncols <= 0 || rmax <= 0.0) {
        return NULL;
    }

    OZIsotropicWorkspace *ws = calloc(1, sizeof(OZIsotropicWorkspace));
    if (!ws) {
        return NULL;
    }

    ws->nrows = nrows;
    ws->ncols = ncols;
    ws->rmax = rmax;
    ws->dr = rmax / (double)nrows;
    ws->x[0] = 1.0;
    ws->x[1] = 0.0;
    ws->max_ng_iter = 5000;

    size_t nr = (size_t)nrows;
    size_t nrc = nr * (size_t)ncols;

    ws->r = malloc(nr * sizeof(double));
    ws->q = malloc(nr * sizeof(double));
    ws->U = calloc(nrc, sizeof(double));
    ws->Up = calloc(nrc, sizeof(double));
    ws->sigmaVec = calloc((size_t)ncols, sizeof(double));
    ws->ong_Ck = malloc(nrc * sizeof(double));
    ws->ong_S = malloc(nrc * sizeof(double));
    ws->fft_scratch = malloc(nr * sizeof(double));

    if (!ws->r || !ws->q || !ws->U || !ws->Up || !ws->sigmaVec ||
        !ws->ong_Ck || !ws->ong_S || !ws->fft_scratch) {
        oz_workspace_free(ws);
        return NULL;
    }

    double dq = M_PI / rmax;
    for (int i = 0; i < nrows; i++) {
        ws->r[i] = (double)i * ws->dr;
        ws->q[i] = (double)i * dq;
    }

    return ws;
}

void oz_workspace_free(OZIsotropicWorkspace *ws) {
    if (!ws) {
        return;
    }
    free(ws->r);
    free(ws->q);
    free(ws->U);
    free(ws->Up);
    free(ws->sigmaVec);
    free(ws->ong_Ck);
    free(ws->ong_S);
    free(ws->fft_scratch);
    free(ws);
}

int load_init_gamma(const char *filename, const double *r_grid,
                    double *gammaInput, int nrows_val, int ncols_val) {
    if (!filename || filename[0] == '\0' || !r_grid || !gammaInput || nrows_val <= 0 || ncols_val <= 0) {
        return -1;
    }

    FILE *f = fopen(filename, "r");
    if (!f) {
        fprintf(stderr, "[Warm-Start] Error: Could not open init-gamma file '%s' for reading.\n", filename);
        return -1;
    }

    int capacity = 4096;
    double *r_file = malloc((size_t)capacity * sizeof(double));
    double *g_file = malloc((size_t)capacity * sizeof(double));
    if (!r_file || !g_file) {
        free(r_file);
        free(g_file);
        fclose(f);
        return -1;
    }

    char line[512];
    int count = 0;
    while (fgets(line, sizeof(line), f)) {
        const char *ptr = line;
        while (*ptr == ' ' || *ptr == '\t') {
            ptr++;
        }
        if (*ptr == '#' || *ptr == '\0' || *ptr == '\n' || *ptr == '\r') {
            continue;
        }
        double rv, gv;
        if (sscanf(ptr, "%lf %lf", &rv, &gv) == 2) {
            if (count >= capacity) {
                int new_cap = capacity * 2;
                double *nr = realloc(r_file, (size_t)new_cap * sizeof(double));
                if (!nr) {
                    free(r_file);
                    free(g_file);
                    fclose(f);
                    return -1;
                }
                r_file = nr;
                double *ng = realloc(g_file, (size_t)new_cap * sizeof(double));
                if (!ng) {
                    free(r_file);
                    free(g_file);
                    fclose(f);
                    return -1;
                }
                g_file = ng;
                capacity = new_cap;
            }
            if (count > 0 && rv <= r_file[count - 1]) {
                continue;
            }
            r_file[count] = rv;
            g_file[count] = gv;
            count++;
        }
    }
    fclose(f);

    if (count < 2) {
        fprintf(stderr, "[Warm-Start] Error: Init-gamma file '%s' has fewer than 2 valid points (count=%d).\n",
                filename, count);
        free(r_file);
        free(g_file);
        return -1;
    }

    gsl_interp_accel *acc = gsl_interp_accel_alloc();
    const gsl_interp_type *interp_type = (count >= 4) ? gsl_interp_cspline : gsl_interp_linear;
    gsl_spline *spline = gsl_spline_alloc(interp_type, (size_t)count);
    if (!acc || !spline) {
        if (spline) gsl_spline_free(spline);
        if (acc) gsl_interp_accel_free(acc);
        free(r_file);
        free(g_file);
        return -1;
    }

    gsl_spline_init(spline, r_file, g_file, (size_t)count);

    double min_r = r_file[0];
    double max_r = r_file[count - 1];

    for (int i = 0; i < nrows_val; i++) {
        double ri = r_grid[i];
        double g_interp;
        if (ri < min_r) {
            g_interp = g_file[0];
        } else if (ri > max_r) {
            g_interp = 0.0;
        } else {
            g_interp = gsl_spline_eval(spline, ri, acc);
        }

        for (int k = 0; k < ncols_val; k++) {
            gammaInput[(size_t)i * ncols_val + k] = g_interp;
        }
    }

    gsl_spline_free(spline);
    gsl_interp_accel_free(acc);
    free(r_file);
    free(g_file);
    return 0;
}

int oz_init_system(OZIsotropicWorkspace *ws, double fv, double xnu,
                   species species1, species species2, int potentialID) {
    if (!ws || fv <= 0.0) {
        return -1;
    }

    ws->rho = (6.0 / M_PI) * fv;

    printf("\n------------------------------\n");
    printf("VOLUME FRACTION = %lf\n\n", fv);

    double sigma1 = species1.diameter;
    double sigma2 = species2.diameter;

    ws->sigmaVec[0] = sigma1;
    ws->sigmaVec[1] = 0.5 * (sigma1 + sigma2);
    ws->sigmaVec[2] = sigma2;

    return oz_compute_potential(ws, species1, species2, potentialID, xnu);
}

int oz_compute_potential(OZIsotropicWorkspace *ws, species species1, species species2,
                         int potentialID, double xnu) {
    if (!ws || species1.temperature <= 0.0 || species2.temperature <= 0.0) {
        return -1;
    }

    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const double *r = ws->r;
    const double *sigmaVec = ws->sigmaVec;
    double *U = ws->U;
    double *Up = ws->Up;

    double E[3], E2[3], z[3], z2[3];

    E[0] = 1.0 / species1.temperature;
    E[2] = 1.0 / species2.temperature;
    E[1] = sqrt(E[0] * E[2]);

    switch (potentialID) {
        case 1: // INVERSE POWER LAW: U = (1/T*) * (sigma / r)^lambda
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < 0.5 * sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        U[idx] = E[k] * pow(sigmaVec[k] / r[i], z[k]);
                        Up[idx] = U[idx] * z[k];
                    }
                }
            }

            printf("POTENTIAL:   INVERSE POWER LAW\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("POWER:       %.3lf\n", z[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 2: { // TRUNCATED LENNARD-JONES (WCA repulsive)
            const double rlamb = 6.0;
            const double cut_factor = pow(2.0, 1.0 / rlamb);

            for (int k = 0; k < ncols; k++) {
                double r_cut = sigmaVec[k] * cut_factor;
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < 0.5 * sigmaVec[k] || r[i] > r_cut) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double arg1 = pow(sigmaVec[k] / r[i], rlamb);
                        double arg2 = arg1 * arg1;
                        U[idx] = 4.0 * E[k] * (arg2 - arg1 + 0.25);
                        Up[idx] = 4.0 * E[k] * rlamb * (2.0 * arg2 - arg1);
                    }
                }
            }

            printf("POTENTIAL:   TRUNCATED LENNARD-JONES 6-12\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;
        }

        case 3: // TRUNCATED LENNARD-JONES (minimum at r = sigma)
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < 0.5 * sigmaVec[k] || r[i] > sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double arg1 = pow(sigmaVec[k] / r[i], xnu);
                        double arg2 = arg1 * arg1;
                        U[idx] = E[k] * (arg2 - 2.0 * arg1 + 1.0);
                        Up[idx] = E[k] * 2.0 * xnu * (arg2 - arg1);
                    }
                }
            }

            printf("POTENTIAL:   TRUNCATED LENNARD-JONES %.1lf-%.1lf\n\n", xnu, 2.0 * xnu);
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 4: // DOUBLE YUKAWA (Attractive + Repulsive)
            E[0] = species1.temperature2 / species1.temperature; // Attractive strength
            E[2] = species2.temperature2 / species2.temperature;
            E[1] = sqrt(E[0] * E[2]);

            E2[0] = 1.0 / species1.temperature; // Repulsive strength
            E2[2] = 1.0 / species2.temperature;
            E2[1] = sqrt(E2[0] * E2[2]);

            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            z2[0] = species1.lambda2;
            z2[2] = species2.lambda2;
            z2[1] = sqrt(z2[0] * z2[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double ua = -E[k] * exp(-z[k] * (r[i] - sigmaVec[k])) / (r[i] / sigmaVec[k]);
                        double ur = E2[k] * exp(-z2[k] * (r[i] - sigmaVec[k])) / (r[i] / sigmaVec[k]);
                        U[idx] = ua + ur;
                        Up[idx] = (1.0 + z[k] * r[i]) * ua + (1.0 + z2[k] * r[i]) * ur;
                    }
                }
            }

            printf("POTENTIAL: DOUBLE YUKAWA (ATTRACTIVE + REPULSIVE)\n\n");
            printf("TEMPERATURE (atr, rep): %1.9e   %1.9e\n", 1.0 / E[0], 1.0 / E2[0]);
            printf("RATIO (atr/rep):        %.3lf\n", E[0] / E2[0]);
            printf("z (atr, rep):           %.3lf   %.3lf\n", z[0], z2[0]);
            printf("DIAMETER:               %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 5: // ATTRACTIVE YUKAWA
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        U[idx] = -E[k] * exp(-z[k] * (r[i] - sigmaVec[k])) / (r[i] / sigmaVec[k]);
                        Up[idx] = (1.0 + z[k] * r[i]) * U[idx];
                    }
                }
            }

            printf("POTENTIAL:   ATTRACTIVE YUKAWA\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("LAMBDA:      %.3lf\n", z[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 6: // REPULSIVE YUKAWA
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        U[idx] = E[k] * exp(-z[k] * (r[i] - sigmaVec[k])) / (r[i] / sigmaVec[k]);
                        Up[idx] = (1.0 + z[k] * r[i]) * U[idx];
                    }
                }
            }

            printf("POTENTIAL:   REPULSIVE YUKAWA\n\n");
            printf("TEMPERATURE: %1.9e\n", 1.0 / E[0]);
            printf("LAMBDA:      %1.9e\n", z[0]);
            printf("DIAMETER:    %1.9e\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 7: // HARD SPHERE
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    U[idx] = 0.0;
                    Up[idx] = 0.0;
                }
            }

            printf("POTENTIAL: HARD SPHERE\n\n");
            printf("------------------------------\n");
            break;

        case 8: // SQUARE SHOULDER (Step Potential)
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            E2[0] = species1.temperature2;
            E2[2] = species2.temperature2;
            E2[1] = sqrt(E2[0] * E2[2]);

            for (int k = 0; k < ncols; k++) {
                ws->shoulder_width[k] = E2[k];
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k] || r[i] > E2[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        U[idx] = E[k] * z[k];
                        Up[idx] = 0.0;
                    }
                }
            }

            printf("POTENTIAL:   SQUARE SHOULDER\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("HEIGHT:      %.3lf\n", z[0]);
            printf("WIDTH:       %.3lf\n", E2[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 9: // DOWN-HILL FUNCTION
            E2[0] = species1.temperature2;
            E2[2] = species2.temperature2;
            E2[1] = sqrt(E2[0] * E2[2]);

            if (E2[0] <= sigmaVec[0] || E2[2] <= sigmaVec[2]) {
                fprintf(stderr, "Error: Potential 9 requires width (--temp2) > sigma.\n");
                return -1;
            }
            z[0] = species1.lambda / (E2[0] - sigmaVec[0]);
            z[2] = species2.lambda / (E2[2] - sigmaVec[2]);
            z[1] = sqrt(z[0] * z[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k] || r[i] > E2[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        U[idx] = E[k] * (-z[k] * (r[i] - E2[k]));
                        Up[idx] = E[k] * z[k] * r[i];
                    }
                }
            }

            printf("POTENTIAL:   DOWN-HILL FUNCTION\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("HEIGHT:      %.3lf\n", species1.lambda);
            printf("WIDTH:       %.3lf\n", E2[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 10: // GAUSSIAN CORE MODEL
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    double rs = r[i] / sigmaVec[k];
                    double rs2 = rs * rs;
                    U[idx] = E[k] * exp(-rs2);
                    Up[idx] = 2.0 * rs2 * U[idx];
                }
            }

            printf("POTENTIAL:   GAUSSIAN CORE MODEL\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 11: { // LINEAR RAMP
            const double lamb = 1.56;
            for (int k = 0; k < ncols; k++) {
                double s = sigmaVec[k];
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < s || r[i] > lamb * s) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double rs = r[i] / s;
                        U[idx] = E[k] * (lamb - rs) / (lamb - 1.0);
                        Up[idx] = E[k] * rs / (lamb - 1.0);
                    }
                }
            }

            printf("POTENTIAL:   LINEAR RAMP\n\n");
            printf("TEMPERATURE: %1.9e\n", 1.0 / E[0]);
            printf("DIAMETER:    %1.9e\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;
        }

        case 12: // SOFT CORE POWER POTENTIAL: U = E * (1 - r / sigma)^n for r < sigma
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] >= sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double factor = 1.0 - r[i] / sigmaVec[k];
                        U[idx] = E[k] * pow(factor, z[k]);
                        Up[idx] = (z[k] > 0.0)
                                ? (z[k] * E[k] / sigmaVec[k]) * r[i] * pow(factor, z[k] - 1.0)
                                : 0.0;
                    }
                }
            }

            printf("POTENTIAL:   SOFT CORE STEP (n=%.3lf)\n\n", z[0]);
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        case 13: { // HERTZIAN POTENTIAL (n = 2.5): U = E * (1 - r / sigma)^2.5 for r < sigma
            const double n_exp = 2.5;
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k]) {
                        double factor = 1.0 - (r[i] / sigmaVec[k]);
                        U[idx] = E[k] * pow(factor, n_exp);
                        Up[idx] = (n_exp * E[k] / sigmaVec[k]) * r[i] * pow(factor, n_exp - 1.0);
                    } else {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    }
                }
            }

            printf("POTENTIAL:   HERTZIAN POTENTIAL (n=2.5)\n\n");
            printf("TEMPERATURE: %.6lf (epsilon/kT = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;
        }

        case 16: // HARD-CORE + SOFT SHOULDER: U = 0.5 * E * (1 - tanh(alpha * (r - lambda))) for r >= sigma
            z[0] = species1.lambda;
            z[2] = species2.lambda;
            z[1] = sqrt(z[0] * z[2]);

            z2[0] = species1.lambda2;
            z2[2] = species2.lambda2;
            z2[1] = sqrt(z2[0] * z2[2]);

            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaVec[k]) {
                        U[idx] = 0.0;
                        Up[idx] = 0.0;
                    } else {
                        double arg = z2[k] * (r[i] - z[k]);
                        double t_arg = tanh(arg);
                        U[idx] = 0.5 * E[k] * (1.0 - t_arg);
                        Up[idx] = 0.5 * E[k] * z2[k] * r[i] * (1.0 - t_arg * t_arg);
                    }
                }
            }

            printf("POTENTIAL:   SOFT SHOULDER POTENTIAL\n\n");
            printf("TEMPERATURE: %.6lf (beta = %.6lf)\n", 1.0 / E[0], E[0]);
            printf("LAMBDA:      %.3lf\n", z[0]);
            printf("ALPHA:       %.3lf\n", z2[0]);
            printf("DIAMETER:    %.3lf\n", sigmaVec[0]);
            printf("------------------------------\n");
            break;

        default:
            fprintf(stderr, "Error: Unsupported isotropic potential ID: %d\n", potentialID);
            return -1;
    }

    return 0;
}

/**
 * @brief Returns true if the potential has a discontinuous hard core at r = sigma.
 */
static bool potential_has_hard_core(int potentialID) {
    switch (potentialID) {
        case 4:
        case 5:
        case 6:
        case 7:
        case 8:
        case 9:
        case 11:
        case 16:
            return true;
        default:
            return false;
    }
}

void oz_apply_closure(const OZIsotropicWorkspace *ws,
                      const double *gamma, int potentialID, int closureID,
                      double *cFuncMatrix, double T, double alpha) {
    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const double *r = ws->r;
    const double *U = ws->U;
    double sigmaAux[3];

    for (int k = 0; k < ncols; k++) {
        if (potentialID == 1 || potentialID == 2 || potentialID == 3) {
            sigmaAux[k] = 0.5 * ws->sigmaVec[k];
        } else if (potentialID == 10 || potentialID == 12 || potentialID == 13) {
            sigmaAux[k] = 0.0; // Pure soft-core potentials defined down to r = 0
        } else {
            sigmaAux[k] = ws->sigmaVec[k]; // Hard-core exclusion for r < sigma
        }
    }

    size_t total = (size_t)nrows * (size_t)ncols;
    for (size_t idx = 0; idx < total; idx++) {
        cFuncMatrix[idx] = gamma[idx] + 1.0;
    }

    switch (closureID) {
        case 1: // Percus-Yevick: c(r) = (exp(-beta*u(r)) - 1) * (1 + gamma(r))
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaAux[k]) {
                        cFuncMatrix[idx] = -cFuncMatrix[idx];
                    } else {
                        double arg = U[idx] * T;
                        if (arg > 70.0) {
                            cFuncMatrix[idx] = -cFuncMatrix[idx];
                        } else {
                            if (arg < -70.0) {
                                arg = -70.0;
                            }
                            cFuncMatrix[idx] = (exp(-arg) - 1.0) * cFuncMatrix[idx];
                        }
                    }
                }
            }
            return;

        case 2: // Hypernetted-Chain: c(r) = exp(-beta*u(r) + gamma(r)) - 1 - gamma(r)
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaAux[k]) {
                        cFuncMatrix[idx] = -cFuncMatrix[idx];
                    } else {
                        double arg = U[idx] * T - gamma[idx];
                        if (arg > 70.0) {
                            cFuncMatrix[idx] = -cFuncMatrix[idx];
                        } else {
                            if (arg < -70.0) {
                                arg = -70.0;
                            }
                            cFuncMatrix[idx] = exp(-arg) - cFuncMatrix[idx];
                        }
                    }
                }
            }
            return;

        case 3: // Rogers-Young: c(r) = exp(-beta*u) * (1 + (exp(gamma * F) - 1) / F) - 1 - gamma
            for (int k = 0; k < ncols; k++) {
                for (int i = 0; i < nrows; i++) {
                    size_t idx = (size_t)i * ncols + k;
                    if (r[i] < sigmaAux[k]) {
                        cFuncMatrix[idx] = -cFuncMatrix[idx];
                    } else {
                        double uT = U[idx] * T;
                        if (uT > 70.0) {
                            cFuncMatrix[idx] = -cFuncMatrix[idx];
                        } else {
                            if (uT < -70.0) {
                                uT = -70.0;
                            }
                            double F = 1.0 - exp(-alpha * r[i]);
                            double g_val = gamma[idx];
                            double arg;
                            if (fabs(F) < 1e-12) {
                                // Smooth L'Hopital limit as r -> 0 or alpha -> 0 (reduces to PY)
                                arg = g_val;
                            } else {
                                double gF = g_val * F;
                                if (gF > 70.0) gF = 70.0;
                                if (gF < -70.0) gF = -70.0;
                                arg = (exp(gF) - 1.0) / F;
                            }
                            cFuncMatrix[idx] = exp(-uT) * (1.0 + arg) - cFuncMatrix[idx];
                        }
                    }
                }
            }
            return;

        default:
            return;
    }
}

/**
 * @brief Single Ornstein-Zernike Picard operator step: gammaInput -> gammaOutput (zero allocations).
 */
static int oz_picard_operator(OZIsotropicWorkspace *ws,
                              const double *gammaInput, double *gammaOutput,
                              int potentialID, int closureID,
                              double *cFuncMatrix, double T, double Tfin, double alpha) {
    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const double rho = ws->rho;
    const double x0 = ws->x[0];
    const double x1 = ws->x[1];
    double *Ck = ws->ong_Ck;
    double *S = ws->ong_S;

    oz_apply_closure(ws, gammaInput, potentialID, closureID, cFuncMatrix, T, alpha);

    if (fftm_radial_3d(cFuncMatrix, nrows, ncols, ws->rmax, 1, ws->fft_scratch) != 0) {
        return -1;
    }

    size_t total = (size_t)nrows * (size_t)ncols;
    memcpy(Ck, cFuncMatrix, total * sizeof(double));

    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double c0 = Ck[row + 0];
        double c1 = Ck[row + 1];
        double c2 = Ck[row + 2];

        double delta = (1.0 - rho * x0 * c0) * (1.0 - rho * x1 * c2)
                     - (rho * rho) * x0 * x1 * (c1 * c1);
        if (fabs(delta) < 1e-15) {
            delta = (delta >= 0.0) ? 1e-15 : -1e-15;
        }

        gammaOutput[row + 0] = ((1.0 - rho * x1 * c2) * c0 + rho * x1 * c1 * c1) / delta - c0;
        gammaOutput[row + 1] = c1 / delta - c1;
        gammaOutput[row + 2] = ((1.0 - rho * x0 * c0) * c2 + rho * x0 * c1 * c1) / delta - c2;
    }

    if (fftm_radial_3d(gammaOutput, nrows, ncols, ws->rmax, -1, ws->fft_scratch) != 0) {
        return -1;
    }

    oz_apply_closure(ws, gammaOutput, potentialID, closureID, cFuncMatrix, T, alpha);

    if (Tfin < 1.0) {
        return 0;
    }

    double sqmax = 0.0;
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double c0 = Ck[row + 0];
        double c1 = Ck[row + 1];
        double c2 = Ck[row + 2];

        double delta = (1.0 - rho * x0 * c0) * (1.0 - rho * x1 * c2)
                     - (rho * rho) * x0 * x1 * (c1 * c1);
        if (fabs(delta) < 1e-15) {
            delta = (delta >= 0.0) ? 1e-15 : -1e-15;
        }

        double h0 = ((1.0 - rho * x1 * c2) * c0 + rho * x1 * c1 * c1) / delta;
        double h1 = c1 / delta;
        double h2 = ((1.0 - rho * x0 * c0) * c2 + rho * x0 * c1 * c1) / delta;

        S[row + 0] = x0 + rho * x0 * x0 * h0;
        S[row + 1] = rho * x0 * x1 * h1;
        S[row + 2] = x1 + rho * x1 * x1 * h2;

        if (S[row + 0] > sqmax) {
            sqmax = S[row + 0];
        }
    }

    printf(" sqmax = %.12lf \r", sqmax);
    fflush(stdout);
    return 0;
}

/**
 * @brief Ng acceleration solver with bounded iterations, NaN detection, and safe pivoting.
 */
static int oz_ng_solve(OZIsotropicWorkspace *ws, int kj,
                       const double *gammaInput, double *gammaOutput,
                       int potentialID, int closureID, double *cFuncMatrix,
                       double T, double TFlag, double alpha, double tol,
                       int nrho, int *printFlag) {
    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const size_t nrc = (size_t)nrows * (size_t)ncols;

    double *f = malloc(nrc * sizeof(double));
    double *g1 = malloc(nrc * sizeof(double));
    double *g2 = malloc(nrc * sizeof(double));
    double *g3 = malloc(nrc * sizeof(double));
    double *d1 = malloc(nrc * sizeof(double));
    double *d2 = malloc(nrc * sizeof(double));
    double *d3 = malloc(nrc * sizeof(double));
    double *d01 = malloc(nrc * sizeof(double));
    double *d02 = malloc(nrc * sizeof(double));

    double d01d01[3], d01d02[3], d02d02[3], d3d01[3], d3d02[3];
    double const1[3], const2[3];

    if (!f || !g1 || !g2 || !g3 || !d1 || !d2 || !d3 || !d01 || !d02) {
        fprintf(stderr, "Error: Memory allocation failed in oz_ng_solve.\n");
        free(f); free(g1); free(g2); free(g3);
        free(d1); free(d2); free(d3); free(d01); free(d02);
        return -1;
    }

    memcpy(f, gammaInput, nrc * sizeof(double));

    int status = 0;
    if (oz_picard_operator(ws, f, g1, potentialID, closureID, cFuncMatrix, T, TFlag, alpha) != 0 ||
        oz_picard_operator(ws, g1, g2, potentialID, closureID, cFuncMatrix, T, TFlag, alpha) != 0 ||
        oz_picard_operator(ws, g2, g3, potentialID, closureID, cFuncMatrix, T, TFlag, alpha) != 0) {
        status = -1;
        goto cleanup;
    }

    for (size_t idx = 0; idx < nrc; idx++) {
        d1[idx] = g1[idx] - f[idx];
        d2[idx] = g2[idx] - g1[idx];
    }

    const double V = 1.0e-50;
    int iter = 0;
    int converged = (kj < 2) ? 1 : 0;

    while (kj >= 2 && iter < ws->max_ng_iter) {
        iter++;

        for (size_t idx = 0; idx < nrc; idx++) {
            d3[idx] = g3[idx] - g2[idx];
            d01[idx] = d3[idx] - d2[idx];
            d02[idx] = d3[idx] - d1[idx];
        }

        inner_product_trap(nrows, ncols, ws->dr, d01, d01, d01d01);
        inner_product_trap(nrows, ncols, ws->dr, d01, d02, d01d02);
        inner_product_trap(nrows, ncols, ws->dr, d3, d01, d3d01);
        inner_product_trap(nrows, ncols, ws->dr, d02, d02, d02d02);
        inner_product_trap(nrows, ncols, ws->dr, d3, d02, d3d02);

        int ng_applied = 1;
        for (int k = 0; k < ncols; k++) {
            if (d01d01[k] <= V || fabs(d01d02[k]) <= V) {
                ng_applied = 0;
                break;
            }
            double denom = d02d02[k] - (d01d02[k] * d01d02[k]) / d01d01[k];
            if (!isfinite(denom) || denom <= V) {
                ng_applied = 0;
                break;
            }

            const2[k] = (d3d02[k] - d01d02[k] * d3d01[k] / d01d01[k]) / denom;
            const1[k] = (d3d02[k] - d02d02[k] * const2[k]) / d01d02[k];
            if (!isfinite(const1[k]) || !isfinite(const2[k])) {
                ng_applied = 0;
                break;
            }

            for (int i = 0; i < nrows; i++) {
                size_t idx = (size_t)i * ncols + k;
                f[idx] = (1.0 - const1[k] - const2[k]) * g3[idx]
                       + const1[k] * g2[idx]
                       + const2[k] * g1[idx];
            }
        }

        if (ng_applied) {
            if (oz_picard_operator(ws, f, g3, potentialID, closureID, cFuncMatrix, T, TFlag, alpha) != 0) {
                status = -1;
                goto cleanup;
            }
            for (size_t idx = 0; idx < nrc; idx++) {
                d3[idx] = g3[idx] - f[idx];
            }
        }

        double eta_err = norm_l2_trap(nrows, ncols, ws->dr, d3);
        if (!isfinite(eta_err)) {
            fprintf(stderr, "\nError: Non-finite residual in Ng solver at step %d/%d (iter %d).\n",
                    kj, nrho, iter);
            status = -1;
            goto cleanup;
        }

        if (eta_err <= tol) {
            converged = 1;
            break;
        }

        memcpy(g1, g2, nrc * sizeof(double));
        memcpy(d1, d2, nrc * sizeof(double));
        memcpy(g2, g3, nrc * sizeof(double));
        memcpy(d2, d3, nrc * sizeof(double));

        if (oz_picard_operator(ws, g2, g3, potentialID, closureID, cFuncMatrix, T, TFlag, alpha) != 0) {
            status = -1;
            goto cleanup;
        }
    }

    if (!converged) {
        fprintf(stderr, "\nWarning: Ng solver reached max iterations (%d) at step %d/%d.\n",
                ws->max_ng_iter, kj, nrho);
        status = -1;
    }

    memcpy(gammaOutput, g3, nrc * sizeof(double));

    if ((*printFlag) == 0) {
        printf("%03d/%03d", kj, nrho);
        fflush(stdout);
        printf("\b\b\b\b\b\b\b");
    }
    if (kj >= nrho) {
        *printFlag = 1;
    }

cleanup:
    free(f);
    free(g1);
    free(g2);
    free(g3);
    free(d1);
    free(d2);
    free(d3);
    free(d01);
    free(d02);
    return status;
}

int oz_compute_thermo(const OZIsotropicWorkspace *ws, int potentialID,
                      const double *gamma, const double *cFuncMatrix,
                      double *pv1, double *chic, double *ener) {
    if (!ws || !gamma || !cFuncMatrix || !pv1 || !chic || !ener) {
        return -1;
    }

    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const double dr = ws->dr;
    const double rho = ws->rho;
    const double x0 = ws->x[0];
    const double x1 = ws->x[1];
    const double *r = ws->r;
    const double *U = ws->U;
    const double *Up = ws->Up;

    double *r1 = calloc((size_t)nrows, sizeof(double));
    double *gMatrix = calloc((size_t)nrows * (size_t)ncols, sizeof(double));
    if (!r1 || !gMatrix) {
        free(r1);
        free(gMatrix);
        return -1;
    }

    // 1. Inverse isothermal compressibility: beta * (dP/drho)_c = 1 - 4*pi*rho * int r^2 c(r) dr
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double c_avg = x0 * x0 * cFuncMatrix[row + 0]
                     + 2.0 * x0 * x1 * cFuncMatrix[row + 1]
                     + x1 * x1 * cFuncMatrix[row + 2];
        r1[i] = c_avg * r[i] * r[i];
    }
    double int_c = integrate_trap_1d(nrows, r1, dr);
    *chic = 1.0 - 4.0 * M_PI * rho * int_c;

    // Pair distribution g(r) = gamma(r) + c(r) + 1
    for (int k = 0; k < ncols; k++) {
        for (int i = 0; i < nrows; i++) {
            gMatrix[(size_t)i + (size_t)k * nrows] = gamma[(size_t)i * ncols + k]
                                                   + cFuncMatrix[(size_t)i * ncols + k] + 1.0;
        }
    }

    // 2. Virial pressure: beta * P = rho * [1 + (2*pi/3)*rho * (contact_term + int r^2 g(r) Up(r) dr)]
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double ru1 = x0 * x0 * gMatrix[i + 0 * (size_t)nrows] * Up[row + 0];
        double ru2 = 2.0 * x0 * x1 * gMatrix[i + 1 * (size_t)nrows] * Up[row + 1];
        double ru3 = x1 * x1 * gMatrix[i + 2 * (size_t)nrows] * Up[row + 2];
        r1[i] = (ru1 + ru2 + ru3) * r[i] * r[i];
    }
    double virial_tail = integrate_trap_1d(nrows, r1, dr);

    // Add exact hard-core contact contribution for discontinuous hard-core potentials
    double virial_contact = 0.0;
    if (potential_has_hard_core(potentialID)) {
        double weights[3] = { x0 * x0, 2.0 * x0 * x1, x1 * x1 };
        for (int k = 0; k < ncols; k++) {
            if (weights[k] == 0.0) {
                continue;
            }
            double s = ws->sigmaVec[k];
            int i0 = 0;
            while (i0 < nrows && r[i0] < s) {
                i0++;
            }
            double g_contact = 0.0;
            if (i0 < nrows - 1) {
                // Linear extrapolation back to exact contact r = sigma+
                double g0 = gMatrix[(size_t)i0 + (size_t)k * nrows];
                double g1 = gMatrix[(size_t)(i0 + 1) + (size_t)k * nrows];
                double slope = (g1 - g0) / dr;
                g_contact = g0 + slope * (s - r[i0]);
            } else if (i0 < nrows) {
                g_contact = gMatrix[(size_t)i0 + (size_t)k * nrows];
            }
            if (g_contact < 0.0) {
                g_contact = 0.0;
            }
            virial_contact += weights[k] * (s * s * s) * g_contact;

            // Add outer step discontinuity term for Square Shoulder (Potential 8):
            // (2*pi/3) * rho * lambda_s^3 * [g(lambda_s+) - g(lambda_s-)]
            if (potentialID == 8 && ws->shoulder_width[k] > s) {
                double lam = ws->shoulder_width[k];
                int j0 = 0;
                while (j0 < nrows && r[j0] <= lam) {
                    j0++;
                }
                if (j0 >= 2 && j0 < nrows - 1) {
                    double gm1 = gMatrix[(size_t)(j0 - 1) + (size_t)k * nrows];
                    double gm2 = gMatrix[(size_t)(j0 - 2) + (size_t)k * nrows];
                    double g_minus = gm1 + ((gm1 - gm2) / dr) * (lam - r[j0 - 1]);

                    double gp0 = gMatrix[(size_t)j0 + (size_t)k * nrows];
                    double gp1 = gMatrix[(size_t)(j0 + 1) + (size_t)k * nrows];
                    double g_plus = gp0 + ((gp1 - gp0) / dr) * (lam - r[j0]);

                    virial_contact += weights[k] * (lam * lam * lam) * (g_plus - g_minus);
                }
            }
        }
    }

    *pv1 = rho * (1.0 + (2.0 * M_PI / 3.0) * rho * (virial_contact + virial_tail));

    // 3. Excess internal energy per particle
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double u_avg = x0 * x0 * gMatrix[i + 0 * (size_t)nrows] * U[row + 0]
                     + 2.0 * x0 * x1 * gMatrix[i + 1 * (size_t)nrows] * U[row + 1]
                     + x1 * x1 * gMatrix[i + 2 * (size_t)nrows] * U[row + 2];
        r1[i] = u_avg * r[i] * r[i];
    }
    *ener = 2.0 * M_PI * rho * integrate_trap_1d(nrows, r1, dr);

    free(r1);
    free(gMatrix);
    return 0;
}

/**
 * @brief Updates Rogers-Young mixing parameter alpha using reentrant RYState.
 */
static void oz_ry_update(RYState *state, double pv1, double pv2, double chic,
                         double ddrho, double *alpha, double *dalpha, int *IRY) {
    *IRY = 0;
    double chiv = (pv2 - pv1) / (2.0 * ddrho);
    double curr_diff = chic - chiv;

    if (state->step_count == 0) {
        state->dif[0] = curr_diff;
        state->step_count = 1;

        // Choose search direction: if chic > chiv (too PY-like), increase alpha toward HNC;
        // if chic < chiv (too HNC-like), decrease alpha toward PY.
        if (curr_diff > 0.0 && *dalpha < 0.0) {
            *dalpha = -(*dalpha);
        } else if (curr_diff < 0.0 && *dalpha > 0.0) {
            *dalpha = -(*dalpha);
        }

        *alpha += *dalpha;
        if (*alpha < 1e-4) {
            *alpha = 1e-4;
        }
        *IRY = 1;
        printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA -> %.12g\n",
               chic, chiv, curr_diff, *alpha);
        return;
    }

    state->dif[1] = curr_diff;
    double prod = state->dif[0] * state->dif[1];

    if (prod <= 0.0) {
        double alpha_prev = *alpha - *dalpha;
        double denom = state->dif[1] - state->dif[0];
        if (fabs(denom) > 1e-15) {
            *alpha = alpha_prev - state->dif[0] * (*dalpha) / denom;
        }
        if (*alpha < 1e-4) {
            *alpha = 1e-4;
        }
        *IRY = 0;
        printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA* = %.12g (converged)\n",
               chic, chiv, curr_diff, *alpha);
        return;
    }

    if (fabs(curr_diff) < 1e-4) {
        *IRY = 0;
        printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA* = %.12g (converged)\n",
               chic, chiv, curr_diff, *alpha);
        return;
    }

    double prev_diff = state->dif[0];
    state->dif[0] = state->dif[1];

    // Adaptively accelerate bracket step when moving monotonically toward the root
    if (fabs(curr_diff) < fabs(prev_diff)) {
        *dalpha *= 1.25;
        if (*dalpha > 0.5) *dalpha = 0.5;
        if (*dalpha < -0.1) *dalpha = -0.1;
    } else if (fabs(curr_diff) > fabs(prev_diff) * 1.05) {
        *dalpha *= -0.5;
    }

    while (*alpha + *dalpha < 1e-4) {
        *dalpha *= 0.5;
        if (fabs(*dalpha) < 1e-6) {
            *alpha = 1e-4;
            *IRY = 0;
            printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA* = %.12g (PY limit)\n",
                   chic, chiv, curr_diff, *alpha);
            return;
        }
    }
    if (*alpha + *dalpha > 50.0) {
        *alpha = 50.0;
        *IRY = 0;
        printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA* = %.12g (HNC limit)\n",
               chic, chiv, curr_diff, *alpha);
        return;
    }
    *alpha += *dalpha;
    *IRY = 1;
    printf("   CHIC = %.12g   CHIV = %.12g   DIFF = %.12g   ALPHA -> %.12g\n",
           chic, chiv, curr_diff, *alpha);
}

/**
 * @brief Computes final real-space (Gr, Gamma) and O(N log N) Fourier-space (Sk, FT_Cr) outputs.
 */
static int oz_build_outputs(OZIsotropicWorkspace *ws,
                            const double *gamma, const double *cFuncMatrix,
                            double *Sk, double *Gr, double *Gamma, double *FT_Cr) {
    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const double rho = ws->rho;
    const double x0 = ws->x[0];
    const double x1 = ws->x[1];
    const size_t nrc = (size_t)nrows * (size_t)ncols;

    double *Ck = malloc(nrc * sizeof(double));
    double *r2c = malloc((size_t)nrows * sizeof(double));
    if (!Ck || !r2c) {
        free(Ck);
        free(r2c);
        return -1;
    }

    // 1. Real-space outputs g(r) and gamma(r)
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        if (Gr) {
            Gr[(size_t)i * 2 + 0] = ws->r[i];
            Gr[(size_t)i * 2 + 1] = gamma[row + 0] + cFuncMatrix[row + 0] + 1.0;
        }
        if (Gamma) {
            Gamma[(size_t)i * 2 + 0] = ws->r[i];
            Gamma[(size_t)i * 2 + 1] = gamma[row + 0];
        }
    }

    // 2. O(N log N) double-precision spherical Fourier transform of c(r) -> C(q)
    memcpy(Ck, cFuncMatrix, nrc * sizeof(double));
    if (fftm_radial_3d(Ck, nrows, ncols, ws->rmax, 1, ws->fft_scratch) != 0) {
        free(Ck);
        free(r2c);
        return -1;
    }

    // Compute exact k -> 0 limit: C(0) = 4*pi * int_0^{rmax} r^2 c(r) dr
    for (int k = 0; k < ncols; k++) {
        for (int i = 0; i < nrows; i++) {
            double ri = ws->r[i];
            r2c[i] = ri * ri * cFuncMatrix[(size_t)i * ncols + k];
        }
        Ck[k] = 4.0 * M_PI * integrate_trap_1d(nrows, r2c, ws->dr);
    }

    // 3. Populate S(k) and FT_Cr on Fourier grid q[i] (with q[0] = 1e-5 for plotting compatibility)
    for (int i = 0; i < nrows; i++) {
        size_t row = (size_t)i * ncols;
        double c0 = Ck[row + 0];
        double c1 = Ck[row + 1];
        double c2 = Ck[row + 2];

        double delta = (1.0 - rho * x0 * c0) * (1.0 - rho * x1 * c2)
                     - (rho * rho) * x0 * x1 * (c1 * c1);
        if (fabs(delta) < 1e-15) {
            delta = (delta >= 0.0) ? 1e-15 : -1e-15;
        }

        double h0 = ((1.0 - rho * x1 * c2) * c0 + rho * x1 * c1 * c1) / delta;
        double s00 = x0 + rho * x0 * x0 * h0;
        double k_val = (i == 0) ? 1.0e-5 : ws->q[i];

        if (Sk) {
            Sk[(size_t)i * 2 + 0] = k_val;
            Sk[(size_t)i * 2 + 1] = s00 / x0;
        }
        if (FT_Cr) {
            FT_Cr[(size_t)i * 2 + 0] = k_val;
            FT_Cr[(size_t)i * 2 + 1] = c0;
        }
    }

    free(Ck);
    free(r2c);
    return 0;
}

int oz_solve_isotropic(OZIsotropicWorkspace *ws,
                       double *Sk, double *Gr, double *Gamma, double *FT_Cr,
                       int potentialID, int closureID,
                       double alpha, double tol, int nrho,
                       OZThermoSummary *thermo_out) {
    if (!ws || nrho < 1 || tol <= 0.0) {
        return -1;
    }

    const int nrows = ws->nrows;
    const int ncols = ws->ncols;
    const size_t nrc = (size_t)nrows * (size_t)ncols;

    double *cFuncMatrix = calloc(nrc, sizeof(double));
    double *gammaInput1 = calloc(nrc, sizeof(double));
    double *gammaInput2 = calloc(nrc, sizeof(double));
    double *gammaOutput = calloc(nrc, sizeof(double));

    if (!cFuncMatrix || !gammaInput1 || !gammaInput2 || !gammaOutput) {
        fprintf(stderr, "Error: Memory allocation failed in oz_solve_isotropic.\n");
        free(cFuncMatrix);
        free(gammaInput1);
        free(gammaInput2);
        free(gammaOutput);
        return -1;
    }

    int status = 0;
    int printFlag = 0;
    double TFlag = 0.0;
    double rhoa = ws->rho;
    int kj = 1;
    double T = 1.0;

    const char *init_file = ws->init_gamma_file ? ws->init_gamma_file : get_init_gamma_file();
    int warm_started = 0;

    if (init_file != NULL && init_file[0] != '\0') {
        if (load_init_gamma(init_file, ws->r, gammaInput1, nrows, ncols) == 0) {
            printf("\n[Warm-Start] Successfully loaded initial gamma from '%s'.\n", init_file);
            printf("[Warm-Start] Skipping %d-step density continuation ramp -> jumping directly to rho = %.6f.\n\n",
                   nrho, rhoa);
            warm_started = 1;
            kj = nrho;
            ws->rho = rhoa;
            T = 1.0;
        } else {
            fprintf(stderr, "[Warm-Start] Failed to load '%s'. Falling back to cold-start density ramp.\n",
                    init_file);
        }
    }

    if (!warm_started) {
        double dT = 1.0 / (double)nrho;
        double drho = rhoa / (double)nrho;

        kj = 1;
        ws->rho = (double)kj * drho;
        T = dT * (double)kj;

        if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                        cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
            status = -1;
            goto cleanup;
        }

        if (nrho >= 2) {
            memcpy(gammaInput1, gammaOutput, nrc * sizeof(double));
            kj = 2;
            ws->rho = (double)kj * drho;
            T = dT * (double)kj;
            if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                            cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                status = -1;
                goto cleanup;
            }
        }

        if (nrho >= 3) {
            extrapolate_gamma_linear(nrows, ncols, gammaInput1, gammaOutput, ws->rho, drho);
            while (kj < nrho) {
                memcpy(gammaInput2, gammaOutput, nrc * sizeof(double));
                kj++;
                ws->rho = (double)kj * drho;
                T = dT * (double)kj;

                if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                                cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                    status = -1;
                    goto cleanup;
                }

                if (kj < nrho) {
                    extrapolate_gamma_linear(nrows, ncols, gammaInput2, gammaOutput, ws->rho, drho);
                    memcpy(gammaInput1, gammaInput2, nrc * sizeof(double));
                }
            }
        }
    } else {
        // Warm-start: solve directly at target density rhoa
        ws->rho = rhoa;
        T = 1.0;
        if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                        cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
            status = -1;
            goto cleanup;
        }
    }

    switch (closureID) {
        case 1:
            printf("\n==============\n");
            printf("  PY Output:\n");
            printf("==============\n\n");
            break;

        case 2:
            printf("\n==============\n");
            printf("  HNC Output:\n");
            printf("==============\n\n");
            break;

        case 3: {
            printf("\n===================================\n");
            printf("  COMPUTING ROGERS-YOUNG ALPHA:\n");
            printf("===================================\n\n");

            double ddrho = rhoa / 100.0;
            double dalpha = -alpha / 50.0;
            RYState ry_state = {{0.0, 0.0}, 0};
            int IRY = 1;
            int ry_iter = 0;
            const int max_ry_iter = 200;

            memcpy(gammaInput1, gammaOutput, nrc * sizeof(double));

            do {
                if (++ry_iter > max_ry_iter) {
                    fprintf(stderr, "Warning: Rogers-Young alpha search reached max iterations (%d).\n",
                            max_ry_iter);
                    break;
                }

                T = 1.0;
                ws->rho = rhoa;
                if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                                cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                    status = -1;
                    goto cleanup;
                }
                memcpy(gammaInput1, gammaOutput, nrc * sizeof(double));

                double pv0, chic0, ener0, pv1, chic1, ener1, pv2, chic2, ener2;
                oz_compute_thermo(ws, potentialID, gammaOutput, cFuncMatrix, &pv0, &chic0, &ener0);

                ws->rho = rhoa - ddrho;
                if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                                cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                    status = -1;
                    goto cleanup;
                }
                oz_compute_thermo(ws, potentialID, gammaOutput, cFuncMatrix, &pv1, &chic1, &ener1);

                ws->rho = rhoa + ddrho;
                if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                                cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                    status = -1;
                    goto cleanup;
                }
                oz_compute_thermo(ws, potentialID, gammaOutput, cFuncMatrix, &pv2, &chic2, &ener2);

                ws->rho = rhoa;
                oz_ry_update(&ry_state, pv1, pv2, chic0, ddrho, &alpha, &dalpha, &IRY);
            } while (IRY == 1);

            // Final solve with converged alpha
            T = 1.0;
            TFlag = 1.0;
            ws->rho = rhoa;
            if (oz_ng_solve(ws, kj, gammaInput1, gammaOutput, potentialID, closureID,
                            cFuncMatrix, T, TFlag, alpha, tol, nrho, &printFlag) != 0) {
                status = -1;
                goto cleanup;
            }

            printf("\n==============\n");
            printf("  RY Output:\n");
            printf("==============\n\n");
            break;
        }

        default:
            fprintf(stderr, "Error: Unsupported isotropic closure ID: %d\n", closureID);
            status = -1;
            goto cleanup;
    }

    if (oz_build_outputs(ws, gammaOutput, cFuncMatrix, Sk, Gr, Gamma, FT_Cr) != 0) {
        status = -1;
        goto cleanup;
    }

    if (thermo_out != NULL) {
        double pv = 0.0, chic = 0.0, ener = 0.0;
        ws->rho = rhoa;
        oz_compute_thermo(ws, potentialID, gammaOutput, cFuncMatrix, &pv, &chic, &ener);

        // HNC closed-form excess chemical potential: 2*pi*rho * int r^2 [h(r)*gamma(r) - 2*c(r)] dr
        double *mu_buf = calloc((size_t)nrows, sizeof(double));
        double beta_mu_hnc = 0.0;
        if (mu_buf) {
            for (int i = 0; i < nrows; i++) {
                size_t row = (size_t)i * ncols;
                double c0 = cFuncMatrix[row + 0];
                double gam0 = gammaOutput[row + 0];
                double h0 = gam0 + c0;
                double ri = ws->r[i];
                mu_buf[i] = ri * ri * (h0 * gam0 - 2.0 * c0);
            }
            beta_mu_hnc = 2.0 * M_PI * rhoa * integrate_trap_1d(nrows, mu_buf, ws->dr);
            free(mu_buf);
        }

        double g_contact = 0.0;
        if (potential_has_hard_core(potentialID)) {
            double s = ws->sigmaVec[0];
            int i0 = 0;
            while (i0 < nrows && ws->r[i0] < s) {
                i0++;
            }
            if (i0 < nrows - 1) {
                double g0 = gammaOutput[(size_t)i0 * ncols] + cFuncMatrix[(size_t)i0 * ncols] + 1.0;
                double g1 = gammaOutput[(size_t)(i0 + 1) * ncols] + cFuncMatrix[(size_t)(i0 + 1) * ncols] + 1.0;
                g_contact = g0 + ((g1 - g0) / ws->dr) * (s - ws->r[i0]);
            }
        }

        thermo_out->rho = rhoa;
        thermo_out->eta = (M_PI / 6.0) * rhoa;
        thermo_out->Z_virial = (rhoa > 0.0) ? (pv / rhoa) : 1.0;
        thermo_out->inv_chi_c = chic;
        thermo_out->S0 = (fabs(chic) > 1e-15) ? (1.0 / chic) : 0.0;
        thermo_out->beta_u_ex = ener;
        thermo_out->beta_mu_ex_hnc = beta_mu_hnc;
        thermo_out->ry_alpha = (closureID == 3) ? alpha : 0.0;
        thermo_out->g_contact = g_contact;
    }

cleanup:
    free(cFuncMatrix);
    free(gammaInput1);
    free(gammaInput2);
    free(gammaOutput);
    return status;
}
