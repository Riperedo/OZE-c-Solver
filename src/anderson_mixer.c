/**
 * @file anderson_mixer.c
 * @brief Reusable Walker-Ni Anderson acceleration with Tikhonov regularization and Picard fallback.
 */

#include "anderson_mixer.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

int solve_small_linear_system(int n,
                              double A[ANDERSON_MAX_DEPTH][ANDERSON_MAX_DEPTH],
                              double b[ANDERSON_MAX_DEPTH],
                              double x[ANDERSON_MAX_DEPTH]) {
    if (n <= 0 || n > ANDERSON_MAX_DEPTH) {
        return 0;
    }

    double initial_norm = 0.0;
    for (int i = 0; i < n; i++) {
        for (int j = 0; j < n; j++) {
            double v = fabs(A[i][j]);
            if (v > initial_norm) {
                initial_norm = v;
            }
        }
    }
    if (!isfinite(initial_norm) || initial_norm < 1e-30) {
        return 0;
    }

    for (int i = 0; i < n; i++) {
        int max_row = i;
        double max_val = fabs(A[i][i]);
        for (int k = i + 1; k < n; k++) {
            double v = fabs(A[k][i]);
            if (v > max_val) {
                max_val = v;
                max_row = k;
            }
        }
        if (max_val < 1e-12 * initial_norm) {
            return 0;
        }
        if (max_row != i) {
            for (int k = i; k < n; k++) {
                double tmp = A[i][k];
                A[i][k] = A[max_row][k];
                A[max_row][k] = tmp;
            }
            double tmp_b = b[i];
            b[i] = b[max_row];
            b[max_row] = tmp_b;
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
        if (fabs(A[i][i]) < 1e-12 * initial_norm) {
            return 0;
        }
        double sum = b[i];
        for (int j = i + 1; j < n; j++) {
            sum -= A[i][j] * x[j];
        }
        x[i] = sum / A[i][i];
        if (!isfinite(x[i])) {
            return 0;
        }
    }

    return 1;
}

AndersonMixer *anderson_mixer_create(int depth, size_t dim, double alpha) {
    if (dim == 0) {
        return NULL;
    }
    if (depth < 1) {
        depth = 1;
    }
    if (depth > ANDERSON_MAX_DEPTH) {
        depth = ANDERSON_MAX_DEPTH;
    }

    AndersonMixer *mixer = calloc(1, sizeof(AndersonMixer));
    if (!mixer) {
        return NULL;
    }

    mixer->depth = depth;
    mixer->dim = dim;
    mixer->hist_count = 0;
    mixer->alpha = alpha;
    mixer->max_weight = 5.0;
    mixer->reg_rel = 1e-4;

    mixer->trial = malloc(dim * sizeof(double));
    if (!mixer->trial) {
        free(mixer);
        return NULL;
    }

    for (int m = 0; m < depth; m++) {
        mixer->c_hist[m] = malloc(dim * sizeof(double));
        mixer->d_hist[m] = malloc(dim * sizeof(double));
        if (!mixer->c_hist[m] || !mixer->d_hist[m]) {
            anderson_mixer_free(mixer);
            return NULL;
        }
    }

    return mixer;
}

void anderson_mixer_reset(AndersonMixer *mixer) {
    if (mixer) {
        mixer->hist_count = 0;
    }
}

void anderson_mixer_set_alpha(AndersonMixer *mixer, double alpha) {
    if (mixer) {
        mixer->alpha = alpha;
    }
}

void anderson_mixer_free(AndersonMixer *mixer) {
    if (!mixer) {
        return;
    }
    for (int m = 0; m < ANDERSON_MAX_DEPTH; m++) {
        free(mixer->c_hist[m]);
        free(mixer->d_hist[m]);
    }
    free(mixer->trial);
    free(mixer);
}

int anderson_mixer_step(AndersonMixer *mixer,
                        const double *c_curr,
                        const double *c_new,
                        double *c_next) {
    if (!mixer || !c_curr || !c_new || !c_next) {
        return 0;
    }

    const size_t dim = mixer->dim;
    const double alpha = mixer->alpha;

    // Push (c_curr, d_curr = c_new - c_curr) into ring/shifted history
    int slot;
    if (mixer->hist_count < mixer->depth) {
        slot = mixer->hist_count;
        mixer->hist_count++;
    } else {
        double *old_c = mixer->c_hist[0];
        double *old_d = mixer->d_hist[0];
        for (int m = 0; m < mixer->depth - 1; m++) {
            mixer->c_hist[m] = mixer->c_hist[m + 1];
            mixer->d_hist[m] = mixer->d_hist[m + 1];
        }
        slot = mixer->depth - 1;
        mixer->c_hist[slot] = old_c;
        mixer->d_hist[slot] = old_d;
    }

    double *c_slot = mixer->c_hist[slot];
    double *d_slot = mixer->d_hist[slot];
    for (size_t i = 0; i < dim; i++) {
        c_slot[i] = c_curr[i];
        d_slot[i] = c_new[i] - c_curr[i];
    }

    int applied_anderson = 0;

    if (mixer->hist_count >= 2) {
        const int K = mixer->hist_count - 1;
        double Amat[ANDERSON_MAX_DEPTH][ANDERSON_MAX_DEPTH] = {{0.0}};
        double bvec[ANDERSON_MAX_DEPTH] = {0.0};
        double gamma_vec[ANDERSON_MAX_DEPTH] = {0.0};

        const double *d_last = mixer->d_hist[K];
        for (int j = 0; j < K; j++) {
            const double *d_j = mixer->d_hist[j];
            for (int k = j; k < K; k++) {
                const double *d_k = mixer->d_hist[k];
                double dot = 0.0;
                for (size_t pt = 0; pt < dim; pt++) {
                    double dd_j = d_j[pt] - d_last[pt];
                    double dd_k = d_k[pt] - d_last[pt];
                    dot += dd_j * dd_k;
                }
                Amat[j][k] = dot;
                Amat[k][j] = dot;
            }

            double dot_rhs = 0.0;
            for (size_t pt = 0; pt < dim; pt++) {
                double dd_j = d_j[pt] - d_last[pt];
                dot_rhs += dd_j * d_last[pt];
            }
            bvec[j] = -dot_rhs;
        }

        // Scale-invariant Tikhonov regularization
        double max_diag = 0.0;
        for (int j = 0; j < K; j++) {
            if (Amat[j][j] > max_diag) {
                max_diag = Amat[j][j];
            }
        }
        double lambda = (max_diag > 1e-16) ? mixer->reg_rel * max_diag : 1e-12;
        for (int j = 0; j < K; j++) {
            Amat[j][j] += lambda;
        }

        if (solve_small_linear_system(K, Amat, bvec, gamma_vec)) {
            double gamma_last = 1.0;
            for (int j = 0; j < K; j++) {
                gamma_last -= gamma_vec[j];
            }

            double max_w = fabs(gamma_last);
            for (int j = 0; j < K; j++) {
                double w = fabs(gamma_vec[j]);
                if (w > max_w) {
                    max_w = w;
                }
            }
            if (max_w > mixer->max_weight) {
                double scale = mixer->max_weight / max_w;
                for (int j = 0; j < K; j++) {
                    gamma_vec[j] *= scale;
                }
                gamma_last = 1.0;
                for (int j = 0; j < K; j++) {
                    gamma_last -= gamma_vec[j];
                }
            }

            // Compute candidate iterate once into mixer->trial and validate bounds
            int valid = 1;
            const double *c_last = mixer->c_hist[K];
            for (size_t pt = 0; pt < dim; pt++) {
                double val = gamma_last * (c_last[pt] + alpha * d_last[pt]);
                for (int j = 0; j < K; j++) {
                    val += gamma_vec[j] * (mixer->c_hist[j][pt] + alpha * mixer->d_hist[j][pt]);
                }
                if (!isfinite(val) || fabs(val) > 1e6) {
                    valid = 0;
                    break;
                }
                mixer->trial[pt] = val;
            }

            if (valid) {
                memcpy(c_next, mixer->trial, dim * sizeof(double));
                applied_anderson = 1;
            } else {
                mixer->hist_count = 0;
            }
        }
    }

    if (!applied_anderson) {
        for (size_t i = 0; i < dim; i++) {
            c_next[i] = c_curr[i] + alpha * (c_new[i] - c_curr[i]);
        }
    }

    return applied_anderson;
}
