/**
 * @file hankel_transforms.c
 * @brief Accurate spherical Bessel functions and unified Hankel transform engine (BLAS + DST)
 *        supporting arbitrary even orders l in {0, 2, 4, 6, 8, 10, 12}.
 */

#include "hankel_transforms.h"
#include "math_aux.h"
#include <gsl/gsl_cblas.h>
#include <gsl/gsl_errno.h>
#include <gsl/gsl_sf_bessel.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

double spherical_bessel_j0(double x) {
    if (fabs(x) < 0.05) {
        double x2 = x * x;
        return 1.0 - x2 * (1.0 / 6.0 - x2 * (1.0 / 120.0 - x2 * (1.0 / 5040.0 - x2 / 362880.0)));
    }
    return sin(x) / x;
}

double spherical_bessel_j2(double x) {
    if (fabs(x) < 0.1) {
        double x2 = x * x;
        return x2 * (1.0 / 15.0 - x2 * (1.0 / 210.0 - x2 * (1.0 / 7560.0 - x2 * (1.0 / 498960.0 - x2 / 51891840.0))));
    }
    double x2 = x * x;
    double x3 = x2 * x;
    return (3.0 / x3 - 1.0 / x) * sin(x) - (3.0 / x2) * cos(x);
}

double spherical_bessel_j4(double x) {
    if (fabs(x) < 0.25) {
        double x2 = x * x;
        double x4 = x2 * x2;
        return x4 * (1.0 / 945.0
                     - x2 * (1.0 / 20790.0
                     - x2 * (1.0 / 1081080.0
                     - x2 * (1.0 / 97297200.0
                     - x2 / 13232419200.0))));
    }
    double x2 = x * x;
    double x3 = x2 * x;
    double x4 = x2 * x2;
    double x5 = x4 * x;
    return (105.0 / x5 - 45.0 / x3 + 1.0 / x) * sin(x) + (10.0 / x2 - 105.0 / x4) * cos(x);
}

double spherical_bessel_jl(int l, double x) {
    if (l < 0) {
        return 0.0;
    }
    if (l == 0) {
        return spherical_bessel_j0(x);
    }
    if (l == 2) {
        return spherical_bessel_j2(x);
    }
    if (l == 4) {
        return spherical_bessel_j4(x);
    }

    double ax = fabs(x);
    double sign = ((l & 1) && (x < 0.0)) ? -1.0 : 1.0;

    if (ax < 1.0e-2) {
        /* Exact small-argument Taylor series: x^l / (2l+1)!! * (1 - x^2/(2(2l+3)) + ...) */
        double dbl_fact = 1.0;
        for (int m = 1; m <= l; m++) {
            dbl_fact *= (double)(2 * m + 1);
        }
        double x2 = ax * ax;
        double c1 = 1.0 / (2.0 * (double)(2 * l + 3));
        double c2 = c1 / (4.0 * (double)(2 * l + 5));
        double c3 = c2 / (6.0 * (double)(2 * l + 7));
        double poly = 1.0 - x2 * (c1 - x2 * (c2 - x2 * c3));
        return sign * (pow(ax, (double)l) / dbl_fact) * poly;
    }

    gsl_sf_result res;
    int status = gsl_sf_bessel_jl_e(l, ax, &res);
    if (status == GSL_EUNDRFLW) {
        return 0.0;
    }
    return sign * res.val;
}

double analytical_dipolar_tail_k(double k_val, double beta_mu2, double sigma) {
    double x = k_val * sigma;
    double j1_over_x;
    if (fabs(x) < 0.05) {
        double x2 = x * x;
        j1_over_x = (1.0 / 3.0) - (x2 / 30.0) + (x2 * x2 / 840.0) - (x2 * x2 * x2 / 45360.0);
    } else {
        j1_over_x = (sin(x) - x * cos(x)) / (x * x * x);
    }
    return -4.0 * M_PI * beta_mu2 * j1_over_x;
}

/**
 * @brief Exact O(N log N) l=0 transform via Type-I DST when N is a power of 2.
 */
static void hankel_l0_dst(HankelContext *ctx, const double *in, double *out, int is_forward) {
    const int n = ctx->nodes;
    double *buf = ctx->work;
    const double *grid_in = is_forward ? ctx->r : ctx->k;
    const double *grid_out = is_forward ? ctx->k : ctx->r;
    const double prefactor = is_forward ? (4.0 * M_PI * ctx->dr) : (ctx->dk / (2.0 * M_PI * M_PI));

    buf[0] = 0.0;
    for (int j = 0; j < n - 1; j++) {
        buf[j + 1] = grid_in[j] * in[j];
    }

    sinft_dp(buf, n);

    for (int i = 0; i < n - 1; i++) {
        out[i] = (prefactor / grid_out[i]) * buf[i + 1];
    }
    /* At i = n - 1, k[n-1]*r[j] = pi*(j+1) so sin(...) == 0 identically. */
    out[n - 1] = 0.0;
}

/**
 * @brief Fries-Patey integral operator L_2[f](x) = 3 * int_x^inf (f(s) / s) ds - f(x).
 */
static void apply_L2_operator(const double *f, const double *x, double dx, int n, double *out) {
    double acc = 0.0;
    out[n - 1] = -f[n - 1];
    double prev_g = f[n - 1] / x[n - 1];
    for (int i = n - 2; i >= 0; i--) {
        double curr_g = f[i] / x[i];
        acc += 0.5 * dx * (curr_g + prev_g);
        out[i] = 3.0 * acc - f[i];
        prev_g = curr_g;
    }
}

/**
 * @brief Fries-Patey integral operator L_4[f](x) = 7 * x^2 * int_x^inf (f(s) / s^3) ds - f(x).
 */
static void apply_L4_operator(const double *f, const double *x, double dx, int n, double *out) {
    double acc = 0.0;
    out[n - 1] = -f[n - 1];
    double xn = x[n - 1];
    double prev_g = f[n - 1] / (xn * xn * xn);
    for (int i = n - 2; i >= 0; i--) {
        double xi = x[i];
        double curr_g = f[i] / (xi * xi * xi);
        acc += 0.5 * dx * (curr_g + prev_g);
        out[i] = 7.0 * xi * xi * acc - f[i];
        prev_g = curr_g;
    }
}

HankelContext *hankel_context_create(int nodes, double rmax, int max_order, HankelBackend backend) {
    if (nodes <= 1 || rmax <= 0.0 || max_order < 0 || max_order > HANKEL_MAX_ORDER || (max_order % 2) != 0) {
        return NULL;
    }

    if (backend == HANKEL_BACKEND_FAST) {
        if (!is_power_of_two(nodes)) {
            fprintf(stderr, "Error: Fast O(N log N) Hankel backend requires power-of-2 nodes (got %d).\n", nodes);
            return NULL;
        }
        if (max_order > 4) {
            fprintf(stderr, "Error: Fast O(N log N) Hankel backend supports max_order <= 4 (got %d); use MATRIX backend.\n",
                    max_order);
            return NULL;
        }
    }

    HankelContext *ctx = calloc(1, sizeof(HankelContext));
    if (!ctx) {
        return NULL;
    }

    ctx->nodes = nodes;
    ctx->max_order = max_order;
    ctx->num_even_orders = max_order / 2 + 1;
    ctx->backend = backend;
    ctx->use_dst_l0 = is_power_of_two(nodes) ? 1 : 0;
    ctx->rmax = rmax;
    ctx->dr = rmax / (double)nodes;
    ctx->dk = M_PI / rmax;

    size_t n = (size_t)nodes;
    ctx->r = malloc(n * sizeof(double));
    ctx->k = malloc(n * sizeof(double));
    ctx->w_fwd = malloc(n * sizeof(double));
    ctx->w_inv = malloc(n * sizeof(double));
    ctx->work = malloc(n * sizeof(double));
    ctx->work2 = malloc(n * sizeof(double));
    ctx->J_even = calloc((size_t)ctx->num_even_orders, sizeof(double *));

    if (!ctx->r || !ctx->k || !ctx->w_fwd || !ctx->w_inv || !ctx->work || !ctx->work2 || !ctx->J_even) {
        hankel_context_free(ctx);
        return NULL;
    }

    const double fwd_const = 4.0 * M_PI * ctx->dr;
    const double inv_const = ctx->dk / (2.0 * M_PI * M_PI);
    for (int i = 0; i < nodes; i++) {
        ctx->r[i] = (double)(i + 1) * ctx->dr;
        ctx->k[i] = (double)(i + 1) * ctx->dk;
        ctx->w_fwd[i] = fwd_const * ctx->r[i] * ctx->r[i];
        ctx->w_inv[i] = inv_const * ctx->k[i] * ctx->k[i];
    }

    if (backend == HANKEL_BACKEND_MATRIX) {
        size_t mat_elems = n * n;
        for (int slot = 0; slot < ctx->num_even_orders; slot++) {
            if (slot == 0 && ctx->use_dst_l0) {
                continue;
            }
            ctx->J_even[slot] = malloc(mat_elems * sizeof(double));
            if (!ctx->J_even[slot]) {
                hankel_context_free(ctx);
                return NULL;
            }
        }

        /* Disable GSL abort handler around parallel Bessel evaluation (we handle underflow gracefully) */
        gsl_error_handler_t *old_handler = gsl_set_error_handler_off();

        /* Exploit exact symmetry k[i]*r[j] = (i+1)*(j+1)*pi/N = k[j]*r[i]:
         * compute only upper triangle (j >= i) and mirror to lower triangle. */
        #ifdef _OPENMP
        #pragma omp parallel for schedule(dynamic, 16)
        #endif
        for (int i = 0; i < nodes; i++) {
            double ki = ctx->k[i];
            size_t row_i = (size_t)i * n;
            for (int j = i; j < nodes; j++) {
                double kr = ki * ctx->r[j];
                size_t idx_ij = row_i + (size_t)j;
                size_t idx_ji = (size_t)j * n + (size_t)i;

                for (int slot = 0; slot < ctx->num_even_orders; slot++) {
                    if (ctx->J_even[slot]) {
                        double val = spherical_bessel_jl(2 * slot, kr);
                        ctx->J_even[slot][idx_ij] = val;
                        ctx->J_even[slot][idx_ji] = val;
                    }
                }
            }
        }

        gsl_set_error_handler(old_handler);
    }

    return ctx;
}

void hankel_context_free(HankelContext *ctx) {
    if (!ctx) {
        return;
    }
    free(ctx->r);
    free(ctx->k);
    free(ctx->w_fwd);
    free(ctx->w_inv);
    if (ctx->J_even) {
        for (int slot = 0; slot < ctx->num_even_orders; slot++) {
            free(ctx->J_even[slot]);
        }
        free(ctx->J_even);
    }
    free(ctx->work);
    free(ctx->work2);
    free(ctx);
}

static int hankel_apply(HankelContext *ctx, int order, const double *in, double *out, int is_forward) {
    if (!ctx || !in || !out) {
        return -1;
    }
    if (order < 0 || (order % 2) != 0 || order > ctx->max_order) {
        return -1;
    }

    const int n = ctx->nodes;

    if (order == 0 && ctx->use_dst_l0) {
        hankel_l0_dst(ctx, in, out, is_forward);
        return 0;
    }

    if (ctx->backend == HANKEL_BACKEND_FAST) {
        const double *grid_in = is_forward ? ctx->r : ctx->k;
        double dx = is_forward ? ctx->dr : ctx->dk;

        if (order == 2) {
            apply_L2_operator(in, grid_in, dx, n, ctx->work2);
            hankel_l0_dst(ctx, ctx->work2, out, is_forward);
            for (int i = 0; i < n; i++) {
                out[i] = -out[i];
            }
            return 0;
        }
        if (order == 4) {
            apply_L4_operator(in, grid_in, dx, n, ctx->work);
            apply_L2_operator(ctx->work, grid_in, dx, n, ctx->work2);
            hankel_l0_dst(ctx, ctx->work2, out, is_forward);
            return 0;
        }
        return -1;
    }

    /* MATRIX backend via symmetric kernel + BLAS cblas_dgemv */
    int slot = order / 2;
    const double *J = ctx->J_even[slot];
    if (!J) {
        return -1;
    }

    const double *w = is_forward ? ctx->w_fwd : ctx->w_inv;
    double sign = ((slot & 1) != 0) ? -1.0 : 1.0;

    for (int j = 0; j < n; j++) {
        ctx->work[j] = w[j] * in[j];
    }

    cblas_dgemv(CblasRowMajor, CblasNoTrans, n, n, sign, J, n, ctx->work, 1, 0.0, out, 1);
    return 0;
}

int hankel_forward(HankelContext *ctx, int order, const double *f_in, double *F_out) {
    return hankel_apply(ctx, order, f_in, F_out, 1);
}

int hankel_inverse(HankelContext *ctx, int order, const double *F_in, double *f_out) {
    return hankel_apply(ctx, order, F_in, f_out, 0);
}
