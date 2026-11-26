#ifndef HANKEL_TRANSFORMS_H
#define HANKEL_TRANSFORMS_H

#include <stddef.h>

/** Maximum supported spherical Hankel order l (even orders 0, 2, ..., HANKEL_MAX_ORDER). */
#define HANKEL_MAX_ORDER 12

/**
 * @brief Backend selection for spherical Hankel transforms (even orders l <= HANKEL_MAX_ORDER).
 */
typedef enum {
    HANKEL_BACKEND_MATRIX = 0, /**< Exact discrete symmetric kernel + BLAS dgemv (DST for l=0 when N=2^p). */
    HANKEL_BACKEND_FAST   = 1  /**< O(N log N) Fries-Patey recursion + double-precision DST (l <= 4, O(N) RAM). */
} HankelBackend;

/**
 * @brief Precomputed spherical Hankel transform context for even orders l in {0, 2, ..., max_order}.
 */
typedef struct {
    int nodes;              /**< Number of radial / k-space grid points N. */
    int max_order;          /**< Highest even spherical Bessel order allocated (0, 2, ..., HANKEL_MAX_ORDER). */
    int num_even_orders;    /**< Number of even-order slots = max_order / 2 + 1. */
    HankelBackend backend;  /**< Active transform backend. */
    int use_dst_l0;         /**< 1 if l=0 uses exact O(N log N) DST (when N is a power of 2). */
    double rmax;            /**< Real-space domain cutoff r_max. */
    double dr;              /**< Real-space grid spacing dr = r_max / N. */
    double dk;              /**< Fourier-space grid spacing dk = pi / r_max. */
    double *r;              /**< Real-space grid r[i] = (i + 1) * dr. */
    double *k;              /**< Fourier-space grid k[i] = (i + 1) * dk. */
    double *w_fwd;          /**< 1D forward weights: 4 * pi * dr * r[j]^2. */
    double *w_inv;          /**< 1D inverse weights: (dk / (2 * pi^2)) * k[j]^2. */
    double **J_even;        /**< Array [num_even_orders] of symmetric N x N kernels j_{2m}(k_i r_j) (MATRIX backend). */
    double *work;           /**< Reusable 1D scratch buffer of length N. */
    double *work2;          /**< Second reusable 1D scratch buffer of length N (for FAST backend). */
} HankelContext;

/**
 * @brief Accurate spherical Bessel function j_0(x) = sin(x) / x with Taylor series for |x| < 0.05.
 */
double spherical_bessel_j0(double x);

/**
 * @brief Accurate spherical Bessel function j_2(x) with Taylor series for |x| < 0.10.
 */
double spherical_bessel_j2(double x);

/**
 * @brief Accurate spherical Bessel function j_4(x) with Taylor series for |x| < 0.25.
 */
double spherical_bessel_j4(double x);

/**
 * @brief General accurate spherical Bessel function j_l(x) for any l >= 0 (underflow-safe).
 */
double spherical_bessel_jl(int l, double x);

/**
 * @brief Exact analytical l=2 Hankel transform of the dipolar tail beta*mu^2 / r^3 for r > sigma:
 *        C_tail^{112}(k) = -4 * pi * beta * mu^2 * j_1(k * sigma) / (k * sigma).
 */
double analytical_dipolar_tail_k(double k_val, double beta_mu2, double sigma);

/**
 * @brief Creates and precomputes a HankelContext for radial/k transforms.
 *
 * @param nodes     Number of grid nodes N (> 0).
 * @param rmax      Radial cutoff r_max (> 0).
 * @param max_order Highest even spherical order needed (0, 2, 4, 6, 8, 10, or 12).
 * @param backend   Transform backend (HANKEL_BACKEND_MATRIX or HANKEL_BACKEND_FAST; FAST supports l <= 4).
 * @return Allocated HankelContext, or NULL on invalid arguments or allocation failure.
 */
HankelContext *hankel_context_create(int nodes, double rmax, int max_order, HankelBackend backend);

/**
 * @brief Releases all memory owned by a HankelContext.
 */
void hankel_context_free(HankelContext *ctx);

/**
 * @brief Forward spherical Hankel transform of even order l in {0, 2, ..., max_order}:
 *        F_l(k) = i^l * 4 * pi * int_0^{r_max} r^2 f(r) j_l(k r) dr
 *        (sign = (-1)^(l/2): +1 for l=0,4,8,12; -1 for l=2,6,10).
 *
 * Note: f_in and F_out may safely alias.
 *
 * @return 0 on success, -1 on unsupported order or invalid arguments.
 */
int hankel_forward(HankelContext *ctx, int order, const double *f_in, double *F_out);

/**
 * @brief Inverse spherical Hankel transform of even order l in {0, 2, ..., max_order}:
 *        f_l(r) = (-i)^l / (2 * pi^2) * int_0^{k_max} k^2 F(k) j_l(k r) dk
 *        (sign = (-1)^(l/2): +1 for l=0,4,8,12; -1 for l=2,6,10).
 *
 * Note: F_in and f_out may safely alias.
 *
 * @return 0 on success, -1 on unsupported order or invalid arguments.
 */
int hankel_inverse(HankelContext *ctx, int order, const double *F_in, double *f_out);

#endif /* HANKEL_TRANSFORMS_H */
