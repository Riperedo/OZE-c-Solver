#ifndef OZE_MATH_AUX_H
#define OZE_MATH_AUX_H

#include <stdbool.h>
#include <stddef.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/**
 * @brief Returns true if n is a positive power of two (n >= 2 and (n & (n - 1)) == 0).
 */
bool is_power_of_two(int n);

/**
 * @brief Recursively creates a directory path (equivalent to `mkdir -p`).
 *
 * @param path Directory path to create.
 * @return 0 on success (or if directory already exists), -1 on failure.
 */
int ensure_directory_recursive(const char *path);

/**
 * @brief Computes trapezoidal inner product for each column of two nrows x ncols row-major matrices.
 */
void inner_product_trap(int nrows, int ncols, double dr,
                        const double *matrix1, const double *matrix2, double *prod);

/**
 * @brief Computes the global L2 trapezoidal norm across all columns of an nrows x ncols matrix.
 */
double norm_l2_trap(int nrows, int ncols, double dr, const double *f);

/**
 * @brief Linearly extrapolates gamma along density step drho:
 *        gamma_out <- gamma_in + (gamma_in - gamma_out).
 */
void extrapolate_gamma_linear(int nrows, int ncols,
                              double *gamma_out, const double *gamma_in,
                              double rho_curr, double drho);

/**
 * @brief Computes 1D trapezoidal integral of vector f of length n with spacing dr.
 */
double integrate_trap_1d(int n, const double *f, double dr);

/**
 * @brief Performs 3D radial spherical Fourier sine transform on an nrows x ncols matrix column-by-column.
 *
 * @param data_matrix Row-major nrows x ncols matrix (modified in place).
 * @param nrows       Number of radial nodes (must be a power of 2).
 * @param ncols       Number of columns.
 * @param rmax        Maximum radial domain r_max.
 * @param is_direct   1 for forward transform r -> k, -1 (or != 1) for inverse k -> r.
 * @param scratch     Caller-provided scratch vector of length nrows (may be NULL to allocate internally).
 * @return 0 on success, -1 on invalid arguments or allocation failure.
 */
int fftm_radial_3d(double *data_matrix, int nrows, int ncols,
                   double rmax, int is_direct, double *scratch);

/**
 * @brief Performs 3D radial spherical Fourier sine transform on a 1D vector of length n.
 *
 * @param data      Input/output vector of length n (must be a power of 2).
 * @param n         Number of grid points (power of 2).
 * @param rmax      Maximum radial domain r_max.
 * @param is_direct 1 for forward transform r -> k, -1 (or != 1) for inverse k -> r.
 * @return 0 on success, -1 if n is not a power of 2.
 */
int fft_radial_3d(double *data, int n, double rmax, int is_direct);

/**
 * @brief Double-precision fast sine transform (DST-I) of length n (power of 2).
 *
 * Replaces y[0..n-1] (with y[0] = 0) by sum_{j=1}^{n-1} y[j] * sin(pi * j * k / n).
 *
 * @return 0 on success, -1 if n is not a valid power of 2 (n >= 2).
 */
int sinft_dp(double *y, int n);

/**
 * @brief Double-precision real FFT (Numerical Recipes algorithm in full IEEE 754 double).
 */
void realft_dp(double *data, int n, int isign);

/**
 * @brief Double-precision radix-2 Cooley-Tukey FFT in full IEEE 754 double precision.
 */
void four1_dp(double *data, int nn, int isign);

#endif /* OZE_MATH_AUX_H */
