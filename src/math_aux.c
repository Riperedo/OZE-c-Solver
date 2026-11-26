/**
 * @file math_aux.c
 * @brief Double-precision FFT/DST routines, trapezoidal quadrature, and filesystem helpers.
 */

#include "math_aux.h"
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>

bool is_power_of_two(int n) {
    return (n >= 2) && ((n & (n - 1)) == 0);
}

int ensure_directory_recursive(const char *path) {
    if (!path || path[0] == '\0') {
        return -1;
    }

    size_t len = strlen(path);
    char *tmp = malloc(len + 1);
    if (!tmp) {
        return -1;
    }
    memcpy(tmp, path, len + 1);

    // Strip trailing slashes (except root "/")
    while (len > 1 && tmp[len - 1] == '/') {
        tmp[--len] = '\0';
    }

    for (char *p = tmp + 1; *p != '\0'; p++) {
        if (*p == '/') {
            *p = '\0';
            if (mkdir(tmp, 0755) != 0 && errno != EEXIST) {
                free(tmp);
                return -1;
            }
            *p = '/';
        }
    }

    if (mkdir(tmp, 0755) != 0 && errno != EEXIST) {
        free(tmp);
        return -1;
    }

    struct stat st;
    if (stat(tmp, &st) != 0 || !S_ISDIR(st.st_mode)) {
        free(tmp);
        return -1;
    }

    free(tmp);
    return 0;
}

void inner_product_trap(int nrows, int ncols, double dr,
                        const double *matrix1, const double *matrix2, double *prod) {
    for (int k = 0; k < ncols; k++) {
        double sum = 0.0;
        for (int i = 1; i < nrows - 1; i++) {
            sum += matrix1[(size_t)i * ncols + k] * matrix2[(size_t)i * ncols + k];
        }
        double endpoints = 0.5 * (matrix1[k] * matrix2[k] +
                                  matrix1[(size_t)(nrows - 1) * ncols + k] *
                                  matrix2[(size_t)(nrows - 1) * ncols + k]);
        prod[k] = (sum + endpoints) * dr;
    }
}

double norm_l2_trap(int nrows, int ncols, double dr, const double *f) {
    double total = 0.0;
    for (int k = 0; k < ncols; k++) {
        double sum = 0.0;
        for (int i = 1; i < nrows - 1; i++) {
            double v = f[(size_t)i * ncols + k];
            sum += v * v;
        }
        double v0 = f[k];
        double vn = f[(size_t)(nrows - 1) * ncols + k];
        sum += 0.5 * (v0 * v0 + vn * vn);
        total += sum * dr;
    }
    return sqrt(total);
}

void extrapolate_gamma_linear(int nrows, int ncols,
                              double *gamma_out, const double *gamma_in,
                              double rho_curr, double drho) {
    (void)rho_curr;
    (void)drho;
    // Algebraic simplification of a = (in - out)/drho, b = in - a*rho, next = a*(rho+drho) + b
    // equals 2*gamma_in - gamma_out, avoiding division by small drho and floating-point drift.
    size_t total = (size_t)nrows * (size_t)ncols;
    for (size_t idx = 0; idx < total; idx++) {
        gamma_out[idx] = 2.0 * gamma_in[idx] - gamma_out[idx];
    }
}

double integrate_trap_1d(int n, const double *f, double dr) {
    if (n <= 1) {
        return 0.0;
    }
    double sum = 0.0;
    for (int i = 1; i < n - 1; i++) {
        sum += f[i];
    }
    return dr * (sum + 0.5 * (f[0] + f[n - 1]));
}

int fftm_radial_3d(double *data_matrix, int nrows, int ncols,
                   double rmax, int is_direct, double *scratch) {
    if (!data_matrix || !is_power_of_two(nrows) || ncols <= 0 || rmax <= 0.0) {
        return -1;
    }

    int own_scratch = 0;
    double *temp = scratch;
    if (!temp) {
        temp = malloc((size_t)nrows * sizeof(double));
        if (!temp) {
            return -1;
        }
        own_scratch = 1;
    }

    int rc = 0;
    for (int col = 0; col < ncols; col++) {
        for (int row = 0; row < nrows; row++) {
            temp[row] = data_matrix[(size_t)row * ncols + col];
        }

        if (fft_radial_3d(temp, nrows, rmax, is_direct) != 0) {
            rc = -1;
            break;
        }

        for (int row = 0; row < nrows; row++) {
            data_matrix[(size_t)row * ncols + col] = temp[row];
        }
    }

    if (own_scratch) {
        free(temp);
    }
    return rc;
}

int fft_radial_3d(double *data, int n, double rmax, int is_direct) {
    if (!data || !is_power_of_two(n) || rmax <= 0.0) {
        return -1;
    }

    double sum_i2 = 0.0;
    for (int i = 0; i < n; i++) {
        double di = (double)i;
        sum_i2 += di * di * data[i];
        data[i] = di * data[i];
    }

    if (sinft_dp(data, n) != 0) {
        return -1;
    }

    double rmax3 = rmax * rmax * rmax;
    double scale;
    if (is_direct == 1) {
        scale = 4.0 * rmax3 / ((double)n * (double)n);
        /* Exact k -> 0 limit: F(0) = 4*pi * int_0^{rmax} r^2 f(r) dr */
        data[0] = (4.0 * M_PI * rmax3 / ((double)n * (double)n * (double)n)) * sum_i2;
    } else {
        scale = (double)n / (2.0 * rmax3);
        /* Exact r -> 0 limit: f(0) = (1 / (2*pi^2)) * int_0^{kmax} k^2 F(k) dk */
        data[0] = (M_PI / (2.0 * rmax3)) * sum_i2;
    }

    for (int i = 1; i < n; i++) {
        data[i] = scale * data[i] / (double)i;
    }

    return 0;
}

int sinft_dp(double *y, int n) {
    if (!y || !is_power_of_two(n)) {
        return -1;
    }

    double theta = M_PI / (double)n;
    double wr = 1.0;
    double wi = 0.0;
    double s = sin(0.5 * theta);
    double wpr = -2.0 * s * s;
    double wpi = sin(theta);

    y[0] = 0.0;
    int m = n / 2;

    for (int j = 1; j <= m; j++) {
        double wtemp = wr;
        wr = wr * wpr - wi * wpi + wr;
        wi = wi * wpr + wtemp * wpi + wi;
        double y1 = wi * (y[j] + y[n - j]);
        double y2 = 0.5 * (y[j] - y[n - j]);
        y[j] = y1 + y2;
        y[n - j] = y1 - y2;
    }

    realft_dp(y, m, 1);

    double sum = 0.0;
    y[0] *= 0.5;
    y[1] = 0.0;

    for (int j = 0; j < n - 1; j += 2) {
        sum += y[j];
        y[j] = y[j + 1];
        y[j + 1] = sum;
    }

    return 0;
}

void realft_dp(double *data, int n, int isign) {
    double theta = M_PI / (double)n;
    double c1 = 0.5;
    double c2;

    if (isign == 1) {
        c2 = -0.5;
        four1_dp(data, n, +1);
    } else {
        c2 = 0.5;
        theta = -theta;
    }

    double s = sin(0.5 * theta);
    double wpr = -2.0 * s * s;
    double wpi = sin(theta);
    double wr = 1.0 + wpr;
    double wi = wpi;
    int n2p3 = 2 * n + 3;

    for (int i = 2; i <= n / 2; i++) {
        int i1 = 2 * i - 1;
        int i2 = i1 + 1;
        int i3 = n2p3 - i2;
        int i4 = i3 + 1;

        double h1r = c1 * (data[i1 - 1] + data[i3 - 1]);
        double h1i = c1 * (data[i2 - 1] - data[i4 - 1]);
        double h2r = -c2 * (data[i2 - 1] + data[i4 - 1]);
        double h2i = c2 * (data[i1 - 1] - data[i3 - 1]);

        data[i1 - 1] = h1r + wr * h2r - wi * h2i;
        data[i2 - 1] = h1i + wr * h2i + wi * h2r;
        data[i3 - 1] = h1r - wr * h2r + wi * h2i;
        data[i4 - 1] = -h1i + wr * h2i + wi * h2r;

        double wtemp = wr;
        wr = wr * wpr - wi * wpi + wr;
        wi = wi * wpr + wtemp * wpi + wi;
    }

    if (isign == 1) {
        double h1r = data[0];
        data[0] = h1r + data[1];
        data[1] = h1r - data[1];
    } else {
        double h1r = data[0];
        data[0] = c1 * (h1r + data[1]);
        data[1] = c1 * (h1r - data[1]);
        four1_dp(data, n, -1);
    }
}

void four1_dp(double *data, int nn, int isign) {
    int n = 2 * nn;
    int j = 1;

    for (int i = 1; i <= n; i += 2) {
        if (j > i) {
            double tempr = data[j - 1];
            double tempi = data[j];
            data[j - 1] = data[i - 1];
            data[j] = data[i];
            data[i - 1] = tempr;
            data[i] = tempi;
        }

        int m = n / 2;
        while (m >= 2 && j > m) {
            j -= m;
            m /= 2;
        }
        j += m;
    }

    int mmax = 2;
    while (n > mmax) {
        int istep = 2 * mmax;
        double theta = (2.0 * M_PI) / (double)(isign * mmax);
        double s = sin(0.5 * theta);
        double wpr = -2.0 * s * s;
        double wpi = sin(theta);
        double wr = 1.0;
        double wi = 0.0;

        for (int m = 1; m <= mmax; m += 2) {
            for (int i = m; i <= n; i += istep) {
                j = i + mmax;
                double tempr = wr * data[j - 1] - wi * data[j];
                double tempi = wr * data[j] + wi * data[j - 1];

                data[j - 1] = data[i - 1] - tempr;
                data[j] = data[i] - tempi;
                data[i - 1] += tempr;
                data[i] += tempi;
            }
            double wtemp = wr;
            wr = wr * wpr - wi * wpi + wr;
            wi = wi * wpr + wtemp * wpi + wi;
        }
        mmax = istep;
    }
}
