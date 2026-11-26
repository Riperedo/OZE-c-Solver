/**
 * @file basis_nonspherical.c
 * @brief General even-parity rotational-invariant basis, exact Wigner 3j chi-transforms,
 *        and decoupled k-space Ornstein-Zernike matrix solver (up to m, n <= 8, l <= 12).
 */

#include "basis_nonspherical.h"
#include <gsl/gsl_eigen.h>
#include <gsl/gsl_matrix.h>
#include <gsl/gsl_sf_coupling.h>
#include <gsl/gsl_vector.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/**
 * @brief Small dense linear system solver A * X = B (both d x d, row-major) via
 *        Gaussian elimination with partial pivoting (d <= NONSPHERICAL_MAX_BLOCK_DIM).
 *
 * @return 0 on success, -1 if matrix is singular (|pivot| < 1e-13).
 */
static int solve_small_matrix_system(int d, const double *A_in, const double *B_in, double *X_out) {
    double M[NONSPHERICAL_MAX_BLOCK_DIM][2 * NONSPHERICAL_MAX_BLOCK_DIM];

    for (int r = 0; r < d; r++) {
        for (int c = 0; c < d; c++) {
            M[r][c] = A_in[r * d + c];
            M[r][d + c] = B_in[r * d + c];
        }
    }

    for (int col = 0; col < d; col++) {
        /* Partial pivoting */
        int piv = col;
        double max_val = fabs(M[col][col]);
        for (int r = col + 1; r < d; r++) {
            double v = fabs(M[r][col]);
            if (v > max_val) {
                max_val = v;
                piv = r;
            }
        }
        if (max_val < 1.0e-13) {
            for (int i = 0; i < d * d; i++) {
                X_out[i] = 0.0;
            }
            return -1;
        }
        if (piv != col) {
            for (int c = col; c < 2 * d; c++) {
                double tmp = M[col][c];
                M[col][c] = M[piv][c];
                M[piv][c] = tmp;
            }
        }

        double inv_diag = 1.0 / M[col][col];
        for (int c = col; c < 2 * d; c++) {
            M[col][c] *= inv_diag;
        }

        for (int r = 0; r < d; r++) {
            if (r == col) {
                continue;
            }
            double factor = M[r][col];
            if (factor != 0.0) {
                for (int c = col; c < 2 * d; c++) {
                    M[r][c] -= factor * M[col][c];
                }
            }
        }
    }

    for (int r = 0; r < d; r++) {
        for (int c = 0; c < d; c++) {
            X_out[r * d + c] = M[r][d + c];
        }
    }
    return 0;
}

/**
 * @brief Fast Sylvester / Cholesky positive-definiteness test for small real symmetric d x d matrix.
 *        Returns 1 if strictly positive definite, 0 otherwise.
 */
static int is_spd_small(int d, const double *A) {
    double L[NONSPHERICAL_MAX_BLOCK_DIM][NONSPHERICAL_MAX_BLOCK_DIM];
    for (int i = 0; i < d; i++) {
        for (int j = 0; j <= i; j++) {
            double sum = A[i * d + j];
            for (int k = 0; k < j; k++) {
                sum -= L[i][k] * L[j][k];
            }
            if (i == j) {
                if (sum <= 0.0) {
                    return 0;
                }
                L[i][j] = sqrt(sum);
            } else {
                L[i][j] = sum / L[j][j];
            }
        }
    }
    return 1;
}

/**
 * @brief Exact smallest eigenvalue of a small real symmetric d x d matrix via GSL.
 */
static double min_symm_eigenvalue(int d, const double *A) {
    if (d == 1) {
        return A[0];
    }
    if (d == 2) {
        double tr = A[0] + A[3];
        double diff = A[0] - A[3];
        double disc = sqrt(diff * diff + 4.0 * A[1] * A[1]);
        return 0.5 * (tr - disc);
    }

    gsl_matrix *mat = gsl_matrix_alloc((size_t)d, (size_t)d);
    gsl_vector *eval = gsl_vector_alloc((size_t)d);
    gsl_eigen_symm_workspace *ws = gsl_eigen_symm_alloc((size_t)d);
    if (!mat || !eval || !ws) {
        if (mat) gsl_matrix_free(mat);
        if (eval) gsl_vector_free(eval);
        if (ws) gsl_eigen_symm_free(ws);
        return NAN;
    }

    for (int r = 0; r < d; r++) {
        for (int c = 0; c < d; c++) {
            gsl_matrix_set(mat, (size_t)r, (size_t)c, 0.5 * (A[r * d + c] + A[c * d + r]));
        }
    }
    gsl_eigen_symm(mat, eval, ws);
    double min_ev = gsl_vector_get(eval, 0);
    for (int i = 1; i < d; i++) {
        double ev = gsl_vector_get(eval, (size_t)i);
        if (ev < min_ev) {
            min_ev = ev;
        }
    }

    gsl_eigen_symm_free(ws);
    gsl_vector_free(eval);
    gsl_matrix_free(mat);
    return min_ev;
}

NonSphericalBasis *nonspherical_basis_create(int m_max, int l_max) {
    if (m_max < 0 || m_max > NONSPHERICAL_MAX_M || (m_max % 2) != 0) {
        return NULL;
    }
    if (l_max < 0 || l_max > HANKEL_MAX_ORDER || (l_max % 2) != 0) {
        return NULL;
    }
    if (l_max > 2 * m_max) {
        l_max = 2 * m_max;
    }

    NonSphericalBasis *b = calloc(1, sizeof(NonSphericalBasis));
    if (!b) {
        return NULL;
    }

    b->m_max = m_max;
    b->l_max = l_max;
    b->n_ranks = m_max / 2 + 1;
    b->n_chi = m_max + 1;
    b->idx_000 = -1;
    b->idx_220 = -1;
    b->idx_440 = -1;
    b->idx_660 = -1;

    /* Count unique (m <= n, l) and full (m, n, l) channels */
    int n_unique = 0;
    int n_full = 0;
    for (int m = 0; m <= m_max; m += 2) {
        for (int n = m; n <= m_max; n += 2) {
            int l_lo = n - m;
            int l_hi = m + n;
            if (l_hi > l_max) {
                l_hi = l_max;
            }
            for (int l = l_lo; l <= l_hi; l += 2) {
                n_unique++;
                n_full += (m == n) ? 1 : 2;
            }
        }
    }

    b->n_unique = n_unique;
    b->n_full = n_full;
    b->channels = calloc((size_t)n_unique, sizeof(RotationalChannel));
    b->w3j = calloc((size_t)n_unique * (size_t)b->n_chi, sizeof(double));
    if (!b->channels || !b->w3j) {
        nonspherical_basis_free(b);
        return NULL;
    }

    /* Populate channel descriptors and exact Wigner 3j symbols */
    int u = 0;
    for (int m = 0; m <= m_max; m += 2) {
        for (int n = m; n <= m_max; n += 2) {
            int l_lo = n - m;
            int l_hi = m + n;
            if (l_hi > l_max) {
                l_hi = l_max;
            }
            for (int l = l_lo; l <= l_hi; l += 2) {
                RotationalChannel *ch = &b->channels[u];
                ch->m = m;
                ch->n = n;
                ch->l = l;
                ch->mi = m / 2;
                ch->ni = n / 2;
                ch->chi_max = m;
                snprintf(ch->label, sizeof(ch->label), "%d%d%d", m, n, l);

                if (m == 0 && n == 0 && l == 0) b->idx_000 = u;
                if (m == 2 && n == 2 && l == 0) b->idx_220 = u;
                if (m == 4 && n == 4 && l == 0) b->idx_440 = u;
                if (m == 6 && n == 6 && l == 0) b->idx_660 = u;

                for (int chi = 0; chi <= m; chi++) {
                    /* GSL gsl_sf_coupling_3j takes doubled angular momenta (2*j, 2*m) */
                    double val = gsl_sf_coupling_3j(2 * m, 2 * n, 2 * l, 2 * chi, -2 * chi, 0);
                    b->w3j[u * b->n_chi + chi] = val;
                }
                u++;
            }
        }
    }

    /* Precompute chi-block dimensions and flat offsets */
    int offset = 0;
    for (int chi = 0; chi < b->n_chi; chi++) {
        int first_rank = (chi + 1) / 2; /* smallest even 2*mi >= chi */
        int dim = b->n_ranks - first_rank;
        b->chi_first_rank[chi] = first_rank;
        b->chi_dim[chi] = dim;
        b->chi_offset[chi] = offset;
        offset += dim * dim;
    }
    b->chi_total_size = offset;

    return b;
}

void nonspherical_basis_free(NonSphericalBasis *basis) {
    if (!basis) {
        return;
    }
    free(basis->channels);
    free(basis->w3j);
    free(basis);
}

int nonspherical_find_channel(const NonSphericalBasis *basis, int m, int n, int l) {
    if (!basis) {
        return -1;
    }
    int a = (m <= n) ? m : n;
    int b = (m <= n) ? n : m;
    for (int u = 0; u < basis->n_unique; u++) {
        if (basis->channels[u].m == a && basis->channels[u].n == b && basis->channels[u].l == l) {
            return u;
        }
    }
    return -1;
}

void nonspherical_fwd_chi_point(const NonSphericalBasis *basis,
                                const double *f_mnl,
                                double *F_chi_flat) {
    memset(F_chi_flat, 0, (size_t)basis->chi_total_size * sizeof(double));
    const int n_chi = basis->n_chi;

    for (int u = 0; u < basis->n_unique; u++) {
        const RotationalChannel *ch = &basis->channels[u];
        const double val = f_mnl[u];
        if (val == 0.0) {
            continue;
        }
        const double *w_row = &basis->w3j[u * n_chi];
        for (int chi = 0; chi <= ch->chi_max; chi++) {
            const int d = basis->chi_dim[chi];
            const int f_rank = basis->chi_first_rank[chi];
            const int off = basis->chi_offset[chi];
            const int r = ch->mi - f_rank;
            const int c = ch->ni - f_rank;
            const double contrib = w_row[chi] * val;
            F_chi_flat[off + r * d + c] += contrib;
            if (r != c) {
                F_chi_flat[off + c * d + r] += contrib;
            }
        }
    }
}

void nonspherical_inv_chi_point(const NonSphericalBasis *basis,
                                const double *F_chi_flat,
                                double *f_mnl) {
    const int n_chi = basis->n_chi;

    for (int u = 0; u < basis->n_unique; u++) {
        const RotationalChannel *ch = &basis->channels[u];
        const double *w_row = &basis->w3j[u * n_chi];
        double sum = 0.0;
        for (int chi = 0; chi <= ch->chi_max; chi++) {
            const int d = basis->chi_dim[chi];
            const int f_rank = basis->chi_first_rank[chi];
            const int off = basis->chi_offset[chi];
            const int r = ch->mi - f_rank;
            const int c = ch->ni - f_rank;
            const double mult = (chi == 0) ? 1.0 : 2.0;
            sum += mult * w_row[chi] * F_chi_flat[off + r * d + c];
        }
        f_mnl[u] = (double)(2 * ch->l + 1) * sum;
    }
}

double nonspherical_eval_chi_proj(const NonSphericalBasis *basis,
                                  const double *const *g_mnl,
                                  int ir, int m, int n, int chi) {
    if (!basis || !g_mnl || chi < 0 || chi > m || chi > n) {
        return 0.0;
    }
    int a = (m <= n) ? m : n;
    int b = (m <= n) ? n : m;
    double sum = 0.0;
    const int n_chi = basis->n_chi;
    for (int u = 0; u < basis->n_unique; u++) {
        const RotationalChannel *ch = &basis->channels[u];
        if (ch->m == a && ch->n == b) {
            sum += basis->w3j[u * n_chi + chi] * g_mnl[u][ir];
        }
    }
    return sum;
}

int nonspherical_solve_oz_kspace(const NonSphericalBasis *basis,
                                 const double *const *C_k,
                                 double **H_k,
                                 int nodes,
                                 double rho,
                                 int compute_eigs,
                                 OZKSpaceDiag *diag) {
    if (!basis || !C_k || !H_k || nodes <= 0 || rho < 0.0) {
        return -1;
    }

    const int n_unique = basis->n_unique;
    const int n_chi = basis->n_chi;

    double global_min_eig = 1.0e30;
    int global_min_chi = -1;
    int global_min_kidx = -1;
    int global_nonpos = 0;
    int global_singular = 0;

    #ifdef _OPENMP
    #pragma omp parallel
    #endif
    {
        double c_pt[64] = {0};
        double h_pt[64] = {0};
        double C_chi[256] = {0};
        double H_chi[256] = {0};
        double M_mat[NONSPHERICAL_MAX_BLOCK_DIM * NONSPHERICAL_MAX_BLOCK_DIM] = {0};

        double local_min_eig = 1.0e30;
        int local_min_chi = -1;
        int local_min_kidx = -1;
        int local_nonpos = 0;
        int local_singular = 0;

        #ifdef _OPENMP
        #pragma omp for schedule(static)
        #endif
        for (int ik = 0; ik < nodes; ik++) {
            for (int u = 0; u < n_unique; u++) {
                c_pt[u] = C_k[u][ik];
            }

            nonspherical_fwd_chi_point(basis, c_pt, C_chi);

            for (int chi = 0; chi < n_chi; chi++) {
                const int d = basis->chi_dim[chi];
                const int off = basis->chi_offset[chi];
                const double *C_blk = &C_chi[off];
                double *H_blk = &H_chi[off];
                const double sign_rho = ((chi & 1) != 0) ? (-rho) : rho;

                for (int r = 0; r < d; r++) {
                    for (int c = 0; c < d; c++) {
                        double id = (r == c) ? 1.0 : 0.0;
                        M_mat[r * d + c] = id - sign_rho * C_blk[r * d + c];
                    }
                }

                if (!is_spd_small(d, M_mat)) {
                    local_nonpos++;
                }

                if (compute_eigs) {
                    double ev = min_symm_eigenvalue(d, M_mat);
                    if (ev < local_min_eig) {
                        local_min_eig = ev;
                        local_min_chi = chi;
                        local_min_kidx = ik;
                    }
                }

                if (solve_small_matrix_system(d, M_mat, C_blk, H_blk) != 0) {
                    local_singular++;
                }
            }

            nonspherical_inv_chi_point(basis, H_chi, h_pt);
            for (int u = 0; u < n_unique; u++) {
                H_k[u][ik] = h_pt[u];
            }
        }

        #ifdef _OPENMP
        #pragma omp critical
        #endif
        {
            if (local_min_eig < global_min_eig) {
                global_min_eig = local_min_eig;
                global_min_chi = local_min_chi;
                global_min_kidx = local_min_kidx;
            }
            global_nonpos += local_nonpos;
            global_singular += local_singular;
        }
    }

    if (diag) {
        diag->min_eig = compute_eigs ? global_min_eig : NAN;
        diag->min_eig_chi = global_min_chi;
        diag->min_eig_kidx = global_min_kidx;
        diag->n_nonpos_blocks = global_nonpos;
        diag->singular_count = global_singular;
    }

    return 0;
}
