#ifndef BASIS_NONSPHERICAL_H
#define BASIS_NONSPHERICAL_H

#include "hankel_transforms.h"

/** Maximum supported molecular harmonic degree m_max (even values 0, 2, ..., 8). */
#define NONSPHERICAL_MAX_M 8

/** Maximum block dimension d_chi = m_max / 2 + 1 (<= 5 for m_max <= 8). */
#define NONSPHERICAL_MAX_BLOCK_DIM 5

/**
 * @brief Descriptor for one symmetry-unique rotational invariant channel (m <= n, l).
 *
 * Follows Talbot, Perera & Patey (Mol. Phys. 70, 285 (1990), Eqs. 1a-1c, 2, 5):
 *   g(r, Omega_1, Omega_2) = sum_{m,n,l} g^{mnl}(r) Phi^{mnl}(Omega_1, Omega_2, rhat)
 *   f^{mnl} = sqrt((2m+1)(2n+1))
 *   g^{mnl}(r) = g^{nml}(r)   (even m, n, l for centrosymmetric uniaxial particles)
 */
typedef struct {
    int m;          /**< Molecular harmonic index for particle 1 (even, 0 <= m <= m_max). */
    int n;          /**< Molecular harmonic index for particle 2 (even, m <= n <= m_max). */
    int l;          /**< Intermolecular harmonic index (even, |m-n| <= l <= min(m+n, l_max)). */
    int mi;         /**< Compressed rank index m / 2. */
    int ni;         /**< Compressed rank index n / 2. */
    int chi_max;    /**< Maximum non-negative chi = min(m, n) = m (since m <= n). */
    char label[16]; /**< Human-readable channel label (e.g. "000", "220", "4610"). */
} RotationalChannel;

/**
 * @brief Precomputed chi-block layout and Wigner 3j transform tables for an even-parity
 *        axially symmetric rotational invariant basis up to (m_max, l_max).
 */
typedef struct {
    int m_max;                                   /**< Highest even molecular rank m, n (0, 2, 4, 6, 8). */
    int l_max;                                   /**< Highest even intermolecular rank l (<= HANKEL_MAX_ORDER). */
    int n_ranks;                                 /**< Number of even molecular ranks = m_max / 2 + 1. */
    int n_unique;                                /**< Number of symmetry-unique (m <= n, l) channels. */
    int n_full;                                  /**< Total number of (m, n, l) terms including m > n mirrors. */
    int n_chi;                                   /**< Number of non-negative chi blocks = m_max + 1. */
    RotationalChannel *channels;                 /**< Array [n_unique] of unique channel descriptors. */

    /* Per-chi block metadata (chi = 0, ..., m_max) */
    int chi_dim[NONSPHERICAL_MAX_M + 1];         /**< Matrix dimension d_chi (count of even m >= chi). */
    int chi_first_rank[NONSPHERICAL_MAX_M + 1];  /**< First compressed rank index mi with 2*mi >= chi. */
    int chi_offset[NONSPHERICAL_MAX_M + 1];      /**< Flat offset of d_chi x d_chi block in packed chi buffer. */
    int chi_total_size;                          /**< Total doubles in packed chi buffer = sum_chi d_chi^2. */

    /* Precomputed Wigner 3j symbols: w3j[u * n_chi + chi] = (m_u n_u l_u; chi -chi 0) */
    double *w3j;                                 /**< Flat array [n_unique * n_chi]. */

    /* Fast index for special channels (-1 if absent) */
    int idx_000;
    int idx_220;
    int idx_440;
    int idx_660;
} NonSphericalBasis;

/**
 * @brief Diagnostics from k-space Ornstein-Zernike inversion across all chi blocks.
 */
typedef struct {
    double min_eig;         /**< Smallest eigenvalue of M_chi(k) = I - (-1)^chi rho C_chi(k) over all k, chi. */
    int min_eig_chi;        /**< chi block attaining min_eig. */
    int min_eig_kidx;       /**< k-grid index attaining min_eig. */
    int n_nonpos_blocks;    /**< Number of (k, chi) blocks with non-positive-definite M_chi(k). */
    int singular_count;     /**< Number of near-singular linear solves encountered. */
} OZKSpaceDiag;

/**
 * @brief Creates an even-parity rotational-invariant basis for m, n <= m_max and l <= l_max.
 *
 * For Talbot, Perera & Patey (1990), use m_max = 6, l_max = 10 (29 unique / 43 full channels).
 *
 * @return Allocated NonSphericalBasis, or NULL on invalid arguments or allocation failure.
 */
NonSphericalBasis *nonspherical_basis_create(int m_max, int l_max);

/**
 * @brief Releases all memory owned by a NonSphericalBasis.
 */
void nonspherical_basis_free(NonSphericalBasis *basis);

/**
 * @brief Finds the unique channel index for (m, n, l) (automatically handles m > n via symmetry).
 *
 * @return Channel index in [0, n_unique - 1], or -1 if not present in the basis.
 */
int nonspherical_find_channel(const NonSphericalBasis *basis, int m, int n, int l);

/**
 * @brief Forward Blum chi-transform at a single radial or k point (Talbot et al. Eq. 5):
 *        F_{mn,chi} = sum_l (m n l; chi -chi 0) f^{mnl}
 *
 * @param basis       Initialized basis.
 * @param f_mnl       Input unique channel values [n_unique].
 * @param F_chi_flat  Output packed symmetric chi-block matrices [chi_total_size].
 */
void nonspherical_fwd_chi_point(const NonSphericalBasis *basis,
                                const double *f_mnl,
                                double *F_chi_flat);

/**
 * @brief Inverse Blum chi-transform at a single radial or k point:
 *        f^{mnl} = (2l + 1) sum_{chi=0}^{min(m,n)} (2 - delta_{chi,0}) (m n l; chi -chi 0) F_{mn,chi}
 *
 * @param basis       Initialized basis.
 * @param F_chi_flat  Input packed symmetric chi-block matrices [chi_total_size].
 * @param f_mnl       Output unique channel values [n_unique].
 */
void nonspherical_inv_chi_point(const NonSphericalBasis *basis,
                                const double *F_chi_flat,
                                double *f_mnl);

/**
 * @brief Evaluates a single intermolecular-frame spherical-harmonic projection g_{mn,chi}(r_ir)
 *        (Talbot et al. 1990, Eq. 5) from the stored unique rotational invariant array g_mnl[u][ir].
 */
double nonspherical_eval_chi_proj(const NonSphericalBasis *basis,
                                  const double *const *g_mnl,
                                  int ir, int m, int n, int chi);

/**
 * @brief Solves the decoupled k-space Ornstein-Zernike matrix equations across all grid points k[0..nodes-1]:
 *        [I - (-1)^chi * rho * C_chi(k)] H_chi(k) = C_chi(k),   chi = 0, ..., m_max.
 *
 * @param basis        Initialized basis.
 * @param C_k          Input Fourier direct-correlation unique channels [n_unique][nodes].
 * @param H_k          Output Fourier total-correlation unique channels [n_unique][nodes].
 * @param nodes        Number of k-space grid points.
 * @param rho          Number density rho* = rho * z^3.
 * @param compute_eigs If non-zero, compute exact minimum symmetric eigenvalues for diag (slower; use on final pass).
 * @param diag         Optional diagnostics output (may be NULL).
 * @return 0 on success, -1 on invalid arguments.
 */
int nonspherical_solve_oz_kspace(const NonSphericalBasis *basis,
                                 const double *const *C_k,
                                 double **H_k,
                                 int nodes,
                                 double rho,
                                 int compute_eigs,
                                 OZKSpaceDiag *diag);

#endif /* BASIS_NONSPHERICAL_H */
