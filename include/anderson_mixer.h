#ifndef ANDERSON_MIXER_H
#define ANDERSON_MIXER_H

#include <stddef.h>

#define ANDERSON_MAX_DEPTH 6

/**
 * @brief Reusable Walker-Ni Anderson acceleration workspace with damped Picard fallback.
 */
typedef struct {
    int depth;                              /**< Maximum history depth M (1 <= depth <= ANDERSON_MAX_DEPTH). */
    size_t dim;                             /**< Flattened state vector dimension. */
    int hist_count;                         /**< Number of iterates currently stored. */
    double alpha;                           /**< Damping / mixing parameter (0 < alpha <= 1). */
    double max_weight;                      /**< Maximum allowed extrapolation weight magnitude. */
    double reg_rel;                         /**< Scale-invariant Tikhonov regularization factor. */
    double *c_hist[ANDERSON_MAX_DEPTH];     /**< Stored iterate history vectors. */
    double *d_hist[ANDERSON_MAX_DEPTH];     /**< Stored residual history vectors (c_new - c). */
    double *trial;                          /**< Reusable scratch buffer for candidate update validation. */
} AndersonMixer;

/**
 * @brief Solves a small dense linear system A * x = b (n <= ANDERSON_MAX_DEPTH)
 *        using Gaussian elimination with partial pivoting.
 *
 * @param n System dimension (1 <= n <= ANDERSON_MAX_DEPTH).
 * @param A Coefficient matrix (modified in place).
 * @param b Right-hand side vector (modified in place).
 * @param x Solution vector output.
 * @return 1 on success, 0 if the matrix is singular or ill-conditioned.
 */
int solve_small_linear_system(int n,
                              double A[ANDERSON_MAX_DEPTH][ANDERSON_MAX_DEPTH],
                              double b[ANDERSON_MAX_DEPTH],
                              double x[ANDERSON_MAX_DEPTH]);

/**
 * @brief Allocates and initializes an AndersonMixer workspace.
 *
 * @param depth History depth M (clamped to [1, ANDERSON_MAX_DEPTH]).
 * @param dim   Length of the flattened solution vector.
 * @param alpha Damping parameter for Picard/Anderson updates.
 * @return Allocated mixer pointer, or NULL on allocation failure.
 */
AndersonMixer *anderson_mixer_create(int depth, size_t dim, double alpha);

/**
 * @brief Resets stored history (e.g., when starting a new continuation stage).
 */
void anderson_mixer_reset(AndersonMixer *mixer);

/**
 * @brief Updates the damping parameter alpha.
 */
void anderson_mixer_set_alpha(AndersonMixer *mixer, double alpha);

/**
 * @brief Releases all memory owned by an AndersonMixer.
 */
void anderson_mixer_free(AndersonMixer *mixer);

/**
 * @brief Performs one Anderson-accelerated (or damped Picard fallback) update.
 *
 * Given current iterate c_curr and closure evaluation c_new, records residual
 * d = c_new - c_curr and writes the next iterate into c_next (which may alias c_curr).
 *
 * @param mixer  Initialized AndersonMixer.
 * @param c_curr Current flattened iterate vector of length mixer->dim.
 * @param c_new  New closure evaluation vector of length mixer->dim.
 * @param c_next Output next iterate vector of length mixer->dim.
 * @return 1 if Anderson extrapolation was applied, 0 if damped Picard fallback was used.
 */
int anderson_mixer_step(AndersonMixer *mixer,
                        const double *c_curr,
                        const double *c_new,
                        double *c_next);

#endif /* ANDERSON_MIXER_H */
