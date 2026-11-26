/**
 * @file test_unit.c
 * @brief C unit test suite verifying numerical precision, transforms, closures, and memory safety.
 */

#include "anderson_mixer.h"
#include "basis_nonspherical.h"
#include "facdes2Y.h"
#include "hankel_transforms.h"
#include "hs_reference.h"
#include "math_aux.h"
#include "solver_ellipsoid.h"
#include "structures.h"
#include "structures_nonspherical.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

static int g_failures = 0;

#define CHECK(cond, msg)                                                              \
    do {                                                                              \
        if (!(cond)) {                                                                \
            fprintf(stderr, "[FAIL] %s:%d: %s\n", __FILE__, __LINE__, (msg));         \
            g_failures++;                                                             \
        }                                                                             \
    } while (0)

static void test_power_of_two(void) {
    CHECK(!is_power_of_two(-4), "negative number is not power of 2");
    CHECK(!is_power_of_two(0), "0 is not power of 2");
    CHECK(!is_power_of_two(1), "1 is not valid FFT size");
    CHECK(is_power_of_two(2), "2 is power of 2");
    CHECK(!is_power_of_two(3), "3 is not power of 2");
    CHECK(is_power_of_two(512), "512 is power of 2");
    CHECK(!is_power_of_two(1000), "1000 is not power of 2");
    CHECK(is_power_of_two(4096), "4096 is power of 2");
}

static void test_sinft_double_precision(void) {
    const int n = 1024;
    double *y = malloc((size_t)n * sizeof(double));
    double *orig = malloc((size_t)n * sizeof(double));
    CHECK(y != NULL && orig != NULL, "sinft test allocation");
    if (!y || !orig) {
        free(y);
        free(orig);
        return;
    }

    y[0] = 0.0;
    orig[0] = 0.0;
    for (int i = 1; i < n; i++) {
        double x = (double)i / (double)n;
        double val = sin(3.0 * M_PI * x) + 0.5 * exp(-4.0 * x) * x * (1.0 - x);
        y[i] = val;
        orig[i] = val;
    }

    CHECK(sinft_dp(y, n) == 0, "forward sinft_dp succeeds");
    CHECK(sinft_dp(y, n) == 0, "inverse sinft_dp succeeds");

    double max_err = 0.0;
    for (int i = 0; i < n; i++) {
        double recovered = (2.0 / (double)n) * y[i];
        double err = fabs(recovered - orig[i]);
        if (err > max_err) {
            max_err = err;
        }
    }

    printf("  [Unit] sinft_dp roundtrip max_err (N=%d) = %.3e\n", n, max_err);
    CHECK(max_err < 1e-13, "sinft_dp must achieve IEEE-754 double precision (< 1e-13)");

    // Reject non-power-of-2
    CHECK(sinft_dp(y, 1000) != 0, "sinft_dp rejects non-power-of-2 length");

    free(y);
    free(orig);
}

static void test_spherical_bessels(void) {
    // Verify small-x regime (previously catastrophic cancellation for j2 at x = 1.1e-4)
    double x_small = 1.1e-4;
    double j2_ref = (x_small * x_small) / 15.0 * (1.0 - (x_small * x_small) / 14.0);
    double j2_val = spherical_bessel_j2(x_small);
    double rel_small = fabs(j2_val - j2_ref) / fabs(j2_ref);
    printf("  [Unit] j2(1.1e-4) = %.6e, rel_err = %.3e\n", j2_val, rel_small);
    CHECK(j2_val > 0.0 && rel_small < 1e-12, "j2 has no catastrophic cancellation at x=1.1e-4");

    // Verify continuity across Taylor cutoffs for j0 (0.05), j2 (0.1), j4 (0.25)
    double eps = 1e-8;
    double d0 = fabs(spherical_bessel_j0(0.05 - eps) - spherical_bessel_j0(0.05 + eps));
    double d2 = fabs(spherical_bessel_j2(0.10 - eps) - spherical_bessel_j2(0.10 + eps));
    double d4 = fabs(spherical_bessel_j4(0.25 - eps) - spherical_bessel_j4(0.25 + eps));
    CHECK(d0 < 1e-7 && d2 < 1e-7 && d4 < 1e-7, "j0/j2/j4 continuous across Taylor cutoffs");

    // Exact analytical check at x = pi/2
    double hp = 0.5 * M_PI;
    CHECK(fabs(spherical_bessel_j0(hp) - (2.0 / M_PI)) < 1e-14, "j0(pi/2) exact");
    double j2_hp_exact = (3.0 / (hp * hp * hp) - 1.0 / hp);
    CHECK(fabs(spherical_bessel_j2(hp) - j2_hp_exact) < 1e-14, "j2(pi/2) exact");
}

static void test_hankel_transforms(void) {
    const int n = 256;
    const double rmax = 15.0;

    HankelContext *ctx_mat = hankel_context_create(n, rmax, 4, HANKEL_BACKEND_MATRIX);
    HankelContext *ctx_fast = hankel_context_create(n, rmax, 4, HANKEL_BACKEND_FAST);
    CHECK(ctx_mat != NULL && ctx_fast != NULL, "hankel contexts created");
    if (!ctx_mat || !ctx_fast) {
        hankel_context_free(ctx_mat);
        hankel_context_free(ctx_fast);
        return;
    }

    double *f = malloc((size_t)n * sizeof(double));
    double *Fk_mat = malloc((size_t)n * sizeof(double));
    double *Fk_fast = malloc((size_t)n * sizeof(double));
    double *fr_rec = malloc((size_t)n * sizeof(double));
    double *Fk_naive = malloc((size_t)n * sizeof(double));

    // Test l=0 DST vs naive O(N^2) sum
    for (int i = 0; i < n; i++) {
        double ri = ctx_mat->r[i];
        f[i] = exp(-1.5 * ri);
    }
    CHECK(hankel_forward(ctx_mat, 0, f, Fk_mat) == 0, "matrix l=0 forward");
    for (int i = 0; i < n; i++) {
        double sum = 0.0;
        for (int j = 0; j < n; j++) {
            double rj = ctx_mat->r[j];
            sum += 4.0 * M_PI * ctx_mat->dr * rj * rj * f[j] * spherical_bessel_j0(ctx_mat->k[i] * rj);
        }
        Fk_naive[i] = sum;
    }
    double max_l0_diff = 0.0;
    for (int i = 0; i < n; i++) {
        double e = fabs(Fk_mat[i] - Fk_naive[i]);
        if (e > max_l0_diff) max_l0_diff = e;
    }
    printf("  [Unit] l=0 DST vs naive max_diff = %.3e\n", max_l0_diff);
    CHECK(max_l0_diff < 1e-12, "l=0 DST matches direct quadrature to machine precision");

    // Test l=2 smooth roundtrip (MATRIX and FAST)
    for (int i = 0; i < n; i++) {
        double ri = ctx_mat->r[i];
        f[i] = ri * ri * exp(-2.0 * ri);
    }
    CHECK(hankel_forward(ctx_mat, 2, f, Fk_mat) == 0, "matrix l=2 forward");
    CHECK(hankel_inverse(ctx_mat, 2, Fk_mat, fr_rec) == 0, "matrix l=2 inverse");
    double num = 0.0, den = 0.0;
    for (int i = 0; i < n; i++) {
        double d = fr_rec[i] - f[i];
        num += d * d;
        den += f[i] * f[i];
    }
    double l2_rt = sqrt(num / den);

    CHECK(hankel_forward(ctx_fast, 2, f, Fk_fast) == 0, "fast l=2 forward");
    num = 0.0; den = 0.0;
    for (int i = 0; i < n; i++) {
        double d = Fk_fast[i] - Fk_mat[i];
        num += d * d;
        den += Fk_mat[i] * Fk_mat[i];
    }
    double l2_fast_vs_mat = sqrt(num / den);
    printf("  [Unit] l=2 matrix roundtrip = %.3e, fast vs matrix = %.3e\n", l2_rt, l2_fast_vs_mat);
    CHECK(l2_rt < 1e-4, "l=2 matrix roundtrip accurate");
    CHECK(l2_fast_vs_mat < 5e-3, "l=2 fast backend matches matrix backend");

    // Test l=4 smooth roundtrip (MATRIX and FAST)
    for (int i = 0; i < n; i++) {
        double ri = ctx_mat->r[i];
        f[i] = ri * ri * ri * ri * exp(-2.0 * ri);
    }
    CHECK(hankel_forward(ctx_mat, 4, f, Fk_mat) == 0, "matrix l=4 forward");
    CHECK(hankel_inverse(ctx_mat, 4, Fk_mat, fr_rec) == 0, "matrix l=4 inverse");
    num = 0.0; den = 0.0;
    for (int i = 0; i < n; i++) {
        double d = fr_rec[i] - f[i];
        num += d * d;
        den += f[i] * f[i];
    }
    double l4_rt = sqrt(num / den);

    CHECK(hankel_forward(ctx_fast, 4, f, Fk_fast) == 0, "fast l=4 forward");
    num = 0.0; den = 0.0;
    for (int i = 0; i < n; i++) {
        double d = Fk_fast[i] - Fk_mat[i];
        num += d * d;
        den += Fk_mat[i] * Fk_mat[i];
    }
    double l4_fast_vs_mat = sqrt(num / den);
    printf("  [Unit] l=4 matrix roundtrip = %.3e, fast vs matrix = %.3e\n", l4_rt, l4_fast_vs_mat);
    CHECK(l4_rt < 1e-4, "l=4 matrix roundtrip accurate");
    CHECK(l4_fast_vs_mat < 5e-3, "l=4 fast backend matches matrix backend");

    free(f);
    free(Fk_mat);
    free(Fk_fast);
    free(fr_rec);
    free(Fk_naive);
    hankel_context_free(ctx_mat);
    hankel_context_free(ctx_fast);
}

static void test_anderson_mixer(void) {
    // Solve fixed-point problem x = G(x) = 0.7*x + [1.0, -2.0, 0.5, 3.0] -> x* = [10/3, -20/3, 5/3, 10]
    const size_t dim = 4;
    const double b[4] = { 1.0, -2.0, 0.5, 3.0 };
    const double x_star[4] = { 1.0 / 0.3, -2.0 / 0.3, 0.5 / 0.3, 3.0 / 0.3 };

    AndersonMixer *mixer = anderson_mixer_create(4, dim, 0.5);
    CHECK(mixer != NULL, "AndersonMixer created");
    if (!mixer) return;

    double x[4] = { 0.0, 0.0, 0.0, 0.0 };
    double gx[4];
    for (int iter = 0; iter < 30; iter++) {
        for (size_t i = 0; i < dim; i++) {
            gx[i] = 0.7 * x[i] + b[i];
        }
        anderson_mixer_step(mixer, x, gx, x);
    }

    double err = 0.0;
    for (size_t i = 0; i < dim; i++) {
        double d = x[i] - x_star[i];
        err += d * d;
    }
    err = sqrt(err);
    printf("  [Unit] AndersonMixer fixed-point error = %.3e\n", err);
    CHECK(err < 1e-8, "AndersonMixer converges accurately");

    anderson_mixer_free(mixer);
}

static void test_isotropic_closures_and_potentials(void) {
    const int n = 256;
    OZIsotropicWorkspace *ws = oz_workspace_create(n, 3, 10.0);
    CHECK(ws != NULL, "OZIsotropicWorkspace created");
    if (!ws) return;

    species sp = { 1.0, 1.0, 2.0, 1.5, 5.0 };
    double *gamma = calloc((size_t)n * 3, sizeof(double));
    double *c_out = calloc((size_t)n * 3, sizeof(double));

    // 1. PY closure sign on Hertzian repulsive potential (ID 13)
    CHECK(oz_init_system(ws, 0.2, 14.0, sp, sp, 13) == 0, "init Hertzian potential");
    oz_apply_closure(ws, gamma, 13, 1, c_out, 1.0, 1.0);
    // At r = 0, U = 1.0 (repulsive), gamma = 0 => exact PY c(0) = exp(-1) - 1 < 0
    double c0_expected = exp(-1.0) - 1.0;
    CHECK(fabs(c_out[0] - c0_expected) < 1e-14, "PY sign on repulsive Hertzian matches exact exp(-U) - 1");
    printf("  [Unit] PY Hertzian c(0) = %.6f (expected %.6f)\n", c_out[0], c0_expected);

    // 2. RY closure at r = 0 on soft-core Hertzian must be finite (no 0/0 NaN)
    gamma[0] = 0.5;
    oz_apply_closure(ws, gamma, 13, 3, c_out, 1.0, 1.0);
    double ry_c0_expected = exp(-1.0) * (1.0 + 0.5) - 1.5;
    CHECK(isfinite(c_out[0]) && fabs(c_out[0] - ry_c0_expected) < 1e-12,
          "RY closure at r=0 is finite and equals PY limit");
    printf("  [Unit] RY Hertzian c(0) = %.6f (expected %.6f)\n", c_out[0], ry_c0_expected);

    // 3. Potential 12 has non-zero virial derivative Up for 0 < r < sigma
    CHECK(oz_init_system(ws, 0.2, 14.0, sp, sp, 12) == 0, "init Soft Core Step (ID 12)");
    CHECK(ws->Up[1 * 3 + 0] > 0.0, "Potential 12 virial derivative Up > 0 inside core");

    // 4. Potential 16 enforces hard-core exclusion r < sigma consistently
    gamma[0] = 0.0;
    CHECK(oz_init_system(ws, 0.2, 14.0, sp, sp, 16) == 0, "init Soft Shoulder (ID 16)");
    oz_apply_closure(ws, gamma, 16, 2, c_out, 1.0, 1.0);
    CHECK(fabs(c_out[0] - (-1.0)) < 1e-14, "Potential 16 enforces hard-core c(0) = -1 - gamma(0)");

    // 5. Verify facdes2YFunc OutputFlag=1 (FT_Cr) returns finite negative C(0) for Hard Spheres
    double *rk = calloc(256, sizeof(double));
    double *yk = calloc(256, sizeof(double));
    CHECK(facdes2YFunc(256, 50, 20.0, 7, 1, 1.0, 1.0, 1.0, 1.0, 0.0, 0.0,
                       0.2, 1.0, 1.0, 1e-4, 1, yk, rk) == 0,
          "facdes2YFunc OutputFlag=1 succeeds");
    CHECK(isfinite(yk[0]) && yk[0] < -1.0, "FT_Cr C(k=0) for HS PY is valid and negative");
    printf("  [Unit] HS PY C(k->0) = %.6f\n", yk[0]);

    free(rk);
    free(yk);
    free(gamma);
    free(c_out);
    oz_workspace_free(ws);
}

/* Prototypes for internal k-space OZ solvers tested directly */
void solve_oz_k_space(double **C_k, double **H_k, int nodes, double rho);
void solve_oz_k_space_mode2(ProjectionMatrix *C_mat, ProjectionMatrix *H_mat, int nodes, double rho);

static void test_oz_chi_mode_invariance(void) {
    // 1. Mode 1: Pure isotropic C110 = 0.6, C112 = 0 must yield H112 == 0 and H110 == C110 / (1 - (rho/3)*C110)
    ProjectionMatrix *C1 = create_projection_matrix(3, 1);
    ProjectionMatrix *H1 = create_projection_matrix(3, 1);
    double rho = 0.8;
    C1->data[0][0] = 0.2;
    C1->data[1][0] = 0.6;
    C1->data[2][0] = 0.0;
    solve_oz_k_space(C1->data, H1->data, 1, rho);
    double h110_expected = 0.6 / (1.0 - (rho / 3.0) * 0.6);
    CHECK(fabs(H1->data[1][0] - h110_expected) < 1e-14, "Mode 1 pure C110 matches analytical OZ");
    CHECK(fabs(H1->data[2][0]) < 1e-14, "Mode 1 pure C110 produces zero spurious H112");

    // 2. Mode 2: Pure C110 = 0.6 and pure C220 = 0.5 must produce zero spurious H112, H222, H224
    ProjectionMatrix *C2 = create_projection_matrix(8, 1);
    ProjectionMatrix *H2 = create_projection_matrix(8, 1);
    C2->data[1][0] = 0.6;
    C2->data[5][0] = 0.5;
    solve_oz_k_space_mode2(C2, H2, 1, rho);
    double h220_expected = 0.5 / (1.0 - 0.2 * rho * 0.5);
    CHECK(fabs(H2->data[1][0] - h110_expected) < 1e-14, "Mode 2 pure C110 matches analytical OZ");
    CHECK(fabs(H2->data[2][0]) < 1e-14, "Mode 2 pure C110 produces zero spurious H112");
    CHECK(fabs(H2->data[5][0] - h220_expected) < 1e-14, "Mode 2 pure C220 matches analytical OZ");
    CHECK(fabs(H2->data[6][0]) < 1e-14, "Mode 2 pure C220 produces zero spurious H222");
    CHECK(fabs(H2->data[7][0]) < 1e-14, "Mode 2 pure C220 produces zero spurious H224");
    printf("  [Unit] Mode 1 & Mode 2 chi-mode rotational invariance verified (< 1e-14)\n");

    free_projection_matrix(C1);
    free_projection_matrix(H1);
    free_projection_matrix(C2);
    free_projection_matrix(H2);
}

static void test_generalized_hankel_and_basis(void) {
    /* 1. High-order Hankel transforms l = 6, 8, 10 roundtrip & small-x underflow safety */
    CHECK(isfinite(spherical_bessel_jl(10, 1.0e-8)) && fabs(spherical_bessel_jl(10, 1.0e-8)) < 1.0e-50,
          "j10(1e-8) underflow-safe");
    CHECK(fabs(spherical_bessel_jl(6, 0.0)) < 1.0e-15, "j6(0) == 0");

    const int n = 128;
    const double rmax = 12.8;
    HankelContext *ctx = hankel_context_create(n, rmax, 10, HANKEL_BACKEND_MATRIX);
    CHECK(ctx != NULL, "Hankel context created for max_order = 10");
    if (ctx) {
        double *f = malloc((size_t)n * sizeof(double));
        double *Fk = malloc((size_t)n * sizeof(double));
        double *fb = malloc((size_t)n * sizeof(double));
        for (int l = 6; l <= 10; l += 2) {
            double fmax = 0.0;
            for (int i = 0; i < n; i++) {
                double rv = ctx->r[i];
                f[i] = pow(rv / 2.0, (double)l) * exp(-0.5 * rv * rv);
                if (fabs(f[i]) > fmax) fmax = fabs(f[i]);
            }
            for (int i = 0; i < n; i++) f[i] /= fmax;
            CHECK(hankel_forward(ctx, l, f, Fk) == 0, "high-order hankel_forward succeeds");
            CHECK(hankel_inverse(ctx, l, Fk, fb) == 0, "high-order hankel_inverse succeeds");
            double max_err = 0.0;
            for (int i = 0; i < n; i++) {
                double e = fabs(f[i] - fb[i]);
                if (e > max_err) max_err = e;
            }
            CHECK(max_err < 1.0e-10, "high-order Hankel roundtrip error < 1e-10");
        }
        free(f);
        free(Fk);
        free(fb);
        hankel_context_free(ctx);
    }

    /* 2. Generalized even-parity NonSphericalBasis (Talbot et al. 1990: m,n <= 6, l <= 10) */
    NonSphericalBasis *b = nonspherical_basis_create(6, 10);
    CHECK(b != NULL, "NonSphericalBasis(6, 10) created");
    if (b) {
        CHECK(b->n_unique == 29 && b->n_full == 43, "Basis(6, 10) has 29 unique / 43 full channels");
        double f_in[64] = {0}, F_chi[256] = {0}, f_out[64] = {0};
        for (int u = 0; u < b->n_unique; u++) {
            f_in[u] = sin(0.7 * (double)(u + 1)) / (double)(1 + u % 5);
        }
        nonspherical_fwd_chi_point(b, f_in, F_chi);
        nonspherical_inv_chi_point(b, F_chi, f_out);
        double rt_err = 0.0;
        for (int u = 0; u < b->n_unique; u++) {
            double e = fabs(f_in[u] - f_out[u]);
            if (e > rt_err) rt_err = e;
        }
        CHECK(rt_err < 1.0e-13, "Basis(6, 10) forward->inverse chi-transform roundtrip < 1e-13");

        /* Pure isotropic C^{mm0} analytical k-space OZ test: H^{mm0} = C^{mm0} / (1 - rho*C^{mm0}/sqrt(2m+1)) */
        ProjectionMatrix *Ck = create_projection_matrix(b->n_unique, 1);
        ProjectionMatrix *Hk = create_projection_matrix(b->n_unique, 1);
        const double rho = 0.35;
        Ck->data[b->idx_000][0] = -1.2;
        Ck->data[b->idx_220][0] =  0.75;
        Ck->data[b->idx_440][0] =  0.40;
        Ck->data[b->idx_660][0] =  0.25;
        OZKSpaceDiag diag;
        CHECK(nonspherical_solve_oz_kspace(b, (const double *const *)Ck->data, Hk->data, 1, rho, 1, &diag) == 0,
              "Generalized k-space OZ solver succeeds");
        double h0_exp = -1.2 / (1.0 - rho * (-1.2));
        double h2_exp =  0.75 / (1.0 - (rho / sqrt(5.0)) * 0.75);
        double h4_exp =  0.40 / (1.0 - (rho / 3.0) * 0.40);
        double h6_exp =  0.25 / (1.0 - (rho / sqrt(13.0)) * 0.25);
        CHECK(fabs(Hk->data[b->idx_000][0] - h0_exp) < 1.0e-13, "Generalized OZ exact H000");
        CHECK(fabs(Hk->data[b->idx_220][0] - h2_exp) < 1.0e-13, "Generalized OZ exact H220");
        CHECK(fabs(Hk->data[b->idx_440][0] - h4_exp) < 1.0e-13, "Generalized OZ exact H440");
        CHECK(fabs(Hk->data[b->idx_660][0] - h6_exp) < 1.0e-13, "Generalized OZ exact H660");
        /* Ensure zero spurious l > 0 modes generated from pure l = 0 inputs */
        double max_spurious = 0.0;
        for (int u = 0; u < b->n_unique; u++) {
            if (b->channels[u].l > 0) {
                double v = fabs(Hk->data[u][0]);
                if (v > max_spurious) max_spurious = v;
            }
        }
        CHECK(max_spurious < 1.0e-13, "Generalized OZ preserves rotational symmetry (zero spurious l>0)");
        free_projection_matrix(Ck);
        free_projection_matrix(Hk);
        nonspherical_basis_free(b);
    }

    /* 3. Perram-Wertheim exact contact distance & Isihara B2/Ve analytical checks */
    CHECK(fabs(ellipsoid_perram_wertheim_contact(1.0, 0.3, -0.7, 0.2) - 1.0) < 1.0e-13,
          "Perram-Wertheim sphere limit kappa=1.0 == 1.0");
    /* End-to-end touching prolate ellipsoids (c1=c2=1, c12=1): sigma_c / b == kappa */
    CHECK(fabs(ellipsoid_perram_wertheim_contact(3.0, 1.0, 1.0, 1.0) - 3.0) < 1.0e-12,
          "Perram-Wertheim prolate end-to-end contact == a/b");
    /* Side-by-side touching prolate ellipsoids (c1=c2=0, c12=1): sigma_c / b == 1.0 */
    CHECK(fabs(ellipsoid_perram_wertheim_contact(3.0, 0.0, 0.0, 1.0) - 1.0) < 1.0e-12,
          "Perram-Wertheim prolate side-by-side contact == 1.0");
    /* Orthogonal 45-degree prolate ellipsoids (c1=1/sqrt(2), c2=-1/sqrt(2), c12=0): sqrt((kappa^2+1)/2) */
    double inv_s2 = 1.0 / sqrt(2.0);
    CHECK(fabs(ellipsoid_perram_wertheim_contact(3.0, inv_s2, -inv_s2, 0.0) - sqrt(5.0)) < 1.0e-11,
          "Perram-Wertheim orthogonal 45-deg prolate contact == sqrt(5)");
    /* Face-to-face and edge-to-edge oblate ellipsoids (kappa = 1/3, unit length a=1, diameter b=3) */
    CHECK(fabs(ellipsoid_perram_wertheim_contact(1.0 / 3.0, 1.0, 1.0, 1.0) - 1.0) < 1.0e-12,
          "Perram-Wertheim oblate face-to-face contact == 1.0");
    CHECK(fabs(ellipsoid_perram_wertheim_contact(1.0 / 3.0, 0.0, 0.0, 1.0) - 3.0) < 1.0e-12,
          "Perram-Wertheim oblate edge-to-edge contact == 3.0");
    /* Isihara prolate-oblate duality B2(kappa)/Ve == B2(1/kappa)/Ve */
    CHECK(fabs(ellipsoid_isihara_B2_over_Ve(3.0) - ellipsoid_isihara_B2_over_Ve(1.0 / 3.0)) < 1.0e-13,
          "Isihara B2/Ve prolate-oblate exact duality");
    CHECK(fabs(ellipsoid_isihara_B2_over_Ve(1.0) - 4.0) < 1.0e-13,
          "Isihara B2/Ve sphere limit == 4.0");
    printf("  [Unit] Generalized Hankel (l<=10), Basis(6,10) OZ, and Perram-Wertheim geometry verified\n");
}

int main(void) {
    printf("============================================================\n");
    printf(" Running OZE_c_solver C Unit Test Suite\n");
    printf("============================================================\n");

    test_power_of_two();
    test_sinft_double_precision();
    test_spherical_bessels();
    test_hankel_transforms();
    test_anderson_mixer();
    test_oz_chi_mode_invariance();
    test_generalized_hankel_and_basis();
    test_isotropic_closures_and_potentials();

    printf("============================================================\n");
    if (g_failures == 0) {
        printf(" ALL C UNIT TESTS PASSED!\n");
        printf("============================================================\n");
        return EXIT_SUCCESS;
    } else {
        fprintf(stderr, " %d UNIT TEST(S) FAILED!\n", g_failures);
        printf("============================================================\n");
        return EXIT_FAILURE;
    }
}
