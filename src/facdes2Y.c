/**
 * @file facdes2Y.c
 * @brief High-level interface for isotropic Ornstein-Zernike calculations (PY, HNC, RY).
 */

#include "facdes2Y.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const char *closure_prefix(int closure_id) {
    switch (closure_id) {
        case 1:  return "PY";
        case 2:  return "HNC";
        case 3:  return "RY";
        default: return "OZ";
    }
}

static int write_two_column_file(const char *output_dir, const char *filename,
                                 const double *xy_interleaved, int n) {
    char filepath[512];
    snprintf(filepath, sizeof(filepath), "%s/%s", output_dir, filename);

    FILE *fp = fopen(filepath, "w");
    if (!fp) {
        fprintf(stderr, "Error: Could not open %s for writing.\n", filepath);
        return -1;
    }

    for (int i = 0; i < n; i++) {
        fprintf(fp, "%.17lf\t%.17lf\n",
                xy_interleaved[(size_t)i * 2 + 0],
                xy_interleaved[(size_t)i * 2 + 1]);
    }
    fclose(fp);
    return 0;
}

static int interpolate_interleaved_to_gsl(const double *xy_interleaved, int n_in,
                                          const gsl_vector *x_out_vec, double *y_out) {
    if (!x_out_vec || !y_out || x_out_vec->size == 0) {
        return 0;
    }

    int n_out = (int)x_out_vec->size;
    double *xin = malloc((size_t)n_in * sizeof(double));
    double *yin = malloc((size_t)n_in * sizeof(double));
    double *xout = malloc((size_t)n_out * sizeof(double));
    if (!xin || !yin || !xout) {
        free(xin);
        free(yin);
        free(xout);
        return -1;
    }

    for (int i = 0; i < n_in; i++) {
        xin[i] = xy_interleaved[(size_t)i * 2 + 0];
        yin[i] = xy_interleaved[(size_t)i * 2 + 1];
    }
    for (int i = 0; i < n_out; i++) {
        xout[i] = gsl_vector_get(x_out_vec, (size_t)i);
    }

    int rc = interpolationFunc(xin, yin, xout, y_out, n_in, n_out);

    free(xin);
    free(yin);
    free(xout);
    return rc;
}

int solve_isotropic_oz(const IsotropicConfig *cfg,
                       const gsl_vector *k_interp, double *sk_interp_out,
                       const gsl_vector *r_interp, double *gr_interp_out) {
    if (!cfg || !is_power_of_two(cfg->nodes) || cfg->volume_factor <= 0.0 || cfg->temp <= 0.0) {
        fprintf(stderr, "Error: Invalid configuration passed to solve_isotropic_oz.\n");
        return -1;
    }

    const int nodes = cfg->nodes;
    const int ncols = 3;
    const double rmax = (cfg->rmax > 0.0) ? cfg->rmax : 40.0;
    const int nrho = (cfg->nrho > 0) ? cfg->nrho : 100;
    const double tol = (cfg->tol > 0.0) ? cfg->tol : 1.0e-4;
    const double alpha = (cfg->alpha_init > 0.0) ? cfg->alpha_init : 1.0;
    const char *out_dir = (cfg->output_dir && cfg->output_dir[0] != '\0') ? cfg->output_dir : "output";

    OZIsotropicWorkspace *ws = oz_workspace_create(nodes, ncols, rmax);
    if (!ws) {
        fprintf(stderr, "Error: Failed to allocate OZIsotropicWorkspace.\n");
        return -1;
    }
    ws->init_gamma_file = cfg->init_gamma_file;
    if (cfg->max_ng_iter > 0) {
        ws->max_ng_iter = cfg->max_ng_iter;
    }

    size_t pair_len = (size_t)nodes * 2;
    double *Sk = malloc(pair_len * sizeof(double));
    double *Gr = malloc(pair_len * sizeof(double));
    double *Gamma = malloc(pair_len * sizeof(double));
    double *FT_Cr = malloc(pair_len * sizeof(double));
    if (!Sk || !Gr || !Gamma || !FT_Cr) {
        fprintf(stderr, "Error: Failed to allocate isotropic output buffers.\n");
        free(Sk); free(Gr); free(Gamma); free(FT_Cr);
        oz_workspace_free(ws);
        return -1;
    }

    species sp1;
    sp1.diameter = 1.0;
    sp1.temperature = cfg->temp;
    sp1.lambda = cfg->lambda_a;
    sp1.temperature2 = cfg->temp2;
    sp1.lambda2 = cfg->lambda_r;
    species sp2 = sp1;

    int rc = -1;
    if (oz_init_system(ws, cfg->volume_factor, 14.0, sp1, sp2, cfg->potential_id) != 0) {
        goto cleanup;
    }

    OZThermoSummary thermo;
    memset(&thermo, 0, sizeof(thermo));
    if (oz_solve_isotropic(ws, Sk, Gr, Gamma, FT_Cr,
                           cfg->potential_id, cfg->closure_id, alpha, tol, nrho,
                           cfg->save_thermo ? &thermo : NULL) != 0) {
        goto cleanup;
    }

    if (ensure_directory_recursive(out_dir) != 0) {
        fprintf(stderr, "Error: Could not create output directory '%s'.\n", out_dir);
        goto cleanup;
    }

    const char *prefix = closure_prefix(cfg->closure_id);
    char fname[64];

    snprintf(fname, sizeof(fname), "%s_SdeK.dat", prefix);
    if (write_two_column_file(out_dir, fname, Sk, nodes) != 0) {
        goto cleanup;
    }

    snprintf(fname, sizeof(fname), "%s_GdeR.dat", prefix);
    if (write_two_column_file(out_dir, fname, Gr, nodes) != 0) {
        goto cleanup;
    }

    if (cfg->save_gamma) {
        snprintf(fname, sizeof(fname), "%s_GammaDeR.dat", prefix);
        if (write_two_column_file(out_dir, fname, Gamma, nodes) != 0) {
            goto cleanup;
        }
    }

    if (cfg->save_thermo) {
        char tpath[512];
        snprintf(tpath, sizeof(tpath), "%s/%s_thermo.dat", out_dir, prefix);
        FILE *tfp = fopen(tpath, "w");
        if (tfp) {
            fprintf(tfp, "# Thermodynamic summary for isotropic %s (potential %d)\n", prefix, cfg->potential_id);
            fprintf(tfp, "rho %.12e\n", thermo.rho);
            fprintf(tfp, "eta %.12e\n", thermo.eta);
            fprintf(tfp, "Z_virial %.12e\n", thermo.Z_virial);
            fprintf(tfp, "inv_chi_c %.12e\n", thermo.inv_chi_c);
            fprintf(tfp, "S0 %.12e\n", thermo.S0);
            fprintf(tfp, "beta_u_ex %.12e\n", thermo.beta_u_ex);
            fprintf(tfp, "beta_mu_ex_hnc %.12e\n", thermo.beta_mu_ex_hnc);
            fprintf(tfp, "g_contact %.12e\n", thermo.g_contact);
            fprintf(tfp, "ry_alpha %.12e\n", thermo.ry_alpha);
            fclose(tfp);
        }
        printf("Thermodynamics [%s]: Z_v = %.6f, 1/S(0) = %.6f, beta*u_ex = %.6f, g(sigma+) = %.6f\n",
               prefix, thermo.Z_virial, thermo.inv_chi_c, thermo.beta_u_ex, thermo.g_contact);
    }

    if (interpolate_interleaved_to_gsl(Sk, nodes, k_interp, sk_interp_out) != 0 ||
        interpolate_interleaved_to_gsl(Gr, nodes, r_interp, gr_interp_out) != 0) {
        goto cleanup;
    }

    rc = 0;

cleanup:
    free(Sk);
    free(Gr);
    free(Gamma);
    free(FT_Cr);
    oz_workspace_free(ws);
    return rc;
}

int facdes2YFunc(int nodes, int nrho, double rmax, int potentialID, int closureID,
                 double sigma1, double sigma2, double Temperature, double Temperature2,
                 double lambda_a, double lambda_r, double volumeFactor,
                 double d, double alpha, double EZ, int OutputFlag,
                 double *ykVec, double *rkVec) {
    (void)d;
    if (!ykVec || !rkVec || !is_power_of_two(nodes) || rmax <= 0.0) {
        return 1;
    }

    OZIsotropicWorkspace *ws = oz_workspace_create(nodes, 3, rmax);
    if (!ws) {
        fprintf(stderr, "Error: Memory allocation failed in facdes2YFunc.\n");
        return 1;
    }

    size_t pair_len = (size_t)nodes * 2;
    double *StructFactor = malloc(pair_len * sizeof(double));
    double *FT_Cr = malloc(pair_len * sizeof(double));
    double *Gr_data = malloc(pair_len * sizeof(double));
    double *Gamma_data = malloc(pair_len * sizeof(double));

    if (!StructFactor || !FT_Cr || !Gr_data || !Gamma_data) {
        fprintf(stderr, "Error: Memory allocation failed in facdes2YFunc.\n");
        free(StructFactor);
        free(FT_Cr);
        free(Gr_data);
        free(Gamma_data);
        oz_workspace_free(ws);
        return 1;
    }

    species sp1;
    sp1.diameter = sigma1;
    sp1.temperature = Temperature;
    sp1.lambda = lambda_a;
    sp1.temperature2 = Temperature2;
    sp1.lambda2 = lambda_r;

    species sp2 = sp1;
    sp2.diameter = sigma2;

    int rc = 1;
    if (oz_init_system(ws, volumeFactor, 14.0, sp1, sp2, potentialID) != 0) {
        goto cleanup;
    }

    if (oz_solve_isotropic(ws, StructFactor, Gr_data, Gamma_data, FT_Cr,
                           potentialID, closureID, alpha, EZ, nrho, NULL) != 0) {
        goto cleanup;
    }

    printf("\n\n");

    switch (OutputFlag) {
        case 1: // Fourier transform of direct correlation function C(k)
            for (int i = 0; i < nodes; i++) {
                rkVec[i] = FT_Cr[(size_t)i * 2 + 0];
                ykVec[i] = FT_Cr[(size_t)i * 2 + 1];
            }
            break;

        case 2: // Inverse of Structure Factor 1 / S(k)
            for (int i = 0; i < nodes; i++) {
                rkVec[i] = StructFactor[(size_t)i * 2 + 0];
                double sk = StructFactor[(size_t)i * 2 + 1];
                ykVec[i] = (fabs(sk) > 1e-15) ? (1.0 / sk) : 0.0;
            }
            break;

        case 3: // Radial distribution function g(r)
            for (int i = 0; i < nodes; i++) {
                rkVec[i] = Gr_data[(size_t)i * 2 + 0];
                ykVec[i] = Gr_data[(size_t)i * 2 + 1];
            }
            break;

        case 4: // Indirect correlation function gamma(r)
            for (int i = 0; i < nodes; i++) {
                rkVec[i] = Gamma_data[(size_t)i * 2 + 0];
                ykVec[i] = Gamma_data[(size_t)i * 2 + 1];
            }
            break;

        default: // Structure factor S(k)
            for (int i = 0; i < nodes; i++) {
                rkVec[i] = StructFactor[(size_t)i * 2 + 0];
                ykVec[i] = StructFactor[(size_t)i * 2 + 1];
            }
            break;
    }

    rc = 0;

cleanup:
    free(StructFactor);
    free(FT_Cr);
    free(Gr_data);
    free(Gamma_data);
    oz_workspace_free(ws);
    return rc;
}

static void solve_and_process(double volumeFactor, double Temperature, double Temperature2,
                              double lambda_a, double lambda_r, const gsl_vector *input_vec,
                              double *OutputVec, int potentialNumber, int nodesFacdes2Y,
                              int closureID, int outputFlag, const char *filename) {
    if (!input_vec || !OutputVec || !is_power_of_two(nodesFacdes2Y)) {
        return;
    }

    const int nodesInput = (int)input_vec->size;
    double rmax = (potentialNumber == 14 || potentialNumber == 15) ? 160.0 : 40.0;

    double *rkVec = malloc((size_t)nodesFacdes2Y * sizeof(double));
    double *ykVec = malloc((size_t)nodesFacdes2Y * sizeof(double));
    double *xOutputVec = malloc((size_t)nodesInput * sizeof(double));

    if (!rkVec || !ykVec || !xOutputVec) {
        fprintf(stderr, "Error: Memory allocation failed in solve_and_process for %s.\n", filename);
        free(rkVec);
        free(ykVec);
        free(xOutputVec);
        return;
    }

    for (int i = 0; i < nodesInput; i++) {
        xOutputVec[i] = gsl_vector_get(input_vec, (size_t)i);
        OutputVec[i] = 0.0;
    }

    if (facdes2YFunc(nodesFacdes2Y, 100, rmax, potentialNumber, closureID,
                     1.0, 1.0, Temperature, Temperature2, lambda_a, lambda_r,
                     volumeFactor, 1.0, 1.0, 1.0e-4, outputFlag, ykVec, rkVec) == 0) {
        interpolationFunc(rkVec, ykVec, xOutputVec, OutputVec, nodesFacdes2Y, nodesInput);

        if (ensure_directory_recursive("output") == 0) {
            char filepath[256];
            snprintf(filepath, sizeof(filepath), "output/%s", filename);
            FILE *outputFile = fopen(filepath, "w");
            if (outputFile) {
                for (int i = 0; i < nodesFacdes2Y; i++) {
                    fprintf(outputFile, "%.17lf\t%.17lf\n", rkVec[i], ykVec[i]);
                }
                fclose(outputFile);
            } else {
                fprintf(stderr, "Error: Could not open file %s for writing.\n", filepath);
            }
        }
    }

    free(xOutputVec);
    free(rkVec);
    free(ykVec);
}

void ck_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 2, 1, "HNC_CdeK.dat");
}

void is_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 2, 2, "HNC_FT_CdeK.dat");
}

void sk_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 2, 0, "HNC_SdeK.dat");
}

void gr_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
            const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 2, 3, "HNC_GdeR.dat");
}

void gamma_HNC(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
               const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 2, 4, "HNC_GammaDeR.dat");
}

void ck_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 1, 1, "PY_CdeK.dat");
}

void is_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 1, 2, "PY_FT_CdeK.dat");
}

void sk_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 1, 0, "PY_SdeK.dat");
}

void gr_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 1, 3, "PY_GdeR.dat");
}

void gamma_PY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
              const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 1, 4, "PY_GammaDeR.dat");
}

void ck_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 3, 1, "RY_CdeK.dat");
}

void is_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 3, 2, "RY_FT_CdeK.dat");
}

void sk_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *k, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, k, OutputVec,
                      potentialNumber, nodesFacdes2Y, 3, 0, "RY_SdeK.dat");
}

void gr_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
           const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 3, 3, "RY_GdeR.dat");
}

void gamma_RY(double volumeFactor, double Temperature, double Temperature2, double lambda_a, double lambda_r,
              const gsl_vector *r_vec, double *OutputVec, int potentialNumber, int nodesFacdes2Y) {
    solve_and_process(volumeFactor, Temperature, Temperature2, lambda_a, lambda_r, r_vec, OutputVec,
                      potentialNumber, nodesFacdes2Y, 3, 4, "RY_GammaDeR.dat");
}

int interpolationFunc(const double *xInput, const double *yInput,
                      const double *xOutput, double *yOutput,
                      int nrowsInput, int nrowsOutput) {
    if (!xInput || !yInput || !xOutput || !yOutput || nrowsInput < 3 || nrowsOutput <= 0) {
        return -1;
    }

    const size_t N = (size_t)nrowsInput;
    gsl_interp_accel *acc = gsl_interp_accel_alloc();
    gsl_spline *spline_steffen = gsl_spline_alloc(gsl_interp_steffen, N);
    if (!acc || !spline_steffen) {
        if (spline_steffen) gsl_spline_free(spline_steffen);
        if (acc) gsl_interp_accel_free(acc);
        return -1;
    }

    if (gsl_spline_init(spline_steffen, xInput, yInput, N) != GSL_SUCCESS) {
        gsl_spline_free(spline_steffen);
        gsl_interp_accel_free(acc);
        return -1;
    }

    double x_min = xInput[0];
    double x_max = xInput[N - 1];

    for (int i = 0; i < nrowsOutput; i++) {
        double x_eval = xOutput[i];
        if (x_eval < x_min) x_eval = x_min;
        if (x_eval > x_max) x_eval = x_max;
        yOutput[i] = gsl_spline_eval(spline_steffen, x_eval, acc);
    }

    gsl_spline_free(spline_steffen);
    gsl_interp_accel_free(acc);
    return 0;
}
