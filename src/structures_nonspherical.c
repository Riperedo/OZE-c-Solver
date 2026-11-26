/**
 * @file structures_nonspherical.c
 * @brief Memory management for rotational invariant ProjectionMatrix and RHNCWorkspace structures.
 */

#include "structures_nonspherical.h"
#include "math_aux.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

ProjectionMatrix *create_projection_matrix(int n_projections, int n_points) {
    if (n_projections <= 0 || n_points <= 0) {
        return NULL;
    }

    ProjectionMatrix *pm = calloc(1, sizeof(ProjectionMatrix));
    if (!pm) {
        return NULL;
    }

    pm->n_projections = n_projections;
    pm->n_points = n_points;

    pm->data = calloc((size_t)n_projections, sizeof(double *));
    pm->labels = calloc((size_t)n_projections, sizeof(char *));
    if (!pm->data || !pm->labels) {
        free_projection_matrix(pm);
        return NULL;
    }

    for (int i = 0; i < n_projections; i++) {
        pm->data[i] = calloc((size_t)n_points, sizeof(double));
        if (!pm->data[i]) {
            free_projection_matrix(pm);
            return NULL;
        }
    }

    return pm;
}

void free_projection_matrix(ProjectionMatrix *pm) {
    if (!pm) {
        return;
    }

    if (pm->data) {
        for (int i = 0; i < pm->n_projections; i++) {
            free(pm->data[i]);
        }
        free(pm->data);
    }

    if (pm->labels) {
        for (int i = 0; i < pm->n_projections; i++) {
            free(pm->labels[i]);
        }
        free(pm->labels);
    }

    free(pm);
}

void set_projection_label(ProjectionMatrix *pm, int index, const char *label) {
    if (!pm || !label || index < 0 || index >= pm->n_projections) {
        return;
    }

    size_t len = strlen(label) + 1;
    char *copy = malloc(len);
    if (!copy) {
        return;
    }
    memcpy(copy, label, len);

    free(pm->labels[index]);
    pm->labels[index] = copy;
}

RHNCWorkspace *rhnc_workspace_create(int n_projections, int n_points) {
    if (n_projections <= 0 || n_points <= 0) {
        return NULL;
    }

    RHNCWorkspace *ws = calloc(1, sizeof(RHNCWorkspace));
    if (!ws) {
        return NULL;
    }

    ws->n_projections = n_projections;
    ws->n_points = n_points;
    ws->D = calloc((size_t)n_projections, sizeof(double *));
    ws->d_eta = calloc((size_t)n_projections, sizeof(double *));
    if (!ws->D || !ws->d_eta) {
        rhnc_workspace_free(ws);
        return NULL;
    }

    for (int p = 0; p < n_projections; p++) {
        ws->D[p] = calloc((size_t)n_points, sizeof(double));
        ws->d_eta[p] = calloc((size_t)n_points, sizeof(double));
        if (!ws->D[p] || !ws->d_eta[p]) {
            rhnc_workspace_free(ws);
            return NULL;
        }
    }

    return ws;
}

void rhnc_workspace_free(RHNCWorkspace *ws) {
    if (!ws) {
        return;
    }

    if (ws->D) {
        for (int p = 0; p < ws->n_projections; p++) {
            free(ws->D[p]);
        }
        free(ws->D);
    }

    if (ws->d_eta) {
        for (int p = 0; p < ws->n_projections; p++) {
            free(ws->d_eta[p]);
        }
        free(ws->d_eta);
    }

    free(ws);
}

static double extrap_even_k0(double k0, double f0, double k1, double f1) {
    double dk2 = k1 * k1 - k0 * k0;
    if (fabs(dk2) < 1e-18) {
        return f0;
    }
    return f0 - (f1 - f0) * (k0 * k0) / dk2;
}

int write_dipolar_thermo_summary(const char *filepath, const char *label,
                                 const double *r, const double *k, int nodes,
                                 double rho, double temp, double dipole_moment, double sigma,
                                 const double *h000, const double *h112,
                                 const double *H000_k, const double *H110_k,
                                 const double *C110_k, const double *C112_k) {
    if (!filepath || !r || !k || nodes < 4 || !h000 || !h112 || !H000_k || !H110_k || !C110_k || !C112_k) {
        return -1;
    }

    double dr = r[1] - r[0];
    double beta_mu2 = (dipole_moment * dipole_moment) / temp;
    double eta = (M_PI / 6.0) * rho * (sigma * sigma * sigma);
    double y = (4.0 * M_PI / 9.0) * rho * beta_mu2;

    int i_core = 0;
    while (i_core < nodes && r[i_core] <= sigma) {
        i_core++;
    }

    double g000_contact = 1.0;
    double h112_contact = 0.0;
    if (i_core < nodes - 1) {
        double g0 = 1.0 + h000[i_core];
        double g1 = 1.0 + h000[i_core + 1];
        g000_contact = g0 + ((g1 - g0) / dr) * (sigma - r[i_core]);

        double d0 = h112[i_core];
        double d1 = h112[i_core + 1];
        h112_contact = d0 + ((d1 - d0) / dr) * (sigma - r[i_core]);
    }

    // Excess dipolar energy: beta*u_ex = -(4*pi/3) * rho * beta*mu^2 * int_sigma^inf (h112(r) / r) dr
    double int_h112 = 0.0;
    if (i_core < nodes) {
        int_h112 += 0.5 * (r[i_core] - sigma) * (h112_contact / sigma + h112[i_core] / r[i_core]);
        for (int i = i_core; i < nodes - 1; i++) {
            int_h112 += 0.5 * dr * (h112[i] / r[i] + h112[i + 1] / r[i + 1]);
        }
    }
    double beta_u_ex = -(4.0 * M_PI / 3.0) * rho * beta_mu2 * int_h112;
    double Z_virial = 1.0 + (2.0 * M_PI / 3.0) * rho * (sigma * sigma * sigma) * g000_contact + beta_u_ex;

    // Extrapolate even functions of k to k -> 0
    double S000_k0 = 1.0 + rho * H000_k[0];
    double S000_k1 = 1.0 + rho * H000_k[1];
    double S000_0 = extrap_even_k0(k[0], S000_k0, k[1], S000_k1);
    double inv_chi_c = (fabs(S000_0) > 1e-12) ? (1.0 / S000_0) : 0.0;

    double C0_k0 = C110_k[0] + 2.0 * C112_k[0];
    double C0_k1 = C110_k[1] + 2.0 * C112_k[1];
    double C1_k0 = C110_k[0] - C112_k[0];
    double C1_k1 = C110_k[1] - C112_k[1];

    double d0_0 = 1.0 - (rho / 3.0) * C0_k0;
    double d0_1 = 1.0 - (rho / 3.0) * C0_k1;
    double d1_0 = 1.0 - (rho / 3.0) * C1_k0;
    double d1_1 = 1.0 - (rho / 3.0) * C1_k1;

    double S0_0 = extrap_even_k0(k[0], (fabs(d0_0) > 1e-12) ? (1.0 / d0_0) : 1e12,
                                 k[1], (fabs(d0_1) > 1e-12) ? (1.0 / d0_1) : 1e12);
    double S1_0 = extrap_even_k0(k[0], (fabs(d1_0) > 1e-12) ? (1.0 / d1_0) : 1e12,
                                 k[1], (fabs(d1_1) > 1e-12) ? (1.0 / d1_1) : 1e12);
    double epsilon = (fabs(S0_0) > 1e-12) ? (S1_0 / S0_0) : 0.0;
    double H110_0 = extrap_even_k0(k[0], H110_k[0], k[1], H110_k[1]);
    double g_K = 1.0 + (rho / 3.0) * H110_0;

    FILE *fp = fopen(filepath, "w");
    if (!fp) {
        fprintf(stderr, "Error: Could not open %s for writing.\n", filepath);
        return -1;
    }
    fprintf(fp, "# Dipolar thermodynamic summary (%s)\n", label ? label : "DHS");
    fprintf(fp, "rho %.12e\n", rho);
    fprintf(fp, "eta %.12e\n", eta);
    fprintf(fp, "temp %.12e\n", temp);
    fprintf(fp, "dipole %.12e\n", dipole_moment);
    fprintf(fp, "y %.12e\n", y);
    fprintf(fp, "g000_contact %.12e\n", g000_contact);
    fprintf(fp, "beta_u_ex %.12e\n", beta_u_ex);
    fprintf(fp, "Z_virial %.12e\n", Z_virial);
    fprintf(fp, "S000_0 %.12e\n", S000_0);
    fprintf(fp, "inv_chi_c %.12e\n", inv_chi_c);
    fprintf(fp, "S0_0 %.12e\n", S0_0);
    fprintf(fp, "S1_0 %.12e\n", S1_0);
    fprintf(fp, "epsilon %.12e\n", epsilon);
    fprintf(fp, "g_K %.12e\n", g_K);
    fclose(fp);

    printf("Thermodynamics [%s]: Z_v = %.4f, beta*u_ex = %.4f, eps = %.3f, g_K = %.4f, g000(1+) = %.4f\n",
           label ? label : "DHS", Z_virial, beta_u_ex, epsilon, g_K, g000_contact);
    return 0;
}
