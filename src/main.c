/**
 * @file main.c
 * @brief Command-line interface and dispatcher for the OZE_c_solver Ornstein-Zernike solver.
 */

#include "facdes2Y.h"
#include "solver_ellipsoid.h"
#include "structures_nonspherical.h"
#include <gsl/gsl_vector.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void display_potential_options(void) {
    printf("\n");
    printf("=========================================================================\n");
    printf("                  POTENTIAL INTERACTION CATALOG\n");
    printf("=========================================================================\n");
    printf(" Case | Potential Name            | Characteristic Equation / Form\n");
    printf("------|---------------------------|---------------------------------------\n");
    printf("  1   | INVERSE POWER LAW (IPL)   | U = (1/T*) (sigma/r)^(lambda)\n");
    printf("  2   | TRUNCATED LENNARD-JONES   | Repulsive (LJ truncated at minimum)\n");
    printf("  3   | TRUNCATED LENNARD-JONES 2 | LJ with minimum shifted to r = sigma\n");
    printf("  4   | DOUBLE YUKAWA             | Attractive + Repulsive Yukawa\n");
    printf("  5   | ATTRACTIVE YUKAWA         | U = -(1/T*) exp[-lambda (r-sigma)]/(r/sigma)\n");
    printf("  6   | REPULSIVE YUKAWA          | U =  (1/T*) exp[-lambda (r-sigma)]/(r/sigma)\n");
    printf("  7   | HARD SPHERE (HS)          | U = infinity (r < sigma), 0 (r >= sigma)\n");
    printf("  8   | SHOULDER FUNCTION         | Square shoulder / step potential\n");
    printf("  9   | DOWN-HILL FUNCTION        | Linearly decreasing repulsive potential\n");
    printf("  10  | GAUSSIAN CORE MODEL       | U = (1/T*) exp(-(r/sigma)^2)\n");
    printf("  11  | RAMP (STEP FUNCTION)      | Linearly decreasing ramp potential\n");
    printf("  12  | STEP FUNCTION (Soft Core) | U = (1/T*) (1 - r/sigma)^n (r < sigma)\n");
    printf("  13  | HERTZIAN POTENTIAL (n=2.5)| U = (1/T*) (1 - r/sigma)^2.5 (r < sigma)\n");
    printf("  14  | DIPOLAR HARD SPHERES      | Hard Spheres + Point Dipole (MSA/LHNC/QHNC/RHNC)\n");
    printf("  15  | DHS EXTENDED (Modes 2)    | Coupled higher rotational invariants (m,n <= 2)\n");
    printf("  16  | SOFT SHOULDER POTENTIAL   | Hard Core + 0.5*(1/T*)*(1 - tanh(alpha*(r - lambda)))\n");
    printf("  17  | HARD ELLIPSOIDS (UNIAXIAL)| Generalized non-spherical PY/HNC (m,n <= 6, l <= 10)\n");
    printf("-------------------------------------------------------------------------\n\n");
    printf("Example usage: ./build/facdes_solver --closure HNC --potential 13 ...\n\n");
}

static void print_usage(const char *prog_name) {
    fprintf(stderr, "\nUsage: %s [OPTION] [VALUE] ...\n\n", prog_name);
    fprintf(stderr, "Solves the Ornstein-Zernike Equation to calculate structure factor S(k) and radial distribution g(r).\n\n");
    fprintf(stderr, "Required options:\n");
    fprintf(stderr, "  --closure   <HNC|RY|PY|MSA|LHNC|RLHNC|QHNC|RHNC>  Thermodynamic closure relation.\n");
    fprintf(stderr, "  --potential <int>                                 Interaction potential ID (1 to 17).\n");
    fprintf(stderr, "  --volfactor <double>                              Packing fraction eta (e.g. 0.1, 0.4).\n");
    fprintf(stderr, "  --temp      <double>                              Reduced temperature T* (e.g. 1.0; optional for potential 17).\n");
    fprintf(stderr, "  --nodes     <int>                                 Internal radial nodes (power of 2 for isotropic).\n");
    fprintf(stderr, "  --knodes    <int>                                 Number of Fourier output nodes (optional for non-spherical).\n");
    fprintf(stderr, "\nOptional parameters:\n");
    fprintf(stderr, "  --temp2          <double>     Secondary temperature T2* / shoulder width (default: 1.0).\n");
    fprintf(stderr, "  --lambda_a       <double>     Attractive / potential range parameter (default: 0.0).\n");
    fprintf(stderr, "  --lambda_r       <double>     Repulsive / screening parameter (default: 0.0).\n");
    fprintf(stderr, "  --dipole         <double>     Reduced dipole moment mu* (required for potentials 14 and 15).\n");
    fprintf(stderr, "  --aspect-ratio   <double>     Ellipsoid aspect ratio a/b (>1 prolate, <1 oblate; potential 17).\n");
    fprintf(stderr, "  --rho-cp         <double>     Reduced density rho/rho_cp = rho*a*b^2/sqrt(2) (potential 17).\n");
    fprintf(stderr, "  --mmax           <int>        Max even molecular harmonic rank m,n (2,4,6; default 6; potential 17).\n");
    fprintf(stderr, "  --lmax           <int>        Max even intermolecular harmonic rank l (default min(2*mmax,10); pot 17).\n");
    fprintf(stderr, "  --quad-theta     <int>        Gauss-Legendre nodes on cos(theta) in (0,1) (default 32; potential 17).\n");
    fprintf(stderr, "  --quad-phi       <int>        Azimuthal nodes on phi_12 in (0,pi) (default 48; potential 17).\n");
    fprintf(stderr, "  --rho-steps      <int>        Number of density continuation stages (potential 17).\n");
    fprintf(stderr, "  --rmax           <double>     Maximum radial domain cutoff r_max (default: 15.0 dipolar / 40.0 isotropic).\n");
    fprintf(stderr, "  --output-dir, --out <dir>     Output directory for all generated files (default: output).\n");
    fprintf(stderr, "  --temp-start     <double>     Initial high temperature for continuation annealing ramp.\n");
    fprintf(stderr, "  --temp-steps     <int>        Number of intermediate continuation stages (default: 10).\n");
    fprintf(stderr, "  --ramp                        Enable automated geometric temperature continuation ramp.\n");
    fprintf(stderr, "  --init-sk        <string>     Input .dat file with prior S(k) (k, S000, S110, S112) for Mode 1 warm-start.\n");
    fprintf(stderr, "  --init-gamma     <string>     Input .dat file with prior gamma(r) for isotropic warm-start.\n");
    fprintf(stderr, "  --gamma, --save-gamma         Save indirect correlation function gamma(r) profiles.\n");
    fprintf(stderr, "  --thermo                      Compute and export thermodynamic summary (*_thermo.dat).\n");
    fprintf(stderr, "  --kmax           <double>     Maximum k for interpolated Fourier grid (default: 15*pi ~ 47.1239).\n");
    fprintf(stderr, "  --tol            <double>     Convergence tolerance override (default: 1e-4 isotropic / 1e-6 dipolar).\n");
    fprintf(stderr, "  --max-iter       <int>        Maximum iterations override.\n");
    fprintf(stderr, "  --mix            <double>     Mixing/damping factor alpha for dipolar solvers (0 < alpha <= 1).\n");
    fprintf(stderr, "  --hs-ref         <py|vw>      Hard-sphere reference model: Percus-Yevick (py) or Verlet-Weis (vw).\n");
    fprintf(stderr, "  --fast-hankel                 Use O(N log N) Fries-Patey DST Hankel backend (requires power-of-2 nodes).\n");
    fprintf(stderr, "  --help-potential <int>        Display detailed help for a specific potential ID.\n");
    fprintf(stderr, "\nExamples:\n");
    fprintf(stderr, "  Spherical (Hertzian):  %s --closure HNC --potential 13 --volfactor 0.3 --temp 1.0 --nodes 4096 --knodes 1024\n", prog_name);
    fprintf(stderr, "  Dipolar (RHNC):        %s --closure RHNC --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.6583 --nodes 4096 --rmax 30.0\n\n", prog_name);
}

static void print_potential_help(int potentialID) {
    printf("\n");
    printf("=========================================================================\n");
    printf("                  DETAILED HELP FOR POTENTIAL ID: %d\n", potentialID);
    printf("=========================================================================\n");

    switch (potentialID) {
        case 1:
            printf("Potential: INVERSE POWER LAW (IPL)\n");
            printf("Equation: beta*U = (1/T*) (sigma/r)^lambda\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 1 --volfactor 0.2 --temp 1.0 --lambda_a 12.0 --nodes 4096 --knodes 1024\n");
            break;
        case 2:
        case 3:
            printf("Potential: TRUNCATED LENNARD-JONES (Type 1 or 2)\n");
            printf("Equation: Truncated/shifted Lennard-Jones\n");
            printf("Required arguments: --volfactor, --temp, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 2 --volfactor 0.25 --temp 1.0 --nodes 4096 --knodes 1024\n");
            break;
        case 4:
            printf("Potential: DOUBLE YUKAWA\n");
            printf("Equation: Attractive + Repulsive Yukawa\n");
            printf("Required arguments: --volfactor, --temp, --temp2, --lambda_a, --lambda_r, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 4 --volfactor 0.2 --temp 1.0 --temp2 0.5 --lambda_a 1.8 --lambda_r 5.0 --nodes 4096 --knodes 1024\n");
            break;
        case 5:
            printf("Potential: ATTRACTIVE YUKAWA\n");
            printf("Equation: beta*U = -(1/T*) exp[-lambda (r-sigma)] / (r/sigma)\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 5 --volfactor 0.2 --temp 1.0 --lambda_a 1.8 --nodes 4096 --knodes 1024\n");
            break;
        case 6:
            printf("Potential: REPULSIVE YUKAWA\n");
            printf("Equation: beta*U = (1/T*) exp[-lambda (r-sigma)] / (r/sigma)\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 6 --volfactor 0.2 --temp 1.0 --lambda_a 1.8 --nodes 4096 --knodes 1024\n");
            break;
        case 7:
            printf("Potential: HARD SPHERE (HS)\n");
            printf("Equation: U = infinity (r < sigma), 0 (r >= sigma)\n");
            printf("Required arguments: --volfactor, --temp (e.g. 1.0), --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure PY --potential 7 --volfactor 0.4 --temp 1.0 --nodes 4096 --knodes 1024\n");
            break;
        case 8:
            printf("Potential: SQUARE SHOULDER (Step Potential)\n");
            printf("Equation: beta*U = (1/T*) * lambda for sigma <= r <= T2\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --temp2, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 8 --volfactor 0.3 --temp 1.0 --lambda_a 0.5 --temp2 1.5 --nodes 4096 --knodes 1024\n");
            break;
        case 9:
            printf("Potential: DOWN-HILL FUNCTION\n");
            printf("Equation: Linearly decreasing repulsive potential for sigma <= r <= T2\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --temp2, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 9 --volfactor 0.3 --temp 1.0 --lambda_a 0.5 --temp2 1.5 --nodes 4096 --knodes 1024\n");
            break;
        case 10:
            printf("Potential: GAUSSIAN CORE MODEL\n");
            printf("Equation: beta*U = (1/T*) exp(-(r/sigma)^2)\n");
            printf("Required arguments: --volfactor, --temp, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 10 --volfactor 0.5 --temp 1.0 --nodes 4096 --knodes 1024\n");
            break;
        case 11:
            printf("Potential: LINEAR RAMP\n");
            printf("Equation: Linearly decreasing ramp for sigma <= r <= 1.56*sigma\n");
            printf("Required arguments: --volfactor, --temp, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 11 --volfactor 0.3 --temp 1.0 --nodes 4096 --knodes 1024\n");
            break;
        case 12:
            printf("Potential: STEP FUNCTION (Soft Core)\n");
            printf("Equation: beta*U = (1/T*) (1 - r/sigma)^n for r < sigma\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 12 --volfactor 0.3 --temp 1.0 --lambda_a 2.0 --nodes 4096 --knodes 1024\n");
            break;
        case 13:
            printf("Potential: HERTZIAN POTENTIAL (n=2.5)\n");
            printf("Equation: beta*U = (1/T*) (1 - r/sigma)^2.5 for r < sigma\n");
            printf("Required arguments: --volfactor, --temp, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 13 --volfactor 0.3 --temp 1.0 --nodes 4096 --knodes 1024\n");
            break;
        case 14:
            printf("Potential: DIPOLAR HARD SPHERES (Mode 1: 000, 110, 112)\n");
            printf("Supported closures: MSA, LHNC, QHNC, RHNC\n");
            printf("Required arguments: --volfactor, --temp, --dipole, --nodes\n");
            printf("Optional flags: --rmax, --ramp, --temp-start, --temp-steps, --init-sk, --hs-ref, --output-dir, --save-gamma, --fast-hankel\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure RHNC --potential 14 --volfactor 0.418879 --temp 1.0 --dipole 1.6583 --nodes 4096 --rmax 30.0\n");
            break;
        case 15:
            printf("Potential: DHS EXTENDED (Mode 2: 8 projections, m,n <= 2)\n");
            printf("Supported closures: MSA, RLHNC/LHNC, QHNC, RHNC\n");
            printf("Required arguments: --volfactor, --temp, --dipole, --nodes\n");
            printf("Optional flags: --rmax, --ramp, --temp-start, --temp-steps, --hs-ref, --output-dir, --save-gamma, --fast-hankel\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure QHNC --potential 15 --volfactor 0.418879 --temp 1.0 --dipole 1.4142 --nodes 2048 --rmax 15.0\n");
            break;
        case 16:
            printf("Potential: SOFT SHOULDER POTENTIAL\n");
            printf("Equation: Hard core (r < sigma) + 0.5*(1/T*)*(1 - tanh(alpha*(r - lambda))) for r >= sigma\n");
            printf("Required arguments: --volfactor, --temp, --lambda_a, --lambda_r, --nodes, --knodes\n");
            printf("Example:\n");
            printf("./build/facdes_solver --closure HNC --potential 16 --volfactor 0.2 --temp 1.0 --lambda_a 2.0 --lambda_r 5.0 --nodes 2048 --knodes 1024\n");
            break;
        case 17:
            printf("Potential: HARD ELLIPSOIDS OF REVOLUTION (Talbot, Perera & Patey 1990)\n");
            printf("Equation: Exact Perram-Wertheim hard core u = inf (r < sigma_c(Omega)), 0 outside\n");
            printf("Supported closures: PY, HNC\n");
            printf("Required arguments: --closure <PY|HNC>, --aspect-ratio <a/b>, and either --rho-cp <rho/rho_cp> or --volfactor <eta>\n");
            printf("Optional flags: --mmax <2|4|6>, --lmax <even>, --nodes <N>, --rmax <rmax/z>, --quad-theta <nq>, --quad-phi <np>, --ramp, --rho-steps <S>, --init-gamma <file>, --save-gamma, --thermo, --output-dir <dir>\n");
            printf("Example (Talbot et al. 1990 Fig. 2, prolate a/b=3, rho/rho_cp=0.5):\n");
            printf("./build/facdes_solver --closure HNC --potential 17 --aspect-ratio 3.0 --rho-cp 0.5 --nodes 1024 --thermo\n");
            break;
        default:
            printf("Potential ID %d does not have detailed help documentation.\n", potentialID);
            printf("Valid potential IDs are 1 through 17.\n");
            break;
    }
    printf("=========================================================================\n\n");
}

int main(int argc, char *argv[]) {
    if (argc < 2) {
        printf("Usage: %s --closure [HNC|RY|PY|MSA|LHNC|RLHNC|QHNC|RHNC] --potential [ID] --volfactor [...] ...\n", argv[0]);
        display_potential_options();
        return EXIT_FAILURE;
    }

    const char *closure_str = NULL;
    int potentialNumber = -1;
    double volumeFactor = -1.0;
    double Temperature = -1.0;
    int nodesFacdes2Y = -1;
    int k_nodes = -1;

    double Temperature2 = 1.0;
    double lambda_a = 0.0;
    double lambda_r = 0.0;
    double dipole_moment = 0.0;
    double aspect_ratio = -1.0;
    double rho_cp_frac = -1.0;
    int mmax_val = 6;
    int lmax_val = -1;
    int quad_theta_val = 32;
    int quad_phi_val = 48;
    int rho_steps_val = -1;
    double rmax_val = 0.0;
    int rmax_set = 0;
    double temp_start = -1.0;
    int temp_steps = 10;
    int use_ramp = 0;
    const char *init_sk_file = NULL;
    const char *init_gamma_file = NULL;
    int save_gamma = 0;
    int save_thermo = 0;
    const char *output_dir_str = "output";
    double k_max_val = 15.0 * M_PI;
    double tol_val = -1.0;
    int max_iter_val = -1;
    double mix_alpha_val = -1.0;
    int hs_ref_set = 0;
    HSReferenceModel hs_ref_val = HS_REF_PY;
    HankelBackend hankel_backend = HANKEL_BACKEND_MATRIX;

    for (int i = 1; i < argc; i++) {
        if (strcmp(argv[i], "--closure") == 0 && i + 1 < argc) {
            closure_str = argv[++i];
        } else if (strcmp(argv[i], "--potential") == 0 && i + 1 < argc) {
            potentialNumber = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--help-potential") == 0 && i + 1 < argc) {
            print_potential_help(atoi(argv[++i]));
            return EXIT_SUCCESS;
        } else if (strcmp(argv[i], "--volfactor") == 0 && i + 1 < argc) {
            volumeFactor = atof(argv[++i]);
        } else if (strcmp(argv[i], "--temp") == 0 && i + 1 < argc) {
            Temperature = atof(argv[++i]);
        } else if (strcmp(argv[i], "--temp2") == 0 && i + 1 < argc) {
            Temperature2 = atof(argv[++i]);
        } else if (strcmp(argv[i], "--lambda_a") == 0 && i + 1 < argc) {
            lambda_a = atof(argv[++i]);
        } else if (strcmp(argv[i], "--lambda_r") == 0 && i + 1 < argc) {
            lambda_r = atof(argv[++i]);
        } else if (strcmp(argv[i], "--dipole") == 0 && i + 1 < argc) {
            dipole_moment = atof(argv[++i]);
        } else if ((strcmp(argv[i], "--aspect-ratio") == 0 || strcmp(argv[i], "--kappa") == 0) && i + 1 < argc) {
            aspect_ratio = atof(argv[++i]);
        } else if (strcmp(argv[i], "--rho-cp") == 0 && i + 1 < argc) {
            rho_cp_frac = atof(argv[++i]);
        } else if (strcmp(argv[i], "--mmax") == 0 && i + 1 < argc) {
            mmax_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--lmax") == 0 && i + 1 < argc) {
            lmax_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--quad-theta") == 0 && i + 1 < argc) {
            quad_theta_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--quad-phi") == 0 && i + 1 < argc) {
            quad_phi_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--rho-steps") == 0 && i + 1 < argc) {
            rho_steps_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--rmax") == 0 && i + 1 < argc) {
            rmax_val = atof(argv[++i]);
            rmax_set = 1;
        } else if ((strcmp(argv[i], "--output-dir") == 0 || strcmp(argv[i], "--out") == 0) && i + 1 < argc) {
            output_dir_str = argv[++i];
        } else if (strcmp(argv[i], "--temp-start") == 0 && i + 1 < argc) {
            temp_start = atof(argv[++i]);
        } else if (strcmp(argv[i], "--temp-steps") == 0 && i + 1 < argc) {
            temp_steps = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--ramp") == 0) {
            use_ramp = 1;
        } else if (strcmp(argv[i], "--init-sk") == 0 && i + 1 < argc) {
            init_sk_file = argv[++i];
        } else if ((strcmp(argv[i], "--init-gamma") == 0 || strcmp(argv[i], "--gamma-init") == 0) && i + 1 < argc) {
            init_gamma_file = argv[++i];
        } else if (strcmp(argv[i], "--gamma") == 0 || strcmp(argv[i], "--save-gamma") == 0) {
            save_gamma = 1;
        } else if (strcmp(argv[i], "--thermo") == 0) {
            save_thermo = 1;
        } else if (strcmp(argv[i], "--kmax") == 0 && i + 1 < argc) {
            k_max_val = atof(argv[++i]);
        } else if (strcmp(argv[i], "--tol") == 0 && i + 1 < argc) {
            tol_val = atof(argv[++i]);
        } else if (strcmp(argv[i], "--max-iter") == 0 && i + 1 < argc) {
            max_iter_val = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--mix") == 0 && i + 1 < argc) {
            mix_alpha_val = atof(argv[++i]);
        } else if (strcmp(argv[i], "--hs-ref") == 0 && i + 1 < argc) {
            const char *ref_arg = argv[++i];
            if (strcmp(ref_arg, "py") == 0 || strcmp(ref_arg, "PY") == 0) {
                hs_ref_val = HS_REF_PY;
                hs_ref_set = 1;
            } else if (strcmp(ref_arg, "vw") == 0 || strcmp(ref_arg, "VW") == 0) {
                hs_ref_val = HS_REF_VW;
                hs_ref_set = 1;
            } else {
                fprintf(stderr, "Error: Invalid --hs-ref value '%s'. Use 'py' or 'vw'.\n", ref_arg);
                return EXIT_FAILURE;
            }
        } else if (strcmp(argv[i], "--fast-hankel") == 0) {
            hankel_backend = HANKEL_BACKEND_FAST;
        } else if (strcmp(argv[i], "--nodes") == 0 && i + 1 < argc) {
            nodesFacdes2Y = atoi(argv[++i]);
        } else if (strcmp(argv[i], "--knodes") == 0 && i + 1 < argc) {
            k_nodes = atoi(argv[++i]);
        } else if (strcmp(argv[i], "-h") == 0 || strcmp(argv[i], "--help") == 0) {
            print_usage(argv[0]);
            return EXIT_SUCCESS;
        } else {
            fprintf(stderr, "Error: Unknown or incomplete option: %s\n", argv[i]);
            print_usage(argv[0]);
            return EXIT_FAILURE;
        }
    }

    // If the user only supplied `--potential <ID>`, treat it as a potential help query
    if (argc == 3 && potentialNumber != -1 && closure_str == NULL) {
        print_potential_help(potentialNumber);
        return EXIT_SUCCESS;
    }

    // For dipolar systems (potentials 14 and 15), knodes defaults to nodesFacdes2Y
    if ((potentialNumber == 14 || potentialNumber == 15) && k_nodes == -1) {
        k_nodes = nodesFacdes2Y;
    }

    // Dispatch: Hard Ellipsoids of Revolution (Potential 17)
    if (potentialNumber == 17) {
        if (closure_str == NULL) {
            print_potential_help(17);
            return EXIT_FAILURE;
        }
        EllipsoidClosure eclosure;
        if (strcmp(closure_str, "PY") == 0 || strcmp(closure_str, "py") == 0) {
            eclosure = ELLIPSOID_CLOSURE_PY;
        } else if (strcmp(closure_str, "HNC") == 0 || strcmp(closure_str, "hnc") == 0) {
            eclosure = ELLIPSOID_CLOSURE_HNC;
        } else {
            fprintf(stderr, "Error: Invalid closure ('%s') for hard ellipsoids (potential 17). Use PY or HNC.\n",
                    closure_str);
            return EXIT_FAILURE;
        }
        if (aspect_ratio <= 0.0) {
            fprintf(stderr, "Error: For potential 17, --aspect-ratio <a/b> must be > 0.\n");
            print_potential_help(17);
            return EXIT_FAILURE;
        }
        double eff_rho_cp = rho_cp_frac;
        if (eff_rho_cp <= 0.0) {
            if (volumeFactor > 0.0) {
                eff_rho_cp = volumeFactor * (3.0 * M_SQRT2 / M_PI);
            } else {
                fprintf(stderr, "Error: For potential 17, specify either --rho-cp <rho/rho_cp> or --volfactor <eta>.\n");
                return EXIT_FAILURE;
            }
        }
        int eff_nodes = (nodesFacdes2Y > 1) ? nodesFacdes2Y : 1024;
        if (rmax_set && rmax_val <= 0.0) {
            fprintf(stderr, "Error: --rmax must be > 0 (got %.6g).\n", rmax_val);
            return EXIT_FAILURE;
        }
        if (mix_alpha_val > 1.0) {
            fprintf(stderr, "Error: --mix must be in (0, 1] (got %.6g).\n", mix_alpha_val);
            return EXIT_FAILURE;
        }

        EllipsoidSolverConfig ecfg;
        memset(&ecfg, 0, sizeof(ecfg));
        ecfg.closure = eclosure;
        ecfg.aspect_ratio = aspect_ratio;
        ecfg.rho_cp_frac = eff_rho_cp;
        ecfg.m_max = mmax_val;
        ecfg.l_max = lmax_val;
        ecfg.nodes = eff_nodes;
        ecfg.rmax = rmax_set ? rmax_val : -1.0;
        ecfg.quad_theta_half = quad_theta_val;
        ecfg.quad_phi = quad_phi_val;
        ecfg.ramp_steps = rho_steps_val;
        ecfg.use_ramp = use_ramp;
        ecfg.init_eta_file = init_gamma_file;
        ecfg.output_dir = output_dir_str;
        ecfg.save_gamma = save_gamma;
        ecfg.save_thermo = save_thermo;
        ecfg.tol = tol_val;
        ecfg.max_iter = max_iter_val;
        ecfg.mix_alpha = mix_alpha_val;

        int rc = solver_ellipsoid_run(&ecfg);
        return (rc == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    // Validate presence of required arguments
    if (closure_str == NULL || potentialNumber == -1 || volumeFactor < 0.0 ||
        Temperature < 0.0 || nodesFacdes2Y == -1 || k_nodes == -1) {
        if (potentialNumber != -1) {
            print_potential_help(potentialNumber);
            return EXIT_FAILURE;
        }
        fprintf(stderr, "Error: Missing required arguments.\n");
        print_usage(argv[0]);
        return EXIT_FAILURE;
    }

    // Validate physical and numerical parameter ranges
    if (volumeFactor <= 0.0) {
        fprintf(stderr, "Error: --volfactor must be > 0 (got %.6g).\n", volumeFactor);
        return EXIT_FAILURE;
    }
    if (Temperature <= 0.0) {
        fprintf(stderr, "Error: --temp must be > 0 (got %.6g).\n", Temperature);
        return EXIT_FAILURE;
    }
    if (nodesFacdes2Y <= 1 || k_nodes <= 1) {
        fprintf(stderr, "Error: --nodes and --knodes must be > 1.\n");
        return EXIT_FAILURE;
    }
    if (rmax_set && rmax_val <= 0.0) {
        fprintf(stderr, "Error: --rmax must be > 0 (got %.6g).\n", rmax_val);
        return EXIT_FAILURE;
    }
    if (k_max_val <= 0.0) {
        fprintf(stderr, "Error: --kmax must be > 0 (got %.6g).\n", k_max_val);
        return EXIT_FAILURE;
    }
    if (mix_alpha_val > 1.0) {
        fprintf(stderr, "Error: --mix must be in (0, 1] (got %.6g).\n", mix_alpha_val);
        return EXIT_FAILURE;
    }

    // Dispatch: Dipolar Mode 1 (Potential 14) or Extended Mode 2 (Potential 15)
    if (potentialNumber == 14 || potentialNumber == 15) {
        if (dipole_moment <= 0.0) {
            fprintf(stderr, "Error: For potential %d, --dipole must be > 0.\n", potentialNumber);
            return EXIT_FAILURE;
        }

        int closure_id_int = -1;
        if (strcmp(closure_str, "MSA") == 0 || strcmp(closure_str, "0") == 0) {
            closure_id_int = 0;
        } else if (strcmp(closure_str, "LHNC") == 0 || strcmp(closure_str, "RLHNC") == 0 ||
                   strcmp(closure_str, "HNC") == 0 || strcmp(closure_str, "1") == 0) {
            closure_id_int = 1;
        } else if (strcmp(closure_str, "QHNC") == 0 || strcmp(closure_str, "2") == 0) {
            closure_id_int = 2;
        } else if (strcmp(closure_str, "RHNC") == 0 || strcmp(closure_str, "3") == 0) {
            closure_id_int = 3;
        } else if (strcmp(closure_str, "RY") == 0) {
            fprintf(stderr, "Warning: RY is not implemented for Dipolar fluids yet. Using LHNC.\n");
            closure_id_int = 1;
        } else {
            fprintf(stderr, "Error: Invalid closure ('%s') for dipolar potential %d. Use MSA, LHNC/RLHNC, QHNC, or RHNC.\n",
                    closure_str, potentialNumber);
            return EXIT_FAILURE;
        }

        if (use_ramp && temp_start <= 0.0) {
            temp_start = (Temperature < 2.0) ? 5.0 : (Temperature * 2.0);
        }

        DipolarSolverConfig dcfg;
        memset(&dcfg, 0, sizeof(dcfg));
        dcfg.closure_id = closure_id_int;
        dcfg.temp = Temperature;
        dcfg.rho = 6.0 * volumeFactor / M_PI;
        dcfg.dipole_moment = dipole_moment;
        dcfg.nodes = nodesFacdes2Y;
        dcfg.rmax = rmax_set ? rmax_val : 15.0;
        dcfg.output_dir = output_dir_str;
        dcfg.temp_start = temp_start;
        dcfg.ramp_steps = temp_steps;
        dcfg.init_sk_file = init_sk_file;
        dcfg.save_gamma = save_gamma;
        dcfg.save_thermo = save_thermo;
        dcfg.tol = tol_val;
        dcfg.max_iter = max_iter_val;
        dcfg.mix_alpha = mix_alpha_val;
        dcfg.hs_ref = hs_ref_set ? hs_ref_val
                    : ((potentialNumber == 15) ? HS_REF_VW : HS_REF_PY);
        dcfg.hankel_backend = hankel_backend;

        int rc = (potentialNumber == 14) ? solver_dipolar_run(&dcfg) : solver_mode2_run(&dcfg);
        return (rc == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
    }

    // Dispatch: Isotropic radial OZ solver (Potentials 1..13, 16)
    int closure_id_iso = -1;
    if (strcmp(closure_str, "PY") == 0) {
        closure_id_iso = 1;
    } else if (strcmp(closure_str, "HNC") == 0) {
        closure_id_iso = 2;
    } else if (strcmp(closure_str, "RY") == 0) {
        closure_id_iso = 3;
    } else {
        fprintf(stderr, "Error: Invalid closure ('%s'). Use 'HNC', 'RY', or 'PY'.\n", closure_str);
        return EXIT_FAILURE;
    }

    if (!is_power_of_two(nodesFacdes2Y)) {
        fprintf(stderr, "Error: Isotropic FFT solver requires --nodes to be a power of 2 (e.g. 512, 1024, 2048, 4096); got %d.\n",
                nodesFacdes2Y);
        return EXIT_FAILURE;
    }

    gsl_vector *k_vec = gsl_vector_alloc((size_t)k_nodes);
    gsl_vector *r_vec = gsl_vector_alloc((size_t)k_nodes);
    double *sk_output = malloc((size_t)k_nodes * sizeof(double));
    double *gr_output = malloc((size_t)k_nodes * sizeof(double));
    if (!k_vec || !r_vec || !sk_output || !gr_output) {
        fprintf(stderr, "Error: Memory allocation failure in main.\n");
        if (k_vec) gsl_vector_free(k_vec);
        if (r_vec) gsl_vector_free(r_vec);
        free(sk_output);
        free(gr_output);
        return EXIT_FAILURE;
    }

    double k_min = k_max_val / (double)k_nodes;
    double dk = (k_max_val - k_min) / (double)(k_nodes - 1);
    for (int i = 0; i < k_nodes; i++) {
        gsl_vector_set(k_vec, (size_t)i, k_min + (double)i * dk);
    }

    double r_min = 0.01;
    double r_max_interp = rmax_set ? rmax_val : 10.0;
    double dr_interp = (r_max_interp - r_min) / (double)(k_nodes - 1);
    for (int i = 0; i < k_nodes; i++) {
        gsl_vector_set(r_vec, (size_t)i, r_min + (double)i * dr_interp);
    }

    printf("Starting single-pass isotropic calculation...\n");
    printf("Closure: %s, Potential: %d, phi: %.4f, T*: %.4f, N_nodes: %d, N_k: %d, r_max: %.2f\n",
           closure_str, potentialNumber, volumeFactor, Temperature,
           nodesFacdes2Y, k_nodes, rmax_set ? rmax_val : 40.0);
    if (init_gamma_file != NULL) {
        printf("Warm-start gamma seed: %s\n", init_gamma_file);
    }

    IsotropicConfig icfg;
    memset(&icfg, 0, sizeof(icfg));
    icfg.closure_id = closure_id_iso;
    icfg.potential_id = potentialNumber;
    icfg.volume_factor = volumeFactor;
    icfg.temp = Temperature;
    icfg.temp2 = Temperature2;
    icfg.lambda_a = lambda_a;
    icfg.lambda_r = lambda_r;
    icfg.nodes = nodesFacdes2Y;
    icfg.rmax = rmax_set ? rmax_val : 40.0;
    icfg.nrho = 100;
    icfg.tol = (tol_val > 0.0) ? tol_val : 1.0e-4;
    icfg.max_ng_iter = (max_iter_val > 0) ? max_iter_val : 5000;
    icfg.alpha_init = 1.0;
    icfg.save_gamma = save_gamma;
    icfg.save_thermo = save_thermo;
    icfg.output_dir = output_dir_str;
    icfg.init_gamma_file = init_gamma_file;

    int rc = solve_isotropic_oz(&icfg, k_vec, sk_output, r_vec, gr_output);

    free(sk_output);
    free(gr_output);
    gsl_vector_free(k_vec);
    gsl_vector_free(r_vec);

    return (rc == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
