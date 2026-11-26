#!/usr/bin/env python3
"""
Benchmark Execution and Figure Generation Script for Mode 2 Dipolar Hard Spheres.
Validates the C-based OZE solver against digitized data from:
  1. Fries & Patey (1985), J. Chem. Phys. 82, 429 (Figures 1-5)
  2. Weis & Levesque (1993), Phys. Rev. E 48, 3728 (Figure 2)
"""

import os
import subprocess
import numpy as np
import matplotlib.pyplot as plt
from matplotlib import rcParams

# Matplotlib styling for academic publication
rcParams['font.family'] = 'serif'
rcParams['font.size'] = 11
rcParams['axes.labelsize'] = 12
rcParams['axes.titlesize'] = 13
rcParams['xtick.labelsize'] = 11
rcParams['ytick.labelsize'] = 11
rcParams['legend.fontsize'] = 10
rcParams['figure.titlesize'] = 14
rcParams['lines.linewidth'] = 2.0
rcParams['lines.markersize'] = 6
rcParams['grid.alpha'] = 0.4
rcParams['grid.linestyle'] = '--'

BASE_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), "../../.."))
BIN_PATH = os.path.join(BASE_DIR, "build/facdes_solver")
OUT_DIR = os.path.join(BASE_DIR, "reports/mode2_benchmark/figures")
DATA_DIR = os.path.join(BASE_DIR, "output")

os.makedirs(OUT_DIR, exist_ok=True)
os.makedirs(DATA_DIR, exist_ok=True)

def run_solver(closure, volfactor, temp, dipole, nodes=1024, rmax=20.48, out_subdir=""):
    target_out = os.path.join(DATA_DIR, out_subdir) if out_subdir else DATA_DIR
    os.makedirs(target_out, exist_ok=True)
    cmd = [
        BIN_PATH,
        "--potential", "15",
        "--closure", closure,
        "--volfactor", f"{volfactor:.6f}",
        "--temp", f"{temp:.6f}",
        "--dipole", f"{dipole:.8f}",
        "--nodes", str(nodes),
        "--rmax", f"{rmax:.4f}",
        "--out", target_out
    ]
    print(f"Running: {' '.join(cmd)}")
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if res.returncode != 0:
        print(f"Error running solver for {closure}:\n{res.stderr}")
        raise RuntimeError(f"Solver failed for {closure}")
    print(f"  Completed {closure} -> {target_out}")

def load_r_profiles(filepath):
    # Columns: r, g000, h110, h112, h022, h202, h220, h222, h224
    data = np.loadtxt(filepath)
    return {
        "r": data[:, 0],
        "g000": data[:, 1],
        "h110": data[:, 2],
        "h112": data[:, 3],
        "h022": data[:, 4],
        "h202": data[:, 5],
        "h220": data[:, 6],
        "h222": data[:, 7],
        "h224": data[:, 8],
    }

def load_k_profiles(filepath):
    # Columns: k, S000, S110, S112, S022, S202, S220, S222, S224
    data = np.loadtxt(filepath)
    return {
        "k": data[:, 0],
        "S000": data[:, 1],
        "S110": data[:, 2],
        "S112": data[:, 3],
        "S022": data[:, 4],
        "S202": data[:, 5],
        "S220": data[:, 6],
        "S222": data[:, 7],
        "S224": data[:, 8],
    }

def load_ref_data(rel_path):
    full_path = os.path.join(BASE_DIR, rel_path)
    if not os.path.exists(full_path):
        print(f"Warning: Reference file {full_path} not found.")
        return None, None
    xs, ys = [], []
    with open(full_path, "r") as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            parts = line.split()
            try:
                if len(parts) >= 2:
                    x = float(parts[0])
                    y = float(parts[1])
                    xs.append(x)
                    ys.append(y)
            except ValueError:
                continue
    if not xs:
        return None, None
    return np.array(xs), np.array(ys)


def run_all_simulations():
    # State Point 1: rho* = 0.8, mu*^2 = 2.75 (Fries & Patey Fig 1)
    # eta = 0.8 * pi / 6 = 0.41887902047863906, mu* = sqrt(2.75) = 1.6583123951777
    eta = 0.8 * np.pi / 6.0
    mu275 = np.sqrt(2.75)
    mu200 = np.sqrt(2.00)

    for clos in ["RHNC", "QHNC", "RLHNC", "MSA"]:
        run_solver(clos, eta, 1.0, mu275, nodes=1024, rmax=20.48, out_subdir=f"rho08_mu275_{clos}")

    # State Point 2: rho* = 0.8, mu*^2 = 2.00 (Fries & Patey Figs 2, 3, 4, 5 and Weis & Levesque Fig 2)
    for clos in ["RHNC", "QHNC", "RLHNC", "MSA"]:
        run_solver(clos, eta, 1.0, mu200, nodes=1024, rmax=20.48, out_subdir=f"rho08_mu200_{clos}")

def extrapolate_contact(r_arr, g_arr):
    mask = (r_arr > 1.0) & (r_arr <= 1.4)
    r_sub = r_arr[mask]
    g_sub = g_arr[mask]
    if len(r_sub) < 3:
        return r_sub, g_sub
    # Fit quadratic to first 4 points outside core to extrapolate to r=1.00
    poly = np.polyfit(r_sub[:4], g_sub[:4], deg=2)
    r_dense = np.linspace(1.0001, r_sub[-1], 200)
    g_dense = np.interp(r_dense, r_sub, g_sub)
    g_dense[r_dense < r_sub[0]] = np.polyval(poly, r_dense[r_dense < r_sub[0]])
    return r_dense, g_dense

def plot_fig1():
    print("Generating Figure 1: g000(r) at rho*=0.8, mu*^2 = 2.75...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu275_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu275_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu275_RLHNC/mode2_r_profiles.dat"))

    # Reference MC and Literature RHNC
    r_mc_a, g_mc_a = load_ref_data("test/FriesPatey1984/Fig1/Fig1a_MonteCarlo.dat")
    r_mc_b, g_mc_b = load_ref_data("test/FriesPatey1984/Fig1/Fig1b_MonteCarlo.dat")
    r_rhnc_a, g_rhnc_a = load_ref_data("test/FriesPatey1984/Fig1/Fig1a_RHNC.dat")
    r_rhnc_b, g_rhnc_b = load_ref_data("test/FriesPatey1984/Fig1/Fig1b_RHNC.dat")
    r_hs_a, g_hs_a = load_ref_data("test/FriesPatey1984/Fig1/Fig1a_HS.dat")
    r_hs_b, g_hs_b = load_ref_data("test/FriesPatey1984/Fig1/Fig1b_HS.dat")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=300)

    # Core Region (r in [1.0, 1.4])
    if r_mc_a is not None:
        ax1.plot(r_mc_a, g_mc_a, 'ko', label='MC (Fries & Patey 1985)', fillstyle='none')
    if r_rhnc_a is not None:
        ax1.plot(r_rhnc_a, g_rhnc_a, 'k--', label='RHNC (Lit.)')
    if r_hs_a is not None:
        ax1.plot(r_hs_a, g_hs_a, 'k:', label='Pure Hard Spheres')

    r_rhnc_d, g_rhnc_d = extrapolate_contact(d_rhnc['r'], d_rhnc['g000'])
    r_qhnc_d, g_qhnc_d = extrapolate_contact(d_qhnc['r'], d_qhnc['g000'])
    r_rlhnc_d, g_rlhnc_d = extrapolate_contact(d_rlhnc['r'], d_rlhnc['g000'])

    ax1.plot(r_rhnc_d, g_rhnc_d, 'r-', label='RHNC (This Work)')
    ax1.plot(r_qhnc_d, g_qhnc_d, 'b-.', label='QHNC (This Work)')
    ax1.plot(r_rlhnc_d, g_rlhnc_d, 'g:', label='RLHNC (This Work)')

    ax1.set_xlim(1.0, 1.4)
    ax1.set_ylim(0.5, 5.2)
    ax1.set_xlabel(r'$r / \sigma$')
    ax1.set_ylabel(r'$g^{000}(r)$')
    ax1.set_title(r'(a) Core Region ($1.0 \leq r/\sigma \leq 1.4$)')
    ax1.grid(True)
    ax1.legend(frameon=True, loc='upper right')

    # Tail Region (r in [1.4, 3.5])
    if r_mc_b is not None:
        ax2.plot(r_mc_b, g_mc_b, 'ko', label='MC', fillstyle='none')
    if r_rhnc_b is not None:
        ax2.plot(r_rhnc_b, g_rhnc_b, 'k--', label='RHNC (Lit.)')
    if r_hs_b is not None:
        ax2.plot(r_hs_b, g_hs_b, 'k:', label='Pure HS')

    mask2 = (d_rhnc['r'] >= 1.4) & (d_rhnc['r'] <= 3.5)
    ax2.plot(d_rhnc['r'][mask2], d_rhnc['g000'][mask2], 'r-', label='RHNC (This Work)')
    ax2.plot(d_qhnc['r'][mask2], d_qhnc['g000'][mask2], 'b-.', label='QHNC (This Work)')
    ax2.plot(d_rlhnc['r'][mask2], d_rlhnc['g000'][mask2], 'g:', label='RLHNC (This Work)')

    ax2.set_xlim(1.4, 3.5)
    ax2.set_ylim(0.6, 1.4)
    ax2.set_xlabel(r'$r / \sigma$')
    ax2.set_ylabel(r'$g^{000}(r)$')
    ax2.set_title(r'(b) Tail Region ($1.4 \leq r/\sigma \leq 3.5$)')
    ax2.grid(True)
    ax2.legend(frameon=True, loc='upper right')

    plt.suptitle(r'Figure 1: Angle-Averaged Distribution $g^{000}(r)$ at $\rho^* = 0.8, \mu^{*2} = 2.75$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig1_g000_rho08_mu275.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig1_g000_rho08_mu275.png"), bbox_inches='tight')
    plt.close()

def plot_fig2():
    print("Generating Figure 2: g000(r) at rho*=0.8, mu*^2 = 2.00...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RLHNC/mode2_r_profiles.dat"))

    r_mc_a, g_mc_a = load_ref_data("test/FriesPatey1984/Fig2/Fig2a_MonteCarlo.dat")
    r_mc_b, g_mc_b = load_ref_data("test/FriesPatey1984/Fig2/Fig2b_MonteCarlo.dat")
    r_rhnc_a, g_rhnc_a = load_ref_data("test/FriesPatey1984/Fig2/Fig2a_RHNC.dat")
    r_rhnc_b, g_rhnc_b = load_ref_data("test/FriesPatey1984/Fig2/Fig2b_RHNC.dat")
    r_hs_a, g_hs_a = load_ref_data("test/FriesPatey1984/Fig2/Fig2a_HS.dat")
    r_hs_b, g_hs_b = load_ref_data("test/FriesPatey1984/Fig2/Fig2b_HS.dat")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=300)

    if r_mc_a is not None:
        ax1.plot(r_mc_a, g_mc_a, 'ko', label='MC (Fries & Patey 1985)', fillstyle='none')
    if r_rhnc_a is not None:
        ax1.plot(r_rhnc_a, g_rhnc_a, 'k--', label='RHNC (Lit.)')
    if r_hs_a is not None:
        ax1.plot(r_hs_a, g_hs_a, 'k:', label='Pure Hard Spheres')

    r_rhnc_d, g_rhnc_d = extrapolate_contact(d_rhnc['r'], d_rhnc['g000'])
    r_qhnc_d, g_qhnc_d = extrapolate_contact(d_qhnc['r'], d_qhnc['g000'])
    r_rlhnc_d, g_rlhnc_d = extrapolate_contact(d_rlhnc['r'], d_rlhnc['g000'])

    ax1.plot(r_rhnc_d, g_rhnc_d, 'r-', label='RHNC (This Work)')
    ax1.plot(r_qhnc_d, g_qhnc_d, 'b-.', label='QHNC (This Work)')
    ax1.plot(r_rlhnc_d, g_rlhnc_d, 'g:', label='RLHNC (This Work)')

    ax1.set_xlim(1.0, 1.4)
    ax1.set_ylim(0.5, 4.8)
    ax1.set_xlabel(r'$r / \sigma$')
    ax1.set_ylabel(r'$g^{000}(r)$')
    ax1.set_title(r'(a) Core Region ($1.0 \leq r/\sigma \leq 1.4$)')
    ax1.grid(True)
    ax1.legend(frameon=True, loc='upper right')

    if r_mc_b is not None:
        ax2.plot(r_mc_b, g_mc_b, 'ko', label='MC', fillstyle='none')
    if r_rhnc_b is not None:
        ax2.plot(r_rhnc_b, g_rhnc_b, 'k--', label='RHNC (Lit.)')
    if r_hs_b is not None:
        ax2.plot(r_hs_b, g_hs_b, 'k:', label='Pure HS')

    mask2 = (d_rhnc['r'] >= 1.4) & (d_rhnc['r'] <= 3.5)
    ax2.plot(d_rhnc['r'][mask2], d_rhnc['g000'][mask2], 'r-', label='RHNC (This Work)')
    ax2.plot(d_qhnc['r'][mask2], d_qhnc['g000'][mask2], 'b-.', label='QHNC (This Work)')
    ax2.plot(d_rlhnc['r'][mask2], d_rlhnc['g000'][mask2], 'g:', label='RLHNC (This Work)')

    ax2.set_xlim(1.4, 3.5)
    ax2.set_ylim(0.6, 1.4)
    ax2.set_xlabel(r'$r / \sigma$')
    ax2.set_ylabel(r'$g^{000}(r)$')
    ax2.set_title(r'(b) Tail Region ($1.4 \leq r/\sigma \leq 3.5$)')
    ax2.grid(True)
    ax2.legend(frameon=True, loc='upper right')

    plt.suptitle(r'Figure 2: Angle-Averaged Distribution $g^{000}(r)$ at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig2_g000_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig2_g000_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig3():
    print("Generating Figure 3: h110(r) at rho*=0.8, mu*^2 = 2.00...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RLHNC/mode2_r_profiles.dat"))

    r_mc_a, h_mc_a = load_ref_data("test/FriesPatey1984/Fig3/Fig3a_MonteCarlo.dat")
    r_mc_b, h_mc_b = load_ref_data("test/FriesPatey1984/Fig3/Fig3b_MonteCarlo.dat")
    r_rhnc_a, h_rhnc_a = load_ref_data("test/FriesPatey1984/Fig3/Fig3a_RHNC.dat")
    r_rhnc_b, h_rhnc_b = load_ref_data("test/FriesPatey1984/Fig3/Fig3b_RHNC.dat")
    r_rlhnc_a, h_rlhnc_a = load_ref_data("test/FriesPatey1984/Fig3/Fig3a_RLHNC.dat")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=300)

    if r_mc_a is not None:
        ax1.plot(r_mc_a, h_mc_a, 'ko', label='MC (Fries & Patey 1985)', fillstyle='none')
    if r_rhnc_a is not None:
        ax1.plot(r_rhnc_a, h_rhnc_a, 'k--', label='RHNC (Lit.)')
    if r_rlhnc_a is not None:
        ax1.plot(r_rlhnc_a, h_rlhnc_a, 'k:', label='RLHNC (Lit.)')

    mask1 = (d_rhnc['r'] >= 1.0) & (d_rhnc['r'] <= 1.4)
    ax1.plot(d_rhnc['r'][mask1], d_rhnc['h110'][mask1], 'r-', label='RHNC (This Work)')
    ax1.plot(d_qhnc['r'][mask1], d_qhnc['h110'][mask1], 'b-.', label='QHNC (This Work)')
    ax1.plot(d_rlhnc['r'][mask1], d_rlhnc['h110'][mask1], 'g:', label='RLHNC (This Work)')

    ax1.set_xlim(1.0, 1.4)
    ax1.set_ylim(-0.05, 0.45)
    ax1.set_xlabel(r'$r / \sigma$')
    ax1.set_ylabel(r'$h^{110}(r)$')
    ax1.set_title(r'(a) Core Region ($1.0 \leq r/\sigma \leq 1.4$)')
    ax1.grid(True)
    ax1.legend(frameon=True, loc='upper right')

    if r_mc_b is not None:
        ax2.plot(r_mc_b, h_mc_b, 'ko', label='MC', fillstyle='none')
    if r_rhnc_b is not None:
        ax2.plot(r_rhnc_b, h_rhnc_b, 'k--', label='RHNC (Lit.)')

    mask2 = (d_rhnc['r'] >= 1.4) & (d_rhnc['r'] <= 3.5)
    ax2.plot(d_rhnc['r'][mask2], d_rhnc['h110'][mask2], 'r-', label='RHNC (This Work)')
    ax2.plot(d_qhnc['r'][mask2], d_qhnc['h110'][mask2], 'b-.', label='QHNC (This Work)')
    ax2.plot(d_rlhnc['r'][mask2], d_rlhnc['h110'][mask2], 'g:', label='RLHNC (This Work)')

    ax2.set_xlim(1.4, 3.5)
    ax2.set_ylim(-0.08, 0.08)
    ax2.set_xlabel(r'$r / \sigma$')
    ax2.set_ylabel(r'$h^{110}(r)$')
    ax2.set_title(r'(b) Tail Region ($1.4 \leq r/\sigma \leq 3.5$)')
    ax2.grid(True)
    ax2.legend(frameon=True, loc='upper right')

    plt.suptitle(r'Figure 3: Dipolar Projection $h^{110}(r)$ at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig3_h110_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig3_h110_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig4():
    print("Generating Figure 4: h112(r) at rho*=0.8, mu*^2 = 2.00...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RLHNC/mode2_r_profiles.dat"))

    r_mc_a, h_mc_a = load_ref_data("test/FriesPatey1984/Fig4/Fig4a_MonteCarlo.dat")
    r_mc_b, h_mc_b = load_ref_data("test/FriesPatey1984/Fig4/Fig4b_MonteCarlo.dat")
    r_rhnc_a, h_rhnc_a = load_ref_data("test/FriesPatey1984/Fig4/Fig4a_RHNC.dat")
    r_rhnc_b, h_rhnc_b = load_ref_data("test/FriesPatey1984/Fig4/Fig4b_RHNC.dat")
    r_rlhnc_a, h_rlhnc_a = load_ref_data("test/FriesPatey1984/Fig4/Fig4a_RLHNC.dat")
    r_rlhnc_b, h_rlhnc_b = load_ref_data("test/FriesPatey1984/Fig4/Fig4b_RLHNC.dat")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=300)

    if r_mc_a is not None:
        ax1.plot(r_mc_a, h_mc_a, 'ko', label='MC (Fries & Patey 1985)', fillstyle='none')
    if r_rhnc_a is not None:
        ax1.plot(r_rhnc_a, h_rhnc_a, 'k--', label='RHNC (Lit.)')
    if r_rlhnc_a is not None:
        ax1.plot(r_rlhnc_a, h_rlhnc_a, 'k:', label='RLHNC (Lit.)')

    mask1 = (d_rhnc['r'] >= 1.0) & (d_rhnc['r'] <= 1.4)
    ax1.plot(d_rhnc['r'][mask1], d_rhnc['h112'][mask1], 'r-', label='RHNC (This Work)')
    ax1.plot(d_qhnc['r'][mask1], d_qhnc['h112'][mask1], 'b-.', label='QHNC (This Work)')
    ax1.plot(d_rlhnc['r'][mask1], d_rlhnc['h112'][mask1], 'g:', label='RLHNC (This Work)')

    ax1.set_xlim(1.0, 1.4)
    ax1.set_ylim(0.4, 3.2)
    ax1.set_xlabel(r'$r / \sigma$')
    ax1.set_ylabel(r'$h^{112}(r)$')
    ax1.set_title(r'(a) Core Region ($1.0 \leq r/\sigma \leq 1.4$)')
    ax1.grid(True)
    ax1.legend(frameon=True, loc='upper right')

    if r_mc_b is not None:
        ax2.plot(r_mc_b, h_mc_b, 'ko', label='MC', fillstyle='none')
    if r_rhnc_b is not None:
        ax2.plot(r_rhnc_b, h_rhnc_b, 'k--', label='RHNC (Lit.)')
    if r_rlhnc_b is not None:
        ax2.plot(r_rlhnc_b, h_rlhnc_b, 'k:', label='RLHNC (Lit.)')

    mask2 = (d_rhnc['r'] >= 1.4) & (d_rhnc['r'] <= 3.5)
    ax2.plot(d_rhnc['r'][mask2], d_rhnc['h112'][mask2], 'r-', label='RHNC (This Work)')
    ax2.plot(d_qhnc['r'][mask2], d_qhnc['h112'][mask2], 'b-.', label='QHNC (This Work)')
    ax2.plot(d_rlhnc['r'][mask2], d_rlhnc['h112'][mask2], 'g:', label='RLHNC (This Work)')

    ax2.set_xlim(1.4, 3.5)
    ax2.set_ylim(-0.05, 0.7)
    ax2.set_xlabel(r'$r / \sigma$')
    ax2.set_ylabel(r'$h^{112}(r)$')
    ax2.set_title(r'(b) Tail Region ($1.4 \leq r/\sigma \leq 3.5$)')
    ax2.grid(True)
    ax2.legend(frameon=True, loc='upper right')

    plt.suptitle(r'Figure 4: Dipolar Projection $h^{112}(r)$ at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig4_h112_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig4_h112_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig5():
    print("Generating Figure 5: h202(r) at rho*=0.8, mu*^2 = 2.00...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RLHNC/mode2_r_profiles.dat"))

    r_mc_a, h_mc_a = load_ref_data("test/FriesPatey1984/Fig5/Fig5a_MonteCarlo.dat")
    r_mc_b, h_mc_b = load_ref_data("test/FriesPatey1984/Fig5/Fig5b_MonteCarlo.dat")
    r_rlhnc_a, h_rlhnc_a = load_ref_data("test/FriesPatey1984/Fig5/Fig5a_RLHNC.dat")
    r_rlhnc_b, h_rlhnc_b = load_ref_data("test/FriesPatey1984/Fig5/Fig5b_RLHNC.dat")

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 5), dpi=300)

    if r_mc_a is not None:
        ax1.plot(r_mc_a, h_mc_a, 'ko', label='MC (Fries & Patey 1985)', fillstyle='none')
    if r_rlhnc_a is not None:
        ax1.plot(r_rlhnc_a, h_rlhnc_a, 'k:', label='RLHNC (Lit.)')

    mask1 = (d_rhnc['r'] >= 1.0) & (d_rhnc['r'] <= 1.4)
    ax1.plot(d_rhnc['r'][mask1], d_rhnc['h202'][mask1], 'r-', label='RHNC (This Work)')
    ax1.plot(d_qhnc['r'][mask1], d_qhnc['h202'][mask1], 'b-.', label='QHNC (This Work)')
    ax1.plot(d_rlhnc['r'][mask1], d_rlhnc['h202'][mask1], 'g:', label='RLHNC (This Work)')

    ax1.set_xlim(1.0, 1.4)
    ax1.set_ylim(-0.15, 1.1)
    ax1.set_xlabel(r'$r / \sigma$')
    ax1.set_ylabel(r'$h^{202}(r)$')
    ax1.set_title(r'(a) Core Region ($1.0 \leq r/\sigma \leq 1.4$)')
    ax1.grid(True)
    ax1.legend(frameon=True, loc='upper right')

    if r_mc_b is not None:
        ax2.plot(r_mc_b, h_mc_b, 'ko', label='MC', fillstyle='none')
    if r_rlhnc_b is not None:
        ax2.plot(r_rlhnc_b, h_rlhnc_b, 'k:', label='RLHNC (Lit.)')

    mask2 = (d_rhnc['r'] >= 1.4) & (d_rhnc['r'] <= 3.5)
    ax2.plot(d_rhnc['r'][mask2], d_rhnc['h202'][mask2], 'r-', label='RHNC (This Work)')
    ax2.plot(d_qhnc['r'][mask2], d_qhnc['h202'][mask2], 'b-.', label='QHNC (This Work)')
    ax2.plot(d_rlhnc['r'][mask2], d_rlhnc['h202'][mask2], 'g:', label='RLHNC (This Work)')

    ax2.set_xlim(1.4, 3.5)
    ax2.set_ylim(-0.06, 0.08)
    ax2.set_xlabel(r'$r / \sigma$')
    ax2.set_ylabel(r'$h^{202}(r)$')
    ax2.set_title(r'(b) Tail Region ($1.4 \leq r/\sigma \leq 3.5$)')
    ax2.grid(True)
    ax2.legend(frameon=True, loc='upper right')

    plt.suptitle(r'Figure 5: Second-Order Quadrupolar Projection $h^{202}(r)$ at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig5_h202_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig5_h202_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig6():
    print("Generating Figure 6: Higher Mode 2 Projections (h220, h222, h224)...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))
    d_rlhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RLHNC/mode2_r_profiles.dat"))

    # Reference from Weis & Levesque Fig 2a isotropic curve (dashed-dotted)
    r_wl_220, h_wl_220 = load_ref_data("test/WeisLevesque1993/Fig2a_dashed-dotted.dat")

    fig, axes = plt.subplots(1, 3, figsize=(16, 4.5), dpi=300)

    mask = (d_rhnc['r'] >= 1.0) & (d_rhnc['r'] <= 3.5)

    # 1. h220
    if r_wl_220 is not None:
        axes[0].plot(r_wl_220, h_wl_220, 'ko', label='MC Isotropic (Weis & Levesque 1993)', fillstyle='none')
    axes[0].plot(d_rhnc['r'][mask], d_rhnc['h220'][mask], 'r-', label='RHNC')
    axes[0].plot(d_qhnc['r'][mask], d_qhnc['h220'][mask], 'b-.', label='QHNC')
    axes[0].plot(d_rlhnc['r'][mask], d_rlhnc['h220'][mask], 'g:', label='RLHNC')
    axes[0].set_xlabel(r'$r / \sigma$')
    axes[0].set_ylabel(r'$h^{220}(r)$')
    axes[0].set_title(r'(a) Projection $h^{220}(r)$')
    axes[0].grid(True)
    axes[0].legend(frameon=True)

    # 2. h222
    axes[1].plot(d_rhnc['r'][mask], d_rhnc['h222'][mask], 'r-', label='RHNC')
    axes[1].plot(d_qhnc['r'][mask], d_qhnc['h222'][mask], 'b-.', label='QHNC')
    axes[1].plot(d_rlhnc['r'][mask], d_rlhnc['h222'][mask], 'g:', label='RLHNC')
    axes[1].set_xlabel(r'$r / \sigma$')
    axes[1].set_ylabel(r'$h^{222}(r)$')
    axes[1].set_title(r'(b) Projection $h^{222}(r)$')
    axes[1].grid(True)
    axes[1].legend(frameon=True)

    # 3. h224
    axes[2].plot(d_rhnc['r'][mask], d_rhnc['h224'][mask], 'r-', label='RHNC')
    axes[2].plot(d_qhnc['r'][mask], d_qhnc['h224'][mask], 'b-.', label='QHNC')
    axes[2].plot(d_rlhnc['r'][mask], d_rlhnc['h224'][mask], 'g:', label='RLHNC')
    axes[2].set_xlabel(r'$r / \sigma$')
    axes[2].set_ylabel(r'$h^{224}(r)$')
    axes[2].set_title(r'(c) Projection $h^{224}(r)$')
    axes[2].grid(True)
    axes[2].legend(frameon=True)

    plt.suptitle(r'Figure 6: Higher-Order Mode 2 Pair Correlation Projections at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig6_higher_modes_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig6_higher_modes_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig7():
    print("Generating Figure 7: Structure Factors S_mnl(k)...")
    d_rhnc_k = load_k_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_k_profiles.dat"))
    d_qhnc_k = load_k_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_k_profiles.dat"))

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), dpi=300)

    mask = (d_rhnc_k['k'] >= 0.1) & (d_rhnc_k['k'] <= 25.0)
    k_arr = d_rhnc_k['k'][mask]

    # Panel (a): S000, S110, S112
    axes[0].plot(k_arr, d_rhnc_k['S000'][mask], 'r-', label=r'$S^{000}(k)$ (RHNC)')
    axes[0].plot(k_arr, d_qhnc_k['S000'][mask], 'r--', label=r'$S^{000}(k)$ (QHNC)')
    axes[0].plot(k_arr, d_rhnc_k['S110'][mask], 'b-', label=r'$S^{110}(k)$ (RHNC)')
    axes[0].plot(k_arr, d_qhnc_k['S110'][mask], 'b--', label=r'$S^{110}(k)$ (QHNC)')
    axes[0].plot(k_arr, d_rhnc_k['S112'][mask], 'g-', label=r'$S^{112}(k)$ (RHNC)')
    axes[0].plot(k_arr, d_qhnc_k['S112'][mask], 'g--', label=r'$S^{112}(k)$ (QHNC)')

    axes[0].set_xlabel(r'$k \sigma$')
    axes[0].set_ylabel(r'$S^{mnl}(k)$')
    axes[0].set_title(r'(a) Low-Order Modes: $(000), (110), (112)$')
    axes[0].grid(True)
    axes[0].legend(frameon=True)

    # Panel (b): S202, S220, S222, S224
    axes[1].plot(k_arr, d_rhnc_k['S202'][mask], 'm-', label=r'$S^{202}(k)$ (RHNC)')
    axes[1].plot(k_arr, d_qhnc_k['S202'][mask], 'm--', label=r'$S^{202}(k)$ (QHNC)')
    axes[1].plot(k_arr, d_rhnc_k['S220'][mask], 'c-', label=r'$S^{220}(k)$ (RHNC)')
    axes[1].plot(k_arr, d_qhnc_k['S220'][mask], 'c--', label=r'$S^{220}(k)$ (QHNC)')
    axes[1].plot(k_arr, d_rhnc_k['S222'][mask], 'orange', label=r'$S^{222}(k)$ (RHNC)')
    axes[1].plot(k_arr, d_rhnc_k['S224'][mask], 'brown', label=r'$S^{224}(k)$ (RHNC)')

    axes[1].set_xlabel(r'$k \sigma$')
    axes[1].set_ylabel(r'$S^{mnl}(k)$')
    axes[1].set_title(r'(b) Second-Order Modes: $(202), (220), (222), (224)$')
    axes[1].grid(True)
    axes[1].legend(frameon=True)

    plt.suptitle(r'Figure 7: Radial Projections of Structure Factors $S^{mnl}(k)$ at $\rho^* = 0.8, \mu^{*2} = 2.0$', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig7_structure_factors_rho08_mu200.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig7_structure_factors_rho08_mu200.png"), bbox_inches='tight')
    plt.close()

def plot_fig8_weis_levesque():
    print("Generating Figure 8: Comparison with Weis & Levesque (1993) Fig 2 isotropic fluid...")
    d_rhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_RHNC/mode2_r_profiles.dat"))
    d_qhnc = load_r_profiles(os.path.join(DATA_DIR, "rho08_mu200_QHNC/mode2_r_profiles.dat"))

    r_wl_220, h_wl_220 = load_ref_data("test/WeisLevesque1993/Fig2a_dashed-dotted.dat")
    r_wl_110, h_wl_110 = load_ref_data("test/WeisLevesque1993/Fig2b_dashed-dotted.dat")
    r_wl_112, h_wl_112 = load_ref_data("test/WeisLevesque1993/Fig2c_dashed-dotted.dat")

    fig, axes = plt.subplots(2, 2, figsize=(12, 10), dpi=300)

    mask = (d_rhnc['r'] >= 1.0) & (d_rhnc['r'] <= 3.5)

    # (a) h220
    if r_wl_220 is not None:
        axes[0, 0].plot(r_wl_220, h_wl_220, 'ko', label='MC (Weis & Levesque 1993)', fillstyle='none')
    axes[0, 0].plot(d_rhnc['r'][mask], d_rhnc['h220'][mask], 'r-', label='RHNC (This Work)')
    axes[0, 0].plot(d_qhnc['r'][mask], d_qhnc['h220'][mask], 'b-.', label='QHNC (This Work)')
    axes[0, 0].set_xlabel(r'$r / \sigma$')
    axes[0, 0].set_ylabel(r'$h^{220}(r)$')
    axes[0, 0].set_title(r'(a) Projection $h^{220}(r)$')
    axes[0, 0].grid(True)
    axes[0, 0].legend(frameon=True)

    # (b) h110
    if r_wl_110 is not None:
        axes[0, 1].plot(r_wl_110, h_wl_110, 'ko', label='MC (Weis & Levesque 1993)', fillstyle='none')
    axes[0, 1].plot(d_rhnc['r'][mask], d_rhnc['h110'][mask], 'r-', label='RHNC (This Work)')
    axes[0, 1].plot(d_qhnc['r'][mask], d_qhnc['h110'][mask], 'b-.', label='QHNC (This Work)')
    axes[0, 1].set_xlabel(r'$r / \sigma$')
    axes[0, 1].set_ylabel(r'$h^{110}(r)$')
    axes[0, 1].set_title(r'(b) Projection $h^{110}(r)$')
    axes[0, 1].grid(True)
    axes[0, 1].legend(frameon=True)

    # (c) h112
    if r_wl_112 is not None:
        axes[1, 0].plot(r_wl_112, h_wl_112, 'ko', label='MC (Weis & Levesque 1993)', fillstyle='none')
    axes[1, 0].plot(d_rhnc['r'][mask], d_rhnc['h112'][mask], 'r-', label='RHNC (This Work)')
    axes[1, 0].plot(d_qhnc['r'][mask], d_qhnc['h112'][mask], 'b-.', label='QHNC (This Work)')
    axes[1, 0].set_xlabel(r'$r / \sigma$')
    axes[1, 0].set_ylabel(r'$h^{112}(r)$')
    axes[1, 0].set_title(r'(c) Projection $h^{112}(r)$')
    axes[1, 0].grid(True)
    axes[1, 0].legend(frameon=True)

    # (d) g000
    axes[1, 1].plot(d_rhnc['r'][mask], d_rhnc['g000'][mask], 'r-', label='RHNC (This Work)')
    axes[1, 1].plot(d_qhnc['r'][mask], d_qhnc['g000'][mask], 'b-.', label='QHNC (This Work)')
    axes[1, 1].set_xlabel(r'$r / \sigma$')
    axes[1, 1].set_ylabel(r'$g^{000}(r)$')
    axes[1, 1].set_title(r'(d) Distribution $g^{000}(r)$')
    axes[1, 1].grid(True)
    axes[1, 1].legend(frameon=True)

    plt.suptitle(r'Figure 8: Pair Correlation Projections at $\rho^* = 0.8, \mu^{*2} = 2.0$ vs Weis & Levesque (1993)', y=1.02)
    plt.tight_layout()
    plt.savefig(os.path.join(OUT_DIR, "fig8_weis_levesque_comparison.pdf"), bbox_inches='tight')
    plt.savefig(os.path.join(OUT_DIR, "fig8_weis_levesque_comparison.png"), bbox_inches='tight')
    plt.close()

if __name__ == "__main__":
    print("Executing Mode 2 Benchmark Suite...")
    run_all_simulations()
    plot_fig1()
    plot_fig2()
    plot_fig3()
    plot_fig4()
    plot_fig5()
    plot_fig6()
    plot_fig7()
    plot_fig8_weis_levesque()
    print("✓ All benchmark calculations and figures completed successfully!")
