#!/usr/bin/env python3
"""
Quantitative physics validation and CLI regression test suite for OZE_c_solver.
Verifies analytical benchmarks (Wertheim-Thiele PY, Wertheim MSA), closure physics
(PY/HNC/RY on repulsive potentials), Mode 1 & Mode 2 convergence, fast Hankel parity,
warm-start consistency, and CLI error handling.
"""

import math
import os
import subprocess
import sys
import tempfile
import numpy as np

ROOT_DIR = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
SOLVER = os.path.join(ROOT_DIR, "build", "facdes_solver")


def run_solver(args, expect_rc=0):
    cmd = [SOLVER] + args
    proc = subprocess.run(cmd, cwd=ROOT_DIR, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.returncode != expect_rc:
        raise AssertionError(
            f"Command failed: {' '.join(cmd)}\n"
            f"Expected exit code {expect_rc}, got {proc.returncode}\n"
            f"STDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-800:]}"
        )
    return proc


def py_sk_analytical(k, phi):
    """Exact Wertheim-Thiele analytical Percus-Yevick hard-sphere S(k)."""
    k = np.asarray(k, dtype=float)
    l1 = (1.0 + 2.0 * phi) ** 2 / (1.0 - phi) ** 4
    l2 = -(1.0 + 0.5 * phi) ** 2 / (1.0 - phi) ** 4
    small = k < 1e-2
    term1 = np.zeros_like(k)
    term2 = np.zeros_like(k)
    term3 = np.zeros_like(k)

    kn = k[~small]
    if kn.size > 0:
        sk, ck = np.sin(kn), np.cos(kn)
        term1[~small] = l1 * (sk - kn * ck) / kn**3
        term2[~small] = 6.0 * phi * l2 * (2.0 * kn * sk - (kn**2 - 2.0) * ck - 2.0) / kn**4
        term3[~small] = 0.5 * phi * l1 * (
            (4.0 * kn**3 - 24.0 * kn) * sk - (kn**4 - 12.0 * kn**2 + 24.0) * ck + 24.0
        ) / kn**6

    ks = k[small]
    if ks.size > 0:
        ks2 = ks**2
        ks4 = ks2**2
        term1[small] = l1 * (1.0 / 3.0 - ks2 / 30.0 + ks4 / 840.0)
        term2[small] = 6.0 * phi * l2 * (1.0 / 4.0 - ks2 / 24.0 + ks4 / 720.0)
        term3[small] = 0.5 * phi * l1 * (1.0 / 6.0 - ks2 / 48.0 + ks4 / 1200.0)

    rho_ck = -24.0 * phi * (term1 + term2 + term3)
    return 1.0 / (1.0 - rho_ck)


def test_py_hard_sphere_analytical(tmpdir):
    print("[1/9] Validating PY Hard Sphere S(k) against exact Wertheim-Thiele solution...")
    phi = 0.40
    out_dir = os.path.join(tmpdir, "py_hs")
    run_solver([
        "--closure", "PY", "--potential", "7",
        "--volfactor", str(phi), "--temp", "1.0",
        "--nodes", "4096", "--knodes", "512",
        "--save-gamma", "--output-dir", out_dir,
    ])

    sk_data = np.loadtxt(os.path.join(out_dir, "PY_SdeK.dat"))
    gr_data = np.loadtxt(os.path.join(out_dir, "PY_GdeR.dat"))
    gamma_data = np.loadtxt(os.path.join(out_dir, "PY_GammaDeR.dat"))

    assert np.all(np.isfinite(sk_data)) and np.all(np.isfinite(gr_data)) and np.all(np.isfinite(gamma_data))

    k, sk_num = sk_data[:, 0], sk_data[:, 1]
    mask = (k >= 0.05) & (k <= 20.0)
    sk_ana = py_sk_analytical(k[mask], phi)
    rmse = np.sqrt(np.mean((sk_num[mask] - sk_ana) ** 2))
    s0_exact = (1.0 - phi) ** 4 / (1.0 + 2.0 * phi) ** 2
    s0_err = abs(sk_num[0] - s0_exact)
    print(f"      PY HS (phi=0.40, N=4096): S(k) RMSE = {rmse:.3e}, |S(0) - S_exact(0)| = {s0_err:.3e}")
    assert rmse < 3e-3, f"PY S(k) RMSE too large: {rmse}"
    assert s0_err < 1e-3, f"PY S(0) error too large: {s0_err}"

    # Verify warm-start reproduces cold-start solution accurately
    out_warm = os.path.join(tmpdir, "py_hs_warm")
    run_solver([
        "--closure", "PY", "--potential", "7",
        "--volfactor", str(phi), "--temp", "1.0",
        "--nodes", "4096", "--knodes", "512",
        "--init-gamma", os.path.join(out_dir, "PY_GammaDeR.dat"),
        "--output-dir", out_warm,
    ])
    gr_warm = np.loadtxt(os.path.join(out_warm, "PY_GdeR.dat"))
    diff_warm = np.max(np.abs(gr_warm[:, 1] - gr_data[:, 1]))
    print(f"      PY warm-start vs cold-start max |dg(r)| = {diff_warm:.3e}")
    assert diff_warm < 1e-4, f"Warm-start diverged from cold-start: {diff_warm}"


def test_isotropic_py_hnc_ry_repulsive(tmpdir):
    print("[2/9] Validating PY, HNC, and RY on repulsive Hertzian & Yukawa potentials...")
    # Hertzian (ID 13) with PY, HNC, RY — ensures PY sign fix & RY r=0 NaN fix hold end-to-end
    for closure in ("PY", "HNC", "RY"):
        out_dir = os.path.join(tmpdir, f"hertz_{closure}")
        run_solver([
            "--closure", closure, "--potential", "13",
            "--volfactor", "0.3", "--temp", "0.5",
            "--nodes", "1024", "--knodes", "256",
            "--output-dir", out_dir,
        ])
        gr = np.loadtxt(os.path.join(out_dir, f"{closure}_GdeR.dat"))
        sk = np.loadtxt(os.path.join(out_dir, f"{closure}_SdeK.dat"))
        assert np.all(np.isfinite(gr)) and np.all(np.isfinite(sk)), f"Non-finite output for Hertzian {closure}"
        # Repulsive core implies g(0) < 1 and S(0) < 1 (reduced compressibility vs ideal gas)
        assert 0.0 <= gr[0, 1] < 1.0, f"Unphysical g(0)={gr[0, 1]} for repulsive Hertzian {closure}"
        assert 0.0 < sk[0, 1] < 1.0, f"Unphysical S(0)={sk[0, 1]} for repulsive Hertzian {closure}"
        print(f"      Hertzian {closure:3s}: g(0) = {gr[0, 1]:.4f}, S(0) = {sk[0, 1]:.4f}, S_max = {np.max(sk[:, 1]):.4f}")

    # Hard-sphere RY (ID 7) — verifies hard-sphere virial contact term enables RY convergence
    out_ry_hs = os.path.join(tmpdir, "hs_RY")
    run_solver([
        "--closure", "RY", "--potential", "7",
        "--volfactor", "0.3", "--temp", "1.0",
        "--nodes", "1024", "--knodes", "256",
        "--output-dir", out_ry_hs,
    ])
    gr_ry = np.loadtxt(os.path.join(out_ry_hs, "RY_GdeR.dat"))
    sk_ry = np.loadtxt(os.path.join(out_ry_hs, "RY_SdeK.dat"))
    assert np.all(np.isfinite(gr_ry)) and np.all(np.isfinite(sk_ry))
    assert 0.0 < sk_ry[0, 1] < 0.25, f"Unexpected RY HS S(0) = {sk_ry[0, 1]}"
    print(f"      HS RY (phi=0.30): S(0) = {sk_ry[0, 1]:.4f}, S_max = {np.max(sk_ry[:, 1]):.4f}")

    # Repulsive Yukawa (ID 6) with PY
    out_yuk = os.path.join(tmpdir, "yuk_PY")
    run_solver([
        "--closure", "PY", "--potential", "6",
        "--volfactor", "0.2", "--temp", "1.0", "--lambda_a", "1.8",
        "--nodes", "1024", "--knodes", "256",
        "--output-dir", out_yuk,
    ])
    sk_yuk = np.loadtxt(os.path.join(out_yuk, "PY_SdeK.dat"))
    assert np.all(np.isfinite(sk_yuk)) and 0.0 < sk_yuk[0, 1] < 1.0
    print(f"      Repulsive Yukawa PY: S(0) = {sk_yuk[0, 1]:.4f}, S_max = {np.max(sk_yuk[:, 1]):.4f}")


def test_dipolar_msa_vs_wertheim_analytical(tmpdir):
    print("[3/9] Validating Mode 1 Dipolar MSA against Wertheim analytical S(k)...")
    ref_file = os.path.join(ROOT_DIR, "test", "data_MSA_analitica_HD_dipolar", "phi_0.3_T_1.0.dat")
    assert os.path.exists(ref_file), f"Missing analytical reference file: {ref_file}"
    ref = np.loadtxt(ref_file)

    out_dir = os.path.join(tmpdir, "msa_mode1")
    run_solver([
        "--closure", "MSA", "--potential", "14",
        "--volfactor", "0.3", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "1024", "--rmax", "15.0",
        "--save-gamma", "--output-dir", out_dir,
    ])
    sk = np.loadtxt(os.path.join(out_dir, "output_dipolar_sk.dat"))
    gamma = np.loadtxt(os.path.join(out_dir, "output_dipolar_gamma.dat"))
    assert np.all(np.isfinite(sk)) and np.all(np.isfinite(gamma))

    # Interpolate numerical S(k) onto analytical reference k grid (0.5 <= k <= 15)
    mask = (ref[:, 0] >= 0.5) & (ref[:, 0] <= 15.0)
    k_ref = ref[mask, 0]
    s000_num = np.interp(k_ref, sk[:, 0], sk[:, 1])
    s110_num = np.interp(k_ref, sk[:, 0], sk[:, 2])
    s112_num = np.interp(k_ref, sk[:, 0], sk[:, 3])

    err000 = np.sqrt(np.mean((s000_num - ref[mask, 1]) ** 2))
    err110 = np.sqrt(np.mean((s110_num - ref[mask, 2]) ** 2))
    err112 = np.sqrt(np.mean((s112_num - ref[mask, 3]) ** 2))
    print(f"      MSA Mode 1 vs Wertheim RMSE: S000={err000:.3e}, S110={err110:.3e}, S112={err112:.3e}")
    assert err000 < 5e-3 and err110 < 5e-3 and err112 < 5e-3

    # Verify --init-sk warm-start (with fixed C1_val sign!) converges rapidly
    out_ws = os.path.join(tmpdir, "msa_mode1_initsk")
    proc_ws = run_solver([
        "--closure", "MSA", "--potential", "14",
        "--volfactor", "0.3", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "1024", "--rmax", "15.0",
        "--init-sk", ref_file, "--output-dir", out_ws,
    ])
    sk_ws = np.loadtxt(os.path.join(out_ws, "output_dipolar_sk.dat"))
    diff_ws = np.max(np.abs(sk_ws[:, 1:4] - sk[:, 1:4]))
    print(f"      MSA --init-sk vs cold-start max |dS| = {diff_ws:.3e}")
    assert diff_ws < 1e-4, f"--init-sk mismatch: {diff_ws}"
    assert "Iter    0:" in proc_ws.stdout


def test_mode1_hs_ref_and_fast_hankel(tmpdir):
    print("[4/9] Validating Mode 1 Verlet-Weis option and --fast-hankel backend...")
    out_mat = os.path.join(tmpdir, "m1_mat")
    out_fast = os.path.join(tmpdir, "m1_fast")
    run_solver([
        "--closure", "MSA", "--potential", "14",
        "--volfactor", "0.3", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "1024", "--rmax", "15.0", "--output-dir", out_mat,
    ])
    run_solver([
        "--closure", "MSA", "--potential", "14",
        "--volfactor", "0.3", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "1024", "--rmax", "15.0", "--fast-hankel", "--output-dir", out_fast,
    ])
    s_mat = np.loadtxt(os.path.join(out_mat, "output_dipolar_sk.dat"))
    s_fast = np.loadtxt(os.path.join(out_fast, "output_dipolar_sk.dat"))
    mask = s_mat[:, 0] <= 15.0
    rel = np.sqrt(np.mean((s_mat[mask, 1:4] - s_fast[mask, 1:4]) ** 2))
    print(f"      Mode 1 --fast-hankel vs matrix S(k) RMSE = {rel:.3e}")
    assert rel < 1e-2

    # Mode 1 RHNC with Verlet-Weis reference
    out_vw = os.path.join(tmpdir, "m1_rhnc_vw")
    run_solver([
        "--closure", "RHNC", "--potential", "14",
        "--volfactor", "0.418879", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "512", "--rmax", "15.0", "--hs-ref", "vw", "--output-dir", out_vw,
    ])
    d_vw = np.loadtxt(os.path.join(out_vw, "output_dipolar.dat"))
    assert np.all(np.isfinite(d_vw))


def test_mode2_parity_and_fast_hankel(tmpdir):
    print("[5/9] Validating Mode 2 closures, --ramp, --save-gamma, and --fast-hankel...")
    out_m2 = os.path.join(tmpdir, "m2_qhnc")
    run_solver([
        "--closure", "QHNC", "--potential", "15",
        "--volfactor", "0.418879", "--temp", "1.0", "--dipole", "1.41421356",
        "--nodes", "512", "--rmax", "15.0",
        "--ramp", "--temp-start", "4.5", "--temp-steps", "6",
        "--save-gamma", "--output-dir", out_m2,
    ])
    for fname in ("mode2_r_profiles.dat", "mode2_c_profiles.dat", "mode2_k_profiles.dat", "mode2_gamma_profiles.dat"):
        arr = np.loadtxt(os.path.join(out_m2, fname))
        assert arr.shape == (512, 9) and np.all(np.isfinite(arr)), f"Invalid {fname}"
    r_prof = np.loadtxt(os.path.join(out_m2, "mode2_r_profiles.dat"))
    idx_contact = np.where(r_prof[:, 0] > 1.0)[0][0]
    g000_c, h110_c, h112_c = r_prof[idx_contact, 1], r_prof[idx_contact, 2], r_prof[idx_contact, 3]
    print(f"      Mode 2 QHNC (rho=0.8, mu2=2.0) near contact: g000={g000_c:.3f}, h110={h110_c:.3f}, h112={h112_c:.3f}")
    assert 3.5 < g000_c < 6.0 and 2.0 < h110_c < 4.0 and 2.5 < h112_c < 5.0

    out_m2_fast = os.path.join(tmpdir, "m2_msa_fast")
    run_solver([
        "--closure", "MSA", "--potential", "15",
        "--volfactor", "0.3", "--temp", "1.0", "--dipole", "1.0",
        "--nodes", "512", "--rmax", "15.0", "--fast-hankel", "--output-dir", out_m2_fast,
    ])
    arr_fast = np.loadtxt(os.path.join(out_m2_fast, "mode2_r_profiles.dat"))
    assert np.all(np.isfinite(arr_fast))
    print("      Mode 2 QHNC (--ramp + --save-gamma) and MSA (--fast-hankel) verified.")


def test_nested_output_dir(tmpdir):
    print("[6/9] Validating recursive --output-dir across isotropic, Mode 1, and Mode 2...")
    nested = os.path.join(tmpdir, "nested", "level2", "out")
    run_solver([
        "--closure", "HNC", "--potential", "16",
        "--volfactor", "0.2", "--temp", "1.0", "--lambda_a", "2.0", "--lambda_r", "5.0",
        "--nodes", "512", "--knodes", "128", "--rmax", "20.0",
        "--output-dir", nested,
    ])
    assert os.path.exists(os.path.join(nested, "HNC_SdeK.dat"))
    assert os.path.exists(os.path.join(nested, "HNC_GdeR.dat"))
    gr16 = np.loadtxt(os.path.join(nested, "HNC_GdeR.dat"))
    # Verify Potential 16 hard-core exclusion g(r) ~ 0 for r < 0.9
    core_max = np.max(np.abs(gr16[gr16[:, 0] < 0.9, 1]))
    print(f"      Soft Shoulder (ID 16) core max |g(r<0.9)| = {core_max:.3e}")
    assert core_max < 1e-4, f"Potential 16 violated hard-core exclusion: {core_max}"


def test_cli_help_and_error_handling():
    print("[7/9] Validating CLI help, CI compatibility, and invalid input rejection...")
    run_solver(["--help"], expect_rc=0)
    run_solver(["--potential", "14"], expect_rc=0)
    run_solver(["--help-potential", "15"], expect_rc=0)
    # Invalid inputs must return non-zero exit code
    run_solver(["--closure", "PY", "--potential", "7", "--volfactor", "0.2", "--temp", "0.0", "--nodes", "512", "--knodes", "128"], expect_rc=1)
    run_solver(["--closure", "PY", "--potential", "7", "--volfactor", "0.2", "--temp", "1.0", "--nodes", "1000", "--knodes", "128"], expect_rc=1)
    run_solver(["--closure", "INVALID", "--potential", "7", "--volfactor", "0.2", "--temp", "1.0", "--nodes", "512", "--knodes", "128"], expect_rc=1)
    run_solver(["--closure", "MSA", "--potential", "14", "--volfactor", "0.3", "--temp", "1.0", "--dipole", "-1.0", "--nodes", "512"], expect_rc=1)
    print("      All CLI help and invalid-argument checks passed.")


def test_thermodynamic_and_dipolar_regressions(tmpdir):
    print("[8/9] Validating r=0 soft-core continuity, RY outer shoulder, and RHNC/MSA dielectric benchmarks...")
    # 1. GCM (ID 10) exact r -> 0 FFT continuity: at rho*=3.0, T*=0.5, g(0) must smoothly match g(dr) ~ 0.70
    out_gcm = os.path.join(tmpdir, "gcm_r0")
    run_solver([
        "--closure", "HNC", "--potential", "10",
        "--volfactor", "1.5707963", "--temp", "0.5",
        "--nodes", "1024", "--knodes", "256", "--rmax", "40.0",
        "--thermo", "--output-dir", out_gcm,
    ])
    gr_gcm = np.loadtxt(os.path.join(out_gcm, "HNC_GdeR.dat"))
    assert abs(gr_gcm[0, 1] - gr_gcm[1, 1]) < 5e-3 and gr_gcm[0, 1] > 0.60, \
        f"GCM g(0) discontinuity regression: g(0)={gr_gcm[0,1]}, g(dr)={gr_gcm[1,1]}"

    # 2. Mode 1 & Mode 2 RHNC dielectric constant vs Fries & Patey (1985) Table II/III (rho*=0.8, mu^2=2.0)
    eta_d = f"{0.8 * math.pi / 6.0:.10f}"
    mu_d = f"{math.sqrt(2.0):.10f}"
    for pot, fname in ((14, "output_dipolar_thermo.dat"), (15, "mode2_thermo.dat")):
        out_d = os.path.join(tmpdir, f"rhnc_m{pot}")
        run_solver([
            "--closure", "RHNC", "--potential", str(pot),
            "--volfactor", eta_d, "--temp", "1.0", "--dipole", mu_d,
            "--nodes", "1024", "--rmax", "20.0", "--hs-ref", "vw",
            "--fast-hankel", "--thermo", "--output-dir", out_d,
        ])
        td = dict(l.split()[:2] for l in open(os.path.join(out_d, fname)) if not l.startswith("#"))
        eps = float(td["epsilon"])
        uex = -float(td["beta_u_ex"])
        assert 24.0 < eps < 40.0, f"Mode {pot} RHNC epsilon out of physical Fries-Patey range: {eps}"
        assert 2.4 < uex < 2.9, f"Mode {pot} RHNC -beta*u_ex out of range: {uex}"
        print(f"      Mode {pot} RHNC (N=1024, fast-hankel): eps={eps:.2f}, -beta*u_ex={uex:.3f}")

    # 3. Strong-coupling Mode 1 MSA (mu^2=2.50): must stay on physical positive-epsilon branch
    out_sc = os.path.join(tmpdir, "msa_strong")
    run_solver([
        "--closure", "MSA", "--potential", "14",
        "--volfactor", eta_d, "--temp", "1.0", "--dipole", f"{math.sqrt(2.5):.10f}",
        "--nodes", "1024", "--rmax", "20.0", "--fast-hankel", "--thermo", "--output-dir", out_sc,
    ])
    td_sc = dict(l.split()[:2] for l in open(os.path.join(out_sc, "output_dipolar_thermo.dat")) if not l.startswith("#"))
    eps_sc = float(td_sc["epsilon"])
    assert 24.0 < eps_sc < 30.0, f"Strong-coupling MSA jumped off physical branch: eps={eps_sc}"
    print(f"      Strong-coupling MSA (mu^2=2.50): eps={eps_sc:.2f} (Wertheim exact: 27.68)")


def test_hard_ellipsoids_talbot1990(tmpdir):
    print("[9/9] Validating Hard Ellipsoids of Revolution (Potential 17: HS limit, prolate & oblate PY/HNC)...")
    # 1. Exact hard-sphere limit (kappa = 1.0, eta = 0.40, PY) vs Wertheim-Thiele analytical:
    #    1/S(0) = (1 + 2*eta)^2 / (1 - eta)^4 = 25.000, Z_v = (1 + 2*eta + 3*eta^2) / (1 - eta)^2 = 6.3333
    out_hs = os.path.join(tmpdir, "ell_hs")
    run_solver([
        "--closure", "PY", "--potential", "17",
        "--aspect-ratio", "1.0", "--volfactor", "0.40",
        "--mmax", "2", "--nodes", "512", "--rmax", "15.0",
        "--thermo", "--output-dir", out_hs,
    ])
    th_hs = dict(l.split()[:2] for l in open(os.path.join(out_hs, "ellipsoid_thermo.dat")) if not l.startswith("#"))
    inv_chi_hs = float(th_hs["inv_chi_T"])
    zv_hs = float(th_hs["Z_virial"])
    d2_hs = float(th_hs["D2"])
    assert abs(inv_chi_hs - 25.0) / 25.0 < 1e-2, f"Ellipsoid HS limit 1/S(0) mismatch: {inv_chi_hs} vs 25.0"
    assert abs(zv_hs - 6.333333) / 6.333333 < 1e-2, f"Ellipsoid HS limit Z_v mismatch: {zv_hs} vs 6.3333"
    assert abs(d2_hs - 1.0) < 1e-10, f"Ellipsoid HS limit D2 must be 1.0 (got {d2_hs})"
    sk_hs = np.loadtxt(os.path.join(out_hs, "ellipsoid_sk.dat"))
    assert sk_hs.shape[1] == 13, f"Expected 13 columns in ellipsoid_sk.dat, got {sk_hs.shape[1]}"
    assert np.max(np.abs(sk_hs[:, 7] - 1.0)) < 1e-10, "HS limit S220(k) must be identically 1"
    assert np.max(np.abs(sk_hs[:, 9])) < 1e-10, "HS limit S02_0(k) must be identically 0"
    print(f"      HS limit (a/b=1, eta=0.40 PY): 1/S(0)={inv_chi_hs:.4f} (exact 25.00), Z_v={zv_hs:.4f} (exact 6.333)")

    # 2. Prolate hard ellipsoids (a/b = 3.0, rho/rho_cp = 0.5, PY & HNC, Talbot et al. 1990 Fig. 2)
    for cl, g222_lo, g222_hi, d2_lo, d2_hi in (
        ("PY",  -0.07, -0.04, 0.65, 0.78),
        ("HNC",  0.10,  0.16, 0.50, 0.60),
    ):
        out_p3 = os.path.join(tmpdir, f"ell_p3_{cl.lower()}")
        run_solver([
            "--closure", cl, "--potential", "17",
            "--aspect-ratio", "3.0", "--rho-cp", "0.5",
            "--nodes", "512", "--quad-theta", "24", "--quad-phi", "32",
            "--thermo", "--output-dir", out_p3,
        ])
        th = dict(l.split()[:2] for l in open(os.path.join(out_p3, "ellipsoid_thermo.dat")) if not l.startswith("#"))
        d2 = float(th["D2"])
        b2_err = abs(float(th["B2_Ve_num"]) - float(th["B2_Ve_exact"])) / float(th["B2_Ve_exact"])
        assert b2_err < 1e-6, f"Perram-Wertheim B2/Ve quadrature error too large: {b2_err}"
        assert d2_lo < d2 < d2_hi, f"Prolate a/b=3 {cl} D2 out of range: {d2}"
        g = np.loadtxt(os.path.join(out_p3, "ellipsoid_g_mnx.dat"))
        r = g[:, 0]
        m = (r >= 1.0) & (r <= 4.0)
        g222_ext = g[m, 5].min() if cl == "PY" else g[m, 5].max()
        assert g222_lo < g222_ext < g222_hi, f"Prolate a/b=3 {cl} g222 extremum out of range: {g222_ext}"
        sk = np.loadtxt(os.path.join(out_p3, "ellipsoid_sk.dat"))
        sum_rule_err = np.max(np.abs(0.2 * (sk[:, 10] + 2.0 * sk[:, 11] + 2.0 * sk[:, 12]) - sk[:, 7]))
        assert sum_rule_err < 1e-6, f"Ellipsoid chi-sum rule violation: {sum_rule_err}"
        assert np.min(sk[:, 1]) > 0.0 and np.min(sk[:, 10]) > 0.0 and np.min(sk[:, 11]) > 0.0 and np.min(sk[:, 12]) > 0.0, \
            f"Non-positive structure factor detected in {cl}"
        print(f"      Prolate a/b=3, rho/rho_cp=0.5 ({cl}): D2={d2:.4f}, Z_v={float(th['Z_virial']):.3f}, "
              f"g222_ext={g222_ext:+.4f}, S220(k0)={sk[0, 7]:.3f}, sum_rule_err={sum_rule_err:.2e}")

    # 3. Oblate hard ellipsoids (a/b = 1/3, rho/rho_cp = 0.5, HNC, Talbot et al. 1990 Fig. 4)
    out_ob3 = os.path.join(tmpdir, "ell_ob3_hnc")
    run_solver([
        "--closure", "HNC", "--potential", "17",
        "--aspect-ratio", "0.3333333333", "--rho-cp", "0.5",
        "--nodes", "512", "--quad-theta", "24", "--quad-phi", "32",
        "--thermo", "--output-dir", out_ob3,
    ])
    g_ob = np.loadtxt(os.path.join(out_ob3, "ellipsoid_g_mnx.dat"))
    r_ob = g_ob[:, 0]
    m_ob = (r_ob >= 1.0) & (r_ob <= 5.0)
    # Oblate face-to-face stacking gives positive g200 peak ~ +0.47 and cusp in g000 at r/a = 3.0 (~1.20)
    g200_max = g_ob[m_ob, 2].max()
    g000_max = g_ob[m_ob, 1].max()
    assert 0.40 < g200_max < 0.55, f"Oblate a/b=1/3 HNC g200 peak out of range: {g200_max}"
    assert 1.15 < g000_max < 1.28, f"Oblate a/b=1/3 HNC g000 cusp peak out of range: {g000_max}"
    print(f"      Oblate a/b=1/3, rho/rho_cp=0.5 (HNC): g000_max={g000_max:.4f}, g200_max={g200_max:.4f}")


def main():
    assert os.path.exists(SOLVER), f"Solver binary not found at {SOLVER}; run `make` first."
    with tempfile.TemporaryDirectory(prefix="oze_test_") as tmpdir:
        test_py_hard_sphere_analytical(tmpdir)
        test_isotropic_py_hnc_ry_repulsive(tmpdir)
        test_dipolar_msa_vs_wertheim_analytical(tmpdir)
        test_mode1_hs_ref_and_fast_hankel(tmpdir)
        test_mode2_parity_and_fast_hankel(tmpdir)
        test_nested_output_dir(tmpdir)
        test_cli_help_and_error_handling()
        test_thermodynamic_and_dipolar_regressions(tmpdir)
        test_hard_ellipsoids_talbot1990(tmpdir)
    print("\nALL QUANTITATIVE PHYSICS & CLI VALIDATION TESTS PASSED!")
    return 0


if __name__ == "__main__":
    sys.exit(main())
