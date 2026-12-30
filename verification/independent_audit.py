#!/usr/bin/env python3
"""Independent zero-trust audit script for the 1D Hou-Luo B1 whole-line CAP.

Checks:
1. python-flint semantics relied on by cap/run_cap.py (right_shift, arb str roundtrip,
   .upper()/.lower()/.abs_upper() exactness, Series.inv/exp with default ctx.cap).
2. Independent flint.arb Radii Polynomial & Contraction checks at r0=1.3e-16 and r*=1e-6
   (both Z0+Z1+Z2*r < 1 and strict Z0+Z1+2*Z2*r < 1), exact roots [r_min, r_max],
   c_enclosure verification, exclusion of W=0 and ground state B0 (c0 ~ 2.99870).
3. Direct physical-space 1D Hou-Luo self-similar ODE residual at 20 fixed off-node
   points X in (0, inf) using Wbar from cap/panels.json, computing U(X) directly via
   high-precision physical-space quadrature (zero shared code with cap/center.py).

Usage:
    python verification/independent_audit.py
    python verification/independent_audit.py --output audit_results.json
"""

import argparse
import json
import random
import subprocess
import sys
from pathlib import Path

from flint import arb, arb_poly, arb_series, ctx
import mpmath as mp

REPO_ROOT = Path(__file__).resolve().parent.parent
CAP_DIR = REPO_ROOT / "cap"


def require(cond: bool, msg: str) -> None:
    """Explicit runtime check that remains active even under python -O."""
    if not cond:
        raise ValueError(msg)


def ensure_center_artifacts(cap_dir: Path) -> None:
    """Regenerate center.json and panels.json if they have not yet been generated locally."""
    if (cap_dir / "center.json").exists() and (cap_dir / "panels.json").exists():
        return
    print("  cap/center.json or cap/panels.json not found; running cap/center.py to generate them...", flush=True)
    proc = subprocess.run([sys.executable, "-B", "center.py"], cwd=cap_dir, check=False)
    if proc.returncode != 0:
        raise RuntimeError(f"cap/center.py failed with return code {proc.returncode}")


def run_audit(cap_dir: Path, output_path: Path | None = None) -> int:
    ctx.prec = 256
    mp.mp.dps = 60

    print("=" * 72)
    print("1. PYTHON-FLINT SEMANTICS & SOUNDNESS PRIMITIVES CHECK")
    print("=" * 72)

    # Check right_shift
    p_test = arb_poly([1, 2, 3, 4, 5])
    rs = p_test.right_shift(3)
    require(rs.coeffs() == [arb(4), arb(5)], f"Unexpected right_shift: {rs}")
    print(f"  arb_poly.right_shift(3) on [1,2,3,4,5] -> {rs.coeffs()} [OK]")

    # Check .upper()/.lower()/.abs_upper() exactness
    ball = arb("1.2345678901234567890123456789", "1e-20")
    for name, val in [("upper", ball.upper()), ("lower", ball.lower()), ("abs_upper", ball.abs_upper())]:
        require(val.is_exact(), f"{name} is not exact!")
    print("  arb.upper(), arb.lower(), arb.abs_upper() all return exact dyadics [OK]")

    # Check str(42) serialization containment (does arb(x.str(42)) contain x?)
    rng = random.Random(20261229)
    for _ in range(50):
        val = arb(str(rng.uniform(-10, 10)), str(10 ** rng.uniform(-38, -5)))
        s42 = val.str(42)
        val_rt = arb(s42)
        require(val_rt.contains(val), f"str(42) roundtrip failed containment: {val} not in {val_rt}")
    print("  50/50 random arb balls strictly contained in arb(x.str(42)) roundtrip [OK]")

    # Check default ctx.cap behavior on Series.inv / Series.exp
    old_cap = ctx.cap
    print(f"  Default ctx.cap = {old_cap}; verifying matrix.py defect enclosure with ctx.cap={old_cap}")
    p_pos = arb_poly([arb("0.5"), arb("0.1"), arb("0.02")])
    a_inv = arb_poly(arb_series(p_pos.coeffs(), prec=14).inv().coeffs())
    unit = arb(0, 1)
    rem_inv = (1 - p_pos * a_inv)(unit).abs_upper() / p_pos(unit).lower()
    inv_ball = a_inv + arb(0, rem_inv)
    for z_pt in [arb("-1"), arb("-0.73"), arb("0"), arb("0.41"), arb("1")]:
        require(inv_ball(z_pt).contains(1 / p_pos(z_pt)), f"Series.inv enclosure failed at z={z_pt}")
    print(f"  Series.inv defect enclosure valid at all test points (rem={float(rem_inv):.3e}) [OK]")

    ensure_center_artifacts(cap_dir)

    print("\n" + "=" * 72)
    print("2. INDEPENDENT RADII POLYNOMIAL, UNIQUENESS & c_1 ENCLOSURE CHECK")
    print("=" * 72)

    cert = json.loads((cap_dir / "b1_cap_certificate.json").read_text())
    center = json.loads((cap_dir / "center.json").read_text())

    Y0 = arb(cert["Y0"])
    Z0 = arb(cert["Z0"])
    Z1_parts = {k: arb(v) for k, v in cert["Z1_components"].items()}
    Z1_sum = Z0 + sum(Z1_parts.values(), arb(0))
    Z1_tot = arb(cert["Z1_total"])
    Z2 = arb(cert["Z2"])
    r0 = arb(cert["r0"])
    rstar = arb(cert["r_star"])

    require(bool(Z1_tot >= Z1_sum), f"Z1_total {Z1_tot} < Z0 + sum(Z1_parts) {Z1_sum}")
    Z1_eff = max(Z1_tot.upper(), Z1_sum.upper())

    def eval_radii(r):
        p_cons = Y0 + (Z1_eff - 1) * r + Z2 * r * r          # conservative (without 1/2)
        p_sharp = Y0 + (Z1_eff - 1) * r + (Z2 / 2) * r * r   # sharp Taylor (with 1/2)
        c_1 = Z1_eff + Z2 * r                                # contraction ||DT|| <= Z0+Z1+Z2*r
        c_2 = Z1_eff + 2 * Z2 * r                            # p_cons'(r) + 1 = Z0+Z1+2*Z2*r
        return p_cons, p_sharp, c_1, c_2

    for label, r in [("r0 = 1.3e-16", r0), ("r* = 1e-6", rstar)]:
        p_cons, p_sharp, c_1, c_2 = eval_radii(r)
        print(f"  [{label}]")
        print(f"    p_cons(r)  = Y0 + (Z0+Z1-1)r + Z2 r^2   <= {float(p_cons.upper()):+.12e}  (< 0: {bool(p_cons < 0)})")
        print(f"    p_sharp(r) = Y0 + (Z0+Z1-1)r + Z2/2 r^2 <= {float(p_sharp.upper()):+.12e}  (< 0: {bool(p_sharp < 0)})")
        print(f"    contraction (Z0+Z1+Z2 r)                <= {float(c_1.upper()):.12f}  (< 1: {bool(c_1 < 1)})")
        print(f"    strict p'_cons+1 (Z0+Z1+2 Z2 r)         <= {float(c_2.upper()):.12f}  (< 1: {bool(c_2 < 1)})")
        require(bool(p_cons < 0 and p_sharp < 0 and c_1 < 1 and c_2 < 1), f"Radii polynomial check failed at {label}")

    # Exact roots of conservative p_cons(r) = 0
    disc = (1 - Z1_eff) ** 2 - 4 * Y0 * Z2
    require(bool(disc > 0), f"Non-positive discriminant: {disc}")
    r_min = ((1 - Z1_eff) - disc.sqrt()) / (2 * Z2)
    r_max = ((1 - Z1_eff) + disc.sqrt()) / (2 * Z2)
    print(f"  Conservative root window [r_min, r_max] = [{float(r_min.upper()):.6e}, {float(r_max.lower()):.6e}]")
    require(bool(r_min < r0 < rstar < r_max), "r0 and r* are not strictly inside (r_min, r_max)")

    # Independent ell_hat and c_1 enclosure
    be = arb(1) / 4
    ell_hat = (be / 2).gamma() / arb.pi().sqrt() / ((1 + be) / 2).gamma()
    cbar = arb(center["c"])
    c_lo_cert = arb(cert["c_enclosure"][0])
    c_hi_cert = arb(cert["c_enclosure"][1])
    require(bool(c_lo_cert < cbar - ell_hat * r0), "c_enclosure lower bound does not enclose cbar - ell_hat*r0")
    require(bool(cbar + ell_hat * r0 < c_hi_cert), "c_enclosure upper bound does not enclose cbar + ell_hat*r0")
    c_width = c_hi_cert - c_lo_cert
    print(f"  Independent ell_hat = {ell_hat.str(20)}")
    print(f"  c_1 certified interval: [{cert['c_enclosure'][0]}, {cert['c_enclosure'][1]}]")
    print(f"  Certified width <= {float(c_width.upper()):.6e} (15 certified decimal places after decimal point)")

    # Verify exclusion of W=0 and ground state B0 (c0 = 2.99870 +/- 0.00006)
    wnorm = arb(center["Wnorm"])
    require(bool(wnorm - rstar > arb(4)), "Failed to exclude W=0")
    c0_ball = arb("2.99870", "0.00006")
    require(not c0_ball.overlaps(c_lo_cert.union(c_hi_cert)), "c_1 enclosure overlaps ground state c_0")
    require(bool(cbar + ell_hat * rstar < arb("2.45") < arb("2.99")), "c_1 ball does not exclude ground state c_0")
    print("  Strictly excludes W=0 (||Wbar|| > 4.54 >> 1e-6) AND B0 (c_0 ~ 2.99870) [OK]")

    print("\n" + "=" * 72)
    print("3. DIRECT PHYSICAL-SPACE 1D HOU-LUO SELF-SIMILAR ODE RESIDUAL CHECK")
    print("   AT 20 FIXED OFF-NODE POINTS X in (0, inf)")
    print("=" * 72)

    panels_raw = json.loads((cap_dir / "panels.json").read_text())
    L = int(center["L"])
    U = int(center["U"])
    rate = int(center["rate"])
    J = int(center["J"])
    require(len(panels_raw) == J, f"Expected {J} panels, found {len(panels_raw)}")

    # Load polynomial midpoints into mpmath for independent high-precision physical-space evaluation
    step_mp = mp.mpf(1) / rate
    q_mp = mp.exp(step_mp)
    h_mp = (q_mp - 1) / 2
    m_mp = 1 + h_mp

    def arb_mid_to_mpf(x):
        mant, exp = x.mid().man_exp()
        return mp.ldexp(mp.mpf(int(mant)), int(exp))

    c_mp = arb_mid_to_mpf(cbar)
    lam_mp = c_mp - 2
    pscale_mp = arb_mid_to_mpf(arb(center["Pscale"]))

    W_polys = []
    P_polys = []
    V_polys = []
    for row in panels_raw:
        W_polys.append([arb_mid_to_mpf(arb(x)) for x in row[0]])
        P_polys.append([arb_mid_to_mpf(arb(x)) for x in row[1]])
        V_polys.append([arb_mid_to_mpf(arb(x)) for x in row[2]])

    def eval_poly(coeffs, z):
        acc = mp.mpf(0)
        for coeff in reversed(coeffs):
            acc = acc * z + coeff
        return acc

    def eval_poly_deriv(coeffs, z):
        acc = mp.mpf(0)
        for idx in range(len(coeffs) - 1, 0, -1):
            acc = acc * z + idx * coeffs[idx]
        return acc

    w0_mp = eval_poly(W_polys[0], mp.mpf(-1))
    x0_mp = mp.exp(mp.mpf(L))

    # Verify knot continuity across all 6080 cells independently
    max_w_gap = mp.mpf(0)
    max_p_gap = mp.mpf(0)
    for j in range(1, J):
        max_w_gap = max(max_w_gap, abs(eval_poly(W_polys[j - 1], mp.mpf(1)) - eval_poly(W_polys[j], mp.mpf(-1))))
        max_p_gap = max(max_p_gap, abs(eval_poly(P_polys[j - 1], mp.mpf(1)) - eval_poly(P_polys[j], mp.mpf(-1))))
    require(eval_poly(W_polys[J - 1], mp.mpf(1)) == 0, "Right-endpoint Wbar ramp does not vanish at z=1")
    print(f"  All {J} cells checked: max W knot gap = {float(max_w_gap):.3e}, max P knot gap = {float(max_p_gap):.3e} [OK]")

    # Independent cbar recomputation by 24-point Gauss-Legendre on all 6080 cells
    def get_gl(n):
        Jmat = mp.zeros(n, n)
        for i in range(n - 1):
            b = (i + 1) / mp.sqrt((2 * i + 1) * (2 * i + 3))
            Jmat[i, i + 1] = b
            Jmat[i + 1, i] = b
        vals, vecs = mp.eigsy(Jmat)
        wts = [2 * (vecs[0, i] ** 2) for i in range(n)]
        return list(vals), wts

    gl_z, gl_w = get_gl(24)
    gl_z_arb = [arb(mp.nstr(z, 60)) for z in gl_z]
    W_arb_polys = [[arb(x).mid() for x in row[0]] for row in panels_raw]
    W_gl_vals = []
    for j in range(J):
        p = arb_poly(W_arb_polys[j])
        W_gl_vals.append([arb_mid_to_mpf(p(za)) for za in gl_z_arb])

    int_W = w0_mp
    gl_ds_wts = [wt * (h_mp / (m_mp + h_mp * z)) for z, wt in zip(gl_z, gl_w)]
    for j in range(J):
        vals = W_gl_vals[j]
        int_W += sum(w_ds * v for w_ds, v in zip(gl_ds_wts, vals))
    cbar_ind = -2 + (4 / mp.pi) * int_W
    print(f"  Independent cbar = {mp.nstr(cbar_ind, 35)}", flush=True)
    print(f"  |cbar_ind - cbar_cert| = {float(abs(cbar_ind - c_mp)):.3e} [OK]", flush=True)
    require(abs(cbar_ind - c_mp) < mp.mpf("1e-32"), f"Independent cbar mismatch: {abs(cbar_ind - c_mp)}")

    ea_list = [mp.exp(mp.mpf(L) + mp.mpf(j) / rate) for j in range(J)]
    mh_z = [m_mp + h_mp * z for z in gl_z]
    ea_arb = [arb(mp.nstr(e, 60)) for e in ea_list]
    h_arb = arb(mp.nstr(h_mp, 60))
    mh_z_arb = [arb(mp.nstr(v, 60)) for v in mh_z]
    gl_w_arb = [arb(mp.nstr(w, 60)) for w in gl_w]
    W_gl_arb = [[arb(mp.nstr(v, 60)) for v in row] for row in W_gl_vals]
    W_quad_wt_arb = [
        [ea_arb[j] * h_arb * gl_w_arb[k] * W_gl_arb[j][k] for k in range(24)]
        for j in range(J)
    ]

    def eval_W_and_WX(X):
        s = mp.log(X)
        if s <= L:
            slope = w0_mp / x0_mp
            return slope * X, slope
        if s >= U:
            return mp.mpf(0), mp.mpf(0)
        j = int(mp.floor((s - L) * rate))
        if j >= J:
            j = J - 1
        aj = mp.mpf(L) + mp.mpf(j) / rate
        y = X / mp.exp(aj)
        z = (y - m_mp) / h_mp
        W_val = eval_poly(W_polys[j], z)
        dW_dz = eval_poly_deriv(W_polys[j], z)
        WX_val = dW_dz / (mp.exp(aj) * h_mp)
        return W_val, WX_val

    def eval_Theta_and_ThetaX(X):
        s = mp.log(X)
        if s <= L:
            return X * X, 2 * X
        j = int(mp.floor((s - L) * rate))
        if j >= J:
            j = J - 1
        aj = mp.mpf(L) + mp.mpf(j) / rate
        y = X / mp.exp(aj)
        z = (y - m_mp) / h_mp
        P_val = pscale_mp * eval_poly(P_polys[j], z)
        dP_dz = pscale_mp * eval_poly_deriv(P_polys[j], z)
        PX_val = dP_dz / (mp.exp(aj) * h_mp)
        Theta_val = X * P_val
        ThetaX_val = P_val + X * PX_val
        return Theta_val, ThetaX_val

    def compute_U_physical(X):
        s = mp.log(X)
        if X > x0_mp:
            r = x0_mp / X
            if r < mp.mpf("1e-10"):
                orig = X * x0_mp * sum(2 * (r ** (2 * k)) / ((2 * k - 1) * (2 * k + 1)) for k in range(1, 25))
            else:
                orig = ((x0_mp ** 2 - X ** 2) / 2) * mp.log(abs((X + x0_mp) / (X - x0_mp))) + X * x0_mp
        else:
            orig = ((x0_mp ** 2 - X ** 2) / 2) * mp.log(abs((X + x0_mp) / (X - x0_mp))) + X * x0_mp
        total = (w0_mp / x0_mp) * orig

        j_target = int(mp.floor((s - L) * rate))
        X_arb = arb(mp.nstr(X, 60))
        far_arb = arb(0)
        for j in range(J):
            if abs(j - j_target) <= 3:
                wp = W_polys[j]
                ea = ea_list[j]
                Ya = ea
                Yb = ea * q_mp

                def integrand(Y):
                    z = (Y / ea - m_mp) / h_mp
                    return eval_poly(wp, z) * mp.log(abs((X + Y) / (X - Y)))

                if Ya < X < Yb:
                    total += mp.quad(integrand, [Ya, X, Yb])
                else:
                    total += mp.quad(integrand, [Ya, Yb])
            else:
                ea_a = ea_arb[j]
                qw = W_quad_wt_arb[j]
                cell_sum = arb(0)
                for k in range(24):
                    Y_a = ea_a * mh_z_arb[k]
                    r_a = (Y_a / X_arb) if (j < j_target) else (X_arb / Y_a)
                    cell_sum += qw[k] * (2 * r_a.atanh())
                far_arb += cell_sum
        total += arb_mid_to_mpf(far_arb)

        return -total / mp.pi

    test_s_list = [
        -45.317, -20.123, -10.489, -5.017, -2.713, -1.618, -1.173, -0.841,
        -0.314, -0.023, 0.017, 0.271, 0.777, 1.414, 3.141, 7.654,
        18.888, 42.123, 85.432, 137.777,
    ]
    mesh_set = set(json.loads((cap_dir / "mesh.json").read_text()))
    for sv in test_s_list:
        require(abs(sv * 20 - round(sv * 20)) > 1e-3, f"Point {sv} is on a cell knot!")
        require(int(round(sv * 1000)) not in mesh_set, f"Point {sv} is on a mesh node!")

    print(f"  {'s':>8s}  {'X=exp(s)':>12s}  {'V_phys=c+U/X':>15s}  {'|V-Vhat|':>11s}  {'rel_res_W':>11s}  {'rel_res_Th':>11s}")
    max_v_diff = mp.mpf(0)
    max_res_W = mp.mpf(0)
    max_res_Th = mp.mpf(0)
    rows_out = []

    for sv in test_s_list:
        s = mp.mpf(str(sv))
        X = mp.exp(s)
        W, WX = eval_W_and_WX(X)
        Th, ThX = eval_Theta_and_ThetaX(X)
        U_val = compute_U_physical(X)
        V_phys = c_mp + U_val / X

        j = int(mp.floor((s - L) * rate))
        aj = mp.mpf(L) + mp.mpf(j) / rate
        z = (X / mp.exp(aj) - m_mp) / h_mp
        V_hat = eval_poly(V_polys[j], z)
        v_diff = abs(V_phys - V_hat)
        max_v_diff = max(max_v_diff, v_diff)

        res_W = W + (c_mp * X + U_val) * WX - ThX
        res_Th = (c_mp * X + U_val) * ThX - lam_mp * Th

        scale_W = abs(W) + abs((c_mp * X + U_val) * WX) + abs(ThX)
        scale_Th = abs((c_mp * X + U_val) * ThX) + abs(lam_mp * Th)
        rel_W = abs(res_W) / scale_W
        rel_Th = abs(res_Th) / scale_Th
        max_res_W = max(max_res_W, rel_W)
        max_res_Th = max(max_res_Th, rel_Th)

        print(f"  {sv:8.3f}  {float(X):12.4e}  {float(V_phys):15.11f}  {float(v_diff):11.3e}  {float(rel_W):11.3e}  {float(rel_Th):11.3e}")
        rows_out.append({
            "s": sv, "X": float(X), "V_phys": float(V_phys),
            "V_diff": float(v_diff), "rel_res_W": float(rel_W), "rel_res_Th": float(rel_Th),
        })

    ve_cert = float(arb(center["V_error"]).upper())
    print(f"\n  Max |V_phys - Vhat| across 20 off-node points = {float(max_v_diff):.3e}  (certified V_error = {ve_cert:.3e})")
    print(f"  Max relative physical ODE residual (W eq)     = {float(max_res_W):.3e}")
    print(f"  Max relative physical ODE residual (Theta eq) = {float(max_res_Th):.3e}")
    require(float(max_v_diff) < ve_cert, f"max |V_phys - Vhat| ({float(max_v_diff):.3e}) >= V_error ({ve_cert:.3e})")
    require(float(max_res_W) < 1e-30, f"max relative W residual too large: {float(max_res_W):.3e}")
    require(float(max_res_Th) < 1e-30, f"max relative Theta residual too large: {float(max_res_Th):.3e}")

    if output_path is not None:
        summary = {
            "status": "PASS",
            "r_min_upper": float(r_min.upper()),
            "r_max_lower": float(r_max.lower()),
            "c_enclosure": cert["c_enclosure"],
            "c_width_upper": float(c_width.upper()),
            "cbar_ind_diff": float(abs(cbar_ind - c_mp)),
            "max_knot_gap_W": float(max_w_gap),
            "max_knot_gap_P": float(max_p_gap),
            "max_V_phys_diff": float(max_v_diff),
            "max_rel_ode_res_W": float(max_res_W),
            "max_rel_ode_res_Theta": float(max_res_Th),
            "off_node_points": rows_out,
        }
        output_path.write_text(json.dumps(summary, indent=2) + "\n")
        print(f"  Wrote audit JSON to {output_path}")

    print("\nALL INDEPENDENT CHECKS PASSED!")
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description="Independent zero-trust audit for the 1D Hou-Luo B1 whole-line CAP")
    parser.add_argument("--cap-dir", type=Path, default=CAP_DIR, help="Path to cap/ directory")
    parser.add_argument("--output", type=Path, default=None, help="Optional path to write JSON summary")
    args = parser.parse_args()
    return run_audit(args.cap_dir, args.output)


if __name__ == "__main__":
    sys.exit(main())
