#!/usr/bin/env python3
"""Standalone certificate verifier for the 1D Hou-Luo B1 whole-line CAP.

Zero imports from any solver code. Uses python-flint (C Arb rigorous ball arithmetic)
for Track A Radii-Polynomial / Newton-Kantorovich certification and independent
residual checks for Track B numerical PDE reports.

Usage:
    python verification/verify_certificate.py --self-test
    python verification/verify_certificate.py --track-a cap/b1_cap_certificate.json
    python verification/verify_certificate.py --track-b <profile_or_results.json>
"""

import argparse
import json
import math
import sys
from pathlib import Path

import flint
from flint import arb

# Reference B1 exponent window (for sanity check on Track A enclosure)
B1_C_REF_LO = arb("2.44767469406")
B1_C_REF_HI = arb("2.44767469408")

# Required nonnegative component keys in a complete Track A CAP certificate
REQUIRED_Z1_COMPONENTS = ("Z1_finite", "Z1_truncation_tail", "Z1_exterior_or_weight_tail", "Z1_nonlocal_hilbert")


def to_arb_upper(val) -> arb:
    """Convert a string/number/interval representation to a rigorous upper bound as an arb ball."""
    if isinstance(val, dict):
        if "upper" in val:
            x = arb(str(val["upper"]))
            return arb(x.upper())
        if "mid" in val and "rad" in val:
            m = arb(str(val["mid"]))
            r = arb(str(val["rad"]))
            if not (r >= arb(0)):
                raise ValueError(f"Negative radius in interval dict: {val}")
            return arb((m + r).upper())
        raise ValueError(f"Unsupported interval dict format: {val}")
    x = arb(str(val))
    return arb(x.upper())


def to_arb_interval(val) -> arb:
    """Convert a [lo, hi] list or {lo, hi} or {mid, rad} or scalar string into an arb ball enclosing it."""
    if isinstance(val, (list, tuple)) and len(val) == 2:
        lo = arb(str(val[0]))
        hi = arb(str(val[1]))
        if not (lo <= hi):
            raise ValueError(f"Invalid interval [{lo}, {hi}]")
        mid = (lo + hi) / 2
        rad = (hi - lo) / 2
        # Add outward rounding safety via arb interval constructor
        return arb(mid, arb(rad.upper()))
    if isinstance(val, dict):
        if "lo" in val and "hi" in val:
            return to_arb_interval([val["lo"], val["hi"]])
        if "mid" in val and "rad" in val:
            m = arb(str(val["mid"]))
            r = arb(str(val["rad"]))
            if not (r >= arb(0)):
                raise ValueError(f"Negative radius: {val}")
            return arb(m, arb(r.upper()))
        raise ValueError(f"Unsupported interval dict: {val}")
    return arb(str(val))


def verify_track_a_certificate(cert: dict) -> tuple[bool, list[str], dict]:
    """Rigorously verify a Track A Radii-Polynomial / Newton-Kantorovich CAP certificate using flint.arb."""
    errors: list[str] = []
    details: dict = {}

    # Set high working precision for exact ball evaluation
    flint.ctx.dps = 50

    required_top = ["branch", "banach_space", "Y0", "Z0", "Z1_components", "Z2", "r0", "c_enclosure", "rigorous_flags"]
    for k in required_top:
        if k not in cert:
            errors.append(f"Missing required field: {k}")
    if errors:
        return False, errors, details

    if cert["branch"] != "B1":
        errors.append(f"Expected branch 'B1', got '{cert['branch']}'")

    # Check mandatory mathematical honesty flags
    flags = cert["rigorous_flags"]
    required_true_flags = [
        "directed_rounding_used",
        "no_unbounded_tail_dropped",
        "hilbert_operator_rigorously_bounded",
        "origin_singularity_rigorously_handled",
        "far_field_tail_rigorously_bounded",
        "whole_line_R_not_just_periodic_box",
    ]
    for fl in required_true_flags:
        if flags.get(fl) is not True:
            errors.append(f"Rigorous honesty flag '{fl}' is not True")

    try:
        Y0 = to_arb_upper(cert["Y0"])
        Z0 = to_arb_upper(cert["Z0"])
        Z2 = to_arb_upper(cert["Z2"])
        r0 = arb(str(cert["r0"]))
        c_ball = to_arb_interval(cert["c_enclosure"])
    except Exception as exc:
        errors.append(f"Failed to parse arb bounds: {exc}")
        return False, errors, details

    if not (Y0 >= arb(0) and Z0 >= arb(0) and Z2 >= arb(0) and r0 > arb(0)):
        errors.append(f"Bounds must satisfy Y0>=0, Z0>=0, Z2>=0, r0>0; got Y0={Y0}, Z0={Z0}, Z2={Z2}, r0={r0}")

    # Verify Z1 component decomposition
    z1_comp = cert["Z1_components"]
    if not isinstance(z1_comp, dict):
        errors.append("Z1_components must be a dict")
        return False, errors, details

    Z1_sum = arb(0)
    for ck in REQUIRED_Z1_COMPONENTS:
        if ck not in z1_comp:
            errors.append(f"Missing Z1 component: {ck}")
            continue
        val = to_arb_upper(z1_comp[ck])
        if not (val >= arb(0)):
            errors.append(f"Z1 component {ck} must be >= 0, got {val}")
        Z1_sum += val

    # Allow optional extra named positive Z1 components
    for ck, raw in z1_comp.items():
        if ck not in REQUIRED_Z1_COMPONENTS:
            val = to_arb_upper(raw)
            if not (val >= arb(0)):
                errors.append(f"Extra Z1 component {ck} must be >= 0, got {val}")
            Z1_sum += val

    Z1_total = Z0 + Z1_sum
    if "Z1_total" in cert:
        reported_Z1 = to_arb_upper(cert["Z1_total"])
        if not (reported_Z1 >= Z1_total - arb("1e-45")):
            errors.append(f"Reported Z1_total ({reported_Z1}) is smaller than Z0 + sum(Z1_components) ({Z1_total})")
        Z1_eff = max(Z1_total, reported_Z1)
    else:
        Z1_eff = Z1_total

    # Core Radii-Polynomial inequalities:
    # p(r0) = Y0 + (Z1_eff - 1)*r0 + Z2*r0^2 < 0
    # and contraction factor Z1_eff + Z2*r0 < 1 (plus explicit Z1_eff < 1).
    p_r0 = Y0 + (Z1_eff - arb(1)) * r0 + Z2 * (r0 * r0)
    contraction_factor = Z1_eff + Z2 * r0

    if not (Z1_eff < arb(1)):
        errors.append(f"Contraction fails: Z1_eff = {Z1_eff} is NOT strictly < 1")
    if not (p_r0 < arb(0)):
        errors.append(f"Radii polynomial fails: p(r0) = {p_r0} is NOT strictly < 0")
    if not (contraction_factor < arb(1)):
        errors.append(f"Contraction factor Z1 + Z2*r0 = {contraction_factor} is NOT strictly < 1")

    # Verify c_enclosure overlaps reference B1 window and is tight (< 1e-3 width)
    c_lo = arb(c_ball.lower())
    c_hi = arb(c_ball.upper())
    c_rad = (c_hi - c_lo) / 2
    if not (c_lo <= B1_C_REF_HI and c_hi >= B1_C_REF_LO):
        errors.append(f"c_enclosure [{c_lo}, {c_hi}] does not contain reference B1 exponent ~2.4476746940672")
    if not (c_rad < arb("1e-3")):
        errors.append(f"c_enclosure radius {c_rad} is too wide (>= 1e-3)")

    details = {
        "Y0_upper": str(Y0.upper()),
        "Z0_upper": str(Z0.upper()),
        "Z1_eff_upper": str(Z1_eff.upper()),
        "Z2_upper": str(Z2.upper()),
        "r0": str(r0),
        "p_r0_upper": str(p_r0.upper()),
        "contraction_upper": str(contraction_factor.upper()),
        "c_lo": str(c_lo),
        "c_hi": str(c_hi),
        "c_rad": str(c_rad.upper()),
    }
    return len(errors) == 0, errors, details


def verify_track_b_report(data: dict, max_residual: float = 1e-10) -> tuple[bool, list[str], dict]:
    """Verify Track B numerical PDE / Hopf-bifurcation results meet independent accuracy standards."""
    errors: list[str] = []
    details: dict = {}

    required_keys = ["model", "parameter_family", "independent_solvers_count", "records"]
    for k in required_keys:
        if k not in data:
            errors.append(f"Missing required Track B key: {k}")
    if errors:
        return False, errors, details

    if int(data["independent_solvers_count"]) < 2:
        errors.append("Track B requires >= 2 independent solvers")

    records = data["records"]
    if not isinstance(records, list) or len(records) == 0:
        errors.append("Track B records list is empty")
        return False, errors, details

    worst_pde_res = 0.0
    worst_eig_res = 0.0
    worst_cross_diff = 0.0
    for idx, rec in enumerate(records):
        for rk in ("pde_residual_solver1", "pde_residual_solver2"):
            if rk not in rec:
                errors.append(f"Record {idx} missing {rk}")
                continue
            val = float(rec[rk])
            if not math.isfinite(val) or val < 0.0:
                errors.append(f"Record {idx} invalid {rk}={val}")
            else:
                worst_pde_res = max(worst_pde_res, val)
                if val > max_residual:
                    errors.append(f"Record {idx} {rk}={val:.3e} exceeds threshold {max_residual:.1e}")
        if "eigen_residual" in rec and rec["eigen_residual"] is not None:
            ev = float(rec["eigen_residual"])
            if not math.isfinite(ev) or ev < 0.0:
                errors.append(f"Record {idx} invalid eigen_residual={ev}")
            else:
                worst_eig_res = max(worst_eig_res, ev)
                if ev > max_residual:
                    errors.append(f"Record {idx} eigen_residual={ev:.3e} exceeds threshold {max_residual:.1e}")
        if "solver_param_diff" in rec and rec["solver_param_diff"] is not None:
            cd = float(rec["solver_param_diff"])
            worst_cross_diff = max(worst_cross_diff, cd)
            if not math.isfinite(cd) or cd > 1e-8:
                errors.append(f"Record {idx} cross-solver discrepancy {cd:.3e} exceeds 1e-8")

    details = {
        "num_records": len(records),
        "worst_pde_res": worst_pde_res,
        "worst_eig_res": worst_eig_res,
        "worst_cross_diff": worst_cross_diff,
    }
    return len(errors) == 0, errors, details


def run_self_test() -> int:
    """Run mandatory positive and negative controls to verify zero false positives or false negatives."""
    print("=== Running verify_certificate.py Self-Test (Positive & Negative Controls) ===")
    all_ok = True

    valid_cert = {
        "branch": "B1",
        "banach_space": "Synthetic test space",
        "Y0": "1e-12",
        "Z0": "0.05",
        "Z1_components": {
            "Z1_finite": "0.10",
            "Z1_truncation_tail": "0.15",
            "Z1_exterior_or_weight_tail": "0.10",
            "Z1_nonlocal_hilbert": "0.20",
        },
        "Z2": "100.0",
        "r0": "1e-10",
        "c_enclosure": ["2.447674693", "2.447674695"],
        "rigorous_flags": {
            "directed_rounding_used": True,
            "no_unbounded_tail_dropped": True,
            "hilbert_operator_rigorously_bounded": True,
            "origin_singularity_rigorously_handled": True,
            "far_field_tail_rigorously_bounded": True,
            "whole_line_R_not_just_periodic_box": True,
        },
    }

    # Positive Control 1: Valid Track A CAP certificate
    ok, errs, det = verify_track_a_certificate(valid_cert)
    print(f"[POS-1] Valid Track A certificate: {'PASS' if ok else 'FAIL'} (p(r0)<={det.get('p_r0_upper')})")
    if not ok:
        print("  Unexpected errors:", errs)
        all_ok = False

    # Negative Control 1: p(r0) >= 0 (Y0 too large for r0)
    bad1 = json.loads(json.dumps(valid_cert))
    bad1["Y0"] = "1e-9"
    ok1, errs1, _ = verify_track_a_certificate(bad1)
    print(f"[NEG-1] Reject p(r0) >= 0: {'PASS (rejected)' if not ok1 else 'FAIL (accepted!)'}")
    if ok1:
        all_ok = False

    # Negative Control 2: Z1 >= 1
    bad2 = json.loads(json.dumps(valid_cert))
    bad2["Z1_components"]["Z1_nonlocal_hilbert"] = "0.70"
    ok2, errs2, _ = verify_track_a_certificate(bad2)
    print(f"[NEG-2] Reject Z1 >= 1: {'PASS (rejected)' if not ok2 else 'FAIL (accepted!)'}")
    if ok2:
        all_ok = False

    # Negative Control 3: Periodic-box-only (missing whole-line honesty flag)
    bad3 = json.loads(json.dumps(valid_cert))
    bad3["rigorous_flags"]["whole_line_R_not_just_periodic_box"] = False
    ok3, errs3, _ = verify_track_a_certificate(bad3)
    print(f"[NEG-3] Reject periodic-box-only claim: {'PASS (rejected)' if not ok3 else 'FAIL (accepted!)'}")
    if ok3:
        all_ok = False

    # Negative Control 4: Perturbed c_1 enclosure missing B1
    bad4 = json.loads(json.dumps(valid_cert))
    bad4["c_enclosure"] = ["2.99870", "2.99871"]
    ok4, errs4, _ = verify_track_a_certificate(bad4)
    print(f"[NEG-4] Reject B0 c_enclosure claiming B1: {'PASS (rejected)' if not ok4 else 'FAIL (accepted!)'}")
    if ok4:
        all_ok = False

    # Positive Control 2: Valid Track B record
    valid_b = {
        "model": "Generalized 1D Hou-Luo a-family",
        "parameter_family": "a in [0.5, 1.5]",
        "independent_solvers_count": 2,
        "records": [
            {
                "a": 1.0,
                "branch": "B8",
                "pde_residual_solver1": 5.5e-12,
                "pde_residual_solver2": 7.6e-12,
                "eigen_residual": 8.2e-12,
                "solver_param_diff": 8.2e-11,
            }
        ],
    }
    ok_b, errs_b, _ = verify_track_b_report(valid_b)
    print(f"[POS-2] Valid Track B report: {'PASS' if ok_b else 'FAIL'}")
    if not ok_b:
        print("  Unexpected errors:", errs_b)
        all_ok = False

    # Negative Control 5: Track B residual > 1e-10
    bad_b = json.loads(json.dumps(valid_b))
    bad_b["records"][0]["pde_residual_solver2"] = 2.5e-9
    ok_bb, _, _ = verify_track_b_report(bad_b)
    print(f"[NEG-5] Reject Track B residual > 1e-10: {'PASS (rejected)' if not ok_bb else 'FAIL (accepted!)'}")
    if ok_bb:
        all_ok = False

    print(f"=== Self-Test Result: {'ALL PASSED' if all_ok else 'FAILED'} ===")
    return 0 if all_ok else 1


def main() -> int:
    parser = argparse.ArgumentParser(description="Standalone Certificate Verifier for the 1D Hou-Luo B1 Whole-Line CAP")
    parser.add_argument("--self-test", action="store_true", help="Run positive and negative controls")
    parser.add_argument("--track-a", type=Path, help="Verify a Track A CAP certificate JSON")
    parser.add_argument("--track-b", type=Path, help="Verify a Track B numerical report JSON")
    args = parser.parse_args()

    if args.self_test:
        return run_self_test()
    if args.track_a:
        cert = json.loads(args.track_a.read_text())
        ok, errs, det = verify_track_a_certificate(cert)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2))
        return 0 if ok else 1
    if args.track_b:
        data = json.loads(args.track_b.read_text())
        ok, errs, det = verify_track_b_report(data)
        print(json.dumps({"passed": ok, "errors": errs, "details": det}, indent=2))
        return 0 if ok else 1

    parser.print_help()
    return 2


if __name__ == "__main__":
    sys.exit(main())
